#!/usr/bin/env python3
"""
uv-cell flagger. Samples of the same (u, v, nu) see the same sky, so within a small uv cell
every baseline should agree in amplitude. Outliers against their cell are tallied per
(baseline, time window) and written as flagdata commands, as in basedflagger.py.
Pre-imaging, on 1GC CORRECTED_DATA. Amplitude only (target phases carry atmosphere).
"""

import warnings
import os

warnings.filterwarnings('ignore')
os.environ['PYTHONWARNINGS'] = 'ignore'

import argparse
import logging
import re
import shutil
from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import psutil
import dask
from daskms import xds_from_ms, xds_from_table

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

C_LIGHT = 299792458.0
CORR_TYPE_NAMES = {9: 'XX', 10: 'XY', 11: 'YX', 12: 'YY'}
KEY_OFF = 1 << 20                     # cell index offset so packed keys stay positive
KEY_SPAN = 1 << 21


def parse_arguments():
    p = argparse.ArgumentParser(description='uv-cell amplitude flagger',
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('ms_file', help='Measurement set')
    p.add_argument('field', help='Field ID or name')
    p.add_argument('--data-column', default='CORRECTED_DATA')
    p.add_argument('--correlations', default='XX,YY',
                   help='Parallel hands only; feed-frame cross hands rotate with parallactic angle')
    p.add_argument('--channel-group-size', type=int, default=16, help='Channels per chunk')
    p.add_argument('--cell-lambda', type=float, default=25.0,
                   help='Finest cell size in wavelengths; keep below ~1/(2 x field extent in rad)')
    p.add_argument('--max-coarsen', type=int, default=4,
                   help='Sparse cells fall back to 2x, 4x ... coarser cells, up to 2^this')
    p.add_argument('--min-baselines', type=int, default=3,
                   help='Distinct baselines a cell needs; fewer means it only compares a baseline with itself')
    p.add_argument('--min-samples', type=int, default=20, help='Samples a cell needs')
    p.add_argument('--cell-time-window', type=float, default=0.0,
                   help='Seconds; cells only compare samples within the same window (variable sources). 0 = whole track')
    p.add_argument('--sigma-threshold', type=float, default=5.0)
    p.add_argument('--outlier-mode', default='both', choices=['high', 'both'])
    p.add_argument('--outlier-fraction-threshold', type=float, default=0.05,
                   help='Flag a baseline-window when more than this fraction of its tested samples are outliers')
    p.add_argument('--point-sigma-threshold', type=float, default=8.0)
    p.add_argument('--point-outlier-min-count', type=int, default=3,
                   help='Flag a baseline-window outright with this many point-sigma outliers; <=0 disables')
    p.add_argument('--min-verdict-samples', type=int, default=50,
                   help='Tested samples a baseline-window needs before the fraction test applies')
    p.add_argument('--time-chunk', type=float, default=300.0,
                   help='Verdict and flag window in seconds (0 = whole scans)')
    p.add_argument('--radial-degree', type=int, default=3, help='Poly degree of log MAD vs log |uv|')
    p.add_argument('--radial-clip-sigma', type=float, default=3.0)
    p.add_argument('--mad-cap', type=float, default=1.5,
                   help='Cell MAD above this x radial fit = contaminated cell, tested against the fit')
    p.add_argument('--mad-floor', type=float, default=0.5,
                   help='Cell MAD floored at this x radial fit (small cells underestimate scale)')
    p.add_argument('--centre-sigma', type=float, default=5.0,
                   help='Contaminated cell median further than this x fit from its neighbours is replaced')
    p.add_argument('--num-chunks', type=int, default=None)
    p.add_argument('--plot-chunks', default='auto',
                   help="'auto' (4 spread over the band), 'all', 'none' or comma-separated chunk numbers")
    p.add_argument('--plot-max-points', type=int, default=300000, help='Subsample for flagged overlays')
    p.add_argument('--save-dir', default='VISPLOTS/')
    p.add_argument('--log-dir', default='LOGS/')
    p.add_argument('--output-suffix', default='')
    p.add_argument('--memory-fraction', type=float, default=0.3)
    p.add_argument('--no-printing', action='store_true')
    return p.parse_args()


# =====================================================================
# UTILITIES
# =====================================================================

ENABLE_PRINTING = True


def log(message=""):
    logging.info(message)
    if ENABLE_PRINTING:
        print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}" if message else "", flush=True)


def scrub_name(name):
    return re.sub(r'[^A-Za-z0-9_.+-]', '_', str(name))


def casa_time(mjd_seconds):
    t = datetime(1858, 11, 17) + timedelta(seconds=float(mjd_seconds))
    return t.strftime('%Y/%m/%d/%H:%M:%S.') + f'{t.microsecond // 1000:03d}'


def available_memory_bytes():
    mem = os.environ.get('SLURM_MEM_PER_NODE')
    avail = psutil.virtual_memory().available
    if mem:
        mult = {'g': 1024 ** 3, 't': 1024 ** 4}.get(mem[-1].lower(), 1024 ** 2)   # bare number = MB
        return min(int(mem.rstrip('MmGgTt')) * mult - psutil.Process().memory_info().rss, avail)
    return avail


def _decode(values):
    return np.array([v.decode() if isinstance(v, (bytes, np.bytes_)) else str(v) for v in values])


def load_metadata(ms_file, field_arg, corr_list):
    ant = xds_from_table(f"{ms_file}::ANTENNA", columns=["NAME"])[0]
    fld = xds_from_table(f"{ms_file}::FIELD", columns=["NAME"])[0]
    spw = xds_from_table(f"{ms_file}::SPECTRAL_WINDOW", columns=["CHAN_FREQ"])[0]
    pol = xds_from_table(f"{ms_file}::POLARIZATION", columns=["CORR_TYPE"])[0]
    names, fnames, freq, ctype = dask.compute(ant.NAME.data, fld.NAME.data, spw.CHAN_FREQ.data,
                                              pol.CORR_TYPE.data)
    names, fnames = _decode(names), _decode(fnames)
    freq = np.asarray(freq)[0] if np.ndim(freq) > 1 else np.asarray(freq)
    ctype = np.asarray(ctype)[0] if np.ndim(ctype) > 1 else np.asarray(ctype)
    corr_names = [CORR_TYPE_NAMES.get(int(c), str(c)) for c in ctype]
    try:
        fid = int(field_arg)
    except ValueError:
        hits = [i for i, n in enumerate(fnames) if n.strip().lower() == field_arg.strip().lower()]
        if not hits:
            raise ValueError(f"Field {field_arg} not in {list(fnames)}")
        fid = hits[0]
    slots = []
    for c in corr_list:
        if c not in corr_names:
            raise ValueError(f"Correlation {c} not in MS ({corr_names})")
        slots.append(corr_names.index(c))
    return names, fid, fnames[fid], freq, slots


# =====================================================================
# READ
# =====================================================================

def open_field(ms_file, field_id, data_column):
    ds_all = xds_from_ms(ms_file, columns=[data_column, "FLAG", "UVW", "ANTENNA1", "ANTENNA2",
                                           "SCAN_NUMBER", "TIME"],
                         taql_where=f"FIELD_ID=={field_id} AND ANTENNA1!=ANTENNA2",
                         group_cols=["DATA_DESC_ID"])
    if len(ds_all) != 1:
        raise RuntimeError(f"Field spans {len(ds_all)} DATA_DESC_IDs; split per SPW first")
    ds = ds_all[0]
    a1, a2, scan, time, uvw = dask.compute(ds.ANTENNA1.data, ds.ANTENNA2.data, ds.SCAN_NUMBER.data,
                                           ds.TIME.data, ds.UVW.data)
    return ds, a1.astype(np.int32), a2.astype(np.int32), scan, time, np.asarray(uvw)


def read_chunk(ds, data_column, lo, hi, slots, memory_fraction):
    """Amplitude (row, chan, corr) float32, NaN where flagged."""
    data_col, flag_col = getattr(ds, data_column).data, ds.FLAG.data
    n_rows = data_col.shape[0]
    bytes_per_row = (hi - lo) * data_col.shape[2] * 9 * 3      # complex + bool, a few copies in flight
    block = int(np.clip(available_memory_bytes() * memory_fraction / bytes_per_row, 1000, 500000))
    out = np.empty((n_rows, hi - lo, len(slots)), dtype=np.float32)
    for r0 in range(0, n_rows, block):
        r1 = min(r0 + block, n_rows)
        d, f = dask.compute(data_col[r0:r1, lo:hi, :], flag_col[r0:r1, lo:hi, :])
        a = np.abs(d[..., slots]).astype(np.float32)
        a[f[..., slots] | ~np.isfinite(a)] = np.nan
        out[r0:r1] = a
    return out


def verdict_windows(scan, time, time_chunk):
    """Window id per row; each scan split into ~time_chunk s pieces. Returns ids and {id: (scan, t0, t1)}."""
    win = np.zeros(len(scan), dtype=np.int32)
    ranges = {}
    k = 0
    for s in np.unique(scan):
        sel = scan == s
        t0, t1 = time[sel].min(), time[sel].max()
        n = 1 if time_chunk <= 0 else max(1, int(round((t1 - t0) / time_chunk)))
        edges = np.linspace(t0, t1, n + 1)
        idx = np.clip(np.searchsorted(edges, time[sel], side='right') - 1, 0, n - 1)
        win[sel] = k + idx
        for j in range(n):
            ranges[k + j] = (int(s), edges[j] - 1.0, edges[j + 1] + 1.0)   # pad 1 s for flagdata edges
        k += n
    return win, ranges


# =====================================================================
# CELL STATISTICS
# =====================================================================

def pack_key(tw, iu, iv):
    return (tw.astype(np.int64) * KEY_SPAN + (iu + KEY_OFF)) * KEY_SPAN + (iv + KEY_OFF)


def unpack_key(key):
    iv = key % KEY_SPAN - KEY_OFF
    iu = (key // KEY_SPAN) % KEY_SPAN - KEY_OFF
    return key // KEY_SPAN // KEY_SPAN, iu, iv


def cell_table(key, amp, bl, r):
    """
    Per cell, each baseline counted once: centre = median of per-baseline medians, so a bad
    baseline that dominates a sparse cell cannot set its own reference. scale = larger of the
    typical within-baseline MAD (noise) and the spread of baseline medians (sky gradient
    across the cell, which would otherwise give false outliers on short baselines).
    """
    df = pd.DataFrame({'key': key, 'amp': amp, 'bl': bl, 'r': r})
    g = df.groupby(['key', 'bl'], sort=False)
    cb = pd.DataFrame({'n': g.size(), 'med': g['amp'].median(), 'r': g['r'].mean()})
    dev = (df['amp'] - pd.MultiIndex.from_frame(df[['key', 'bl']]).map(cb['med'])).abs()
    cb['mad'] = 1.4826 * dev.groupby([df['key'], df['bl']]).median()   # within-baseline scatter
    cb = cb.reset_index()
    gk = cb.groupby('key', sort=False)
    tab = pd.DataFrame({'n': gk['n'].sum(), 'nbl': gk.size(), 'med': gk['med'].median(),
                        'r': gk['r'].mean(), 'mad_in': gk['mad'].median()})
    spread = (cb['med'] - cb['key'].map(tab['med'])).abs().groupby(cb['key']).median()
    tab['mad'] = np.maximum(tab['mad_in'], 1.4826 * spread)            # between-baseline scatter
    return tab


def robust_poly_fit(x, y, degree, clip_sigma, max_iter=10):
    """Polyfit, iteratively dropping points above the fit (contamination only raises MAD)."""
    keep = np.isfinite(x) & np.isfinite(y)
    for _ in range(max_iter):
        if keep.sum() <= degree + 1:
            break
        poly = np.poly1d(np.polyfit(x[keep], y[keep], degree))
        res = y - poly(x)
        c = np.median(res[keep])
        s = 1.4826 * np.median(np.abs(res[keep] - c))
        new = keep & ((res - c) <= clip_sigma * max(s, 1e-6))
        if np.array_equal(new, keep):
            break
        keep = new
    return poly


def analyse_corr(amp, u, v, r, bl, tw, args):
    """
    amp, u, v, r, bl, tw flat over valid samples of one chunk and correlation.
    Returns z per sample (NaN = untested) and the finest-level cell table for plots.
    """
    n = len(amp)
    levels = args.max_coarsen + 1
    keys, tabs, ok = [], [], np.zeros((levels, n), dtype=bool)
    for lvl in range(levels):
        size = args.cell_lambda * 2 ** lvl
        k = pack_key(tw, np.floor(u / size).astype(np.int64), np.floor(v / size).astype(np.int64))
        t = cell_table(k, amp, bl, r)
        good = (t['n'] >= args.min_samples) & (t['nbl'] >= args.min_baselines)
        ok[lvl] = pd.Series(k).map(good).to_numpy(dtype=bool)
        keys.append(k)
        tabs.append(t)
    tested = ok.any(axis=0)
    level = np.argmax(ok, axis=0)                                         # finest usable level

    # radial reference: log MAD vs log |uv| over usable cells of all levels
    usable = pd.concat([t[(t['n'] >= args.min_samples) & (t['nbl'] >= args.min_baselines)] for t in tabs])
    usable = usable[(usable['mad'] > 0) & (usable['r'] > 0)]
    if len(usable) <= args.radial_degree + 2:
        return np.full(n, np.nan), tabs[0], None
    fit = robust_poly_fit(np.log10(usable['r'].to_numpy()), np.log10(usable['mad'].to_numpy()),
                          args.radial_degree, args.radial_clip_sigma)

    centre = np.full(n, np.nan)
    scale = np.full(n, np.nan)
    for lvl, (k, t) in enumerate(zip(keys, tabs)):
        sel = tested & (level == lvl)
        if not sel.any():
            continue
        ref = 10 ** fit(np.log10(np.maximum(t['r'].to_numpy(), 1e-3)))
        t['ref'] = ref
        t['contam'] = t['mad'] > args.mad_cap * ref                      # RFI common to the cell inflates MAD
        t['scale'] = np.where(t['contam'], ref, np.maximum(t['mad'], args.mad_floor * ref))
        t['centre'] = t['med']
        _repair_centres(t, args)                                          # contaminated cells vs neighbours
        centre[sel] = pd.Series(k[sel]).map(t['centre']).to_numpy()
        scale[sel] = pd.Series(k[sel]).map(t['scale']).to_numpy()
    z = (amp - centre) / scale
    return z, tabs[0], fit


def _repair_centres(t, args):
    """A contaminated cell's median can itself be RFI; replace it by the median of clean neighbours."""
    clean = t.index[~t['contam']]
    med = t['med']
    for key in t.index[t['contam']]:
        tw, iu, iv = unpack_key(np.int64(key))
        nb = [pack_key(np.int64(tw), np.int64(iu + du), np.int64(iv + dv))
              for du in (-1, 0, 1) for dv in (-1, 0, 1) if du or dv]
        nb = [k for k in nb if k in clean]
        if not nb:
            continue
        m_nb = np.median(med.loc[nb].to_numpy())
        if abs(med.loc[key] - m_nb) > args.centre_sigma * t.at[key, 'ref']:
            t.at[key, 'centre'] = m_nb


# =====================================================================
# PLOTS
# =====================================================================

def plot_chunk(chunk_num, lo, hi, freq_ghz, samp, cells, fits, args, title, path):
    """
    samp: dict of flat arrays (r, amp, t, u, v, z, flagged_row) over both correlations.
    Red = sample in a flagged baseline-window, orange = outlier left in place.
    """
    r, amp, t, z, fl = samp['r'], samp['amp'], samp['t'], samp['z'], samp['flagged']
    out = np.isfinite(z) & ((np.abs(z) if args.outlier_mode == 'both' else z) > args.sigma_threshold)
    rng = np.random.default_rng(0)

    def sub(mask):
        idx = np.where(mask)[0]
        return idx if len(idx) <= args.plot_max_points else rng.choice(idx, args.plot_max_points, replace=False)

    fig, ax = plt.subplots(2, 2, figsize=(16, 12))
    for a, x, xl in ((ax[0, 0], r, 'uv distance [λ]'), (ax[0, 1], (t - t.min()) / 3600, 'hours')):
        ok = np.isfinite(amp)
        a.hist2d(x[ok], amp[ok], bins=(400, 300), cmap='Greys', norm=LogNorm(), rasterized=True)
        i = sub(fl)
        a.plot(x[i], amp[i], ',', color='#c62828', alpha=0.5, rasterized=True)
        i = sub(out & ~fl)
        a.plot(x[i], amp[i], '.', ms=1, color='#e0702a', rasterized=True)
        a.set_xlabel(xl)
        a.set_ylabel('amplitude')
    if fits:
        rr = np.logspace(np.log10(max(np.nanmin(r[r > 0]), 1)), np.log10(np.nanmax(r)), 100)
        for f in fits:
            ax[0, 0].plot(rr, np.nanmedian(amp) + args.sigma_threshold * 10 ** f(np.log10(rr)),
                          '-', color='#2a6fdb', lw=0.8)                  # indicative threshold scale
    ax[0, 0].set_title('amp vs uv; red flagged baseline-windows, orange unflagged outliers, '
                       'blue median + sigma x radial MAD', fontsize=9)
    ax[0, 1].set_title('amp vs time', fontsize=9)

    # uv-plane maps from the finest-level cells (folded half plane)
    tab = pd.concat(cells)
    _, iu, iv = unpack_key(tab.index.to_numpy(dtype=np.int64))
    uc, vc = (iu + 0.5) * args.cell_lambda, (iv + 0.5) * args.cell_lambda
    frac = pd.Series(out).groupby(samp['key0']).mean().reindex(tab.index).to_numpy()
    s0 = ax[1, 0].scatter(uc, vc, c=frac, s=2, marker='s', cmap='magma_r', vmin=0,
                          vmax=max(0.05, np.nanpercentile(frac, 99)), rasterized=True)
    fig.colorbar(s0, ax=ax[1, 0]).set_label('outlier fraction per cell')
    ratio = (tab['mad'] / tab['ref']).to_numpy() if 'ref' in tab else np.full(len(tab), np.nan)
    s1 = ax[1, 1].scatter(uc, vc, c=ratio, s=2, marker='s', cmap='RdBu_r', vmin=0, vmax=2 * args.mad_cap,
                          rasterized=True)
    fig.colorbar(s1, ax=ax[1, 1]).set_label('cell MAD / radial fit (>mad-cap = contaminated)')
    for a, tl in ((ax[1, 0], 'outlier fraction'), (ax[1, 1], 'cell scale vs radial reference')):
        a.set_xlabel('u [λ]')
        a.set_ylabel('v [λ] (folded, v ≥ 0)')
        a.set_aspect('equal', adjustable='datalim')
        a.set_title(tl, fontsize=9)
    fig.suptitle(f"{title}\nchunk {chunk_num}  ch {lo}-{hi - 1}  {freq_ghz:.3f} GHz", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


def plot_summary(frac_bw, flag_bw, bl_names, win_labels, chunk_freq, chunk_flag, chunk_tested, title, path,
                 frac_thresh, max_rows=80):
    """Baseline x window: max outlier fraction over chunks, and number of chunks flagged; band summary."""
    # only baselines flagged somewhere or close to it, worst first, at most max_rows
    score = flag_bw.sum(axis=1) + frac_bw.max(axis=1)
    rows = np.where((flag_bw.sum(axis=1) > 0) | (frac_bw.max(axis=1) > 0.5 * frac_thresh))[0]
    rows = rows[np.argsort(-score[rows])][:max_rows]
    if len(rows) == 0:
        rows = np.argsort(-score)[:10]
    bl_names = [bl_names[i] for i in rows]
    fig = plt.figure(figsize=(18, 5 + 0.15 * len(rows)))
    gs = fig.add_gridspec(2, 2, height_ratios=[max(4, 0.15 * len(rows)), 2])
    for k, (m, lab, cmap) in enumerate(((frac_bw[rows], 'max outlier fraction over chunks', 'magma_r'),
                                        (flag_bw[rows], 'chunks flagged', 'Reds'))):
        a = fig.add_subplot(gs[0, k])
        im = a.imshow(m, aspect='auto', cmap=cmap, interpolation='nearest', vmin=0)
        a.set_yticks(range(len(bl_names)))
        a.set_yticklabels(bl_names, fontsize=6)
        a.set_xticks(range(len(win_labels)))
        a.set_xticklabels(win_labels, rotation=90, fontsize=5)
        fig.colorbar(im, ax=a, fraction=0.03).set_label(lab)
    a = fig.add_subplot(gs[1, :])
    a.plot(chunk_freq, 100 * chunk_flag, 'o-', color='#c62828', ms=3, label='newly flagged %')
    a.plot(chunk_freq, 100 * (1 - chunk_tested), 's-', color='#555555', ms=3, label='untested % (sparse cells)')
    a.set_xlabel('frequency [GHz]')
    a.legend(fontsize=8, frameon=False)
    a.grid(True, color='#e6e6e6')
    fig.suptitle(f'{title}\nbaselines flagged or within 2x of the fraction threshold', fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


# =====================================================================
# MAIN
# =====================================================================

def main():
    args = parse_arguments()
    global ENABLE_PRINTING
    ENABLE_PRINTING = not args.no_printing
    corr_list = [c.strip().upper() for c in args.correlations.split(',') if c.strip()]
    bad = [c for c in corr_list if c not in ('XX', 'YY')]
    if bad:
        raise ValueError(f"{bad}: cross hands rotate with parallactic angle in the feed frame")

    ant_names, field_id, field_name, chan_freq, slots = load_metadata(args.ms_file, args.field, corr_list)
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    tag = f'{scrub_name(field_name)}_{stamp}'
    os.makedirs(args.log_dir, exist_ok=True)
    os.makedirs(args.save_dir, exist_ok=True)
    logging.basicConfig(filename=os.path.join(args.log_dir, f'uvgrid-flagger_{tag}{args.output_suffix}.log'),
                        level=logging.INFO, format='[%(asctime)s] %(message)s',
                        datefmt='%Y-%m-%d %H:%M:%S', filemode='w', force=True)
    log("=" * 70)
    log("UV-CELL FLAGGER")
    log("=" * 70)
    for k, v in sorted(vars(args).items()):
        log(f"  {k}: {v}")

    ds, a1, a2, scan, time, uvw = open_field(args.ms_file, field_id, args.data_column)
    pairs = np.stack([np.minimum(a1, a2), np.maximum(a1, a2)], axis=1)
    baselines, row_bl = np.unique(pairs, axis=0, return_inverse=True)
    row_bl = row_bl.ravel().astype(np.int32)
    bl_names = [f"{ant_names[i]}&{ant_names[j]}" for i, j in baselines]
    win, win_ranges = verdict_windows(scan, time, args.time_chunk)
    n_win = len(win_ranges)
    win_labels = [f"s{win_ranges[k][0]}w{k}" for k in range(n_win)]
    cell_tw = (np.zeros(len(time), dtype=np.int64) if args.cell_time_window <= 0
               else ((time - time.min()) // args.cell_time_window).astype(np.int64))
    log(f"{len(time):,} rows, {len(baselines)} baselines, {len(np.unique(scan))} scans, "
        f"{n_win} verdict windows")

    n_chan = len(chan_freq)
    starts = list(range(0, n_chan, args.channel_group_size))
    if args.num_chunks:
        starts = starts[:args.num_chunks]
    if args.plot_chunks == 'auto':
        plot_set = set(np.linspace(0, len(starts) - 1, min(4, len(starts))).round().astype(int))
    elif args.plot_chunks == 'all':
        plot_set = set(range(len(starts)))
    elif args.plot_chunks == 'none':
        plot_set = set()
    else:
        plot_set = {int(x) for x in args.plot_chunks.split(',')}

    flag_path = f'uvgrid_flags{args.output_suffix}.txt'
    if os.path.exists(flag_path):                                        # keep the previous file
        shutil.move(flag_path, flag_path.replace('.txt', f'_{stamp}.txt'))
    open(flag_path, 'w').close()

    frac_bw = np.zeros((len(baselines), n_win))                          # max outlier fraction over chunks
    flag_bw = np.zeros((len(baselines), n_win), dtype=int)               # chunks flagged
    chunk_flag, chunk_tested, chunk_freq = [], [], []
    title = f"{os.path.basename(args.ms_file.rstrip('/'))}  {field_name}  {args.data_column}"

    for ci, lo in enumerate(starts):
        hi = min(lo + args.channel_group_size, n_chan)
        nu = chan_freq[lo:hi]
        amp3 = read_chunk(ds, args.data_column, lo, hi, slots, args.memory_fraction)
        valid_any = np.isfinite(amp3)
        chunk_freq.append(nu.mean() / 1e9)
        if not valid_any.any():
            chunk_flag.append(0.0)
            chunk_tested.append(np.nan)
            log(f"chunk {ci} ch {lo}-{hi - 1}: fully flagged, skipped")
            continue

        # uv per (row, chan) in wavelengths, folded to v >= 0 (|V| is Hermitian-symmetric)
        u = uvw[:, 0:1] * nu[None, :] / C_LIGHT
        v = uvw[:, 1:2] * nu[None, :] / C_LIGHT
        neg = (v < 0) | ((v == 0) & (u < 0))
        u, v = np.where(neg, -u, u), np.where(neg, -v, v)
        r = np.hypot(u, v)

        n_test = np.zeros((len(baselines), n_win))
        n_out = np.zeros((len(baselines), n_win))
        n_sev = np.zeros((len(baselines), n_win))
        plot_samp, plot_cells, plot_fits = [], [], []
        tested_tot, valid_tot = 0, 0
        for j in range(len(slots)):
            a = amp3[..., j]
            m = np.isfinite(a)
            rows = np.broadcast_to(np.arange(a.shape[0])[:, None], a.shape)[m]
            z, cells0, fit = analyse_corr(a[m], u[m], v[m], r[m], row_bl[rows], cell_tw[rows], args)
            t = np.isfinite(z)
            zz = np.abs(z) if args.outlier_mode == 'both' else z
            o = t & (zz > args.sigma_threshold)
            sv = t & (zz > args.point_sigma_threshold)
            idx = (row_bl[rows], win[rows])
            np.add.at(n_test, idx, t)                                    # tally per baseline-window
            np.add.at(n_out, idx, o)
            np.add.at(n_sev, idx, sv)
            tested_tot += t.sum()
            valid_tot += m.sum()
            if ci in plot_set:
                k0 = pack_key(cell_tw[rows], np.floor(u[m] / args.cell_lambda).astype(np.int64),
                              np.floor(v[m] / args.cell_lambda).astype(np.int64))
                plot_samp.append(dict(r=r[m], amp=a[m], t=time[rows], z=z, rows=rows, key0=k0))
                plot_cells.append(cells0)
                if fit is not None:
                    plot_fits.append(fit)

        with np.errstate(invalid='ignore', divide='ignore'):
            frac = np.where(n_test > 0, n_out / n_test, 0.0)
        hit = ((n_test >= args.min_verdict_samples) & (frac > args.outlier_fraction_threshold))
        if args.point_outlier_min_count > 0:
            hit |= n_sev >= args.point_outlier_min_count
        frac_bw = np.maximum(frac_bw, frac)
        flag_bw += hit
        rows_flagged = hit[row_bl, win]
        chunk_flag.append(np.isfinite(amp3[rows_flagged]).sum() / max(valid_any.sum(), 1))
        chunk_tested.append(tested_tot / max(valid_tot, 1))

        with open(flag_path, 'a') as f:                                  # basedflagger format
            for b, w in zip(*np.where(hit)):
                s, t0, t1 = win_ranges[w]
                why = ('FRAC' if frac[b, w] > args.outlier_fraction_threshold else '') + \
                      ('POINT' if n_sev[b, w] >= max(args.point_outlier_min_count, 1) else '')
                f.write(f"mode='manual' antenna='{bl_names[b]}' spw='0:{lo}~{hi - 1}' scan='{s}' "
                        f"timerange='{casa_time(t0)}~{casa_time(t1)}' "
                        f"reason='UVGRID_CHUNK_{ci}_SCAN{s}_W{w}_{why}'\n")
        log(f"chunk {ci} ch {lo}-{hi - 1} ({nu.mean() / 1e9:.3f} GHz): tested {100 * chunk_tested[-1]:.1f}%, "
            f"{hit.sum()} baseline-windows flagged ({100 * chunk_flag[-1]:.2f}% of unflagged data)")

        if ci in plot_set and plot_samp:
            samp = {k: np.concatenate([s[k] for s in plot_samp]) for k in ('r', 'amp', 't', 'z', 'key0')}
            samp['flagged'] = rows_flagged[np.concatenate([s['rows'] for s in plot_samp])]
            plot_chunk(ci, lo, hi, nu.mean() / 1e9, samp, plot_cells, plot_fits, args, title,
                       os.path.join(args.save_dir, f'uvgrid_{tag}_chunk{ci:03d}{args.output_suffix}.png'))

    plot_summary(frac_bw, flag_bw, bl_names, win_labels, np.array(chunk_freq), np.array(chunk_flag),
                 np.array(chunk_tested, dtype=float), title,
                 os.path.join(args.save_dir, f'uvgrid_{tag}_summary{args.output_suffix}.png'),
                 args.outlier_fraction_threshold)
    log(f"Flag commands in {flag_path}; apply with flagdata(vis, mode='list', inpfile='{flag_path}')")
    log("Done")


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        log(f"ERROR: {exc}")
        raise
