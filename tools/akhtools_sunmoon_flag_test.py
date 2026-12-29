#!/usr/bin/env python3
# andrew.hughes@physics.ox.ac.uk

"""
Show which visibilities a Sun / Moon flagger would remove. Never modifies the MS.

Method. Per body, every visibility on a baseline shorter than MAX_BASELINE_M is
phase-rotated to the body's position at its integration and averaged per cell
(baseline x WINDOW_S x SUBBAND_MHZ). The body adds up coherently; the target
field and noise wash out. The same is done towards N_CONTROL directions at the
same separation from the field but away from the body, which see everything
except the body. A cell's statistic is

    P = |S_body|^2 / mean |S_control|^2

Each control scored the same way against the other controls gives the
distribution of P without the body, from this data (bright diffuse emission
makes it far wider than the F(2, 2 N_CONTROL) of pure noise). A cell is
flagged when P is above its 1 - ALPHA point, and never below the F value.
Cells are untested when the body is below HORIZON_DEG, fewer than MIN_SAMPLES
samples are unflagged, or a source at the phase centre would pass through the
average at more than LEAK_MAX.

Stokes I = (XX + YY) / 2, unweighted, a sample counts when neither hand is
flagged. The opposite rotation sign is tested too: it should find little; if it
finds more than the true sign, the phase convention is reversed.

Outputs, in OUT_DIR under the current working directory

    akhtools_sunmoon_removed_<field>.png
        |I| against uv distance and time (grey, log density), the samples that
        would be removed in red; one row each for Sun, Moon and Sun + Moon
    akhtools_sunmoon_cells_<field>.png
        P per tested cell against baseline length, per body, with the threshold
        and the opposite-sign check
    akhtools_sunmoon_<field>_<timestamp>.log

All inputs are globals in the CONFIGURATION block below. Edit them and run
    python akhtools_sunmoon_flag_test.py
"""

import warnings
import os

warnings.filterwarnings('ignore')
os.environ['PYTHONWARNINGS'] = 'ignore'

import logging
import re
import time as timer
from datetime import datetime

import numpy as np
import dask
from daskms import xds_from_ms, xds_from_table
from astropy import units as u
from astropy.time import Time
from astropy.coordinates import SkyCoord, EarthLocation, AltAz, get_body, solar_system_ephemeris

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm


# =====================================================================
# CONFIGURATION (edit here)
# =====================================================================

# Input
MS_FILE = '1780433330-sdp-l0_2026-06-18T14-28-58_j6E_1024ch.ms'
FIELD = 'SS433'                   # field ID (int) or name; None uses the first field
DATA_COLUMN = 'CORRECTED_DATA'

# Bodies and cells
BODIES = ('Sun', 'Moon')
MAX_BASELINE_M = 1000.0           # longer baselines resolve both bodies out and are not read
WINDOW_S = 120.0                  # cell length in time, within each scan
SUBBAND_MHZ = 8.0                 # cell width in frequency
HORIZON_DEG = 0.0                 # body below this altitude: its cells are untested

# Test
N_CONTROL = 8                     # control directions per body
CONTROL_AVOID_DEG = 30.0          # controls spread over position angles this far either side of the body
MIN_SAMPLES = 20                  # unflagged samples a cell needs
LEAK_MAX = 0.2                    # cells passing a phase-centre source above this fraction: untested
ALPHA = 1e-6                      # flag cells with p below this

# Reading and plots
READ_SUBBANDS = 8                 # sub-bands read from the MS at once (memory)
EPHEMERIS_STEP_S = 60.0           # body positions computed on this grid, then interpolated
PLOT_MAX_POINTS = 2000000         # samples drawn for the plots

# Output
OUT_DIR = 'SUNMOON_FLAG_TEST/'    # plots and logs from this tool, kept apart from the pipeline's
PRINTING = True                   # False logs to file only

C_LIGHT = 299792458.0             # m/s
CORR_TYPE_NAMES = {9: 'XX', 10: 'XY', 11: 'YX', 12: 'YY'}


# =====================================================================
# UTILITIES
# =====================================================================

def log(message=""):
    """Timestamped line to the screen (if PRINTING) and always to the log file."""
    logging.info(message)
    if PRINTING:
        print(f"[{datetime.now():%Y-%m-%d %H:%M:%S}] {message}" if message else "", flush=True)


def scrub_name(name):
    return re.sub(r'[^A-Za-z0-9_.+-]', '_', str(name))


def _decode(values):
    return np.array([v.decode() if isinstance(v, (bytes, np.bytes_)) else str(v) for v in values])


def load_metadata():
    """Field id and name, channel frequencies, XX/YY slots, phase centre (rad), antenna positions (m)."""
    fld = xds_from_table(f"{MS_FILE}::FIELD", columns=["NAME", "PHASE_DIR"])[0]
    spw = xds_from_table(f"{MS_FILE}::SPECTRAL_WINDOW", columns=["CHAN_FREQ"])[0]
    pol = xds_from_table(f"{MS_FILE}::POLARIZATION", columns=["CORR_TYPE"])[0]
    ant = xds_from_table(f"{MS_FILE}::ANTENNA", columns=["POSITION"])[0]
    names, pdir, freq, ctype, pos = dask.compute(fld.NAME.data, fld.PHASE_DIR.data, spw.CHAN_FREQ.data,
                                                 pol.CORR_TYPE.data, ant.POSITION.data)
    names = _decode(names)
    if FIELD is None:
        fid = 0
    elif str(FIELD).isdigit():
        fid = int(FIELD)
    elif FIELD in names:
        fid = list(names).index(FIELD)
    else:
        raise ValueError(f"Field {FIELD} not in {list(names)}")
    corr = [CORR_TYPE_NAMES.get(int(c), str(c)) for c in np.atleast_2d(ctype)[0]]
    ra0, dec0 = np.asarray(pdir)[fid, 0]
    return fid, names[fid], np.atleast_2d(freq)[0], [corr.index('XX'), corr.index('YY')], ra0, dec0, np.asarray(pos)


def joined(parts):
    """Per-span lists of arrays joined into one array per key."""
    return {k: np.concatenate(v) if v else np.array([]) for k, v in parts.items()}


def windows(scan, time):
    """Cell id in time per row: WINDOW_S pieces from the start of each scan."""
    idx = np.zeros(len(time), dtype=np.int64)
    for s in np.unique(scan):
        sel = scan == s
        idx[sel] = np.floor((time[sel] - time[sel].min()) / WINDOW_S)
    _, win = np.unique(np.stack([scan, idx], axis=1), axis=0, return_inverse=True)
    return win.ravel()


# =====================================================================
# GEOMETRY
# =====================================================================

def body_track(body, times, ra0, dec0, loc):
    """(l, m, n, altitude deg) of the body relative to the field per row, and the separation range (deg)."""
    tg = np.arange(times.min(), times.max() + EPHEMERIS_STEP_S, EPHEMERIS_STEP_S)
    t = Time(tg / 86400.0, format='mjd', scale='utc')
    with solar_system_ephemeris.set('builtin'):
        b = get_body(body.lower(), t, loc)                               # topocentric: Moon parallax up to ~1 deg
    f = SkyCoord(ra0 * u.rad, dec0 * u.rad, frame='fk5').transform_to(b.frame)   # field in the body's frame
    ra, dec, fra, fdec = b.ra.rad, b.dec.rad, f.ra.rad, f.dec.rad
    dra = ra - fra
    l = np.cos(dec) * np.sin(dra)
    m = np.sin(dec) * np.cos(fdec) - np.cos(dec) * np.sin(fdec) * np.cos(dra)
    n = np.sin(dec) * np.sin(fdec) + np.cos(dec) * np.cos(fdec) * np.cos(dra)
    alt = b.transform_to(AltAz(obstime=t, location=loc)).alt.deg
    sep = np.degrees(np.arccos(np.clip(n, -1, 1)))
    return [np.interp(times, tg, x) for x in (l, m, n, alt)] + [(sep.min(), sep.max())]


def delays(uvw, l, m, n):
    """Geometric delay (s) of direction (l, m, n) relative to the phase centre, per row."""
    return (uvw[:, 0] * l + uvw[:, 1] * m + uvw[:, 2] * (n - 1)) / C_LIGHT


def cell_sum(I, w, tau, nu, cell, n_cell):
    """Sum of w * I rotated to the direction with delay tau, per cell."""
    x = (w * I * np.exp(2j * np.pi * tau[:, None] * nu[None, :])).ravel()  # undoes the MS's e^{-2 pi i nu tau}
    return np.bincount(cell, x.real, n_cell) + 1j * np.bincount(cell, x.imag, n_cell)


# =====================================================================
# PLOTS
# =====================================================================

def plot_removed(bg, removed, fractions, title, path):
    fig, ax = plt.subplots(len(removed), 2, figsize=(16, 4.5 * len(removed)), squeeze=False)
    top = 1.5 * np.percentile(bg['amp'], 99.9) if len(bg['amp']) else 1.0
    for i, case in enumerate(removed):
        for j, (key, xl) in enumerate((('uv', 'uv distance [λ]'), ('t', 'hours'))):
            a = ax[i, j]
            if len(bg['amp']):
                a.hist2d(bg[key], bg['amp'], bins=(300, 200), range=[[bg[key].min(), bg[key].max()], [0, top]],
                         cmap='Greys', norm=LogNorm(), rasterized=True)
            r = removed[case]
            a.scatter(r[key], r['amp'], s=0.5, color='#c62828', linewidths=0, rasterized=True)
            a.set_ylim(0, top)
            a.set_xlabel(xl)
            a.set_ylabel(f'|I|, baselines < {MAX_BASELINE_M:g} m')
        ax[i, 0].set_title(f'{case}: {fractions[case]:.2%} of unflagged data removed (red)', fontsize=10)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


def plot_cells(cells, p_thr, title, path):
    fig, ax = plt.subplots(1, len(cells), figsize=(8 * len(cells), 5), squeeze=False)
    for a, (body, c) in zip(ax[0], cells.items()):
        fl = c['flag'].astype(bool)
        a.scatter(c['len'], c['P_mirror'], s=1, color='#4fc3f7', label='opposite sign (convention check)',
                  rasterized=True)
        a.scatter(c['len'][~fl], c['P'][~fl], s=1, color='#555555', label='kept', rasterized=True)
        a.scatter(c['len'][fl], c['P'][fl], s=2, color='#c62828', label='flagged', rasterized=True)
        a.axhline(p_thr, color='k', ls=':', lw=1, label=f'F(2, {2 * N_CONTROL}) at p = {ALPHA:g}')
        a.axhline(c['thr'], color='k', ls='--', lw=1, label='threshold from control directions')
        a.set_yscale('log')
        a.set_xlabel('baseline length [m]')
        a.set_ylabel(f'power towards {body} / mean over controls')
        a.set_title(f'{body}: {fl.sum()} of {len(fl)} tested cells flagged', fontsize=10)
        a.legend(fontsize=8, markerscale=6, loc='upper right')
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


# =====================================================================
# MAIN
# =====================================================================

def main():
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    fid, fname, freq, slots, ra0, dec0, pos = load_metadata()
    tag = scrub_name(fname)
    os.makedirs(OUT_DIR, exist_ok=True)
    logging.basicConfig(filename=os.path.join(OUT_DIR, f'akhtools_sunmoon_{tag}_{stamp}.log'), level=logging.INFO,
                        format='[%(asctime)s] %(message)s', datefmt='%Y-%m-%d %H:%M:%S', filemode='w', force=True)
    log("=" * 70)
    log("SUN / MOON FLAG TEST")
    log("=" * 70)
    for k in ('MS_FILE', 'FIELD', 'DATA_COLUMN', 'BODIES', 'MAX_BASELINE_M', 'WINDOW_S', 'SUBBAND_MHZ',
              'HORIZON_DEG', 'N_CONTROL', 'CONTROL_AVOID_DEG', 'MIN_SAMPLES', 'LEAK_MAX', 'ALPHA'):
        log(f"  {k}: {globals()[k]}")

    ds_all = xds_from_ms(MS_FILE, columns=[DATA_COLUMN, "FLAG", "UVW", "ANTENNA1", "ANTENNA2", "TIME", "SCAN_NUMBER"],
                         taql_where=f"FIELD_ID=={fid} AND ANTENNA1!=ANTENNA2", group_cols=["DATA_DESC_ID"])
    if len(ds_all) != 1:
        raise RuntimeError(f"Field spans {len(ds_all)} DATA_DESC_IDs; split per SPW first")
    ds = ds_all[0]
    a1, a2, time, scan, uvw = dask.compute(ds.ANTENNA1.data, ds.ANTENNA2.data, ds.TIME.data,
                                           ds.SCAN_NUMBER.data, ds.UVW.data)
    rows = np.where(np.linalg.norm(pos[a2] - pos[a1], axis=1) < MAX_BASELINE_M)[0]
    a1, a2, time, scan, uvw = (np.asarray(x)[rows] for x in (a1, a2, time, scan, uvw))
    bls, bl_of_row = np.unique(np.stack([a1, a2], axis=1), axis=0, return_inverse=True)
    bl_len = np.linalg.norm(pos[bls[:, 1]] - pos[bls[:, 0]], axis=1)
    win = windows(scan, time)
    n_bl, n_win = len(bls), int(win.max()) + 1
    row_bw = bl_of_row.ravel() * n_win + win
    log(f"Field {fname}: {len(rows):,} rows on {n_bl} baselines < {MAX_BASELINE_M:g} m, {n_win} time windows, "
        f"{len(freq)} channels")

    # body tracks; directions per body: [body, opposite sign, controls...]
    loc = EarthLocation.from_geocentric(*pos.mean(axis=0), unit=u.m)
    phi = np.radians(np.linspace(CONTROL_AVOID_DEG, 360.0 - CONTROL_AVOID_DEG, N_CONTROL))
    tracks = {}
    for body in BODIES:
        l, m, n, alt, (s0, s1) = body_track(body, time, ra0, dec0, loc)
        up = alt >= HORIZON_DEG
        tb = delays(uvw, l, m, n)
        taus = [tb, -tb] + [delays(uvw, l * np.cos(p) - m * np.sin(p), l * np.sin(p) + m * np.cos(p), n) for p in phi]
        tracks[body] = dict(taus=np.array(taus), up=up)
        log(f"{body}: {s0:.1f}-{s1:.1f} deg from the field, altitude {alt.min():.1f} to {alt.max():.1f} deg, "
            f"above {HORIZON_DEG:g} deg for {up.mean():.0%} of the observation")

    sb_ch = max(1, int(round(SUBBAND_MHZ * 1e6 / abs(freq[1] - freq[0])))) if len(freq) > 1 else 1
    span_ch = sb_ch * READ_SUBBANDS
    p_thr = N_CONTROL * (ALPHA ** (-1.0 / N_CONTROL) - 1)               # F(2, 2K) at p = ALPHA: the lowest threshold
    log(f"Cells: {sb_ch} channels ({sb_ch * abs(freq[1] - freq[0]) / 1e6:.1f} MHz) x {WINDOW_S:g} s")

    cases = list(BODIES) + (['Sun + Moon'] if len(BODIES) > 1 else [])
    data_col, flag_col = getattr(ds, DATA_COLUMN).data, ds.FLAG.data
    uvlen = np.hypot(uvw[:, 0], uvw[:, 1])
    t_h = (time - time.min()) / 3600.0
    p_plot = min(1.0, PLOT_MAX_POINTS / (len(rows) * len(freq)))
    rng = np.random.default_rng(0)
    samp = {k: [] for k in ('uv', 't', 'amp', 'cell')}                 # drawn unflagged samples, for the plots
    res = {b: {k: [] for k in ('P', 'P_mirror', 'tested', 'null')} for b in BODIES}
    cell_nw, cell_len = [], []                                           # per cell: unflagged samples, baseline length
    offset = 0

    for lo in range(0, len(freq), span_ch):
        t0 = timer.perf_counter()
        hi = min(lo + span_ch, len(freq))
        nu = freq[lo:hi]
        d, f = dask.compute(data_col[rows, lo:hi], flag_col[rows, lo:hi])
        I = 0.5 * (d[..., slots[0]] + d[..., slots[1]])
        w = (~(f[..., slots[0]] | f[..., slots[1]]) & np.isfinite(I)).astype(float)
        I = np.where(w > 0, I, 0)
        sb = np.arange(hi - lo) // sb_ch
        n_sb = int(sb.max()) + 1
        cell2d = row_bw[:, None] * n_sb + sb[None, :]
        cell = cell2d.ravel()
        n_cell = n_bl * n_win * n_sb
        cell_nw.append(np.bincount(cell, w.ravel(), n_cell))
        cell_len.append(bl_len[np.arange(n_cell) // (n_win * n_sb)])
        for body in BODIES:
            T, R = tracks[body], res[body]
            if not T['up'].any():
                R['P'].append(np.full(n_cell, np.nan))
                R['P_mirror'].append(np.full(n_cell, np.nan))
                R['tested'].append(np.zeros(n_cell, dtype=bool))
                continue
            wb = w * T['up'][:, None]
            den = np.bincount(cell, wb.ravel(), n_cell)
            with np.errstate(invalid='ignore', divide='ignore'):
                S = np.array([cell_sum(I, wb, tau, nu, cell, n_cell) for tau in T['taus']]) / den
                leak = np.abs(cell_sum(1.0, wb, T['taus'][0], nu, cell, n_cell)) / den
                pc = np.abs(S[2:]) ** 2
                ctrl = pc.mean(axis=0)
                loo = pc / ((pc.sum(axis=0) - pc) / (N_CONTROL - 1))     # each control against the others: the null
            tested = (den >= MIN_SAMPLES) & (leak <= LEAK_MAX) & (ctrl > 0)
            R['P'].append(np.abs(S[0]) ** 2 / ctrl)
            R['P_mirror'].append(np.abs(S[1]) ** 2 / ctrl)
            R['tested'].append(tested)
            R['null'].append(loo[:, tested].ravel())
        ii, jj = np.nonzero((w > 0) & (rng.random(w.shape) < p_plot))
        samp['uv'].append(uvlen[ii] * nu[jj] / C_LIGHT)
        samp['t'].append(t_h[ii])
        samp['amp'].append(np.abs(I[ii, jj]))
        samp['cell'].append(offset + cell2d[ii, jj])
        offset += n_cell
        log(f"  ch {lo}-{hi - 1} ({nu.mean() / 1e9:.3f} GHz) tested [{timer.perf_counter() - t0:.1f} s]")

    # threshold per body from its own control directions, never below the F(2, 2K) value
    log("")
    nw, clen, samp = np.concatenate(cell_nw), np.concatenate(cell_len), joined(samp)
    flags, cells = {}, {}
    for body in BODIES:
        R = joined(res[body])
        tested = R['tested'].astype(bool)
        thr = max(p_thr, np.quantile(R['null'], 1 - ALPHA)) if len(R['null']) else p_thr
        with np.errstate(invalid='ignore'):
            flags[body] = tested & (R['P'] > thr)
            n_mirror = (tested & (R['P_mirror'] > thr)).sum()
        log(f"{body}: threshold P = {thr:.1f} from {len(R['null']):,} control values (F(2, {2 * N_CONTROL}) "
            f"alone gives {p_thr:.1f}); {flags[body].sum()} of {tested.sum()} tested cells flagged, "
            f"opposite sign {n_mirror}")
        if n_mirror > flags[body].sum():
            log(f"WARNING: the opposite rotation sign finds more {body} cells; the phase convention looks reversed")
        cells[body] = dict(len=clen[tested], P=R['P'][tested], P_mirror=R['P_mirror'][tested],
                           flag=flags[body][tested], thr=thr)
    if len(BODIES) > 1:
        flags['Sun + Moon'] = np.logical_or.reduce([flags[b] for b in BODIES])
    fractions = {case: nw[flags[case]].sum() / max(nw.sum(), 1) for case in cases}
    for case in cases:
        log(f"{case}: would remove {fractions[case]:.2%} of the unflagged data on baselines < {MAX_BASELINE_M:g} m")

    title = f"{os.path.basename(MS_FILE.rstrip('/'))}  {fname}  {DATA_COLUMN}"
    sc = samp['cell'].astype(int)
    plot_removed(samp, {case: {k: samp[k][flags[case][sc]] for k in ('uv', 't', 'amp')} for case in cases},
                 fractions, title, os.path.join(OUT_DIR, f'akhtools_sunmoon_removed_{tag}.png'))
    plot_cells(cells, p_thr, title, os.path.join(OUT_DIR, f'akhtools_sunmoon_cells_{tag}.png'))
    log(f"Plots in {OUT_DIR}")
    log("Done")


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        log(f"ERROR: {exc}")
        raise
