#!/usr/bin/env python3
"""
uv-neighbour flagger (pre-imaging, 1GC CORRECTED_DATA, parallel-hand amplitudes).

Samples at the same (u, v, nu) see the same sky, so a baseline should agree with other baselines
passing nearby in the uv plane. Per channel chunk and hand:
  1. each baseline track is cut into short segments (median, MAD, uv centroid in wavelengths);
  2. each segment's reference is its nearest segments from other baselines (KD-tree, one per
     baseline) within max(radius-lambda, radius-frac x |uv|);
  3. samples and segment medians get z against that reference; the scale is the neighbours' noise
     plus the baseline-to-baseline sky spread (shrunk to a radial reference where neighbours are
     few) plus the error of the centre; for segments the sky spread does not average down;
  4. per (baseline, time window) the outlier counts are tested against the array's own outlier
     rate with a binomial test (bad windows cannot set that rate); p < alpha flags the window;
  5. antennas with most baselines flagged are escalated, per chunk and over all chunks.
With --pol-intensity, sqrt(|Q|^2 + |U|^2 + |V|^2) from all four hands is tested as a further hand:
it does not change with parallactic angle or cross-hand phase, so it catches polarised RFI without
flagging real source polarisation.
Writes flagdata commands as basedflagger.py does; never modifies the MS.
"""

import warnings
import os

warnings.filterwarnings('ignore')
os.environ['PYTHONWARNINGS'] = 'ignore'

import argparse
import hashlib
import json
import logging
import multiprocessing as mp
import re
import resource
import shutil
import time as timer
from datetime import datetime, timedelta

import numpy as np
import pandas as pd
import psutil
import dask
from daskms import xds_from_ms, xds_from_table
from scipy.spatial import cKDTree
from scipy.optimize import minimize
from scipy.special import expit, logit
from scipy.stats import binom, chi2

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D

C_LIGHT = 299792458.0
CORR_TYPE_NAMES = {9: 'XX', 10: 'XY', 11: 'YX', 12: 'YY'}
POL_HANDS = ('XX', 'XY', 'YX', 'YY')  # read for the polarised amplitude
POL_LABEL = 'pol'                    # its name in plots
P0_FLOOR = 1e-6                      # array outlier rate never taken below this (empty tails)
P0_CONFIDENCE = 0.95                 # p0 taken as this upper confidence bound (sparse counts)
MAD_EFFICIENCY = 0.37                # Gaussian efficiency of the MAD: dof per neighbour of a MAD variance
REF_MIN_BASELINES = 8                # neighbourhoods used for the radial reference of the segment scale


def parse_arguments():
    p = argparse.ArgumentParser(description='uv-neighbour amplitude flagger',
                                formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    p.add_argument('ms_file', help='Measurement set')
    p.add_argument('field', help='Field ID or name')

    g = p.add_argument_group('data')
    g.add_argument('--data-column', default='CORRECTED_DATA')
    g.add_argument('--correlations', default='XX,YY',
                   help='Parallel hands only; feed-frame cross hands rotate with parallactic angle')
    g.add_argument('--pol-intensity', action='store_true',
                   help='Also test sqrt(|Q|^2+|U|^2+|V|^2) from XX, XY, YX, YY (parallactic-angle invariant)')
    g.add_argument('--channel-group-size', type=int, default=16, help='Channels per chunk')
    g.add_argument('--num-chunks', type=int, default=None, help='Only the first N chunks (testing)')
    g.add_argument('--read-channels', type=int, default=128,
                   help='Channels read from the MS per pass, then split into chunks in memory (fewer MS passes)')
    g.add_argument('--cache-dir', default='CACHE/', help="Amplitude cache per chunk; 'none' disables")
    g.add_argument('--overwrite-cache', action='store_true')
    g.add_argument('--parallel-chunks', default='auto',
                   help="Chunks analysed at once (processes), or 'auto': as many as memory-fraction x available "
                        "memory and the CPU count allow. Per chunk only the KD query is threaded, so one worker per "
                        "CPU beats fewer workers with more threads")
    g.add_argument('--memory-fraction', type=float, default=0.8,
                   help='Fraction of available memory (SLURM allocation or free RAM) a chunk read may use')

    g = p.add_argument_group('neighbours')
    g.add_argument('--segment-seconds', type=float, default=30.0, help='Segment length along each track')
    g.add_argument('--radius-lambda', type=float, default=25.0,
                   help='Neighbour radius floor [wavelengths]; keep below ~1/(2 x field extent in rad)')
    g.add_argument('--radius-frac', type=float, default=0.2, help='Neighbour radius = max(radius-lambda, this x |uv|)')
    g.add_argument('--k-query', type=int, default=512,
                   help="Nearest segments queried; the segment's own track takes many of them")
    g.add_argument('--min-baselines', type=int, default=3, help='Neighbouring baselines a segment needs to be tested')
    g.add_argument('--exclude-shared-antenna', action='store_true',
                   help='Drop neighbours sharing an antenna (costs coverage; iterations already handle bad antennas)')
    g.add_argument('--neighbour-time-window', type=float, default=0.0,
                   help='Neighbours only within this many seconds (variable sources); 0 = any time')

    g = p.add_argument_group('scale')
    g.add_argument('--radial-degree', type=int, default=3, help='Poly degree of log scale vs log |uv|')
    g.add_argument('--radial-clip-sigma', type=float, default=3.0)
    g.add_argument('--mad-cap', type=float, default=1.5,
                   help='Noise (or sky spread) above this x its radial fit = RFI common to the neighbourhood; '
                        'the fit is used instead')
    g.add_argument('--mad-floor', type=float, default=0.5, help='Noise and sky spread floored at this x radial fit')
    g.add_argument('--scale-prior-dof', type=float, default=4.0,
                   help='Weight (dof) of the radial reference when shrinking the local segment scale; '
                        'a neighbour adds ~0.37 dof, so 4 ~ 11 neighbours')

    g = p.add_argument_group('tests')
    g.add_argument('--sigma-threshold', type=float, default=5.0, help='|z| above which a sample or segment is an outlier')
    g.add_argument('--outlier-mode', default='both', choices=['high', 'both'])
    g.add_argument('--alpha', type=float, default=1e-6,
                   help='Binomial p-value below which a baseline-window is flagged (samples or segments)')
    g.add_argument('--time-chunk', type=float, default=300.0, help='Verdict window in seconds (0 = whole scans)')
    g.add_argument('--iterations', type=int, default=2,
                   help='Passes per chunk; later passes drop flagged segments from references and from p0')

    g = p.add_argument_group('antennas')
    g.add_argument('--antenna-flag-threshold', type=float, default=0.9,
                   help='Flag an antenna in a window when more than this fraction of its judged baselines are flagged')
    g.add_argument('--antenna-relative-sigma', type=float, default=5.0,
                   help='Global pass: also flag antennas this many robust sigma above the median; <=0 disables')
    g.add_argument('--antenna-relative-min-frac', type=float, default=0.5,
                   help='Relative test also needs at least this fraction (most antennas sit at 0)')
    g.add_argument('--antenna-flag-cap', type=int, default=3, help='Global pass: at most this many antennas per window')
    g.add_argument('--antenna-min-baselines', type=int, default=3, help='Judged baselines an antenna needs')
    g.add_argument('--protect-antenna', default='auto',
                   help="Never flagged as a whole. 'auto' = first ref_ant in project_info.json, 'none' = off")

    g = p.add_argument_group('output')
    g.add_argument('--report-alpha', type=float, default=1e-3,
                   help='Kept baseline-windows with p below this are reported as elevated')
    g.add_argument('--report-n', type=int, default=8, help='Elevated baseline-windows listed per chunk in the log')
    g.add_argument('--plot-chunks', default='all',
                   help="'all', 'auto' (4 across the band), 'none' or comma-separated chunk numbers")
    g.add_argument('--plot-max-points', type=int, default=300000, help='Subsample for flagged overlays')
    g.add_argument('--save-dir', default='VISPLOTS/')
    g.add_argument('--log-dir', default='LOGS/')
    g.add_argument('--output-suffix', default='')
    g.add_argument('--no-printing', action='store_true')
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


GB = 1024 ** 3


def _slurm_bytes(value):
    """SLURM memory string (MB default, or K/M/G/T suffix) in bytes."""
    mult = {'k': 1024, 'm': 1024 ** 2, 'g': 1024 ** 3, 't': 1024 ** 4}.get(value[-1].lower(), 1024 ** 2)
    return int(value.rstrip('KkMmGgTt')) * mult


def available_memory_bytes():
    """(bytes still available to this process, where the limit comes from)."""
    avail = psutil.virtual_memory().available
    rss = psutil.Process().memory_info().rss
    per_node, per_cpu = os.environ.get('SLURM_MEM_PER_NODE'), os.environ.get('SLURM_MEM_PER_CPU')
    if per_node:
        return min(_slurm_bytes(per_node) - rss, avail), f'SLURM_MEM_PER_NODE={per_node}'
    if per_cpu:
        n_cpu = int(os.environ.get('SLURM_CPUS_PER_TASK', 1)) * int(os.environ.get('SLURM_NTASKS', 1))
        return min(_slurm_bytes(per_cpu) * n_cpu - rss, avail), f'SLURM_MEM_PER_CPU={per_cpu} x {n_cpu} CPUs'
    return avail, 'free RAM (no SLURM allocation found)'


KD_THREADS = None                    # set per worker process when chunks run in parallel


def n_workers():
    """Threads for KD queries: the per-process share when parallel, else SLURM CPUs, else the node's."""
    if KD_THREADS:
        return KD_THREADS
    try:
        return int(os.environ['SLURM_CPUS_PER_TASK']) * int(os.environ.get('SLURM_NTASKS', 1))
    except (KeyError, ValueError):
        return os.cpu_count() or 1


def peak_rss_gb():
    """Peak resident memory of this process so far (Linux ru_maxrss is in kB)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 2


def chunk_memory_estimate(n_rows, n_chan, n_corr, k_query, block=8192):
    """
    Peak bytes for one chunk, calibrated on a synthetic run: amplitudes (4 B per sample per hand),
    u and v (16 B per sample), per-hand analysis arrays (~400 B per sample: masks, segment indices,
    z, pandas copies) and one neighbour query block (block x k x ~64 B: distances, indices, masks).
    """
    samples = n_rows * n_chan
    return samples * (4 * n_corr + 16 + 400) + block * k_query * 64


def resolve_protected_antenna(value, antenna_names):
    """(name or None, how it was decided). 'auto' = first ref_ant in ./project_info.json, 'none' = off."""
    if value == 'none':
        return None, 'disabled'
    if value == 'auto':
        path = os.path.abspath('project_info.json')
        try:
            with open(path) as f:
                value = str(json.load(f)['ref_ant']).split(',')[0].strip()
        except OSError:
            return None, f'auto: {path} not found'
        except (KeyError, ValueError):
            return None, f'auto: no usable ref_ant in {path}'
        source = f'auto: ref_ant in {path}'
    else:
        source = 'given'
    name = antenna_names[int(value)] if value.isdigit() else value
    if name not in list(antenna_names):
        return None, f'{source}: {name} is not an antenna in this MS'
    return name, source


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


def pol_amplitude(d, f, pol_slots):
    """sqrt(|Q|^2 + |U|^2 + |V|^2) per sample from XX, XY, YX, YY; NaN where any of them is flagged."""
    xx, xy, yx, yy = (d[..., s] for s in pol_slots)
    p = (0.5 * np.sqrt(np.abs(xx - yy) ** 2 + 2 * np.abs(xy) ** 2 + 2 * np.abs(yx) ** 2)).astype(np.float32)
    p[f[..., list(pol_slots)].any(axis=-1) | ~np.isfinite(p)] = np.nan
    return p


def read_chunk(ds, data_column, lo, hi, slots, pol_slots, memory_fraction, verbose=False):
    """
    Amplitude (row, chan, hand) float32, NaN where flagged; with pol_slots the polarised amplitude is
    the last hand. Rows read in blocks sized to the memory budget.
    """
    data_col, flag_col = getattr(ds, data_column).data, ds.FLAG.data
    n_rows = data_col.shape[0]
    bytes_per_row = (hi - lo) * data_col.shape[2] * 9 * 3      # complex64 + bool, ~3 copies in flight
    budget, _ = available_memory_bytes()
    block = int(max(budget * memory_fraction / bytes_per_row, 1000))
    if verbose:
        n_blocks = -(-n_rows // block)
        log(f"  read: {n_rows:,} rows in {n_blocks} block(s) of <= {min(block, n_rows):,} rows, "
            f"{min(block, n_rows) * bytes_per_row / GB:.2f} GB per block")
    out = np.empty((n_rows, hi - lo, len(slots) + (pol_slots is not None)), dtype=np.float32)
    for r0 in range(0, n_rows, block):
        r1 = min(r0 + block, n_rows)
        d, f = dask.compute(data_col[r0:r1, lo:hi, :], flag_col[r0:r1, lo:hi, :])
        a = np.abs(d[..., slots]).astype(np.float32)
        a[f[..., slots] | ~np.isfinite(a)] = np.nan
        out[r0:r1, :, :len(slots)] = a
        if pol_slots is not None:
            out[r0:r1, :, -1] = pol_amplitude(d, f, pol_slots)
    return out


class AmplitudeSource:
    """
    Chunk amplitudes from a disk cache, or from the MS read --read-channels at a time (one MS pass
    per span instead of per chunk; MS tiles usually span many channels) and then cached per chunk.
    Cache files are keyed on MS modification time, field, column, channel range and hands.
    """

    def __init__(self, ds, args, field_id, slots, pol_slots):
        self.ds, self.args, self.slots, self.pol_slots = ds, args, slots, pol_slots
        self.span = None                                                 # (lo, hi, amplitudes) in memory
        self.cache = None if args.cache_dir == 'none' else args.cache_dir
        if self.cache:
            os.makedirs(self.cache, exist_ok=True)
            mtime = max(e.stat().st_mtime for e in os.scandir(args.ms_file) if e.is_file())
            ident = f"{os.path.abspath(args.ms_file)}|{mtime}|{field_id}|{args.data_column}|{slots}|pol{pol_slots}"
            self.key = hashlib.sha1(ident.encode()).hexdigest()[:10]
            self.stem = scrub_name(os.path.basename(args.ms_file.rstrip('/')))[:40]

    def path(self, lo, hi):
        return os.path.join(self.cache, f"uvgrid_amp_{self.stem}_{self.key}_ch{lo}-{hi - 1}.npy")

    def get(self, lo, hi, verbose=False):
        """(amplitudes (row, chan, hand) or None if already cached, where they came from)."""
        if self.cache and not self.args.overwrite_cache and os.path.exists(self.path(lo, hi)):
            return None, 'cache'
        if self.span is None or not (self.span[0] <= lo and hi <= self.span[1]):
            s_hi = min(lo + max(self.args.read_channels, hi - lo), self.ds.FLAG.data.shape[1])
            self.span = (lo, s_hi, read_chunk(self.ds, self.args.data_column, lo, s_hi, self.slots,
                                              self.pol_slots, self.args.memory_fraction, verbose))
            src = f'MS ch {lo}-{s_hi - 1}'
        else:
            src = 'span in memory'
        amp = np.ascontiguousarray(self.span[2][:, lo - self.span[0]:hi - self.span[0]])
        if self.cache:                                                   # atomic: a killed run leaves no
            tmp = self.path(lo, hi)[:-4] + f'.tmp{os.getpid()}.npy'      # truncated file that looks cached
            np.save(tmp, amp)
            os.replace(tmp, self.path(lo, hi))
        return amp, src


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
        ts = time[sel]
        dt = np.diff(np.unique(ts))
        pad = min(1.0, max(0.5 * dt.min(), 0.01)) if dt.size else 1.0    # half a dump at most (>> casa_time's 1 ms)
        for j in range(n):
            tj = ts[idx == j]
            if len(tj):                                                  # first/last integration actually in it
                ranges[k + j] = (int(s), tj.min() - pad, tj.max() + pad)
            else:
                ranges[k + j] = (int(s), edges[j], edges[j])
        k += n
    return win, ranges

# =====================================================================
# SEGMENTS AND NEIGHBOURS
# =====================================================================

def build_segments(row_bl, win, time, seg_seconds):
    """
    Segment id per row: (baseline, verdict window, floor((t - window start) / seg_seconds)).
    Keyed on the window, so a segment never straddles two windows and its samples and its
    segment-level test are counted in the same window. Fixed per field.
    """
    t0 = pd.Series(time).groupby(win).transform('min').to_numpy()       # start of each row's window
    tidx = np.floor((time - t0) / max(seg_seconds, 1e-3)).astype(np.int64)
    key = np.stack([row_bl.astype(np.int64), win.astype(np.int64), tidx], axis=1)
    _, seg_of_row = np.unique(key, axis=0, return_inverse=True)
    return seg_of_row.ravel()


def segment_stats(amp, seg_of_row, n_seg, u, v):
    """
    Per segment over its valid samples (rows x channels of one chunk and hand): n, median,
    MAD (x1.4826, small-n corrected; NaN below 2 samples) and uv centroid in wavelengths (unfolded
    mean, then folded to v >= 0).
    """
    m = np.isfinite(amp)
    seg = np.broadcast_to(seg_of_row[:, None], amp.shape)[m]
    a = amp[m]
    n = np.bincount(seg, minlength=n_seg).astype(float)
    with np.errstate(invalid='ignore', divide='ignore'):
        uc = np.bincount(seg, u[m], n_seg) / n
        vc = np.bincount(seg, v[m], n_seg) / n
    flip = (vc < 0) | ((vc == 0) & (uc < 0))                             # |V(-u,-v)| = |V(u,v)|
    uc, vc = np.where(flip, -uc, uc), np.where(flip, -vc, vc)
    df = pd.DataFrame({'s': seg, 'a': a})
    med = df.groupby('s')['a'].median().reindex(range(n_seg)).to_numpy()
    dev = np.abs(a - med[seg])
    mad = 1.4826 * pd.Series(dev).groupby(seg).median().reindex(range(n_seg)).to_numpy()
    mad = np.where(n >= 2, mad * mad_small_n(n.astype(int)), np.nan)    # small segments: bias-corrected or none
    return dict(n=n, med=med, mad=mad, u=uc, v=vc, r=np.hypot(uc, vc), samp_seg=seg, mask=m)


def _compact(ok, *arrays, fill=-1):
    """
    Per row, move the True entries of ok to the front (column order kept, i.e. distance order) and
    trim to the widest row. O(N), no sort. Returns (valid mask, compacted arrays).
    """
    cnt = ok.sum(axis=1)
    W = max(int(cnt.max()), 1)
    rr, cc = np.nonzero(ok)                                              # row-major: columns ascending
    pos = np.arange(len(rr)) - np.repeat(np.cumsum(cnt) - cnt, cnt)      # index within its row
    valid = np.zeros((ok.shape[0], W), dtype=bool)
    valid[rr, pos] = True
    out = []
    for a in arrays:
        c = np.full((ok.shape[0], W), fill, dtype=a.dtype)
        c[rr, pos] = a[rr, cc]
        out.append(c)
    return valid, out


def _row_median(x, valid):
    """Median of x over valid entries per row, vectorised (NaN where none)."""
    v = np.sort(np.where(valid, x, np.inf), axis=1)                      # invalid pushed to the end
    n = valid.sum(axis=1)
    lo_, hi_ = np.maximum((n - 1) // 2, 0), np.maximum(n // 2, 0)
    rows = np.arange(len(n))
    med = 0.5 * (v[rows, lo_] + v[rows, hi_])
    return np.where(n > 0, med, np.nan)


MAD_SMALL_N = np.array([1, 1, 1.196, 1.495, 1.363, 1.206, 1.200, 1.140, 1.129, 1.107])   # Croux & Rousseeuw 1992


def mad_small_n(n):
    """MAD consistency correction for n points (MAD about their own median is biased low for small n)."""
    n = np.asarray(n)
    with np.errstate(invalid='ignore', divide='ignore'):
        return np.where(n < len(MAD_SMALL_N), MAD_SMALL_N[np.clip(n, 0, len(MAD_SMALL_N) - 1)], n / (n - 0.8))


def neighbour_reference(S, seg_bl, seg_time, baselines, ref, args, block=8192):
    """
    For each segment: of its k_query nearest segments, those from OTHER baselines within
    R = max(radius_lambda, radius_frac * |uv|), one per baseline (the closest), optionally excluding
    baselines that share an antenna, and only segments in ref (not flagged in the previous pass).
    Returns centre, noise, spread, n_baselines, median neighbour segment size, tested. Queried in blocks to bound memory.
    """
    n = len(S['med'])
    good = np.isfinite(S['med']) & (S['n'] > 0)
    P = np.stack([S['u'], S['v']], axis=1)
    P = np.where(good[:, None], P, 1e12)                                 # park empty segments far away
    tree = cKDTree(np.concatenate([P, -P]))                              # mirrors: neighbours across v = 0
    k = max(min(args.k_query, 2 * n), 2)                                 # k = 1 returns 1-D arrays
    R = np.maximum(args.radius_lambda, args.radius_frac * S['r'])
    centre, noise, spread, nn = (np.full(n, np.nan) for _ in range(4))
    nbl = np.zeros(n, dtype=int)
    for b0 in range(0, n, block):
        b1 = min(b0 + block, n)
        ii = np.arange(b0, b1)
        d, idx = tree.query(P[b0:b1], k=k, workers=n_workers(),               # the dominant cost: all cores
                            distance_upper_bound=float(np.nanmax(R[b0:b1][good[b0:b1]], initial=0)) + 1)
        miss = idx >= 2 * n                                              # beyond the bound, padded by cKDTree
        j = np.where(miss, 0, idx % n)                                   # mirror -> original segment
        ok = ~miss & (d <= R[b0:b1, None]) & good[j] & ref[j] & (j != ii[:, None])
        bi, bj = seg_bl[ii][:, None], seg_bl[j]
        ok &= bj != bi                                                   # other baselines only
        if args.exclude_shared_antenna:                                  # a bad antenna cannot vouch for itself
            a1, a2 = baselines[bi, 0], baselines[bi, 1]
            c1, c2 = baselines[bj, 0], baselines[bj, 1]
            ok &= (c1 != a1) & (c1 != a2) & (c2 != a1) & (c2 != a2)
        if args.neighbour_time_window > 0:                              # variable sources: compare near in time
            ok &= np.abs(seg_time[j] - seg_time[ii][:, None]) <= args.neighbour_time_window
        # compact to surviving candidates (a few dozen of k), then one segment per baseline, the closest:
        # stable sort by baseline keeps distance order within ties
        valid, (jc,) = _compact(ok, j)
        key = np.where(valid, seg_bl[np.maximum(jc, 0)], -1)
        order = np.argsort(key, axis=1, kind='stable')
        ks = np.take_along_axis(key, order, axis=1)
        first = np.ones_like(ks, dtype=bool)
        first[:, 1:] = ks[:, 1:] != ks[:, :-1]
        keep = np.zeros_like(valid)
        np.put_along_axis(keep, order, first & (ks >= 0), axis=1)
        jk = np.maximum(jc, 0)
        nbl[b0:b1] = keep.sum(axis=1)
        med_n = S['med'][jk]
        c = _row_median(med_n, keep)                                     # each baseline counted once
        centre[b0:b1] = c
        noise[b0:b1] = _row_median(S['mad'][jk], keep & np.isfinite(S['mad'][jk]))   # per-sample noise of neighbours
        nn[b0:b1] = _row_median(S['n'][jk], keep)                         # typical neighbour segment size
        spread[b0:b1] = 1.4826 * _row_median(np.abs(med_n - c[:, None]), keep) \
            * mad_small_n(nbl[b0:b1])                                     # sky + neighbour median noise
    tested = good & (nbl >= args.min_baselines)
    return centre, noise, spread, nbl, nn, tested


class ClampedPoly:
    """Polynomial held constant outside the x range it was fitted on (no wild extrapolation)."""
    def __init__(self, poly, lo, hi):
        self.poly, self.lo, self.hi = poly, lo, hi

    def __call__(self, x):
        return self.poly(np.clip(x, self.lo, self.hi))


def robust_poly_fit(x, y, degree, clip_sigma, max_iter=10):
    """
    Polyfit, iteratively dropping points above the fit (contamination only raises scale).
    Returned fit is clamped to the fitted x range: sparse outer |uv| must not get an extrapolated scale.
    """
    keep = np.isfinite(x) & np.isfinite(y)
    poly = None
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
    return None if poly is None else ClampedPoly(poly, np.min(x[keep]), np.max(x[keep]))


def analyse_corr(amp, u, v, seg_of_row, n_seg, seg_bl, seg_time, baselines, ref, args):
    """
    amp, u, v (rows, chan) for one chunk and hand. Returns per-sample z (rows, chan; NaN = untested),
    per-segment z and the segment table for plots.
    """
    S = segment_stats(amp, seg_of_row, n_seg, u, v)
    centre, noise, spread, nbl, nn, tested = neighbour_reference(S, seg_bl, seg_time, baselines, ref, args)
    lr = np.log10(np.maximum(S['r'], 1e-3))
    # radial reference of the per-sample noise: caps noise inflated by RFI common to a neighbourhood,
    # floors implausibly quiet ones; applied before both scales so each component is capped once
    t = tested & (noise > 0) & (S['r'] > 0)
    fit = robust_poly_fit(lr[t], np.log10(noise[t]), args.radial_degree,
                          args.radial_clip_sigma) if t.sum() > args.radial_degree + 2 else None
    ratio = np.full(n_seg, np.nan)
    if fit is not None:
        ref_n = 10 ** fit(lr)
        ratio = noise / ref_n
        noise = ref_n * np.clip(ratio, args.mad_floor, args.mad_cap)
        noise = np.where(ratio > args.mad_cap, ref_n, noise)            # contaminated: the reference, not the cap
    with np.errstate(invalid='ignore', divide='ignore'):
        e_nbr = (1.2533 * noise) ** 2 / np.maximum(nn, 1)                # noise variance of a neighbour's median
        e_own = (1.2533 * noise) ** 2 / np.maximum(S['n'], 1)            # same for this segment's median
        V_loc = spread ** 2                                              # neighbour medians: sky + e_nbr
        # radial reference of V from well-populated neighbourhoods; the log fit tracks the median of a
        # skewed variance estimate, so it is rescaled to the mean over the uncontaminated fit points
        well = tested & (nbl >= REF_MIN_BASELINES) & (V_loc > 0) & (S['r'] > 0)
        vfit = robust_poly_fit(lr[well], np.log10(V_loc[well]), args.radial_degree,
                               args.radial_clip_sigma) if well.sum() > args.radial_degree + 2 else None
        if vfit is not None:
            V_ref = 10 ** vfit(lr)
            q = V_loc[well] / V_ref[well]
            V_ref *= np.mean(q[q < args.mad_cap ** 2]) if (q < args.mad_cap ** 2).any() else 1.0
        else:
            v = V_loc[tested & np.isfinite(V_loc)]
            v = v[v < args.mad_cap ** 2 * np.median(v)] if v.size else v
            V_ref = np.full(n_seg, v.mean() if v.size else np.nan)      # same mean scaling as the fit
        # few neighbours give a noisy local V: shrink to the radial reference, weighted by MAD dof
        nu = MAD_EFFICIENCY * np.maximum(nbl - 1, 0)
        V = (nu * V_loc + args.scale_prior_dof * V_ref) / np.maximum(nu + args.scale_prior_dof, 1e-9)
        V = np.where(V_loc > args.mad_cap ** 2 * V_ref, V_ref, V)        # RFI common to the neighbourhood
        V = np.maximum(V, args.mad_floor ** 2 * V_ref)
        sky2 = np.maximum(V - e_nbr, 0)                                  # baseline-to-baseline sky difference
        e_c = (np.pi / 2) * V / np.maximum(nbl, 1)                       # error of the centre (median of nbl)
        s_seg = np.sqrt(sky2 + e_own + e_c)                              # for a segment median: sky does not average down
        s_samp = np.sqrt(noise ** 2 + sky2 + e_c)                        # for one sample
    z_seg = np.where(tested, (S['med'] - centre) / s_seg, np.nan)
    z = np.full(amp.shape, np.nan)
    seg = S['samp_seg']
    zs = (amp[S['mask']] - centre[seg]) / s_samp[seg]
    z[S['mask']] = np.where(tested[seg], zs, np.nan)
    S.update(centre=centre, nbl=nbl, tested=tested, ratio=ratio, z_seg=z_seg)
    return z, z_seg, S, fit


# =====================================================================
# TESTS
# =====================================================================

def array_rate(n_out, n_test, exclude):
    """
    Array outlier rate p0 by maximum likelihood: clean windows Binomial(n, p0), bad windows absorbed
    by a uniform-rate component (weight eps) so they cannot inflate p0. p0 is returned as the upper
    confidence bound of the clean component's count, so a handful of outliers cannot set it too low.
    Flagged windows (exclude) take no part.
    """
    use = (n_test > 0) & ~exclude
    x, n = n_out[use].astype(float), n_test[use].astype(float)
    if not use.any():
        return P0_FLOOR
    if x.sum() == 0:                                                     # none seen: upper bound on n trials
        return max(chi2.ppf(P0_CONFIDENCE, 2) / 2 / n.sum(), P0_FLOOR)
    log_uni = -np.log(n + 1)                                             # BetaBinomial(n, 1, 1): any rate

    def nll(th):
        p0, eps = expit(th[0]), 0.5 * expit(th[1])
        return -np.logaddexp(np.log1p(-eps) + binom.logpmf(x, n, p0), np.log(eps) + log_uni).sum()

    # start p0 from the low-rate half: from the pooled rate, bad windows make every clean one improbable
    low = x / n <= np.median(x / n)
    p_init = min(max(x[low].sum() / n[low].sum(), x.sum() / n.sum() / 100, P0_FLOOR), 0.4)
    fit = minimize(nll, [logit(p_init), logit(0.04)], method='Nelder-Mead',
                   options=dict(xatol=1e-4, fatol=1e-6, maxiter=2000))
    p0, eps = expit(fit.x[0]), 0.5 * expit(fit.x[1])
    w = expit(np.log1p(-eps) + binom.logpmf(x, n, p0) - np.log(eps) - log_uni)   # P(window is clean)
    n_c = (w * n).sum()
    p_ucl = chi2.ppf(P0_CONFIDENCE, 2 * (p0 * n_c + 1)) / 2 / max(n_c, 1)
    return max(p0, p_ucl, P0_FLOOR)


def tail_p(n_out, n_test, p0):
    """P(X >= n_out), X ~ Binomial(n_test, p0); 1 where untested."""
    p = binom.sf(n_out - 1, n_test.astype(int), p0)
    return np.where(n_test > 0, np.clip(p, 1e-300, 1.0), 1.0)


def all_out_p(n_test, p0):
    """P(X = n_test) = p0^n: the smallest p a window can reach; below alpha means it could be judged."""
    return np.where(n_test > 0, binom.pmf(n_test.astype(int), n_test.astype(int), p0), 1.0)


def antenna_fractions(hit, judged, baselines, n_ant, min_bl):
    """Per (antenna, window): flagged and judged baseline counts, fraction (NaN below min_bl)."""
    inc = np.zeros((len(baselines), n_ant))
    inc[np.arange(len(baselines)), baselines[:, 0]] = 1
    inc[np.arange(len(baselines)), baselines[:, 1]] = 1
    nf = inc.T @ (hit & judged).astype(float)
    nt = inc.T @ judged.astype(float)
    with np.errstate(invalid='ignore', divide='ignore'):
        frac = np.where(nt >= min_bl, nf / nt, np.nan)
    return nf, nt, frac


# =====================================================================
# ONE CHUNK
# =====================================================================

def process_chunk(amp3, u, v, F, args, want_plot):
    """
    All passes for one chunk. F holds field-level arrays (segments, windows, baselines).
    Returns counts, p-values, flags and plot data.
    """
    n_bl, n_win = F['n_bl'], F['n_win']
    rows = np.broadcast_to(np.arange(amp3.shape[0])[:, None], amp3.shape[:2])
    row_bw = (F['row_bl'], F['win'])                                     # row -> (baseline, window)
    seg_bw = (F['seg_bl'], F['seg_win'])                                 # segment -> (baseline, window)
    hit = np.zeros((n_bl, n_win), dtype=bool)
    for it in range(max(args.iterations, 1)):
        ref = ~hit[F['seg_bl'], F['seg_win']]                            # flagged segments out of references
        C = {k: np.zeros((n_bl, n_win)) for k in ('n_test', 'n_out', 's_test', 's_out')}
        plot = []
        for j in range(amp3.shape[2]):
            a = amp3[..., j]
            z, z_seg, S, fit = analyse_corr(a, u, v, F['seg_of_row'], F['n_seg'], F['seg_bl'], F['seg_time'],
                                            F['baselines'], ref, args)
            t, ts = np.isfinite(z), np.isfinite(z_seg)
            zz = np.abs(z) if args.outlier_mode == 'both' else z
            zs = np.abs(z_seg) if args.outlier_mode == 'both' else z_seg
            o, os_ = t & (np.nan_to_num(zz) > args.sigma_threshold), ts & (np.nan_to_num(zs) > args.sigma_threshold)
            np.add.at(C['n_test'], row_bw, t.sum(axis=1))                 # per row first: 16x fewer entries
            np.add.at(C['n_out'], row_bw, o.sum(axis=1))
            np.add.at(C['s_test'], seg_bw, ts)
            np.add.at(C['s_out'], seg_bw, os_)
            if want_plot:
                m = np.isfinite(a)
                seg_frac = np.bincount(F['seg_of_row'][rows[m]], o[m], F['n_seg']) / \
                    np.maximum(np.bincount(F['seg_of_row'][rows[m]], t[m], F['n_seg']), 1)
                plot.append(dict(r=np.hypot(u, v)[m], amp=a[m], t=F['time'][rows[m]], z=z[m], rows=rows[m],
                                 seg=dict(u=S['u'], v=S['v'], ratio=S['ratio'], frac=seg_frac, tested=S['tested']),
                                 fit=fit))
        # binomial tests against the array's own rates, previously flagged windows excluded from p0
        p0 = array_rate(C['n_out'], C['n_test'], hit)
        p0s = array_rate(C['s_out'], C['s_test'], hit)
        p_samp = tail_p(C['n_out'], C['n_test'], p0)
        p_seg = tail_p(C['s_out'], C['s_test'], p0s)
        new = (p_samp < args.alpha) | (p_seg < args.alpha)
        if it > 0 and np.array_equal(new, hit):                          # converged
            break
        hit = new
    judged = (all_out_p(C['n_test'], p0) < args.alpha) | \
        (all_out_p(C['s_test'], p0s) < args.alpha) | hit               # could have reached alpha
    return dict(hit=hit, judged=judged, p_samp=p_samp, p_seg=p_seg, p0=p0, p0s=p0s, plot=plot, **C)


def escalate_antennas(R, F, protected, args):
    """Per-chunk antenna pass: flag antennas with > threshold of judged baselines flagged; returns mask."""
    nf, nt, afrac = antenna_fractions(R['hit'], R['judged'], F['baselines'], F['n_ant'], args.antenna_min_baselines)
    ant_hit = np.nan_to_num(afrac) > args.antenna_flag_threshold
    hits = []
    if protected is not None:
        hits = [(w, afrac[protected, w]) for w in np.where(ant_hit[protected])[0]]
        ant_hit[protected] = False
    for an, w in zip(*np.where(ant_hit)):                                # antenna flag covers all its baselines
        R['hit'][(F['baselines'][:, 0] == an) | (F['baselines'][:, 1] == an), w] = True
    return ant_hit, nf, nt, hits


def report_kept(ci, R, F, args, path):
    """
    Kept but elevated: min(p_samp, p_seg) < report-alpha without being flagged, or outliers on too
    few samples to judge. Log: counts per decade of p, then the strongest few as a table.
    """
    p = np.minimum(R['p_samp'], R['p_seg'])
    elevated = ~R['hit'] & (p < args.report_alpha)
    thin = ~R['hit'] & ~R['judged'] & ((R['n_out'] > 0) | (R['s_out'] > 0)) & ~elevated   # either level
    rows = sorted([(p[b, w], 'elevated', b, w) for b, w in zip(*np.where(elevated))] +
                  [(p[b, w], 'undertested', b, w) for b, w in zip(*np.where(thin))])
    with open(path, 'a') as f:
        for pv, cat, b, w in rows:
            f.write(f"{ci} {F['bl_names'][b]} {F['win_ranges'][w][0]} {w} {cat} {R['p_samp'][b, w]:.3e} "
                    f"{R['p_seg'][b, w]:.3e} {int(R['n_out'][b, w])} {int(R['n_test'][b, w])} "
                    f"{int(R['s_out'][b, w])} {int(R['s_test'][b, w])}\n")
    # counts per decade between report-alpha and alpha, split by which test is lower
    edges = 10.0 ** np.arange(np.floor(np.log10(args.alpha)), np.ceil(np.log10(args.report_alpha)) + 1)
    dec = []
    for lo_, hi_ in zip(edges[:-1], edges[1:]):
        m = elevated & (p >= lo_) & (p < hi_)
        dec.append(f"[{lo_:.0e},{hi_:.0e}) {m.sum()} ({(m & (R['p_seg'] < R['p_samp'])).sum()} seg)")
    log(f"  kept but elevated: {elevated.sum()} with p < {args.report_alpha:g} | " + ', '.join(dec) +
        f" | {thin.sum()} undertested")
    if rows:
        log(f"    {'baseline':<12s} {'scan':>4s} {'win':>4s}  {'p_samp':>8s} {'p_seg':>8s}  "
            f"{'samples':>9s} {'segments':>8s}")
    for pv, cat, b, w in rows[:args.report_n]:                          # strongest first
        log(f"    {F['bl_names'][b]:<12s} {F['win_ranges'][w][0]:>4d} {w:>4d}  "
            f"{R['p_samp'][b, w]:>8.1e} {R['p_seg'][b, w]:>8.1e}  "
            f"{int(R['n_out'][b, w]):>4d}/{int(R['n_test'][b, w]):<4d} {int(R['s_out'][b, w]):>3d}/{int(R['s_test'][b, w]):<3d}"
            + ('  undertested' if cat == 'undertested' else ''))


def write_chunk_flags(f, ci, lo, hi, R, ant_hit, F, args):
    """flagdata lines: antenna-windows, then baseline-windows not already covered by an antenna."""
    for an, w in zip(*np.where(ant_hit)):
        s, t0, t1 = F['win_ranges'][w]
        f.write(f"mode='manual' antenna='{F['ant_names'][an]}' spw='0:{lo}~{hi - 1}' scan='{s}' "
                f"timerange='{casa_time(t0)}~{casa_time(t1)}' reason='UVGRID_CHUNK_{ci}_ANT_SCAN{s}_W{w}'\n")
    covered = set(zip(*np.where(ant_hit)))
    for b, w in zip(*np.where(R['hit'])):
        a1, a2 = F['baselines'][b]
        if (a1, w) in covered or (a2, w) in covered:
            continue
        s, t0, t1 = F['win_ranges'][w]
        why = '+'.join(t for t, pv in (('SAMP', R['p_samp'][b, w]), ('SEG', R['p_seg'][b, w])) if pv < args.alpha)
        f.write(f"mode='manual' antenna='{F['bl_names'][b]}' spw='0:{lo}~{hi - 1}' scan='{s}' "
                f"timerange='{casa_time(t0)}~{casa_time(t1)}' reason='UVGRID_CHUNK_{ci}_SCAN{s}_W{w}_{why or 'ANT'}'\n")


def global_antenna_pass(f, g_nf, g_nt, F, protected, band, args):
    """Over all chunks: absolute and relative antenna tests, protected skipped, worst cap per window."""
    with np.errstate(invalid='ignore', divide='ignore'):
        g_frac = np.where(g_nt >= args.antenna_min_baselines, g_nf / g_nt, np.nan)
    g_flag = np.zeros_like(g_frac, dtype=bool)
    hits = []
    log("Global antenna pass")
    for w in range(F['n_win']):
        fr = g_frac[:, w]
        ok = np.isfinite(fr)
        if not ok.any():
            continue
        cand = {a: ['absolute'] for a in np.where(ok & (fr > args.antenna_flag_threshold))[0]}
        if args.antenna_relative_sigma > 0:
            med = np.median(fr[ok])
            mad = 1.4826 * np.median(np.abs(fr[ok] - med))
            thr = max(med + args.antenna_relative_sigma * mad, args.antenna_relative_min_frac)
            for a in np.where(ok & (fr > thr) & (mad > 0))[0]:
                cand.setdefault(a, []).append('relative')
        if protected is not None and cand.pop(protected, None):
            hits.append((w, fr[protected]))
        order = sorted(cand, key=lambda a: -fr[a])
        s, t0, t1 = F['win_ranges'][w]
        for a in order[:args.antenna_flag_cap]:
            g_flag[a, w] = True
            f.write(f"mode='manual' antenna='{F['ant_names'][a]}' spw='0:{band[0]}~{band[1] - 1}' scan='{s}' "
                    f"timerange='{casa_time(t0)}~{casa_time(t1)}' "
                    f"reason='UVGRID_GLOBAL_ANT_SCAN{s}_W{w}_{'+'.join(cand[a]).upper()}'\n")
            log(f"  window {w} (scan {s}): {F['ant_names'][a]} {fr[a]:.0%} of baselines [{'+'.join(cand[a])}]")
        for a in order[args.antenna_flag_cap:]:
            log(f"  window {w} (scan {s}): {F['ant_names'][a]} {fr[a]:.0%} not flagged, over cap")
    if not g_flag.any():
        log("  no antennas flagged globally")
    return g_frac, g_flag, hits


# =====================================================================
# PLOTS
# =====================================================================

def plot_chunk(chunk_num, lo, hi, freq_ghz, samp, segs, fits, args, title, path):
    """
    samp: flat arrays (r, amp, t, z, flagged, hand) over all hands; segs: per-hand segment tables.
    Per hand: dark = sample in a flagged baseline-window, light = outlier left in place.
    The polarised amplitude, if tested, gets its own row (its scale differs from XX/YY).
    """
    r, amp, t, z, fl, hand = samp['r'], samp['amp'], samp['t'], samp['z'], samp['flagged'], samp['hand']
    hands = args.hands
    cols = (('#c62828', '#f4a261'), ('#1565c0', '#4fc3f7'), ('#2e7d32', '#9ccc65'), ('#6a1b9a', '#ce93d8'))
    out = np.isfinite(z) & ((np.abs(z) if args.outlier_mode == 'both' else z) > args.sigma_threshold)
    rng = np.random.default_rng(0)

    def sub(mask):
        idx = np.where(mask)[0]
        return idx if len(idx) <= args.plot_max_points else rng.choice(idx, args.plot_max_points, replace=False)

    groups = [([j for j, h in enumerate(hands) if h != POL_LABEL], 'amplitude', 'amp')]
    if POL_LABEL in hands:
        groups.append(([hands.index(POL_LABEL)], 'sqrt(|Q|² + |U|² + |V|²)', 'polarised amp'))
    fig, ax = plt.subplots(len(groups) + 1, 2, figsize=(16, 6 * (len(groups) + 1)))
    hours = (t - t.min()) / 3600
    for g, (js, yl, name) in enumerate(groups):
        in_g = np.isin(hand, js)
        for a, x, xl in ((ax[g, 0], r, 'uv distance [λ]'), (ax[g, 1], hours, 'hours')):
            ok = in_g & np.isfinite(amp)
            if ok.any():
                a.hist2d(x[ok], amp[ok], bins=(400, 300), cmap='Greys', norm=LogNorm(), rasterized=True)
            for k, (mask, size) in enumerate(((fl, 0.3), (out & ~fl, 1.5))):   # flagged, then kept outliers
                i = rng.permutation(sub(mask & in_g))                     # hands interleaved: overlap shows as mixed
                c = np.array([cols[j % len(cols)][k] for j in range(len(hands))])[hand[i]]
                a.scatter(x[i], amp[i], s=size, c=c, linewidths=0, rasterized=True)
            a.set_xlabel(xl)
            a.set_ylabel(yl)
        ax[g, 0].set_title(f'{name} vs uv; dark flagged baseline-windows, light unflagged outliers', fontsize=9)
        ax[g, 0].legend(handles=[Line2D([], [], ls='', marker='o', color=cols[j % len(cols)][k],
                                        label=f"{hands[j]} {('flagged', 'outlier kept')[k]}")
                                 for j in js for k in (0, 1)], fontsize=7, loc='upper right')
        ax[g, 1].set_title(f'{name} vs time', fontsize=9)

    # uv plane, one point per segment centroid (folded half plane), both hands
    uu = np.concatenate([g['u'] for g in segs])
    vv = np.concatenate([g['v'] for g in segs])
    fr = np.concatenate([np.where(g['tested'], g['frac'], np.nan) for g in segs])
    ra = np.concatenate([g['ratio'] for g in segs])
    unt = np.concatenate([~g['tested'] for g in segs]) & np.isfinite(uu)
    order = np.argsort(np.nan_to_num(fr))                                # worst drawn on top
    s0 = ax[-1, 0].scatter(uu[order], vv[order], c=fr[order], s=2, cmap='magma_r', vmin=0,
                           vmax=max(0.05, np.nanpercentile(fr, 99)), rasterized=True)
    ax[-1, 0].scatter(uu[unt], vv[unt], s=1, color='#9ec5ff', rasterized=True, label='untested')
    ax[-1, 0].legend(fontsize=8, frameon=False, loc='upper right', markerscale=6)
    fig.colorbar(s0, ax=ax[-1, 0]).set_label('outlier fraction per segment')
    s1 = ax[-1, 1].scatter(uu, vv, c=ra, s=2, cmap='RdBu_r', vmin=0, vmax=2 * args.mad_cap, rasterized=True)
    fig.colorbar(s1, ax=ax[-1, 1]).set_label('neighbourhood noise / radial fit (>mad-cap = contaminated)')
    for a, tl in ((ax[-1, 0], 'outlier fraction, untested in blue'), (ax[-1, 1], 'neighbourhood noise vs radial reference')):
        a.set_xlabel('u [λ]')
        a.set_ylabel('v [λ] (folded, v ≥ 0)')
        a.set_aspect('equal', adjustable='datalim')
        a.set_title(tl, fontsize=9)
    fig.suptitle(f"{title}\nchunk {chunk_num}  ch {lo}-{hi - 1}  {freq_ghz:.3f} GHz", fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


def plot_summary(sig_bw, flag_bw, ant_frac, ant_flag, chunk_freq, chunk_flag, chunk_tested, F, args, title, path,
                 max_rows=80):
    """Baseline x window significance and chunks flagged, antenna x window, band summary."""
    sig_line = -np.log10(args.alpha)
    score = flag_bw.sum(axis=1) + sig_bw.max(axis=1) / sig_line
    rows = np.where((flag_bw.sum(axis=1) > 0) | (sig_bw.max(axis=1) > -np.log10(args.report_alpha)))[0]
    rows = rows[np.argsort(-score[rows])][:max_rows]                     # flagged or elevated, worst first
    if len(rows) == 0:
        rows = np.argsort(-score)[:10]
    ant_rows = np.where(np.isfinite(ant_frac).any(axis=1))[0]
    win_labels = [f"s{F['win_ranges'][k][0]}w{k}" for k in range(F['n_win'])]
    fig = plt.figure(figsize=(18, 9 + 0.15 * (len(rows) + len(ant_rows))))
    gs = fig.add_gridspec(3, 2, height_ratios=[max(4, 0.15 * len(rows)), max(3, 0.15 * len(ant_rows)), 2])

    def heat(ax, m, labels, lab, cmap, vmax=None):
        im = ax.imshow(m, aspect='auto', cmap=cmap, interpolation='nearest', vmin=0, vmax=vmax)
        ax.set_yticks(range(len(labels)))
        ax.set_yticklabels(labels, fontsize=6)
        ax.set_xticks(range(len(win_labels)))
        ax.set_xticklabels(win_labels, rotation=90, fontsize=5)
        fig.colorbar(im, ax=ax, fraction=0.03).set_label(lab)

    names = [F['bl_names'][i] for i in rows]
    heat(fig.add_subplot(gs[0, 0]), sig_bw[rows], names,
         f'max -log10 p over chunks (flag above {sig_line:g})', 'magma_r', 2 * sig_line)
    heat(fig.add_subplot(gs[0, 1]), flag_bw[rows], names, 'chunks flagged', 'Reds')
    a = fig.add_subplot(gs[1, :])
    heat(a, ant_frac[ant_rows], [F['ant_names'][i] for i in ant_rows],
         'fraction of judged baselines flagged (all chunks); x = antenna flagged', 'magma_r', 1)
    yy, xx = np.where(ant_flag[ant_rows])
    a.plot(xx, yy, 'x', color='#2a6fdb', ms=6, mew=1.5)
    a = fig.add_subplot(gs[2, :])
    a.plot(chunk_freq, 100 * chunk_flag, 'o-', color='#c62828', ms=3, label='newly flagged %')
    a.plot(chunk_freq, 100 * (1 - chunk_tested), 's-', color='#555555', ms=3,
           label='untested % (too few neighbouring baselines)')
    a.set_xlabel('frequency [GHz]')
    a.legend(fontsize=8, frameon=False)
    a.grid(True, color='#e6e6e6')
    fig.suptitle(f'{title}\nbaselines flagged or with p < {args.report_alpha:g} somewhere', fontsize=11)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


# =====================================================================
# MAIN
# =====================================================================

CTX = {}                             # field-level context for worker processes (inherited on fork)


def _init_worker(kd_threads):
    """Pool initialiser: KD threads for this process, no console prints (the parent logs)."""
    global KD_THREADS, ENABLE_PRINTING
    KD_THREADS = kd_threads
    ENABLE_PRINTING = False
    logging.getLogger().handlers.clear()


def run_chunk(job):
    """Analyse one chunk from its cached amplitudes; returns everything the parent logs and aggregates."""
    F, args = CTX['F'], CTX['args']
    lo, hi, ci = job['lo'], job['hi'], job['ci']
    nu = CTX['chan_freq'][lo:hi]
    out = dict(freq_ghz=nu.mean() / 1e9, empty=False)
    amp3 = np.load(job['path'])
    valid = np.isfinite(amp3)
    if not valid.any():
        out['empty'] = True
        return out
    u = CTX['uvw'][:, 0:1] * nu[None, :] / C_LIGHT                        # wavelengths per (row, chan)
    v = CTX['uvw'][:, 1:2] * nu[None, :] / C_LIGHT
    t0 = timer.perf_counter()
    R = process_chunk(amp3, u, v, F, args, ci in CTX['plot_set'])
    out['t_proc'] = timer.perf_counter() - t0
    by_samp, by_seg = R['p_samp'] < args.alpha, R['p_seg'] < args.alpha  # before antenna escalation
    ant_hit, nf, nt, hits = escalate_antennas(R, F, CTX['protected'], args)
    rows_flagged = R['hit'][F['row_bl'], F['win']]
    n_valid_bw = np.zeros((F['n_bl'], F['n_win']))                       # unflagged samples per baseline-window
    np.add.at(n_valid_bw, (F['row_bl'], F['win']), valid.sum(axis=(1, 2)))
    cats = (('samples only', by_samp & ~by_seg), ('segments only', by_seg & ~by_samp),
            ('both', by_samp & by_seg), ('antenna only', R['hit'] & ~by_samp & ~by_seg))
    t0 = timer.perf_counter()
    if R['plot']:
        P = R['plot']
        samp = {k: np.concatenate([q[k] for q in P]) for k in ('r', 'amp', 't', 'z')}
        samp['flagged'] = rows_flagged[np.concatenate([q['rows'] for q in P])]
        samp['hand'] = np.concatenate([np.full(len(q['amp']), j) for j, q in enumerate(P)])   # index into correlations
        plot_chunk(ci, lo, hi, nu.mean() / 1e9, samp, [q['seg'] for q in P],
                   [q['fit'] for q in P if q['fit'] is not None], args, CTX['title'],
                   os.path.join(args.save_dir, f"uvgrid_{CTX['tag']}_chunk{ci:03d}{args.output_suffix}.png"))
    out.update({k: R[k] for k in ('hit', 'judged', 'p_samp', 'p_seg', 'p0', 'p0s',
                                  'n_test', 'n_out', 's_test', 's_out')},
               t_plot=timer.perf_counter() - t0, ant_hit=ant_hit, nf=nf, nt=nt, hits=hits,
               chunk_flag=valid[rows_flagged].sum() / valid.sum(), tested=R['n_test'].sum() / valid.sum(),
               cats=[(name, int(m.sum()), 100 * n_valid_bw[m].sum() / valid.sum()) for name, m in cats],
               peak_gb=peak_rss_gb())
    return out


def field_setup(args, field_id, ant_names):
    """Field-level arrays shared by every chunk: baselines, windows, segments."""
    ds, a1, a2, scan, time, uvw = open_field(args.ms_file, field_id, args.data_column)
    pairs = np.stack([np.minimum(a1, a2), np.maximum(a1, a2)], axis=1)
    baselines, row_bl = np.unique(pairs, axis=0, return_inverse=True)
    row_bl = row_bl.ravel().astype(np.int32)
    win, win_ranges = verdict_windows(scan, time, args.time_chunk)
    seg_of_row = build_segments(row_bl, win, time, args.segment_seconds)
    n_seg = seg_of_row.max() + 1
    seg_bl = np.zeros(n_seg, dtype=np.int32)
    seg_bl[seg_of_row] = row_bl
    seg_win = np.zeros(n_seg, dtype=np.int32)
    seg_win[seg_of_row] = win                                            # unique per segment by construction
    seg_time = np.bincount(seg_of_row, time - time.min()) / np.bincount(seg_of_row)
    return ds, uvw, dict(
        baselines=baselines, row_bl=row_bl, bl_names=[f"{ant_names[i]}&{ant_names[j]}" for i, j in baselines],
        ant_names=ant_names, n_ant=len(ant_names), n_bl=len(baselines), time=time,
        win=win, win_ranges=win_ranges, n_win=len(win_ranges),
        seg_of_row=seg_of_row, n_seg=n_seg, seg_bl=seg_bl, seg_win=seg_win, seg_time=seg_time)


def chunks_to_plot(spec, n):
    if spec == 'auto':
        return set(np.linspace(0, n - 1, min(4, n)).round().astype(int))
    if spec == 'all':
        return set(range(n))
    if spec == 'none':
        return set()
    return {int(x) for x in spec.split(',')}


def main():
    args = parse_arguments()
    global ENABLE_PRINTING
    ENABLE_PRINTING = not args.no_printing
    corr_list = [c.strip().upper() for c in args.correlations.split(',') if c.strip()]
    if any(c not in ('XX', 'YY') for c in corr_list):
        raise ValueError("Parallel hands only: cross hands rotate with parallactic angle in the feed frame")

    want = corr_list + (list(POL_HANDS) if args.pol_intensity else [])
    ant_names, field_id, field_name, chan_freq, slots = load_metadata(args.ms_file, args.field, want)
    slots, pol_slots = slots[:len(corr_list)], (slots[len(corr_list):] if args.pol_intensity else None)
    args.hands = corr_list + ([POL_LABEL] if args.pol_intensity else [])   # tested hands, in amplitude order
    n_hands = len(args.hands)
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    tag = f'{scrub_name(field_name)}_{stamp}'
    os.makedirs(args.log_dir, exist_ok=True)
    os.makedirs(args.save_dir, exist_ok=True)
    logging.basicConfig(filename=os.path.join(args.log_dir, f'uvgrid-flagger_{tag}{args.output_suffix}.log'),
                        level=logging.INFO, format='[%(asctime)s] %(message)s',
                        datefmt='%Y-%m-%d %H:%M:%S', filemode='w', force=True)
    log("=" * 70)
    log("UV-NEIGHBOUR FLAGGER")
    log("=" * 70)
    for k, v in sorted(vars(args).items()):
        log(f"  {k}: {v}")

    ds, uvw, F = field_setup(args, field_id, ant_names)
    prot_name, prot_source = resolve_protected_antenna(args.protect_antenna, ant_names)
    protected = list(ant_names).index(prot_name) if prot_name else None
    log(f"Protected antenna (never flagged as a whole): {prot_name or 'none'} [{prot_source}]")
    if prot_name is None and args.protect_antenna != 'none':
        log("WARNING: no antenna protected; the refant can be flagged as a whole")
    log(f"{len(F['time']):,} rows, {F['n_bl']} baselines, {F['n_win']} verdict windows, {F['n_seg']:,} segments")
    n_chan = len(chan_freq)
    n_chunks = len(list(range(0, n_chan, args.channel_group_size))[:args.num_chunks])
    budget, source = available_memory_bytes()
    est = chunk_memory_estimate(len(F['time']), args.channel_group_size, n_hands, args.k_query)
    span = len(F['time']) * args.read_channels * n_hands * 4            # amplitude span, parent only, freed before fork
    rss = psutil.Process().memory_info().rss
    if str(args.parallel_chunks) == 'auto':
        by_mem = int((args.memory_fraction * budget - rss) // max(est, 1))   # parent's arrays are shared on fork
        by_cpu = n_workers()
        args.parallel_chunks = max(1, min(by_mem, by_cpu, n_chunks))
        why = f"auto: memory allows {by_mem}, CPUs = {by_cpu}, chunks = {n_chunks}"
    else:
        args.parallel_chunks = max(int(args.parallel_chunks), 1)
        why = 'given'
    est_total = est * args.parallel_chunks
    log(f"CPUs: {n_workers()}; chunks in parallel: {args.parallel_chunks} [{why}], "
        f"{max(1, n_workers() // args.parallel_chunks)} KD threads each")
    log(f"Memory: {budget / GB:.1f} GB available [{source}], {args.memory_fraction:g} of it usable; "
        f"estimated peak per chunk {est / GB:.1f} GB, x{args.parallel_chunks} = {est_total / GB:.1f} GB, "
        f"plus {rss / GB:.1f} GB in use and a {span / GB:.1f} GB read span while caching")
    if est_total + rss > budget:
        log("WARNING: estimated peak exceeds available memory; lower --parallel-chunks, --channel-group-size or --k-query")

    starts = list(range(0, n_chan, args.channel_group_size))[:args.num_chunks]
    plot_set = chunks_to_plot(args.plot_chunks, len(starts))

    flag_path = f'uvgrid_flags{args.output_suffix}.txt'
    if os.path.exists(flag_path):                                        # keep the previous file
        shutil.move(flag_path, flag_path.replace('.txt', f'_{stamp}.txt'))
    kept_path = os.path.join(args.log_dir, f'uvgrid_kept_{tag}{args.output_suffix}.txt')
    with open(kept_path, 'w') as f:
        f.write('# chunk baseline scan window category p p_samp p_seg n_out n_test s_out s_test\n')

    sig_bw = np.zeros((F['n_bl'], F['n_win']))                           # max -log10 p over chunks
    flag_bw = np.zeros((F['n_bl'], F['n_win']), dtype=int)               # chunks flagged
    g_nf = np.zeros((F['n_ant'], F['n_win']))                            # antenna counts summed over chunks
    g_nt = np.zeros((F['n_ant'], F['n_win']))
    chunk_flag, chunk_tested, chunk_freq, done = [], [], [], []
    protected_hits = []
    title = f"{os.path.basename(args.ms_file.rstrip('/'))}  {field_name}  {args.data_column}"

    # 1) amplitudes for every chunk into the cache (sequential MS reads, span at a time)
    if args.cache_dir == 'none':                                         # workers need files: temporary cache
        args.cache_dir = os.path.join(args.log_dir, f'uvgrid_tmpcache_{stamp}')
        tmp_cache = args.cache_dir
    else:
        tmp_cache = None
    source = AmplitudeSource(ds, args, field_id, slots, pol_slots)
    jobs = []
    for ci, lo in enumerate(starts):
        hi = min(lo + args.channel_group_size, n_chan)
        t0 = timer.perf_counter()
        _, src = source.get(lo, hi, verbose=(ci == 0))
        jobs.append(dict(ci=ci, lo=lo, hi=hi, path=source.path(lo, hi), read=timer.perf_counter() - t0, src=src))
    source.span = None                                                   # free the span before forking
    log(f"Amplitudes ready for {len(jobs)} chunks; analysing {args.parallel_chunks} at a time "
        f"with {max(1, n_workers() // args.parallel_chunks)} KD threads each")

    # 2) analysis in worker processes (fork: field arrays shared read-only), results consumed in chunk order
    global CTX
    CTX = dict(F=F, uvw=uvw, chan_freq=chan_freq, args=args, protected=protected, plot_set=plot_set,
               title=title, tag=tag)
    if args.parallel_chunks > 1:
        pool = mp.get_context('fork').Pool(args.parallel_chunks, initializer=_init_worker,
                                           initargs=(max(1, n_workers() // args.parallel_chunks),))
        results = pool.imap(run_chunk, jobs)
    else:
        pool, results = None, map(run_chunk, jobs)

    with open(flag_path, 'w') as flag_file:
        for job, R in zip(jobs, results):
            ci, lo, hi = job['ci'], job['lo'], job['hi']
            chunk_freq.append(R['freq_ghz'])
            if R['empty']:
                chunk_flag.append(0.0)
                chunk_tested.append(np.nan)
                log(f"chunk {ci} ch {lo}-{hi - 1}: fully flagged, skipped")
                continue
            protected_hits += [f"chunk {ci} window {w}: {fr:.0%} of its baselines flagged" for w, fr in R['hits']]
            g_nf += R['nf']
            g_nt += R['nt']
            p_min = np.maximum(np.minimum(R['p_samp'], R['p_seg']), 1e-300)   # sf underflows to 0
            sig_bw = np.maximum(sig_bw, -np.log10(p_min))
            flag_bw += R['hit']
            write_chunk_flags(flag_file, ci, lo, hi, R, R['ant_hit'], F, args)
            done.append((lo, hi))
            chunk_flag.append(R['chunk_flag'])
            chunk_tested.append(R['tested'])
            log(f"chunk {ci} ch {lo}-{hi - 1} ({R['freq_ghz']:.3f} GHz): tested {100 * R['tested']:.1f}%, "
                f"p0 samples {R['p0']:.1e}, segments {R['p0s']:.1e}; worker peak memory {R['peak_gb']:.1f} GB")
            log(f"  flagged {R['hit'].sum()} baseline-windows ({100 * R['chunk_flag']:.2f}% of unflagged data), "
                f"{R['ant_hit'].sum()} antenna-windows: " +
                ', '.join(f"{name} {n} ({pct:.2f}%)" for name, n, pct in R['cats']))
            report_kept(ci, R, F, args, kept_path)
            log(f"  time: read {job['read']:.1f} s ({job['src']}), analysis {R['t_proc']:.1f} s, plot {R['t_plot']:.1f} s")

        band = (min(l for l, _ in done), max(h for _, h in done)) if done else (0, n_chan)
        log("")
        g_frac, g_flag, hits = global_antenna_pass(flag_file, g_nf, g_nt, F, protected, band, args)
        protected_hits += [f"global window {w}: {fr:.0%} of its baselines flagged" for w, fr in hits]
    if pool is not None:
        pool.close()
        pool.join()
    if tmp_cache:
        shutil.rmtree(tmp_cache, ignore_errors=True)

    if protected_hits:
        log(f"WARNING: protected antenna {prot_name} would have been flagged:")
        for h in protected_hits:
            log(f"  {h}")
    plot_summary(sig_bw, flag_bw, g_frac, g_flag, np.array(chunk_freq), np.array(chunk_flag),
                 np.array(chunk_tested, dtype=float), F, args, title,
                 os.path.join(args.save_dir, f'uvgrid_{tag}_summary{args.output_suffix}.png'))
    log(f"Kept-but-elevated baseline-windows in {kept_path}")
    log(f"Flag commands in {flag_path}; apply with flagdata(vis, mode='list', inpfile='{flag_path}')")
    log("Done")


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        log(f"ERROR: {exc}")
        raise
