#!/usr/bin/env python3
"""
Refant diagnostics. Antenna-based phase/amp stability per scan from (raw) visibilities,
no refant used. Ranks antennas, writes table and plots. Edit CONFIGURATION and run.
"""

import warnings
import os

warnings.filterwarnings('ignore')
os.environ['PYTHONWARNINGS'] = 'ignore'

from types import SimpleNamespace
import hashlib
import json
import logging
import re
from datetime import datetime, timezone

import numpy as np
import psutil
import dask
from daskms import xds_from_ms, xds_from_table

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CORR_TYPE_NAMES = {9: 'XX', 10: 'XY', 11: 'YX', 12: 'YY'}
POLS = ('XX', 'YY')
CACHE_VERSION = 2

PASS_COLOUR = '#1e9e6a'
FAIL_COLOUR = '#c62828'
NEUTRAL_COLOUR = '#b8b8b8'
ARRAY_COLOUR = '#1a1a1a'


# =====================================================================
# CONFIGURATION (edit here)
# =====================================================================

# Input
MS_FILE = '/scratch3/users/hughesakh/SS433/2026-06-02_L/1780433330-sdp-l0_2026-06-18T14-28-58_j6E_1024ch.ms'
FIELDS = ['J1939-6342', 'J2011-0644', 'J1331+3030']   # names or IDs; calibrators only

# What is read (these define the cache)
DATA_COLUMN = 'DATA'              # raw data is the point; CORRECTED_DATA also works
CHAN_BINS = 64                    # narrow bins so residual delays do not decorrelate
CHAN_RANGE = None                 # (lo, hi) with hi exclusive, or None for all

# Cache
CACHE_DIR = 'CACHE/'
OVERWRITE_CACHE = False
MEMORY_FRACTION = 0.3

# Analysis (free to change, the cache is reused)
TIME_AVG = 1                      # integrations averaged before solving (raise for faint fields)
MIN_CHAN_FRAC = 0.5               # a bin needs this fraction of its channels unflagged
BASELINE_RANGE_M = None           # (min, max) projected uv distance in m, as the calibration uvrange; None = all
STEP_NOISE_MAX_DEG = 30.0         # baseline/bin used only if its phase noise per integration is below this (unwrap safe)
MIN_BASELINES = 4                 # an antenna needs this many valid baselines at a time/bin
SCREEN_PLANE = True               # remove a robust phase plane (offset + E/N gradient) per integration: atmosphere
JUMP_WINDOW = 8                   # integrations each side for the step fit (line + step, so drift is removed)
SOLVE_CHUNK = 4096                # (time, bin, corr) solves per batch, memory control

# Pass/fail and ranking
PRESENT_DEFICIT_MAX = 0.2         # fail if, in any scan, solved fraction is this far below the array median
FLAG_EXCESS_MAX = 0.1             # fail if flag_frac exceeds the array median by more than this
JUMP_SIGMA = 8.0                  # a jump fails if significant against the antenna's own noise ...
JUMP_REL_SIGMA = 5.0              # ... and a robust outlier against the array's jumps in that scan
SCORE_WEIGHTS = {'phase_excess': 2.0, 'xy_excess': 2.0, 'amp_excess': 1.0,
                 'delay_rms': 1.0, 'closure': 1.0, 'flag_frac': 1.0, 'n_baselines': 1.0}
SCORE_FLOORS = {'phase_excess': 0.2, 'xy_excess': 0.5, 'amp_excess': 0.5,   # minimum scale of each z;
                'delay_rms': 5.0, 'closure': 0.5, 'flag_frac': 0.02,       # phase_excess is a ratio
                'n_baselines': 2.0}                                        # to the radial trend
LOW_IS_BAD = ('n_baselines',)     # scored on deficit below the median, not excess
RADIAL_METRICS = ('phase_excess',)  # scored relative to a robust fit vs radius (atmosphere grows outward)
PREFER_CENTRAL = False            # radius tie-break; off, since core antennas lose baselines to uvrange cuts and see more RFI
N_RECOMMEND = 5

# Output
SAVE_DIR = 'PLOTS/'
LOG_DIR = 'LOGS/'
OUTPUT_SUFFIX = ''
MAKE_GRIDS = True
PRINTING = True


def get_config():
    return SimpleNamespace(
        ms_file=MS_FILE, fields=[str(f) for f in FIELDS],
        data_column=DATA_COLUMN, chan_bins=CHAN_BINS, chan_range=CHAN_RANGE,
        cache_dir=CACHE_DIR, overwrite_cache=OVERWRITE_CACHE, memory_fraction=MEMORY_FRACTION,
        time_avg=max(int(TIME_AVG), 1), min_chan_frac=MIN_CHAN_FRAC,
        baseline_range_m=BASELINE_RANGE_M, step_noise_max=np.radians(STEP_NOISE_MAX_DEG),
        min_baselines=MIN_BASELINES, screen_plane=SCREEN_PLANE,
        jump_window=max(int(JUMP_WINDOW), 1), solve_chunk=SOLVE_CHUNK,
        present_deficit_max=PRESENT_DEFICIT_MAX, flag_excess_max=FLAG_EXCESS_MAX, jump_sigma=JUMP_SIGMA,
        jump_rel_sigma=JUMP_REL_SIGMA, score_weights=dict(SCORE_WEIGHTS),
        score_floors=dict(SCORE_FLOORS), low_is_bad=LOW_IS_BAD, radial_metrics=RADIAL_METRICS,
        prefer_central=PREFER_CENTRAL, n_recommend=N_RECOMMEND,
        save_dir=SAVE_DIR, log_dir=LOG_DIR, output_suffix=OUTPUT_SUFFIX,
        make_grids=MAKE_GRIDS, printing=PRINTING)


# =====================================================================
# RESOURCES AND LOGGING
# =====================================================================

def _parse_slurm_mem(value):
    suffix = value[-1].lower()
    multiplier = {'g': 1024 ** 3, 't': 1024 ** 4}.get(suffix, 1024 ** 2)
    return int(value.rstrip('MmGgTt')) * multiplier


def get_slurm_memory_bytes():
    mem_per_node = os.environ.get('SLURM_MEM_PER_NODE')
    mem_per_cpu = os.environ.get('SLURM_MEM_PER_CPU')
    try:
        if mem_per_node:
            return _parse_slurm_mem(mem_per_node), f'SLURM_MEM_PER_NODE={mem_per_node}'
        if mem_per_cpu:
            n = int(os.environ.get('SLURM_CPUS_PER_TASK', 1)) * int(os.environ.get('SLURM_NTASKS', 1))
            return _parse_slurm_mem(mem_per_cpu) * n, f'SLURM_MEM_PER_CPU={mem_per_cpu} x {n} CPUs'
    except ValueError:
        pass
    return None, None


def get_allocated_cpus():
    cpus_per_task = os.environ.get('SLURM_CPUS_PER_TASK')
    ntasks = os.environ.get('SLURM_NTASKS')
    try:
        if cpus_per_task and ntasks:
            return int(cpus_per_task) * int(ntasks), 'SLURM_CPUS_PER_TASK x SLURM_NTASKS'
        if cpus_per_task:
            return int(cpus_per_task), 'SLURM_CPUS_PER_TASK'
    except ValueError:
        pass
    return os.cpu_count() or 1, 'os.cpu_count() (no SLURM allocation detected)'


def available_memory_bytes():
    slurm_mem, src = get_slurm_memory_bytes()
    avail = psutil.virtual_memory().available
    if slurm_mem is not None:
        used = psutil.Process().memory_info().rss
        return min(slurm_mem - used, avail), f'min(SLURM, available) [{src}]'
    return avail, 'node available (no SLURM allocation detected)'


ENABLE_PRINTING = True


def log(message=""):
    logging.info(message)
    if ENABLE_PRINTING:
        if message == "":
            print(flush=True)
        else:
            print(f"[{datetime.now().strftime('%Y-%m-%d %H:%M:%S')}] {message}", flush=True)


def scrub_name(name):
    return re.sub(r'[^A-Za-z0-9_.+-]', '_', str(name))


# =====================================================================
# MS METADATA
# =====================================================================

def _decode(values):
    return np.array([v.decode() if isinstance(v, (bytes, np.bytes_)) else str(v) for v in values])


def load_antenna_table(ms_file):
    t = xds_from_table(f"{ms_file}::ANTENNA", columns=["NAME", "POSITION"])[0]
    names, pos = dask.compute(t.NAME.data, t.POSITION.data)
    return _decode(names), np.asarray(pos, dtype=float)


def load_field_names(ms_file):
    t = xds_from_table(f"{ms_file}::FIELD", columns=["NAME"])[0]
    return _decode(t.NAME.data.compute())


def load_chan_freq(ms_file):
    t = xds_from_table(f"{ms_file}::SPECTRAL_WINDOW", columns=["CHAN_FREQ"])[0]
    freq = np.asarray(t.CHAN_FREQ.data.compute())
    return freq[0] if freq.ndim > 1 else freq


def load_parallel_hand_slots(ms_file):
    t = xds_from_table(f"{ms_file}::POLARIZATION", columns=["CORR_TYPE"])[0]
    corr = np.asarray(t.CORR_TYPE.data.compute())
    corr = corr[0] if corr.ndim > 1 else corr
    names = [CORR_TYPE_NAMES.get(int(c), f'C{int(c)}') for c in corr]
    missing = [p for p in POLS if p not in names]
    if missing:
        raise RuntimeError(f"MS correlations {names} lack {missing}")
    return [names.index(p) for p in POLS]


def resolve_fields(field_names, field_args):
    listing = ', '.join(f'{i}={n}' for i, n in enumerate(field_names))
    out = []
    for arg in field_args:
        try:
            fid = int(arg)
            if not 0 <= fid < len(field_names):
                raise ValueError(f"Field ID {fid} out of range. Available fields: {listing}")
        except ValueError as exc:
            if 'out of range' in str(exc):
                raise
            match = [i for i, n in enumerate(field_names) if n.lower().strip() == arg.lower().strip()]
            if not match:
                raise ValueError(f"Field '{arg}' not found. Available fields: {listing}")
            fid = match[0]
        out.append((fid, field_names[fid]))
    return out


def ms_modification_time(ms_file):
    latest = 0.0
    for entry in os.scandir(ms_file):
        if entry.is_file() and entry.name != 'table.lock':
            latest = max(latest, entry.stat().st_mtime)
    return latest


def parse_chan_range(chan_range, n_chan):
    if chan_range is None:
        return 0, n_chan
    lo, hi = (int(v) for v in chan_range)
    lo, hi = max(lo, 0), min(hi, n_chan)
    if hi <= lo:
        raise ValueError(f"Empty channel range {chan_range} for {n_chan} channels")
    return lo, hi


def enu_positions(pos):
    """East, north (m) relative to the array centre, from ITRF positions."""
    centre = pos.mean(axis=0)
    x, y, z = centre
    lon = np.arctan2(y, x)
    lat = np.arctan2(z, np.hypot(x, y))
    d = pos - centre
    east = -np.sin(lon) * d[:, 0] + np.cos(lon) * d[:, 1]
    north = (-np.sin(lat) * np.cos(lon) * d[:, 0] - np.sin(lat) * np.sin(lon) * d[:, 1]
             + np.cos(lat) * d[:, 2])
    return east, north


# =====================================================================
# READ AND CACHE
# =====================================================================

def cache_path(args, field_id, field_name, chan_lo, chan_hi):
    key = json.dumps({
        'tool': 'refant', 'version': CACHE_VERSION,
        'ms': os.path.abspath(args.ms_file).rstrip('/'),
        'mtime': ms_modification_time(args.ms_file),
        'field_id': field_id, 'field_name': str(field_name),
        'data_column': args.data_column, 'chan_bins': args.chan_bins,
        'chan_range': [chan_lo, chan_hi],
    }, sort_keys=True)
    digest = hashlib.sha1(key.encode()).hexdigest()[:8]
    ms_base = os.path.basename(os.path.abspath(args.ms_file).rstrip('/'))
    match = re.match(r'\d+', ms_base)
    obsid = match.group(0) if match else scrub_name(ms_base)[:16]
    return os.path.join(args.cache_dir, f'refant_{obsid}_{scrub_name(field_name)}_{digest}.npz'), key


def build_cache(args, field_id, slots, chan_freq, chan_lo, chan_hi):
    """Sum of unflagged vis and unflagged-channel count per (int, baseline, bin, XX/YY)."""
    cols = [args.data_column, "FLAG", "ANTENNA1", "ANTENNA2", "SCAN_NUMBER", "TIME", "UVW"]
    ds_all = xds_from_ms(args.ms_file, columns=cols,
                         taql_where=f"FIELD_ID=={field_id} AND ANTENNA1!=ANTENNA2",  # no autos
                         group_cols=["DATA_DESC_ID"])                              # one dataset per SPW
    if len(ds_all) != 1:
        raise RuntimeError(f"Field {field_id} spans {len(ds_all)} DATA_DESC_IDs; split per SPW first")
    ds = ds_all[0]
    data_col = getattr(ds, args.data_column).data      # lazy (row, chan, corr)
    flag_col = ds.FLAG.data
    ant1, ant2, scan, time, uvw = dask.compute(ds.ANTENNA1.data, ds.ANTENNA2.data,
                                               ds.SCAN_NUMBER.data, ds.TIME.data, ds.UVW.data)
    n_rows = len(ant1)
    if n_rows == 0:
        raise RuntimeError("No cross-correlation rows for this field")

    # row -> (integration, baseline) index
    pairs = np.stack([np.minimum(ant1, ant2), np.maximum(ant1, ant2)], axis=1)
    baselines, row_bl = np.unique(pairs, axis=0, return_inverse=True)
    times, row_t = np.unique(time, return_inverse=True)
    row_bl, row_t = row_bl.ravel(), row_t.ravel()
    t_scan = np.zeros(len(times), dtype=np.int32)
    t_scan[row_t] = scan                                 # scan of each integration
    n_t, n_bl = len(times), len(baselines)

    # equal-width channel bins; reduceat needs only the start indices
    edges = np.unique(np.linspace(0, chan_hi - chan_lo, args.chan_bins + 1).round().astype(int))
    bin_starts = edges[:-1]
    n_bin = len(bin_starts)
    bin_freq = np.array([chan_freq[chan_lo + a:chan_lo + b].mean() for a, b in zip(edges[:-1], edges[1:])])
    bin_nchan = np.diff(edges)

    log(f"  reading {n_rows:,} rows: {n_t} integrations x {n_bl} baselines, "
        f"channels {chan_lo}-{chan_hi - 1} into {n_bin} bins")

    vis = np.zeros((n_t * n_bl, n_bin, 2), dtype=np.complex64)
    cnt = np.zeros((n_t * n_bl, n_bin, 2), dtype=np.uint16)
    row_cell = row_t * n_bl + row_bl
    uvdist = np.full(n_t * n_bl, np.nan, dtype=np.float32)
    uvdist[row_cell] = np.hypot(uvw[:, 0], uvw[:, 1])  # projected, m, as CASA uvrange

    # row block size from memory budget (~48 B per chan x corr in flight)
    bytes_per_row = (chan_hi - chan_lo) * len(slots) * 48
    budget, _ = available_memory_bytes()
    row_block = int(np.clip(budget * args.memory_fraction / bytes_per_row, 500, 500000))
    t_start = datetime.now()
    for r0 in range(0, n_rows, row_block):
        r1 = min(r0 + row_block, n_rows)
        data, flag = dask.compute(data_col[r0:r1, chan_lo:chan_hi, :],
                                  flag_col[r0:r1, chan_lo:chan_hi, :])
        data, flag = data[..., slots], flag[..., slots]  # XX, YY only
        good = ~flag & np.isfinite(data)
        d = np.where(good, data, 0)
        del data, flag
        bs = np.add.reduceat(d, bin_starts, axis=1)                         # vis sum per bin
        bc = np.add.reduceat(good.astype(np.int32), bin_starts, axis=1)     # unflagged count per bin
        cells = row_cell[r0:r1]
        np.add.at(vis, cells, bs.astype(np.complex64))   # add.at tolerates duplicate rows
        np.add.at(cnt, cells, bc.astype(np.uint16))
        del d, good, bs, bc
        log(f"    rows {r1:,}/{n_rows:,} ({(datetime.now() - t_start).total_seconds() / 60:.1f} min)")

    return {
        'vis': vis.reshape(n_t, n_bl, n_bin, 2),
        'cnt': cnt.reshape(n_t, n_bl, n_bin, 2),
        'times': times, 't_scan': t_scan, 'uvdist': uvdist.reshape(n_t, n_bl),
        'baselines': baselines.astype(np.int32),
        'bin_freq': bin_freq, 'bin_nchan': bin_nchan.astype(np.int32),
    }


def save_cache(path, key, cache):
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    tmp = path + '.tmp.npz'
    np.savez(tmp, key=np.array(key), **cache)
    os.replace(tmp, path)                                # atomic, no half-written cache


def load_cache(path, key):
    with np.load(path, allow_pickle=False) as f:
        if str(f['key']) != key:                         # MS or read settings changed
            return None
        return {k: f[k] for k in f.files if k != 'key'}


# =====================================================================
# ANTENNA-BASED SOLVES
# =====================================================================

def design_matrices(baselines, n_ant):
    """Incidence matrices for theta_a - theta_b and g_a + g_b, and their outer products."""
    n_bl = len(baselines)
    D = np.zeros((n_bl, n_ant))
    D[np.arange(n_bl), baselines[:, 0]] = 1.0
    D[np.arange(n_bl), baselines[:, 1]] = -1.0
    P = np.abs(D)
    # per-baseline outer products, so normal matrices are one matmul: (B, n_bl) @ (n_bl, n_ant^2)
    Mdiff = np.einsum('bi,bj->bij', D, D).reshape(n_bl, -1)
    Msum = np.einsum('bi,bj->bij', P, P).reshape(n_bl, -1)
    return D, P, Mdiff, Msum


def solve_antenna(y, w, inc, M, n_ant, min_baselines, gauge):
    """Batched WLS of baseline values y (B, n_bl) onto antennas; NaN where under-constrained."""
    B = y.shape[0]
    nbl_ant = (w > 0).astype(float) @ np.abs(inc)        # valid baselines per antenna
    present = nbl_ant >= min_baselines
    # drop baselines to absent antennas so they cannot bias the rest
    keep = (w > 0) & (present @ np.abs(inc).T >= 2 - 1e-9)
    w = np.where(keep, w, 0.0)
    y = np.where(keep, y, 0.0)
    A = (w @ M).reshape(B, n_ant, n_ant)                 # normal matrix
    rhs = (w * y) @ inc
    idx = np.arange(n_ant)
    absent = ~present
    A[:, idx, idx] += absent                             # absent rows -> x = 0, discarded below
    if gauge:
        # phase is only defined up to a constant: add sum(theta_present) = 0
        n_p = np.maximum(present.sum(axis=1), 1)[:, None, None]
        A += present[:, :, None] * present[:, None, :] / n_p
    try:
        x = np.linalg.solve(A, rhs[..., None])[..., 0]
    except np.linalg.LinAlgError:                        # disconnected subgraph somewhere
        x = np.einsum('bij,bj->bi', np.linalg.pinv(A), rhs)
    x[absent] = np.nan
    return x, keep


def robust_sigma(x, axis=None):
    med = np.nanmedian(x, axis=axis, keepdims=True)
    return 1.4826 * np.nanmedian(np.abs(x - med), axis=axis)   # MAD -> Gaussian sigma


def step_filter(window):
    """Weights giving the step h in a local fit x = a + b*j + h*[j >= 0], j = -w..w-1."""
    j = np.arange(-window, window)
    A = np.stack([np.ones_like(j), j, (j >= 0).astype(int)], axis=1).astype(float)
    return np.linalg.pinv(A)[2]                          # row for h; drift (a, b) absorbed


def series_metrics(x, window):
    """rms, white noise, excess, step and its significance along axis 0 (time)."""
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        n_ok = np.isfinite(x).sum(axis=0)
        rms = np.sqrt(np.nanmean((x - np.nanmean(x, axis=0)) ** 2, axis=0))
        white = robust_sigma(np.diff(x, axis=0), axis=0) / np.sqrt(2)   # lag-1 diffs see only white noise
        excess = np.sqrt(np.clip(rms ** 2 - white ** 2, 0, None))      # drift/steps above noise
        n_t = x.shape[0]
        jump = np.full(x.shape[1:], np.nan)
        jump_sig = np.full(x.shape[1:], np.nan)
        if n_t >= 2 * window:
            # step at every split point from a local line + step fit, so smooth atmospheric drift
            # does not register; windows containing a gap give NaN
            p = step_filter(window)
            win = np.lib.stride_tricks.sliding_window_view(x, 2 * window, axis=0)   # (n_split, ..., 2w)
            h = np.einsum('...j,j->...', win, p)
            sig = np.abs(h) / (white * np.linalg.norm(p))                         # h noise = white |p|
            sig = np.where(np.isfinite(sig), sig, -1)
            best = np.argmax(sig, axis=0)                                         # most significant split
            jump = np.abs(np.take_along_axis(h, best[None], axis=0)[0])
            jump_sig = np.take_along_axis(sig, best[None], axis=0)[0]
            jump_sig[jump_sig < 0] = np.nan
    bad = n_ok < max(3, 2 * window if n_t >= 2 * window else 3)
    for arr in (rms, white, excess, jump, jump_sig):
        arr[bad] = np.nan
    return rms, white, excess, jump, jump_sig


def time_average(vis, cnt, t_index, n_avg):
    """Sum n_avg consecutive integrations (sums stay sums, counts stay counts)."""
    if n_avg <= 1:
        return vis, cnt, t_index
    groups = np.arange(len(t_index)) // n_avg
    ug = np.unique(groups)
    v = np.stack([vis[groups == g].sum(axis=0) for g in ug])
    c = np.stack([cnt[groups == g].sum(axis=0) for g in ug])
    t = np.array([t_index[groups == g][0] for g in ug])
    return v, c, t


def remove_plane(theta, east, north, clip=3.0, iters=3):
    """Subtract a robust plane in (east, north) over antennas, last axis; returns residual (NaN kept)."""
    X = np.stack([np.ones_like(east), east / 1e3, north / 1e3], axis=1)       # (n_ant, 3), km
    w = np.isfinite(theta).astype(float)
    y = np.nan_to_num(theta)
    for _ in range(iters):
        A = np.einsum('...a,ai,aj->...ij', w, X, X)                          # normal matrices
        b = np.einsum('...a,ai,...a->...i', w, X, y)
        ok = (w.sum(axis=-1) >= 5)[..., None]                                # need >3 antennas to fit a plane
        A = np.where(ok[..., None], A, np.eye(3))
        coef = np.linalg.solve(A, b[..., None])[..., 0]
        res = y - coef @ X.T
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            r_ = np.where(w > 0, res, np.nan)
            s_ = 1.4826 * np.nanmedian(np.abs(r_ - np.nanmedian(r_, axis=-1, keepdims=True)), axis=-1,
                                       keepdims=True)
        w = np.isfinite(theta) & (np.abs(res) <= clip * np.maximum(s_, 1e-3))  # one bad antenna drops out
        w = w.astype(float)
    return np.where(np.isfinite(theta) & ok, res, np.nan)


def unwrap_time(ph, ok):
    """Unwrap along axis 0 across flagged gaps (gap held at last valid value, so it adds no jump)."""
    idx = np.where(ok, np.arange(ph.shape[0]).reshape((-1,) + (1,) * (ph.ndim - 1)), 0)
    idx = np.maximum.accumulate(idx, axis=0)             # index of last valid sample
    filled = np.take_along_axis(ph, idx, axis=0)
    return np.where(ok, np.unwrap(filled, axis=0), np.nan)


def analyse_scan(vis, cnt, inrange, bin_nchan, bin_freq, inc_d, inc_s, Md, Ms, n_ant, args, east, north):
    """Antenna phase/amp series and stability metrics for one scan; arrays (n_t, n_bl, n_bin, 2)."""
    n_t, n_bl, n_bin, n_p = vis.shape
    # bin usable if enough channels unflagged, and baseline inside the calibration uv range
    ok = cnt >= np.maximum(1, np.round(args.min_chan_frac * bin_nchan))[None, None, :, None]
    ok &= inrange[:, :, None, None]
    with np.errstate(invalid='ignore', divide='ignore'):
        V = np.where(ok, vis / np.maximum(cnt, 1), np.nan)   # mean vis per bin
        amp = np.abs(V)
        u = V / amp                                          # unit phasor
    ok &= np.isfinite(u) & (amp > 0)
    u = np.where(ok, u, 0)
    n_ok = ok.sum(axis=0)
    m = u.sum(axis=0)                                        # scan-mean phasor, for scan_step
    # unwrap in time, so long baselines whose atmospheric phase wanders past 180 deg do not wrap
    ph = unwrap_time(np.angle(np.where(ok, u * np.conj(m)[None], 1)), ok)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        noise = robust_sigma(np.diff(ph, axis=0), axis=0) / np.sqrt(2)   # per-integration phase noise
    use = (noise < args.step_noise_max) & (n_ok >= 3)        # unwrap only trustworthy well below 180 deg
    ok &= use[None]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        # phase about scan median: kills instrumental offsets and source structure
        dphi = ph - np.nanmedian(np.where(ok, ph, np.nan), axis=0, keepdims=True)
    with np.errstate(invalid='ignore', divide='ignore'):
        la = np.log(np.where(ok, amp, np.nan))
        dlog = la - np.nanmean(la, axis=0, keepdims=True)    # log-amp about scan mean
    w = ok.astype(float) * cnt                               # weight = unflagged channels

    # (n_t, n_bl, n_bin, 2) -> (B, n_bl), one solve per (t, bin, hand)
    def to_b(a):
        return np.moveaxis(a, 1, -1).reshape(-1, n_bl)

    yb_p, yb_a, wb = to_b(np.where(ok, dphi, 0)), to_b(np.where(ok, dlog, 0)), to_b(w)
    B = yb_p.shape[0]
    theta = np.full((B, n_ant), np.nan)
    gain = np.full((B, n_ant), np.nan)
    resid2 = np.zeros((B, n_bl))
    keep_all = np.zeros((B, n_bl), dtype=bool)
    for c0 in range(0, B, args.solve_chunk):                 # chunked for memory
        c1 = min(c0 + args.solve_chunk, B)
        th, keep = solve_antenna(yb_p[c0:c1], wb[c0:c1], inc_d, Md, n_ant, args.min_baselines, True)
        g, _ = solve_antenna(yb_a[c0:c1], wb[c0:c1], inc_s, Ms, n_ant, args.min_baselines, False)
        model = np.nan_to_num(th) @ inc_d.T                  # theta_a - theta_b
        # re-gauge to median over antennas so one bad antenna does not leak into all (mean gauge does)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            th = th - np.nanmedian(th, axis=1, keepdims=True)
        theta[c0:c1], gain[c0:c1] = th, g
        r = np.angle(np.exp(1j * (yb_p[c0:c1] - model)))     # non-closing (baseline-based) residual
        resid2[c0:c1] = np.where(keep, r ** 2, 0)
        keep_all[c0:c1] = keep
    theta = theta.reshape(n_t, n_bin, n_p, n_ant)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        th_gauge = np.degrees(np.nanmean(theta, axis=1))    # median gauge, kept for the jump test: array's
    if args.screen_plane:                                    # jumps cluster tightly, so a lone step stands out
        theta = remove_plane(theta, east, north)             # per (t, bin, hand): common term + gradient out
    gain = gain.reshape(n_t, n_bin, n_p, n_ant)

    # closure: rms residual per baseline, then median over each antenna's baselines
    r2 = resid2.reshape(n_t, n_bin, n_p, n_bl).sum(axis=(0, 1))
    nk = keep_all.reshape(n_t, n_bin, n_p, n_bl).sum(axis=(0, 1))
    with np.errstate(invalid='ignore', divide='ignore'):
        bl_rms = np.degrees(np.sqrt(r2 / nk))                 # (2, n_bl)
    closure = np.full((n_p, n_ant), np.nan)
    for a in range(n_ant):
        sel = np.abs(inc_d[:, a]) > 0
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            closure[:, a] = np.nanmedian(np.where(nk[:, sel] > 0, bl_rms[:, sel], np.nan), axis=1)

    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        th_bb = np.degrees(np.nanmean(theta, axis=1))         # band-averaged phase (n_t, 2, n_ant)
        g_bb = 100 * np.nanmean(gain, axis=1)                 # band-averaged amp, %
        _, _, bin_excess, _, _ = series_metrics(np.degrees(theta), args.jump_window)  # per bin
        # delay per integration: weighted LS slope of theta vs nu across bins
        nu = (bin_freq - bin_freq.mean())[None, :, None, None]
        valid = np.isfinite(theta)
        th0 = np.where(valid, theta, 0)
        nv = valid.sum(axis=1, keepdims=True)
        mnu = np.where(valid, nu, 0).sum(axis=1, keepdims=True) / np.maximum(nv, 1)
        mth = th0.sum(axis=1, keepdims=True) / np.maximum(nv, 1)
        sxy = np.where(valid, (nu - mnu) * (th0 - mth), 0).sum(axis=1)
        sxx = np.where(valid, (nu - mnu) ** 2, 0).sum(axis=1)
        delay = np.where((nv[:, 0] >= 3) & (sxx > 0), sxy / np.where(sxx > 0, sxx, 1), np.nan)
        delay_ps = 1e12 * delay / (2 * np.pi)                 # rad/Hz -> ps
        delay_rms = np.sqrt(np.nanmean((delay_ps - np.nanmean(delay_ps, axis=0)) ** 2, axis=0))

    p_rms, p_white, p_exc, _, _ = series_metrics(th_bb, args.jump_window)        # stability, screen removed
    _, _, _, p_jump, p_jsig = series_metrics(th_gauge, args.jump_window)         # steps, median gauge
    _, _, a_exc, _, _ = series_metrics(g_bb, args.jump_window)
    _, _, xy_exc, _, _ = series_metrics(th_bb[:, 0] - th_bb[:, 1], args.jump_window)  # X-Y phase stability

    # flagged fraction over the antenna's in-range samples (missing rows count as flagged)
    tot = (cnt * inrange[:, :, None, None]).sum(axis=(0, 2)).astype(float)   # (n_bl, 2)
    full = inrange.sum(axis=0) * bin_nchan.sum()              # in-range channel-integrations per baseline
    with np.errstate(invalid='ignore', divide='ignore'):
        flag_frac = 1.0 - (tot.T @ np.abs(inc_d)) / (full @ np.abs(inc_d))[None]  # (2, n_ant), NaN if none
    present = np.isfinite(th_bb).mean(axis=0)                 # fraction of integrations solved
    # baselines actually used per antenna: median over (t, bin), worse hand
    kb = keep_all.reshape(n_t, n_bin, n_p, n_bl).astype(float) @ np.abs(inc_d)   # (t, bin, 2, ant)
    n_baselines = np.nanmin(np.median(kb.reshape(-1, n_p, n_ant), axis=0), axis=0)

    return {
        'th_bb': th_bb, 'g_bb': g_bb, 'delay_ps': delay_ps,
        'phase_rms': p_rms, 'phase_white': p_white, 'phase_excess': p_exc,
        'jump': p_jump, 'jump_sig': p_jsig, 'amp_excess': a_exc,
        'delay_rms': delay_rms, 'xy_excess': xy_exc, 'closure': closure,
        'flag_frac': flag_frac, 'present': present, 'bin_excess': bin_excess, 'n_baselines': n_baselines,
        'scan_mean': m, 'scan_use': use,                      # kept for scan_step
    }


def scan_step(prev, curr, inc_d, Md, n_ant, args):
    """Antenna phase change (deg) between consecutive scans of a field; includes atmosphere."""
    both = prev['scan_use'] & curr['scan_use']
    d = np.angle(curr['scan_mean'] * np.conj(prev['scan_mean']))   # (n_bl, n_bin, 2)
    n_bl, n_bin, n_p = d.shape
    y = np.moveaxis(np.where(both, d, 0), 0, -1).reshape(-1, n_bl)
    w = np.moveaxis(both.astype(float), 0, -1).reshape(-1, n_bl)
    th, _ = solve_antenna(y, w, inc_d, Md, n_ant, args.min_baselines, True)
    th = th.reshape(n_bin, n_p, n_ant)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return np.degrees(np.nanmedian(th, axis=0))          # median over bins, (2, n_ant)


# =====================================================================
# AGGREGATION AND RANKING
# =====================================================================

METRICS = ['phase_excess', 'phase_white', 'jump', 'jump_sig', 'amp_excess', 'delay_rms',
           'xy_excess', 'closure', 'flag_frac', 'present', 'scan_step']
UNITS = {'phase_excess': 'deg', 'phase_white': 'deg', 'jump': 'deg', 'jump_sig': '',
         'amp_excess': '%', 'delay_rms': 'ps', 'xy_excess': 'deg', 'closure': 'deg',
         'flag_frac': '', 'present': '', 'scan_step': 'deg', 'radius_m': 'm', 'score': '',
         'n_baselines': '', 'phase_excess_rel': 'x radial trend'}


def aggregate(scan_results, steps, n_ant):
    """Per antenna over scans: median of worse hand; jumps max; presence min."""
    agg = {}
    per_scan = {}
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        for k in ['phase_excess', 'phase_white', 'jump', 'jump_sig', 'amp_excess',
                  'delay_rms', 'closure', 'flag_frac']:
            arr = np.array([np.nanmax(r[k], axis=0) for r in scan_results])   # worse hand, (scan, ant)
            per_scan[k] = arr
            agg[k] = np.nanmax(arr, axis=0) if k in ('jump', 'jump_sig') else np.nanmedian(arr, axis=0)
        per_scan['xy_excess'] = np.array([r['xy_excess'] for r in scan_results])
        agg['xy_excess'] = np.nanmedian(per_scan['xy_excess'], axis=0)
        per_scan['present'] = np.array([np.nanmin(r['present'], axis=0) for r in scan_results])
        agg['present'] = np.nanmin(per_scan['present'], axis=0)                # must be there every scan
        per_scan['n_baselines'] = np.array([r['n_baselines'] for r in scan_results])
        agg['n_baselines'] = np.nanmin(per_scan['n_baselines'], axis=0)        # worst scan
        if steps:
            st = np.array([np.nanmax(np.abs(s), axis=0) for s in steps])
            agg['scan_step'] = np.sqrt(np.nanmean(st ** 2, axis=0))           # rms over scan pairs
        else:
            agg['scan_step'] = np.full(n_ant, np.nan)
    return agg, per_scan


def rank(agg, per_scan, radius, args):
    """Hard pass/fail, then score (lower better), ties within 0.5 broken by radius."""
    n_ant = len(radius)
    reasons = [[] for _ in range(n_ant)]
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        flag_ref = np.nanmedian(agg['flag_frac'])                             # array level, RFI common to all
        pres = np.nan_to_num(per_scan['present'])                             # (scan, ant), absent = 0
        deficit = np.nanmedian(per_scan['present'], axis=1, keepdims=True) - pres   # vs array, per scan
        # jump size relative to the array in the same scan: common steps (atmosphere) raise the median
        jd_all = per_scan['jump']
        j_med = np.nanmedian(jd_all, axis=1, keepdims=True)
        j_mad = 1.4826 * np.nanmedian(np.abs(jd_all - j_med), axis=1, keepdims=True)
        jump_z = (jd_all - j_med) / np.maximum(j_mad, 0.1)                # 0.1 deg floor on the spread
    for a in range(n_ant):
        if not np.isfinite(agg['phase_excess'][a]) and not np.any(pres[:, a] > 0):
            reasons[a].append("no solutions in any scan")                   # absent, or nothing in uv range
            continue
        worst = int(np.argmax(deficit[:, a]))
        if deficit[worst, a] > args.present_deficit_max:
            reasons[a].append(f"present {pres[worst, a]:.2f} vs array {pres[worst, a] + deficit[worst, a]:.2f} "
                              f"in scan index {worst}")
        excess = agg['flag_frac'][a] - flag_ref                               # flags beyond the array's
        if np.isfinite(excess) and excess > args.flag_excess_max:
            reasons[a].append(f"flag_frac {agg['flag_frac'][a]:.2f} = array {flag_ref:.2f} "
                              f"+ {excess:.2f} > {args.flag_excess_max:g}")
        js, jd = per_scan['jump_sig'][:, a], per_scan['jump'][:, a]
        hit = (js > args.jump_sigma) & (jump_z[:, a] > args.jump_rel_sigma)   # significant AND unusual
        if np.any(hit):
            reasons[a].append(f"jump {np.nanmax(jd[hit]):.1f} deg ({np.nanmax(js[hit]):.0f} sigma own noise, "
                              f"{np.nanmax(jump_z[hit, a]):.0f} sigma vs array)")
    passed = np.array([not r for r in reasons])

    # atmosphere grows with distance from the centre: score these as ratio to a robust radial trend
    for k in args.radial_metrics:
        x = agg[k]
        lr = np.log10(np.maximum(radius, 50.0))                               # clip so the centre is finite
        ok = np.isfinite(x) & (x > 0)
        rel = np.full(n_ant, np.nan)
        if ok.sum() >= 5:
            keep = ok.copy()
            for _ in range(5):                                                # fit, drop points well above it
                c = np.polyfit(lr[keep], np.log10(x[keep]), 1)
                res = np.log10(np.where(ok, x, 1)) - np.polyval(c, lr)
                s_ = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep])))
                new = ok & (res <= 3 * max(s_, 0.05))
                if np.array_equal(new, keep):
                    break
                keep = new
            rel[ok] = 10 ** res[ok]
        agg[f'{k}_rel'] = rel

    score = np.zeros(n_ant)
    for k, wgt in args.score_weights.items():
        x = agg[f'{k}_rel'] if k in args.radial_metrics else agg[k]
        ok = np.isfinite(x)
        if ok.sum() < 3:
            continue
        med = np.median(x[ok])
        # floor the scale so sub-threshold differences do not order antennas
        mad = max(1.4826 * np.median(np.abs(x[ok] - med)), args.score_floors.get(k, 0.0))
        if mad <= 0:
            continue
        z = np.where(ok, ((med - x) if k in args.low_is_bad else (x - med)) / mad, 3.0)   # missing = bad
        score += wgt * np.clip(z, 0, None)                                    # only worse than median
    order = sorted(range(n_ant), key=lambda a: (not passed[a], score[a]))
    if args.prefer_central:
        # repeatedly take the most central antenna among those within 0.5 of the best remaining
        out, rest = [], list(order)
        while rest:
            head = rest[0]
            tie = [a for a in rest if passed[a] == passed[head] and score[a] - score[head] < 0.5]
            pick = min(tie, key=lambda a: radius[a])
            out.append(pick)
            rest.remove(pick)
        order = out
    return np.array(order), passed, score, reasons


# =====================================================================
# PLOTS
# =====================================================================

def style_axis(ax):
    ax.grid(True, color='#e6e6e6', lw=0.6)
    ax.set_axisbelow(True)
    for spine in ('top', 'right'):
        ax.spines[spine].set_visible(False)


def plot_ranking(agg, score, passed, recommended, ant_names, radius, title, path):
    keys = ['score', 'phase_excess', 'phase_excess_rel', 'xy_excess', 'amp_excess', 'delay_rms', 'closure',
            'jump', 'flag_frac', 'n_baselines', 'present', 'scan_step', 'radius_m']
    vals = dict(agg, score=score, radius_m=radius)
    ants = np.arange(len(ant_names))
    cols = [PASS_COLOUR if a in recommended else (FAIL_COLOUR if not passed[a] else NEUTRAL_COLOUR)
            for a in ants]
    fig, axes = plt.subplots(len(keys), 1, figsize=(max(10, 0.32 * len(ants) + 2), 2.0 * len(keys)),
                             sharex=True)
    for ax, k in zip(axes, keys):
        style_axis(ax)
        ax.bar(ants, vals[k], color=cols, width=0.8, edgecolor='white', lw=0.5)
        unit = UNITS.get(k, '')
        ax.set_ylabel(f"{k}\n[{unit}]" if unit else k, fontsize=8)
        ax.tick_params(labelsize=7)
    axes[-1].set_xticks(ants)
    axes[-1].set_xticklabels(ant_names, rotation=90, fontsize=7)
    fig.suptitle(f"{title}\ngreen recommended, red failed a hard criterion", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=120, bbox_inches='tight')
    plt.close(fig)


def plot_scan_heatmaps(per_scan, scan_labels, ant_names, title, path):
    keys = [('phase_excess', 'magma_r'), ('xy_excess', 'magma_r'), ('amp_excess', 'magma_r'),
            ('jump_sig', 'magma_r'), ('flag_frac', 'Greys')]
    fig, axes = plt.subplots(1, len(keys), figsize=(3.2 * len(keys) + 2, max(6, 0.17 * len(ant_names) + 2)),
                             sharey=True)
    for ax, (k, cmap) in zip(axes, keys):
        z = per_scan[k].T
        finite = z[np.isfinite(z)]
        vmax = np.percentile(finite, 98) if finite.size else 1
        im = ax.imshow(z, aspect='auto', cmap=cmap, vmin=0, vmax=vmax, interpolation='nearest')
        ax.set_title(f"{k} [{UNITS[k]}]" if UNITS[k] else k, fontsize=9)
        ax.set_xticks(range(len(scan_labels)))
        ax.set_xticklabels(scan_labels, rotation=90, fontsize=6)
        fig.colorbar(im, ax=ax, fraction=0.05, pad=0.02)
    axes[0].set_yticks(range(len(ant_names)))
    axes[0].set_yticklabels(ant_names, fontsize=6)
    fig.suptitle(title, fontsize=10)
    fig.savefig(path, dpi=120, bbox_inches='tight')
    plt.close(fig)


def plot_bin_heatmap(bin_excess, bin_freq, ant_names, title, path):
    """bin_excess (n_bin, n_ant), median over scans of the worse hand."""
    fig, ax = plt.subplots(figsize=(12, max(6, 0.17 * len(ant_names) + 2)))
    finite = bin_excess[np.isfinite(bin_excess)]
    vmax = np.percentile(finite, 98) if finite.size else 1
    im = ax.imshow(bin_excess.T, aspect='auto', cmap='magma_r', vmin=0, vmax=vmax,
                   interpolation='nearest',
                   extent=[bin_freq[0] / 1e9, bin_freq[-1] / 1e9, len(ant_names) - 0.5, -0.5])
    ax.set_yticks(range(len(ant_names)))
    ax.set_yticklabels(ant_names, fontsize=6)
    ax.set_xlabel('frequency [GHz]')
    fig.colorbar(im, ax=ax, fraction=0.03, pad=0.01).set_label('phase_excess per bin [deg]')
    ax.set_title(title, fontsize=10)
    fig.savefig(path, dpi=120, bbox_inches='tight')
    plt.close(fig)


def plot_phase_grid(series, t_hours, ant_names, passed, recommended, p, ylabel, title, path):
    """series list over scans of (n_t, 2, n_ant); one panel per antenna."""
    n_ant = len(ant_names)
    ncol = int(np.ceil(np.sqrt(n_ant)))
    nrow = int(np.ceil(n_ant / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.3 * ncol, 1.7 * nrow), sharex=True, sharey=True,
                             squeeze=False)
    allv = np.concatenate([s[:, p, :].ravel() for s in series])
    lim = np.nanpercentile(np.abs(allv), 99.5) if np.isfinite(allv).any() else 1
    for a, ax in enumerate(axes.flat):
        if a >= n_ant:
            ax.axis('off')
            continue
        col = PASS_COLOUR if a in recommended else (FAIL_COLOUR if not passed[a] else '#555555')
        for s, t in zip(series, t_hours):
            ax.plot(t, s[:, p, a], '.', ms=1.5, color=col)
        ax.set_ylim(-1.1 * lim, 1.1 * lim)
        ax.set_title(ant_names[a], fontsize=7,
                     fontweight='bold' if (a in recommended or not passed[a]) else 'normal')
        ax.tick_params(labelsize=6)
        ax.grid(True, color='#eeeeee', lw=0.5)
    fig.supxlabel('hours since first integration', fontsize=9)
    fig.supylabel(ylabel, fontsize=9)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110, bbox_inches='tight')
    plt.close(fig)


def plot_array_map(east, north, score, passed, recommended, ant_names, title, path):
    fig, ax = plt.subplots(figsize=(8, 7))
    style_axis(ax)
    sc = ax.scatter(east, north, c=score, cmap='viridis_r', s=40, zorder=2)
    ax.scatter(east[~passed], north[~passed], s=110, facecolors='none', edgecolors=FAIL_COLOUR,
               lw=1.5, zorder=3, label='failed')
    ax.scatter(east[recommended], north[recommended], s=220, marker='*', color=PASS_COLOUR,
               edgecolors='k', lw=0.5, zorder=4, label='recommended')
    for a, n in enumerate(ant_names):
        ax.annotate(n, (east[a], north[a]), fontsize=6, xytext=(3, 3), textcoords='offset points')
    ax.set_xlabel('east [m]')
    ax.set_ylabel('north [m]')
    ax.set_aspect('equal', adjustable='datalim')
    fig.colorbar(sc, ax=ax, fraction=0.04).set_label('score (lower is better)')
    ax.legend(fontsize=8, frameon=False)
    ax.set_title(title, fontsize=10)
    fig.savefig(path, dpi=120, bbox_inches='tight')
    plt.close(fig)


def write_ranking(order, agg, score, passed, reasons, radius, ant_names, recommended, path, header):
    keys = ['score', 'phase_excess', 'phase_excess_rel', 'phase_white', 'xy_excess', 'amp_excess',
            'delay_rms', 'closure', 'jump', 'jump_sig', 'flag_frac', 'n_baselines', 'present',
            'scan_step', 'radius_m']
    vals = dict(agg, score=score, radius_m=radius)
    with open(path, 'w') as f:
        for line in header:
            f.write(f'# {line}\n')
        f.write('# units: ' + ', '.join(f'{k} {UNITS[k]}' for k in keys if UNITS[k]) + '\n')
        f.write(f"{'rank':>4s} {'antenna':<8s} {'status':<6s} "
                + ' '.join(f'{k:>12s}' for k in keys) + '  reason\n')
        for i, a in enumerate(order):
            status = 'REC' if a in recommended else ('pass' if passed[a] else 'FAIL')
            nums = ' '.join(f'{vals[k][a]:12.3f}' if np.isfinite(vals[k][a]) else f"{'n/a':>12s}"
                            for k in keys)
            f.write(f'{i + 1:4d} {ant_names[a]:<8s} {status:<6s} {nums}  {"; ".join(reasons[a])}\n')


# =====================================================================
# MAIN
# =====================================================================

def main():
    args = get_config()
    global ENABLE_PRINTING
    ENABLE_PRINTING = args.printing

    ms_base = os.path.basename(os.path.abspath(args.ms_file).rstrip('/'))
    match = re.match(r'\d+', ms_base)
    obsid = match.group(0) if match else scrub_name(ms_base)[:16]
    tag = f'refant_{obsid}'

    os.makedirs(args.log_dir, exist_ok=True)
    os.makedirs(args.save_dir, exist_ok=True)
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    log_file = os.path.join(args.log_dir, f'{tag}_{stamp}{args.output_suffix}.log')
    logging.basicConfig(filename=log_file, level=logging.INFO, format='[%(asctime)s] %(message)s',
                        datefmt='%Y-%m-%d %H:%M:%S', filemode='w', force=True)
    n_cpu, cpu_src = get_allocated_cpus()
    dask.config.set(num_workers=n_cpu)

    field_names = load_field_names(args.ms_file)
    fields = resolve_fields(field_names, args.fields)
    ant_names, ant_pos = load_antenna_table(args.ms_file)
    n_ant = len(ant_names)
    chan_freq = load_chan_freq(args.ms_file)
    slots = load_parallel_hand_slots(args.ms_file)
    chan_lo, chan_hi = parse_chan_range(args.chan_range, len(chan_freq))
    east, north = enu_positions(ant_pos)
    radius = np.hypot(east, north)                      # distance from array centre, tie-break

    log("=" * 70)
    log("REFERENCE ANTENNA DIAGNOSTICS")
    log("=" * 70)
    log(f"  MS: {args.ms_file}")
    log(f"  Fields: {', '.join(f'{n} ({i})' for i, n in fields)}")
    log(f"  Column: {args.data_column}   bins: {args.chan_bins}   time average: {args.time_avg}")
    uvr = args.baseline_range_m
    log(f"  uv range: {'all' if uvr is None else f'{uvr[0]:g}-{uvr[1]:g} m projected'}")
    log(f"  Dask threads: {n_cpu} [{cpu_src}]")
    log(f"  Log: {log_file}")
    log("")

    scan_results, scan_labels, steps, t_hours = [], [], [], []
    bin_excess_all = []
    t_first = None
    bin_freq = None
    for field_id, field_name in fields:
        path, key = cache_path(args, field_id, field_name, chan_lo, chan_hi)
        cache = None                                    # read once per field, then reuse
        if os.path.exists(path) and not args.overwrite_cache:
            cache = load_cache(path, key)
            if cache is not None:
                log(f"{field_name}: loaded cache {path}")
        if cache is None:
            log(f"{field_name}: building cache {path}")
            cache = build_cache(args, field_id, slots, chan_freq, chan_lo, chan_hi)
            save_cache(path, key, cache)
            log(f"  cache written ({os.path.getsize(path) / 1024**2:.1f} MB)")

        inc_d, inc_s, Md, Ms = design_matrices(cache['baselines'], n_ant)
        bin_freq = cache['bin_freq']
        if t_first is None:
            t_first = cache['times'].min()
        t_first = min(t_first, cache['times'].min())
        prev = None                                     # scan_step only within a field
        for scan in np.unique(cache['t_scan']):
            sel = np.where(cache['t_scan'] == scan)[0]
            vis, cnt, ti = time_average(cache['vis'][sel], cache['cnt'][sel], sel, args.time_avg)
            if len(ti) < 2 * args.jump_window:          # too short for step detection
                log(f"  scan {scan}: {len(ti)} integrations, too few, skipped")
                continue
            uvd = cache['uvdist'][ti]                    # projected uv distance at each (averaged) integration
            inrange = np.ones(uvd.shape, dtype=bool) if uvr is None else (uvd >= uvr[0]) & (uvd <= uvr[1])
            res = analyse_scan(vis, cnt, inrange, cache['bin_nchan'], bin_freq, inc_d, inc_s, Md, Ms,
                               n_ant, args, east, north)
            res['times'] = cache['times'][ti]
            scan_results.append(res)
            scan_labels.append(f'{field_name[:10]} s{scan}')
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                bin_excess_all.append(np.nanmax(res['bin_excess'], axis=1))   # worse hand, (n_bin, n_ant)
                pe = np.nanmax(res['phase_excess'], axis=0)
                log(f"  scan {scan}: {len(ti)} integrations, "
                    f"median phase_excess {np.nanmedian(pe):.2f} deg, "
                    f"median white {np.nanmedian(np.nanmax(res['phase_white'], axis=0)):.2f} deg, "
                    f"{np.isfinite(pe).sum()} antennas solved")
            if prev is not None:
                steps.append(scan_step(prev, res, inc_d, Md, n_ant, args))
            prev = res
        log("")

    if not scan_results:
        raise RuntimeError("No usable scans")
    for r in scan_results:
        t_hours.append((r['times'] - t_first) / 3600.0)

    agg, per_scan = aggregate(scan_results, steps, n_ant)
    order, passed, score, reasons = rank(agg, per_scan, radius, args)
    recommended = [a for a in order if passed[a]][:args.n_recommend]   # usable as a CASA refant list

    header = [f"MS {args.ms_file}", f"fields {', '.join(n for _, n in fields)}; column {args.data_column}; "
              f"uv range {'all' if uvr is None else f'{uvr[0]:g}-{uvr[1]:g} m'}",
              "phase_excess scored as phase_excess_rel, ratio to a robust fit vs radius (atmosphere)",
              f"{len(scan_results)} scans; per-scan worse of XX/YY, median over scans (jump max, present min)",
              f"fail if present < array median - {args.present_deficit_max:g} in any scan, "
              f"flag_frac > array median + {args.flag_excess_max:g}, "
              f"or jump > {args.jump_sigma:g} sigma own noise and > {args.jump_rel_sigma:g} sigma vs array",
              "score = sum of weighted robust z above array median, lower is better: "
              + ', '.join(f'{k} x{v:g}' for k, v in args.score_weights.items())]
    base = os.path.join(args.save_dir, f'{tag}{args.output_suffix}')
    write_ranking(order, agg, score, passed, reasons, radius, ant_names, recommended,
                  f'{base}_ranking.txt', header)

    log("RANKING (best first)")
    for i, a in enumerate(order[:max(args.n_recommend, 10)]):
        status = 'REC ' if a in recommended else ('pass' if passed[a] else 'FAIL')
        log(f"  {i + 1:2d} {ant_names[a]:<6s} {status} score {score[a]:5.1f}  "
            f"phase_exc {agg['phase_excess'][a]:.2f} deg (x{agg['phase_excess_rel'][a]:.2f} trend)  xy_exc {agg['xy_excess'][a]:.2f} deg  "
            f"amp_exc {agg['amp_excess'][a]:.2f}%  delay {agg['delay_rms'][a]:.0f} ps  "
            f"flag {agg['flag_frac'][a]:.2f}  n_bl {agg['n_baselines'][a]:.0f}  r {radius[a]:.0f} m")
    failed = [a for a in range(n_ant) if not passed[a]]
    if failed:
        log("FAILED")
        for a in failed:
            log(f"  {ant_names[a]:<6s} {'; '.join(reasons[a])}")
    log(f"Recommended refant order: {','.join(ant_names[a] for a in recommended)}")

    title = f"{tag}   {args.data_column}   {', '.join(n for _, n in fields)}"
    plot_ranking(agg, score, passed, recommended, ant_names, radius, title, f'{base}_ranking.png')
    plot_scan_heatmaps(per_scan, scan_labels, ant_names, title, f'{base}_scan_heatmaps.png')
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        plot_bin_heatmap(np.nanmedian(np.array(bin_excess_all), axis=0), bin_freq, ant_names, title,
                         f'{base}_bin_heatmap.png')
    if args.make_grids:
        for p, pol in enumerate(POLS):
            plot_phase_grid([r['th_bb'] for r in scan_results], t_hours, ant_names, passed, recommended,
                            p, f'{pol} antenna phase about scan mean [deg]', title,
                            f'{base}_phase_grid_{pol}.png')
        xy = [(r['th_bb'][:, :1] - r['th_bb'][:, 1:]) for r in scan_results]   # XX - YY, (n_t, 1, n_ant)
        plot_phase_grid(xy, t_hours, ant_names, passed, recommended, 0,
                        'XX - YY antenna phase [deg]', title, f'{base}_phase_grid_XYdiff.png')
    plot_array_map(east, north, score, passed, recommended, ant_names, title, f'{base}_array_map.png')
    log(f"Outputs written to {base}_*")
    log("Done")


if __name__ == '__main__':
    try:
        main()
    except Exception as exc:
        log(f"ERROR: {exc}")
        raise
