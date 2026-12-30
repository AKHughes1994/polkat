#!/usr/bin/env python3
"""Coherently average SUB_DATA + SRC_MODEL_DATA at a target position into channel and time bins, with the noise from SUB_DATA at random off-source positions."""
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk
# Usage: python3 vis_spectra.py <ms>.vis_spectra.json   (settings file written by extra/setup_vis_spectra.py)

import glob
import json
import os
import sys
import time

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from pyrap.tables import table


# =============================================================================
# SETTINGS
# =============================================================================

if len(sys.argv) != 2:
    sys.exit('Usage: python3 vis_spectra.py <ms>.vis_spectra.json')
with open(sys.argv[1]) as f:
    S = json.load(f)                                   # settings written by extra/setup_vis_spectra.py

MS               = S['ms'].rstrip('/')                 # Measurement Set made by make_sub_src_columns.py
SUB_COLUMN       = S['VS_SUB_COLUMN']                  # data minus the full sky model: residuals only, used alone for the noise
SRC_COLUMN       = S['VS_SRC_COLUMN']                  # model inside the region; SUB_COLUMN + SRC_COLUMN = target plus residuals
MODEL_PREFIX     = S['model_prefix']                   # full sky model images, used to keep the noise positions off sources
TARGET           = SkyCoord(S['VS_TARGET_RA'], S['VS_TARGET_DEC'], unit=(u.hourangle, u.deg))   # position the visibilities are phase-rotated to
MIN_UV_M         = S['VS_MIN_UV_M']                    # shortest |uvw| used (m), as WSClean -minuvw-m
MAX_UV_M         = S['VS_MAX_UV_M'] or np.inf          # longest |uvw| used (m), as WSClean -maxuvw-m
MAX_UV_LAMBDA    = S['VS_MAX_UV_LAMBDA'] or np.inf     # longest uv distance used (wavelengths, per channel), as WSClean -maxuv-l
CHAN_MODE        = S['VS_CHAN_MODE']                   # 'lambda2', 'freq', 'frac' or 'nchan'
NBINS            = S['VS_NBINS']                       # bins across the band ('lambda2', 'freq'); None = the most that each hold a native channel
FRAC_WIDTH       = S['VS_FRAC_WIDTH']                  # fractional bin width ('frac')
FRAC_SPACE       = S['VS_FRAC_SPACE']                  # 'lambda2' or 'freq': the space FRAC_WIDTH is measured in
CHAN_BLOCK       = S['VS_CHAN_BLOCK']                  # native channels per bin ('nchan')
INTBIN           = S['VS_INTBIN']                      # integrations per time bin within each scan; None = one bin
INTEND           = S['VS_INTEND']                      # drop each scan's incomplete last bin
N_RANDOM         = S['VS_N_RANDOM']                    # random off-source positions for the noise
RANDOM_R_ARCSEC  = S['VS_RANDOM_R_ARCSEC']             # annulus around the target they are drawn from (arcsec)
EXCLUDE_ARCSEC   = S['VS_EXCLUDE_ARCSEC']              # minimum distance from any clean component (arcsec)
RANDOM_SEED      = S['VS_RANDOM_SEED']                 # fixes the positions between runs
BINNING_IN       = S['VS_BINNING_IN']                  # binning file to match; '' = make our own
ROW_CHUNK        = S['VS_ROW_CHUNK']                   # rows held in memory at once
OUT_DIR          = S['out_dir']                        # every output goes here

OUT_STEM         = f'{OUT_DIR}/{os.path.basename(MS)}_vis_spectra'
SPECTRA_TXT      = OUT_STEM + '.txt'                   # one row per (time bin, channel bin)
BINNING_JSON     = OUT_STEM + '_binning.json'          # the binning used; give it to another run as VS_BINNING_IN to match it
SUMMARY_TXT      = OUT_STEM + '_summary.txt'           # end-of-run statistics

C_LIGHT          = 299792458.0                         # speed of light (m/s)
DONE_KEYWORD     = 'SUB_SRC_COMPLETE'                  # completion tag written by make_sub_src_columns.py
SIGN_TEST_ROWS   = 20000                               # rows (from the middle of the MS) used to find the phase-rotation sign
STOKES           = 'IQUV'


# =============================================================================
# LOGGING
# =============================================================================

def msg(txt):
    """Print a timestamped log line."""
    print(time.strftime(' %Y-%m-%d %H:%M:%S | ') + txt, flush=True)


def step(title):
    """Print a banner for the next step."""
    msg('=' * 20 + f' {title} ' + '=' * 20)


def mad_sigma(x, axis):
    """Robust standard deviation (1.4826 x MAD) along an axis."""
    return 1.4826 * np.nanmedian(np.abs(x - np.nanmedian(x, axis=axis, keepdims=True)), axis=axis)


def iso(t):
    """MS time (MJD seconds) as an ISO string."""
    return Time(t / 86400.0, format='mjd').isot


# =============================================================================
# CHECKS
# =============================================================================

def check_columns(ms):
    """Problems with SUB_COLUMN and SRC_COLUMN: both must carry make_sub_src_columns.py's completion tag."""
    if not os.path.isdir(ms):
        return [f'{ms} not found']
    problems = []
    with table(ms, ack=False) as tt:
        cols = tt.colnames()
        for c in (SUB_COLUMN, SRC_COLUMN):
            tag = tt.getcolkeywords(c).get(DONE_KEYWORD) if c in cols else None
            msg(f'{c}: ' + (tag or ('present but no completion tag' if c in cols else 'absent')))
            if not tag:
                problems.append(f'{c} is missing or unfinished: run make_sub_src_columns.py first')
    return problems


def read_band(ms):
    """Native channel frequencies and edges (Hz) of the single spectral window, and any problems."""
    with table(f'{ms}::SPECTRAL_WINDOW', ack=False) as st:
        nu, width = st.getcol('CHAN_FREQ'), st.getcol('CHAN_WIDTH')
    if len(nu) != 1:
        return None, None, [f'{len(nu)} spectral windows; only one is supported']
    nu, width = nu[0], np.abs(width[0])
    if np.any(np.diff(nu) <= 0):
        return None, None, ['channel frequencies do not increase']
    edges = np.append(nu - width / 2, nu[-1] + width[-1] / 2)
    msg(f'{len(nu)} native channels, {edges[0] / 1e6:.3f} - {edges[-1] / 1e6:.3f} MHz, {np.median(width) / 1e3:.1f} kHz wide')
    return nu, edges, []


def read_binning_in():
    """The binning file to match (None if BINNING_IN is ''), and any problems."""
    if not BINNING_IN:
        msg('No binning file: making our own bins')
        return None, []
    try:
        with open(BINNING_IN) as f:
            binning = json.load(f)
    except (OSError, ValueError) as e:
        return None, [f'could not read VS_BINNING_IN {BINNING_IN}: {e}']
    if not {'channels', 'time'} <= set(binning):
        return None, [f'{BINNING_IN} has no channels or time section; is it a vis_spectra binning file?']
    msg(f"Binning file {BINNING_IN}: from {binning.get('ms')}, {len(binning['channels']['freq_edges_hz'])} channel bin(s), "
        f"{len(binning['time']['bins'])} time bin(s)")
    return binning, []


# =============================================================================
# POSITIONS
# =============================================================================

def load_components():
    """Sky positions of the clean components that could lie near a noise position (MFS models, else channel models), and the model WCS."""
    files = (sorted(glob.glob(f'{glob.escape(MODEL_PREFIX)}-MFS-[IQUV]-model.fits'))
             or sorted(glob.glob(f'{glob.escape(MODEL_PREFIX)}-[0-9][0-9][0-9][0-9]-[IQUV]-model.fits')))
    if not files:
        return None, None, [f'no model images {MODEL_PREFIX}-*-model.fits']
    has_model = None
    for f in files:
        img = np.nan_to_num(fits.getdata(f).squeeze()) != 0
        has_model = img if has_model is None else has_model | img
    wcs = WCS(fits.getheader(files[0])).celestial
    yy, xx = np.nonzero(has_model)
    comps = wcs.pixel_to_world(xx, yy)
    near = comps[comps.separation(TARGET).arcsec <= RANDOM_R_ARCSEC[1] + EXCLUDE_ARCSEC]   # only these can be close to a noise position
    msg(f'{len(files)} model image(s): {len(xx)} component pixel(s), {len(near)} within reach of the noise annulus')
    return near, wcs, []


def noise_positions(comps, wcs):
    """N_RANDOM random positions in the annulus around the target, inside the model image and clear of every clean component."""
    rng = np.random.default_rng(RANDOM_SEED)
    r_lo, r_hi = RANDOM_R_ARCSEC
    found, tries = [], 0
    while len(found) < N_RANDOM and tries < 200 * N_RANDOM:
        tries += 1
        r = np.sqrt(rng.uniform(r_lo ** 2, r_hi ** 2))        # uniform over the annulus area
        pos = TARGET.directional_offset_by(rng.uniform(0, 360) * u.deg, r * u.arcsec)
        if wcs.footprint_contains(pos) and (len(comps) == 0 or pos.separation(comps).min().arcsec > EXCLUDE_ARCSEC):
            found.append(pos)
    msg(f'{len(found)} noise position(s) {r_lo:g}-{r_hi:g}" from the target, > {EXCLUDE_ARCSEC:g}" from clean components ({tries} draws)')
    if len(found) < 10:
        sys.exit(f'only {len(found)} noise positions found; widen VS_RANDOM_R_ARCSEC or relax VS_EXCLUDE_ARCSEC')
    return found


def direction_cosines(positions, ra0, dec0):
    """(l, m, n - 1) of each position relative to the phase centre (ra0, dec0 in radians)."""
    ra, dec = positions.ra.rad, positions.dec.rad
    l = np.cos(dec) * np.sin(ra - ra0)
    m = np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)
    return np.stack([l, m, np.sqrt(1 - l ** 2 - m ** 2) - 1], axis=1)


def phase_sign(ms, nu, lmn):
    """Phase-rotation sign (+1 or -1) that recovers the target from SRC_COLUMN, WSClean's own prediction of it, on a sample of rows."""
    stride = max(1, len(nu) // 64)                              # every stride-th channel is plenty for the test
    with table(ms, ack=False) as tt:
        nr = min(SIGN_TEST_ROWS, tt.nrows())
        r0 = (tt.nrows() - nr) // 2
        src = tt.getcolslice(SRC_COLUMN, [0, 0], [len(nu) - 1, 3], [stride, 1], r0, nr)
        flag = tt.getcolslice('FLAG', [0, 0], [len(nu) - 1, 3], [stride, 1], r0, nr)
        uvw = tt.getcol('UVW', r0, nr)
        keep = (np.linalg.norm(uvw, axis=1) >= MIN_UV_M) & (tt.getcol('ANTENNA1', r0, nr) != tt.getcol('ANTENNA2', r0, nr))
    stokes_i = (src[keep, :, 0] + src[keep, :, 3]) / 2
    w = (~flag[keep, :, 0] & ~flag[keep, :, 3]).astype(float)
    phase = 2 * np.pi / C_LIGHT * np.outer(uvw[keep] @ lmn[0], nu[::stride])   # (rows, channels) towards the target
    amp = {sgn: np.sum(w * stokes_i * np.exp(1j * sgn * phase)).real / max(w.sum(), 1) for sgn in (1, -1)}
    sign = 1 if amp[1] >= amp[-1] else -1
    msg(f'Phase-sign test on {keep.sum()} rows of {SRC_COLUMN}: target Stokes I {1e3 * amp[1]:.3f} mJy with +, '
        f'{1e3 * amp[-1]:.3f} mJy with -; using {"+" if sign > 0 else "-"}')
    if amp[sign] < 3 * abs(amp[-sign]):
        msg('WARNING: neither sign clearly recovers the target: check VS_TARGET_RA/DEC, VS_REGION and SRC_COLUMN')
    return sign


# =============================================================================
# BINNING
# =============================================================================

def nearest_edge(x, targets):
    """Index of the value of the increasing array x nearest each target."""
    j = np.clip(np.searchsorted(x, targets), 1, len(x) - 1)
    return np.where(targets - x[j - 1] < x[j] - targets, j - 1, j)


def scheme_coord(edges, mode, space):
    """Channel edges in the space the bins are equal in, increasing: lambda^2 ('lambda2'), frequency ('freq'), log lambda^2 or log frequency ('frac')."""
    lam2 = (C_LIGHT / edges) ** 2
    x = np.log(lam2 if space == 'lambda2' else edges) if mode == 'frac' else lam2 if mode == 'lambda2' else edges
    return x if x[-1] > x[0] else -x


def channel_bins(edges, mode, space, nbins, width):
    """Native channel ranges (start, stop) of equal-width bins snapped to native channel edges, and the bin width in the mode's own space.

    nbins and width None: the most bins that each hold a native channel (one native channel where they are widest). 'nchan': width native channels per bin."""
    if mode == 'nchan':
        start = np.arange(0, len(edges) - width, width)          # len(edges) - 1 native channels; an incomplete top bin is dropped
        return np.column_stack([start, start + width]), int(width)
    x = scheme_coord(edges, mode, space)
    span = x[-1] - x[0]
    if nbins is None:
        width = width or np.diff(x).max()
        nbins = max(1, int(np.floor(span / width * (1 + 1e-9))))
    idx = np.unique(nearest_edge(x, np.linspace(x[0], x[-1], nbins + 1)))
    return np.column_stack([idx[:-1], idx[1:]]), span / nbins


def file_channel_bins(edges, binning):
    """The binning file's own channel bins if all their edges fall on native channel edges here, else None (a different band)."""
    pairs = np.array(binning['channels']['freq_edges_hz'])
    snapped = nearest_edge(edges, pairs.ravel()).reshape(pairs.shape)
    if not np.all(np.abs(edges[snapped] - pairs) <= 0.5 * np.diff(edges).min()):
        return None
    bins = snapped[snapped[:, 1] > snapped[:, 0]]
    msg(f'Channel bins: the {len(pairs)} bins of {BINNING_IN} fall on native channel edges here; using {len(bins)} of them')
    return bins


def unflagged_range(ms, nnat, starts, stops):
    """First and last native channel with unflagged data on any kept row (cross-correlation, inside the |uvw| cuts and a time bin)."""
    usable = np.zeros(nnat, bool)
    with table(ms, ack=False) as tt:
        nrows = tt.nrows()
        for r0 in range(0, nrows, ROW_CHUNK):
            nr = min(ROW_CHUNK, nrows - r0)
            bl = np.linalg.norm(tt.getcol('UVW', r0, nr), axis=1)
            keep = ((tt.getcol('ANTENNA1', r0, nr) != tt.getcol('ANTENNA2', r0, nr)) & (bl >= MIN_UV_M) & (bl <= MAX_UV_M)
                    & (row_time_bin(tt.getcol('TIME', r0, nr), starts, stops) >= 0))
            if keep.any():
                usable |= (~tt.getcol('FLAG', r0, nr)[keep]).any(axis=(0, 2))
    if not usable.any():
        sys.exit('every channel is flagged on the kept rows')
    first, last = np.flatnonzero(usable)[[0, -1]]
    msg(f'Unflagged channels {first}-{last} of 0-{nnat - 1}; the bins start at channel {first}')
    return int(first), int(last)


def time_bins(times, scans, dt):
    """[scan, start, stop] windows (MJD seconds) of the time bins: one over everything, or INTBIN integrations per bin within each scan (as SNAP)."""
    if INTBIN is None:
        return [[-1, times.min() - dt / 2, times.max() + dt / 2]]
    bins = []
    for s in np.unique(scans):
        ut = np.unique(times[scans == s])
        size = min(INTBIN, len(ut))                               # a bin as long as the scan or longer covers the whole scan
        n = len(ut) // size if INTEND else -(-len(ut) // size)
        for k in range(n):
            chunk = ut[k * size:(k + 1) * size]
            bins.append([int(s), chunk[0] - dt / 2, chunk[-1] + dt / 2])
        dropped = len(ut) - n * size if INTEND else 0
        msg(f'  scan {s}: {len(ut)} integration(s) -> {n} bin(s)' + (f', last {dropped} dropped' if dropped > 0 else ''))
    return bins


def row_time_bin(t, starts, stops):
    """Time bin of each row, -1 outside every bin."""
    b = np.searchsorted(starts, t, side='right') - 1
    return np.where((b >= 0) & (t < stops[np.maximum(b, 0)]), b, -1)


# =============================================================================
# AVERAGING
# =============================================================================

def accumulate(acc, macc, wacc, sub, model, w, uvw, nu, chan_of, lmn, sign):
    """Add rows to one time bin's sums: weighted residuals at every position and model at the target, phase-rotated at each native channel, into its channel bin."""
    phi = sign * 2 * np.pi / C_LIGHT * (uvw @ lmn.T)             # phase per Hz towards each position (rows, positions)
    wv, wm = w * sub, w * model
    rot = np.exp(1j * phi * nu[0])
    step_rot, dnu_prev = None, None
    for k in range(len(nu)):
        if k:
            dnu = nu[k] - nu[k - 1]
            if step_rot is None or not np.isclose(dnu, dnu_prev, rtol=1e-6):
                step_rot, dnu_prev = np.exp(1j * phi * dnu), dnu
            rot *= step_rot                                       # exp(i phi nu_k), stepped channel by channel
        b = chan_of[k]
        if b < 0:
            continue
        acc[b] += wv[:, k, :].T @ rot                             # (correlations, positions)
        macc[b] += wm[:, k, :].T @ rot[:, 0]                      # model at the target only
        wacc[b] += w[:, k, :].sum(axis=0)


def coherent_averages(ms, nu, chan_of, nbin, starts, stops, lmn, sign):
    """Natural-weighted means per time and channel bin: SUB_COLUMN + SRC_COLUMN at the target (position 0), SUB_COLUMN alone at the noise positions,
    SRC_COLUMN alone at the target; the weights and row counts."""
    ntb, npos = len(starts), len(lmn)
    acc = np.zeros((ntb, nbin, 4, npos), complex)
    macc = np.zeros((ntb, nbin, 4), complex)
    wacc = np.zeros((ntb, nbin, 4))
    n = dict(cross=0, short=0, long=0, untimed=0, kept=0, vis=0, lambda_cut=0)
    t0 = time.time()
    with table(ms, ack=False) as tt:
        has_ws = 'WEIGHT_SPECTRUM' in tt.colnames() and tt.iscelldefined('WEIGHT_SPECTRUM', 0)
        msg(f'Weights: {"WEIGHT_SPECTRUM" if has_ws else "WEIGHT (per row)"}, natural; {len(nu)} native channels into {nbin} bin(s), '
            f'{ntb} time bin(s), {npos} position(s)')
        nrows = tt.nrows()
        for r0 in range(0, nrows, ROW_CHUNK):
            nr = min(ROW_CHUNK, nrows - r0)
            uvw = tt.getcol('UVW', r0, nr)
            bl = np.linalg.norm(uvw, axis=1)                      # physical baseline length, as WSClean -minuvw-m
            tb = row_time_bin(tt.getcol('TIME', r0, nr), starts, stops)
            cross = tt.getcol('ANTENNA1', r0, nr) != tt.getcol('ANTENNA2', r0, nr)
            keep = cross & (bl >= MIN_UV_M) & (bl <= MAX_UV_M) & (tb >= 0)
            n['cross'] += cross.sum()
            n['short'] += (cross & (bl < MIN_UV_M)).sum()
            n['long'] += (cross & (bl > MAX_UV_M)).sum()
            n['untimed'] += (cross & (bl >= MIN_UV_M) & (bl <= MAX_UV_M) & (tb < 0)).sum()
            n['kept'] += keep.sum()
            if keep.any():
                src = tt.getcol(SRC_COLUMN, r0, nr)[keep]
                sub = tt.getcol(SUB_COLUMN, r0, nr)[keep]
                w = tt.getcol('WEIGHT_SPECTRUM', r0, nr)[keep] if has_ws else np.repeat(tt.getcol('WEIGHT', r0, nr)[keep][:, None, :], len(nu), axis=1)
                w = np.where(tt.getcol('FLAG', r0, nr)[keep], 0, w)
                uvw, tb = uvw[keep], tb[keep]
                too_long = np.hypot(uvw[:, 0], uvw[:, 1])[:, None] * nu[None, :] / C_LIGHT > MAX_UV_LAMBDA   # (rows, channels), as WSClean -maxuv-l
                w[too_long] = 0
                n['vis'] += too_long.size
                n['lambda_cut'] += too_long.sum()
                for b in np.unique(tb):
                    sel = tb == b
                    accumulate(acc[b], macc[b], wacc[b], sub[sel], src[sel], w[sel], uvw[sel], nu, chan_of, lmn, sign)
            msg(f'  rows {r0}-{r0 + nr - 1} ({100 * (r0 + nr) / nrows:.0f}%, {time.time() - t0:.0f} s): {keep.sum()} kept')
    with np.errstate(invalid='ignore', divide='ignore'):          # bins with no unflagged data become NaN
        means, model_means = acc / wacc[..., None], macc / wacc
    means[..., 0] += model_means                                  # target: residuals plus the region model; noise positions stay residuals only
    return means, model_means, wacc, n


def to_stokes(xx, xy, yx, yy):
    """Stokes I, Q, U, V from the four linear-feed correlations."""
    return {'I': (xx + yy) / 2, 'Q': (xx - yy) / 2, 'U': (xy + yx) / 2, 'V': (xy - yx) / 2j}


# =============================================================================
# OUTPUT
# =============================================================================

def write_spectra(nu, edges, cbins, tbins, weight, vis, noise, model):
    """Save one row per (time bin, channel bin): edges and centres, weight, and per Stokes the target visibility (real, imaginary), noise and model."""
    lam2 = (C_LIGHT / nu) ** 2
    rows = []
    for t, (scan, ts, te) in enumerate(tbins):
        for c, (s, e) in enumerate(cbins):
            row = [t, scan, ts, te, c, e - s, edges[s], edges[e], nu[s:e].mean(), lam2[s:e].mean(), weight[t, c]]
            for st in STOKES:
                row += [vis[st][t, c, 0].real, vis[st][t, c, 0].imag, noise[st][t, c], model[st][t, c].real]
            rows.append(row)
    header = ('tbin scan t_start_s t_stop_s cbin n_native freq_lo_Hz freq_hi_Hz freq_mean_Hz lambda2_mean_m2 weight '
              + ' '.join(f'{s}_re_Jy {s}_im_Jy {s}_noise_Jy {s}_model_Jy' for s in STOKES))
    np.savetxt(SPECTRA_TXT, np.array(rows), fmt='%.10g', header=header)
    msg(f'Saved {SPECTRA_TXT}')


def write_binning(edges, cbins, mode, space, width, tbins):
    """Save the channel and time binning, so another band or sub-array can be matched to it (VS_BINNING_IN)."""
    binning = {'ms': MS, 'created': time.strftime('%Y-%m-%d %H:%M:%S'), 'matched_to': BINNING_IN or None,
               'channels': {'mode': mode, 'space': space, 'width': width,
                            'freq_edges_hz': [[edges[s], edges[e]] for s, e in cbins], 'native_channels': [[int(s), int(e)] for s, e in cbins]},
               'time': {'intbin': INTBIN, 'intend': INTEND, 'bins': [[int(s), ts, te] for s, ts, te in tbins]},
               'cuts': {'min_uv_m': MIN_UV_M, 'max_uv_m': S['VS_MAX_UV_M'], 'max_uv_lambda': S['VS_MAX_UV_LAMBDA']}}
    with open(BINNING_JSON, 'w') as f:
        json.dump(binning, f, indent=1)
    msg(f'Saved {BINNING_JSON}')


def summary(n, tbins, vis, noise, model, weight):
    """Print and save the row cuts and, per Stokes, the medians of signal, noise and model over every bin with data."""
    lines = [f'Cross-correlation rows: {n["cross"]}; cut < {MIN_UV_M:g} m: {n["short"]}; cut > {S["VS_MAX_UV_M"]} m: {n["long"]}; '
             f'outside every time bin: {n["untimed"]}; kept: {n["kept"]}',
             f'Visibilities zeroed by the {S["VS_MAX_UV_LAMBDA"]} lambda cut: {n["lambda_cut"]} of {n["vis"]} '
             f'({100 * n["lambda_cut"] / max(n["vis"], 1):.2f}%)',
             f'{len(tbins)} time bin(s), {int(np.any(weight > 0, axis=1).sum())} with data; medians over every bin with data (mJy):']
    for s in STOKES:
        v, sig, m = vis[s][..., 0].real, noise[s], model[s].real
        lines.append(f'  Stokes {s}: signal {1e3 * np.nanmedian(v):+.4f}   noise {1e3 * np.nanmedian(sig):.4f}   '
                     f'model {1e3 * np.nanmedian(m):+.4f}   (vis - model) / noise {np.nanmedian((v - m) / sig):+.3f}')
    for line in lines:
        msg(line)
    with open(SUMMARY_TXT, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    msg(f'Saved {SUMMARY_TXT}')


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Check the inputs, make (or match) the bins, and coherently average the target and noise positions into them."""
    t0 = time.time()
    step('SETTINGS')
    msg(f'Settings file: {sys.argv[1]}')
    msg(f'MS: {MS}; visibilities {SUB_COLUMN} + {SRC_COLUMN}, natural weighting')
    msg(f'Target: {TARGET.to_string("hmsdms", sep=":", precision=3)}')
    msg(f'Baselines: |uvw| {MIN_UV_M:g} - {MAX_UV_M:g} m, uv <= {MAX_UV_LAMBDA:g} lambda per channel')

    step('CHECK 1/4: COLUMNS')
    problems = check_columns(MS)
    step('CHECK 2/4: BAND')
    nu, edges, band_problems = read_band(MS)
    problems += band_problems
    step('CHECK 3/4: CLEAN COMPONENTS')
    comps, wcs, comp_problems = load_components()
    problems += comp_problems
    step('CHECK 4/4: BINNING FILE')
    binning_in, bin_problems = read_binning_in()
    problems += bin_problems
    if problems:
        sys.exit('Problems found:\n' + '\n'.join('  - ' + p for p in problems))
    msg('All checks passed')
    os.makedirs(OUT_DIR, exist_ok=True)

    step('STEP 1/4: TIME AND CHANNEL BINS')
    with table(MS, ack=False) as tt:
        times, scans, dt = tt.getcol('TIME'), tt.getcol('SCAN_NUMBER'), float(np.median(tt.getcol('INTERVAL')))
    if binning_in:
        tbins = sorted(binning_in['time']['bins'], key=lambda b: b[1])
        msg(f'Time: the {len(tbins)} bin(s) of {BINNING_IN}')
    else:
        msg('Time: ' + ('one bin over the whole observation' if INTBIN is None else
                        f'{INTBIN} integration(s) of {dt:g} s per bin within each scan, flagged integrations included'))
        tbins = time_bins(times, scans, dt)
    starts, stops = np.array([b[1] for b in tbins]), np.array([b[2] for b in tbins])
    msg(f'{len(tbins)} time bin(s), {iso(starts[0])} to {iso(stops[-1])}')

    cbins = file_channel_bins(edges, binning_in) if binning_in else None
    if binning_in:
        ch = binning_in['channels']
        mode, space, nbins, width = ch['mode'], ch['space'], None, ch['width']
        if cbins is None:
            msg(f"Channel bins: {BINNING_IN} has a different band; applying its scheme ('{mode}', width {width:g}) here")
    else:
        mode, space = CHAN_MODE, FRAC_SPACE
        nbins, width = {'lambda2': (NBINS, None), 'freq': (NBINS, None), 'frac': (None, FRAC_WIDTH), 'nchan': (None, CHAN_BLOCK)}[mode]
    if cbins is None:
        first, last = unflagged_range(MS, len(nu), starts, stops)
        cbins, width = channel_bins(edges[first:last + 2], mode, space, nbins, width)   # bins span the unflagged channels only
        cbins = cbins + first
    chan_of = np.full(len(nu), -1)
    for b, (s, e) in enumerate(cbins):
        chan_of[s:e] = b
    lam2_edges = (C_LIGHT / edges) ** 2
    frac = (edges[cbins[:, 1]] - edges[cbins[:, 0]]) / (0.5 * (edges[cbins[:, 1]] + edges[cbins[:, 0]]))
    dlam2 = lam2_edges[cbins[:, 0]] - lam2_edges[cbins[:, 1]]
    msg(f"Channels: '{mode}'" + (f" in {space}" if mode == 'frac' else '') + f', {len(cbins)} bin(s) of {np.ptp(cbins, axis=1).min()}-'
        f'{np.ptp(cbins, axis=1).max()} native channels; dnu/nu {frac.min():.4g}-{frac.max():.4g}, '
        f'd(lambda^2) {dlam2.min():.4g}-{dlam2.max():.4g} m^2; {int((chan_of < 0).sum())} native channel(s) unused')

    step('STEP 2/4: POSITIONS')
    positions = SkyCoord([TARGET] + noise_positions(comps, wcs))
    with table(f'{MS}::FIELD', ack=False) as ft:
        if ft.nrows() > 1:
            msg(f'WARNING: {ft.nrows()} fields; using the phase centre of field 0')
        ra0, dec0 = ft.getcol('PHASE_DIR')[0, 0]
    lmn = direction_cosines(positions, ra0, dec0)
    msg(f'Target offset from the phase centre: l {np.degrees(lmn[0, 0]) * 3600:+.2f}", m {np.degrees(lmn[0, 1]) * 3600:+.2f}"')
    sign = phase_sign(MS, nu, lmn)

    step('STEP 3/4: COHERENT AVERAGING')
    means, model_means, wsum, counts = coherent_averages(MS, nu, chan_of, len(cbins), starts, stops, lmn, sign)
    vis = to_stokes(*np.moveaxis(means, -2, 0))                   # (time bins, channel bins, positions); position 0 is the target
    model = to_stokes(*np.moveaxis(model_means, -1, 0))           # (time bins, channel bins)
    noise = {s: mad_sigma(vis[s][..., 1:].real, -1) for s in STOKES}   # spread over the random positions
    weight = wsum[..., [0, 3]].mean(axis=-1)                      # mean XX, YY weight per bin

    step('STEP 4/4: OUTPUTS')
    write_spectra(nu, edges, cbins, tbins, weight, vis, noise, model)
    write_binning(edges, cbins, mode, space, width, tbins)
    summary(counts, tbins, vis, noise, model, weight)
    msg(f'Done in {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
