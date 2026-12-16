#!/usr/bin/env python3
"""Add SUB_DATA (data minus the sky model) and SRC_MODEL_DATA (WSClean-predicted target model) columns to an MS."""
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from pyrap.tables import table
from scipy.ndimage import distance_transform_edt


# =============================================================================
# SETTINGS
# =============================================================================

MS_NAME        = '1648429574_sdp_l0_1024ch_4U1543-475.ms'    # Measurement Set to add the columns to
DATA_COLUMN    = 'DATA'             # visibilities to subtract from (in 3GC, DATA holds the pre-peel calibrated data)
MODEL_COLUMN   = 'MODEL_DATA'       # full sky model visibilities
SUB_COLUMN     = 'SUB_DATA'         # new column: DATA_COLUMN - MODEL_COLUMN
SRC_COLUMN     = 'SRC_MODEL_DATA'   # new column: the target model predicted by WSClean
SRC_MODEL_GLOB = 'IMAGES/4U1543-475/img_1648429574_sdp_l0_1024ch_4U1543-475.ms_*zoom*'   # target model images; only the IQUV channel models are used
REGION         = 'circle[[256.5pix, 269.5pix], 4pix]'   # CASA pixel circle (0-based x, y); model pixels outside it are zeroed. '' = whole model
WSCLEAN        = 'wsclean'          # WSClean command (prefix with 'singularity exec <container>' if needed)
WSC_EXTRA      = ''                 # extra predict options, e.g. '-field 0 -j 16 -abs-mem 100'
ROW_CHUNK      = 50000              # rows held in memory at once while subtracting (~1.6 GB per column at 1024 ch x 4 corr)
SAMPLE_STRIDE  = 100                # every Nth row is used for the amplitude statistics in the log
OVERWRITE      = False              # True: redo both steps even if their columns are already complete
DRY_RUN        = False              # True: only check the MS, model images and WSClean are accessible; nothing is written
PLOT           = True               # True: plot SUB_COLUMN at the end (XX/YY and XY/YX vs baseline, fringe rates, XX/YY ratio vs HA)
PLOT_MAX_BL_M  = 300.0              # only projected baselines shorter than this (m) are plotted
PLOT_BINS      = 15                 # baseline bins for the median lines
PLOT_PNG       = f'{{pair}}_vs_baseline_lt{round(PLOT_MAX_BL_M)}m.png'   # output plots ({pair} = XX_YY or XY_YX), named after the baseline cut
DIAG_MAX_BL_M  = 60.0               # fringe-rate and XX/YY ratio diagnostics use only projected baselines shorter than this (m)
FRINGE_MAX     = 2.0                # fringe-rate axis half-width, in units of the baseline's sky rate omega_E |b|
FRINGE_NRATE   = 201                # fringe-rate grid points
FRINGE_PNG     = f'fringe_rate_lt{round(DIAG_MAX_BL_M)}m.png'           # fringe-rate spectrum plot
RATIO_PNG      = f'XX_YY_ratio_vs_HA_lt{round(DIAG_MAX_BL_M)}m.png'     # XX/YY vector ratio plot
EMPTY_PIX_RMSYNTH = True            # True: RM-synthesise an emission-free pixel of the channel image cutouts at the end
EMPTY_PIXEL    = None               # (x, y) 0-based pixel to use; None = the model-free pixel farthest from any clean component
EMPTY_PIX_EDGE = 32                 # automatic choice stays at least this many pixels from the cutout edge
EMPTY_PIX_DIR  = 'RESULTS/EMPTY_PIXEL'   # output folder (a subfolder, so RMSYNTH_02's RESULTS/*_rmsynth.txt glob ignores it)
RMSYN_FLAGS    = '-S -v -b -l 2500 -o 4 -s 10 --super-resolution'   # rmsynth1d options (RMSYNTH_02's, plus -b: 64-bit, else FINUFFT can fail its tolerance)
RMCLEAN_FLAGS  = '-S -v -c -9 -w -4'                             # rmclean1d options (RMSYNTH_02 with the config defaults)
STACK_QUV      = True               # True: stack the Q, U, V channel images, Q/U Faraday-derotated to a common lambda^2, into a PNG
STACK_RM       = 150.0              # rotation measure assumed for the derotation (rad/m^2)
STACK_PNG      = f'QUV_stack_RM{round(STACK_RM)}.png'           # stacked Q, U, V and total polarisation plot
STACK_I_LEVELS = (5, 10, 20, 40, 80, 160)   # stacked Stokes I contour levels, in multiples of its noise

CORR_NAMES     = ('XX', 'XY', 'YX', 'YY')   # MeerKAT linear-feed correlations, in MS order
DONE_KEYWORD   = 'SUB_SRC_COMPLETE'         # column keyword recording how a finished column was made
REGION_DIR     = 'region_models'            # subfolder (next to the models) for the region-masked copies
OMEGA_E        = 7.2921159e-5               # Earth rotation rate (rad/s)
C_LIGHT        = 299792458.0                # speed of light (m/s)
MEERKAT_LAT    = -30.71317                  # array latitude (deg)
MEERKAT_LON    = 21.44389                   # array longitude (deg, east)


# =============================================================================
# LOGGING
# =============================================================================

def msg(txt):
    """Print a timestamped log line."""
    print(time.strftime(' %Y-%m-%d %H:%M:%S | ') + txt, flush=True)


def step(title):
    """Print a banner for the next step."""
    msg('=' * 20 + f' {title} ' + '=' * 20)


def median_amp(vis, flags):
    """Median unflagged amplitude per correlation in mJy, as text (NaN where all are flagged)."""
    out = []
    for k, name in enumerate(CORR_NAMES[:vis.shape[-1]]):
        good = ~flags[..., k]
        out.append(f'{name} {1e3 * float(np.median(np.abs(vis[..., k][good]))) if good.any() else np.nan:9.2f}')
    return ', '.join(out)


def column_amps(ms, cols):
    """Log the median unflagged amplitude of each column over every SAMPLE_STRIDE-th row."""
    with table(ms, ack=False) as tt:
        n = len(range(0, tt.nrows(), SAMPLE_STRIDE))
        flags = tt.getcol('FLAG', 0, n, SAMPLE_STRIDE)
        msg(f'  Median unflagged amplitude (mJy) over {n} sampled rows ({100 * flags.mean():.1f}% of samples flagged):')
        for c in cols:
            vis = tt.getcol(c, 0, n, SAMPLE_STRIDE)
            msg(f'    {c:<15} {median_amp(vis, flags)}' + ('   WARNING: column is all zero' if not vis.any() else ''))


# =============================================================================
# CHECKS
# =============================================================================

def check_models(pattern):
    """WSClean prefix and channel count of the Stokes IQUV channel models matching a glob, and any problems."""
    files = glob.glob(pattern)
    found = {}
    for f in files:
        m = re.match(r'(.+)-(\d{4})-([IQUV])-model\.fits$', f)   # per-channel IQUV models only (no MFS, Plin or Ptot)
        if m:
            found.setdefault(m[1], {}).setdefault(m[3], set()).add(int(m[2]))
    msg(f'Glob {pattern!r}: {len(files)} file(s), {sum(len(c) for s in found.values() for c in s.values())} '
        f'IQUV channel model(s) across {len(found)} WSClean prefix(es)')
    if len(found) != 1:
        return None, 0, [f'need IQUV channel models of exactly one WSClean prefix matching {pattern!r}; '
                         f'found {sorted(found) or "none"}']

    prefix, chans = found.popitem()
    nchan = 1 + max(max(c) for c in chans.values())
    msg(f'  Prefix: {prefix}')
    for s in 'IQUV':
        msg(f'  Stokes {s}: {len(chans.get(s, ()))} of {nchan} channel models')
    problems = [f'Stokes {s}: {nchan - len(chans.get(s, ()))} of {nchan} channel models missing'
                for s in 'IQUV' if chans.get(s, set()) != set(range(nchan))]
    problems += [f'{f} is not readable' for f in glob.glob(f'{glob.escape(prefix)}-[0-9]*-[IQUV]-model.fits')
                 if not os.access(f, os.R_OK)]

    first = f'{prefix}-0000-I-model.fits'
    if os.access(first, os.R_OK):
        h = fits.getheader(first)
        cell = abs(h['CDELT1']) * 3600.0
        msg(f'  Images: {h["NAXIS1"]} x {h["NAXIS2"]} px at {cell:.2f}"/px ({cell * h["NAXIS1"] / 60:.1f}\' across), '
            f'centre RA {h["CRVAL1"] % 360:.5f}, Dec {h["CRVAL2"]:.5f} deg')
        last = f'{prefix}-{nchan - 1:04d}-I-model.fits'
        if os.access(last, os.R_OK):
            msg(f'  Channel frequencies: {h["CRVAL3"] / 1e9:.4f} - {fits.getheader(last)["CRVAL3"] / 1e9:.4f} GHz')
    return prefix, nchan, problems


def column_status(tt, col, recipe):
    """'absent', 'complete' (made with this recipe), 'made with other settings' or 'incomplete' for a new column."""
    if col not in tt.colnames():
        return 'absent'
    done = tt.getcolkeywords(col).get(DONE_KEYWORD)
    if done == recipe:
        return 'complete'
    return 'made with other settings' if done else 'incomplete'


def mark_complete(ms, col, recipe):
    """Tag a column with the recipe it was made with, so a later run with the same settings skips it."""
    with table(ms, readonly=False, ack=False) as tt:
        tt.putcolkeyword(col, DONE_KEYWORD, recipe)
    msg(f'{col} marked complete ({recipe})')


def check_ms(ms, nchan, recipes):
    """Problems that would stop the new columns being written, and the status of each new column."""
    if not os.path.isdir(ms):
        return [f'{ms} not found'], {}
    problems = [] if os.access(ms, os.W_OK) else [f'{ms} is not writable']
    with table(ms, ack=False) as tt:
        cols = tt.colnames()
        nrows, shape = tt.nrows(), tt.getcell('DATA', 0).shape
        status = {c: column_status(tt, c, r) for c, r in recipes.items()}
    with table(f'{ms}::FIELD', ack=False) as ft:
        fields = list(ft.getcol('NAME'))
    with table(f'{ms}::SPECTRAL_WINDOW', ack=False) as st:
        freqs = st.getcol('CHAN_FREQ')

    msg(f'MS: {ms}')
    msg(f'  {nrows} rows, {shape[0]} channels x {shape[1]} correlations per row, '
        f'{freqs.min() / 1e9:.4f} - {freqs.max() / 1e9:.4f} GHz in {len(freqs)} SPW(s)')
    if nchan:
        msg(f'  {shape[0] / nchan:g} MS channel(s) per model channel')
    msg(f'  Fields: ' + ', '.join(f'{i}: {name}' for i, name in enumerate(fields))
        + ('' if len(fields) == 1 or '-field' in WSC_EXTRA else '   (WSClean predicts field 0 unless -field is in WSC_EXTRA)'))
    for c in (DATA_COLUMN, MODEL_COLUMN):
        msg(f'  {c}: ' + ('present' if c in cols else 'absent'))
    for c, s in status.items():
        action = 'will be redone (OVERWRITE)' if s == 'complete' and OVERWRITE else \
                 'its step will be skipped' if s == 'complete' else 'will be (re)made'
        msg(f'  {c}: {s}, {action}')
    problems += [f'{ms} has no {c} column' for c in (DATA_COLUMN, MODEL_COLUMN) if c not in cols]

    need = sum(c not in cols for c in (SUB_COLUMN, SRC_COLUMN)) * nrows * int(np.prod(shape)) * 8   # complex64
    free = shutil.disk_usage(ms).free
    msg(f'  New columns need ~{need / 1024 ** 3:.1f} GB on disk; {free / 1024 ** 3:.1f} GB free')
    if need > free:
        problems.append(f'not enough disk space for the new columns ({need / 1024 ** 3:.1f} GB needed)')

    if DATA_COLUMN in cols and MODEL_COLUMN in cols:
        column_amps(ms, (DATA_COLUMN, MODEL_COLUMN))
    return problems, status


def check_wsclean():
    """Problems running WSClean, including support for -model-column."""
    out = subprocess.run(WSCLEAN, shell=True, capture_output=True, text=True)   # no arguments: prints the help
    text = out.stdout + out.stderr
    version = next((line.strip() for line in text.splitlines() if 'WSClean version' in line), None)
    if version is None:
        return [f'could not run {WSCLEAN!r}: {text.strip()[-300:]}']
    ok = '-model-column' in text
    msg(f'WSClean: {version}; -model-column ' + ('supported' if ok else 'NOT supported'))
    return [] if ok else ['this WSClean has no -model-column option']


# =============================================================================
# REGION
# =============================================================================

def parse_region(region):
    """(x, y, radius) in 0-based pixels from a CASA pixel circle such as 'circle[[256.5pix, 269.5pix], 4pix]', or None."""
    num = r'\s*([-+]?[\d.]+(?:[eE][-+]?\d+)?)\s*(?:pix)?\s*'
    m = re.fullmatch(rf'\s*circle\s*\[\s*\[{num},{num},?\s*\]\s*,{num}\]\s*', region)
    return tuple(float(v) for v in m.groups()) if m else None


def region_models(prefix, nchan, x, y, r, write):
    """Zero every model pixel outside the circle: log the model flux kept per Stokes and, if write, save the masked copies."""
    out_prefix = os.path.join(os.path.dirname(prefix), REGION_DIR, os.path.basename(prefix))
    h = fits.getheader(f'{prefix}-0000-I-model.fits')
    ny, nx = h['NAXIS2'], h['NAXIS1']
    yy, xx = np.indices((ny, nx))
    inside = (xx - x) ** 2 + (yy - y) ** 2 <= r ** 2   # numpy [y, x] indices are CASA's 0-based pixels
    msg(f'Region: centre (x, y) = ({x:g}, {y:g}), radius {r:g} px -> {inside.sum()} of {nx * ny} pixels kept')
    if not inside.any():
        return out_prefix, ['the region contains no model pixels']
    if write:
        os.makedirs(os.path.dirname(out_prefix), exist_ok=True)

    stack_i = np.zeros((ny, nx))
    msg('  Mean model flux per channel (mJy), whole image vs inside the region; component pixels over all channels:')
    for s in 'IQUV':
        total = kept = 0.0
        n_kept = n_zeroed = 0
        for ch in range(nchan):
            with fits.open(f'{prefix}-{ch:04d}-{s}-model.fits') as hdul:
                data = hdul[0].data
                img = np.nan_to_num(data.reshape(ny, nx))
                total, kept = total + img.sum(), kept + img[inside].sum()
                n_kept += np.count_nonzero(img[inside])
                n_zeroed += np.count_nonzero(img[~inside])
                if s == 'I':
                    stack_i += img
                if write:
                    hdul[0].data = np.where(inside, img, 0.0).astype(data.dtype).reshape(data.shape)
                    hdul[0].header['HISTORY'] = f'Model zeroed outside {REGION}'
                    hdul.writeto(f'{out_prefix}-{ch:04d}-{s}-model.fits', overwrite=True)
        frac = f'{100 * kept / total:6.1f}%' if total else '    n/a'
        msg(f'    Stokes {s}: whole {1e3 * total / nchan:10.4f}, region {1e3 * kept / nchan:10.4f} ({frac}); '
            f'{n_kept} kept, {n_zeroed} zeroed')

    for label, img in (('anywhere', stack_i), ('inside the region', np.where(inside, stack_i, -np.inf))):
        yb, xb = np.unravel_index(np.argmax(img), img.shape)
        msg(f'  Brightest Stokes I model pixel {label} (summed over channels): (x, y) = ({xb}, {yb}), '
            f'{1e3 * stack_i[yb, xb] / nchan:.4f} mJy/channel, {np.hypot(xb - x, yb - y):.1f} px from the region centre')
    if write:
        msg(f'Wrote {4 * nchan} masked model(s) to {out_prefix}-*-model.fits')
    return out_prefix, []


# =============================================================================
# COLUMNS
# =============================================================================

def add_column(ms, colname):
    """Add a column shaped like DATA; an existing one is kept and its contents overwritten later."""
    with table(ms, readonly=False, ack=False) as tt:
        if colname in tt.colnames():
            msg(f'{colname} exists: skipping creation, contents will be overwritten')
            return
        desc = tt.getcoldesc('DATA')
        desc['name'] = colname
        desc['comment'] = desc['comment'].replace(' ', '_')
        tt.addcols(desc)
        msg(f'Added {colname}')


def subtract_columns(ms, data_col, model_col, out_col, rowchunk):
    """Write data_col - model_col into out_col, one spectral window and row chunk at a time."""
    t0 = time.time()
    with table(ms, readonly=False, ack=False) as tt:
        for spw in np.unique(tt.getcol('DATA_DESC_ID')):
            sel = tt.query(f'DATA_DESC_ID=={spw}')
            nrows = sel.nrows()
            msg(f'SPW {spw}: {nrows} rows in {-(-nrows // rowchunk)} chunk(s) of up to {rowchunk}')
            for r0 in range(0, nrows, rowchunk):
                nr = min(rowchunk, nrows - r0)
                data, model = sel.getcol(data_col, r0, nr), sel.getcol(model_col, r0, nr)
                sub = data - model
                sel.putcol(out_col, sub, r0, nr)
                flags = sel.getcol('FLAG', r0, nr)[::SAMPLE_STRIDE]
                msg(f'  rows {r0}-{r0 + nr - 1} ({100 * (r0 + nr) / nrows:.0f}%, {time.time() - t0:.0f} s), '
                    'median unflagged amplitude (mJy):')
                for c, x in ((data_col, data), (model_col, model), (out_col, sub)):
                    msg(f'    {c:<15} {median_amp(x[::SAMPLE_STRIDE], flags)}')
            sel.close()
    msg(f'Subtraction done in {time.time() - t0:.0f} s')


def predict_command(ms, prefix, nchan):
    """WSClean call predicting the IQUV model images straight into SRC_COLUMN (MODEL_DATA is left alone)."""
    return f'{WSCLEAN} -predict -model-column {SRC_COLUMN} -name {prefix} -channels-out {nchan} -pol IQUV {WSC_EXTRA} {ms}'


# =============================================================================
# PLOT
# =============================================================================

def load_short_baselines(ms, cols, max_m):
    """Projected baseline length (m) and channel-averaged unflagged visibilities (Jy, all four correlations) per column, for short cross-correlations."""
    with table(ms, ack=False) as tt:
        uvw = tt.getcol('UVW')
        cross = tt.getcol('ANTENNA1') != tt.getcol('ANTENNA2')   # no autocorrelations
        bl = np.hypot(uvw[:, 0], uvw[:, 1])
        rows = np.where(cross & (bl < max_m))[0]
        msg(f'{len(rows)} of {tt.nrows()} rows are cross-correlations shorter than {max_m:g} m')
        sel = tt.selectrows(rows)
        flags = sel.getcol('FLAG')
        n_good = (~flags).sum(axis=1)                            # unflagged channels per row and correlation
        vis = {}
        for c in cols:
            vis[c] = np.where(flags, 0, sel.getcol(c)).sum(axis=1) / np.maximum(n_good, 1)
            vis[c][n_good == 0] = np.nan                         # every channel flagged
        tags = {c: sel.getcolkeywords(c).get(DONE_KEYWORD, 'no completion tag') for c in cols}
    return bl[rows], vis, tags


def plot_corr_pair(ms, bl, vis, tags, pair):
    """Scatter the amplitudes of two correlations against baseline length with binned medians, one panel per column."""
    out_png = PLOT_PNG.format(pair='_'.join(pair))
    edges = np.linspace(0, PLOT_MAX_BL_M, PLOT_BINS + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    fig, axes = plt.subplots(len(vis), 1, figsize=(9, 4 * len(vis)), sharex=True, squeeze=False)
    for ax, c in zip(axes[:, 0], vis):
        top = 0.0
        for corr, colour in zip(pair, ('C0', 'C3')):
            amp = 1e3 * np.abs(vis[c][:, CORR_NAMES.index(corr)])
            ok = np.isfinite(amp)
            b, a = bl[ok], amp[ok]
            idx = np.digitize(b, edges) - 1
            med = [np.median(a[idx == i]) if np.any(idx == i) else np.nan for i in range(PLOT_BINS)]
            ax.scatter(b, a, s=2, alpha=0.15, color=colour, rasterized=True)
            ax.plot(centres, med, '-o', ms=3, color=colour, label=f'{corr}: median {np.median(a):.2f} mJy')
            top = max(top, np.percentile(a, 99.5))
            msg(f'  {c} {corr}: median {np.median(a):.3f} mJy over {ok.sum()} rows')
        ax.set_ylim(0, 1.1 * top)
        ax.set_ylabel('|V| channel-averaged (mJy)')
        ax.set_title(f'{c}   [{os.path.basename(tags[c])}]', fontsize=8)
        ax.legend(loc='upper right', fontsize=8)
        ax.grid(alpha=0.3)
    axes[-1, 0].set_xlabel('Projected baseline length (m)')
    fig.suptitle(f'{ms}: {" and ".join(pair)}, baselines < {PLOT_MAX_BL_M:g} m ({len(bl)} rows)', fontsize=10)
    fig.tight_layout()
    fig.savefig(out_png, dpi=130)
    plt.close(fig)
    msg(f'Saved {out_png}')


# =============================================================================
# SHORT-BASELINE DIAGNOSTICS
# =============================================================================

def load_baselines(ms, col, max_m):
    """Per-baseline time series of XX and YY in one column for cross-correlations shorter than max_m, plus channel frequencies and phase centre."""
    with table(ms, ack=False) as tt:
        uvw = tt.getcol('UVW')
        a1, a2 = tt.getcol('ANTENNA1'), tt.getcol('ANTENNA2')
        rows = np.where((a1 != a2) & (np.hypot(uvw[:, 0], uvw[:, 1]) < max_m))[0]
        sel = tt.selectrows(rows)
        time_s, data, flags = sel.getcol('TIME'), sel.getcol(col)[..., [0, 3]], sel.getcol('FLAG')[..., [0, 3]]
    with table(f'{ms}::ANTENNA', ack=False) as at:
        names = at.getcol('NAME')
    with table(f'{ms}::SPECTRAL_WINDOW', ack=False) as st:
        nu = st.getcol('CHAN_FREQ')[0]
    with table(f'{ms}::FIELD', ack=False) as ft:
        ra, dec = ft.getcol('PHASE_DIR')[0, 0]

    baselines = []
    for i, j in sorted(set(zip(a1[rows], a2[rows]))):
        k = np.where((a1[rows] == i) & (a2[rows] == j))[0]
        k = k[np.argsort(time_s[k])]
        if len(k) < 2:                                           # a fringe rate needs at least two times
            continue
        b_uvw = uvw[rows][k]
        baselines.append({'name': f'{names[i]}-{names[j]}', 'length': float(np.median(np.hypot(b_uvw[:, 0], b_uvw[:, 1]))),
                          't': time_s[k], 'uvw': b_uvw, 'vis': np.where(flags[k], 0, data[k]), 'good': ~flags[k]})
    baselines.sort(key=lambda b: b['length'])
    msg(f'{len(baselines)} baseline(s) shorter than {max_m:g} m in {col}: '
        + ', '.join(f'{b["name"]} ({b["length"]:.0f} m, {len(b["t"])} times)' for b in baselines))
    return baselines, nu, ra, dec


def hour_and_parallactic_angle(time_s, ra, dec):
    """Hour angle (h) and parallactic angle (deg) of the phase centre at MS times (MJD seconds, UTC)."""
    gmst = np.radians(280.46061837 + 360.98564736629 * (time_s / 86400.0 + 2400000.5 - 2451545.0))
    ha = (gmst + np.radians(MEERKAT_LON) - ra + np.pi) % (2 * np.pi) - np.pi
    lat = np.radians(MEERKAT_LAT)
    pa = np.arctan2(np.sin(ha), np.tan(lat) * np.cos(dec) - np.sin(dec) * np.cos(ha))
    return np.degrees(ha) / 15.0, np.degrees(pa)


def fringe_rate_spectrum(b, nu, x):
    """XX and YY power against fringe rate x (units of omega_E |b|): a DFT over time per channel, power summed over channels."""
    t = b['t'] - b['t'].mean()
    rate = x * OMEGA_E * b['length']                             # w-rate grid (m/s); phase = 2 pi nu rate t / c
    power = np.zeros((2, len(x)))
    for c0 in range(0, len(nu), 128):                            # channel blocks keep the kernel small
        ker = np.exp(-2j * np.pi * np.outer(t, nu[c0:c0 + 128])[..., None] * rate / C_LIGHT)
        for k in range(2):
            power[k] += (np.abs(np.einsum('tc,tcr->cr', b['vis'][:, c0:c0 + 128, k], ker)) ** 2).sum(axis=0)
    return power / np.maximum(b['good'].sum(axis=(0, 1)), 1)[:, None]   # per unflagged sample


def plot_fringe_rates(baselines, nu):
    """Image of the normalised XX and YY fringe-rate spectra, one row per baseline, with the ground-fixed signal track."""
    x = np.linspace(-FRINGE_MAX, FRINGE_MAX, FRINGE_NRATE)
    fig, axes = plt.subplots(1, 2, figsize=(12, 1.2 + 0.45 * len(baselines)), sharey=True, squeeze=False)
    spectra = [fringe_rate_spectrum(b, nu, x) for b in baselines]
    for k, (ax, corr) in enumerate(zip(axes[0], ('XX', 'YY'))):
        img = np.array([s[k] / s[k].max() if s[k].max() > 0 else s[k] for s in spectra])
        ax.imshow(np.log10(np.maximum(img, 1e-4)), aspect='auto', origin='lower', cmap='viridis', vmin=-3, vmax=0,
                  extent=(-FRINGE_MAX, FRINGE_MAX, -0.5, len(baselines) - 0.5))
        for n, b in enumerate(baselines):
            wdot = np.gradient(b['uvw'][:, 2], b['t']) / (OMEGA_E * b['length'])   # ground-fixed signal: rate = +/- dw/dt
            for sign in (1, -1):
                ax.plot(sorted((sign * wdot.min(), sign * wdot.max())), [n, n], color='w', lw=2, alpha=0.8)
        ax.axvline(0, color='r', lw=0.8, ls='--')
        ax.set_title(f'{SUB_COLUMN} {corr}: log10 power / peak (red: phase centre, white: +/- dw/dt)', fontsize=9)
        ax.set_xlabel('Fringe rate / (omega_E |b|)')
    axes[0, 0].set_yticks(range(len(baselines)))
    axes[0, 0].set_yticklabels([f'{b["name"]} ({b["length"]:.0f} m)' for b in baselines], fontsize=7)
    fig.tight_layout()
    fig.savefig(FRINGE_PNG, dpi=130)
    plt.close(fig)
    for b, s in zip(baselines, spectra):
        msg(f'  {b["name"]}: peak fringe rate XX {x[np.argmax(s[0])]:+.2f}, YY {x[np.argmax(s[1])]:+.2f} (units of omega_E |b|)')
    msg(f'Saved {FRINGE_PNG}')


def plot_xx_yy_ratio(baselines, ra, dec):
    """Per-baseline XX/YY vector ratio (sum XX YY* / sum |YY|^2 over channels) against hour angle, with the parallactic angle."""
    fig, (ax_a, ax_p, ax_pa) = plt.subplots(3, 1, figsize=(10, 10), sharex=True)
    for n, b in enumerate(baselines):
        both = b['good'][..., 0] & b['good'][..., 1]
        xx, yy = np.where(both, b['vis'][..., 0], 0), np.where(both, b['vis'][..., 1], 0)
        den = (np.abs(yy) ** 2).sum(axis=1)
        ratio = np.where(den > 0, (xx * np.conj(yy)).sum(axis=1) / np.where(den > 0, den, 1), np.nan)
        ha, pa = hour_and_parallactic_angle(b['t'], ra, dec)
        colour = plt.cm.tab20(n % 20)
        ax_a.plot(ha, np.abs(ratio), '.', ms=3, color=colour, label=f'{b["name"]} ({b["length"]:.0f} m)')
        ax_p.plot(ha, np.degrees(np.angle(ratio)), '.', ms=3, color=colour)
        ok = np.isfinite(ratio)
        if ok.any():
            msg(f'  {b["name"]}: median |XX/YY| {np.median(np.abs(ratio[ok])):.3f}, mean phase '
                f'{np.degrees(np.angle(np.mean(ratio[ok] / np.abs(ratio[ok])))):+.1f} deg, '
                f'HA {ha.min():+.2f} to {ha.max():+.2f} h, parallactic angle {pa.min():+.1f} to {pa.max():+.1f} deg')
    t_all = np.concatenate([b['t'] for b in baselines])
    ha, pa = hour_and_parallactic_angle(np.sort(t_all), ra, dec)
    ax_pa.plot(ha, pa, 'k.', ms=2)
    ax_a.axhline(1, color='k', lw=0.6)
    ax_a.set_ylabel('|XX / YY|')
    ax_a.set_yscale('log')
    ax_p.axhline(0, color='k', lw=0.6)
    ax_p.set_ylabel('arg(XX / YY) (deg)')
    ax_p.set_ylim(-180, 180)
    ax_pa.set_ylabel('Parallactic angle (deg)')
    ax_pa.set_xlabel('Hour angle (h)')
    ax_a.legend(fontsize=7, ncol=3, loc='best')
    ax_a.set_title(f'{SUB_COLUMN}: XX/YY vector ratio per baseline < {DIAG_MAX_BL_M:g} m', fontsize=10)
    fig.tight_layout()
    fig.savefig(RATIO_PNG, dpi=130)
    plt.close(fig)
    msg(f'Saved {RATIO_PNG}')


# =============================================================================
# EMPTY-PIXEL RM SYNTHESIS
# =============================================================================

def check_empty_pixel(prefix, nchan):
    """Problems running the empty-pixel RM synthesis: missing Q/U channel images or RM-tools."""
    if not prefix:
        return ['no channel models found, so no emission-free pixel can be chosen']
    files = [f'{prefix}-{ch:04d}-{s}-image.fits' for ch in range(nchan) for s in 'QU']
    missing = [f for f in files if not os.access(f, os.R_OK)]
    tools = {t: shutil.which(t) is not None for t in ('rmsynth1d', 'rmclean1d')}
    msg(f'Empty-pixel RM synthesis: {len(files) - len(missing)} of {len(files)} Q/U channel images readable; '
        + ', '.join(f'{t} {"found" if ok else "NOT found"}' for t, ok in tools.items()))
    problems = [f'{len(missing)} Q/U channel image(s) missing or unreadable, e.g. {missing[0]}'] if missing else []
    return problems + [f'{t} not found' for t, ok in tools.items() if not ok]


def find_empty_pixel(prefix, nchan):
    """Mask of pixels with no clean component in any channel or Stokes, and the one farthest from every component (x, y)."""
    has_model = None
    for s in 'IQUV':
        for ch in range(nchan):
            img = np.nan_to_num(fits.getdata(f'{prefix}-{ch:04d}-{s}-model.fits').squeeze()) != 0
            has_model = img if has_model is None else has_model | img
    empty = ~has_model
    dist = distance_transform_edt(empty)
    m = EMPTY_PIX_EDGE
    dist[:m], dist[-m:], dist[:, :m], dist[:, -m:] = 0, 0, 0, 0   # keep away from the cutout edge
    y, x = np.unravel_index(np.argmax(dist), dist.shape)
    msg(f'{empty.sum()} of {empty.size} pixels have no clean component; farthest from any: '
        f'(x, y) = ({x}, {y}), {dist[y, x]:.0f} px away')
    return empty, int(x), int(y)


def empty_pixel_spectrum(prefix, nchan, empty, x, y):
    """Frequency, Q, U and per-channel noise (MAD over the model-free pixels) at pixel (x, y); usable channels only."""
    rows = []
    for ch in range(nchan):
        vals, noise = [], []
        for s in 'QU':
            with fits.open(f'{prefix}-{ch:04d}-{s}-image.fits') as hdul:
                img, freq = hdul[0].data.squeeze(), hdul[0].header['CRVAL3']
            sky = img[empty & np.isfinite(img)]
            vals.append(img[y, x])
            noise.append(1.4826 * np.median(np.abs(sky - np.median(sky))) if sky.size else np.nan)
        rows.append([freq, *vals, *noise])
    spec = np.array(rows, dtype=float)
    good = np.all(np.isfinite(spec), axis=1) & (spec[:, 3] > 0) & (spec[:, 4] > 0)   # blanked or flagged channels dropped
    spec = spec[good]
    snr = np.hypot(spec[:, 1], spec[:, 2]) / np.hypot(spec[:, 3], spec[:, 4])
    msg(f'{good.sum()} of {nchan} channels usable at (x, y) = ({x}, {y}): median noise Q {1e3 * np.median(spec[:, 3]):.3f}, '
        f'U {1e3 * np.median(spec[:, 4]):.3f} mJy/beam; median |P| / noise {np.median(snr):.2f}')
    return spec


def run_empty_pixel_rmsynth(prefix, nchan):
    """Write the Q/U spectrum of an emission-free pixel and run rmsynth1d and rmclean1d on it."""
    empty, x, y = find_empty_pixel(prefix, nchan)
    if EMPTY_PIXEL is not None:
        x, y = EMPTY_PIXEL
        msg(f'Using EMPTY_PIXEL (x, y) = ({x}, {y})' + ('' if empty[y, x] else '   WARNING: it has clean components'))
    spec = empty_pixel_spectrum(prefix, nchan, empty, x, y)
    os.makedirs(EMPTY_PIX_DIR, exist_ok=True)
    fname = os.path.join(EMPTY_PIX_DIR, f'{os.path.basename(prefix)}_emptypix_x{x}_y{y}_rmsynth.txt')
    np.savetxt(fname, spec)   # freq (Hz), Q, U, dQ, dU (Jy/beam): no Stokes I, which is ~0 here and would blow up Q/I, U/I
    msg(f'Wrote {fname}')
    for name, cmd in (('RM synthesis', f'rmsynth1d {fname} {RMSYN_FLAGS}'), ('RM-CLEAN', f'rmclean1d {fname} {RMCLEAN_FLAGS}')):
        msg('Running: ' + cmd)
        try:
            subprocess.run(cmd, shell=True, check=True)
        except subprocess.CalledProcessError as e:
            msg(f'WARNING: {name} failed (exit status {e.returncode}, see the error above); carrying on without it')
            break                                                # RM-CLEAN needs the RM synthesis output
    for suffix in ('_RMsynth.json', '_RMclean.json'):
        path = fname[:-len('.txt')] + suffix
        if os.path.exists(path):
            with open(path) as f:
                res = json.load(f)
            keys = ('phiPeakPIfit_rm2', 'dPhiPeakPIfit_rm2', 'ampPeakPIfit', 'snrPIfit')
            msg(f'  {os.path.basename(path)}: ' + ', '.join(f'{k} = {res[k]}' for k in keys if k in res))


# =============================================================================
# FARADAY-DEROTATED Q, U, V STACK
# =============================================================================

def stack_quv(prefix, nchan, rm):
    """Inverse-variance mean of the I, Q, U, V channel images: plain, and with Q/U derotated by rm to the mean lambda^2."""
    freqs = np.array([fits.getheader(f'{prefix}-{ch:04d}-Q-image.fits')['CRVAL3'] for ch in range(nchan)])
    lam2 = (C_LIGHT / freqs) ** 2
    lam2_0 = lam2.mean()
    acc, wsum, used = {}, {'I': 0.0, 'P': 0.0, 'V': 0.0}, 0
    for ch in range(nchan):
        img, sig = {}, {}
        for s in 'IQUV':
            img[s] = fits.getdata(f'{prefix}-{ch:04d}-{s}-image.fits').squeeze().astype(float)
            sig[s] = 1.4826 * np.nanmedian(np.abs(img[s] - np.nanmedian(img[s])))   # robust channel noise
        if not all(np.isfinite(v) and v > 0 for v in sig.values()):
            continue                                             # blanked or flagged channel
        i, q, u, v = (np.nan_to_num(img[s]) for s in 'IQUV')
        p_rot = (q + 1j * u) * np.exp(-2j * rm * (lam2[ch] - lam2_0))   # Faraday rotation back to lambda_0^2
        w = {'I': 1.0 / sig['I'] ** 2, 'P': 2.0 / (sig['Q'] ** 2 + sig['U'] ** 2), 'V': 1.0 / sig['V'] ** 2}   # one Q/U weight keeps the rotation consistent
        for key, val, wk in (('I', i, 'I'), ('Q', q, 'P'), ('U', u, 'P'), ('Qr', p_rot.real, 'P'), ('Ur', p_rot.imag, 'P'), ('V', v, 'V')):
            acc[key] = acc.get(key, 0.0) + w[wk] * val
        for wk in wsum:
            wsum[wk] += w[wk]
        used += 1
    msg(f'Stacked {used} of {nchan} channels; reference lambda^2 {lam2_0:.4f} m^2 '
        f'({C_LIGHT / np.sqrt(lam2_0) / 1e9:.4f} GHz), RM {rm:g} rad/m^2')
    weight_of = {'I': 'I', 'V': 'V'}                             # Q, U, Qr, Ur share the Q/U weight
    return {k: a / wsum[weight_of.get(k, 'P')] for k, a in acc.items()}, used, lam2_0


def plot_quv_stack(prefix, nchan):
    """PNG of the stacked Q, U, V and total polarisation sqrt(Q^2 + U^2 + V^2), plain (top) and Faraday-derotated (bottom), with Stokes I contours."""
    st, used, lam2_0 = stack_quv(prefix, nchan, STACK_RM)
    sig_i = 1.4826 * np.median(np.abs(st['I'] - np.median(st['I'])))
    levels = [sig_i * n for n in STACK_I_LEVELS if sig_i * n < st['I'].max()]
    msg(f'  Stokes I: peak {1e3 * st["I"].max():.3f} mJy/beam, noise {1e3 * sig_i:.4f} mJy/beam; '
        f'contours at {", ".join(f"{n:g}" for n in STACK_I_LEVELS[:len(levels)])} sigma')
    rows = (('plain', st['Q'], st['U'], st['V']), (f'derotated, RM {STACK_RM:g}', st['Qr'], st['Ur'], st['V']))
    ptot = [np.sqrt(q ** 2 + u ** 2 + v ** 2) for _, q, u, v in rows]
    lim = 1e3 * np.percentile(np.abs(np.concatenate([st[k].ravel() for k in ('Q', 'U', 'V', 'Qr', 'Ur')])), 99.9)
    pmax = 1e3 * max(p.max() for p in ptot)
    fig, axes = plt.subplots(2, 4, figsize=(17, 8.5))
    for r, ((label, q, u, v), p) in enumerate(zip(rows, ptot)):
        for c, (name, data, cmap, lo, hi) in enumerate((('Q', q, 'RdBu_r', -lim, lim), ('U', u, 'RdBu_r', -lim, lim),
                                                       ('V', v, 'RdBu_r', -lim, lim), ('sqrt(Q²+U²+V²)', p, 'inferno', 0, pmax))):
            im = axes[r, c].imshow(1e3 * data, origin='lower', cmap=cmap, vmin=lo, vmax=hi)
            if levels:
                axes[r, c].contour(st['I'], levels=levels, colors='c' if cmap == 'inferno' else 'k', linewidths=0.6)
            axes[r, c].set_title(f'{name}, {label}', fontsize=9)
            fig.colorbar(im, ax=axes[r, c], fraction=0.046, label='mJy/beam')
        yb, xb = np.unravel_index(np.argmax(p), p.shape)
        msg(f'  {label}: peak total polarisation {1e3 * p[yb, xb]:.3f} mJy/beam at (x, y) = ({xb}, {yb})')
    fig.suptitle(f'{os.path.basename(prefix)}: {used} channels, Q/U derotated to {C_LIGHT / np.sqrt(lam2_0) / 1e9:.3f} GHz '
                 f'(RM {STACK_RM:g} rad/m²); Q, U, V not cross-hand corrected; contours: stacked Stokes I at '
                 f'{", ".join(f"{n:g}" for n in STACK_I_LEVELS[:len(levels)])} x {1e3 * sig_i:.3f} mJy/beam', fontsize=10)
    fig.tight_layout()
    fig.savefig(STACK_PNG, dpi=110)
    plt.close(fig)
    msg(f'Saved {STACK_PNG}')


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Check everything is accessible, then add SUB_COLUMN and SRC_COLUMN to MS_NAME."""
    t0 = time.time()
    ms = MS_NAME.rstrip('/')
    step('SETTINGS')
    msg(f'MS: {ms}')
    msg(f'{SUB_COLUMN} = {DATA_COLUMN} - {MODEL_COLUMN}')
    msg(f'{SRC_COLUMN} = WSClean IQUV predict of the models matching {SRC_MODEL_GLOB!r}')
    msg(f'Region: {REGION or "none (whole model)"}')
    msg(f'Overwrite complete columns: {OVERWRITE}')
    msg(f'Dry run: {DRY_RUN}')

    step('CHECK 1/5: MODEL IMAGES')
    prefix, nchan, model_problems = check_models(SRC_MODEL_GLOB)

    step('CHECK 2/5: REGION')
    predict_prefix, circle = prefix, None
    if not REGION:
        msg('No region: the whole model is predicted')
    elif (circle := parse_region(REGION)) is None:
        model_problems.append(f'could not read REGION {REGION!r}; expected e.g. circle[[256.5pix, 269.5pix], 4pix]')
    elif prefix and not model_problems:
        predict_prefix, region_problems = region_models(prefix, nchan, *circle, write=False)
        model_problems += region_problems
        out_dir = os.path.dirname(predict_prefix)
        if not os.access(out_dir if os.path.isdir(out_dir) else os.path.dirname(prefix), os.W_OK):
            model_problems.append(f'cannot write the masked models to {out_dir}')

    step('CHECK 3/5: MEASUREMENT SET')
    recipes = {SUB_COLUMN: f'{DATA_COLUMN} - {MODEL_COLUMN}',
               SRC_COLUMN: f'{prefix} IQUV' + (f' in {REGION}' if REGION else '')}
    problems, status = check_ms(ms, nchan, recipes)
    todo = {c: OVERWRITE or status.get(c) != 'complete' for c in recipes}

    step('CHECK 4/5: WSCLEAN')
    if todo[SRC_COLUMN]:
        problems += model_problems + check_wsclean()   # the models, region and WSClean only matter if the predict runs
        cmd = predict_command(ms, predict_prefix, nchan)
        msg('Predict command: ' + cmd)
    else:
        msg(f'Skipped: {SRC_COLUMN} is complete, no predict needed')

    step('CHECK 5/5: IMAGE PRODUCTS')
    if EMPTY_PIX_RMSYNTH:
        problems += check_empty_pixel(prefix, nchan)
    else:
        msg('Empty-pixel RM synthesis skipped: EMPTY_PIX_RMSYNTH is False')
    if STACK_QUV and prefix:
        missing = [f for ch in range(nchan) for s in 'IQUV' if not os.access(f := f'{prefix}-{ch:04d}-{s}-image.fits', os.R_OK)]
        msg(f'Q, U, V stack (I contours): {4 * nchan - len(missing)} of {4 * nchan} channel images readable')
        problems += [f'{len(missing)} I/Q/U/V channel image(s) missing or unreadable, e.g. {missing[0]}'] if missing else []
    elif STACK_QUV:
        problems.append('no channel models found, so no Q/U/V channel images to stack')
    else:
        msg('Q, U, V stack skipped: STACK_QUV is False')

    if problems:
        sys.exit('Problems found:\n' + '\n'.join('  - ' + p for p in problems))
    msg('All checks passed; to do: ' + (', '.join(c for c, t in todo.items() if t) or 'nothing'))
    if DRY_RUN:
        msg(f'Dry run: nothing written ({time.time() - t0:.0f} s)')
        return

    step('STEP 1/4: CREATE COLUMNS')
    for col in (c for c, t in todo.items() if t):
        add_column(ms, col)

    step(f'STEP 2/4: {SUB_COLUMN} = {DATA_COLUMN} - {MODEL_COLUMN}')
    if todo[SUB_COLUMN]:
        subtract_columns(ms, DATA_COLUMN, MODEL_COLUMN, SUB_COLUMN, ROW_CHUNK)
        mark_complete(ms, SUB_COLUMN, recipes[SUB_COLUMN])
    else:
        msg(f'Skipped: {SUB_COLUMN} is complete')

    step('STEP 3/4: REGION-MASKED MODELS')
    if todo[SRC_COLUMN] and circle:
        region_models(prefix, nchan, *circle, write=True)
    else:
        msg('Skipped: ' + ('no region' if not circle else f'{SRC_COLUMN} is complete'))

    step(f'STEP 4/4: PREDICT {SRC_COLUMN}')
    if todo[SRC_COLUMN]:
        t1 = time.time()
        subprocess.run(cmd, shell=True, check=True)
        msg(f'Predict done in {time.time() - t1:.0f} s')
        mark_complete(ms, SRC_COLUMN, recipes[SRC_COLUMN])
    else:
        msg(f'Skipped: {SRC_COLUMN} is complete')

    step('SUMMARY')
    column_amps(ms, (DATA_COLUMN, MODEL_COLUMN, SUB_COLUMN, SRC_COLUMN))

    if PLOT:
        step(f'PLOT: AMPLITUDES, BASELINES < {PLOT_MAX_BL_M:g} m')
        bl, vis, tags = load_short_baselines(ms, (SUB_COLUMN,), PLOT_MAX_BL_M)
        for pair in (('XX', 'YY'), ('XY', 'YX')):
            plot_corr_pair(ms, bl, vis, tags, pair)

        step(f'DIAGNOSTICS: {SUB_COLUMN}, BASELINES < {DIAG_MAX_BL_M:g} m')
        baselines, nu, ra, dec = load_baselines(ms, SUB_COLUMN, DIAG_MAX_BL_M)
        if baselines:
            plot_fringe_rates(baselines, nu)
            plot_xx_yy_ratio(baselines, ra, dec)

    if EMPTY_PIX_RMSYNTH:
        step('EMPTY-PIXEL RM SYNTHESIS')
        run_empty_pixel_rmsynth(prefix, nchan)

    if STACK_QUV:
        step(f'Q, U, V STACK, RM {STACK_RM:g} rad/m^2')
        plot_quv_stack(prefix, nchan)
    msg(f'Done in {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()


# =============================================================================
# CHECK IMAGES (run by hand afterwards, in the container)
# =============================================================================

# Dirty IQUV image of SUB_DATA, 8 channels, full field (5120 px at 1.1" = 1.56 deg): should be noise-like, with every modelled source subtracted
# wsclean -data-column SUB_DATA -pol IQUV -channels-out 8 -niter 0 -size 5120 5120 -scale 1.1asec -weight briggs 0 -minuvw-m 600 -no-update-model-required -name IMAGES/4U1543-475/check_SUB_DATA 1648429574_sdp_l0_1024ch_4U1543-475.ms

# Dirty Stokes I image of SRC_MODEL_DATA, 8 channels: the region-masked target model convolved with the PSF
# wsclean -data-column SRC_MODEL_DATA -pol I -channels-out 8 -niter 0 -size 512 512 -scale 1.1asec -weight briggs 0 -minuvw-m 600 -no-update-model-required -name IMAGES/4U1543-475/check_SRC_MODEL_DATA 1648429574_sdp_l0_1024ch_4U1543-475.ms
