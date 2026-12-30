#!/usr/bin/env python3
"""Add SUB_DATA (data minus the full sky model) and SRC_MODEL_DATA (the model inside a sky region) to an MS, for vis_spectra.py."""
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk
# Usage: python3 make_sub_src_columns.py <ms>.vis_spectra.json   (settings file written by extra/setup_vis_spectra.py)
# Needs python-casacore, astropy and wsclean (with -model-column) in the same container

import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from pyrap.tables import table


# =============================================================================
# SETTINGS
# =============================================================================

if len(sys.argv) != 2:
    sys.exit('Usage: python3 make_sub_src_columns.py <ms>.vis_spectra.json')
with open(sys.argv[1]) as f:
    S = json.load(f)                       # settings written by extra/setup_vis_spectra.py

MS            = S['ms']                    # Measurement Set the columns are added to
DATA_COLUMN   = S['VS_DATA_COLUMN']        # calibrated, sky-frame visibilities
SUB_COLUMN    = S['VS_SUB_COLUMN']         # new column: DATA_COLUMN minus the full model
SRC_COLUMN    = S['VS_SRC_COLUMN']         # new column: the model inside REGION
MODEL_PREFIX  = S['model_prefix']          # WSClean prefix of the full IQUV channel models
REGION        = S['VS_REGION']             # CASA sky circle; model outside it is zeroed for SRC_COLUMN
PREDICT_CALL  = S['predict_call']          # WSClean predict template with {column}, {name} and {nchan}
OVERWRITE     = S['VS_OVERWRITE_COLUMNS']  # True: remake complete columns
ROW_CHUNK     = S['VS_ROW_CHUNK']          # rows held in memory at once while subtracting
REGION_PREFIX = f"{S['out_dir']}/region_models/{os.path.basename(MODEL_PREFIX)}"   # region-masked model copies

SAMPLE_STRIDE = 100                        # every Nth row is used for the amplitude statistics in the log
CORR_NAMES    = ('XX', 'XY', 'YX', 'YY')   # MeerKAT linear-feed correlations, in MS order
DONE_KEYWORD  = 'SUB_SRC_COMPLETE'         # column keyword recording how a finished column was made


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

def check_models(prefix):
    """Channel count of the Stokes IQUV channel models of a WSClean prefix, and any problems."""
    chans = {s: set() for s in 'IQUV'}
    for f in glob.glob(f'{glob.escape(prefix)}-[0-9][0-9][0-9][0-9]-[IQUV]-model.fits'):
        m = re.search(r'-(\d{4})-([IQUV])-model\.fits$', f)
        chans[m[2]].add(int(m[1]))
    nchan = 1 + max((max(c) for c in chans.values() if c), default=-1)
    msg(f'Models {prefix}-*: {nchan} channel(s)')
    problems = [] if nchan else [f'no IQUV channel models {prefix}-NNNN-[IQUV]-model.fits']
    for s in 'IQUV':
        msg(f'  Stokes {s}: {len(chans[s])} of {nchan} channel models')
        if nchan and chans[s] != set(range(nchan)):
            problems.append(f'Stokes {s}: {nchan - len(chans[s])} of {nchan} channel models missing')
    return nchan, problems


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
        if DATA_COLUMN not in cols:
            return problems + [f'{ms} has no {DATA_COLUMN} column'], {}
        nrows, shape = tt.nrows(), tt.getcell(DATA_COLUMN, 0).shape
        status = {c: column_status(tt, c, r) for c, r in recipes.items()}
    with table(f'{ms}::SPECTRAL_WINDOW', ack=False) as st:
        freqs = st.getcol('CHAN_FREQ')

    msg(f'MS: {ms}')
    msg(f'  {nrows} rows, {shape[0]} channels x {shape[1]} correlations per row, '
        f'{freqs.min() / 1e9:.4f} - {freqs.max() / 1e9:.4f} GHz in {len(freqs)} SPW(s)')
    if nchan:
        msg(f'  {shape[0] / nchan:g} MS channel(s) per model channel')
    for c, s in status.items():
        action = 'will be redone (VS_OVERWRITE_COLUMNS)' if s == 'complete' and OVERWRITE else \
                 'its step will be skipped' if s == 'complete' else 'will be (re)made'
        msg(f'  {c}: {s}, {action}')

    need = sum(c not in cols for c in recipes) * nrows * int(np.prod(shape)) * 8   # complex64
    free = shutil.disk_usage(ms).free
    msg(f'  New columns need ~{need / 1024 ** 3:.1f} GB on disk; {free / 1024 ** 3:.1f} GB free')
    if need > free:
        problems.append(f'not enough disk space for the new columns ({need / 1024 ** 3:.1f} GB needed)')
    column_amps(ms, (DATA_COLUMN,))
    return problems, status


def check_wsclean():
    """Problems running WSClean, including support for -model-column."""
    out = subprocess.run('wsclean', shell=True, capture_output=True, text=True)   # no arguments: prints the help
    text = out.stdout + out.stderr
    version = next((line.strip() for line in text.splitlines() if 'WSClean version' in line), None)
    if version is None:
        return [f'could not run wsclean: {text.strip()[-300:]}']
    ok = '-model-column' in text
    msg(f'WSClean: {version}; -model-column ' + ('supported' if ok else 'NOT supported'))
    return [] if ok else ['this WSClean has no -model-column option']


# =============================================================================
# REGION
# =============================================================================

def parse_region(region):
    """Centre and radius (arcsec) of a CASA sky circle such as 'circle[[15:47:08.26, -47.40.09.94], 4arcsec]', or None."""
    m = re.fullmatch(r'\s*circle\s*\[\s*\[\s*([^,\]]+?)\s*,\s*([^,\]]+?)\s*\]\s*,\s*([\d.eE+-]+)\s*(arcsec|arcmin|deg)\s*\]\s*', region)
    if not m:
        return None
    ra, dec, r, unit = m.groups()
    dec = re.sub(r'^([+-]?\d+)\.(\d+)\.', r'\1:\2:', dec)   # CASA dd.mm.ss -> dd:mm:ss
    try:
        return SkyCoord(ra, dec, unit=(u.hourangle, u.deg)), float(r) * u.Unit(unit).to(u.arcsec)
    except ValueError:
        return None


def region_models(nchan, centre, radius, write):
    """Zero every model pixel outside the circle: log the model flux kept per Stokes and, if write, save the masked copies."""
    h = fits.getheader(f'{MODEL_PREFIX}-0000-I-model.fits')
    ny, nx = h['NAXIS2'], h['NAXIS1']
    x, y = WCS(h).celestial.world_to_pixel(centre)                # 0-based pixel of the region centre
    r = radius / (abs(h['CDELT2']) * 3600.0)
    yy, xx = np.indices((ny, nx))
    inside = (xx - x) ** 2 + (yy - y) ** 2 <= r ** 2
    msg(f'Region: centre pixel (x, y) = ({x:.2f}, {y:.2f}), radius {radius:g}" = {r:.2f} px -> {inside.sum()} of {nx * ny} pixels kept')
    if not inside.any():
        return ['the region contains no model pixels']
    if write:
        os.makedirs(os.path.dirname(REGION_PREFIX), exist_ok=True)

    msg('  Mean model flux per channel (mJy), whole image vs inside the region; component pixels over all channels:')
    for s in 'IQUV':
        total = kept = 0.0
        n_kept = n_zeroed = 0
        for ch in range(nchan):
            with fits.open(f'{MODEL_PREFIX}-{ch:04d}-{s}-model.fits') as hdul:
                data = hdul[0].data
                img = np.nan_to_num(data.reshape(ny, nx))
                total, kept = total + img.sum(), kept + img[inside].sum()
                n_kept += np.count_nonzero(img[inside])
                n_zeroed += np.count_nonzero(img[~inside])
                if write:
                    hdul[0].data = np.where(inside, img, 0.0).astype(data.dtype).reshape(data.shape)
                    hdul[0].header['HISTORY'] = f'Model zeroed outside {REGION}'
                    hdul.writeto(f'{REGION_PREFIX}-{ch:04d}-{s}-model.fits', overwrite=True)
        frac = f'{100 * kept / total:6.1f}%' if total else '    n/a'
        msg(f'    Stokes {s}: whole {1e3 * total / nchan:10.4f}, region {1e3 * kept / nchan:10.4f} ({frac}); '
            f'{n_kept} kept, {n_zeroed} zeroed')
    if write:
        msg(f'Wrote {4 * nchan} masked model(s) to {REGION_PREFIX}-*-model.fits')
    return []


# =============================================================================
# COLUMNS
# =============================================================================

def add_column(ms, colname):
    """Add a column shaped like DATA_COLUMN; an existing one is kept and its contents overwritten later."""
    with table(ms, readonly=False, ack=False) as tt:
        if colname in tt.colnames():
            msg(f'{colname} exists: skipping creation, contents will be overwritten')
            return
        desc = tt.getcoldesc(DATA_COLUMN)
        desc['name'] = colname
        desc['comment'] = desc['comment'].replace(' ', '_')
        tt.addcols(desc)
        msg(f'Added {colname}')


def predict(column, name, nchan):
    """WSClean IQUV predict of the models at a prefix straight into a column."""
    cmd = PREDICT_CALL.format(column=column, name=name, nchan=nchan)
    msg('Running: ' + cmd)
    t0 = time.time()
    subprocess.run(cmd, shell=True, check=True)
    msg(f'Predict done in {time.time() - t0:.0f} s')


def subtract_in_place(ms, rowchunk):
    """Replace SUB_COLUMN (holding the predicted full model) by DATA_COLUMN - SUB_COLUMN, one row chunk at a time."""
    t0 = time.time()
    with table(ms, readonly=False, ack=False) as tt:
        nrows = tt.nrows()
        for r0 in range(0, nrows, rowchunk):
            nr = min(rowchunk, nrows - r0)
            data, model = tt.getcol(DATA_COLUMN, r0, nr), tt.getcol(SUB_COLUMN, r0, nr)
            sub = data - model
            tt.putcol(SUB_COLUMN, sub, r0, nr)
            flags = tt.getcol('FLAG', r0, nr)[::SAMPLE_STRIDE]
            msg(f'  rows {r0}-{r0 + nr - 1} ({100 * (r0 + nr) / nrows:.0f}%, {time.time() - t0:.0f} s), median unflagged amplitude (mJy):')
            for c, v in ((DATA_COLUMN, data), ('model', model), (SUB_COLUMN, sub)):
                msg(f'    {c:<15} {median_amp(v[::SAMPLE_STRIDE], flags)}')
    msg(f'Subtraction done in {time.time() - t0:.0f} s')


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Check everything is accessible, then add SUB_COLUMN and SRC_COLUMN to MS."""
    t0 = time.time()
    step('SETTINGS')
    msg(f'Settings file: {sys.argv[1]}')
    msg(f'MS: {MS}')
    msg(f'{SUB_COLUMN} = {DATA_COLUMN} - WSClean IQUV predict of {MODEL_PREFIX}')
    msg(f'{SRC_COLUMN} = WSClean IQUV predict of {MODEL_PREFIX} inside {REGION}')
    msg(f'Overwrite complete columns: {OVERWRITE}')

    step('CHECK 1/4: MODEL IMAGES')
    nchan, problems = check_models(MODEL_PREFIX)

    step('CHECK 2/4: REGION')
    circle = parse_region(REGION)
    if circle is None:
        problems.append(f"could not read VS_REGION {REGION!r}; expected e.g. 'circle[[15:47:08.263154, -47.40.09.936242], 4arcsec]'")
    elif not problems:
        problems += region_models(nchan, *circle, write=False)

    step('CHECK 3/4: MEASUREMENT SET')
    recipes = {SUB_COLUMN: f'{DATA_COLUMN} - {MODEL_PREFIX} IQUV', SRC_COLUMN: f'{MODEL_PREFIX} IQUV in {REGION}'}
    ms_problems, status = check_ms(MS, nchan, recipes)
    problems += ms_problems
    todo = {c: OVERWRITE or status.get(c) != 'complete' for c in recipes}

    step('CHECK 4/4: WSCLEAN')
    if any(todo.values()):
        problems += check_wsclean()
    else:
        msg('Skipped: both columns are complete, no predict needed')

    if problems:
        sys.exit('Problems found:\n' + '\n'.join('  - ' + p for p in problems))
    msg('All checks passed; to do: ' + (', '.join(c for c, t in todo.items() if t) or 'nothing'))

    step('STEP 1/4: CREATE COLUMNS')
    for col in (c for c, t in todo.items() if t):
        add_column(MS, col)

    step(f'STEP 2/4: {SUB_COLUMN} = {DATA_COLUMN} - FULL MODEL')
    if todo[SUB_COLUMN]:
        predict(SUB_COLUMN, MODEL_PREFIX, nchan)                  # a rerun predicts afresh, so an interrupted subtraction is never compounded
        subtract_in_place(MS, ROW_CHUNK)
        mark_complete(MS, SUB_COLUMN, recipes[SUB_COLUMN])
    else:
        msg(f'Skipped: {SUB_COLUMN} is complete')

    step(f'STEP 3/4: {SRC_COLUMN}, REGION-MASKED MODELS')
    if todo[SRC_COLUMN]:
        region_models(nchan, *circle, write=True)
    else:
        msg(f'Skipped: {SRC_COLUMN} is complete')

    step(f'STEP 4/4: PREDICT {SRC_COLUMN}')
    if todo[SRC_COLUMN]:
        predict(SRC_COLUMN, REGION_PREFIX, nchan)
        mark_complete(MS, SRC_COLUMN, recipes[SRC_COLUMN])
    else:
        msg(f'Skipped: {SRC_COLUMN} is complete')

    step('SUMMARY')
    column_amps(MS, (DATA_COLUMN, SUB_COLUMN, SRC_COLUMN))
    msg(f'Done in {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
