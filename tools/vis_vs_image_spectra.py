#!/usr/bin/env python3
"""Fit the target in the full-FOV zoom cutouts with imfit, and compare with coherent averages of SUB_DATA + SRC_MODEL_DATA at the MFS fit position."""
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk
# Run with the pycasa interpreter (casatasks + python-casacore), e.g. python-pycasa vis_vs_image_spectra.py

import glob
import json
import os
import shutil
import subprocess
import sys
import time

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.wcs import WCS
from casacore.tables import table
from casatasks import casalog, imfit
from scipy.ndimage import distance_transform_edt


# =============================================================================
# SETTINGS
# =============================================================================

MS_NAME         = '1648429574_sdp_l0_1024ch_4U1543-475.ms'   # Measurement Set made by make_sub_src_columns.py
SEED_RA         = '15:47:08.2631542860'    # starting guess for the MFS imfit (hh:mm:ss); the fitted position is used from then on
SEED_DEC        = '-47:40:09.9362419298'   # (dd:mm:ss)
SUB_COLUMN      = 'SUB_DATA'         # data minus the full sky model
SRC_COLUMN      = 'SRC_MODEL_DATA'   # predicted target model; SUB_COLUMN + SRC_COLUMN = target plus residuals
IMAGE_PREFIX    = 'IMAGES/4U1543-475/img_1648429574_sdp_l0_1024ch_4U1543-475.ms_pcalmask_zoom'   # full-FOV zoom cutouts (channel, MFS, model)
UV_CUTS_M       = (600.0, 1000.0, 1500.0, 2000.0, 2500.0)   # |uvw| cuts (m) compared in one pass; the smallest must match the imaging cut (WSClean -minuvw-m)
BEST_CUT        = None               # cut used for the cross-hand fix and RM synthesis; None = the one with the lowest median 64-ch Q, U, V visibility noise
SIGN_TEST_ROWS  = 20000             # rows (from the middle of the MS) used to find the phase-rotation sign from SRC_COLUMN
NCHAN_AVG       = 64                 # channels in the zoom images; the fast extraction averages the native channels to this many
FIT_R_BEAMS     = 3.0                # imfit region radius around the source (beam major axes)
N_RANDOM        = 50                 # random emission-free phase-rotation positions for the visibility noise
RANDOM_R_ARCSEC = (30.0, 200.0)      # annulus around the target for the noise: random positions (visibilities), all pixels (images)
EXCLUDE_ARCSEC  = 15.0               # noise positions and pixels must be at least this far from any clean component (arcsec)
RANDOM_SEED     = 1                  # fixes the noise positions between runs
BEAM_FLAG_FACTOR = 3.0               # a channel is flagged if its BMAJ exceeds this x the MFS BMAJ scaled to its frequency (as RMSYNTH_01B)
CLIP_NSIG       = 5.0                # MAD clipping: channels beyond this many robust sigma are left out of the axis limits and the summary
ZOOM_PAD_SIG    = 3.0                # signal axes span the clipped zoom-image values plus this many image-noise sigma
DELAY_MAX_NS    = None               # half-width of the cross-hand delay search (ns); None = each spectrum's alias limit 1/(4 x channel width)
DELAY_ZOOM_NS   = 40.0               # half-width of the zoomed delay panel (ns)
DELAY_OVERSAMPLE = 8                 # delay grid oversampling (as RMSYNTH_01)
UVFIX_MAX_DELAY_NS = 10.0            # RMSYNTH_01's delay search half-width (ns): marked on the delay plot, and the search used for the cross-hand fix
UVFIX_MIN_SNR   = 6.0                # RMSYNTH_01's coherent S/N threshold, marked on the delay plots
CHANNELISATIONS = (1024, 512, 256, 128, 64, 32, 16, 8)   # native channels block-averaged to these counts for the delay S/N check
RM_MAX          = 500.0             # RM synthesis Faraday depth range |phi| <= this (rad/m^2)
RMSYN_FLAGS     = f'-S -b -l {RM_MAX:g} -o 4 -s 10 --super-resolution'   # rmsynth1d options (-S: save outputs; -b: 64-bit, else FINUFFT can fail its tolerance)
ROW_CHUNK       = 10000              # rows held in memory at once
OUT_DIR         = 'RESULTS/VIS_VS_IMAGE'                          # every output goes here (created if needed)
OUT_TAG         = f'vis_vs_image_IQUV_gt{round(min(UV_CUTS_M))}m'  # file name stem of the outputs
DRY_RUN         = False              # True: only run the checks

C_LIGHT         = 299792458.0        # speed of light (m/s)
DONE_KEYWORD    = 'SUB_SRC_COMPLETE' # completion tag written by make_sub_src_columns.py
MODEL_GLOB      = f'{IMAGE_PREFIX}-[0-9]*-[IQUV]-model.fits'   # clean components to keep the noise away from
OUT_TXT         = f'{OUT_DIR}/{OUT_TAG}.txt'                   # 64-channel spectra table
OUT_PNG         = f'{OUT_DIR}/{OUT_TAG}.png'                   # comparison plot (smallest cut)
CUTS_PNG        = f'{OUT_DIR}/{OUT_TAG}_uvcuts.png'            # signal and noise for every cut in UV_CUTS_M
DELAY_PNG       = f'{OUT_DIR}/vis_IQUV_UV_delay.png'           # cross-hand delay spectrum of (U + iV)^2 at the best cut
CHAN_PNG        = f'{OUT_DIR}/vis_IQUV_UV_delay_channelisation.png'   # delay S/N and best delay against channelisation
RM_DIR          = f'{OUT_DIR}/RMSYNTH'                         # RM-tools inputs and outputs for the best cut
XHAND_PNG       = f'{OUT_DIR}/vis_IQUV_xhand_rmsynth.png'      # cross-hand fix and RM synthesis at the best cut
DEPOL_PNG       = f'{OUT_DIR}/vis_IQUV_depolarisation.png'     # 64-ch bandwidth depolarisation predicted from the best RM
SUMMARY_TXT     = f'{OUT_DIR}/{OUT_TAG}_summary.txt'           # end-of-run statistics
ESTIMATE_TXT    = f'{OUT_DIR}/imfit_estimate.txt'              # imfit estimates file for the fixed-position channel fits
CASA_LOG        = f'{OUT_DIR}/casa_imfit.log'                  # CASA log of the imfit calls
STOKES          = 'IQUV'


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
    return 1.4826 * np.median(np.abs(x - np.median(x, axis=axis, keepdims=True)), axis=axis)


def clip_mask(x, nsig):
    """True for finite values within nsig robust sigma of the median."""
    ok = np.isfinite(x)
    if ok.sum() < 3:
        return ok
    med, sig = np.median(x[ok]), mad_sigma(x[ok], 0)
    return ok & (np.abs(x - med) <= nsig * sig) if sig > 0 else ok


def clipped_limits(x, nsig, pad):
    """Axis limits spanning the MAD-clipped values plus a pad (None if nothing is left)."""
    x = x[clip_mask(x, nsig)]
    return (x.min() - pad, x.max() + pad) if x.size else None


# =============================================================================
# CHECKS
# =============================================================================

def check_columns(ms):
    """Problems with SUB_COLUMN and SRC_COLUMN (both must carry the make_sub_src_columns.py completion tag)."""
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


def check_images():
    """Problems with the zoom images: the MFS Stokes I image and NCHAN_AVG channel images per Stokes, all with a beam."""
    files = image_files()
    missing = [f for f in files if not os.path.exists(f)]
    msg(f'{len(files) - len(missing)}/{len(files)} zoom images found ({IMAGE_PREFIX}-*)')
    if missing:
        return [f'{len(missing)} zoom image(s) missing, e.g. {missing[0]}']
    hdr = fits.getheader(files[-1])
    if 'BMAJ' not in hdr:
        return [f'{files[-1]} has no BMAJ in its header']
    bmaj, bmin, bpa = beam(hdr)
    msg(f'MFS beam {bmaj:.2f}" x {bmin:.2f}" at {bpa:.1f} deg; cell {abs(hdr["CDELT1"]) * 3600:.2f}", '
        f'{hdr["NAXIS1"]} x {hdr["NAXIS2"]} pixels')
    return []


def flagged_channels():
    """Channel frequencies and a good-channel mask: bad if any Stokes image is empty, the beam is missing, or it is much wider than the MFS beam."""
    mfs = fits.getheader(f'{IMAGE_PREFIX}-MFS-I-image.fits')
    freq, good = np.zeros(NCHAN_AVG), np.ones(NCHAN_AVG, bool)
    for ch in range(NCHAN_AVG):
        hdr = fits.getheader(f'{IMAGE_PREFIX}-{ch:04d}-I-image.fits')
        freq[ch] = hdr['CRVAL3']
        empty = [s for s in STOKES if not np.any(np.nan_to_num(fits.getdata(f'{IMAGE_PREFIX}-{ch:04d}-{s}-image.fits')))]
        limit = BEAM_FLAG_FACTOR * mfs['BMAJ'] * mfs['CRVAL3'] / freq[ch] * 3600
        bmaj = hdr.get('BMAJ', 0) * 3600
        reason = (f'empty Stokes {"".join(empty)} image(s)' if empty else 'no beam' if bmaj <= 0
                  else f'BMAJ {bmaj:.2f}" > {limit:.2f}"' if bmaj > limit else None)
        if reason:
            good[ch] = False
            msg(f'  channel {ch:2d} ({freq[ch] / 1e9:.4f} GHz) flagged: {reason}')
    msg(f'{good.sum()}/{NCHAN_AVG} channels good; flagged channels are skipped in the fits, plots, table and stats')
    return freq, good


def load_components():
    """Sky positions of every pixel holding a clean component in any model image, and the model cutout WCS."""
    files = sorted(glob.glob(MODEL_GLOB))
    if not files:
        return None, None, [f'no model images match {MODEL_GLOB!r}']
    has_model = None
    for f in files:
        img = np.nan_to_num(fits.getdata(f).squeeze()) != 0
        has_model = img if has_model is None else has_model | img
    wcs = WCS(fits.getheader(files[0])).celestial
    yy, xx = np.nonzero(has_model)
    msg(f'{len(files)} model images, {len(xx)} pixel(s) with clean components')
    return wcs.pixel_to_world(xx, yy), wcs, []


# =============================================================================
# IMAGE FITTING
# =============================================================================

def image_files():
    """The zoom channel images (IQUV), then the MFS Stokes I image."""
    return [f'{IMAGE_PREFIX}-{ch:04d}-{s}-image.fits' for ch in range(NCHAN_AVG) for s in STOKES] + [f'{IMAGE_PREFIX}-MFS-I-image.fits']


def beam(header):
    """Beam major and minor axes (arcsec) and position angle (deg) from a WSClean image header."""
    return header['BMAJ'] * 3600, header['BMIN'] * 3600, header['BPA']


def casa_direction(coord):
    """CASA direction string, RA with colons and Dec with dots: '15:47:08.263154, -47.40.09.936242'."""
    return (f'{coord.ra.to_string(unit=u.hourangle, sep=":", precision=6, pad=True)}, '
            f'{coord.dec.to_string(unit=u.deg, sep=".", precision=6, alwayssign=True, pad=True)}')


def fit_mfs(seed):
    """Free single-Gaussian imfit to the MFS Stokes I image around the seed: fitted sky position and pixel."""
    image = f'{IMAGE_PREFIX}-MFS-I-image.fits'
    bmaj, bmin, bpa = beam(fits.getheader(image))
    region = f'circle[[{casa_direction(seed)}], {FIT_R_BEAMS * bmaj:.2f}arcsec]'
    msg(f'imfit region: {region}')
    res = imfit(image, region=region)
    if not res or not res['converged'][0]:
        sys.exit(f'imfit did not converge on {image}')
    c = res['results']['component0']
    d, shp = c['shape']['direction'], c['shape']
    pos = SkyCoord(d['m0']['value'] * u.rad, d['m1']['value'] * u.rad)
    msg(f'MFS Stokes I fit: {pos.to_string("hmsdms", sep=":", precision=3)}, {pos.separation(seed).arcsec:.2f}" from the seed, '
        f'pixel ({c["pixelcoords"][0]:.2f}, {c["pixelcoords"][1]:.2f})')
    msg(f'  peak {1e3 * c["peak"]["value"]:.3f} +/- {1e3 * c["peak"]["error"]:.3f} mJy/beam; '
        f'integrated {1e3 * c["flux"]["value"][0]:.3f} +/- {1e3 * c["flux"]["error"][0]:.3f} mJy')
    msg(f'  fitted size {shp["majoraxis"]["value"]:.2f} x {shp["minoraxis"]["value"]:.2f} {shp["majoraxis"]["unit"]}, '
        f'beam {bmaj:.2f} x {bmin:.2f} arcsec')
    return pos, c['pixelcoords']


def fit_fixed(image, header, xpix, ypix):
    """imfit peak and error (Jy/beam) with the position fixed at (xpix, ypix) and the shape fixed to the beam: only the amplitude is free."""
    bmaj, bmin, bpa = beam(header)
    with open(ESTIMATE_TXT, 'w') as f:
        f.write(f'0.0, {xpix}, {ypix}, {bmaj}arcsec, {bmin}arcsec, {bpa}deg, xyabp\n')
    try:
        c = imfit(image, region=f'circle[[{xpix:.2f}pix, {ypix:.2f}pix], {FIT_R_BEAMS * bmaj:.2f}arcsec]',
                  estimates=ESTIMATE_TXT)['results']['component0']
        return c['peak']['value'], c['peak']['error']
    except Exception as e:
        msg(f'  imfit failed on {os.path.basename(image)}: {e}')
        return np.nan, np.nan


def noise_pixels(header, shape, target, comps):
    """Mask of the image pixels in the noise annulus around the target, at least EXCLUDE_ARCSEC from every clean component."""
    wcs = WCS(header).celestial
    x0, y0 = wcs.world_to_pixel(target)
    cell = abs(header['CDELT1']) * 3600.0
    yy, xx = np.indices(shape)
    r = np.hypot(xx - x0, yy - y0) * cell
    comp_mask = np.zeros(shape, bool)
    cx, cy = (np.round(v).astype(int) for v in wcs.world_to_pixel(comps))
    inside = (cx >= 0) & (cx < shape[1]) & (cy >= 0) & (cy < shape[0])
    comp_mask[cy[inside], cx[inside]] = True
    clear = distance_transform_edt(~comp_mask) * cell > EXCLUDE_ARCSEC if comp_mask.any() else np.ones(shape, bool)
    mask = (r >= RANDOM_R_ARCSEC[0]) & (r <= RANDOM_R_ARCSEC[1]) & clear
    msg(f'{mask.sum()} image noise pixel(s) in the annulus, clear of clean components')
    return mask


def image_spectra(target, pix, comps, good):
    """Per good channel and Stokes: imfit peak and error at the MFS position, and pixel noise (MAD over the annulus); NaN when flagged."""
    val, err, sig = ({s: np.full(NCHAN_AVG, np.nan) for s in STOKES} for _ in range(3))
    mask = None
    for ch in np.flatnonzero(good):
        for s in STOKES:
            image = f'{IMAGE_PREFIX}-{ch:04d}-{s}-image.fits'
            with fits.open(image) as hdul:
                hdr, img = hdul[0].header, hdul[0].data.squeeze()
            if mask is None:
                mask = noise_pixels(hdr, img.shape, target, comps)
            pixels = img[mask & np.isfinite(img)]
            sig[s][ch] = mad_sigma(pixels, 0) if pixels.size else np.nan
            val[s][ch], err[s][ch] = fit_fixed(image, hdr, *pix)
        msg(f'  channel {ch:2d}: ' + '  '.join(f'{s} {1e3 * val[s][ch]:7.3f} +/- {1e3 * err[s][ch]:.3f}' for s in STOKES) + ' mJy/beam')
    return val, err, sig


# =============================================================================
# COHERENT AVERAGING
# =============================================================================

def direction_cosines(positions, ra0, dec0):
    """(l, m, n - 1) of each position relative to the phase centre (ra0, dec0 in radians)."""
    ra, dec = positions.ra.rad, positions.dec.rad
    l = np.cos(dec) * np.sin(ra - ra0)
    m = np.sin(dec) * np.cos(dec0) - np.cos(dec) * np.sin(dec0) * np.cos(ra - ra0)
    return np.stack([l, m, np.sqrt(1 - l ** 2 - m ** 2) - 1], axis=1)


def noise_positions(target, comps, wcs):
    """N_RANDOM random positions in the annulus around the target, inside the model cutout and clear of every clean component."""
    rng = np.random.default_rng(RANDOM_SEED)
    r_lo, r_hi = RANDOM_R_ARCSEC
    found, tries = [], 0
    while len(found) < N_RANDOM and tries < 200 * N_RANDOM:
        tries += 1
        r = np.sqrt(rng.uniform(r_lo ** 2, r_hi ** 2))        # uniform over the annulus area
        pos = target.directional_offset_by(rng.uniform(0, 360) * u.deg, r * u.arcsec)
        if wcs.footprint_contains(pos) and (len(comps) == 0 or pos.separation(comps).min().arcsec > EXCLUDE_ARCSEC):
            found.append(pos)
    msg(f'{len(found)} noise position(s) {r_lo:g}-{r_hi:g}" from the target, >= {EXCLUDE_ARCSEC:g}" from clean components '
        f'({tries} draws)')
    if len(found) < 10:
        sys.exit(f'only {len(found)} noise positions found; widen RANDOM_R_ARCSEC or relax EXCLUDE_ARCSEC')
    return SkyCoord(found)


def phase_sign(ms, lmn):
    """Phase-rotation sign (+1 or -1) that recovers the target from SRC_COLUMN, WSClean's own prediction of it, on a sample of rows."""
    with table(f'{ms}::SPECTRAL_WINDOW', ack=False) as st:
        nu = st.getcol('CHAN_FREQ')[0]
    stride = max(1, len(nu) // NCHAN_AVG)                       # every stride-th channel is plenty for the test
    with table(ms, ack=False) as tt:
        nr = min(SIGN_TEST_ROWS, tt.nrows())
        r0 = (tt.nrows() - nr) // 2
        src = tt.getcolslice(SRC_COLUMN, [0, 0], [len(nu) - 1, 3], [stride, 1], r0, nr)
        flag = tt.getcolslice('FLAG', [0, 0], [len(nu) - 1, 3], [stride, 1], r0, nr)
        uvw = tt.getcol('UVW', r0, nr)
        keep = (np.linalg.norm(uvw, axis=1) >= min(UV_CUTS_M)) & (tt.getcol('ANTENNA1', r0, nr) != tt.getcol('ANTENNA2', r0, nr))
    stokes_i = (src[keep, :, 0] + src[keep, :, 3]) / 2
    w = (~flag[keep, :, 0] & ~flag[keep, :, 3]).astype(float)
    phase = 2 * np.pi / C_LIGHT * np.outer(uvw[keep] @ lmn[0], nu[::stride])   # (rows, channels) towards the target
    amp = {sgn: np.sum(w * stokes_i * np.exp(1j * sgn * phase)).real / max(w.sum(), 1) for sgn in (1, -1)}
    sign = 1 if amp[1] >= amp[-1] else -1
    msg(f'Phase-sign test on {keep.sum()} rows of {SRC_COLUMN}: target Stokes I {1e3 * amp[1]:.3f} mJy with +, '
        f'{1e3 * amp[-1]:.3f} mJy with -; using {"+" if sign > 0 else "-"}')
    if amp[sign] < 3 * abs(amp[-sign]):
        msg('WARNING: neither sign clearly recovers the target: check the target position and SRC_COLUMN')
    return sign


def accumulate(sums, wsums, vis, w, uvw, nu, lmn, sign):
    """Add one chunk's weighted visibilities, phase-rotated to every position, to the per-channel sums."""
    phi = sign * 2 * np.pi / C_LIGHT * (uvw @ lmn.T)             # phase per Hz towards each position (rows, positions)
    wv = w * vis
    wsums += w.sum(axis=0)
    rot = np.exp(1j * phi * nu[0])
    step_rot, dnu_prev = None, None
    for k in range(len(nu)):
        if k:
            dnu = nu[k] - nu[k - 1]
            if step_rot is None or not np.isclose(dnu, dnu_prev, rtol=1e-6):
                step_rot, dnu_prev = np.exp(1j * phi * dnu), dnu
            rot *= step_rot                                     # exp(2 pi i nu_k phi), stepped channel by channel
        sums[k] += wv[:, k, :].T @ rot                          # (correlations, positions)


def coherent_averages(ms, lmn, sign):
    """Weighted mean of SUB_COLUMN + SRC_COLUMN over time and baselines at every position, native and NCHAN_AVG channels, for every cut in UV_CUTS_M."""
    with table(f'{ms}::SPECTRAL_WINDOW', ack=False) as st:
        nu = st.getcol('CHAN_FREQ')[0]
    block = len(nu) // NCHAN_AVG
    nu_avg = nu[:block * NCHAN_AVG].reshape(NCHAN_AVG, block).mean(axis=1)
    npos = len(lmn)
    cuts = sorted(UV_CUTS_M)
    edges = cuts + [np.inf]                                       # rows are binned between cuts, then summed upwards
    sums = {c: {'native': np.zeros((len(nu), 4, npos), complex), 'avg': np.zeros((NCHAN_AVG, 4, npos), complex)} for c in cuts}
    wsums = {c: {'native': np.zeros((len(nu), 4)), 'avg': np.zeros((NCHAN_AVG, 4))} for c in cuts}
    timers = {'read': 0.0, 'native': 0.0, 'avg': 0.0}
    t_start = time.time()

    with table(ms, ack=False) as tt:
        has_ws = 'WEIGHT_SPECTRUM' in tt.colnames() and tt.iscelldefined('WEIGHT_SPECTRUM', 0)
        msg(f'Weights: {"WEIGHT_SPECTRUM" if has_ws else "WEIGHT (per row)"}; {len(nu)} native channels, '
            f'{block} per averaged channel; {npos} positions; |uvw| cuts {", ".join(f"{c:g}" for c in cuts)} m')
        nrows = tt.nrows()
        for r0 in range(0, nrows, ROW_CHUNK):
            t0 = time.perf_counter()
            nr = min(ROW_CHUNK, nrows - r0)
            vis_all = tt.getcol(SUB_COLUMN, r0, nr) + tt.getcol(SRC_COLUMN, r0, nr)   # target plus residuals
            uvw_all = tt.getcol('UVW', r0, nr)
            bl = np.linalg.norm(uvw_all, axis=1)                  # physical baseline length, as WSClean -minuvw-m
            cross = tt.getcol('ANTENNA1', r0, nr) != tt.getcol('ANTENNA2', r0, nr)
            w_all = tt.getcol('WEIGHT_SPECTRUM', r0, nr) if has_ws else np.repeat(tt.getcol('WEIGHT', r0, nr)[:, None, :], len(nu), axis=1)
            w_all = np.where(tt.getcol('FLAG', r0, nr), 0, w_all)
            timers['read'] += time.perf_counter() - t0
            counts = []
            for c, lo, hi in zip(cuts, edges[:-1], edges[1:]):
                keep = cross & (bl >= lo) & (bl < hi)
                counts.append(keep.sum())
                vis, w, uvw = vis_all[keep], w_all[keep], uvw_all[keep]
                t1 = time.perf_counter()
                accumulate(sums[c]['native'], wsums[c]['native'], vis, w, uvw, nu, lmn, sign)
                t2 = time.perf_counter()
                wb = w[:, :block * NCHAN_AVG].reshape(len(w), NCHAN_AVG, block, 4).sum(axis=2)
                vb = (w * vis)[:, :block * NCHAN_AVG].reshape(len(w), NCHAN_AVG, block, 4).sum(axis=2) / np.maximum(wb, 1e-30)
                accumulate(sums[c]['avg'], wsums[c]['avg'], vb, wb, uvw, nu_avg, lmn, sign)
                timers['native'] += t2 - t1
                timers['avg'] += time.perf_counter() - t2
            msg(f'  rows {r0}-{r0 + nr - 1} ({100 * (r0 + nr) / nrows:.0f}%, {time.time() - t_start:.0f} s): '
                + ', '.join(f'{n} in {lo:g}-{hi:g} m' for n, lo, hi in zip(counts, edges[:-1], edges[1:])))
    for lo, hi in zip(cuts[-2::-1], cuts[:0:-1]):                 # cumulative: each cut includes every longer bin
        for k in ('native', 'avg'):
            sums[lo][k] += sums[hi][k]
            wsums[lo][k] += wsums[hi][k]
    with np.errstate(invalid='ignore'):                           # fully flagged channels become NaN
        means = {c: {k: sums[c][k] / np.where(wsums[c][k] > 0, wsums[c][k], np.nan)[..., None] for k in sums[c]} for c in cuts}
    return means, nu, nu_avg, timers


def to_stokes(m):
    """Stokes I, Q, U, V (complex, channels x positions) from correlation means (channels x 4 x positions), linear feeds."""
    xx, xy, yx, yy = m[:, 0], m[:, 1], m[:, 2], m[:, 3]
    return {'I': (xx + yy) / 2, 'Q': (xx - yy) / 2, 'U': (xy + yx) / 2, 'V': (xy - yx) / 2j}


def stokes_spectra(means, good):
    """Native and averaged Stokes spectra (channels x positions) with the flagged channels, and the native channels inside them, set to NaN."""
    nat, avg = to_stokes(means['native']), to_stokes(means['avg'])
    block = len(nat['I']) // len(good)
    good_nat = np.zeros(len(nat['I']), bool)
    good_nat[:block * len(good)] = np.repeat(good, block)
    for s in STOKES:
        nat[s][~good_nat], avg[s][~good] = np.nan, np.nan
    return nat, avg


def vis_noise(spec):
    """Per-channel noise: MAD of the real part over the random positions (columns 1 onwards)."""
    return mad_sigma(spec[:, 1:].real, 1)


# =============================================================================
# COMPARISON
# =============================================================================

def channel_stats(vis, img, sig_avg, sig_nat_scaled, isig, ierr, resid):
    """Signal, noise and consistency statistics over the channels that survive MAD clipping of vis - imfit."""
    diff = vis - img
    keep = clip_mask(diff, CLIP_NSIG) & np.isfinite(img) & np.isfinite(sig_avg) & np.isfinite(isig)
    v, i, r = vis[keep], img[keep], resid[keep]
    return {'n': int(np.isfinite(diff).sum()), 'kept': int(keep.sum()),
            'vis': np.median(v), 'img': np.median(i),
            'diff': np.median(diff[keep]), 'diff_sig': mad_sigma(diff[keep], 0),
            'slope': np.sum(v * i) / np.sum(i ** 2),                                  # least-squares vis = slope x imfit
            'corr': np.corrcoef(v, i)[0, 1] if keep.sum() > 2 else np.nan,
            'n_vis': np.median(sig_avg[keep]), 'n_nat': np.nanmedian(sig_nat_scaled),
            'n_img': np.median(isig[keep]), 'n_fit': np.nanmedian(ierr[keep]),
            'ratio_vi': np.median(sig_avg[keep] / isig[keep]),
            'chi2': np.mean(r ** 2), 'in1': 100 * np.mean(np.abs(r) <= 1), 'in3': 100 * np.mean(np.abs(r) <= 3)}


def compare(target, cut, nu, nu_avg, vis_native, vis_avg, f_img, img_val, img_err, img_sig, good):
    """Save the target spectra and noise, plot visibilities against imfit per Stokes (signal left, noise right) and return the stats."""
    fig = plt.figure(figsize=(16, 16))
    gs = fig.add_gridspec(8, 2, height_ratios=[3, 1] * 4, width_ratios=[2, 1])
    block = len(nu) // len(nu_avg)                                # native channels per averaged channel
    table_cols, header, stats = [nu_avg], ['freq_Hz'], {}
    for n, s in enumerate(STOKES):
        nat, avg, im, ierr, isig = vis_native[s], vis_avg[s], img_val[s], img_err[s], img_sig[s]
        sig_nat, sig_avg = vis_noise(nat), vis_noise(avg)        # spread over the random positions
        resid = (avg[:, 0].real - im) / np.hypot(sig_avg, isig)
        stats[s] = channel_stats(avg[:, 0].real, im, sig_avg, sig_nat / np.sqrt(block), isig, ierr, resid)

        ax = fig.add_subplot(gs[2 * n, 0])
        axr = fig.add_subplot(gs[2 * n + 1, 0], sharex=ax)
        axn = fig.add_subplot(gs[2 * n:2 * n + 2, 1], sharex=ax)
        ax.plot(nu / 1e9, 1e3 * nat[:, 0].real, lw=0.5, color='0.6', label='visibilities, native')
        ax.errorbar(nu_avg / 1e9, 1e3 * avg[:, 0].real, 1e3 * sig_avg, fmt='o', ms=3, label=f'visibilities, {NCHAN_AVG} ch')
        ax.errorbar(f_img / 1e9, 1e3 * im, 1e3 * isig, fmt='s', ms=3, mfc='none', label=f'imfit, {NCHAN_AVG} ch')
        ax.axhline(0, color='k', lw=0.5)
        ax.set_ylabel(f'Stokes {s} (mJy)')
        ax.tick_params(labelbottom=False)
        axr.plot(nu_avg / 1e9, resid, 'k.', ms=3)
        for level in (-3, 0, 3):
            axr.axhline(level, color='k', lw=0.5, ls='-' if level == 0 else ':')
        axr.set_ylabel('(vis - imfit) / sigma', fontsize=8)

        axn.plot(nu / 1e9, 1e3 * sig_nat / np.sqrt(block), lw=0.5, color='0.6', label=f'visibilities, native / sqrt({block})')
        axn.plot(nu_avg / 1e9, 1e3 * sig_avg, 'o', ms=3, label=f'visibilities, {NCHAN_AVG} ch (random positions)')
        axn.plot(f_img / 1e9, 1e3 * isig, 's', ms=3, mfc='none', label=f'image, {NCHAN_AVG} ch (annulus pixels)')
        axn.plot(f_img / 1e9, 1e3 * ierr, '^', ms=3, mfc='none', label=f'imfit peak error, {NCHAN_AVG} ch')
        axn.set_ylabel(f'Stokes {s} noise (mJy)')
        if n == 3:
            axr.set_xlabel('Frequency (GHz)')
            axn.set_xlabel('Frequency (GHz)')

        # zoom on the MAD-clipped zoom-image values so outlier channels don't set the scale
        lims = clipped_limits(1e3 * im, CLIP_NSIG, ZOOM_PAD_SIG * 1e3 * np.nanmedian(isig))
        if lims:
            ax.set_ylim(*lims)
        lims = clipped_limits(resid, CLIP_NSIG, 1.0)
        if lims:
            axr.set_ylim(min(lims[0], -4), max(lims[1], 4))
        lims = clipped_limits(1e3 * np.concatenate([sig_avg, isig, ierr]), CLIP_NSIG, 0.0)
        if lims:
            axn.set_ylim(0, 1.2 * lims[1])
        table_cols += [avg[:, 0].real, sig_avg, avg[:, 0].imag, im, ierr, isig]
        header += [f'{s}_vis_Jy', f'{s}_vis_noise', f'{s}_vis_imag', f'{s}_imfit_Jy', f'{s}_imfit_err', f'{s}_img_noise']
        if n == 0:
            ax.legend(fontsize=8, loc='best')
            axn.legend(fontsize=7, loc='best')
            ax.set_title('Signal at the MFS fit position', fontsize=10)
            axn.set_title('Noise: MAD over random positions (vis) and annulus pixels (image)', fontsize=10)
    fig.suptitle(f'{MS_NAME}: target {target.to_string("hmsdms", sep=":", precision=2)} (MFS imfit), '
                 f'baselines >= {cut:g} m; {vis_avg["I"].shape[1] - 1} random positions', fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT_PNG, dpi=120)
    plt.close(fig)
    np.savetxt(OUT_TXT, np.column_stack(table_cols)[good], header=' '.join(header))   # good channels only
    msg(f'Saved {OUT_PNG} and {OUT_TXT}')
    return stats


def compare_cuts(target, nu, nu_avg, spectra, f_img, img_val, img_sig):
    """Plot the target signal (left) and noise (right) per Stokes for every baseline cut; return summary lines."""
    block = len(nu) // len(nu_avg)
    fig, axes = plt.subplots(4, 2, figsize=(16, 14), sharex=True, gridspec_kw={'width_ratios': [2, 1]})
    lines = [f'Baseline cuts (64-ch medians, mJy): native-scaled / vis -> 1 means white noise; the images use >= {min(UV_CUTS_M):g} m']
    for n, s in enumerate(STOKES):
        ax, axn = axes[n]
        ax.errorbar(f_img / 1e9, 1e3 * img_val[s], 1e3 * img_sig[s], fmt='s', ms=3, mfc='none', color='k', lw=0.8, label='imfit (zoom image)')
        axn.plot(f_img / 1e9, 1e3 * img_sig[s], 's', ms=3, mfc='none', color='k', label='image pixels')
        all_noise = [img_sig[s]]
        for k, (cut, (nat, avg)) in enumerate(spectra.items()):
            sig_nat, sig_avg = vis_noise(nat[s]), vis_noise(avg[s])
            colour = f'C{k}'
            ax.plot(nu_avg / 1e9, 1e3 * avg[s][:, 0].real, 'o', ms=3, color=colour, label=f'vis >= {cut:g} m')
            axn.plot(nu_avg / 1e9, 1e3 * sig_avg, 'o', ms=3, color=colour, label=f'vis >= {cut:g} m, {NCHAN_AVG} ch')
            axn.plot(nu / 1e9, 1e3 * sig_nat / np.sqrt(block), lw=0.5, alpha=0.6, color=colour, label=f'vis >= {cut:g} m, native / sqrt({block})')
            all_noise.append(sig_avg)
            nat_scaled = np.nanmedian(sig_nat) / np.sqrt(block)
            lines.append(f'  Stokes {s} >= {cut:6g} m: signal {1e3 * np.nanmedian(avg[s][:, 0].real):+.4f}   noise {NCHAN_AVG} ch '
                         f'{1e3 * np.nanmedian(sig_avg):.4f}   native / sqrt({block}) {1e3 * nat_scaled:.4f}   '
                         f'native-scaled / vis {nat_scaled / np.nanmedian(sig_avg):.3f}')
        lims = clipped_limits(1e3 * img_val[s], CLIP_NSIG, ZOOM_PAD_SIG * 1e3 * np.nanmedian(img_sig[s]))
        if lims:
            ax.set_ylim(*lims)
        lims = clipped_limits(1e3 * np.concatenate(all_noise), CLIP_NSIG, 0.0)
        if lims:
            axn.set_ylim(0, 1.2 * lims[1])
        ax.axhline(0, color='k', lw=0.5)
        ax.set_ylabel(f'Stokes {s} (mJy)')
        axn.set_ylabel(f'Stokes {s} noise (mJy)')
    axes[0, 0].legend(fontsize=8, loc='best')
    axes[0, 1].legend(fontsize=6, loc='best')
    axes[0, 0].set_title('Signal at the MFS fit position', fontsize=10)
    axes[0, 1].set_title('Noise: MAD over random positions (vis) and annulus pixels (image)', fontsize=10)
    for ax in axes[-1]:
        ax.set_xlabel('Frequency (GHz)')
    fig.suptitle(f'{MS_NAME}: target {target.to_string("hmsdms", sep=":", precision=2)}, |uvw| cuts '
                 f'{", ".join(f"{c:g}" for c in spectra)} m', fontsize=10)
    fig.tight_layout()
    fig.savefig(CUTS_PNG, dpi=120)
    plt.close(fig)
    msg(f'Saved {CUTS_PNG}')
    return lines


# =============================================================================
# CROSS-HAND DELAY SPECTRUM
# =============================================================================

def delay_spectrum(freq, U, V, rms_U, rms_V, tau_max_ns=DELAY_MAX_NS, U_noise=None, V_noise=None):
    """Coherent delay search of (U + iV)^2 as in RMSYNTH_01 (fit_linear_xy_phase): S/N versus delay, best delay and phase.

    With U_noise and V_noise (channels x random positions) the noise floor is measured empirically from the same search at
    the random positions; otherwise it is the Rayleigh median of the target's own delay spectrum, as in RMSYNTH_01."""
    good = np.isfinite(U) & np.isfinite(V) & np.isfinite(rms_U) & np.isfinite(rms_V) & (rms_U > 0) & (rms_V > 0)
    if U_noise is not None:
        good &= np.all(np.isfinite(U_noise), axis=1) & np.all(np.isfinite(V_noise), axis=1)
    if good.sum() < 8:
        return None
    f = freq[good]
    nu_ref = f.mean()
    dnu = f - nu_ref
    bandwidth = dnu.max() - dnu.min()
    tau_max = 1.0 / (4.0 * np.median(np.diff(np.sort(f))))     # the squared phasor aliases at +/- 1/(4 x channel width)
    if tau_max_ns:
        tau_max = min(tau_max, tau_max_ns * 1e-9)
    # squaring removes the sign of U_true; the noise bias rms_U^2 - rms_V^2 is subtracted, channels weighted by S/N^2
    bias, norm = rms_U[good] ** 2 - rms_V[good] ** 2, 0.5 * (rms_U[good] ** 2 + rms_V[good] ** 2)
    z = ((U[good] + 1j * V[good]) ** 2 - bias) / norm
    step_tau = 1.0 / (2.0 * bandwidth * DELAY_OVERSAMPLE)
    tau = np.arange(-tau_max, tau_max + step_tau, step_tau)
    kernel = np.exp(-4j * np.pi * np.outer(tau, dnu))
    Z = kernel @ z
    noise_peaks = None
    if U_noise is not None:                                       # the identical search at every random position
        zn = ((U_noise[good] + 1j * V_noise[good]) ** 2 - bias[:, None]) / norm[:, None]
        Zn = np.abs(kernel @ zn)                                  # (delays, positions)
        floor = np.median(Zn) / np.sqrt(2.0 * np.log(2.0))        # Rayleigh sigma of pure-noise |Z|
        noise_peaks = Zn.max(axis=0) / floor                      # best S/N each noise position reaches
        floor_kind = f'empirical, {zn.shape[1]} random positions'
    elif 4.0 * tau_max * bandwidth >= 16:
        floor, floor_kind = np.median(np.abs(Z)) / np.sqrt(2.0 * np.log(2.0)), 'Rayleigh median of the target spectrum'
    else:
        floor, floor_kind = np.sqrt(4.0 * len(f)), 'analytic'
    best = np.argmax(np.abs(Z))
    best_snr = np.abs(Z[best]) / floor
    return {'tau_ns': tau * 1e9, 'snr': np.abs(Z) / floor, 'best_ns': tau[best] * 1e9, 'best_snr': best_snr,
            'phi0': 0.5 * np.angle(Z[best]), 'nu_ref': nu_ref, 'freq': f, 'z': z, 'n': len(f), 'tau_max_ns': tau_max * 1e9,
            'floor': floor, 'floor_kind': floor_kind,
            'noise_peak_snr': np.median(noise_peaks) if noise_peaks is not None else np.nan,   # typical pure-noise peak
            'p_false': np.mean(noise_peaks >= best_snr) if noise_peaks is not None else np.nan}  # noise positions beating the target


def weighted_median(values, weights):
    """Weighted median: the first value whose cumulative weight reaches half the total."""
    order = np.argsort(values)
    cum = np.cumsum(np.asarray(weights)[order])
    return np.asarray(values)[order][np.searchsorted(cum, 0.5 * cum[-1])]


def search_vis(freq, spec, tau_max_ns=DELAY_MAX_NS):
    """MAD-clipped delay search on a visibility spectrum set (target in column 0), with the empirical noise floor from the random positions."""
    val, rms = {s: spec[s][:, 0].real for s in STOKES}, {s: vis_noise(spec[s]) for s in STOKES}
    use = noise_clip(val, rms)
    res = delay_spectrum(freq[use], val['U'][use], val['V'][use], rms['U'][use], rms['V'][use], tau_max_ns,
                         spec['U'][use, 1:].real, spec['V'][use, 1:].real)
    if res is not None:
        res['n_clip'] = int(np.isfinite(val['I']).sum() - use.sum())
    return res


def delay_line(label, res):
    """One summary line for a delay search: channels, range, peak, phase, the noise floor used and the empirical false-alarm rate."""
    if res is None:
        return f'  {label}: fewer than 8 usable channels'
    return (f'  {label}: {res["n"]} ch used, {res.get("n_clip", 0)} clipped, search +/- {res["tau_max_ns"]:.1f} ns; '
            f'peak S/N {res["best_snr"]:.1f} at {res["best_ns"]:+.2f} ns, phase {np.degrees(res["phi0"]):+.1f} deg; '
            f'floor {res["floor"]:.3g} ({res["floor_kind"]}); noise positions: median peak S/N {res["noise_peak_snr"]:.1f}, '
            f'{100 * res["p_false"]:.0f}% reach the target peak')


def noise_clip(val, rms):
    """Channels kept for the delay fits: every Stokes value finite and its noise within CLIP_NSIG robust sigma of the median (as RMSYNTH_01)."""
    return np.all([clip_mask(rms[s], CLIP_NSIG) & np.isfinite(val[s]) for s in STOKES], axis=0)


def plot_delay(cut, nu, nu_avg, nat, avg, f_img, img_val, img_sig):
    """Delay spectra of (U + iV)^2 from the MAD-clipped native and 64-channel visibilities and imfit spectra; return summary lines."""
    use = noise_clip(img_val, img_sig)                            # the imfit spectrum has no random positions: Rayleigh floor
    img_res = delay_spectrum(f_img[use], img_val['U'][use], img_val['V'][use], img_sig['U'][use], img_sig['V'][use])
    if img_res is not None:
        img_res['n_clip'] = int(np.isfinite(img_val['I']).sum() - use.sum())
    series = {f'vis native ({len(nu)} ch)': search_vis(nu, nat), f'vis {NCHAN_AVG} ch': search_vis(nu_avg, avg),
              f'imfit {NCHAN_AVG} ch (images >= {min(UV_CUTS_M):g} m)': img_res}
    lines = [f'Cross-hand delay spectrum of (U + iV)^2, baselines >= {cut:g} m, MAD clip {CLIP_NSIG:g} sigma on the noise '
             f'(RMSYNTH_01 searches +/- {UVFIX_MAX_DELAY_NS:g} ns, threshold S/N {UVFIX_MIN_SNR:g})']
    fig, (ax_full, ax_zoom, ax_ph) = plt.subplots(3, 1, figsize=(11, 12))
    for k, (label, res) in enumerate(series.items()):
        lines.append(delay_line(label, res))
        if res is None:
            continue
        for ax in (ax_full, ax_zoom):
            ax.plot(res['tau_ns'], res['snr'], lw=0.7, color=f'C{k}', label=f'{label}: peak S/N {res["best_snr"]:.1f} at {res["best_ns"]:+.1f} ns')
    for ax in (ax_full, ax_zoom):
        ax.axhline(UVFIX_MIN_SNR, color='C3', ls='-.', lw=0.8, label=f'RMSYNTH_01 threshold (S/N {UVFIX_MIN_SNR:g})')
        ax.axhline(1.0, color='0.5', ls=':', lw=0.8, label='noise floor')
        ax.axvspan(-UVFIX_MAX_DELAY_NS, UVFIX_MAX_DELAY_NS, color='0.9', zorder=0, label=f'RMSYNTH_01 search (+/- {UVFIX_MAX_DELAY_NS:g} ns)')
        ax.set_xlabel('Cross-hand delay tau (ns)')
        ax.set_ylabel('|Z(tau)| / noise floor')
    ax_zoom.set_xlim(-DELAY_ZOOM_NS, DELAY_ZOOM_NS)
    ax_full.legend(fontsize=7, loc='upper right')
    ax_full.set_title(f'Delay spectrum of (U + iV)^2 at the target, baselines >= {cut:g} m, MAD-clipped channels', fontsize=10)
    ax_zoom.set_title(f'Zoom: +/- {DELAY_ZOOM_NS:g} ns', fontsize=10)

    res = series[f'vis native ({len(nu)} ch)']                   # phase of the native squared phasor against its best delay
    if res is not None:
        psi = 2 * res['phi0'] + 4 * np.pi * res['best_ns'] * 1e-9 * (res['freq'] - res['nu_ref'])
        rgba = np.tile(to_rgba('C0'), (res['n'], 1))
        rgba[:, 3] = np.clip(np.abs(res['z']) / max(np.percentile(np.abs(res['z']), 95), 1e-12), 0.05, 1.0)   # faint = low S/N
        ax_ph.scatter(res['freq'] / 1e9, np.degrees(np.angle(res['z'])), s=4, c=rgba, label='phase of (U+iV)^2, native')
        ax_ph.plot(res['freq'] / 1e9, np.degrees(np.angle(np.exp(1j * psi))), '.', ms=1, color='C3', label=f'best delay {res["best_ns"]:+.2f} ns')
        ax_ph.legend(fontsize=8, loc='upper right')
    ax_ph.set_ylim(-190, 190)
    ax_ph.set_yticks(range(-180, 181, 90))
    ax_ph.set_xlabel('Frequency (GHz)')
    ax_ph.set_ylabel('Phase (deg)')
    fig.tight_layout()
    fig.savefig(DELAY_PNG, dpi=120)
    plt.close(fig)
    msg(f'Saved {DELAY_PNG}')
    return lines


def rebin(spec, n):
    """Block-average a native spectrum (channels x positions) to n channels, ignoring flagged (NaN) native channels."""
    block = len(spec) // n
    x = spec[:block * n].reshape(n, block, -1)
    ok = np.isfinite(x)
    total = np.where(ok, x, 0).sum(axis=1)
    count = ok.sum(axis=1)
    return np.where(count > 0, total / np.maximum(count, 1), np.nan)


def channelisation_check(cut, nu, nat):
    """Delay search (+/- UVFIX_MAX_DELAY_NS, MAD-clipped, empirical floor) on the native spectra block-averaged to each of CHANNELISATIONS.

    Returns summary lines and the common delay and phase (tau_ns, phi0 at the mean native frequency) to apply."""
    rows = []
    for n in CHANNELISATIONS:
        block = len(nu) // n
        freq = nu[:block * n].reshape(n, block).mean(axis=1)
        res = search_vis(freq, {s: rebin(nat[s], n) for s in STOKES}, UVFIX_MAX_DELAY_NS)
        if res is not None:
            res.update(nchan=n, width=block * np.median(np.diff(nu)), snr0=res['snr'][np.argmin(np.abs(res['tau_ns']))])
            rows.append(res)
    lines = [f'Delay S/N against channelisation, >= {cut:g} m, +/- {UVFIX_MAX_DELAY_NS:g} ns (or the alias limit), MAD-clipped']
    for r in rows:
        lines.append(delay_line(f'{r["nchan"]:5d} ch ({r["width"] / 1e6:7.3f} MHz)', r) + f'; S/N at 0 ns {r["snr0"]:.1f}')
    tau, phi0, applied = common_delay(rows, nu.mean())
    lines += applied
    if not rows:
        return lines, tau, phi0

    fig, (ax_snr, ax_tau, ax_spec) = plt.subplots(3, 1, figsize=(10, 13))
    nchan = [r['nchan'] for r in rows]
    ax_snr.plot(nchan, [r['best_snr'] for r in rows], 'o-', label='peak S/N')
    ax_snr.plot(nchan, [r['snr0'] for r in rows], 's--', mfc='none', label='S/N at 0 ns')
    ax_snr.axhline(UVFIX_MIN_SNR, color='C3', ls='-.', lw=0.8, label=f'RMSYNTH_01 threshold (S/N {UVFIX_MIN_SNR:g})')
    ax_snr.set_ylabel('Delay-search S/N')
    ax_tau.plot(nchan, [r['best_ns'] for r in rows], 'o-')
    ax_tau.axhline(0, color='k', lw=0.5)
    ax_tau.axhline(tau, color='C3', ls='--', lw=1, label=f'applied {tau:+.2f} ns, {np.degrees(phi0):+.1f} deg (S/N^2-weighted median)')
    ax_tau.legend(fontsize=8)
    ax_tau.set_ylabel('Best delay (ns)')
    for ax in (ax_snr, ax_tau):
        ax.set_xscale('log', base=2)
        ax.set_xticks(nchan)
        ax.set_xticklabels([str(n) for n in nchan])
        ax.set_xlabel('Channels across the band')
    ax_snr.legend(fontsize=8)
    ax_snr.set_title(f'Cross-hand delay search of (U + iV)^2 against channelisation, baselines >= {cut:g} m', fontsize=10)
    colours = plt.cm.viridis(np.linspace(0, 1, len(rows)))
    for r, colour in zip(rows, colours):
        ax_spec.plot(r['tau_ns'], r['snr'], lw=0.8, color=colour, label=f'{r["nchan"]} ch')
    ax_spec.axhline(UVFIX_MIN_SNR, color='C3', ls='-.', lw=0.8)
    ax_spec.axvline(0, color='k', lw=0.5)
    ax_spec.axvline(tau, color='C3', ls='--', lw=1, label='applied')
    ax_spec.set_xlabel('Cross-hand delay tau (ns)')
    ax_spec.set_ylabel('|Z(tau)| / empirical noise floor')
    ax_spec.legend(fontsize=7, ncol=2)
    fig.tight_layout()
    fig.savefig(CHAN_PNG, dpi=120)
    plt.close(fig)
    msg(f'Saved {CHAN_PNG}')
    return lines, tau, phi0


def common_delay(rows, nu_ref):
    """S/N^2-weighted median delay over the channelisations searching the full +/- UVFIX_MAX_DELAY_NS, and the S/N^2-weighted phase there."""
    full = [r for r in rows if r['tau_max_ns'] >= 0.9 * UVFIX_MAX_DELAY_NS]   # coarse channels alias before +/- UVFIX_MAX_DELAY_NS
    used = full or rows
    if not used:
        return 0.0, 0.0, ['Applied cross-hand phase: no delay search succeeded, using tau = 0 ns, phi0 = 0 deg']
    weights = [r['best_snr'] ** 2 for r in used]
    tau = weighted_median([r['best_ns'] for r in used], weights)
    # phase at that delay: each channelisation's coherent sum at tau (common reference frequency), unit phasors weighted by S/N^2
    acc = sum(w * np.exp(1j * np.angle(np.sum(r['z'] * np.exp(-4j * np.pi * tau * 1e-9 * (r['freq'] - nu_ref))))) for r, w in zip(used, weights))
    phi0 = 0.5 * np.angle(acc)
    lines = [f'Applied cross-hand phase (to both {NCHAN_AVG} ch and native): '
             f'tau = {tau:+.3f} ns (S/N^2-weighted median), phi0 = {np.degrees(phi0):+.2f} deg at {nu_ref / 1e9:.4f} GHz',
             '  from: ' + ', '.join(f'{r["nchan"]} ch {r["best_ns"]:+.2f} ns (S/N {r["best_snr"]:.1f}, weight {100 * w / sum(weights):.0f}%)'
                                   for r, w in zip(used, weights))]
    if not full:
        lines.append(f'  WARNING: no channelisation searched the full +/- {UVFIX_MAX_DELAY_NS:g} ns; all were used')
    for line in lines:
        msg(line)
    return tau, phi0, lines


# =============================================================================
# PSEUDO CROSS-HAND PHASE, RM SYNTHESIS AND DEPOLARISATION
# =============================================================================

def best_cut(spectra):
    """BEST_CUT, or the cut with the lowest median 64-channel Q, U, V visibility noise."""
    if BEST_CUT is not None:
        return BEST_CUT
    noise = {c: np.nanmedian([np.nanmedian(vis_noise(avg[s])) for s in 'QUV']) for c, (nat, avg) in spectra.items()}
    best = min(noise, key=noise.get)
    msg('Median 64-ch Q/U/V visibility noise: ' + ', '.join(f'>= {c:g} m {1e3 * n:.4f} mJy' for c, n in noise.items())
        + f'; using >= {best:g} m')
    return best


def xhand_fix(freq, spec, tau_ns, phi0, nu_ref):
    """MAD-clip the channels on their noise and rotate the common pseudo cross-hand phase phi0 + 2 pi tau (nu - nu_ref) out of U and V.

    The spectrum's own delay search (+/- UVFIX_MAX_DELAY_NS, empirical floor) is kept for comparison only."""
    val = {s: spec[s][:, 0].real for s in STOKES}
    rms = {s: vis_noise(spec[s]) for s in STOKES}
    use = noise_clip(val, rms)
    if use.sum() < 8:
        return None
    f, v, r = freq[use], {s: val[s][use] for s in STOKES}, {s: rms[s][use] for s in STOKES}
    fit = search_vis(freq, spec, UVFIX_MAX_DELAY_NS)
    phi = phi0 + 2 * np.pi * tau_ns * 1e-9 * (f - nu_ref)        # common pseudo cross-hand phase
    cos_phi, sin_phi = np.cos(phi), np.sin(phi)
    out = {'freq': f, 'n_used': int(use.sum()), 'n_clip': int(np.isfinite(val['I']).sum() - use.sum()), 'fit': fit,
           'I': v['I'], 'Q': v['Q'], 'U_obs': v['U'], 'V_obs': v['V'],
           'U': v['U'] * cos_phi + v['V'] * sin_phi, 'V': v['V'] * cos_phi - v['U'] * sin_phi,
           'dI': r['I'], 'dQ': r['Q'], 'dU_obs': r['U'], 'dV_obs': r['V'],
           'dU': np.hypot(cos_phi * r['U'], sin_phi * r['V']), 'dV': np.hypot(sin_phi * r['U'], cos_phi * r['V'])}
    out['chi2_V_before'] = np.mean((v['V'] / r['V']) ** 2)
    out['chi2_V_after'] = np.mean((out['V'] / out['dV']) ** 2)
    return out


def run_rmsynth(res, fname):
    """Write freq, I, Q, U, dI, dQ, dU (Hz, Jy) for RM-tools, run rmsynth1d and load its JSON and dirty FDF."""
    np.savetxt(fname, np.column_stack([res['freq'], res['I'], res['Q'], res['U'], res['dI'], res['dQ'], res['dU']]))
    cmd = f'rmsynth1d {fname} {RMSYN_FLAGS}'
    msg('Running: ' + cmd)
    try:
        subprocess.run(cmd, shell=True, check=True)
    except subprocess.CalledProcessError as e:
        msg(f'WARNING: rmsynth1d failed on {fname} (exit status {e.returncode}); carrying on without it')
    base = fname[:-len('.txt')]
    res['rm'] = {}
    if os.path.exists(base + '_RMsynth.json'):
        with open(base + '_RMsynth.json') as f:
            res['rm'] = json.load(f)
    res['fdf'] = np.loadtxt(base + '_FDFdirty.dat') if os.path.exists(base + '_FDFdirty.dat') else None   # phi, Re, Im (Jy)


def rm_value(res, key):
    """A float from the RM-tools JSON, NaN when it is missing."""
    try:
        return float(res['rm'][key])
    except (KeyError, TypeError, ValueError):
        return np.nan


def depol_factor(freq, dnu, rm):
    """Bandwidth depolarisation |sinc(RM x d(lambda^2))| of a top-hat channel of width dnu, with d(lambda^2) = 2 c^2 dnu / nu^3."""
    x = rm * 2 * C_LIGHT ** 2 * dnu / freq ** 3
    return np.abs(np.sinc(x / np.pi))


def xhand_rmsynth(cut, nu, nu_avg, nat, avg, tau_ns, phi0, nu_ref):
    """Common cross-hand fix and RM synthesis on the native and 64-channel visibility spectra at one cut; plot and return summary lines."""
    os.makedirs(RM_DIR, exist_ok=True)
    results = {}
    for key, label, freq, spec in (('native', f'native {len(nu)} ch', nu, nat), ('avg', f'{NCHAN_AVG} ch', nu_avg, avg)):
        res = xhand_fix(freq, spec, tau_ns, phi0, nu_ref)
        if res is None:
            msg(f'  {label}: fewer than 8 usable channels, skipped')
            continue
        res['label'] = label
        run_rmsynth(res, f'{RM_DIR}/vis_gt{cut:g}m_{len(freq)}ch_UVfix.txt')
        results[key] = res
    lines = [f'Pseudo cross-hand phase and RM synthesis at >= {cut:g} m (rmsynth1d {RMSYN_FLAGS}; MAD clip {CLIP_NSIG:g} sigma on the noise)',
             f'  applied to both: tau = {tau_ns:+.3f} ns, phi0 = {np.degrees(phi0):+.2f} deg at {nu_ref / 1e9:.4f} GHz']
    for res in results.values():
        fit, label = res['fit'], res['label']
        own = (f'own search (not applied): {fit["best_ns"]:+.3f} ns, {np.degrees(fit["phi0"]):+.1f} deg, S/N {fit["best_snr"]:.1f}, '
               f'{100 * fit["p_false"]:.0f}% of noise positions reach it') if fit else 'own search: too few channels'
        lines += [f'  {label}: {res["n_used"]} ch used, {res["n_clip"]} clipped; {own}; '
                  f'V chi2_red {res["chi2_V_before"]:.2f} -> {res["chi2_V_after"]:.2f}',
                  f'      RM {rm_value(res, "phiPeakPIfit_rm2"):+.2f} +/- {rm_value(res, "dPhiPeakPIfit_rm2"):.2f} rad/m^2   '
                  f'PI {1e3 * rm_value(res, "ampPeakPIfit"):.4f} +/- {1e3 * rm_value(res, "dAmpPeakPIfit"):.4f} mJy   '
                  f'S/N {rm_value(res, "snrPIfit"):.1f}   angle {rm_value(res, "polAngle0Fit_deg"):.1f} deg   '
                  f'FDF noise {1e3 * rm_value(res, "dFDFcorMAD"):.4f} mJy   L/I {100 * rm_value(res, "ampPeakPIfit") / rm_value(res, "Ifreq0"):.2f}%']
    if len(results) == 2:
        a, b = results['native'], results['avg']
        d_rm = rm_value(a, 'phiPeakPIfit_rm2') - rm_value(b, 'phiPeakPIfit_rm2')
        lines += [f'  native - 64 ch: RM {d_rm:+.2f} rad/m^2 '
                  f'({d_rm / np.hypot(rm_value(a, "dPhiPeakPIfit_rm2"), rm_value(b, "dPhiPeakPIfit_rm2")):+.2f} sigma), '
                  f'angle {rm_value(a, "polAngle0Fit_deg") - rm_value(b, "polAngle0Fit_deg"):+.1f} deg',
                  f'  native / 64 ch: PI {rm_value(a, "ampPeakPIfit") / rm_value(b, "ampPeakPIfit"):.3f}   '
                  f'S/N {rm_value(a, "snrPIfit") / rm_value(b, "snrPIfit"):.3f}   FDF noise {rm_value(a, "dFDFcorMAD") / rm_value(b, "dFDFcorMAD"):.3f}']
    plot_xhand(cut, results, tau_ns)
    lines += plot_depolarisation(results, nu_avg[1] - nu_avg[0])
    return lines


def plot_xhand(cut, results, tau_ns):
    """Delay searches with the applied delay, U and V before and after the common cross-hand fix, and the dirty FDF, for each resolution."""
    fig, axes = plt.subplots(4, 1, figsize=(11, 16))
    axes[0].axvline(tau_ns, color='k', ls='--', lw=1, label=f'applied: {tau_ns:+.2f} ns (weighted median)')
    for key, res in results.items():
        native = key == 'native'
        fit, label, colour = res['fit'], res['label'], 'C0' if native else 'C1'
        fghz = res['freq'] / 1e9
        if fit is not None:
            axes[0].plot(fit['tau_ns'], fit['snr'], lw=0.8, color=colour, label=f'{label}: S/N {fit["best_snr"]:.1f} at {fit["best_ns"]:+.2f} ns')
        for ax, (u_key, v_key) in zip(axes[1:3], (('U_obs', 'V_obs'), ('U', 'V'))):
            style = {'lw': 0.5, 'alpha': 0.5} if native else {'marker': 'o', 'ms': 3, 'ls': 'none'}
            ax.plot(fghz, 1e3 * res[u_key], color=colour, **style, label=f'U, {label}')
            ax.plot(fghz, 1e3 * res[v_key], color=colour, **dict(style, alpha=0.3 if native else 0.6), mfc='none', label=f'V, {label}')
        if res['fdf'] is not None:
            phi, re, im = res['fdf'][:, 0], res['fdf'][:, 1], res['fdf'][:, 2]
            axes[3].plot(phi, 1e3 * np.hypot(re, im), color=colour, lw=0.8,
                         label=f'{label}: RM {rm_value(res, "phiPeakPIfit_rm2"):+.1f} +/- {rm_value(res, "dPhiPeakPIfit_rm2"):.1f}, '
                               f'S/N {rm_value(res, "snrPIfit"):.1f}')
    axes[0].axhline(UVFIX_MIN_SNR, color='C3', ls='-.', lw=0.8, label=f'RMSYNTH_01 threshold (S/N {UVFIX_MIN_SNR:g})')
    axes[0].set_xlabel('Cross-hand delay tau (ns)')
    axes[0].set_ylabel('|Z(tau)| / noise floor')
    axes[0].set_title(f'Delay search of (U + iV)^2, +/- {UVFIX_MAX_DELAY_NS:g} ns, baselines >= {cut:g} m', fontsize=10)
    for ax, title in zip(axes[1:3], ('U and V as observed (feed frame)', f'After removing the common pseudo cross-hand phase (tau {tau_ns:+.2f} ns): U derotated, V residual')):
        ax.axhline(0, color='k', lw=0.5)
        ax.set_xlabel('Frequency (GHz)')
        ax.set_ylabel('Flux density (mJy)')
        ax.set_title(title, fontsize=10)
        lims = clipped_limits(1e3 * np.concatenate([res['U_obs'] for res in results.values()] + [res['V_obs'] for res in results.values()]), CLIP_NSIG, 0.2)
        if lims:
            ax.set_ylim(*lims)
    axes[3].set_xlabel('Faraday depth (rad/m^2)')
    axes[3].set_ylabel('|FDF| dirty (mJy)')
    axes[3].set_xlim(-RM_MAX, RM_MAX)
    axes[3].set_title('RM synthesis of Q + iU (derotated U)', fontsize=10)
    for ax in axes:
        ax.legend(fontsize=7, loc='upper right')
    fig.tight_layout()
    fig.savefig(XHAND_PNG, dpi=120)
    plt.close(fig)
    msg(f'Saved {XHAND_PNG}')


def lin_pol_fraction(res):
    """Debiased linear polarisation fraction L/I and its error, from Q and the derotated U."""
    L = np.sqrt(np.maximum(res['Q'] ** 2 + res['U'] ** 2 - 0.5 * (res['dQ'] ** 2 + res['dU'] ** 2), 0))
    return L / res['I'], 0.5 * (res['dQ'] + res['dU']) / res['I']


def plot_depolarisation(results, dnu_avg):
    """Predicted 64-channel bandwidth depolarisation from the native RM, with the 64-channel and native L/I over the top."""
    native = results.get('native')
    if native is None or not np.isfinite(rm_value(native, 'phiPeakPIfit_rm2')):
        return ['  depolarisation: no native RM synthesis result, skipped']
    rm = rm_value(native, 'phiPeakPIfit_rm2')
    amp = rm_value(native, 'ampPeakPIfitEff')
    p0 = (amp if np.isfinite(amp) else rm_value(native, 'ampPeakPIfit')) / rm_value(native, 'Ifreq0')   # as RMSYNTH_04
    dnu_native = np.median(np.diff(native['freq']))
    freq = np.linspace(native['freq'].min(), native['freq'].max(), 500)
    d_avg, d_nat = depol_factor(freq, dnu_avg, rm), depol_factor(freq, dnu_native, rm)

    fig, (ax_d, ax_p) = plt.subplots(2, 1, figsize=(11, 9), sharex=True)
    ax_d.plot(freq / 1e9, d_avg, color='C1', label=f'{NCHAN_AVG} ch ({dnu_avg / 1e6:.2f} MHz)')
    ax_d.plot(freq / 1e9, d_nat, color='C0', label=f'native ({dnu_native / 1e6:.3f} MHz)')
    ax_d.set_ylabel('Depolarisation factor')
    ax_d.set_title(f'Bandwidth depolarisation predicted for RM = {rm:+.1f} rad/m^2 (native RM synthesis)', fontsize=10)
    ax_d.legend(fontsize=8)

    frac_nat, _ = lin_pol_fraction(native)
    ax_p.plot(native['freq'] / 1e9, 100 * frac_nat, '.', ms=2, color='C0', alpha=0.4, label=f'L/I, {native["label"]}', zorder=3)
    ax_p.plot(freq / 1e9, 100 * p0 * d_avg, color='C3', label=f'p0 x {NCHAN_AVG}-ch depolarisation (predicted)', zorder=4)
    ax_p.axhline(100 * p0, color='k', ls=':', lw=0.8, label=f'p0 = {100 * p0:.2f}% (no depolarisation)')
    lines = [f'  depolarisation: RM {rm:+.2f} rad/m^2, p0 {100 * p0:.2f}% (native); predicted {NCHAN_AVG}-ch factor '
             f'{d_avg.min():.3f} to {d_avg.max():.3f}, native >= {d_nat.min():.4f}',
             f'  depolarisation: {native["label"]} median L/I {100 * np.nanmedian(frac_nat):.2f}% (noise-dominated per channel)']
    lims_vals = [p0]
    if 'avg' in results:
        res = results['avg']
        frac, dfrac = lin_pol_fraction(res)
        pred = p0 * depol_factor(res['freq'], dnu_avg, rm)
        ax_p.errorbar(res['freq'] / 1e9, 100 * frac, 100 * dfrac, fmt='o', ms=4, color='C1', label=f'L/I, {res["label"]}', zorder=2)
        ok = np.isfinite(frac) & (dfrac > 0)
        lines.append(f'  depolarisation: {res["label"]} median L/I {100 * np.median(frac[ok]):.2f}% vs predicted {100 * np.median(pred[ok]):.2f}%; '
                     f'measured / predicted {np.median(frac[ok] / pred[ok]):.3f}; chi2_red {np.mean(((frac[ok] - pred[ok]) / dfrac[ok]) ** 2):.2f}')
        lims_vals = np.concatenate([frac[ok], [p0]])
    lims = clipped_limits(100 * np.asarray(lims_vals), CLIP_NSIG, 2.0)
    if lims:
        ax_p.set_ylim(max(lims[0], 0), lims[1])
    ax_p.set_xlabel('Frequency (GHz)')
    ax_p.set_ylabel('Linear polarisation fraction L/I (%)')
    ax_p.legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(DEPOL_PNG, dpi=120)
    plt.close(fig)
    msg(f'Saved {DEPOL_PNG}')
    return lines


def summary(stats, block, timers, nchan, extra):
    """Print and save the per-Stokes signal, noise and consistency statistics, the extra (cut and delay) lines and the timings."""
    lines = [f'MAD clipping at {CLIP_NSIG:g} sigma on vis - imfit; fluxes and noise in mJy (medians over the kept channels)']
    for s, st in stats.items():
        m = {k: 1e3 * st[k] for k in ('vis', 'img', 'diff', 'diff_sig', 'n_vis', 'n_nat', 'n_img', 'n_fit')}
        lines += [f'Stokes {s}: {st["kept"]}/{st["n"]} channels kept',
                  f'  signal       vis {m["vis"]:.4f}   imfit {m["img"]:.4f}   vis - imfit {m["diff"]:+.4f} +/- {m["diff_sig"]:.4f}',
                  f'  noise        vis {m["n_vis"]:.4f} ({NCHAN_AVG} ch)   native / sqrt({block}) {m["n_nat"]:.4f}   '
                  f'image pixels {m["n_img"]:.4f}   imfit error {m["n_fit"]:.4f}',
                  f'  noise ratio  vis / image {st["ratio_vi"]:.3f}   native-scaled / vis {st["n_nat"] / st["n_vis"]:.3f}   '
                  f'imfit error / image {st["n_fit"] / st["n_img"]:.3f}',
                  f'  consistency  slope vis/imfit {st["slope"]:.4f}   correlation {st["corr"]:.4f}   '
                  f'scatter(vis - imfit) / vis noise {st["diff_sig"] / st["n_vis"]:.3f}',
                  f'               chi2_red {st["chi2"]:.3f}   within 1 / 3 sigma {st["in1"]:.0f}% / {st["in3"]:.0f}%']
    lines += extra
    lines += ['Timing (s)',
              f'  reading {SUB_COLUMN} + {SRC_COLUMN} {timers["read"]:.1f}   averaging native {nchan} ch {timers["native"]:.1f}   '
              f'{NCHAN_AVG} ch {timers["avg"]:.1f}   imfit {NCHAN_AVG} ch x IQUV {timers["imfit"]:.1f}   '
              f'cross-hand fix + RM synthesis {timers["rmsynth"]:.1f}']
    for line in lines:
        msg(line)
    with open(SUMMARY_TXT, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    msg(f'Saved {SUMMARY_TXT}')


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Check the inputs, fit the zoom images with imfit and compare with coherent visibility averages at the MFS fit position."""
    t0 = time.time()
    ms = MS_NAME.rstrip('/')
    seed = SkyCoord(SEED_RA, SEED_DEC, unit=(u.hourangle, u.deg))
    step('SETTINGS')
    msg(f'MS: {ms}; seed {SEED_RA} {SEED_DEC} (CASA: {casa_direction(seed)}); |uvw| cuts {", ".join(f"{c:g}" for c in sorted(UV_CUTS_M))} m')
    msg(f'Visibilities: {SUB_COLUMN} + {SRC_COLUMN}; {NCHAN_AVG} and native channels; {N_RANDOM} noise positions')
    msg(f'Images: {IMAGE_PREFIX}-*')
    msg(f'Dry run: {DRY_RUN}')

    step('CHECK 1/4: COLUMNS')
    problems = check_columns(ms)
    step('CHECK 2/4: ZOOM IMAGES')
    image_problems = check_images()
    problems += image_problems
    step('CHECK 3/4: FLAGGED CHANNELS')
    if image_problems:
        msg('Skipped: zoom images not usable')
    else:
        f_img, good = flagged_channels()
        if not good.any():
            problems.append('every channel is flagged')
    step('CHECK 4/4: CLEAN COMPONENTS')
    comps, model_wcs, comp_problems = load_components()
    problems += comp_problems
    msg(f'rmsynth1d: {shutil.which("rmsynth1d") or "NOT found"}')
    if shutil.which('rmsynth1d') is None:
        problems.append('rmsynth1d (RM-tools) is not on the PATH')
    if problems:
        sys.exit('Problems found:\n' + '\n'.join('  - ' + p for p in problems))
    msg('All checks passed')
    if DRY_RUN:
        msg('Dry run: stopping here')
        return
    os.makedirs(OUT_DIR, exist_ok=True)
    casalog.setlogfile(CASA_LOG)
    msg(f'Outputs: {OUT_DIR}/ (CASA log {CASA_LOG})')

    step('STEP 1/3: MFS IMFIT POSITION')
    target, pix = fit_mfs(seed)

    step('STEP 2/3: PHASE ROTATION AND COHERENT AVERAGING')
    positions = SkyCoord([target] + list(noise_positions(target, comps, model_wcs)))
    with table(f'{ms}::FIELD', ack=False) as ft:
        ra0, dec0 = ft.getcol('PHASE_DIR')[0, 0]
    lmn = direction_cosines(positions, ra0, dec0)
    msg(f'Target offset from the phase centre: l {np.degrees(lmn[0, 0]) * 3600:+.2f}", m {np.degrees(lmn[0, 1]) * 3600:+.2f}"')
    means, nu, nu_avg, timers = coherent_averages(ms, lmn, phase_sign(ms, lmn))

    step('STEP 3/3: CHANNEL IMFIT AND COMPARISON')
    t1 = time.time()
    img_val, img_err, img_sig = image_spectra(target, pix, comps, good)
    timers['imfit'] = time.time() - t1
    spectra = {c: stokes_spectra(means[c], good) for c in sorted(UV_CUTS_M)}
    cut0 = min(UV_CUTS_M)                                         # matches the imaging cut
    stats = compare(target, cut0, nu, nu_avg, *spectra[cut0], f_img, img_val, img_err, img_sig, good)
    extra = compare_cuts(target, nu, nu_avg, spectra, f_img, img_val, img_sig)

    step('CROSS-HAND DELAY, RM SYNTHESIS AND DEPOLARISATION AT THE BEST CUT')
    t1 = time.time()
    cut_best = best_cut(spectra)
    extra += plot_delay(cut_best, nu, nu_avg, *spectra[cut_best], f_img, img_val, img_sig)
    chan_lines, tau, phi0 = channelisation_check(cut_best, nu, spectra[cut_best][0])
    extra += chan_lines
    extra += xhand_rmsynth(cut_best, nu, nu_avg, *spectra[cut_best], tau, phi0, nu.mean())
    timers['rmsynth'] = time.time() - t1

    step('SUMMARY')
    summary(stats, len(nu) // NCHAN_AVG, timers, len(nu), extra)
    msg(f'Done in {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
