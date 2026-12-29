#!/usr/bin/env python3
"""
Convolve every channel of a WSClean image set to one common beam.

When WSClean wrote no MFS image, a pseudo-MFS image is also made for each
Stokes parameter.

Authors: andrew.hughes@physics.ox.ac.uk, fraser.cowie@physics.ox.ac.uk

Usage::

    homogenize_beams.py <prefix> [max_images] [rows_per_band] [sigma_threshold]

Notes
-----
For each image group (the whole prefix, or each time interval
``<prefix>-t<N>``):

1. The channel PSFs are sorted into good, flagged (no valid beam; WSClean
   writes BMAJ=0 for a fully flagged channel) and beam outliers.
2. The target beam is the smallest ellipse enclosing every good channel
   beam (one target beam for all intervals if ``cfg.WSC_HOMOGENIZETIME``):
   the minimum-area enclosing (Löwner-John) ellipse of their 1-sigma
   contours, centred on the origin and solved with SLSQP. This is the same
   ellipse Welzl's algorithm finds, to solver tolerance.
3. For each channel, pypher builds the kernel taking its beam to the target
   beam. The beam images given to pypher, and so the kernel, are
   max(KERNEL_MIN_SIZE, KERNEL_BMAJ_FACTOR x target BMAJ) pixels across,
   rounded up to odd. The residual is convolved with that kernel and
   rescaled so its robust noise (MAD) matches the original residual's; the
   model is convolved with the target beam. Their sum is
   ``<name>-image.homogenized.fits`` and the rescaled residual
   ``<name>-residual.homogenized.fits``.
4. Without a WSClean MFS, each Stokes gets a pseudo-MFS image, the per-pixel
   median of its usable homogenized channels with NaN pixels ignored.
5. The run ends with a summary of channels, Stokes and pseudo-MFS images.

A beam tuple is ``(sigma_major, sigma_minor, theta)``: Gaussian sigmas in
degrees and the major-axis angle in radians from +x. FITS BMAJ and BMIN are
FWHM in degrees, and BPA is in degrees.
"""

import argparse
import glob
import os
import re
import subprocess
import sys
import time
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed

import bottleneck as bn
import matplotlib.pyplot as plt
import numpy as np
import psutil
from astropy.convolution import Gaussian2DKernel
from astropy.io import fits
from matplotlib.collections import LineCollection
from scipy.optimize import minimize
from scipy.signal import fftconvolve
from scipy.spatial import ConvexHull

sys.path.append(os.path.abspath(os.path.join(os.path.dirname(__file__), '..')))
from oxkat import config as cfg

FWHM_TO_SIGMA       = 1.0 / np.sqrt(8.0 * np.log(2.0))
MIN_VALID_BEAM      = 1e-12              # degrees; smaller BMAJ/BMIN marks a flagged channel
MAX_CLIP_ITERATIONS = 20
KERNEL_MIN_SIZE     = 51                 # pixels; smallest width of the beam images given to pypher
KERNEL_BMAJ_FACTOR  = 4.0                # beam-image width as a multiple of the target BMAJ
WORKER_ARRAYS       = 14                 # image-sized arrays per convolution worker
WORKER_OVERHEAD     = 100 * 1024 ** 2    # bytes per worker process
STATUSES            = ('clean', 'partial', 'all_nan', 'failed', 'missing')
USABLE              = ('clean', 'partial')


# =============================================================================
# UTILITIES
# =============================================================================

def msg(txt):
    """
    Print a timestamped log line.

    Parameters
    ----------
    txt : str
        Message to print.
    """
    print(time.strftime(' %Y-%m-%d %H:%M:%S | ') + txt, flush=True)


def get_image(fitsfile):
    """
    Read the image plane of a FITS file.

    Parameters
    ----------
    fitsfile : str
        Path to the FITS file.

    Returns
    -------
    ndarray or None
        2D float32 image with degenerate axes dropped, or None if the file
        cannot be read.
    """
    try:
        with fits.open(fitsfile) as hdul:
            data = hdul[0].data
            while data.ndim > 2:
                data = data[0]
            return np.array(data, dtype=np.float32)
    except Exception as e:
        msg(f'Error loading {fitsfile}: {e}')
        return None


def create_fits(image, header, fitsfile):
    """
    Write an image as a (1, 1, ny, nx) FITS cube, as WSClean does.

    Parameters
    ----------
    image : ndarray
        2D, 3D or 4D image.
    header : astropy.io.fits.Header
        Header to write with it.
    fitsfile : str
        Output path; an existing file is overwritten.
    """
    data = image.reshape((1,) * (4 - image.ndim) + image.shape)
    fits.PrimaryHDU(data=data, header=header).writeto(fitsfile, overwrite=True)


def output_stem(identifier):
    """
    Name for the per-group plot and rejected list in the working directory.

    Parameters
    ----------
    identifier : str
        Image group prefix.

    Returns
    -------
    str
        `identifier` without its IMAGES/ or INTERVALS/ directory.
    """
    return identifier.replace('IMAGES/', '').replace('INTERVALS/', '')


def allocated_cpus():
    """
    Number of CPUs available to this job.

    SLURM_CPUS_ON_NODE is not used: it counts the whole node, not the
    allocation.

    Returns
    -------
    int
        CPUs allocated by SLURM (SLURM_CPUS_PER_TASK x SLURM_NTASKS,
        SLURM_JOB_CPUS_PER_NODE or SLURM_NTASKS), else every CPU on the node.
    """
    per_task, ntasks = os.environ.get('SLURM_CPUS_PER_TASK'), os.environ.get('SLURM_NTASKS')
    job_cpus = re.match(r'\d+', os.environ.get('SLURM_JOB_CPUS_PER_NODE', ''))
    if per_task:
        return int(per_task) * int(ntasks or 1)
    if job_cpus:
        return int(job_cpus.group())
    if ntasks:
        return int(ntasks)
    return os.cpu_count() or 1


def available_memory_bytes():
    """
    Memory available to this job.

    Returns
    -------
    memory : int
        Bytes allocated by SLURM (SLURM_MEM_PER_NODE, or SLURM_MEM_PER_CPU
        times the allocated CPUs), else the node's available memory.
    source : str
        Where `memory` came from, for the log.
    """
    per_node = os.environ.get('SLURM_MEM_PER_NODE', '')
    per_cpu  = os.environ.get('SLURM_MEM_PER_CPU', '')
    if per_node.isdigit():
        return int(per_node) * 1024 ** 2, 'SLURM_MEM_PER_NODE'
    if per_cpu.isdigit():
        return int(per_cpu) * allocated_cpus() * 1024 ** 2, 'SLURM_MEM_PER_CPU x allocated CPUs'
    return psutil.virtual_memory().available, 'node available memory'


# =============================================================================
# CHANNEL PSFS AND THE TARGET BEAM
# =============================================================================

def read_beam(header):
    """
    Beam of a PSF header, if it is valid.

    Parameters
    ----------
    header : astropy.io.fits.Header
        PSF (or image) header.

    Returns
    -------
    tuple of float or None
        (BMAJ, BMIN, BPA) in degrees, or None if BMAJ or BMIN is missing,
        non-finite or zero (WSClean writes 0 for a fully flagged channel).
    """
    bmaj, bmin = header.get('BMAJ', 0.0), header.get('BMIN', 0.0)
    if all(np.isfinite(v) and v > MIN_VALID_BEAM for v in (bmaj, bmin)):
        return bmaj, bmin, header.get('BPA', 0.0)
    return None


def classify_psfs(identifier, sigma_threshold):
    """
    Sort the channel PSFs of an image group into good, flagged and outliers.

    Beam size scales as 1/frequency, so BMAJ and BMIN are compared at 1 GHz
    and clipped iteratively: a channel more than `sigma_threshold` standard
    deviations from the median in either axis is rejected as an outlier.
    Clipping stops when no channel is rejected, after a step that would
    reject every channel, or after MAX_CLIP_ITERATIONS. Rejected channels
    are listed in ``<group>_rejected_psfs.txt``.

    Parameters
    ----------
    identifier : str
        Image group prefix; its channel PSFs are ``<identifier>-*-psf.fits``
        (the MFS PSF is not a channel and is left out).
    sigma_threshold : float
        Clipping threshold, in standard deviations.

    Returns
    -------
    dict
        ``n_psf`` : int, number of channel PSFs found.
        ``good`` : list of str, PSFs that passed both checks.
        ``flagged`` : list of str, PSFs with no valid beam.
        ``outliers`` : list of str, PSFs rejected by the clipping.
        ``beams`` : dict, (BMAJ, BMIN, BPA) in degrees for every PSF with a
        valid beam.
    """
    psfs = sorted(f for f in glob.glob(f'{identifier}-*-psf.fits') if '-MFS-' not in f)
    beams, freqs = {}, {}
    for psf in psfs:
        try:
            header = fits.getheader(psf)
        except OSError as e:
            msg(f'Warning: could not read {psf}: {e}')
            continue
        beam, freq = read_beam(header), header.get('CRVAL3', 0.0)
        if beam and freq > 0:
            beams[psf], freqs[psf] = beam, freq
    flagged = [p for p in psfs if p not in beams]

    # Clip until no channel is rejected, or a step would reject every channel
    good = list(beams)
    scaled = {p: np.array(beams[p][:2]) * freqs[p] / 1e9 for p in good}
    for _ in range(MAX_CLIP_ITERATIONS):
        if not good:
            break
        norm = np.array([scaled[p] for p in good])
        std = np.std(norm, axis=0)
        dev = np.abs(norm - np.median(norm, axis=0)) / np.where(std > 0, std, np.inf)
        keep = np.all(dev <= sigma_threshold, axis=1)
        if keep.all() or not keep.any():
            break
        good = [p for p, k in zip(good, keep) if k]
    good_set = set(good)
    outliers = [p for p in beams if p not in good_set]

    msg(f'{os.path.basename(identifier)}: {len(psfs)} channel PSF(s): {len(good)} good, '
        f'{len(flagged)} flagged (no valid beam), {len(outliers)} beam outlier(s) (> {sigma_threshold} sigma)')

    if flagged or outliers:
        final = np.array([scaled[p] for p in good]) if good else np.full((1, 2), np.nan)
        med, std = np.median(final, axis=0), np.std(final, axis=0)
        path = f'{output_stem(identifier)}_rejected_psfs.txt'
        with open(path, 'w') as f:
            f.write(f'# Channel PSFs of {identifier} left out of homogenization: flagged (no valid '
                    f'beam) or beam outliers (> {sigma_threshold} sigma from the median BMAJ or BMIN '
                    f'scaled to 1 GHz)\n'
                    '# psf  reason  freq_GHz  BMAJ_arcsec  BMIN_arcsec  BPA_deg  BMAJ_sigma  BMIN_sigma\n')
            for p in flagged:
                f.write(f'{p}  flagged\n')
            for p in outliers:
                bmaj, bmin, bpa = beams[p]
                dev = np.abs(scaled[p] - med) / np.where(std > 0, std, np.inf)
                f.write(f'{p}  outlier  {freqs[p] / 1e9:.4f}  {bmaj * 3600:.3f}  {bmin * 3600:.3f}  '
                        f'{bpa:.2f}  {dev[0]:.2f}  {dev[1]:.2f}\n')
        msg(f'  Rejected PSFs listed in {path}')

    return {'n_psf': len(psfs), 'good': good, 'flagged': flagged, 'outliers': outliers, 'beams': beams}


def sample_ellipse(a, b, theta, num_pts=100, endpoint=True):
    """
    Points evenly spaced in angle around an ellipse centred on the origin.

    Parameters
    ----------
    a, b : float
        Semi-axes along and across the direction `theta`.
    theta : float
        Angle of the `a` axis, in radians from +x.
    num_pts : int, optional
        Number of points.
    endpoint : bool, optional
        Repeat the first point at the end, closing the curve for plotting.

    Returns
    -------
    ndarray, shape (num_pts, 2)
        (x, y) of each point.
    """
    t = np.linspace(0, 2 * np.pi, num_pts, endpoint=endpoint)
    x, y = a * np.cos(t), b * np.sin(t)
    c, s = np.cos(theta), np.sin(theta)
    return np.column_stack((c * x - s * y, s * x + c * y))


def min_enclosing_ellipse(points):
    """
    Minimum-area ellipse centred on the origin that encloses a set of points.

    Every channel beam is centred on the origin, so the minimum enclosing
    ellipse of their contours is too: it is unique, and the point set is
    symmetric through the origin. The ellipse x^T A x <= 1 is written as
    A = L L^T, with L lower triangular and diagonal exp(s1), exp(s2), so its
    area is proportional to exp(-(s1 + s2)) and A stays positive definite at
    every step. SLSQP maximizes s1 + s2 subject to |L^T p|^2 <= 1 for every
    point p, a smooth three-parameter problem. A is then scaled so the
    farthest point lies exactly on the ellipse, so it encloses every point
    whatever the solver tolerance.

    Parameters
    ----------
    points : ndarray, shape (n, 2)
        Points to enclose, surrounding the origin.

    Returns
    -------
    A : ndarray, shape (2, 2)
        Ellipse matrix: a point x is inside where x^T A x <= 1.
    result : scipy.optimize.OptimizeResult
        Solver result (``success``, ``nit``, ``message``), for the log.
    """
    scale = np.max(np.hypot(*points.T))
    P = points / scale                     # unit scale keeps the solver well conditioned
    x, y = P.T

    def lt_p(v):                           # L^T p for every point
        return np.exp(v[0]) * x + v[2] * y, np.exp(v[1]) * y

    def margin(v):                         # 1 - p^T A p: >= 0 inside the ellipse
        u1, u2 = lt_p(v)
        return 1 - u1 ** 2 - u2 ** 2

    def margin_jac(v):
        u1, u2 = lt_p(v)
        return -2 * np.column_stack((u1 * np.exp(v[0]) * x, u2 * np.exp(v[1]) * y, u1 * y))

    # Start from the unit circle, which passes through the farthest point
    result = minimize(lambda v: -(v[0] + v[1]), x0=np.zeros(3), jac=lambda v: np.array([-1.0, -1.0, 0.0]),
                      constraints={'type': 'ineq', 'fun': margin, 'jac': margin_jac},
                      method='SLSQP', options={'ftol': 1e-12, 'maxiter': 1000})
    s1, s2, t = result.x
    L = np.array([[np.exp(s1), 0.0], [t, np.exp(s2)]])
    A = L @ L.T
    A /= np.max(np.einsum('ij,jk,ik->i', P, A, P))
    return A / scale ** 2, result


def ellipse_axes(A):
    """
    Semi-axes and orientation of the ellipse x^T A x <= 1.

    Parameters
    ----------
    A : ndarray, shape (2, 2)
        Symmetric positive-definite ellipse matrix.

    Returns
    -------
    tuple of float
        (semi_major, semi_minor, theta), with theta the major-axis angle in
        radians from +x, between 0 and pi.

    Raises
    ------
    RuntimeError
        If `A` is not positive definite.
    """
    w, V = np.linalg.eigh(A)               # ascending, so column 0 is the major axis
    if w[0] <= 0:
        raise RuntimeError('degenerate target beam (ellipse matrix not positive definite)')
    major = V[:, 0] if V[1, 0] >= 0 else -V[:, 0]
    return 1.0 / np.sqrt(w[0]), 1.0 / np.sqrt(w[1]), float(np.arctan2(major[1], major[0]))


def target_beam(identifier, psf_set):
    """
    Smallest beam enclosing every good channel beam of an image group.

    Each channel beam is sampled at 100 points on its 1-sigma contour, and
    the target beam is the minimum-area ellipse enclosing the convex hull of
    all the points. The fit is plotted to ``<group>_ellipse.png``.

    Parameters
    ----------
    identifier : str
        Image group prefix, for the log and the plot name.
    psf_set : dict
        Output of classify_psfs() for the group.

    Returns
    -------
    tuple of float
        Target beam (sigma_major, sigma_minor, theta).

    Raises
    ------
    ValueError
        If the group has no good channel PSF.
    """
    if not psf_set['good']:
        raise ValueError(f'no channel PSF of {identifier} passed the beam checks')
    contours = np.array([sample_ellipse(bmaj * FWHM_TO_SIGMA, bmin * FWHM_TO_SIGMA,
                                        np.radians(bpa) + 0.5 * np.pi, endpoint=False)
                         for bmaj, bmin, bpa in (psf_set['beams'][p] for p in psf_set['good'])])
    points = contours.reshape(-1, 2)
    hull = points[ConvexHull(points).vertices]
    A, result = min_enclosing_ellipse(hull)
    beam = ellipse_axes(A)
    keys = beam_keywords(beam)
    msg(f'Target beam for {os.path.basename(identifier)}: {keys["BMAJ"] * 3600:.2f}" x '
        f'{keys["BMIN"] * 3600:.2f}", BPA {keys["BPA"]:.1f} deg, from {len(contours)} channel beam(s)')
    pix_arcsec = abs(fits.getheader(psf_set['good'][0])['CDELT1']) * 3600.0
    msg(f'  Beam/kernel images: {kernel_size(keys["BMAJ"] * 3600.0 / pix_arcsec)} px across '
        f'at {pix_arcsec:.3f}"/px')
    if result.success:
        msg(f'  Minimum enclosing ellipse of {len(hull)} hull points converged in {result.nit} iteration(s)')
    else:
        msg(f'  WARNING: minimum enclosing ellipse of {len(hull)} hull points stopped after {result.nit} '
            f'iteration(s) ({result.message}); the target beam encloses every channel beam but may be '
            'slightly larger than needed')
    plot_target_beam(identifier, contours, hull, beam)
    return beam


def plot_target_beam(identifier, contours, hull, beam):
    """
    Plot the channel beams, their convex hull and the target beam.

    Offsets are in arcsec, at true shape, on square axes that each span the
    target BMAJ (FWHM), so the 1-sigma contours fit inside. The plot is
    saved to ``<group>_ellipse.png``; a failure is logged and does not stop
    the run.

    Parameters
    ----------
    identifier : str
        Image group prefix, for the plot name.
    contours : ndarray, shape (n_beams, n_pts, 2)
        1-sigma contour of each channel beam, in degrees.
    hull : ndarray, shape (m, 2)
        Convex hull vertices of the contour points, in degrees.
    beam : tuple of float
        Target beam (sigma_major, sigma_minor, theta).
    """
    try:
        loops = 3600 * np.concatenate([contours, contours[:, :1]], axis=1)   # closed, in arcsec
        keys = beam_keywords(beam)
        lim = 3600 * keys['BMAJ'] / 2       # both axes span the target BMAJ (FWHM)

        fig, ax = plt.subplots(figsize=(6.5, 6.5))
        ax.add_collection(LineCollection(loops, colors='tab:green', linewidths=0.6, alpha=0.35,
                                         label=f'Channel beams ({len(contours)})'))
        ax.scatter(*(3600 * hull.T), s=10, color='tab:red', zorder=3, label='Convex hull points')
        ax.plot(*(3600 * sample_ellipse(*beam, num_pts=361).T), 'k--', linewidth=1.5, zorder=4,
                label='Target beam')
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_aspect('equal')
        ax.set_xlabel('RA offset (arcsec)')
        ax.set_ylabel('Dec offset (arcsec)')
        ax.set_title(f'{os.path.basename(identifier)}\nTarget beam {keys["BMAJ"] * 3600:.2f}" x '
                     f'{keys["BMIN"] * 3600:.2f}", BPA {keys["BPA"]:.1f}° (contours at 1σ)',
                     fontsize=10)
        ax.legend(loc='best', fontsize=9, framealpha=0.9)
        ax.grid(True, alpha=0.3)
        name = f'{output_stem(identifier)}_ellipse.png'
        fig.tight_layout()
        fig.savefig(name, dpi=150, bbox_inches='tight')
        msg(f'Saved target beam plot: {name}')
    except Exception as e:
        msg(f'Warning: could not plot the target beam: {e}')
    finally:
        plt.close('all')


# =============================================================================
# HOMOGENIZATION
# =============================================================================

def kernel_size(bmaj_pix):
    """
    Width of the beam images given to pypher.

    Parameters
    ----------
    bmaj_pix : float
        Target beam BMAJ (FWHM), in pixels.

    Returns
    -------
    int
        max(KERNEL_MIN_SIZE, KERNEL_BMAJ_FACTOR * bmaj_pix), rounded up to an
        odd integer so the beam peak sits on the central pixel.
    """
    size = int(np.ceil(KERNEL_BMAJ_FACTOR * bmaj_pix))
    if size % 2 == 0:
        size += 1
    return max(KERNEL_MIN_SIZE, size)


def gaussian_psf(sigma_major_pix, sigma_minor_pix, theta, size):
    """
    Elliptical Gaussian beam image, normalised to a peak of 1.

    Parameters
    ----------
    sigma_major_pix, sigma_minor_pix : float
        Gaussian sigmas along and across the major axis, in pixels.
    theta : float
        Major-axis angle, in radians from +x.
    size : int
        Image width in pixels, from kernel_size().

    Returns
    -------
    ndarray, shape (size, size)
        The beam, centred in the image.
    """
    psf = Gaussian2DKernel(x_stddev=sigma_major_pix, y_stddev=sigma_minor_pix, theta=theta,
                           x_size=size, y_size=size, mode='center').array
    return psf / psf.max()


def beam_keywords(beam):
    """
    FITS beam keywords of a beam.

    Parameters
    ----------
    beam : tuple of float
        (sigma_major, sigma_minor, theta).

    Returns
    -------
    dict
        BMAJ and BMIN (FWHM, degrees) and BPA (degrees).
    """
    a, b, theta = beam
    return {'BMAJ': a / FWHM_TO_SIGMA, 'BMIN': b / FWHM_TO_SIGMA, 'BPA': float(np.degrees(theta - 0.5 * np.pi))}


def robust_noise(image):
    """
    Robust noise of an image: its MAD about the median, scaled to a Gaussian sigma.

    Parameters
    ----------
    image : ndarray
        Image; NaN pixels are ignored.

    Returns
    -------
    float
        1.4826 x median(|image - median(image)|); NaN if every pixel is NaN.
    """
    return 1.4826 * float(bn.nanmedian(np.abs(image - bn.nanmedian(image))))


def homogenize_channel(psf, beam):
    """
    Homogenize every Stokes image of one channel (or of the WSClean MFS).

    pypher builds the kernel taking the channel beam to the target beam; an
    existing ``<name>-psf.kernel.fits`` is reused. The residual is convolved
    with the kernel and multiplied by the ratio of its robust noise before
    and after (logged per Stokes and stored in header RESSCALE; 1 if either
    noise is not positive), and the
    model is convolved with the target beam: their sum is the homogenized
    image. Each image's output is checked for non-finite pixels
    and their cause: fftconvolve spreads even one non-finite input pixel
    across the whole image. Runs in a worker process, so it stays at module
    level.

    Parameters
    ----------
    psf : str
        Channel PSF, ``<name>-psf.fits``; its images are ``<name>*-image.fits``
        with matching ``-model.fits`` and ``-residual.fits`` (Plin and Ptot
        images are skipped).
    beam : tuple of float
        Target beam (sigma_major, sigma_minor, theta).

    Returns
    -------
    dict
        ``psf`` : str, the input PSF.
        ``ok`` : bool, False if pypher failed.
        ``status`` : dict, per homogenized image: 'clean', 'partial' (some
        pixels non-finite), 'all_nan' (every pixel non-finite) or 'failed'.
        ``cause`` : dict, per image with non-finite pixels: the inputs that
        were already non-finite, joined by '+' (model, residual, kernel), or
        'fftconvolve' if every input was finite.
        ``message`` : str, one line for the log.
    """
    header = fits.getheader(psf)
    deg_to_pix = 1.0 / abs(header['CDELT1'])
    size = kernel_size(beam[0] / FWHM_TO_SIGMA * deg_to_pix)
    target = gaussian_psf(beam[0] * deg_to_pix, beam[1] * deg_to_pix, beam[2], size)
    kernel_path = psf.replace('psf.fits', 'psf.kernel.fits')
    stem = psf[:-len('-psf.fits')]
    result = {'psf': psf, 'ok': False, 'status': {}, 'cause': {}}

    reused = os.path.exists(kernel_path)
    if not reused:
        # pypher works from images of both beams on the channel's pixel grid
        channel_path = psf.replace('psf.fits', 'psf.zoom.fits')
        target_path  = psf.replace('psf.fits', 'psf.new.fits')
        channel = gaussian_psf(header['BMAJ'] * FWHM_TO_SIGMA * deg_to_pix,
                               header['BMIN'] * FWHM_TO_SIGMA * deg_to_pix,
                               np.radians(header['BPA']) + 0.5 * np.pi, size)
        fits.PrimaryHDU(channel, header.copy()).writeto(channel_path, overwrite=True)
        target_header = header.copy()
        target_header.update(beam_keywords(beam))
        fits.PrimaryHDU(target, target_header).writeto(target_path, overwrite=True)
        try:
            subprocess.run(['pypher', channel_path, target_path, kernel_path], check=True)
        except (OSError, subprocess.CalledProcessError) as e:
            result['message'] = f'pypher failed for {os.path.basename(psf)}: {e}'
            return result

    kernel = get_image(kernel_path)
    images = sorted(im for im in glob.glob(f'{stem}*-image.fits') if '-Plin-' not in im and '-Ptot-' not in im)
    scales = []                            # residual rescaling per Stokes, for the log
    for im in images:
        out = im.replace('image.fits', 'image.homogenized.fits')
        try:
            model    = get_image(im.replace('image.fits', 'model.fits'))
            residual = get_image(im.replace('image.fits', 'residual.fits'))
            if model is None or residual is None or kernel is None:
                msg(f'Warning: could not load the model, residual or kernel for {os.path.basename(im)}; skipped')
                result['status'][out] = 'failed'
                continue

            bad_in = {name: int(np.count_nonzero(~np.isfinite(arr)))
                      for name, arr in (('model', model), ('residual', residual), ('kernel', kernel))}
            residual_new = fftconvolve(residual, kernel, mode='same')
            noise_pre, noise_post = robust_noise(residual), robust_noise(residual_new)
            scale = noise_pre / noise_post if noise_pre > 0 and noise_post > 0 else 1.0   # restores the pre-convolution noise
            residual_new *= scale
            image_new    = fftconvolve(model, target, mode='same') + residual_new
            stokes = im[len(stem):-len('-image.fits')].lstrip('-') or 'I'
            scales.append(f'{stokes} x{scale:.3f} ({noise_pre * 1e6:.1f} -> {noise_post * 1e6:.1f} uJy/beam)')

            n_bad = int(np.count_nonzero(~np.isfinite(image_new)))
            if n_bad == 0:
                result['status'][out] = 'clean'
            else:
                result['status'][out] = 'all_nan' if n_bad == image_new.size else 'partial'
                result['cause'][out] = '+'.join(k for k, v in bad_in.items() if v) or 'fftconvolve'
                inputs = ', '.join(f'{k} {v}' for k, v in bad_in.items() if v)
                why = (f'non-finite input pixels ({inputs}) spread by fftconvolve' if inputs
                       else 'all inputs finite, so fftconvolve itself produced them')
                msg(f'WARNING: {os.path.basename(out)}: {n_bad} of {image_new.size} pixels '
                    f'({100 * n_bad / image_new.size:.1f}%) non-finite after homogenization; cause: {why}')

            out_header = fits.getheader(im)
            out_header.update(beam_keywords(beam))
            out_header['RESSCALE'] = (scale, 'residual noise renormalisation factor')
            out_header['HISTORY'] = 'Beam homogenized using pypher kernel'
            create_fits(image_new.astype(np.float32), out_header, out)
            create_fits(residual_new.astype(np.float32), out_header,
                        im.replace('image.fits', 'residual.homogenized.fits'))
        except Exception as e:
            msg(f'Error homogenizing {os.path.basename(im)}: {e}')
            result['status'][out] = 'failed'

    result['ok'] = True
    kernel_px = f'{kernel.shape[0]} px' if kernel is not None else 'unreadable'
    result['message'] = (f'Homogenized {os.path.basename(stem)}: {len(images)} image(s), '
                         f'target beam {size} px, kernel {kernel_px}'
                         + (' (existing kernel)' if reused else '')
                         + ('; residual rescaled (noise before -> after convolution): ' + ', '.join(scales)
                            if scales else ''))
    return result


def homogenize_group(identifier, psf_set, beam, resources, max_images, rows_per_band):
    """
    Homogenize one image group and, without a WSClean MFS, make its pseudo-MFS images.

    The good channels (and the WSClean MFS, if there is one with a valid
    beam) are homogenized in parallel, one channel per worker process. The
    number of workers is limited by the CPUs and by the memory, at about
    WORKER_ARRAYS image-sized arrays per worker. The usable channels are then
    counted per Stokes: the beam checks are per channel, so counts that
    differ between Stokes point to Stokes-specific flagging or bad images.

    Parameters
    ----------
    identifier : str
        Image group prefix.
    psf_set : dict
        Output of classify_psfs() for the group.
    beam : tuple of float
        Target beam (sigma_major, sigma_minor, theta).
    resources : dict
        ``cpus`` (int) and ``memory`` (int, bytes) available to the job.
    max_images : int
        Most channels in a pseudo-MFS median.
    rows_per_band : int or None
        Image rows per band in the pseudo-MFS median; None sizes the bands
        to the memory.

    Returns
    -------
    dict
        Group summary for print_run_summary(): ``identifier``, channel counts
        (``n_psf``, ``n_good``, ``n_flagged``, ``n_outlier``,
        ``n_failed_psf``), ``stokes`` (per Stokes label, the count of each
        status in STATUSES, ``usable``, and ``causes`` of non-finite pixels)
        and ``mfs`` ('wsclean', or the output of make_pseudo_mfs_images()).
        If no channel is usable, only ``identifier`` and ``error``.
    """
    good = psf_set['good']
    if not good:
        return {'identifier': identifier, 'error': 'no channel PSF passed the beam checks'}

    mfs_psf = f'{identifier}-MFS-psf.fits'
    has_mfs = os.path.exists(mfs_psf)
    jobs = good + ([mfs_psf] if has_mfs and read_beam(fits.getheader(mfs_psf)) else [])

    sample = glob.glob(good[0][:-len('-psf.fits')] + '*-image.fits')
    if sample:
        h = fits.getheader(sample[0])
        image_bytes = abs(h['BITPIX']) // 8 * int(np.prod([h[f'NAXIS{i}'] for i in range(1, h['NAXIS'] + 1)]))
        per_worker = WORKER_ARRAYS * image_bytes + WORKER_OVERHEAD
    else:
        per_worker = 2 * 1024 ** 3
    n_workers = max(1, min(resources['cpus'], resources['memory'] // per_worker, len(jobs)))
    msg(f'Homogenizing {os.path.basename(identifier)}: {len(jobs)} PSF(s), '
        f'{n_workers} worker(s) at ~{per_worker / 1024 ** 3:.2f} GB each')

    status, cause, n_failed = {}, {}, 0
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        futures = {pool.submit(homogenize_channel, psf, beam): psf for psf in jobs}
        for future in as_completed(futures):
            try:
                result = future.result()
            except Exception as e:
                msg(f'ERROR homogenizing {os.path.basename(futures[future])}: {e}')
                n_failed += 1
                continue
            msg(result['message'])
            n_failed += not result['ok']
            status.update(result['status'])
            cause.update(result['cause'])

    summary = {'identifier': identifier, 'n_psf': psf_set['n_psf'], 'n_good': len(good),
               'n_flagged': len(psf_set['flagged']), 'n_outlier': len(psf_set['outliers']),
               'n_failed_psf': n_failed, 'stokes': {}, 'mfs': 'wsclean' if has_mfs else {}}

    stokes = [s for s in ('-I', '-Q', '-U', '-V') if glob.glob(f'{identifier}*{s}-*')] or ['']
    usable_images = {}
    for stoke in stokes:
        label = stoke.lstrip('-') or 'I'
        names = [p.replace('-psf.fits', f'{stoke}-image.homogenized.fits') for p in good]
        counts = Counter(status.get(name, 'missing') for name in names)
        n = {k: counts[k] for k in STATUSES}
        n['usable'] = n['clean'] + n['partial']
        n['causes'] = dict(Counter(cause[name] for name in names if name in cause))
        summary['stokes'][label] = n
        usable_images[stoke] = [name for name in names if status.get(name) in USABLE]
        msg(f'  Stokes {label}: {n["usable"]} of {len(names)} channel(s) usable ({n["clean"]} clean, '
            f'{n["partial"]} partly non-finite); {n["all_nan"]} all non-finite, {n["failed"]} failed, '
            f'{n["missing"]} missing')
    usable = {label: n['usable'] for label, n in summary['stokes'].items()}
    if len(set(usable.values())) > 1:
        msg('WARNING: usable channel counts differ between Stokes ('
            + ', '.join(f'{s}={k}' for s, k in usable.items())
            + ') -- possibly Stokes-specific flagging or bad images; see the warnings above')

    if not has_mfs:
        summary['mfs'] = make_pseudo_mfs_images(identifier, usable_images, resources, max_images, rows_per_band)
    return summary


# =============================================================================
# PSEUDO-MFS IMAGES
# =============================================================================

def nanmedian_stack(images, max_bytes, rows_per_band=None):
    """
    Per-pixel median over a set of images, ignoring NaN pixels.

    The images are memory-mapped and read one band of rows at a time, so
    only the band is held in memory, along with bottleneck's working copy
    of it.

    Parameters
    ----------
    images : list of str
        FITS images, all the same shape.
    max_bytes : int
        Memory for the band and its working copy, used to size the bands.
    rows_per_band : int or None, optional
        Rows per band, overriding `max_bytes`.

    Returns
    -------
    ndarray, shape (ny, nx)
        Median image (float32); NaN where a pixel is NaN in every image.
    """
    header = fits.getheader(images[0])
    ny, nx = header['NAXIS2'], header['NAXIS1']
    rows = min(ny, rows_per_band or max(1, int(max_bytes // (2 * 4 * nx * len(images)))))
    band = np.empty((len(images), rows, nx), dtype=np.float32)
    median = np.empty((ny, nx), dtype=np.float32)
    for y0 in range(0, ny, rows):
        y1 = min(y0 + rows, ny)
        for k, im in enumerate(images):
            with fits.open(im, memmap=True) as hdul:
                data = hdul[0].data
                band[k, :y1 - y0] = data[(0,) * (data.ndim - 2) + (slice(y0, y1),)]
        median[y0:y1] = bn.nanmedian(band[:, :y1 - y0], axis=0)
    return median


def write_pseudo_mfs(images, out, max_bytes, rows_per_band):
    """
    Write one pseudo-MFS image: the per-pixel median of its channel images.

    The header is the first channel's, with CRVAL3 set to the mean channel
    frequency. Runs in a worker process.

    Parameters
    ----------
    images : list of str
        Homogenized channel images of one Stokes.
    out : str
        Output path.
    max_bytes : int
        Memory for the median bands (see nanmedian_stack()).
    rows_per_band : int or None
        Rows per band, overriding `max_bytes`.

    Returns
    -------
    n_bad : int
        Pixels non-finite in every channel.
    n_pix : int
        Pixels in the image.
    """
    data = nanmedian_stack(images, max_bytes, rows_per_band)
    header = fits.getheader(images[0])
    header['CRVAL3'] = float(np.nanmean([fits.getheader(im).get('CRVAL3', np.nan) for im in images]))
    header['HISTORY'] = f'Pseudo-MFS created from {len(images)} homogenized images'
    create_fits(data, header, out)
    return int(np.count_nonzero(~np.isfinite(data))), data.size


def make_pseudo_mfs_images(identifier, usable_images, resources, max_images, rows_per_band):
    """
    Make the pseudo-MFS image of each Stokes, the Stokes in parallel.

    Each is the median of the Stokes' usable homogenized channels; with more
    than `max_images` channels, `max_images` are taken evenly across the
    band. Half the memory is shared between the Stokes being made.

    Parameters
    ----------
    identifier : str
        Image group prefix; the outputs are
        ``<identifier>-MFS<stokes>-image.homogenized.fits``.
    usable_images : dict
        Usable homogenized channel images (list of str) per Stokes suffix
        ('-I', '-Q', '-U', '-V', or '' for untagged Stokes I).
    resources : dict
        ``cpus`` (int) and ``memory`` (int, bytes) available to the job.
    max_images : int
        Most channels in a median.
    rows_per_band : int or None
        Rows per median band; None sizes the bands to the memory.

    Returns
    -------
    dict
        Per Stokes label: ``n_chan`` (channels in the median; 0 if not made)
        and ``n_bad`` (pixels non-finite in every channel).
    """
    msg(f'No WSClean MFS for {os.path.basename(identifier)}: making pseudo-MFS images '
        '(per-pixel channel medians; take them with a grain of salt)')
    results, jobs = {}, {}
    for stoke, images in usable_images.items():
        label = stoke.lstrip('-') or 'I'
        if not images:
            msg(f'  Pseudo-MFS Stokes {label}: no usable channels, not made')
            results[label] = {'n_chan': 0, 'n_bad': 0}
            continue
        if len(images) > max_images:
            images = [images[i] for i in np.linspace(0, len(images) - 1, max_images, dtype=int)]
        jobs[label] = (images, f'{identifier}-MFS{stoke}-image.homogenized.fits')
    if not jobs:
        return results

    n_workers = max(1, min(resources['cpus'], len(jobs)))
    max_bytes = resources['memory'] // 2 // n_workers
    with ProcessPoolExecutor(max_workers=n_workers) as pool:
        futures = {pool.submit(write_pseudo_mfs, images, out, max_bytes, rows_per_band): label
                   for label, (images, out) in jobs.items()}
        for future in as_completed(futures):
            label = futures[future]
            images, out = jobs[label]
            try:
                n_bad, n_pix = future.result()
            except Exception as e:
                msg(f'  ERROR making the Stokes {label} pseudo-MFS: {e}')
                results[label] = {'n_chan': 0, 'n_bad': 0}
                continue
            results[label] = {'n_chan': len(images), 'n_bad': n_bad}
            msg(f'  Pseudo-MFS Stokes {label}: median of {len(images)} channel(s); {n_bad} pixel(s) '
                f'({100 * n_bad / n_pix:.2f}%) non-finite in every channel -> {os.path.basename(out)}')
    return results


# =============================================================================
# RUN SUMMARY AND MAIN
# =============================================================================

def print_run_summary(summaries):
    """
    Log the end-of-run report over every image group and Stokes parameter.

    The report gives the channels flagged or rejected for their beam, the
    usable homogenized channels per Stokes and why the rest were lost, the
    Stokes with fewer usable channels than the others, and the pseudo-MFS
    images made.

    Parameters
    ----------
    summaries : list of dict
        Output of homogenize_group() for each image group, or
        ``{'identifier', 'error'}`` for a group that failed.
    """
    ok = [s for s in summaries if 'error' not in s]
    bar = '=' * 90
    msg(bar)
    msg('HOMOGENIZATION RUN SUMMARY')
    msg(bar)
    msg(f'Image groups: {len(summaries)} ({len(summaries) - len(ok)} with errors)')
    for s in summaries:
        if 'error' in s:
            msg(f'  ERROR {os.path.basename(s["identifier"])}: {s["error"]}')
    if not ok:
        msg(bar)
        return

    tot = {k: sum(s[k] for s in ok) for k in ('n_psf', 'n_good', 'n_flagged', 'n_outlier', 'n_failed_psf')}
    msg(f'Channels: {tot["n_psf"]} found; {tot["n_good"]} good, {tot["n_flagged"]} flagged (no valid beam), '
        f'{tot["n_outlier"]} beam outlier(s); {tot["n_failed_psf"]} PSF(s) failed to process')

    # Per Stokes, summed over image groups. A cause names the inputs that were
    # already non-finite, or 'fftconvolve' if every input was finite
    stokes = list(dict.fromkeys(label for s in ok for label in s['stokes']))
    keys = ('usable',) + STATUSES
    msg(f'{"Stokes":<7}' + ''.join(f'{k:>9}' for k in keys) + '   non-finite cause (channels)')
    for label in stokes:
        per_group = [s['stokes'][label] for s in ok if label in s['stokes']]
        n = {k: sum(p[k] for p in per_group) for k in keys}
        causes = sum((Counter(p['causes']) for p in per_group), Counter())
        msg(f'{label:<7}' + ''.join(f'{n[k]:>9}' for k in keys) + '   '
            + (', '.join(f'{c} {k}' for c, k in sorted(causes.items())) or '-'))

    # Stokes with fewer usable channels than another Stokes of the same group
    short = {}
    for s in ok:
        usable = {label: p['usable'] for label, p in s['stokes'].items()}
        top = max(usable.values(), default=0)
        for label, k in usable.items():
            if k < top:
                short.setdefault(label, []).append(f'{os.path.basename(s["identifier"])} (-{top - k})')
    for label, groups in short.items():
        msg(f'WARNING: Stokes {label} has fewer usable channels than the other Stokes in {len(groups)} of '
            f'{len(ok)} image group(s) -- possibly Stokes-specific flagging or bad images: '
            + ', '.join(groups[:5]) + (f', ... (+{len(groups) - 5} more)' if len(groups) > 5 else ''))
    if not short:
        msg('Usable channel counts match across Stokes in every image group')

    pseudo = [s for s in ok if s['mfs'] != 'wsclean']
    if len(pseudo) < len(ok):
        msg(f'MFS: WSClean MFS images used for {len(ok) - len(pseudo)} image group(s)')
    for label in stokes:
        made = [s['mfs'][label] for s in pseudo if s['mfs'].get(label, {}).get('n_chan')]
        not_made = sum(label in s['mfs'] for s in pseudo) - len(made)
        if made:
            lo, hi = min(m['n_chan'] for m in made), max(m['n_chan'] for m in made)
            msg(f'Pseudo-MFS Stokes {label}: {len(made)} made from {lo if lo == hi else f"{lo}-{hi}"} '
                f'channel(s); {sum(bool(m["n_bad"]) for m in made)} with pixels non-finite in every channel'
                + (f'; {not_made} not made' if not_made else ''))
        elif not_made:
            msg(f'Pseudo-MFS Stokes {label}: none made in {not_made} image group(s) '
                '(no usable channels, or failed; see the log)')
    msg(bar)


def get_identifiers(prefix):
    """
    Image groups of a prefix, for the target beams and for homogenization.

    Time-resolved images (``<prefix>-t<N>-...``) form one group per
    interval, each with its own target beam, or one shared target beam over
    the whole prefix if ``cfg.WSC_HOMOGENIZETIME``. Otherwise the prefix is
    a single group.

    Parameters
    ----------
    prefix : str
        WSClean image prefix.

    Returns
    -------
    beam_ids : list of str
        Groups to compute target beams for.
    image_ids : list of str
        Groups to homogenize; with one beam group, every image group uses
        its beam, otherwise image group k uses beam group k.
    """
    intervals = sorted({im.split(f'{prefix}-t')[-1].split('-')[0] for im in glob.glob(f'{prefix}-t*')})
    if not intervals:
        msg('Standard mode: one image group')
        return [prefix], [prefix]
    groups = [f'{prefix}-t{s}' for s in intervals]
    if cfg.WSC_HOMOGENIZETIME:
        msg(f'Time-averaged mode: {len(groups)} intervals sharing one target beam')
        return [prefix], groups
    msg(f'Time-resolved mode: {len(groups)} intervals, one target beam each')
    return groups, groups


def main():
    """
    Homogenize every image group of the prefix given on the command line.

    A failure computing a target beam stops the run with exit status 1; a
    failure in one image group is logged and the other groups carry on.
    """
    parser = argparse.ArgumentParser(
        description='Convolve the channel images of a WSClean prefix to a common beam and make pseudo-MFS images.')
    parser.add_argument('prefix', help='WSClean image prefix (its -name)')
    parser.add_argument('max_images', nargs='?', type=int, default=1024,
                        help='most channels in a pseudo-MFS median; more are subsampled evenly (default 1024)')
    parser.add_argument('rows_per_band', nargs='?', type=int, default=None,
                        help='image rows per band in the pseudo-MFS median (default: sized to the memory)')
    parser.add_argument('sigma_threshold', nargs='?', type=float, default=3.0,
                        help='sigma for rejecting channel beam outliers (default 3)')
    args = parser.parse_args()

    memory, source = available_memory_bytes()
    resources = {'cpus': allocated_cpus(), 'memory': memory}
    msg(f'Resources: {resources["cpus"]} CPU(s), {memory / 1024 ** 3:.1f} GB memory ({source})')
    msg(f'Beam/kernel images: max({KERNEL_MIN_SIZE} px, {KERNEL_BMAJ_FACTOR:g} x target BMAJ), '
        f'rounded up to odd, set per target beam')

    try:
        beam_ids, image_ids = get_identifiers(args.prefix)
        psf_sets = {i: classify_psfs(i, args.sigma_threshold) for i in dict.fromkeys(beam_ids + image_ids)}
        beams = [target_beam(i, psf_sets[i]) for i in beam_ids]
    except Exception as e:
        msg(f'Fatal error computing the target beam(s): {e}')
        sys.exit(1)

    summaries = []
    for k, identifier in enumerate(image_ids):
        msg(f'--- Image group {k + 1}/{len(image_ids)}: {identifier} ---')
        try:
            beam = beams[0] if len(beams) == 1 else beams[k]
            summaries.append(homogenize_group(identifier, psf_sets[identifier], beam, resources,
                                              args.max_images, args.rows_per_band))
        except Exception as e:
            msg(f'Error homogenizing {identifier}: {e}')
            summaries.append({'identifier': identifier, 'error': str(e)})

    # A summary failure must not fail a run whose images are written
    try:
        print_run_summary(summaries)
    except Exception as e:
        msg(f'Warning: could not print the run summary: {e}')
    msg('Beam homogenization completed')


if __name__ == '__main__':
    main()
