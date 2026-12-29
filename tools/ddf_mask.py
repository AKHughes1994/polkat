#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Cut (or zero-pad) a FITS clean mask about its phase centre onto the DDFacet
# image grid, for --Mask-External. DDFacet lays the mask pixel-for-pixel on its
# image without reading the WCS, so the mask needs DDFacet's rounded image size
# and the same cell. Used by setups/3GC_ddf.py to reuse the 2GC breizorro mask.
#
# Usage (in the DDFacet container):
#   python-ddfkms tools/ddf_mask.py <in.mask.fits> <out.mask.fits> <npix> <cell_arcsec>


# ==============================================================================
# IMPORTS
# ==============================================================================

import sys
import numpy as np
from astropy.io import fits
from DDFacet.ToolsDir.ModToolBox import EstimateNpix


# ==============================================================================
# SETTINGS
# ==============================================================================

CELL_TOLERANCE = 1e-3  # allowed fractional difference between the mask and DDFacet cell sizes


# ==============================================================================
# MASK
# ==============================================================================

def fit_mask(plane, cy, cx, npix):
    """Place a 2D mask on an npix x npix grid, its centre pixel (cy, cx) on the grid centre."""
    out = np.zeros((npix, npix), dtype=np.float32)
    y0, x0 = cy - npix//2, cx - npix//2              # input pixel that lands on output pixel (0, 0)
    ny, nx = plane.shape
    ys, ye = max(0, -y0), min(npix, ny - y0)         # overlap of the two grids (zero-pad outside)
    xs, xe = max(0, -x0), min(npix, nx - x0)
    out[ys:ye, xs:xe] = plane[ys+y0:ye+y0, xs+x0:xe+x0]
    return out


# ==============================================================================
# MAIN
# ==============================================================================

def main():
    """Cut the mask to the DDFacet grid and write it as a 4D FITS file."""
    if len(sys.argv) != 5:
        sys.exit('Usage: python-ddfkms ddf_mask.py <in.mask.fits> <out.mask.fits> <npix> <cell_arcsec>')
    infile, outfile, cell = sys.argv[1], sys.argv[2], float(sys.argv[4])
    npix = int(EstimateNpix(float(sys.argv[3]), Padding=1)[0])  # DDFacet's rounded image size

    with fits.open(infile) as hdul:
        hdr = hdul[0].header.copy()
        data = hdul[0].data

    mask_cell = abs(hdr['CDELT2'])*3600.0
    if abs(mask_cell - cell) > CELL_TOLERANCE*cell:
        sys.exit(f'{infile}: cell {mask_cell:.4f} arcsec does not match DDF_CELL {cell:.4f} arcsec')

    plane = (data.reshape(-1, hdr['NAXIS2'], hdr['NAXIS1']) > 0).any(axis=0)  # union of any channel/Stokes planes
    cy, cx = int(round(hdr['CRPIX2'])) - 1, int(round(hdr['CRPIX1'])) - 1     # phase centre pixel (0-based)
    out = fit_mask(plane, cy, cx, npix)
    if not out.any():
        sys.exit(f'{infile}: no masked pixels inside the {npix} px DDFacet image')

    hdr['CRPIX1'] = hdr['CRPIX2'] = npix//2 + 1      # phase centre on DDFacet's centre pixel
    for key in ('BSCALE', 'BZERO'):
        hdr.remove(key, ignore_missing=True)         # mask is written as plain 0/1 floats
    fits.PrimaryHDU(out[np.newaxis, np.newaxis], hdr).writeto(outfile, overwrite=True)  # NAXIS keywords follow the data
    print(f'Wrote {outfile}: {npix} px, {int(out.sum())} masked pixels, from {infile} ({plane.shape[1]} px)', flush=True)


if __name__ == '__main__':
    main()
