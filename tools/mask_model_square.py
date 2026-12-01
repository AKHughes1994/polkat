#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Copy wsclean model images with the central square zeroed, so that predicting
# them gives only the outer field. NaNs (blanked sub-bands) are set to zero.
# The input images are not modified. MFS model images are skipped, since
# wsclean -predict uses the per-channel models.
#
# Usage:
#   python3 tools/mask_model_square.py <in_prefix> <out_prefix> <npix>
#
# Every <in_prefix>-*model.fits (except -MFS-) is written as the same name with
# <in_prefix> replaced by <out_prefix>.

import glob
import sys
import numpy as np
from astropy.io import fits


def main():
    if len(sys.argv) != 4:
        sys.exit('Usage: python3 mask_model_square.py <in_prefix> <out_prefix> <npix>')
    in_prefix, out_prefix, npix = sys.argv[1], sys.argv[2], int(sys.argv[3])

    files = sorted(f for f in glob.glob(in_prefix+'-*model.fits') if '-MFS-' not in f)
    if not files:
        sys.exit(f'No model images found matching {in_prefix}-*model.fits')

    half = npix//2
    for f in files:
        out = out_prefix + f[len(in_prefix):]
        with fits.open(f) as hdul:
            data = np.nan_to_num(hdul[0].data.astype(np.float32), nan=0.0)
            ny, nx = data.shape[-2], data.shape[-1]
            if npix >= min(nx, ny):
                sys.exit(f'{f}: central square ({npix} px) is not smaller than the image ({nx} x {ny})')
            cy, cx = ny//2, nx//2
            data[..., cy-half:cy+half, cx-half:cx+half] = 0.0
            fits.writeto(out, data, hdul[0].header, overwrite=True)
        print(f'{f} -> {out} (central {npix} px zeroed)', flush=True)
    print(f'Wrote {len(files)} masked model image(s) with prefix {out_prefix}', flush=True)


if __name__ == '__main__':
    main()
