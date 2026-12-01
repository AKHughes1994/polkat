#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Write a single Stokes plane of a (multi-Stokes) FITS image, keeping the
# Stokes axis with length 1 so the WCS stays valid. Used by setups/3GC_ddf.py
# to give PyBDSF the Stokes I plane of a DDFacet IQUV restored image.
#
# Usage:
#   python3 tools/fits_stokes_plane.py <in.fits> <out.fits> [stokes=I]

import sys
from astropy.io import fits

STOKES_CODES = {'I': 1, 'Q': 2, 'U': 3, 'V': 4}


def main():
    if len(sys.argv) < 3:
        sys.exit('Usage: python3 fits_stokes_plane.py <in.fits> <out.fits> [stokes=I]')
    infile, outfile = sys.argv[1], sys.argv[2]
    stokes = 'I'
    for arg in sys.argv[3:]:
        if arg.startswith('stokes='):
            stokes = arg.split('=', 1)[1].upper()
    if stokes not in STOKES_CODES:
        sys.exit(f'stokes must be one of {list(STOKES_CODES)}, got {stokes}')

    with fits.open(infile) as hdul:
        hdr = hdul[0].header.copy()
        data = hdul[0].data

        # Locate the Stokes axis (FITS axes are 1-based and reversed in numpy)
        naxis = hdr['NAXIS']
        stokes_ax = None
        for ax in range(1, naxis+1):
            if hdr.get(f'CTYPE{ax}', '').strip().upper() == 'STOKES':
                stokes_ax = ax
                break

        if stokes_ax is None or hdr[f'NAXIS{stokes_ax}'] == 1:
            print(f'{infile}: no multi-plane Stokes axis, copying as-is', flush=True)
            fits.writeto(outfile, data, hdr, overwrite=True)
            return

        crval = hdr.get(f'CRVAL{stokes_ax}', 1.0)
        cdelt = hdr.get(f'CDELT{stokes_ax}', 1.0)
        crpix = hdr.get(f'CRPIX{stokes_ax}', 1.0)
        nst = hdr[f'NAXIS{stokes_ax}']
        codes = [int(round(crval + (k + 1 - crpix)*cdelt)) for k in range(nst)]
        want = STOKES_CODES[stokes]
        if want not in codes:
            sys.exit(f'{infile}: Stokes {stokes} not present (codes {codes})')
        k = codes.index(want)

        np_axis = naxis - stokes_ax
        sl = [slice(None)]*data.ndim
        sl[np_axis] = slice(k, k+1)
        plane = data[tuple(sl)]

        hdr[f'NAXIS{stokes_ax}'] = 1
        hdr[f'CRVAL{stokes_ax}'] = float(want)
        hdr[f'CRPIX{stokes_ax}'] = 1.0
        hdr[f'CDELT{stokes_ax}'] = 1.0
        fits.writeto(outfile, plane, hdr, overwrite=True)
        print(f'Wrote Stokes {stokes} plane of {infile} to {outfile}', flush=True)


if __name__ == '__main__':
    main()
