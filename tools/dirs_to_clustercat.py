#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Convert a user text file of DD directions into the ClusterCat .npy format
# read by killMS (--NodesFile) and DDFacet (--Facets-CatNodes).
#
# Text file format, one direction per line:
#   RA DEC [name]
# RA/DEC in decimal degrees, or sexagesimal (RA hh:mm:ss.s or 12h34m56.7s,
# DEC +dd:mm:ss.s or -12d34m56.7s). Commas are treated as whitespace and
# anything after '#' is a comment.
#
# Usage:
#   python3 tools/dirs_to_clustercat.py <dirs.txt> <out.ClusterCat.npy>
#
# parse_directions() is pure Python so setups can validate the file without numpy.

import re
import sys


def _sexagesimal(value, is_ra):
    """Parse a sexagesimal string (':' or h/m/s, d/m/s separators) to degrees."""
    s = value.strip().lower()
    sign = -1.0 if s.startswith('-') else 1.0
    s = s.lstrip('+-')
    parts = [p for p in re.split(r'[:hdms°\'"]+', s) if p != '']
    if len(parts) == 0 or len(parts) > 3:
        raise ValueError(f'cannot parse {value!r}')
    vals = [float(p) for p in parts] + [0.0]*(3-len(parts))
    deg = vals[0] + vals[1]/60.0 + vals[2]/3600.0
    if is_ra:
        deg *= 15.0
    return sign*deg


def _coord(value, is_ra):
    if re.search(r'[:hdms]', value.lower()):
        return _sexagesimal(value, is_ra)
    return float(value)


def parse_directions(path):
    """Return a list of (name, ra_deg, dec_deg). Raises ValueError on a bad line."""
    dirs = []
    with open(path) as f:
        for lineno, line in enumerate(f, 1):
            line = line.split('#', 1)[0].replace(',', ' ').strip()
            if line == '':
                continue
            tokens = line.split()
            if len(tokens) < 2:
                raise ValueError(f'{path}:{lineno}: expected "RA DEC [name]", got {line!r}')
            try:
                ra = _coord(tokens[0], True)
                dec = _coord(tokens[1], False)
            except ValueError as e:
                raise ValueError(f'{path}:{lineno}: {e}')
            if not (0.0 <= ra < 360.0) or not (-90.0 <= dec <= 90.0):
                raise ValueError(f'{path}:{lineno}: RA/DEC out of range ({ra}, {dec})')
            name = ' '.join(tokens[2:]) if len(tokens) > 2 else f'Dir{len(dirs)}'
            dirs.append((name, ra, dec))
    if len(dirs) == 0:
        raise ValueError(f'{path}: no directions found')
    return dirs


def write_clustercat(dirs, outfile):
    """Write directions in the ClusterCat.py output format (ra/dec in radians).
    SumI is left at 0; killMS recomputes it from the sky model."""
    import numpy as np
    cat = np.zeros((len(dirs),), dtype=[('Name', '|S200'), ('ra', float), ('dec', float),
                                         ('SumI', float), ('Cluster', int)])
    cat = cat.view(np.recarray)
    for i, (name, ra, dec) in enumerate(dirs):
        cat.Name[i] = name.encode()[:200]
        cat.ra[i] = np.deg2rad(ra)
        cat.dec[i] = np.deg2rad(dec)
        cat.SumI[i] = 0.0
        cat.Cluster[i] = i
    np.save(outfile, cat)


def main():
    if len(sys.argv) != 3:
        sys.exit('Usage: python3 dirs_to_clustercat.py <dirs.txt> <out.ClusterCat.npy>')
    infile, outfile = sys.argv[1], sys.argv[2]
    dirs = parse_directions(infile)
    print(f'Read {len(dirs)} directions from {infile}', flush=True)
    for name, ra, dec in dirs:
        print(f'  {name:20s} RA {ra:11.6f} deg  DEC {dec:+11.6f} deg', flush=True)
    write_clustercat(dirs, outfile)
    print(f'Wrote {outfile}', flush=True)


if __name__ == '__main__':
    main()
