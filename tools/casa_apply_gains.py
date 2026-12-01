# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Re-apply existing CASA self-calibration tables to an MS without any
# parallactic angle correction, writing CORRECTED_DATA in the feed frame.
# Used by setups/3GC_ddf.py to rebuild feed-frame corrected data from DATA.
#
# Usage:
#   casa -c tools/casa_apply_gains.py ms=<myms> gaintables=<tab1>[,<tab2>,...] [field=0] [interp=linear]

import os
import sys


def main():

    myms = ''
    gaintables = []
    field = '0'
    interp = 'linear'

    for item in sys.argv[1:]:
        if '=' not in item:
            continue
        key, val = item.split('=', 1)
        if key == 'ms':
            myms = val.rstrip('/')
        elif key == 'gaintables':
            gaintables = [g.rstrip('/') for g in val.split(',') if g.strip() != '']
        elif key == 'field':
            field = val
        elif key == 'interp':
            interp = val

    if myms == '' or not os.path.isdir(myms):
        sys.exit(f'MS not found: {myms}')
    if len(gaintables) == 0:
        sys.exit('No gaintables given (gaintables=<tab1>,<tab2>,...)')
    for gt in gaintables:
        if not os.path.isdir(gt):
            sys.exit(f'Gaintable not found: {gt}')

    print('Re-applying 2GC gains in the feed frame (parang=False)', flush=True)
    print('  MS:         '+myms, flush=True)
    for gt in gaintables:
        print('  Gaintable:  '+gt, flush=True)
    print('  Field:      '+field, flush=True)
    print('  Interp:     '+interp, flush=True)

    # Solutions were derived on field 0 of the source MS; the split MS keeps field 0
    applycal(vis=myms,
        gaintable=gaintables,
        field=field,
        gainfield=[field]*len(gaintables),
        interp=[interp]*len(gaintables),
        parang=False,
        flagbackup=False)

    flagmanager(vis=myms,
                mode='save',
                versionname='post-3GC-ddf-feedframe-applycal')

    print('Done: CORRECTED_DATA in '+myms+' is feed frame', flush=True)


if __name__ == '__main__':
    main()
