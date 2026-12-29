#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk


import json
import os.path as o
import subprocess
import sys
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))


from oxkat import generate_jobs as gen
from oxkat import config as cfg


def drop_phase_axes(plot):
    """
    Remove the phase y-axes from a shadems plot specification.

    Each y-axis is paired with the x-axis in the same position, so a dropped
    phase axis takes its x-axis with it. Returns None if the specification is
    left with nothing to plot.
    """
    xpart, ypart = plot.split('--yaxis')
    xaxes = xpart.replace('--xaxis', '').strip().split(',')
    yaxes = ypart.strip().split(',')

    kept = [(x, y) for x, y in zip(xaxes, yaxes) if ':phase:' not in y]
    if not kept:
        return None

    return ('--xaxis '+','.join(x for x, y in kept)
            +' --yaxis '+','.join(y for x, y in kept))


def main():


    VISPLOTS = cfg.VISPLOTS
    gen.setup_dir(VISPLOTS)


    with open('project_info.json') as f:
        project_info = json.load(f)


    myms = project_info['working_ms']
    bpcal = project_info['primary_name']
    pcals = project_info['secondary_names']
    targets = project_info['target_names']
    pacal = project_info['polang_name']

    # If PRE_FIELDS selected a subset of fields when the working MS was built,
    # working_names is the authoritative list of what actually survived --
    # cross-check bpcal/pacal/secondaries/targets against it rather than
    # assuming they're all still present.
    if cfg.PRE_FIELDS != '':
        working_names = project_info.get('working_names', [])
        if bpcal not in working_names:
            print(f'WARNING: primary calibrator "{bpcal}" not in working_names -- skipping')
            bpcal = None
        if pacal != '' and pacal not in working_names:
            print(f'WARNING: pol-angle calibrator "{pacal}" not in working_names -- skipping')
            pacal = ''
        dropped_pcals = [p for p in pcals if p not in working_names]
        if dropped_pcals:
            print(f'NOTE: secondary field(s) not in working_names -- skipping: {dropped_pcals}')
        pcals = [p for p in pcals if p in working_names]
        dropped_targets = [t for t in targets if t not in working_names]
        if dropped_targets:
            print(f'NOTE: target field(s) not in working_names -- skipping: {dropped_targets}')
        targets = [t for t in targets if t in working_names]

    fields = []
    if bpcal:
        fields.append(bpcal)
    if pacal != '':
        fields.append(pacal)
    for pcal in pcals:
        fields.append(pcal)
    for target in targets:
        fields.append(target)

    plots = ['--xaxis CORRECTED_DATA:real:XX,CORRECTED_DATA:real:YY --yaxis CORRECTED_DATA:imag:XX,CORRECTED_DATA:imag:YY',
             '--xaxis CORRECTED_DATA:real:XY,CORRECTED_DATA:real:YX --yaxis CORRECTED_DATA:imag:XY,CORRECTED_DATA:imag:YX',
        '--xaxis FREQ,FREQ,FREQ,FREQ --yaxis CORRECTED_DATA:amp:XX,CORRECTED_DATA:amp:YY,CORRECTED_DATA:phase:XX,CORRECTED_DATA:phase:YY',
        '--xaxis TIME,TIME,TIME,TIME --yaxis CORRECTED_DATA:amp:XX,CORRECTED_DATA:amp:YY,CORRECTED_DATA:phase:XX,CORRECTED_DATA:phase:YY',
        '--xaxis TIME,TIME,TIME,TIME --yaxis CORRECTED_DATA:amp:YX,CORRECTED_DATA:amp:XY,CORRECTED_DATA:phase:YX,CORRECTED_DATA:phase:XY',
        '--xaxis BASELINE,BASELINE,BASELINE,BASELINE --yaxis CORRECTED_DATA:amp:XX,CORRECTED_DATA:amp:YY,CORRECTED_DATA:phase:XX,CORRECTED_DATA:phase:YY',
        '--xaxis FREQ,FREQ --yaxis CORRECTED_DATA:amp:YX,CORRECTED_DATA:amp:XY',
        '--xaxis BASELINE,BASELINE,BASELINE,BASELINE --yaxis CORRECTED_DATA:amp:YX,CORRECTED_DATA:amp:XY,CORRECTED_DATA:phase:YX,CORRECTED_DATA:phase:XY',
        '--xaxis uv,uv,uv,uv --yaxis CORRECTED_DATA:amp:XX,CORRECTED_DATA:amp:YY,CORRECTED_DATA:phase:XX,CORRECTED_DATA:phase:YY',
        '--xaxis uv,uv,uv,uv --yaxis CORRECTED_DATA:amp:YX,CORRECTED_DATA:amp:XY,CORRECTED_DATA:phase:YX,CORRECTED_DATA:phase:XY']

    # Targets are plotted without phase, so their plot list drops every phase
    # y-axis along with the x-axis it was paired with.
    target_plots = [p for p in (drop_phase_axes(plot) for plot in plots) if p is not None]

    colour_by = ['--colour-by ANTENNA1 --cnum 64']

#    shadems_base = 'shadems --profile --dir '+VISPLOTS+' '
    shadems_base = 'shadems --dir '+VISPLOTS+' '

    for field in fields:
        field_plots = target_plots if field in targets else plots
        for plot in field_plots:
            for col in colour_by:
                syscall = shadems_base+' '+plot+' '+col+' --field '+str(field)+' '+myms
                subprocess.run([syscall],shell=True)


if __name__ == "__main__":
    main()
