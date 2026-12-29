#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk
"""
Write the snapshot interval jobs of one target (cluster runs).

Run by the IPSNA job of setups/SNAP.py, after `SNAP_intervals.py <ms> plan` has written
the scan plan. Each wsclean call (scan x channel chunk x QU/IV pass) is its own job, all
starting together; the interval rename waits for all of them, then the static model
restoration, rough MFS and polarisation images follow in turn. IPSNA then runs the
submit file written here.

Usage: python3 setups/SNAP_INTERVALS.py <infrastructure> <snapshot MS>
"""

import json
import os.path as o
import sys
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))

from oxkat import generate_jobs as gen
from oxkat import config as cfg


# =============================================================================
# SETTINGS
# =============================================================================

USE_SINGULARITY = cfg.USE_SINGULARITY


# =============================================================================
# JOBS
# =============================================================================

def add_step(steps, stepid, comment, syscall, dependency, slurm_config = cfg.SLURM_DEFAULTS, pbs_config = cfg.PBS_DEFAULTS):
    """Append one job to steps and return its index."""
    steps.append({'step': len(steps), 'id': stepid, 'comment': comment, 'syscall': syscall,
                  'dependency': dependency, 'slurm_config': slurm_config, 'pbs_config': pbs_config})
    return len(steps) - 1


def interval_steps(setup, plan, wsc_pfx, py_pfx):
    """Jobs for one snapshot MS: the per-scan imaging, then rename, restore, rough MFS and pol images."""
    myms, code = setup['target_ms'], setup['code']
    steps, imaging = [], []

    # One job per wsclean call of each scan still to image, all starting at once
    for scan in plan['scans']:
        step = {'comment': f'Snapshot imaging of scan {scan["scan"]} of {myms}', 'dependency': None,
                'id': f'S{scan["scan"]:04d}{code}', 'syscall': '',
                'slurm_config': cfg.SLURM_WSCLEAN, 'pbs_config': cfg.PBS_WSCLEAN}
        imcall = gen.generate_syscall_snap_interval(myms, scan['prefix'], scan['int0'], scan['int1'],
                                                    scan['nint'], plan['mask'], polnames = True)
        dep = gen.add_wsclean_steps(steps, step, imcall, wsc_pfx, True)
        imaging += dep if isinstance(dep, list) else [dep]

    # Merge each scan's passes and chunks, check every scan, rename to the global t-labels
    dep = add_step(steps, 'IRSNA'+code, f'Merge, check and rename the snapshot intervals of {myms}',
                   wsc_pfx + f'python3 {cfg.OXKAT}/SNAP_intervals.py {myms} rename', imaging or None)

    dep = add_step(steps, 'RESNA'+code, f'Performing static model restoration for {setup["targetname"]}',
                   py_pfx + f'python3 {cfg.OXKAT}/SNAP_restore.py {setup["model_image_prefix"]} {myms}', dep,
                   cfg.SLURM_WSCLEAN, cfg.PBS_WSCLEAN)

    if cfg.SNAP_CHANNELSOUT > cfg.WSC_MAX_CHANNELS:
        dep = add_step(steps, 'MFSNA'+code, f'Making a (really rough) MFS image for {setup["targetname"]}',
                       py_pfx + f'python3 {cfg.TOOLS}/make_rough_mfs.py {cfg.INTERVALS}/img_{myms}_restored', dep,
                       cfg.SLURM_WSCLEAN, cfg.PBS_WSCLEAN)

    if cfg.SNAP_POL:
        add_step(steps, 'PISNA'+code, f'Make Polarization Intensity Images for {setup["targetname"]}',
                 py_pfx + f'python3 {cfg.TOOLS}/make_pol_images.py {cfg.INTERVALS} {setup["targetname"]} {setup["only_Plin"]}', dep)
    return steps


# =============================================================================
# SUBMIT AND KILL FILES
# =============================================================================

def write_submit(steps, setup, infrastructure):
    """Write the submit file for the interval jobs, which also writes their kill file."""
    with open(setup['submit_file'], 'w') as f:
        f.write('#!/usr/bin/env bash\n')
        f.write('export SINGULARITY_BINDPATH='+cfg.BINDPATH+'\n')
        for step in steps:
            f.write('\n# '+step['comment']+'\n')
            f.write(gen.job_handler(syscall = step['syscall'],
                                    jobname = step['id'],
                                    infrastructure = infrastructure,
                                    dependency = gen.dependency_ids(steps, step['dependency']),
                                    slurm_config = step['slurm_config'],
                                    pbs_config = step['pbs_config']))
        cancel = 'qdel' if infrastructure == 'chpc' else 'scancel'
        f.write(f'\n# Generate kill script for {setup["targetname"]}\n')
        f.write(f'echo "{cancel} $' + ' $'.join(step['id'] for step in steps) + f'" > {setup["kill_file"]}\n')
    gen.make_executable(setup['submit_file'])


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Write the interval jobs of the snapshot MS on the command line from its setup and scan plan."""
    if len(sys.argv) != 3:
        sys.exit('Usage: python3 setups/SNAP_INTERVALS.py <infrastructure> <snapshot MS>')
    gen.preamble()
    infrastructure, container_path = gen.set_infrastructure(sys.argv[:2])
    myms = sys.argv[2]

    with open(cfg.INTERVALS+f'/snap_setup_{myms}.json') as f:   # written by setups/SNAP.py
        setup = json.load(f)
    with open(cfg.INTERVALS+f'/snap_plan_{myms}.json') as f:    # written by SNAP_intervals.py plan
        plan = json.load(f)

    runner = 'singularity exec ' if container_path is not None else ''
    wsc_pfx = runner + gen.get_container(container_path, cfg.WSCLEAN_PATTERN, USE_SINGULARITY) + ' ' if USE_SINGULARITY else ''
    py_pfx  = runner + gen.get_container(container_path, cfg.PYTHON3_PATTERN, USE_SINGULARITY) + ' ' if USE_SINGULARITY else ''

    steps = interval_steps(setup, plan, wsc_pfx, py_pfx)
    write_submit(steps, setup, infrastructure)
    print(gen.col('Scans to image')+str(len(plan['scans'])))
    print(gen.col('Jobs')+str(len(steps)))
    print(gen.col('Run file')+setup['submit_file'])


if __name__ == '__main__':
    main()
