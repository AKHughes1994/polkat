#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Feed-frame recovery shared by the 3GC setups (setups/3GC_peel.py, setups/3GC_ddf.py).
#
# With CAL_1GC_APPLYPARANG = False, 2GC solves in the feed frame and only rotates
# CORRECTED_DATA into the sky frame at the end. A 3GC solve that must also run in
# the feed frame needs the 2GC-corrected data without that final rotation. This
# module works out how to rebuild it from DATA for a given MS:
#
#   'quartical'  re-apply the 2GC QuartiCal gains (load_from, no solve, no parang)
#   'casa'       re-apply the 2GC CASA caltables (applycal, parang=False)
#   'baked'      2GC fell back to a feed-frame solve + CASA parang
#                (tools/check_and_fix_parang_selfcal.py left <ms>_pre_parang.ms),
#                so DATA already holds the 2GC-corrected feed-frame data
#
# split_steps() builds the jobs that split the input MS into <target><suffix>.ms
# with the 2GC-corrected data in the frame the 3GC solve runs in, so each 3GC
# routine works on its own MS and never modifies the 2GC MS.
#
# Every function runs on the login node at setup time, so only the standard
# library and PyYAML are used.

import glob
import os.path as o
import sys
import yaml

from oxkat import generate_jobs as gen
from oxkat import config as cfg


def latest(paths):
    """Return the most recently modified path in a list, or None."""
    paths = [p for p in paths if o.exists(p)]
    if len(paths) == 0:
        return None
    return sorted(paths, key=o.getmtime)[-1]


def split_ms_name(myms, suffix):
    """Name of the MS split out for a 3GC routine: <target ms stem><suffix>.ms."""
    myms = myms.rstrip('/')
    return myms[:-len('.ms')]+suffix+'.ms' if myms.endswith('.ms') else myms+suffix+'.ms'


def ms_kind(ms):
    """'peel', 'stage2' or 'regular' from the MS name."""
    ms = ms.rstrip('/')
    if ms.endswith(cfg.CAL_3GC_PEEL_SUFFIX+'.ms'):
        return 'peel'
    if ms.endswith('_stage2.ms'):
        return 'stage2'
    return 'regular'


def find_qc_gains(filename_targetname, kind):
    """Latest 2GC QuartiCal gain directory matching the MS type."""
    GAINTABLES = cfg.GAINTABLES
    if kind == 'stage2':
        dirs = glob.glob(GAINTABLES+'/2GC_'+filename_targetname+'_*_stage2.qc')
    else:
        dirs = [d for d in glob.glob(GAINTABLES+'/2GC_'+filename_targetname+'_*.qc')
                if not d.rstrip('/').endswith('_stage2.qc')]
    return latest(dirs)


def find_casa_gains(ms):
    """Latest 2GC CASA caltable solved on this MS (see oxkat/2GC_casa_selfcal.py)."""
    tables = glob.glob(cfg.GAINTABLES+'/cal_'+o.basename(ms.rstrip('/'))+'_*_2GC')
    tab = latest(tables)
    return [tab] if tab is not None else []


def stage2_yaml_and_overrides():
    """Stage-2 YAML and adaptive freq_interval overrides, as used by extra/setup_2GC_twostage.py."""
    try:
        from extra import setup_2GC_twostage as ts
    except Exception as e:
        print(gen.col('WARNING')+f'Could not import extra/setup_2GC_twostage.py ({e}); using CAL_2GC_YAML_STAGE2 without overrides')
        return cfg.CAL_2GC_YAML_STAGE2, []
    stage2_yaml = cfg.CAL_2GC_YAML_STAGE2
    overrides = []
    if ts.ADAPTIVE_CHANNELS and not ts.USE_CASA:
        _, overrides, _, _ = ts.get_adaptive_freq_intervals(stage2_yaml, cfg.WSC_DMASK_CHANNELSOUT)
    return stage2_yaml, overrides


def qc_apply_args(qc_yaml, gain_dir, overrides, outdir, logdir):
    """QuartiCal extra args to re-apply loaded DI gains (no solve, no parang) from DATA into CORRECTED_DATA."""
    with open(qc_yaml) as f:
        qc = yaml.safe_load(f)
    all_terms = qc.get('solver', {}).get('terms', [])
    terms = [t for t in all_terms if not qc.get(t, {}).get('direction_dependent', False)]
    dd_terms = [t for t in all_terms if t not in terms]
    missing = [t for t in terms if not o.isdir(o.join(gain_dir, t))]
    if len(terms) == 0 or missing:
        return None, terms, dd_terms, missing

    args  = 'input_ms.data_column=DATA '
    args += 'input_ms.select_uv_range=[0,0] '
    args += 'input_model.recipe=MODEL_DATA '
    args += 'input_model.apply_p_jones=false '
    args += f'output.gain_directory={outdir} '
    args += f'output.log_directory={logdir} '
    args += 'output.products=[corrected_data] '
    args += 'output.columns=[CORRECTED_DATA] '
    args += 'output.subtract_directions=[] '
    args += 'output.flags=false '
    args += 'output.apply_p_jones_inv=false '
    args += 'output.overwrite=true '
    args += 'solver.terms=['+','.join(terms)+'] '
    args += 'solver.iter_recipe=['+','.join(['0']*len(terms))+'] '
    for t in terms:
        args += f'{t}.load_from={o.join(gain_dir, t)} '
    for t, _, new_fi in overrides:
        if t in terms:
            args += f'{t}.freq_interval={new_fi} '
    return args, terms, dd_terms, missing


def resolve(ms, filename_targetname, stamp, tag):
    """Work out how to rebuild feed-frame 2GC-corrected data for ms.

    Returns a dict with 'mode' ('baked', 'quartical', 'casa' or None),
    'error' (str or None), and the gains / QuartiCal arguments needed.
    tag names the QuartiCal output directories, e.g. '3GC_ddf_apply'."""
    ms = ms.rstrip('/')
    kind = ms_kind(ms)
    plan = {'mode': None, 'error': None, 'kind': kind, 'qc_dir': None, 'casa_tabs': [],
            'qc_yaml': None, 'qc_args': None, 'terms': [], 'dd_terms': [], 'overrides': []}

    if kind == 'peel':
        plan['error'] = f'{ms} is a peeled MS; its DATA is sky frame and cannot be returned to the feed frame'
        return plan

    pre_parang = ms.replace('.ms', '_pre_parang.ms')
    if o.isdir(pre_parang):
        plan['mode'] = 'baked'
        return plan

    mode_cfg = str(cfg.CAL_3GC_SELFCAL).lower()
    if mode_cfg not in ('auto', 'quartical', 'casa'):
        plan['error'] = f"CAL_3GC_SELFCAL must be 'auto', 'quartical' or 'casa', got '{cfg.CAL_3GC_SELFCAL}'"
        return plan

    override = str(cfg.CAL_3GC_SELFCAL_GAINS).strip()
    if override != '':
        if mode_cfg == 'auto':
            mode_cfg = 'quartical' if override.rstrip('/').endswith('.qc') else 'casa'
        if mode_cfg == 'quartical':
            qc_dir, casa_tabs = override, []
        else:
            qc_dir, casa_tabs = None, [t.strip() for t in override.split(',') if t.strip() != '']
    else:
        qc_dir = find_qc_gains(filename_targetname, kind)
        casa_tabs = find_casa_gains(ms)

    if mode_cfg == 'auto':
        if qc_dir and casa_tabs:
            mode = 'casa' if cfg.CAL_2GC_USE_CASA else 'quartical'
        elif qc_dir:
            mode = 'quartical'
        elif casa_tabs:
            mode = 'casa'
        else:
            mode = None
    else:
        mode = mode_cfg
    if mode == 'quartical' and not qc_dir:
        mode = None
    if mode == 'casa' and not casa_tabs:
        mode = None
    if mode is None:
        plan['error'] = (f'no 2GC QuartiCal gain directory or CASA caltable found for {ms}; '
                         'set CAL_3GC_SELFCAL and CAL_3GC_SELFCAL_GAINS in config.py')
        return plan

    plan['mode'] = mode
    plan['qc_dir'] = qc_dir
    plan['casa_tabs'] = casa_tabs

    if mode == 'quartical':
        if cfg.CAL_3GC_SELFCAL_YAML != '':
            qc_yaml, overrides = cfg.CAL_3GC_SELFCAL_YAML, []
        elif kind == 'stage2':
            qc_yaml, overrides = stage2_yaml_and_overrides()
        else:
            qc_yaml, overrides = cfg.CAL_2GC_YAML_STAGE1, []
        outdir = cfg.GAINTABLES+f'/{tag}_'+filename_targetname+f'_{stamp}.qc/'
        logdir = cfg.LOGS+f'/{tag}_'+filename_targetname+f'_{stamp}.qc/'
        qc_args, terms, dd_terms, missing = qc_apply_args(qc_yaml, qc_dir, overrides, outdir, logdir)
        plan.update(qc_yaml=qc_yaml, overrides=overrides, terms=terms, dd_terms=dd_terms)
        if qc_args is None:
            plan['mode'] = None
            plan['error'] = (f'{qc_dir} does not hold the DI terms {terms} from {o.basename(qc_yaml)} '
                             f'(missing {missing}); set CAL_3GC_SELFCAL_YAML and/or CAL_3GC_SELFCAL_GAINS in config.py')
            return plan
        plan['qc_args'] = qc_args

    return plan


def print_plan(plan):
    """Print what the feed-frame recovery will do."""
    if plan['mode'] == 'baked':
        print(gen.col('Self-calibration')+'2GC fell back to a feed-frame solve + CASA parang (<ms>_pre_parang.ms exists)')
        print(gen.col()+'DATA already holds the 2GC-corrected feed-frame data; no gains re-applied')
    elif plan['mode'] == 'quartical':
        print(gen.col('Self-calibration')+'QuartiCal')
        print(gen.col('2GC gains')+plan['qc_dir'])
        print(gen.col('Gain terms')+', '.join(plan['terms'])+f' (from {o.basename(plan["qc_yaml"])})')
        if plan['overrides']:
            print(gen.col('Freq intervals')+', '.join([f'{t}: {new}' for t, _, new in plan['overrides'] if t in plan['terms']]))
        if plan['dd_terms']:
            print(gen.col('WARNING')+f'DD terms {plan["dd_terms"]} are not re-applied; only DI terms are used')
    elif plan['mode'] == 'casa':
        print(gen.col('Self-calibration')+'CASA')
        for tab in plan['casa_tabs']:
            print(gen.col('2GC gains')+tab)


def apply_syscall(plan, ms, runner, containers, use_singularity):
    """Shell commands that write the feed-frame 2GC-corrected data into CORRECTED_DATA of ms, reading DATA.
    Only for the 'quartical' and 'casa' modes; with 'baked' DATA already holds that data.

    containers: dict with 'python3', 'casa' and 'quartical' container paths."""
    def pfx(name):
        return runner + containers[name] + ' ' if use_singularity else ''
    TOOLS = cfg.TOOLS
    if plan['mode'] == 'quartical':
        syscall  = pfx('python3') + f'python3 {TOOLS}/add_MS_column.py --colname MODEL_DATA,CORRECTED_DATA {ms}\n'
        syscall += pfx('quartical') + gen.generate_syscall_quartical(yaml = plan['qc_yaml'], myms = ms, extra_args = plan['qc_args'])
    elif plan['mode'] == 'casa':
        syscall  = pfx('casa') + gen.generate_syscall_casa(casascript=f'{TOOLS}/casa_apply_gains.py ms={ms} gaintables={",".join(plan["casa_tabs"])}')
    else:
        raise ValueError(f'apply_syscall needs a quartical or casa plan, got mode {plan["mode"]} ({plan["error"]})')
    return syscall


def copy_column_syscall(ms, fromcol, tocol, runner, containers, use_singularity):
    """Shell commands that copy fromcol to tocol of ms, creating tocol if needed."""
    pfx = runner + containers['python3'] + ' ' if use_singularity else ''
    TOOLS = cfg.TOOLS
    syscall = ''
    if tocol != 'DATA':
        syscall += pfx + f'python3 {TOOLS}/add_MS_column.py --colname {tocol} {ms}\n'
    syscall += pfx + f'python3 {TOOLS}/copy_MS_column.py --fromcol {fromcol} --tocol {tocol} {ms}'
    return syscall


def split_steps(input_ms, out_ms, filename_targetname, stamp, stage, id_stem, code,
                runner, containers, use_singularity, target_col = 'CORRECTED_DATA'):
    """Jobs that split input_ms into out_ms with the 2GC-corrected data in target_col.

    Feed frame (CAL_1GC_APPLYPARANG = False and input_ms is not peeled): DATA is split
    and the 2GC gains are re-applied without the parallactic rotation (see resolve), so
    target_col holds the 2GC-corrected feed-frame data. Otherwise CORRECTED_DATA is
    split as-is and target_col holds the 2GC-corrected sky-frame data.

    stage names the routine in messages and the QuartiCal output directories
    (e.g. '3GC_peel'); job ids are id_stem+'SPL'+code and id_stem+'FFR'+code.
    target_col is 'CORRECTED_DATA' or 'DATA'.

    Returns (steps, feed_frame, error). Each step is a dict with 'id', 'comment',
    'syscall', 'slurm_config' and 'pbs_config'; the caller sets 'step' and
    'dependency'. error is a string (and steps empty) when the 2GC gains to
    re-apply cannot be resolved."""
    input_ms = input_ms.rstrip('/')
    casa_pfx = runner + containers['casa'] + ' ' if use_singularity else ''
    TOOLS = cfg.TOOLS
    steps = []

    def split_call(datacolumn):
        return casa_pfx + gen.generate_syscall_casa(
            casascript = f'{TOOLS}/casa_split_corrected_ms.py {input_ms} {out_ms} datacolumn={datacolumn}')

    def copy_call(fromcol, tocol):
        return copy_column_syscall(out_ms, fromcol, tocol, runner, containers, use_singularity)

    def add_step(suffix, comment, syscall, heavy = False):
        steps.append({'id': id_stem+suffix+code,
                      'comment': comment,
                      'syscall': syscall,
                      'slurm_config': cfg.SLURM_WSCLEAN if heavy else cfg.SLURM_DEFAULTS,
                      'pbs_config': cfg.PBS_WSCLEAN if heavy else cfg.PBS_DEFAULTS})

    kind = ms_kind(input_ms)
    feed_frame = (not cfg.CAL_1GC_APPLYPARANG) and kind != 'peel'

    if not feed_frame:
        if cfg.CAL_1GC_APPLYPARANG:
            sky_frame_warning(stage, 'CAL_1GC_APPLYPARANG = True (2GC gains solved in the sky frame)')
        else:
            sky_frame_warning(stage, f'{input_ms} is a peeled MS (its peeled CORRECTED_DATA cannot be returned to the feed frame)')
        print(gen.col('Frame')+f'CORRECTED_DATA (sky frame) split as-is, into {target_col} of {out_ms}')
        syscall = split_call('corrected')
        if target_col != 'DATA':
            syscall += '\n' + copy_call('DATA', target_col)
        add_step('SPL', f'Split CORRECTED_DATA (sky frame) of {input_ms} into {target_col} of {out_ms}', syscall)
        return steps, feed_frame, None

    plan = resolve(input_ms, filename_targetname, stamp, f'{stage}_apply')
    if plan['error'] is not None:
        return [], feed_frame, plan['error']
    print_plan(plan)

    if plan['mode'] == 'baked':
        print(gen.col('Frame')+f'DATA (feed frame, 2GC gains already applied) split into {target_col} of {out_ms}')
        syscall = split_call('data')
        if target_col != 'DATA':
            syscall += '\n' + copy_call('DATA', target_col)
        add_step('SPL', f'Split DATA (feed frame, 2GC gains already applied) of {input_ms} into {target_col} of {out_ms}', syscall)
        return steps, feed_frame, None

    print(gen.col('Frame')+f'DATA (feed frame) split, 2GC gains re-applied without parang into {target_col} of {out_ms}')
    # QuartiCal reads the recipe's MODEL_DATA even when it only applies gains, and a
    # DATA-only split leaves that column empty, so for QuartiCal every column is split
    # (DATA, MODEL_DATA, CORRECTED_DATA); CASA applycal needs DATA only
    split_column = 'all' if plan['mode'] == 'quartical' else 'data'
    add_step('SPL', f'Split {"all columns" if split_column == "all" else "DATA"} (feed frame) of {input_ms} into {out_ms}',
             split_call(split_column))
    syscall = apply_syscall(plan, out_ms, runner, containers, use_singularity)
    if target_col != 'CORRECTED_DATA':
        syscall += '\n' + copy_call('CORRECTED_DATA', target_col)
    label = {'quartical': 'QuartiCal gains', 'casa': 'CASA caltables'}[plan['mode']]
    add_step('FFR', f'Re-apply 2GC {label} to {out_ms} without parang (feed-frame 2GC-corrected data in {target_col})',
             syscall, heavy = plan['mode'] == 'quartical')
    return steps, feed_frame, None


def sky_frame_warning(stage, reason):
    """Warn that a 3GC solve is running on sky-frame data."""
    print(gen.col('WARNING')+f'{reason}, so {stage} solves on sky-frame data.')
    print(gen.col()+'Direction-dependent amplitude or full-Jones terms do not commute with the')
    print(gen.col()+'parallactic rotation and will absorb a time-variable rotation of Q/U.')
    print(gen.col()+'Check the polarisation of known sources carefully.')
