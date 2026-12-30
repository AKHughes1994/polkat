#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Visibility spectra of a source region.
#
# Adds SUB_DATA (data minus the full VS_MODEL sky model, predicted afresh) and
# SRC_MODEL_DATA (the model inside VS_REGION) to the target MS, then phase-rotates SUB_DATA + SRC_MODEL_DATA
# to VS_TARGET_RA, VS_TARGET_DEC and coherently averages it (natural weighting) into
# channel and time bins, with the noise from random off-source positions.
# The binning is written out so another band or sub-array can be matched to it.
#
# Usage:
#   python3 extra/setup_vis_spectra.py idia
#   ./submit_vis_spectra_jobs.sh


import glob
import json
import os.path as o
import re
import sys
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))

from oxkat import generate_jobs as gen
from oxkat import config as cfg


# =============================================================================
# SETTINGS
# =============================================================================

# Source and model
VS_TARGET_NAME     = ''             # target (project_info target_names) the position and region belong to; '' = the only working target
VS_MODEL          = 'pcalmask'     # model subtracted from the data: 'pcalmask' (2GC) or 'peel' (3GC_peel)
VS_TARGET_RA       = ''             # target position the visibilities are phase-rotated to (hh:mm:ss), e.g. '15:47:08.263154'
VS_TARGET_DEC      = ''             # (dd:mm:ss), e.g. '-47:40:09.936242'
VS_REGION          = ''             # CASA sky circle around the source; model outside it is zeroed, e.g. 'circle[[15:47:08.263154, -47.40.09.936242], 4arcsec]'
VS_DATA_COLUMN     = 'CORRECTED_DATA'   # calibrated, sky-frame visibilities
VS_SUB_COLUMN      = 'SUB_DATA'         # new column: VS_DATA_COLUMN minus the full VS_MODEL model (MODEL_DATA is not used: after 2GC it holds an earlier model)
VS_SRC_COLUMN      = 'SRC_MODEL_DATA'   # new column: the model inside VS_REGION
VS_OVERWRITE_COLUMNS = False            # True: remake both columns even if they are already complete with these settings

# Baseline cuts
VS_MIN_UV_M        = 1500.0         # shortest baseline used (m)
VS_MAX_UV_M        = None           # longest baseline used (m); None = no limit
VS_MAX_UV_LAMBDA   = None           # longest baseline used (wavelengths), applied channel by channel; None = no limit

# Channel bins
VS_CHAN_MODE       = 'lambda2'      # 'lambda2' = equal widths in lambda^2 (even sampling for RM synthesis), 'freq' = equal widths in frequency,
                                    # 'frac' = equal fractional width, 'nchan' = fixed native channels per bin; bin edges snap to native channel boundaries,
                                    # and the bins span the first to the last unflagged channel
VS_NBINS           = None           # bins across the band ('lambda2' and 'freq'); None = the most bins that each still hold a native channel
                                    # ('lambda2': bin width = one native channel at the bottom of the band, the widest in lambda^2; 'freq': native)
VS_FRAC_WIDTH      = 0.01           # fractional width of every bin ('frac'), in the space set by VS_FRAC_SPACE
VS_FRAC_SPACE      = 'lambda2'      # 'lambda2' = width is d(lambda^2)/lambda^2, 'freq' = width is dnu/nu (same bins at twice the value)
VS_CHAN_BLOCK      = 16             # native channels per bin ('nchan'); leftover channels at the top of the band are dropped

# Time bins
VS_INTBIN          = None           # integrations per time bin within each scan; None = one bin over the whole observation (as the MFS image)
VS_INTEND          = True           # True: drop each scan's last bin if it is incomplete (as SNAP_INTEND)

# Noise from random off-source positions
VS_N_RANDOM        = 50             # number of random positions
VS_RANDOM_R_ARCSEC = (30.0, 200.0)  # annulus around the target they are drawn from (arcsec)
VS_EXCLUDE_ARCSEC  = 15.0           # minimum distance from any clean component (arcsec)
VS_RANDOM_SEED     = 1              # fixes the positions between runs

# Matching and outputs
VS_BINNING_IN      = ''             # binning file from another run to match (time windows, and channels or the channel scheme); '' = make our own
VS_ROW_CHUNK       = 10000          # rows held in memory at once
VS_OUT_DIR         = 'RESULTS/VIS_SPECTRA'           # every output goes here (created if needed)
VS_SETTINGS_SUFFIX = '.vis_spectra.json'             # per-target settings file written next to the MS, read by the tools
VS_SUBMIT_FILE     = 'submit_vis_spectra_jobs.sh'    # job script written by this setup


# =============================================================================
# CHECKS
# =============================================================================

def check_settings():
    """Problems with the settings above, found before any target is looked at."""
    problems = []
    if not re.fullmatch(r'\d{1,2}:\d{1,2}:\d{1,2}(\.\d*)?', VS_TARGET_RA):
        problems.append(f"VS_TARGET_RA must be hh:mm:ss, got '{VS_TARGET_RA}'")
    if not re.fullmatch(r'[+-]?\d{1,2}:\d{1,2}:\d{1,2}(\.\d*)?', VS_TARGET_DEC):
        problems.append(f"VS_TARGET_DEC must be dd:mm:ss, got '{VS_TARGET_DEC}'")
    if not VS_REGION.startswith('circle[['):
        problems.append(f"VS_REGION must be a CASA circle, got '{VS_REGION}'")
    if VS_MODEL not in ('pcalmask', 'peel'):
        problems.append(f"VS_MODEL must be 'pcalmask' or 'peel', got '{VS_MODEL}'")
    if VS_CHAN_MODE not in ('lambda2', 'freq', 'frac', 'nchan'):
        problems.append(f"VS_CHAN_MODE must be 'lambda2', 'freq', 'frac' or 'nchan', got '{VS_CHAN_MODE}'")
    if VS_FRAC_SPACE not in ('lambda2', 'freq'):
        problems.append(f"VS_FRAC_SPACE must be 'lambda2' or 'freq', got '{VS_FRAC_SPACE}'")
    for name in ('VS_NBINS', 'VS_INTBIN', 'VS_CHAN_BLOCK'):
        value = globals()[name]
        if not (value is None and name != 'VS_CHAN_BLOCK') and not (isinstance(value, int) and value >= 1):
            problems.append(f'{name} must be a positive integer' + (' or None' if name != 'VS_CHAN_BLOCK' else '') + f', got {value!r}')
    if not VS_FRAC_WIDTH > 0:
        problems.append(f'VS_FRAC_WIDTH must be positive, got {VS_FRAC_WIDTH}')
    if VS_MAX_UV_M is not None and VS_MAX_UV_M <= VS_MIN_UV_M:
        problems.append(f'VS_MAX_UV_M ({VS_MAX_UV_M}) must be longer than VS_MIN_UV_M ({VS_MIN_UV_M})')
    if VS_MAX_UV_LAMBDA is not None and VS_MAX_UV_LAMBDA <= 0:
        problems.append(f'VS_MAX_UV_LAMBDA must be positive, got {VS_MAX_UV_LAMBDA}')
    if not 0 <= VS_RANDOM_R_ARCSEC[0] < VS_RANDOM_R_ARCSEC[1]:
        problems.append(f'VS_RANDOM_R_ARCSEC must be (inner, outer) with inner < outer, got {VS_RANDOM_R_ARCSEC}')
    if VS_BINNING_IN and not o.isfile(VS_BINNING_IN):
        problems.append(f'VS_BINNING_IN {VS_BINNING_IN} not found')
    return problems


def pick_target(project_info):
    """Name and MS of VS_TARGET_NAME, or of the only working target when it is ''."""
    working = [(name, ms) for name, ms in zip(project_info['target_names'], project_info['target_ms'])
               if name in project_info['working_names']]
    matches = [t for t in working if t[0] == VS_TARGET_NAME] if VS_TARGET_NAME else working
    if len(matches) != 1:
        sys.exit(gen.col('VS_TARGET_NAME')+f"'{VS_TARGET_NAME}' matches {len(matches)} working target(s); "
                 f"set it to one of {[t[0] for t in working]}")
    return matches[0]


def target_inputs(myms):
    """Data MS and model image prefix for VS_MODEL, and the reason the target can't be used (None if it can)."""
    stage2_ms = myms.replace('.ms', '_stage2.ms')
    data_ms = myms.replace('.ms', cfg.CAL_3GC_PEEL_SUFFIX+'.ms') if VS_MODEL == 'peel' else stage2_ms if o.isdir(stage2_ms) else myms
    model_prefix = cfg.IMAGES+f'/img_{myms}_{VS_MODEL}'
    if not o.isdir(data_ms):
        return data_ms, model_prefix, f'{data_ms} not found' + ('; run setups/3GC_peel.py first' if VS_MODEL == 'peel' else '')
    if not glob.glob(model_prefix+'-*model.fits'):
        return data_ms, model_prefix, f'no model images {model_prefix}-*model.fits'
    return data_ms, model_prefix, None


# =============================================================================
# SETTINGS FILE
# =============================================================================

def write_settings(path, targetname, data_ms, model_prefix, predict_call):
    """Write every VS_ setting, plus this target's MS, model, predict call and output folder, to the settings file the tools read."""
    settings = {k: v for k, v in globals().items() if k.startswith('VS_')}
    settings.update(target=targetname, ms=data_ms, model_prefix=model_prefix, predict_call=predict_call,
                    out_dir=f'{VS_OUT_DIR}/{gen.scrub_target_name(targetname)}')
    with open(path, 'w') as f:
        json.dump(settings, f, indent=1)


# =============================================================================
# MAIN
# =============================================================================

def main():
    """Check the settings and the target's inputs, build the jobs and write the target's settings file."""
    gen.preamble()
    print(gen.col()+'Visibility spectra setup')
    gen.print_spacer()

    problems = check_settings()
    if problems:
        sys.exit('\n'.join(gen.col('ERROR')+p for p in problems))

    gen.setup_dir(cfg.LOGS)
    gen.setup_dir(cfg.SCRIPTS)
    gen.close_dir_notes()

    INFRASTRUCTURE, CONTAINER_PATH = gen.set_infrastructure(sys.argv)
    CONTAINER_RUNNER = 'singularity exec ' if CONTAINER_PATH is not None else ''
    WSCLEAN_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.WSCLEAN_PATTERN,cfg.USE_SINGULARITY)
    PYTHON3_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.PYTHON3_PATTERN,cfg.USE_SINGULARITY)
    wsc_pfx = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if cfg.USE_SINGULARITY else ''   # job A runs python and wsclean, so it needs both in this container
    py_pfx = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if cfg.USE_SINGULARITY else ''

    cuts = f'>= {VS_MIN_UV_M:g} m' + (f', <= {VS_MAX_UV_M:g} m' if VS_MAX_UV_M else '') \
           + (f', <= {VS_MAX_UV_LAMBDA:g} lambda per channel' if VS_MAX_UV_LAMBDA else '')
    chans = {'lambda2': f'equal d(lambda^2), {VS_NBINS or "most possible"} bins',
             'freq': f'equal dnu, {VS_NBINS or "native"} bins',
             'frac': f'equal fractional width {VS_FRAC_WIDTH:g} in {VS_FRAC_SPACE}',
             'nchan': f'{VS_CHAN_BLOCK} native channels per bin'}[VS_CHAN_MODE]
    times = 'one bin, no split' if VS_INTBIN is None else \
            f'{VS_INTBIN} integrations per bin within each scan' + (', incomplete last bin dropped' if VS_INTEND else '')
    print(gen.col('Target position')+f'{VS_TARGET_RA} {VS_TARGET_DEC}')
    print(gen.col('Region')+VS_REGION)
    print(gen.col('Model')+VS_MODEL)
    print(gen.col('Baselines')+cuts)
    print(gen.col('Channels')+chans)
    print(gen.col('Time')+times)
    print(gen.col('Binning')+(f'matched to {VS_BINNING_IN}' if VS_BINNING_IN else 'own, written to the output folder'))

    with open('project_info.json') as f:
        project_info = json.load(f)

    targetname, myms = pick_target(project_info)
    gen.print_spacer()
    print(gen.col('Target')+targetname)
    data_ms, model_prefix, reason = target_inputs(myms)
    if reason:
        sys.exit(gen.col('Target')+f'{targetname}: {reason}')
    code = gen.get_target_code(targetname)
    settings_file = data_ms + VS_SETTINGS_SUFFIX
    steps = []
    print(gen.col('Data MS')+data_ms)
    print(gen.col('Model images')+model_prefix+'-*model.fits')
    print(gen.col('Code')+code)

    # --------------------------------------------------------------------------
    # Job A: SUB_DATA and SRC_MODEL_DATA
    # --------------------------------------------------------------------------

    step = {}
    step['step'] = len(steps)
    step['comment'] = f'Add {VS_SUB_COLUMN} ({VS_DATA_COLUMN} minus the {VS_MODEL} model) and {VS_SRC_COLUMN} (the model inside VS_REGION) to {data_ms}'
    step['dependency'] = None
    step['id'] = 'VSCOL'+code
    step['slurm_config'] = cfg.SLURM_WSCLEAN
    step['pbs_config'] = cfg.PBS_WSCLEAN
    absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
    # predict template, filled in by the tool: {column} to write, {name} model prefix, {nchan} model channels
    predict_call = gen.generate_syscall_predict(msname = data_ms,
                    imgname = '{name}',
                    pol = 'IQUV',
                    chanout = '{nchan}',
                    absmem = absmem).replace('-predict ', '-predict -model-column {column} ', 1)
    step['syscall'] = wsc_pfx + f'python3 {cfg.TOOLS}/make_sub_src_columns.py {settings_file}'
    steps.append(step)

    # --------------------------------------------------------------------------
    # Job B: coherent averaging into channel and time bins
    # --------------------------------------------------------------------------

    step = {}
    step['step'] = len(steps)
    step['comment'] = f'Coherently average {VS_SUB_COLUMN} + {VS_SRC_COLUMN} at {VS_TARGET_RA} {VS_TARGET_DEC} into channel and time bins'
    step['dependency'] = len(steps) - 1
    step['id'] = 'VSSPC'+code
    step['slurm_config'] = cfg.SLURM_WSCLEAN   # reads full-resolution row chunks of every column it needs
    step['pbs_config'] = cfg.PBS_WSCLEAN
    step['syscall'] = py_pfx + f'python3 {cfg.TOOLS}/vis_spectra.py {settings_file}'
    steps.append(step)

    write_settings(settings_file, targetname, data_ms, model_prefix, predict_call)
    print(gen.col('Settings file')+settings_file)

    # --------------------------------------------------------------------------
    # Run file and kill file
    # --------------------------------------------------------------------------

    kill_file = cfg.SCRIPTS+'/kill_vis_spectra_jobs_'+gen.scrub_target_name(targetname)+'.sh'
    with open(VS_SUBMIT_FILE, 'w') as f:
        f.write('#!/usr/bin/env bash\n')
        f.write('export SINGULARITY_BINDPATH='+cfg.BINDPATH+'\n')
        f.write('\n#---------------------------------------\n')
        f.write('# '+targetname)
        f.write('\n#---------------------------------------\n')
        for step in steps:
            run_command = gen.job_handler(syscall = step['syscall'],
                            jobname = step['id'],
                            infrastructure = INFRASTRUCTURE,
                            dependency = gen.dependency_ids(steps, step['dependency']),
                            slurm_config = step['slurm_config'],
                            pbs_config = step['pbs_config'])
            f.write('\n# '+step['comment']+'\n')
            f.write(run_command)
        ids = [step['id'] for step in steps]
        if INFRASTRUCTURE in ('idia', 'hippo'):
            f.write('\n# Generate kill script for '+targetname+'\n')
            f.write('echo "scancel "$'+'" "$'.join(ids)+' > '+kill_file+'\n')
        elif INFRASTRUCTURE == 'chpc':
            f.write('\n# Generate kill script for '+targetname+'\n')
            f.write('echo "qdel "$'+'" "$'.join(ids)+' > '+kill_file+'\n')
    gen.make_executable(VS_SUBMIT_FILE)

    gen.print_spacer()
    print(gen.col('Run file')+VS_SUBMIT_FILE)
    gen.print_spacer()


if __name__ == "__main__":

    main()
