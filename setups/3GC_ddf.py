#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# 3GC DDFacet/killMS setup (field-wide full-IQUV DD solutions).
#
#   1. Split <target>_ddfacet.ms in the feed frame (see below, and
#      split_steps in oxkat/feed_frame.py)
#   2. DDFacet IQUV masked clean, no DD solutions
#   3. Directions from CAL_3GC_DDF_DIRS, or PyBDSF (Stokes I) + ClusterCat
#   4. Optional (CAL_3GC_DDF_SCALAR_FIRST): killMS scalar, DDFacet IQUV with it
#   5. killMS full-Jones (KMS_POLMODE), final DDFacet IQUV with it
#
# Step 1 frame handling:
#
#   CAL_1GC_APPLYPARANG = False
#       DATA of the input MS is feed frame and the 2GC gains were solved in the
#       feed frame. Split DATA to _ddfacet.ms and re-apply the 2GC gains
#       (QuartiCal or CASA) with no parallactic angle correction, so
#       CORRECTED_DATA of _ddfacet.ms is the 2GC-corrected data in the feed
#       frame. DDFacet/killMS then apply the parallactic rotation (ApplyPJones).
#
#   CAL_1GC_APPLYPARANG = True, or the input is the peeled MS (_peel.ms)
#       The data and gains are sky frame and cannot be cleanly returned to the
#       feed frame. Split CORRECTED_DATA as-is (copied to CORRECTED_DATA of
#       _ddfacet.ms) and warn. DDFacet/killMS do not rotate.


import glob
import json
import os.path as o
import sys
import yaml
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))


from oxkat import generate_jobs as gen
from oxkat import config as cfg
from oxkat import feed_frame as ff


# ------------------------------------------------------------------------------
#
# Helpers
#
# ------------------------------------------------------------------------------


def has_wildcard(pattern):
    return any(c in pattern for c in '*?[')


def resolve_ms_pattern(pattern, myms):
    """Expand a (possibly wildcarded) MS path. Returns (ms, matches).
    ms is None when nothing matches or the match is ambiguous."""
    pattern = pattern.rstrip('/')
    if not has_wildcard(pattern):
        return (pattern if o.isdir(pattern) else None), [pattern]
    # Never pick up a previous 3GC_ddf output as the input
    matches = sorted([m.rstrip('/') for m in glob.glob(pattern)
                      if o.isdir(m) and not m.rstrip('/').endswith(cfg.CAL_3GC_DDF_SUFFIX+'.ms')])
    if len(matches) <= 1:
        return (matches[0] if matches else None), matches
    # Several matches: keep those belonging to this target, then apply the usual priority
    stem = o.basename(myms).replace('.ms', '')
    own = [m for m in matches if o.basename(m).startswith(stem)]
    pool = own if own else matches
    for suffix in (cfg.CAL_3GC_PEEL_SUFFIX+'.ms', '_stage2.ms'):
        hits = [m for m in pool if m.endswith(suffix)]
        if len(hits) == 1:
            return hits[0], matches
        if len(hits) > 1:
            return None, matches
    plain = [m for m in pool if m.endswith(stem+'.ms')]
    if len(plain) == 1:
        return plain[0], matches
    return (pool[0], matches) if len(pool) == 1 else (None, matches)


def select_input_ms(targetname, myms):
    """Return (input_ms, kind, override_pattern, matches).
    kind is 'peel', 'stage2' or 'regular'; override_pattern is '' when auto-selected."""
    override = cfg.CAL_3GC_DDF_MS
    if isinstance(override, dict):
        override = override.get(targetname, '')
    if override != '':
        ms, matches = resolve_ms_pattern(override, myms)
        return ms, None, override, matches

    candidates = [(ff.split_ms_name(myms, cfg.CAL_3GC_PEEL_SUFFIX), 'peel'),
                  (ff.split_ms_name(myms, '_stage2'), 'stage2'),
                  (myms, 'regular')]
    for ms, kind in candidates:
        if o.isdir(ms):
            return ms, kind, '', [ms]
    return None, None, '', []


def validate_dirs_file(path):
    """Parse a user directions file; exit the setup with a message if it is unusable."""
    try:
        from tools.dirs_to_clustercat import parse_directions
        return parse_directions(path)
    except ValueError as e:
        sys.exit(gen.col('CAL_3GC_DDF_DIRS')+f'cannot use {path}: {e}')


def resolve_dirs_file(targetname, filename_targetname, ntargets):
    """Return (path, note). path is None when ClusterCat should be used.
    Exits the setup when an explicit file is missing or a pattern is ambiguous."""
    spec = cfg.CAL_3GC_DDF_DIRS
    if isinstance(spec, dict):
        spec = spec.get(targetname, '')
    if spec == '':
        return None, 'CAL_3GC_DDF_DIRS not set'

    if not has_wildcard(spec):
        if not o.isfile(spec):
            sys.exit(gen.col('CAL_3GC_DDF_DIRS')+f'{spec} not found. Fix the path, or leave it blank to run PyBDSF + ClusterCat')
        return spec, 'CAL_3GC_DDF_DIRS'

    matches = sorted([m for m in glob.glob(spec) if o.isfile(m)])
    own = [m for m in matches if targetname in o.basename(m) or filename_targetname in o.basename(m)]
    if len(own) == 1:
        return own[0], f'CAL_3GC_DDF_DIRS = {spec}'
    if len(own) > 1:
        sys.exit(gen.col('CAL_3GC_DDF_DIRS')+f'{spec} matches several files for {targetname}: '+', '.join(own)+'. Narrow the pattern or use a dict {targetname: path}')
    if ntargets == 1 and len(matches) == 1:
        return matches[0], f'CAL_3GC_DDF_DIRS = {spec}'
    if ntargets == 1 and len(matches) > 1:
        sys.exit(gen.col('CAL_3GC_DDF_DIRS')+f'{spec} matches several files: '+', '.join(matches)+'. Narrow the pattern or use a dict {targetname: path}')
    return None, f'CAL_3GC_DDF_DIRS = {spec} has no match for {targetname}'


def with_cleanshm(prefix, call):
    """Run a DDFacet/killMS call, always clear /dev/shm afterwards, keep the exit status."""
    syscall  = prefix + call + '\n'
    syscall += 'RC=$?\n'
    syscall += prefix + 'CleanSHM.py\n'
    syscall += '[ $RC -eq 0 ] || exit $RC'
    return syscall


def main():

    USE_SINGULARITY = cfg.USE_SINGULARITY

    gen.preamble()
    print(gen.col()+'3GC (DDFacet/killMS, field-wide IQUV DD solutions) setup')
    gen.print_spacer()


    # ------------------------------------------------------------------------------
    #
    # Setup paths, required containers, infrastructure
    #
    # ------------------------------------------------------------------------------


    OXKAT = cfg.OXKAT
    TOOLS = cfg.TOOLS
    GAINTABLES = cfg.GAINTABLES
    LOGS = cfg.LOGS
    SCRIPTS = cfg.SCRIPTS

    gen.setup_dir(GAINTABLES)
    gen.setup_dir(cfg.IMAGES)
    gen.setup_dir(LOGS)
    gen.setup_dir(SCRIPTS)
    gen.close_dir_notes()


    INFRASTRUCTURE, CONTAINER_PATH = gen.set_infrastructure(sys.argv)
    if CONTAINER_PATH is not None:
        CONTAINER_RUNNER='singularity exec '
    else:
        CONTAINER_RUNNER=''


    PYTHON3_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.PYTHON3_PATTERN,USE_SINGULARITY)
    CASA_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.CASA_PATTERN,USE_SINGULARITY)
    QUARTICAL_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.QUARTICAL_PATTERN,USE_SINGULARITY)
    DDFACET_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.DDFACET_PATTERN,USE_SINGULARITY)
    KILLMS_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.KILLMS_PATTERN,USE_SINGULARITY)

    if cfg.DDF_POLMODE != 'I' and cfg.DDF_DECONVMODE.lower() != 'hogbom':
        sys.exit(gen.col('DDF_POLMODE')+f"{cfg.DDF_POLMODE} needs polarised CLEAN, which DDFacet only does with DDF_DECONVMODE = 'hogbom' (set to '{cfg.DDF_DECONVMODE}')")
    if cfg.DDF_MASK == 'auto' and cfg.DDF_DECONVMODE.lower() == 'hogbom':
        sys.exit(gen.col('DDF_MASK')+"DDFacet only automasks with SSD/HMP. Set DDF_MASK = '2gc', a FITS mask path, or '' for no mask")
    if cfg.KMS_POLMODE != 'Scalar' and cfg.DDF_POLMODE == 'I':
        print(gen.col('WARNING')+f'KMS_POLMODE = {cfg.KMS_POLMODE} with a Stokes I only DicoModel (DDF_POLMODE = I):')
        print(gen.col()+'the leakage terms will absorb real Q/U. Use DDF_POLMODE = IQUV for full-Jones solves.')

    # A scalar solve cannot use Q/U, so the model passes image Stokes I only
    model_polmode = 'I' if cfg.KMS_POLMODE == 'Scalar' else cfg.DDF_POLMODE

    ddf_ncpu = int(cfg.SLURM_HIGHMEM['CPUS'])
    stem = cfg.CAL_3GC_DDF_IMG_STEM

    containers = {'python3': PYTHON3_CONTAINER, 'casa': CASA_CONTAINER, 'quartical': QUARTICAL_CONTAINER}


    # Get target information from project json

    with open('project_info.json') as f:
        project_info = json.load(f)

    target_ids = project_info['target_ids']
    target_names = project_info['target_names']
    target_ms = project_info['target_ms']

    if isinstance(cfg.CAL_3GC_DDF_DIRS, str) and cfg.CAL_3GC_DDF_DIRS != '' and not has_wildcard(cfg.CAL_3GC_DDF_DIRS):
        if not o.isfile(cfg.CAL_3GC_DDF_DIRS):
            sys.exit(gen.col('CAL_3GC_DDF_DIRS')+f'{cfg.CAL_3GC_DDF_DIRS} not found. Fix the path, or leave it blank to run PyBDSF + ClusterCat')

    if isinstance(cfg.CAL_3GC_DDF_MS, str) and cfg.CAL_3GC_DDF_MS != '' and not has_wildcard(cfg.CAL_3GC_DDF_MS) and len(target_ids) > 1:
        sys.exit(gen.col('CAL_3GC_DDF_MS')+'is a single MS but there are multiple targets; use a wildcard or a dict {targetname: msname}')


    # ------------------------------------------------------------------------------
    #
    # 3GC DDFacet recipe definition
    #
    # ------------------------------------------------------------------------------


    target_steps = []
    codes = []
    ii = 1
    stamp = gen.timenow()

    for tt in range(0,len(target_ids)):

        targetname = target_names[tt]
        myms = target_ms[tt]

        gen.print_spacer()
        print(gen.col('Target')+targetname)

        if targetname not in project_info['working_names']:
            print(gen.col('MS')+'not in working_names, skipping')
            continue

        input_ms, kind, override_pattern, matches = select_input_ms(targetname, myms)
        if override_pattern != '':
            if input_ms is None:
                if len(matches) > 1:
                    print(gen.col('Input MS')+f'CAL_3GC_DDF_MS = {override_pattern} is ambiguous for {targetname}, matches:')
                    for m in matches:
                        print(gen.col()+'  '+m)
                    print(gen.col()+'Narrow the pattern or use a dict {targetname: msname}, skipping')
                else:
                    print(gen.col('Input MS')+f'CAL_3GC_DDF_MS = {override_pattern} matches no MS, skipping')
                continue
            kind = ff.ms_kind(input_ms)
            if has_wildcard(override_pattern):
                print(gen.col('Input MS')+input_ms+f' (CAL_3GC_DDF_MS = {override_pattern}, {kind})')
                if len(matches) > 1:
                    print(gen.col()+'Pattern also matched '+', '.join([m for m in matches if m != input_ms]))
            else:
                print(gen.col('Input MS')+input_ms+f' (CAL_3GC_DDF_MS, {kind})')
        elif input_ms is None:
            print(gen.col('Input MS')+f'none of {ff.split_ms_name(myms, cfg.CAL_3GC_PEEL_SUFFIX)}, {ff.split_ms_name(myms, "_stage2")}, {myms} found, skipping')
            print(gen.col()+'Set CAL_3GC_DDF_MS in config.py to specify the input MS')
            continue
        else:
            print(gen.col('Input MS')+input_ms+f' (auto-selected, {kind})')
            print(gen.col()+'If this is not the correct MS, set CAL_3GC_DDF_MS in config.py')

        ddf_ms = ff.split_ms_name(myms, cfg.CAL_3GC_DDF_SUFFIX)
        print(gen.col('DDFacet MS')+ddf_ms)
        if cfg.CAL_3GC_DDF_SCALAR_FIRST:
            print(gen.col('DD rounds')+'killMS scalar, then full-Jones (CAL_3GC_DDF_SCALAR_FIRST = True)')
        else:
            print(gen.col('DD rounds')+'killMS full-Jones only (CAL_3GC_DDF_SCALAR_FIRST = False)')

        # Clean mask: an input FITS mask is cut to the DDFacet grid before the first pass
        mask_in = (cfg.WSC_MASK or cfg.IMAGES+f'/img_{myms}_datablind-MFS-image.mask.fits') if cfg.DDF_MASK == '2gc' else cfg.DDF_MASK
        if mask_in in ('', 'auto'):
            ddf_mask = mask_in
            print(gen.col('DDF mask')+('none' if mask_in == '' else 'DDFacet automask'))
        elif not o.isfile(mask_in):
            print(gen.col('DDF mask')+f'{mask_in} not found (DDF_MASK = {cfg.DDF_MASK}), skipping')
            continue
        else:
            ddf_mask = cfg.IMAGES+f'/img_{ddf_ms}_{cfg.CAL_3GC_DDF_IMG_STEM}.mask.fits'
            print(gen.col('DDF mask')+f'{mask_in}, cut to the DDFacet grid as {ddf_mask}')

        filename_targetname = gen.scrub_target_name(targetname)
        code = gen.get_target_code(targetname)
        if code in codes:
            code += '_'+str(ii)
            ii += 1
        codes.append(code)
        print(gen.col('Code')+code)

        kill_file = SCRIPTS+'/kill_3GC_ddf_jobs_'+filename_targetname+'.sh'
        steps = []
        n = 0


        # --------------------------------------------------------------------------
        # Step 1: split to _ddfacet.ms in the feed frame
        # --------------------------------------------------------------------------

        if o.isdir(ddf_ms):
            print(gen.col('WARNING')+ddf_ms+' already exists; split and feed-frame recovery are skipped')
            print(gen.col()+'Remove it to rebuild from '+input_ms)

        else:

            split, _, error = ff.split_steps(input_ms, ddf_ms, filename_targetname, stamp, '3GC_ddf', 'DD', code,
                                             CONTAINER_RUNNER, containers, USE_SINGULARITY,
                                             target_col = 'CORRECTED_DATA')
            if error is not None:
                print(gen.col('2GC gains')+error+', skipping')
                continue
            if kind == 'peel':
                print(gen.col()+'Set CAL_3GC_DDF_MS to the _stage2 or regular MS to stay in the feed frame.')
            for step in split:
                step['step'] = n
                step['dependency'] = n - 1 if n > 0 else None
                steps.append(step)
                n += 1


        # --------------------------------------------------------------------------
        # Directions: user file (converted to ClusterCat format) or PyBDSF + ClusterCat
        # --------------------------------------------------------------------------

        dirs_file, dirs_note = resolve_dirs_file(targetname, filename_targetname, len(target_ids))
        if dirs_file is not None:
            dirs = validate_dirs_file(dirs_file)
            nodes_file = cfg.IMAGES+f'/img_{ddf_ms}_user.{len(dirs)}.dirs.ClusterCat.npy'
            print(gen.col('Directions')+f'{dirs_file} ({len(dirs)} directions, {dirs_note})')
            print(gen.col('Nodes file')+nodes_file)

            step = {}
            step['step'] = n
            step['comment'] = f'Convert user directions {dirs_file} to ClusterCat format for {targetname}'
            step['dependency'] = n - 1 if n > 0 else None
            step['id'] = 'DDDIR'+code
            step['slurm_config'] = cfg.SLURM_DEFAULTS
            step['pbs_config'] = cfg.PBS_DEFAULTS
            syscall = CONTAINER_RUNNER + PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += f'python3 {TOOLS}/dirs_to_clustercat.py {dirs_file} {nodes_file}'
            step['syscall'] = syscall
            steps.append(step)
            n += 1
        else:
            nodes_file = None  # set by the ClusterCat step after the first DDFacet pass
            print(gen.col('Directions')+f'PyBDSF + ClusterCat, CLUSTERCAT_NDIR = {cfg.CLUSTERCAT_NDIR} ({dirs_note})')


        # --------------------------------------------------------------------------
        # Frame of _ddfacet.ms CORRECTED_DATA: feed frame when the 2GC gains were
        # re-applied without parang, so DDFacet/killMS apply the parallactic rotation
        # --------------------------------------------------------------------------

        feed_frame = (not cfg.CAL_1GC_APPLYPARANG) and kind != 'peel'
        if o.isdir(ddf_ms):
            print(gen.col('Frame')+('assumed feed frame' if feed_frame else 'assumed sky frame')+' for the existing '+ddf_ms+' (from CAL_1GC_APPLYPARANG and input MS type)')
        if feed_frame:
            print(gen.col('Parang')+f'applied by DDFacet/killMS (ApplyPJones, FeedAngle = {cfg.DDF_FEEDANGLE} deg'+(', UNITY beam)' if cfg.DDF_BEAM == '' else ', FITS beam)'))
        else:
            print(gen.col('Parang')+'not applied by DDFacet/killMS (data already sky frame)')
            if cfg.DDF_BEAM != '':
                print(gen.col('WARNING')+'A FITS beam on sky-frame data is applied in the feed basis; off-axis Q/U will be approximate')

        ddf_common = dict(ncpu = ddf_ncpu, applypjones = feed_frame, mask = ddf_mask)
        kms_common = dict(ncpu = ddf_ncpu, applypjones = feed_frame, debugpdb = 0, dobar = 0)
        ddf_pfx = CONTAINER_RUNNER + DDFACET_CONTAINER+' ' if USE_SINGULARITY else ''
        kms_pfx = CONTAINER_RUNNER + KILLMS_CONTAINER+' ' if USE_SINGULARITY else ''

        img_di = cfg.IMAGES+f'/img_{ddf_ms}_{stem}di'
        img_sc = cfg.IMAGES+f'/img_{ddf_ms}_{stem}sc'
        img_fj = cfg.IMAGES+f'/img_{ddf_ms}_{stem}fj'
        sols_sc = f'{stem}_scalar'
        sols_fj = f'{stem}_fulljones'


        # --------------------------------------------------------------------------
        # Step 2: DDFacet, direction-independent IQUV masked deconvolution
        # --------------------------------------------------------------------------

        step = {}
        step['step'] = n
        step['comment'] = f'DDFacet {model_polmode} masked deconvolution of CORRECTED_DATA of {ddf_ms} (no DD solutions)'
        step['dependency'] = n - 1 if n > 0 else None
        step['id'] = 'DDCMA'+code
        step['slurm_config'] = cfg.SLURM_HIGHMEM
        step['pbs_config'] = cfg.PBS_WSCLEAN
        mask_call = ''
        if ddf_mask not in ('', 'auto'):
            mask_call = ddf_pfx + f'python-ddfkms {TOOLS}/ddf_mask.py {mask_in} {ddf_mask} {cfg.DDF_NPIX} {cfg.DDF_CELL} || exit 1\n'
        step['syscall'] = mask_call + with_cleanshm(ddf_pfx, gen.generate_syscall_ddfacet(mspattern = ddf_ms,
                    imgname = img_di,
                    polmode = model_polmode,
                    nband = cfg.DDF_NBAND_MODEL,
                    ndegridband = cfg.DDF_NBAND_MODEL,
                    outputcubes = '',
                    sparsification = cfg.DDF_FIRST_SPARSIFICATION,
                    **ddf_common))
        steps.append(step)
        n += 1


        # --------------------------------------------------------------------------
        # Step 3: directions from PyBDSF + ClusterCat (skipped with a user file)
        # --------------------------------------------------------------------------

        if nodes_file is None:

            img_di_I = img_di+'.app.restored.I.fits'
            pybdsf_call, pybdsf_catalogue = gen.generate_syscall_pybdsf(img_di_I, python = 'python-ddfkms')
            ccat_call, nodes_file = gen.generate_syscall_clustercat(pybdsf_catalogue)

            step = {}
            step['step'] = n
            step['comment'] = f'Stokes I plane of the DI restored image, PyBDSF source finding, ClusterCat into {cfg.CLUSTERCAT_NDIR} directions'
            step['dependency'] = n - 1
            step['id'] = 'DDCAT'+code
            step['slurm_config'] = cfg.SLURM_DEFAULTS
            step['pbs_config'] = cfg.PBS_DEFAULTS
            syscall  = ddf_pfx + f'python-ddfkms {TOOLS}/fits_stokes_plane.py {img_di}.app.restored.fits {img_di_I} stokes=I\n'
            syscall += ddf_pfx + pybdsf_call + '\n'
            syscall += ddf_pfx + ccat_call
            step['syscall'] = syscall
            steps.append(step)
            n += 1
            print(gen.col('Nodes file')+nodes_file)


        # --------------------------------------------------------------------------
        # Step 4 (optional): scalar killMS round and DDFacet with those solutions
        # --------------------------------------------------------------------------

        model_img = img_di
        if cfg.CAL_3GC_DDF_SCALAR_FIRST:

            step = {}
            step['step'] = n
            step['comment'] = f'killMS scalar DD solve against {o.basename(img_di)}.DicoModel'
            step['dependency'] = n - 1
            step['id'] = 'DDKSC'+code
            step['slurm_config'] = cfg.SLURM_HIGHMEM
            step['pbs_config'] = cfg.PBS_WSCLEAN
            step['syscall'] = with_cleanshm(kms_pfx, gen.generate_syscall_killms(myms = ddf_ms,
                        baseimg = img_di,
                        dicomodel = img_di+'.DicoModel',
                        outsols = sols_sc,
                        nodesfile = nodes_file,
                        polmode = 'Scalar',
                        dt = cfg.CAL_3GC_DDF_SCALAR_DT,
                        nchansols = cfg.CAL_3GC_DDF_SCALAR_NCHANSOLS,
                        **kms_common))
            steps.append(step)
            n += 1

            step = {}
            step['step'] = n
            step['comment'] = f'DDFacet {model_polmode} deconvolution of {ddf_ms} applying the scalar killMS solutions'
            step['dependency'] = n - 1
            step['id'] = 'DDISC'+code
            step['slurm_config'] = cfg.SLURM_HIGHMEM
            step['pbs_config'] = cfg.PBS_WSCLEAN
            step['syscall'] = with_cleanshm(ddf_pfx, gen.generate_syscall_ddfacet(mspattern = ddf_ms,
                        imgname = img_sc,
                        polmode = model_polmode,
                        nband = cfg.DDF_NBAND_MODEL,
                        ndegridband = cfg.DDF_NBAND_MODEL,
                        initdicomodel = img_di+'.DicoModel',
                        ddsols = sols_sc,
                        catnodes = nodes_file,
                        outputcubes = '',
                        **ddf_common))
            steps.append(step)
            n += 1
            model_img = img_sc


        # --------------------------------------------------------------------------
        # Step 5: full-Jones killMS solve and final DDFacet IQUV image
        # --------------------------------------------------------------------------

        step = {}
        step['step'] = n
        step['comment'] = f'killMS {cfg.KMS_POLMODE} DD solve against {o.basename(model_img)}.DicoModel'
        step['dependency'] = n - 1
        step['id'] = 'DDKFJ'+code
        step['slurm_config'] = cfg.SLURM_HIGHMEM
        step['pbs_config'] = cfg.PBS_WSCLEAN
        step['syscall'] = with_cleanshm(kms_pfx, gen.generate_syscall_killms(myms = ddf_ms,
                    baseimg = model_img,
                    dicomodel = model_img+'.DicoModel',
                    outsols = sols_fj,
                    nodesfile = nodes_file,
                    polmode = cfg.KMS_POLMODE,
                    dt = cfg.CAL_3GC_DDF_FULL_DT,
                    nchansols = cfg.CAL_3GC_DDF_FULL_NCHANSOLS,
                    **kms_common))
        steps.append(step)
        n += 1

        step = {}
        step['step'] = n
        step['comment'] = f'Final DDFacet {cfg.DDF_POLMODE} deconvolution of {ddf_ms} applying the {cfg.KMS_POLMODE} killMS solutions'
        step['dependency'] = n - 1
        step['id'] = 'DDIFJ'+code
        step['slurm_config'] = cfg.SLURM_HIGHMEM
        step['pbs_config'] = cfg.PBS_WSCLEAN
        step['syscall'] = with_cleanshm(ddf_pfx, gen.generate_syscall_ddfacet(mspattern = ddf_ms,
                    imgname = img_fj,
                    initdicomodel = model_img+'.DicoModel' if (cfg.DDF_NBAND_MODEL, model_polmode) == (cfg.DDF_NBAND, cfg.DDF_POLMODE) else '',
                    ddsols = sols_fj,
                    catnodes = nodes_file,
                    **ddf_common))
        steps.append(step)
        n += 1

        print(gen.col('DDF model')+f'{model_polmode}, {cfg.DDF_NBAND_MODEL} bands (model passes; killMS {cfg.KMS_POLMODE})')
        print(gen.col('DDF final')+f'{cfg.DDF_POLMODE}, {cfg.DDF_NBAND} bands')
        kms_bands = [cfg.CAL_3GC_DDF_FULL_NCHANSOLS] + ([cfg.CAL_3GC_DDF_SCALAR_NCHANSOLS] if cfg.CAL_3GC_DDF_SCALAR_FIRST else [])
        print(gen.col('killMS bands')+f'{kms_bands[0]} (model predicted and gains solved per band)')
        if any(b != cfg.DDF_NBAND_MODEL for b in kms_bands):
            print(gen.col('WARNING')+f'killMS NChanSols {kms_bands} differs from DDF_NBAND_MODEL {cfg.DDF_NBAND_MODEL}: '
                  'killMS predicts the model at NChanSols frequencies, not at the bands DDFacet imaged')
        if (cfg.DDF_NBAND_MODEL, model_polmode) != (cfg.DDF_NBAND, cfg.DDF_POLMODE):
            print(gen.col('NOTE')+'model and final passes differ in bands or Stokes, so the final pass cleans from scratch')
        print(gen.col('Final image')+img_fj)


        # Record the final-pass products for extra/setup_subtract_image.py (SUB_MODEL = 'ddf')
        sidecar = ddf_ms+'.3GC_ddf.json'
        with open(sidecar, 'w') as fj:
            json.dump({'ddf_ms': ddf_ms, 'img_fj': img_fj, 'sols_fj': sols_fj, 'nodes_file': nodes_file,
                       'feed_frame': feed_frame, 'nband': cfg.DDF_NBAND, 'stamp': stamp}, fj, indent=2)
        print(gen.col('Products file')+sidecar)


        if steps:
            target_steps.append((steps,kill_file,targetname))


    # ------------------------------------------------------------------------------
    #
    # Write the run file and kill file based on the recipe
    #
    # ------------------------------------------------------------------------------


    submit_file = 'submit_3GC_ddf_jobs.sh'

    f = open(submit_file,'w')
    f.write('#!/usr/bin/env bash\n')
    f.write('export SINGULARITY_BINDPATH='+cfg.BINDPATH+'\n')

    for content in target_steps:
        steps = content[0]
        kill_file = content[1]
        targetname = content[2]
        id_list = []

        f.write('\n#---------------------------------------\n')
        f.write('# '+targetname)
        f.write('\n#---------------------------------------\n')

        for step in steps:

            step_id = step['id']
            id_list.append(step_id)
            if step['dependency'] is not None:
                dependency = steps[step['dependency']]['id']
            else:
                dependency = None
            syscall = step['syscall']
            slurm_config = step.get('slurm_config', cfg.SLURM_DEFAULTS)
            pbs_config = step.get('pbs_config', cfg.PBS_DEFAULTS)
            comment = step['comment']

            run_command = gen.job_handler(syscall = syscall,
                            jobname = step_id,
                            infrastructure = INFRASTRUCTURE,
                            dependency = dependency,
                            slurm_config = slurm_config,
                            pbs_config = pbs_config)

            f.write('\n# '+comment+'\n')
            f.write(run_command)

        if INFRASTRUCTURE != 'node':
            f.write('\n# Generate kill script for '+targetname+'\n')
        if INFRASTRUCTURE == 'idia' or INFRASTRUCTURE == 'hippo':
            kill = 'echo "scancel "$'+'" "$'.join(id_list)+' > '+kill_file+'\n'
            f.write(kill)
        elif INFRASTRUCTURE == 'chpc':
            kill = 'echo "qdel "$'+'" "$'.join(id_list)+' > '+kill_file+'\n'
            f.write(kill)

    f.close()

    gen.make_executable(submit_file)

    gen.print_spacer()
    print(gen.col('Run file')+submit_file)
    gen.print_spacer()


if __name__ == "__main__":


    main()
