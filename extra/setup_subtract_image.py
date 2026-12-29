#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

# Outer-field subtraction and central high-channelisation imaging.
#
# Subtracts a model of everything outside a central SUB_NPIX square from the
# visibilities into a new MS <target>_sub_<model>.ms, images the centre with
# wsclean at SUB_CHANNELSOUT channels (SUB_MAX_CHANNELS per call), homogenises
# and primary-beam corrects as 2GC does, and makes the linear polarisation image.
#
# SUB_MODEL
#   'pcalmask'  2GC wsclean model; data = 2GC CORRECTED_DATA (sky frame)
#   'peel'      3GC_peel wsclean model; data = peeled CORRECTED_DATA (sky frame)
#   'ddf'       3GC_ddf DDFacet model with the full-Jones DD solutions;
#               data = _ddfacet.ms CORRECTED_DATA (feed or sky frame, as 3GC_ddf)
#
# Usage:
#   python3 extra/setup_subtract_image.py idia
#   ./submit_subtract_image_jobs.sh


import glob
import json
import os.path as o
import sys
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))


from oxkat import generate_jobs as gen
from oxkat import config as cfg


def with_cleanshm(prefix, call):
    """Run a DDFacet call, always clear /dev/shm afterwards, keep the exit status."""
    syscall  = prefix + call + '\n'
    syscall += 'RC=$?\n'
    syscall += prefix + 'CleanSHM.py\n'
    syscall += '[ $RC -eq 0 ] || exit $RC'
    return syscall


def main():

    USE_SINGULARITY = cfg.USE_SINGULARITY

    gen.preamble()
    print(gen.col()+'Outer-field subtraction and central imaging setup')
    gen.print_spacer()

    TOOLS = cfg.TOOLS
    IMAGES = cfg.IMAGES
    SCRIPTS = cfg.SCRIPTS

    gen.setup_dir(IMAGES)
    gen.setup_dir(cfg.LOGS)
    gen.setup_dir(SCRIPTS)
    gen.close_dir_notes()

    INFRASTRUCTURE, CONTAINER_PATH = gen.set_infrastructure(sys.argv)
    if CONTAINER_PATH is not None:
        CONTAINER_RUNNER='singularity exec '
    else:
        CONTAINER_RUNNER=''
    PARALLEL = gen.parallel_imaging(INFRASTRUCTURE)   # each wsclean call as its own parallel job; cluster runs only

    PYTHON3_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.PYTHON3_PATTERN,USE_SINGULARITY)
    CASA_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.CASA_PATTERN,USE_SINGULARITY)
    WSCLEAN_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.WSCLEAN_PATTERN,USE_SINGULARITY)

    model = str(cfg.SUB_MODEL).lower()
    if model not in ('pcalmask', 'peel', 'ddf'):
        sys.exit(gen.col('SUB_MODEL')+f"must be 'pcalmask', 'peel' or 'ddf', got '{cfg.SUB_MODEL}'")
    if model == 'ddf':
        DDFACET_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.DDFACET_PATTERN,USE_SINGULARITY)

    npix = int(cfg.SUB_NPIX)
    if npix % 2 != 0:
        sys.exit(gen.col('SUB_NPIX')+'must be even (wsclean image size)')
    chanout = int(cfg.SUB_CHANNELSOUT)
    maxchan = int(cfg.SUB_MAX_CHANNELS)
    if chanout % maxchan != 0 or cfg.PRE_NCHANS % maxchan != 0 or cfg.PRE_NCHANS % chanout != 0:
        sys.exit(gen.col('SUB_CHANNELSOUT')+f'{chanout} and SUB_MAX_CHANNELS {maxchan} must divide each other and PRE_NCHANS ({cfg.PRE_NCHANS})')

    print(gen.col('Model')+model)
    print(gen.col('Central square')+f'{npix} px at {cfg.WSC_CELLSIZE}')
    print(gen.col('Channels')+f'{chanout} out, {maxchan} per wsclean call')
    print(gen.col('Deconvolution')+('on (2GC masking settings)' if cfg.SUB_DECONV else 'off (dirty images)'))
    if model != 'ddf':
        print(gen.col('WARNING')+f"SUB_MODEL = '{model}' subtracts the outer field without its direction-dependent")
        print(gen.col()+'errors. Residual sidelobes of bright outer sources can alias significantly into')
        print(gen.col()+"the central image. Use SUB_MODEL = 'ddf' (after setups/3GC_ddf.py) to subtract with DDEs.")

    with open('project_info.json') as f:
        project_info = json.load(f)

    band = project_info['band']
    target_ids = project_info['target_ids']
    target_names = project_info['target_names']
    target_ms = project_info['target_ms']

    target_steps = []
    codes = []
    ii = 1

    for tt in range(0,len(target_ids)):

        targetname = target_names[tt]
        myms = target_ms[tt]

        gen.print_spacer()
        print(gen.col('Target')+targetname)

        if targetname not in project_info['working_names']:
            print(gen.col('MS')+'not in working_names, skipping')
            continue

        filename_targetname = gen.scrub_target_name(targetname)
        code = gen.get_target_code(targetname)
        if code in codes:
            code += '_'+str(ii)
            ii += 1
        codes.append(code)

        stage2_ms = myms.replace('.ms', '_stage2.ms')
        work_ms = stage2_ms if o.isdir(stage2_ms) else myms

        # Data MS, model and frame for the chosen model
        if model in ('pcalmask', 'peel'):
            data_ms = work_ms if model == 'pcalmask' else myms.replace('.ms', cfg.CAL_3GC_PEEL_SUFFIX+'.ms')
            if not o.isdir(data_ms):
                print(gen.col('Data MS')+f'{data_ms} not found; run setups/3GC_peel.py first, skipping')
                continue
            model_prefix = IMAGES+f'/img_{myms}_{model}'
            model_nchan = cfg.WSC_PCAL_CHANNELSOUT
            if not glob.glob(model_prefix+'-*model.fits'):
                print(gen.col('Model')+f'no model images {model_prefix}-*model.fits, skipping')
                continue
            feed_frame = False   # 2GC and peel CORRECTED_DATA are sky frame
        else:
            ddf_ms = myms.replace('.ms', cfg.CAL_3GC_DDF_SUFFIX+'.ms')
            sidecar = ddf_ms+'.3GC_ddf.json'
            if not o.isfile(sidecar):
                print(gen.col('Model')+f'{sidecar} not found; run setups/3GC_ddf.py first, skipping')
                continue
            with open(sidecar) as fj:
                ddf = json.load(fj)
            data_ms = ddf['ddf_ms']
            feed_frame = ddf['feed_frame']
            if not o.isfile(ddf['img_fj']+'.DicoModel'):
                print(gen.col('WARNING')+f"{ddf['img_fj']}.DicoModel does not exist yet; the 3GC_ddf jobs must finish first")

        sub_ms = myms.replace('.ms', f'{cfg.SUB_SUFFIX}_{model}.ms')
        sub_img_prefix = IMAGES+f'/img_{myms}_sub{model}'
        outer_prefix = IMAGES+f'/img_{myms}_{model}_outer'

        print(gen.col('Data MS')+data_ms)
        print(gen.col('Subtracted MS')+sub_ms)
        print(gen.col('Image prefix')+sub_img_prefix)
        if o.isdir(sub_ms):
            print(gen.col('WARNING')+f'{sub_ms} already exists; the split will fail. Remove it to rebuild')

        kill_file = SCRIPTS+'/kill_subtract_image_jobs_'+filename_targetname+'.sh'
        steps = []
        n = 0

        py_pfx = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
        casa_pfx = CONTAINER_RUNNER+CASA_CONTAINER+' ' if USE_SINGULARITY else ''
        wsc_pfx = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''

        # ----------------------------------------------------------------------
        # 1. Outer-field model
        # ----------------------------------------------------------------------

        if model == 'ddf':
            ddf_pfx = CONTAINER_RUNNER+DDFACET_CONTAINER+' ' if USE_SINGULARITY else ''
            step = {}
            step['step'] = n
            step['comment'] = f'DDFacet predict of the DD-corrupted model outside the central {npix} px into MODEL_DATA of {data_ms}'
            step['dependency'] = None
            step['id'] = 'SUPRD'+code
            step['slurm_config'] = cfg.SLURM_HIGHMEM
            step['pbs_config'] = cfg.PBS_WSCLEAN
            step['syscall'] = with_cleanshm(ddf_pfx, gen.generate_syscall_ddfacet(mspattern = data_ms,
                        imgname = ddf['img_fj']+'_outer',
                        outputmode = 'Predict',
                        predictcolname = 'MODEL_DATA',
                        initdicomodel = ddf['img_fj']+'.DicoModel',
                        predictmasksquare = f'[0,{npix}]',
                        ddsols = ddf['sols_fj'],
                        catnodes = ddf['nodes_file'],
                        nband = ddf['nband'],
                        outputcubes = '',
                        ncpu = int(cfg.SLURM_HIGHMEM['CPUS']),
                        applypjones = feed_frame))
            steps.append(step)
            n += 1
        else:
            step = {}
            step['step'] = n
            step['comment'] = f'Copy the {model} model images with the central {npix} px zeroed'
            step['dependency'] = None
            step['id'] = 'SUMSK'+code
            step['slurm_config'] = cfg.SLURM_DEFAULTS
            step['pbs_config'] = cfg.PBS_DEFAULTS
            step['syscall'] = py_pfx + f'python3 {TOOLS}/mask_model_square.py {model_prefix} {outer_prefix} {npix}'
            steps.append(step)
            n += 1

        # ----------------------------------------------------------------------
        # 2. Split, (predict), subtract, sky-frame CORRECTED_DATA
        # ----------------------------------------------------------------------

        step = {}
        step['step'] = n
        step['dependency'] = n - 1
        step['id'] = 'SUSUB'+code
        step['slurm_config'] = cfg.SLURM_WSCLEAN
        step['pbs_config'] = cfg.PBS_WSCLEAN
        absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
        if model == 'ddf':
            # The DDFacet model is in MODEL_DATA of data_ms, which a CORRECTED_DATA-only split
            # leaves empty in sub_ms, so every column is split and CORRECTED_DATA copied to DATA
            syscall  = casa_pfx + gen.generate_syscall_casa(casascript=f'{TOOLS}/casa_split_corrected_ms.py {data_ms} {sub_ms} datacolumn=all') + '\n'
            syscall += py_pfx + f'python3 {TOOLS}/copy_MS_column.py --fromcol CORRECTED_DATA --tocol DATA {sub_ms}\n'
        else:
            syscall  = casa_pfx + gen.generate_syscall_casa(casascript=f'{TOOLS}/casa_split_corrected_ms.py {data_ms} {sub_ms} datacolumn=corrected') + '\n'
            syscall += wsc_pfx + gen.generate_syscall_predict(msname = sub_ms, imgname = outer_prefix, pol = cfg.WSC_POL, chanout = model_nchan, absmem = absmem) + '\n'
        syscall += py_pfx + f'python3 {TOOLS}/sum_MS_columns.py --src MODEL_DATA --dest DATA --subtract {sub_ms}\n'
        if feed_frame:
            syscall += py_pfx + f'python3 {TOOLS}/casa_correct_parang.py {sub_ms}'
            frame_note = 'parang-corrected into the sky frame'
        else:
            syscall += py_pfx + f'python3 {TOOLS}/add_MS_column.py --colname CORRECTED_DATA {sub_ms}\n'
            syscall += py_pfx + f'python3 {TOOLS}/copy_MS_column.py --fromcol DATA --tocol CORRECTED_DATA {sub_ms}'
            frame_note = 'sky frame'
        step['comment'] = f'Split {data_ms} to {sub_ms}, ' + ('' if model == 'ddf' else 'predict the outer model, ') + f'subtract it, CORRECTED_DATA {frame_note}'
        step['syscall'] = syscall
        steps.append(step)
        n += 1
        print(gen.col('Frame')+f'CORRECTED_DATA of {sub_ms} {frame_note}')

        # ----------------------------------------------------------------------
        # 3. Central image at SUB_CHANNELSOUT
        # ----------------------------------------------------------------------

        step = {}
        step['step'] = n
        step['comment'] = f'wsclean {cfg.WSC_POL} image of the central {npix} px of {sub_ms} at {chanout} channels'
        step['dependency'] = n - 1
        step['id'] = 'SUIMG'+code
        step['slurm_config'] = cfg.SLURM_WSCLEAN
        step['pbs_config'] = cfg.PBS_WSCLEAN
        absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
        extra = {} if cfg.SUB_DECONV else {'niter': 0}
        imcall = gen.generate_syscall_wsclean(mslist = [sub_ms],
                imgname = sub_img_prefix,
                datacol = 'CORRECTED_DATA',
                imsize = npix,
                chanout = chanout,
                maxchan = maxchan,
                mask = cfg.SUB_MASK,
                nomodel = True,
                sourcelist = False,
                polnames = PARALLEL,
                absmem = absmem,
                **extra)
        step['syscall'] = ''
        dep = gen.add_wsclean_steps(steps, step, imcall, wsc_pfx, PARALLEL)
        n = len(steps)

        # ----------------------------------------------------------------------
        # 4. Naming and beam homogenisation, primary beam, linear polarisation
        # ----------------------------------------------------------------------

        blocks = maxchan < chanout
        if blocks or cfg.WSC_HOMOGENIZEBEAM or isinstance(dep, list):
            step = {}
            step['step'] = n
            step['comment'] = 'Fix block naming and homogenise the resolution across channels'
            step['dependency'] = dep
            step['id'] = 'SUHOM'+code
            syscall  = py_pfx + f'python3 {TOOLS}/fix_image_naming.py {chanout} {sub_img_prefix}\n\n'
            if blocks or cfg.WSC_HOMOGENIZEBEAM:
                syscall += py_pfx + f'python3 {TOOLS}/homogenize_beams.py {sub_img_prefix}'
            step['syscall'] = syscall
            steps.append(step)
            dep = n
            n += 1

        if not cfg.SKIP_PB:
            images = []
            for stoke_i in cfg.WSC_POL:
                stoke = '' if len(cfg.WSC_POL) == 1 else f'-{stoke_i}'
                images.append(f'{sub_img_prefix}-MFS{stoke}-image.fits')
                if blocks or cfg.WSC_HOMOGENIZEBEAM:
                    images.append(f'{sub_img_prefix}-MFS{stoke}-image.homogenized.fits')
            step = {}
            step['step'] = n
            step['comment'] = f'Apply primary beam correction to the {targetname} central MFS images'
            step['dependency'] = dep
            step['id'] = 'SUPBC'+code
            syscall = ''
            for image in images:
                syscall += py_pfx + f'python3 {TOOLS}/pbcor_katbeam.py --band {band[0]} {image}\n\n'
            step['syscall'] = syscall
            steps.append(step)
            n += 1

        if cfg.WSC_POL != 'I':
            step = {}
            step['step'] = n
            step['comment'] = f'Make the linear polarisation image(s) for {targetname}'
            step['dependency'] = n - 1
            step['id'] = 'SUPOL'+code
            step['syscall'] = py_pfx + f'python3 {TOOLS}/make_pol_images.py {IMAGES} {o.basename(sub_img_prefix)} {str(cfg.SUB_PLIN_ONLY).lower()}'
            steps.append(step)
            n += 1

        target_steps.append((steps,kill_file,targetname))


    # --------------------------------------------------------------------------
    # Write the run file and kill file
    # --------------------------------------------------------------------------

    submit_file = 'submit_subtract_image_jobs.sh'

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
            dependency = gen.dependency_ids(steps, step['dependency'])
            run_command = gen.job_handler(syscall = step['syscall'],
                            jobname = step_id,
                            infrastructure = INFRASTRUCTURE,
                            dependency = dependency,
                            slurm_config = step.get('slurm_config', cfg.SLURM_DEFAULTS),
                            pbs_config = step.get('pbs_config', cfg.PBS_DEFAULTS))
            f.write('\n# '+step['comment']+'\n')
            f.write(run_command)

        if INFRASTRUCTURE != 'node':
            f.write('\n# Generate kill script for '+targetname+'\n')
        if INFRASTRUCTURE == 'idia' or INFRASTRUCTURE == 'hippo':
            f.write('echo "scancel "$'+'" "$'.join(id_list)+' > '+kill_file+'\n')
        elif INFRASTRUCTURE == 'chpc':
            f.write('echo "qdel "$'+'" "$'.join(id_list)+' > '+kill_file+'\n')

    f.close()

    gen.make_executable(submit_file)

    gen.print_spacer()
    print(gen.col('Run file')+submit_file)
    gen.print_spacer()


if __name__ == "__main__":

    main()
