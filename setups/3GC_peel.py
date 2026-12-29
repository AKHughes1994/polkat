#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.a.uk


import glob
import json
import os.path as o
import re
import sys
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))


from oxkat import generate_jobs as gen
from oxkat import config as cfg
from oxkat import feed_frame as ff


def model_layout(prefix):
    """Channel count and Stokes string of the per-channel wsclean models <prefix>-NNNN[-S]-model.fits.
    Returns (None, reason) when there are no per-channel models or the channels are not contiguous."""
    pattern = re.compile('^'+re.escape(o.basename(prefix))+r'-(\d{4})-(?:([IQUV])-)?model\.fits$')
    chans, stokes = set(), set()
    for f in glob.glob(prefix+'-[0-9][0-9][0-9][0-9]-*model.fits'):
        m = pattern.match(o.basename(f))
        if m:
            chans.add(int(m.group(1)))
            stokes.add(m.group(2) or 'I')
    if not chans:
        return None, f'no per-channel models {prefix}-NNNN[-S]-model.fits'
    nchan = max(chans) + 1
    if len(chans) != nchan:
        return None, f'{prefix} has {len(chans)} channel models but indices up to {nchan - 1}'
    return nchan, ''.join(s for s in 'IQUV' if s in stokes)


def main():

    USE_SINGULARITY = cfg.USE_SINGULARITY

    gen.preamble()
    print(gen.col()+'3GC (peeling) setup')
    gen.print_spacer()


    # ------------------------------------------------------------------------------
    #
    # Setup paths, required containers, infrastructure
    #
    # ------------------------------------------------------------------------------


    OXKAT = cfg.OXKAT
    DATA = cfg.DATA
    IMAGES = cfg.IMAGES
    SCRIPTS = cfg.SCRIPTS
    TOOLS = cfg.TOOLS
    GAINTABLES = cfg.GAINTABLES
    LOGS = cfg.LOGS

    gen.setup_dir(GAINTABLES)
    gen.setup_dir(IMAGES)
    gen.setup_dir(cfg.LOGS)
    gen.setup_dir(cfg.SCRIPTS)
    gen.close_dir_notes()


    INFRASTRUCTURE, CONTAINER_PATH = gen.set_infrastructure(sys.argv)
    if CONTAINER_PATH is not None:
        CONTAINER_RUNNER='singularity exec '
    else:
        CONTAINER_RUNNER=''

    # Each wsclean call (channel chunk x QU/IV pass) as its own parallel job; cluster runs only
    PARALLEL = gen.parallel_imaging(INFRASTRUCTURE)


    PYTHON3_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.PYTHON3_PATTERN,USE_SINGULARITY)
    CASA_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.CASA_PATTERN,USE_SINGULARITY)
    TRICOLOUR_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.TRICOLOUR_PATTERN,USE_SINGULARITY)
    WSCLEAN_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.WSCLEAN_PATTERN,USE_SINGULARITY)
    QUARTICAL_CONTAINER = gen.get_container(CONTAINER_PATH,cfg.QUARTICAL_PATTERN,USE_SINGULARITY)
    containers = {'python3': PYTHON3_CONTAINER, 'casa': CASA_CONTAINER, 'quartical': QUARTICAL_CONTAINER}

    # Get target information from project json

    with open('project_info.json') as f:
        project_info = json.load(f)
    
    band = project_info['band']
    target_ids = project_info['target_ids'] 
    target_names = project_info['target_names']
    target_ms = project_info['target_ms']


    # The UV cuts and inner taper are applied to the final peeled image as to the 2GC
    # pcalmask image. The peel solves against the pcalmask model, a final image that
    # always has the maximum cut, so the solve is capped at SOLVE_MAXUV_M (metres): the
    # longest baseline inside the maximum cut at every frequency
    tukeytaper = cfg.WSC_TUKEYTAPER
    minuvl = cfg.WSC_MINUVL
    maxuvl = cfg.WSC_MAXUVL
    minuvm = cfg.WSC_MINUV_M
    maxuvm = cfg.WSC_MAXUV_M
    solve_maxuvm = cfg.SOLVE_MAXUV_M
    print(gen.col('UV Range')+f'Peeled image: min {minuvm or "none"} m, max {maxuvm or "none"} m / {maxuvl or "none"} lambda')
    print(gen.col('UV Range')+f'Peel solve:   min {minuvm or "none"} m, max {solve_maxuvm or "none"} m')


    # ------------------------------------------------------------------------------
    #
    # 3GC peeling recipe definition
    #
    # ------------------------------------------------------------------------------


    target_steps = []
    codes = []
    ii = 1
    stamp = gen.timenow()

    # Loop over targets

    for tt in range(0,len(target_ids)):

        targetname = target_names[tt]
        myms = target_ms[tt]

        CAL_3GC_PEEL_REGION = cfg.CAL_3GC_PEEL_REGION
        skip = False

        if not o.isdir(myms):
            gen.print_spacer()
            print(gen.col('Target')+targetname)
            print(gen.col('MS')+'not found, skipping')
            skip = True

        if CAL_3GC_PEEL_REGION == '':
            CAL_3GC_PEEL_REGION = sorted(glob.glob('*'+targetname+'*peel*.reg'))

        if CAL_3GC_PEEL_REGION == []:
            gen.print_spacer()
            print(gen.col('Target')+targetname)
            print(gen.col('Measurement Set')+myms)
            print(gen.col()+'Please provide a DS9 region file definining the source you wish to peel.')
            print(gen.col()+'This can be specified in the config or by placing a file of the form:')
            print(gen.col()+'       *'+targetname+'*peel*.reg')
            print(gen.col()+'in this folder. Skipping.')
            skip = True

        # Make array if it is a string of regions
        if isinstance(CAL_3GC_PEEL_REGION, str):
            CAL_3GC_PEEL_REGION = CAL_3GC_PEEL_REGION.split(',')

        if not skip:

            steps = []        
            filename_targetname = gen.scrub_target_name(targetname)


            code = gen.get_target_code(targetname)
            if code in codes:
                code += '_'+str(ii)
                ii += 1
            codes.append(code)
        
            # Define output parameters for 3GC step
            gain_outdir_3GC = GAINTABLES+'/3GC_peel_'+str(filename_targetname)+f'_{stamp}.qc/'
            log_outdir_3GC = LOGS+'/3GC_peel_'+str(filename_targetname)+f'_{stamp}.qc/'

            # Define recipt and peel directions
            subtract_dirs = str([(k + 1) for k in range(len(CAL_3GC_PEEL_REGION))]).replace(' ','')
            recipe = ':'.join(['~'.join(['MODEL_DATA'] + [f'DIR{k+1}_DATA' for k in range(len(CAL_3GC_PEEL_REGION))])] + [f'DIR{k+1}_DATA' for k in range(len(CAL_3GC_PEEL_REGION))])

            # Input MS: the two-stage self-cal output if it exists, else the regular MS.
            # It is split into peel_ms, which the peel solve and peeled image run on.
            stage2_ms = ff.split_ms_name(myms, '_stage2')
            input_ms = stage2_ms if o.isdir(stage2_ms) else myms
            peel_ms = ff.split_ms_name(myms, cfg.CAL_3GC_PEEL_SUFFIX)

            gen.print_spacer()
            print(gen.col('Target')+targetname)
            print(gen.col('Measurement Set')+myms)
            print(gen.col('Input MS')+input_ms+(' (two-stage)' if input_ms == stage2_ms else ' (regular)'))
            print(gen.col('Peel MS')+peel_ms)
            print(gen.col('Code')+code)

            # Image prefixes use the original myms so naming matches 2GC/two-stage outputs
            peel_img_prefix = IMAGES+'/img_'+myms+'_peel'
            pcal_img_prefix = IMAGES+f'/img_{myms}_pcalmask'
            dir_model_prefix = IMAGES+f'/img_{myms}_peelmodel'
            dir_img_prefixes = [f'{dir_model_prefix}-DIR{k+1}' for k in range(len(CAL_3GC_PEEL_REGION))]
            for k, region in enumerate(CAL_3GC_PEEL_REGION):
                print(gen.col(f'Peel region DIR{k+1}')+region)

            # Sky model: the 2GC pcalmask model unless CAL_3GC_PEEL_MODEL is set
            model_prefix = cfg.CAL_3GC_PEEL_MODEL if cfg.CAL_3GC_PEEL_MODEL != '' else pcal_img_prefix
            model_nchan, model_pol = model_layout(model_prefix)
            if model_nchan is None:
                print(gen.col('Model')+model_pol+'; run 2GC first or set CAL_3GC_PEEL_MODEL, skipping')
                print(gen.col()+'(wsclean images made with WSC_INTERVALSOUT have per-interval models and cannot be used)')
                continue
            print(gen.col('Model')+model_prefix+f' ({model_nchan} channels, Stokes {model_pol})')

            # Target-specific kill file
            kill_file = SCRIPTS+'/kill_3GC_peel_jobs_'+filename_targetname+'.sh'

            n = 0

            # Split the input MS into peel_ms with the 2GC-corrected data in DATA, in the
            # frame the peel solve runs in: feed frame (2GC gains re-applied without parang)
            # when 2GC solved in the feed frame, otherwise sky frame (see oxkat/feed_frame.py)
            if o.isdir(peel_ms):
                feed_frame = not cfg.CAL_1GC_APPLYPARANG
                print(gen.col('WARNING')+peel_ms+' already exists; the split is skipped and its DATA is peeled again')
                print(gen.col()+('assumed feed frame' if feed_frame else 'assumed sky frame')+' (from CAL_1GC_APPLYPARANG). Remove it to rebuild from '+input_ms)
            else:
                split, feed_frame, error = ff.split_steps(input_ms, peel_ms, filename_targetname, stamp, '3GC_peel', 'PE', code,
                                                          CONTAINER_RUNNER, containers, USE_SINGULARITY,
                                                          target_col = 'DATA')
                if error is not None:
                    print(gen.col('2GC gains')+error+', skipping')
                    continue
                for step in split:
                    step['step'] = n
                    step['dependency'] = n - 1 if n > 0 else None
                    steps.append(step)
                    n += 1
            if feed_frame:
                print(gen.col('Frame')+'peel solve in the feed frame (apply_p_jones, apply_p_jones_inv), as 2GC')

            # Cleaning mask for the peeled image: WSC_MASK, or made from the pcalmask MFS image
            mask = cfg.WSC_MASK
            if not mask:

                # Look for pcalmask image:
                img_prefix = sorted(glob.glob(f'{pcal_img_prefix}*MFS-I-image.fits') + glob.glob(f'{pcal_img_prefix}*MFS-image.fits'))

                # Look for pcalmask homogenized image (in the case of max channelization)
                if img_prefix == []:
                    img_prefix = sorted(glob.glob(f'{pcal_img_prefix}*MFS-I-image.homogenized.fits') + glob.glob(f'{pcal_img_prefix}*MFS-image.homogenized.fits'))

                # If not mask or masking capabilities, skip source
                if img_prefix == []:
                    print(gen.col()+targetname+' does not have manual mask specified nor 2GC image to make mask')
                    print(gen.col()+'a mask is required for peeling, specify mask or the source will be skipped')
                    continue
                else:
                    img_prefix = img_prefix[0]

                step = {}
                step['step'] = n
                step['comment'] = 'Make cleaning mask for ' + targetname
                step['dependency'] = n - 1 if n > 0 else None
                step['id'] = 'MASK1'+code
                syscall  = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += gen.generate_syscall_breizorro(restoredimage = img_prefix, outfile = img_prefix.replace('.fits','.mask.peel.fits'), thresh = 5.0)[0]
                step['syscall'] = syscall
                steps.append(step)
                n += 1
                mask = img_prefix.replace('.fits','.mask.peel.fits')

            print(gen.col('Mask')+mask)

            step = {}
            step['step'] = n
            step['comment'] = f'Fix any NaN values in blanked wsclean sub-band models of {model_prefix}'
            step['dependency'] = n - 1 if n > 0 else None
            step['id'] = 'FXNAN'+code
            syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += 'python3 '+TOOLS+'/fix_nan_models.py '+model_prefix
            step['syscall'] = syscall
            steps.append(step)
            n+= 1

            step = {}
            step['step'] = n
            step['comment'] = f'Extract problem source(s) defined by region(s) from {model_prefix} into separate model images'
            step['dependency'] = n - 1
            step['id'] = 'IMSPL'+code
            prefix = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall =''
            for k, region in enumerate(CAL_3GC_PEEL_REGION):
                syscall += prefix + 'python3 '+OXKAT+'/3GC_split_model_images.py '
                syscall += '--region '+region+' '
                syscall += '--prefix '+model_prefix+' '
                syscall += '--outprefix '+dir_model_prefix+' '
                syscall += f'--suffix DIR{k+1}'
                syscall += '\n'
            step['syscall'] = syscall
            steps.append(step)
            n+= 1

            step = {}
            step['step'] = n
            step['comment'] = 'Adding direction model columns to ' + peel_ms
            step['dependency'] = n - 1
            step['id'] = 'ADDIR'+code
            prefix = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            colnames = ','.join([f'DIR{k+1}_DATA' for k in range(len(CAL_3GC_PEEL_REGION))])
            step['syscall'] = prefix + 'python3 '+TOOLS+f'/add_MS_column.py --colname {colnames} {peel_ms}'
            steps.append(step)
            n+= 1


            # Populate new data columns with problematic direction models
            z = 0
            for k, prefix in enumerate(dir_img_prefixes):

                step = {}
                step['step'] = n + z
                step['comment'] = f'Predict problem source DIR{k+1} visibilities into MODEL_DATA column of '+peel_ms
                step['dependency'] = n + z - 1
                step['id'] = f'WSPR{k+1}'+code
                step['slurm_config'] = cfg.SLURM_WSCLEAN
                step['pbs_config'] = cfg.PBS_WSCLEAN
                absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
                syscall = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += gen.generate_syscall_predict(msname = peel_ms, imgname = prefix, pol = model_pol, chanout = model_nchan, intervalsout = False, absmem = absmem)
                step['syscall'] = syscall
                steps.append(step)

                step = {}
                step['step'] = n + z + 1
                step['comment'] = f'Copy MODEL_DATA to DIR{k+1}_DATA'
                step['dependency'] = n + z
                step['id'] = f'CPMO{k+1}'+code
                syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += 'python3 '+TOOLS+'/copy_MS_column.py '
                syscall += '--fromcol MODEL_DATA '
                syscall += f'--tocol DIR{k + 1}_DATA '
                syscall += peel_ms
                step['syscall'] = syscall
                steps.append(step)
                z += 2
            n += z

            # Repopulate MODEL_DATA with the full sky model
            step = {}
            step['step'] = n
            step['comment'] = 'Re-predict full sky model visibilities into MODEL_DATA column of '+peel_ms
            step['dependency'] = n - 1
            step['id'] = 'WSPRF'+code
            step['slurm_config'] = cfg.SLURM_WSCLEAN
            step['pbs_config'] = cfg.PBS_WSCLEAN
            absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
            syscall = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += gen.generate_syscall_predict(msname = peel_ms, imgname = model_prefix, pol = model_pol, chanout = model_nchan, intervalsout = False, absmem = absmem)
            step['syscall'] = syscall
            steps.append(step)
            n += 1

            # The peel solve reads DATA of peel_ms (the 2GC-corrected data from the split)
            # and writes the peeled data to CORRECTED_DATA, leaving DATA unchanged
            step = {}
            step['step'] = n
            step['comment'] = 'Run QuartiCal to solve for G (full model) and dE (problem source), peel out problem source'
            step['dependency'] = n - 1
            step['id'] = 'CL3GC'+code
            step['slurm_config'] = cfg.SLURM_WSCLEAN
            step['pbs_config'] = cfg.PBS_WSCLEAN
            peel_args = f'output.gain_directory={gain_outdir_3GC} output.log_directory={log_outdir_3GC} input_model.recipe={recipe} output.subtract_directions={subtract_dirs}'
            if feed_frame:
                # DATA is feed frame, the model (MODEL_DATA, DIRn_DATA) is sky frame: rotate the
                # model per timestep and derotate CORRECTED_DATA back to the sky frame, as 2GC
                peel_args += ' input_model.apply_p_jones=true output.apply_p_jones_inv=true'
            else:
                peel_args += ' input_model.apply_p_jones=false output.apply_p_jones_inv=false'
            peel_args += gen.quartical_uv_range(minuvm, solve_maxuvm)
            peel_call = (CONTAINER_RUNNER+QUARTICAL_CONTAINER+' ' if USE_SINGULARITY else '') + \
                gen.generate_syscall_quartical(yaml = cfg.CAL_3GC_PEEL_YAML, myms = peel_ms, extra_args = peel_args,
                                               model_channels = model_nchan)
            step['syscall'] = peel_call
            steps.append(step)
            n += 1

            if feed_frame:
                # As 2GC: confirm the QuartiCal solve with parang rotation succeeded. The model is
                # sky frame, so there is no feed-frame fallback; the check stops the chain instead.
                step = {}
                step['step'] = n
                step['comment'] = f'Check the parang-rotated peel solve succeeded for {targetname}'
                step['dependency'] = n - 1
                step['id'] = 'CHKP3'+code
                step['slurm_config'] = cfg.SLURM_DEFAULTS
                step['pbs_config'] = cfg.PBS_DEFAULTS
                prefix = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                step['syscall'] = prefix + (
                    f'python3 {TOOLS}/check_and_fix_parang_selfcal.py '
                    f'{log_outdir_3GC} {peel_ms} "{peel_call}" --parangmodel --stage=3GC_peel')
                steps.append(step)
                n += 1

            step = {}
            step['step'] = n
            step['comment'] = f'Run wsclean, masked deconvolution of the CORRECTED_DATA (self-calibrated/peeled) for {targetname}'
            step['dependency'] = n - 1
            step['id'] = 'WSCPE'+code
            step['slurm_config'] = cfg.SLURM_WSCLEAN
            step['pbs_config'] = cfg.PBS_WSCLEAN
            absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
            step['syscall'] = ''
            prefix = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
            imcall = gen.generate_syscall_wsclean(mslist = [peel_ms],
                    imgname = peel_img_prefix,
                    datacol = 'CORRECTED_DATA',
                    mask = mask,
                    tukeytaper = tukeytaper,
                    minuvl = minuvl,
                    maxuvl = maxuvl,
                    minuvm = minuvm,
                    maxuvm = maxuvm,
                    chanout = cfg.WSC_PCAL_CHANNELSOUT,
                    nomodel=True,
                    sourcelist = False,
                    polnames = PARALLEL,
                    absmem = absmem)
            dep = gen.add_wsclean_steps(steps, step, imcall, prefix, PARALLEL)
            n = len(steps)

            # Assemble channel chunks, merge QU/IV passes run as separate jobs, and homogenize
            homogenize_peel = cfg.WSC_MAX_CHANNELS < cfg.WSC_PCAL_CHANNELSOUT or cfg.WSC_HOMOGENIZEBEAM
            if homogenize_peel or isinstance(dep, list):
                step = {}
                step['step'] = n
                step['comment'] = f'Homogenize the PCAL resolution across frequency channels'
                step['dependency'] = dep
                step['id'] = 'HOCPE' + code
                step['slurm_config'] = cfg.SLURM_WSCLEAN
                step['pbs_config'] = cfg.PBS_WSCLEAN
                prefix = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall =  prefix + f'python3 {cfg.TOOLS}/fix_image_naming.py {cfg.WSC_PCAL_CHANNELSOUT} {peel_img_prefix}\n\n'
                if homogenize_peel:
                    syscall +=  prefix + f'python3 {cfg.TOOLS}/homogenize_beams.py {peel_img_prefix}'
                step['syscall'] = syscall
                steps.append(step)
                dep = n
                n += 1

            if not cfg.SKIP_PB:
                step = {}
                step['step'] = n
                step['comment'] = 'Apply primary beam correction to '+targetname+'(PEEL) image'
                step['dependency'] = dep
                step['id'] = 'PBPPE'+code
                syscall = ''
                images = []
                for stoke_i in cfg.WSC_POL:
                    stoke = f'-{stoke_i}'
                    if len(cfg.WSC_POL) == 1:
                        stoke = ''
                    if cfg.WSC_INTERVALSOUT:
                        for t in range(cfg.WSC_INTERVALSOUT):
                            images.append(f'{peel_img_prefix}-t{t:04d}-MFS{stoke}-image.fits')
                            if cfg.WSC_MAX_CHANNELS < cfg.WSC_PCAL_CHANNELSOUT or cfg.WSC_HOMOGENIZEBEAM:
                                images.append(f'{peel_img_prefix}-t{t:04d}-MFS{stoke}-image.homogenized.fits')
                    else:
                        images.append(f'{peel_img_prefix}-MFS{stoke}-image.fits')
                        if cfg.WSC_MAX_CHANNELS < cfg.WSC_PCAL_CHANNELSOUT or cfg.WSC_HOMOGENIZEBEAM:
                            images.append(f'{peel_img_prefix}-MFS{stoke}-image.homogenized.fits')
                for image in images:
                    syscall += CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                    syscall += 'python3 '+TOOLS+'/pbcor_katbeam.py --band '+band[0]+f' {image}\n\n'
                step['syscall'] = syscall
                steps.append(step)
                n += 1

            if cfg.WSC_POL != 'I':
                step = {}
                step['step'] = n
                step['comment'] = 'Make Polarization Intensity Images'
                step['dependency'] = n - 1
                step['id'] = 'MKLPI'+code
                syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += f"python3 {cfg.TOOLS}/make_pol_images.py {cfg.IMAGES}"
                step['syscall'] = syscall
                steps.append(step)
                n += 1
    
            target_steps.append((steps,kill_file,targetname))


    # ------------------------------------------------------------------------------
    #
    # Write the run file and kill file based on the recipe
    #
    # ------------------------------------------------------------------------------


    submit_file = 'submit_3GC_peel_jobs.sh'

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
            syscall = step['syscall']
            if 'slurm_config' in step.keys():
                slurm_config = step['slurm_config']
            else:
                slurm_config = cfg.SLURM_DEFAULTS
            if 'pbs_config' in step.keys():
                pbs_config = step['pbs_config']
            else:
                pbs_config = cfg.PBS_DEFAULTS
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

    # ------------------------------------------------------------------------------



if __name__ == "__main__":


    main()
