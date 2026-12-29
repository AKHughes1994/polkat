#!/usr/bin/env python
# andrew.hughes@physics.ox.ac.uk
# fraser.cowie@physics.ox.ac.uk

import glob
import json
import os.path as o
import re
import sys
sys.path.append(o.abspath(o.join(o.dirname(sys.modules[__name__].__file__), "..")))


from oxkat import generate_jobs as gen
from oxkat import config as cfg


def main():

    USE_SINGULARITY = cfg.USE_SINGULARITY

    gen.preamble()
    print(gen.col()+'Snapshot (i.e., second-timescale) imaging setup')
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
    INTERVALS = cfg.INTERVALS


    gen.setup_dir(IMAGES)
    gen.setup_dir(cfg.LOGS)
    gen.setup_dir(cfg.SCRIPTS)
    gen.setup_dir(cfg.INTERVALS)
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


    # Get target information from project json

    with open('project_info.json') as f:
        project_info = json.load(f)
    
    myms = project_info['working_ms']

    if cfg.SNAP_FIELDS != '':
        target_names = cfg.SNAP_FIELDS.split(',')
    else:
        working = project_info.get('working_names', [])
        target_names = list(dict.fromkeys(
            [n for n in project_info.get('target_names', []) if n in working]
        ))
        if not target_names:
            print(gen.col('ERROR') + 'No targets found in project_info.json (target_names and working_names are both empty) — please populate the SNAP_FIELDS option in config.py')
            sys.exit(1)

    predict_pol = cfg.WSC_POL

    pol = 'I'
    if cfg.SNAP_POL == True:
        pol = 'IQUV'

    # ------------------------------------------------------------------------------
    #
    # Resolve, per target, the MS that SNAP_split_sources.py will split from.
    # Priority order: stage2 MS (two-stage selfcal) -> project target MS
    # (1GC_08 split) -> self-calibrated calibrator MS (extra/setup_2GC_cals.py
    # with CAL_COMBINESCAN = True, <working ms>_<field>.ms) -> working MS, as a
    # last resort. Resolved here (at setup time, on disk) rather than inside
    # SNAP_split_sources.py, so a target with no usable MS is caught before any
    # jobs are generated for it.
    #
    # ------------------------------------------------------------------------------

    raw_target_names = project_info['target_names']
    target_ms_files  = project_info['target_ms']

    # Final image prefix identifier of extra/setup_2GC_cals.py, used as the SNAP
    # model for a field split from its calibrator MS
    CAL_MODELIDENTIFIER = 'pcalmask'

    def calibrator_ms(targetname):
        return myms.replace('.ms', f'_{targetname}.ms')

    def resolve_split_source_ms(targetname):
        if targetname in raw_target_names:
            project_target_ms = target_ms_files[raw_target_names.index(targetname)]
            stage2_ms = project_target_ms.replace('.ms', '_stage2.ms')
        else:
            project_target_ms = None
            stage2_ms = None

        if stage2_ms and o.isdir(stage2_ms):
            return stage2_ms
        elif project_target_ms and o.isdir(project_target_ms):
            return project_target_ms
        elif o.isdir(calibrator_ms(targetname)):
            return calibrator_ms(targetname)
        elif o.isdir(myms):
            return myms
        else:
            return None

    target_source_ms = {}
    for targetname in target_names:
        if targetname in project_info['working_names']:
            target_source_ms[targetname] = resolve_split_source_ms(targetname)
            if target_source_ms[targetname] is None:
                gen.print_spacer()
                print(gen.col('ERROR')+f'No MS found to split for target "{targetname}" '
                      f'(checked stage2 MS, project target MS, and working MS {myms}). '
                      f'Remove it from SNAP_FIELDS or locate/restore its MS before re-running SNAP.py.')

    # ------------------------------------------------------------------------------
    #
    # SNAP recipe definition
    #
    # ------------------------------------------------------------------------------


    target_steps = []

    # Initialize workflow by sequentially spliting
    steps = []
    kill_file = SCRIPTS+'/kill_snap_split_jobs.sh'
    n = 0
    last_split_code = None  # will be set after at least one successful split step

    for tt in range(0,len(target_names)):

        targetname   = target_names[tt]

        if targetname not in project_info['working_names']:

            gen.print_spacer()
            print(gen.col('Snap Target')+targetname)
            print('Target not in MS file, skipping')

        elif target_source_ms[targetname] is None:

            gen.print_spacer()
            print(gen.col('Snap Target')+targetname)
            print(gen.col('ERROR')+'No valid source MS (see above), skipping')

        else:

            source_ms = target_source_ms[targetname]

            gen.print_spacer()
            print(gen.col('Snap Target')+targetname)
            print(gen.col('Measurement Set')+source_ms)

            # Logistics
            code = gen.get_target_code(targetname)
            dependency = n - 1
            if n == 0:
                dependency = None

            step = {}
            step['step'] = n
            step['comment'] = 'Splitting out field '+targetname
            step['dependency'] = dependency
            step['id'] = 'SNPTS'+code
            syscall = CONTAINER_RUNNER + CASA_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += gen.generate_syscall_casa(casascript=cfg.OXKAT+f'/SNAP_split_sources.py {targetname} {source_ms}')
            step['syscall'] = syscall
            steps.append(step)
            n += 1
            last_split_code = 'SNPTS' + code # Save this as a variable to set dependencies for imaging

    target_steps.append((steps,kill_file,'Split MS Files'))

    
    # Loop over targets for imaging -- run imaging concurrently 
    for tt in range(0,len(target_names)):

        targetname   = target_names[tt]

        if targetname not in project_info['working_names']:

            gen.print_spacer()
            print(gen.col('Target')+targetname)
            print(gen.col('MS')+'not found, skipping')

        elif target_source_ms[targetname] is None:

            gen.print_spacer()
            print(gen.col('Target')+targetname)
            print(gen.col('ERROR')+'No valid source MS (see above), skipping')

        else:

            # Logistics
            code = gen.get_target_code(targetname)
            steps = []
            filename_targetname = gen.scrub_target_name(targetname)
            source_ms = target_source_ms[targetname]

            # Target-specific kill file
            kill_file = SCRIPTS+'/kill_snap_jobs_'+filename_targetname+'.sh'

            # Specify target ms name
            target_ms = myms.replace('.ms', f'_{targetname}_snapshot.ms')

            n = 0 # Start counting

            # If model image(s) have been specified use it to predict [DEFAULT assumes 2GC pcalmask].
            # A field split from its self-calibrated calibrator MS uses that calibrator's
            # final model instead (imaged at WSC_CAL_CHANNELSOUT), matching the split data
            if source_ms == calibrator_ms(targetname):
                model_identifier = CAL_MODELIDENTIFIER
                model_nchan = cfg.WSC_CAL_CHANNELSOUT
                print(gen.col('Model')+f'calibrator 2GC model (extra/setup_2GC_cals.py, {CAL_MODELIDENTIFIER})')
            else:
                model_identifier = cfg.SNAP_MODELIDENTIFIER
                model_nchan = cfg.WSC_PCAL_CHANNELSOUT
            model_image_prefix = IMAGES + '/img_' + target_ms.replace('_snapshot','') + '_' + model_identifier
            existing_model_files = glob.glob(model_image_prefix + '*model.fits')
            # Snapshot predict needs a single, time-independent sky model. If the
            # existing model was produced with -intervals-out it will carry
            # per-timestep naming (e.g. "-t0000-"), so it can't be reused as-is.
            existing_model_is_time_resolved = any(re.search(r'-t\d+-', f) for f in existing_model_files)

            if model_identifier == '' or existing_model_files == []:
                model_outcome = 'No identifier found — performing time-averaged imaging'
            elif existing_model_is_time_resolved:
                model_outcome = f'Identifier found ({model_identifier}), failed checks (time-resolved model) — performing time-averaged imaging'
            elif model_nchan != cfg.SNAP_CHANNELSOUT:
                model_outcome = f'Identifier found ({model_identifier}), failed checks (channel mismatch) — performing time-averaged imaging'
            else:
                model_outcome = f'Identifier found ({model_identifier}), passed checks — skipping time-averaged imaging'

            gen.print_spacer()
            print(gen.col(targetname)+model_outcome)

            dep = last_split_code   # what the predict waits on if no model image is made

            if (model_identifier != '' and existing_model_files != []
                    and not existing_model_is_time_resolved
                    and model_nchan == cfg.SNAP_CHANNELSOUT):
                pass

            # Say (for example) you *accidentally* removed pcalmask model, then this is necessary
            else:

                model_mask = cfg.SNAP_MODELMASK
                model_image_prefix = IMAGES+'/img_'+target_ms+'_snapmask'
                blind_image_prefix = IMAGES+'/img_'+target_ms+'_snapblind'                

                # If you don't have a mask you need a blind clean as well to make a mask
                if cfg.SNAP_MODELMASK == '' and not o.exists(f"{blind_image_prefix}-MFS-image.mask.fits"):
                    
                    step = {}
                    step['step'] = n
                    step['comment'] = 'Shallow blind wsclean on DATA column of ' + target_ms
                    step['dependency'] = last_split_code
                    step['id'] = 'WBSNA'+code
                    step['slurm_config'] = cfg.SLURM_WSCLEAN
                    step['pbs_config'] = cfg.PBS_WSCLEAN
                    absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
                    step['syscall'] = ''
                    prefix = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
                    imcall = gen.generate_syscall_wsclean(mslist = [target_ms],
                        imgname = blind_image_prefix,
                        datacol = 'DATA',
                        chanout = cfg.WSC_BLIND_CHANNELSOUT,
                        nomodel = True,
                        pol = 'I',
                        intervalsout = False,
                        mfweight = True,
                        localrms = cfg.WSC_LOCALRMS_BLIND,
                        automask = cfg.WSC_AUTOMASK_BLIND,
                        autothreshold = cfg.WSC_AUTOTHRESHOLD_BLIND,
                        tukeytaper=False,
                        field='0',
                        absmem = absmem)
                    dep = gen.add_wsclean_steps(steps, step, imcall, prefix, PARALLEL)
                    n = len(steps)

                    step = {}
                    step['step'] = n
                    step['comment'] = 'Make cleaning mask for ' + targetname
                    step['dependency'] = dep
                    step['id'] = 'MKSNA'+code
                    syscall  = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
                    syscall += gen.generate_syscall_breizorro(restoredimage = f"{blind_image_prefix}-MFS-image.fits", outfile = f"{blind_image_prefix}-MFS-image.mask.fits")[0]
                    step['syscall'] = syscall
                    steps.append(step)
                    n += 1
                
                    model_mask = f"{blind_image_prefix}-MFS-image.mask.fits"

                # If you do have the mask save it's name
                if o.exists(f"{blind_image_prefix}-MFS-image.mask.fits"):
                    model_mask = f"{blind_image_prefix}-MFS-image.mask.fits"

                # If user specified a mask, verify it exists before using it
                if cfg.SNAP_MODELMASK != '':
                    if o.exists(cfg.SNAP_MODELMASK):
                        model_mask = cfg.SNAP_MODELMASK
                    else:
                        print(gen.col('WARNING')+f'SNAP_MODELMASK "{cfg.SNAP_MODELMASK}" not found — falling back to blind mask')

                if n == 0:
                    dependency = last_split_code
                else:
                    dependency = n - 1 

                step = {}
                step['step'] = n
                step['comment'] = 'Run wsclean, masked deconvolution of the DATA column of ' + target_ms
                step['dependency'] = dependency
                step['id'] = 'WMSNA'+code
                step['slurm_config'] = cfg.SLURM_WSCLEAN
                step['pbs_config'] = cfg.PBS_WSCLEAN
                absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
                step['syscall'] = ''
                prefix = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
                imcall = gen.generate_syscall_wsclean(mslist = [target_ms],
                    imgname = model_image_prefix,
                    datacol = 'DATA',
                    mask = model_mask,
                    chanout = cfg.SNAP_CHANNELSOUT,
                    field= '0',
                    pol = pol,
                    intervalsout = False,
                    mfweight = False,
                    nomodel = True,
                    sourcelist = False,
                    polnames = PARALLEL,
                    absmem = absmem)
                dep = gen.add_wsclean_steps(steps, step, imcall, prefix, PARALLEL)
                n = len(steps)

                predict_pol = pol # If you make a new image, predict the polarisations based on the imaged polarisations

                # Assemble channel chunks and merge QU/IV passes run as separate jobs
                if cfg.WSC_MAX_CHANNELS < cfg.SNAP_CHANNELSOUT or isinstance(dep, list):
                    step = {}
                    step['step'] = n
                    step['comment'] = f'Fix Naming of the snap (MASK) images'
                    step['dependency'] = dep
                    step['id'] = 'FXSNA'+code
                    prefix = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                    syscall =  f'python3 {cfg.TOOLS}/fix_image_naming.py {cfg.SNAP_CHANNELSOUT} {model_image_prefix}'
                    step['syscall'] = prefix + syscall
                    steps.append(step)
                    dep = n
                    n += 1

            step = {}
            step['step'] = n
            step['comment'] = 'Run wsclean-predict to populate snapshot MS DATA column of ' + target_ms
            step['dependency'] = dep
            step['id'] = 'PRSNA'+code
            step['slurm_config'] = cfg.SLURM_PREDICT
            step['pbs_config'] = cfg.PBS_WSCLEAN
            absmem = gen.absmem_helper(step,INFRASTRUCTURE,cfg.WSC_ABSMEM)
            prefix = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall = prefix + 'python3 '+TOOLS+'/fix_nan_models.py ' + model_image_prefix + '\n\n'
            syscall += prefix + gen.generate_syscall_predict(msname = target_ms,
                imgname = model_image_prefix,
                field = '0',
                pol = predict_pol,
                intervalsout = False,
                chanout = cfg.SNAP_CHANNELSOUT,
                absmem = absmem)
            step['syscall'] = syscall
            steps.append(step)
            n += 1
       
       
            # Now that models have been made we can perform the snapshot imaging routine     
            step = {}
            step['step'] = n
            step['comment'] = 'Perform UV-subtraction of the static sky model for ' + target_ms
            step['dependency'] = n - 1
            step['id'] = 'UVSNA'+code
            syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += 'python3 '+cfg.OXKAT+f'/SNAP_uvsub.py {target_ms}'
            step['syscall'] = syscall
            steps.append(step)
            n += 1

            # Cluster runs: the scan count is only known once the snapshot MS exists, so one short
            # job plans the scans, writes the interval jobs (setups/SNAP_INTERVALS.py) and submits them
            if PARALLEL:
                interval_setup = {'target_ms': target_ms, 'targetname': targetname, 'code': code,
                                  'model_image_prefix': model_image_prefix,
                                  'only_Plin': project_info.get('polang_name', '') != '',
                                  'submit_file': f'submit_snap_intervals_{filename_targetname}.sh',
                                  'kill_file': SCRIPTS+f'/kill_snap_interval_jobs_{filename_targetname}.sh'}
                with open(cfg.INTERVALS+f'/snap_setup_{target_ms}.json', 'w') as fj:
                    json.dump(interval_setup, fj, indent=1)

                step = {}
                step['step'] = n
                step['comment'] = 'Plan the per-scan snapshot imaging of '+targetname+', then write and submit its interval jobs'
                step['dependency'] = n - 1
                step['id'] = 'IPSNA'+code
                syscall  = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += 'python3 '+cfg.OXKAT+f'/SNAP_intervals.py {target_ms} plan\n\n'
                syscall += f'python3 {cfg.CWD}/setups/SNAP_INTERVALS.py {INFRASTRUCTURE} {target_ms}\n\n'
                syscall += f'./{interval_setup["submit_file"]}'
                step['syscall'] = syscall
                steps.append(step)
                n += 1
                target_steps.append((steps,kill_file,targetname))
                continue

            step = {}
            step['step'] = n
            step['comment'] = 'Performing per-interval snapshot imaging of the uvsubtracted visbilities for '+targetname
            step['dependency'] = n - 1
            step['id'] = 'IISNA'+code
            step['slurm_config'] = cfg.SLURM_WSCLEAN
            step['pbs_config'] = cfg.PBS_WSCLEAN
            syscall = CONTAINER_RUNNER+WSCLEAN_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += 'python3 '+cfg.OXKAT+f'/SNAP_intervals.py {target_ms}'
            step['syscall'] = syscall
            steps.append(step)
            n += 1
        

            step = {}
            step['step'] = n
            step['comment'] = 'Performing static model restoration for '+targetname
            step['dependency'] = n - 1
            step['id'] = 'RESNA'+code
            step['slurm_config'] = cfg.SLURM_WSCLEAN
            step['pbs_config'] = cfg.PBS_WSCLEAN
            syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            syscall += 'python3 '+cfg.OXKAT+f'/SNAP_restore.py {model_image_prefix} {target_ms}'
            step['syscall'] = syscall
            steps.append(step)
            n += 1

            if cfg.SNAP_CHANNELSOUT > cfg.WSC_MAX_CHANNELS:
                restored_image_prefix = cfg.INTERVALS+f'/img_{target_ms}_restored'
                step = {}
                step['step'] = n
                step['comment'] = 'Max channels is less than total channels, making a (really rough) MFS image for '+targetname
                step['dependency'] = n - 1
                step['id'] = 'MFSNA'+code
                step['slurm_config'] = cfg.SLURM_WSCLEAN
                step['pbs_config'] = cfg.PBS_WSCLEAN
                syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += 'python3 '+cfg.TOOLS+f'/make_rough_mfs.py {restored_image_prefix}'
                step['syscall'] = syscall
                steps.append(step)
                n += 1

            # More thought needs to go into the usefulness of Homogenizing + SNAPSHOT imaging
            #if cfg.WSC_MAX_CHANNELS < cfg.SNAP_CHANNELSOUT or cfg.WSC_HOMOGENIZEBEAM:
            #
            #   snap_img_prefix = cfg.INTERVALS + f'/img_{target_ms}_restored'

            #    step = {}
            #    step['step'] = n
            #    step['comment'] = f'Homogenize the SNAPSHOT imaging beams'
            #    step['dependency'] = n - 1
            #    step['id'] = 'HOSNA' +code
            #    syscall =  f'python3 {cfg.TOOLS}/homogenize_beams.py {snap_img_prefix}'
            #    prefix = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
            #    step['syscall'] = prefix + syscall
            #    steps.append(step)
            #    n += 1

            if cfg.SNAP_POL:
                # Only Plin with a polarization angle calibrator; Plin and Ptot without one
                only_Plin = project_info.get('polang_name', '') != ''

                step = {}
                step['step'] = n
                step['comment'] = 'Make Polarization Intensity Images for '+targetname
                step['dependency'] = n - 1
                step['id'] = 'PISNA'+code
                syscall = CONTAINER_RUNNER+PYTHON3_CONTAINER+' ' if USE_SINGULARITY else ''
                syscall += f"python3 {cfg.TOOLS}/make_pol_images.py {cfg.INTERVALS} {targetname} {only_Plin}"
                step['syscall'] = syscall
                steps.append(step)
                n += 1

            target_steps.append((steps,kill_file,targetname))
            

    # ------------------------------------------------------------------------------
    #
    # Write the run file and kill file based on the recipe
    #
    # ------------------------------------------------------------------------------


    submit_file = 'submit_snap_jobs.sh'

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

            nd = step['id']
            id_list.append(nd)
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
                            jobname = nd,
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
