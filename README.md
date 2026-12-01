> **NOTE:** Following a large merge of changes from `dev`, `main` (this branch) is now the default branch. `polkat_QC_selfcal` is no longer the default and is preserved as-is for posterity.

If you make use of this software, please cite polkat and oxkat, on which it is built:

```bibtex
@software{2025ascl.soft02026H,
       author = {{Hughes}, Andrew K. and {Cowie}, Fraser J. and {Heywood}, Ian and {Hugo}, Ben},
        title = "{polkat: Semi-automate full polarization of MeerKAT observations}",
 howpublished = {Astrophysics Source Code Library, record ascl:2502.026},
         year = 2025,
        month = feb,
          eid = {ascl:2502.026},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2025ascl.soft02026H},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}

@software{2020ascl.soft09003H,
       author = {{Heywood}, Ian},
        title = "{oxkat: Semi-automated imaging of MeerKAT observations}",
 howpublished = {Astrophysics Source Code Library, record ascl:2009.003},
         year = 2020,
        month = sep,
          eid = {ascl:2009.003},
       adsurl = {https://ui.adsabs.harvard.edu/abs/2020ascl.soft09003H},
      adsnote = {Provided by the SAO/NASA Astrophysics Data System}
}
```

If you use the 3GC DDFacet/killMS routine, also cite DDFacet ([Tasse et al. 2018](https://ui.adsabs.harvard.edu/abs/2018A%26A...611A..87T/abstract)), killMS ([Tasse 2014](https://ui.adsabs.harvard.edu/abs/2014A%26A...566A.127T/abstract); [Smirnov & Tasse 2015](https://ui.adsabs.harvard.edu/abs/2015MNRAS.449.2668S/abstract)) and PyBDSF ([Mohan & Rafferty 2015](https://ascl.net/1502.007)). The full list of packages and references is in [The Comprising Packages](#the-comprising-packages).

---

## Latest modifications (December 2026)

> **Last updated 1 December 2026. Beware: this version will be in rapid flux while DDFacet is being brought into working order.** Defaults, file names and job chains may change between pulls; check this section and `config.py` before each run.

### Most recent: DDFacet/killMS 3GC brought back from oxkat (work in progress)

oxkat's direction-dependent (3GC) facet calibration with [DDFacet](https://github.com/saopicc/DDFacet) and [killMS](https://github.com/saopicc/killMS) is being reinstated in polkat as [`setups/3GC_ddf.py`](setups/3GC_ddf.py), extended from Stokes I scalar solutions to field-wide full-Jones solutions imaged in IQUV. See [3GC (DDFacet + killMS)](#3gc-ddfacet--killms) below. **This routine has not yet been validated on real data.** Treat its outputs as experimental, and check the polarisation of a known calibrator before using them for science.

### Image-plane UV cuts for short baselines (X-KAT tuning)

The default `config.py` is tuned for X-KAT observations, where spectral fidelity across the band is the priority. Short baselines are excluded with a baseline-length cut in metres (`WSC_BASELINE_CUT = True`, which sets `WSC_MINUV_M` from `CAL_1GC_BL_FLAG_UVRANGE`: 600 m at UHF and L, 300 m at S-band) rather than by flagging. The same metre cut is applied to wsclean (`-minuvw-m`), to every self-calibration solve (QuartiCal `select_uv_range` and CASA `uvrange`, both in metres) and to DDFacet/killMS. This addresses the same short-baseline artefacts as `CAL_1GC_BL_MODE` without discarding visibilities, so the same MS can be re-imaged with the full baseline range afterwards (`WSC_BASELINE_CUT = False`) to search for extended structure.

> **IF YOU WANT THE FULL ARRAY OR EXTENDED STRUCTURE, SET `WSC_BASELINE_CUT = False`, OR RUN A SEPARATE IMAGING PASS WITHOUT THE CUT AFTER 2GC. OTHERWISE SHORT BASELINES ARE SILENTLY EXCLUDED.**

### Default channels-out increased to 64; joint-polarisation cleaning removed

`WSC_PCAL_CHANNELSOUT` (and the calibrator and data-masked channel counts, which follow it) now defaults to **64** channels, up from 8, and `WSC_JOINPOLARIZATIONS` defaults to `False`. Sixty-four channels is about the most a standard IDIA node can image without memory errors or splitting the channelisation into blocks (`WSC_MAX_CHANNELS`), which loses the MFS image. Read through `config.py`, particularly the 2GC section, and raise a discussion if a default is unclear.

### `extra/` directory for advanced imaging routines

[`extra/`](extra/) holds advanced and experimental scripts outside the standard stages.

- [`extra/setup_2GC_twostage.py`](extra/setup_2GC_twostage.py), two-stage self-calibration (moved from `waterhole/`; update any submission scripts that use the old path).
- [`extra/setup_extended_imaging.py`](extra/setup_extended_imaging.py), joint full-UV-range imaging of a set of MSs (glob pattern or `.txt` list). It forces mf-weighting on and the inner Tukey taper and `minuv-l`/`maxuv-l` cuts off, whatever `config.py` says. No calibration is done, only blind image, automask and final masked image (or the final image only, if a FITS mask is given with `-m`). Use it to recover extended or diffuse structure that the default 2GC cuts suppress.
- [`extra/setup_movies.py`](extra/setup_movies.py), MP4 movies from SNAP images.
- [`extra/setup_subtract_image.py`](extra/setup_subtract_image.py), outer-field subtraction and high-channelisation imaging of the central field (see [Outer-field subtraction and central imaging](#outer-field-subtraction-and-central-imaging)).

### Bring your own Xf table (`XF_OVERRIDE_TABLE`)

For observations without a cross-hand calibrator, `XF_OVERRIDE_TABLE` supplies a pre-solved cross-hand phase (Xf) table instead of solving one. Cross-hand phase appears stable over months for the same reference antenna, so a table from another observation with the same refant can often be reused. A helper to build an override table from several tables, or from a text file of phase/frequency pairs, is planned. **Advanced users only**; open a discussion if you want to try it.

### Ionospheric RM migrated from ALBUS to Spinifex

Ionospheric RM estimation now uses [Spinifex](https://spinifex.readthedocs.io/en/latest/), which is in the main container. The separate `polkat-albus.sif` container is no longer needed.

### New 1GC parameters (`CAL_1GC_BL_MODE`, `CAL_1GC_APPLYPARANG`)

`CAL_1GC_BL_MODE` replaces `CAL_1GC_AGGRESSIVE_FLAGS`, and `CAL_1GC_APPLYPARANG` sets whether self-calibration is done in the sky or feed frame. Both are described in [1GC](#1gc) and [2GC](#2gc).

### Two-stage self-calibration and wsclean 3.5

[`extra/setup_2GC_twostage.py`](extra/setup_2GC_twostage.py) adds a two-round self-calibration, and wsclean is now **3.5**, so every `localrms`-style parameter takes `False`, `True` (strength 0.5) or a float strength. Amplitude self-calibration YAMLs are in `data/quartical/`, and `MOD_MODEL_SELFCAL` zeros Stokes V in the self-calibration model. See [2GC](#2gc).

---

## What is this?

This repository contains a modified version of the MeerKAT semi-automated data processing routine [oxkat](https://github.com/IanHeywood/oxkat), extended to support full polarisation calibration and Stokes I, Q, U, V imaging. It assumes you are familiar with the oxkat workflow and file system, and that you configure processing by editing `oxkat/config.py`. This guide walks through a standard use case, highlighting changes to `config.py` and new options.

**IMPORTANT for time series or multi-epoch campaigns.** Clone a local branch and use it for the whole project. This repository is actively maintained, and improvements to flux density calibration or other steps can introduce global offsets or systematic differences between epochs processed with different versions. Fix your version at the start of your campaign.

---

### Before we start

The routine is designed for the ILIFU cluster operated by the Inter-university Institute for Data Intensive Astronomy (IDIA), but it runs locally if you have the software. The software is bundled in [apptainer](https://apptainer.org/) (formerly singularity) containers named `polkat-[version].sif`, available in `/software/containers` on ILIFU. Without ILIFU access, pull the container from dockerhub.

The image bundles CASA, wsclean, QuartiCal, Spinifex and tricolour, and from `polkat-0.2.6` also DDFacet, killMS, PyBDSF and the MeqTrees Cattery beam interpolator (in the isolated `ddfkms` venv, called with `python-ddfkms`), so it is several GB. `singularity pull` also unpacks and re-squashes every layer into one SIF file, which is CPU and I/O bound rather than network bound. Pull from an interactive or compute-node session with local scratch space, not from a login node with a networked home directory.

```bash
# The main container
singularity pull polkat-[version].sif docker://hughesakh/polkat:[version]

# If the default home/tmp cannot be used for the build
mkdir -p .singularity_tmp .singularity_cache
SINGULARITY_TMPDIR="$PWD/.singularity_tmp" \
SINGULARITY_CACHEDIR="$PWD/.singularity_cache" \
singularity pull "$PWD/polkat-[version].sif" docker://hughesakh/polkat:[version]
```

The container version each stage looks for is set by the `*_PATTERN` variables near the top of `config.py`. The 3GC DDFacet/killMS routine needs `polkat-0.2.6` or later (`DDFACET_PATTERN`).

---

### Standard workflow

Assume a Linux OS (e.g., Ubuntu).

1. **Initialise a working directory and prepare your data.**

   ```bash
   mkdir working_directory
   cd working_directory
   git clone https://github.com/AKHughes1994/polkat.git
   ln -s /idia/raw/point/to/your/file.ms .
   ```

   If running locally, `mv` your file into `working_directory/` instead. The `git` command creates a `polkat/` directory; move its contents up one level.

   ```bash
   mv polkat/* .
   ```

   Run all later commands from `working_directory/`.

2. **Check your MS** for the calibrator and target field names, observing band, frequency resolution, etc.

   ```bash
   singularity exec /point/to/container/polkat-[version].sif python3 tools/ms_info.py [ms-file.ms]
   ```

Every stage below is run the same way, a setup script that writes a submission script, then the submission script. On ILIFU use `idia`; locally use `node` and point `NODE_CONTAINER_PATH` in `config.py` at your container.

| Stage | Setup | Submit |
| --- | --- | --- |
| INFO | `python3 setups/0_GET_INFO.py idia` | `./submit_info_job.sh` |
| 1GC | `python3 setups/1GC.py idia` | `./submit_1GC_jobs.sh` |
| 2GC | `python3 setups/2GC.py idia` | `./submit_2GC_jobs.sh` |
| 2GC (two-stage) | `python3 extra/setup_2GC_twostage.py idia` | `./submit_2GC_jobs.sh` |
| 3GC (peeling) | `python3 setups/3GC_peel.py idia` | `./submit_3GC_peel_jobs.sh` |
| 3GC (DDFacet + killMS) | `python3 setups/3GC_ddf.py idia` | `./submit_3GC_ddf_jobs.sh` |
| Outer-field subtraction and central imaging | `python3 extra/setup_subtract_image.py idia` | `./submit_subtract_image_jobs.sh` |
| SNAP | `python3 setups/SNAP.py idia` | `./submit_snap_jobs.sh` |
| SNAP movies | `python3 extra/setup_movies.py idia` | `./submit_movie_jobs.sh` |
| RMSYNTH | `python3 setups/RMSYNTH.py idia` | `./submit_rmsynth_jobs.sh` |

---

## INFO

INFO extracts target and calibrator information from your MS into `project_info.json`, splits out the fields you want and averages to (by default) 1024 frequency channels (oxkat did this at the start of 1GC).

**Commonly customised `config.py` variables**

```python
POLANG_NAME = 'J1331+3030'  # Name of the polarisation angle calibrator as it appears in the MS
                             # (default J1331+3030/3C286). Leave blank to skip polarisation
                             # angle calibration.
POLANG_DIR = '13:31:08.2881,+30.30.32.959'  # Coordinates of the polarisation angle calibrator
                                             # (default 3C286)
PRE_FIELDS = ''  # Fields of interest. For multi-target MSs polkat processes every target. To
                 # process only one, give the target, phase calibrator, primary calibrator and
                 # (if used) polarisation angle calibrator names. Include the polarisation
                 # calibrator if you set this.

# Cross-hand phase (XF) calibration, set per calibrator (defaults for 3C286 and 3C138 provided)
XF_TARGET_POLANG = 30.0  # Expected intrinsic (RM-corrected) linear polarisation angle [deg]
XF_TARGET_RM = 0.0       # Initial guess for the intrinsic rotation measure [rad/m^2]
XF_MODE = 'auto'         # 'auto' (RECOMMENDED), 'casa' or 'manual'. 'auto' uses the CASA solver
                         # and switches to manual if large phase discontinuities are found
                         # (almost always low cross-hand flux in some channels)
XF_AUTO_ANG_JUMP = 60.0  # Threshold [deg]; adjacent CASA XF solutions differing by more than
                         # this trigger a manual re-solve
```

The manual solver is [`tools/manual_XF_solver.py`](tools/manual_XF_solver.py). The defaults suit UHF through S band for most use cases. If you know of a more robust cross-hand phase solver, please get in touch.

**No polarisation angle calibrator?** Set `POLANG_NAME = ''`. The primary (e.g., J1939) must be unpolarised, so leakage can still be solved. SARAO/MeerKAT provides two polarisation angle calibrators, J1331+3030 (3C286, default) and J0521+1638 (3C138). Non-standard calibrator strategies, including none at all, will be added later for expert users.

**Metadata bug workaround.** `oxkat/PRE_casa_average_to_1k_add_wtspec.py` removes short scans (< 10 s) from observations with 2 s integrations, because of a known metadata bug that can mislabel the pointing direction.

```python
# Remove short scans that arise from metadata error from 2s integration observations
bad_scans = []
good_scans = []

tb.open(master_ms)
scans = np.unique(tb.getcol('SCAN_NUMBER'))
for scan in scans:
    subtab = tb.query(query='SCAN_NUMBER=='+str(scan))  # scan info
    scan_times = np.unique(subtab.getcol('TIME'))  # scan integration times
    scan_dt = scan_times[-1] - scan_times[0]  # total scan length (s)
    integration = scan_times[1] - scan_times[0]  # integration length (s)
    if scan_dt < 10.0 and integration < 2.5:
        bad_scans.append(str(scan))
    else:
        good_scans.append(str(scan))
tb.close()

if myscans != '':
    myscans = myscans.split(',')
    myscans = ','.join([scan for scan in myscans if scan not in bad_scans])
else:
    myscans = ','.join(good_scans)
```

This is usually what you want, unless you have genuine target scans shorter than 10 s; if not, comment the block out (nothing else depends on it).

INFO leaves a working MS, typically `[ms-file]_1024ch.ms`.

---

## 1GC

1GC performs reference calibration (calibrators to target) with [CASA](https://casa.nrao.edu/).

**Feed labels.** MeerKAT MSs made with the SARAO archive download button have mislabelled X/Y feeds, which gives incorrect polarisation if not corrected (see EVLA Memo 219). polkat corrects this in its first two steps (feed flip, then `1GC_02_zero_feed.py` sets every `RECEPTOR_ANGLE` to 0). **CAUTION** Other, less common archive download methods may already correct this; do not double-correct. polkat assumes you used the button. If the polarisation of diagnostic images strongly disagrees with archival values (see [here](https://science.nrao.edu/facilities/vla/docs/manuals/obsguide/modes/pol)), you may have missed or double-applied the correction.

**Commonly customised `config.py` variables**

```python
CAL_1GC_DIAGNOSTICS = True  # (default on) Images calibrators in Stokes I, Q, U, V. The primary
                             # (typically J1939) should be unpolarised and the polarisation angle
                             # calibrator should match catalogue values. Leave on for checks.
CAL_1GC_APPLYPARANG = False # Apply the parallactic angle correction after 1GC (sky-frame
                             # self-calibration). False keeps self-calibration in the feed frame;
                             # see the 2GC notes. Also sets the frame used by 3GC_ddf.
CAL_1GC_BL_MODE = 'freq'    # Baseline-dependent flagging during deterministic flags.
                             # 'freq' (default)  flags RFI-affected bands on baselines < 600 m only.
                             # 'none'            disables all baseline-dependent flagging.
                             # 'aggressive'      flags all data on affected short baselines. Removes
                             #                   Stokes I spectral discontinuities in dynamic-range-
                             #                   limited data; use with WSC_MFWEIGHT = False.
POLANG_MOD = [1.0, 0.0, 0.5, 0.0]  # setjy initialisation model for the polarisation angle
                                    # calibrator (default 3C286; a 3C138 model is also in the
                                    # config). Used by the default CASA XF solver.
```

For linear feeds the CASA cross-hand phase solver only needs the angle quadrant approximately right (EVLA Memo 219). The polarisation angle calibrator doubles as a check source. In all testing the solution converges regardless of the input model, so comparing measured and expected values gives an estimate of the systematic error.

After 1GC, check the visibility and gain solutions (polarisation can be finicky), then move on to 2GC, which splits out an MS per target.

---

## 2GC

2GC performs final flagging, imaging with [wsclean](https://wsclean.readthedocs.io/en/latest/) and direction-independent phase self-calibration. It produces channelised images and an MFS image. The MFS image maximises sensitivity but can suffer bandwidth depolarisation.

By default 2GC applies an image-plane UV cut and taper to suppress short-baseline artefacts (`WSC_BASELINE_CUT = True`), which suits the mostly point-source X-KAT science. To recover extended or diffuse structure, re-image with `WSC_BASELINE_CUT = False`, or use [`extra/setup_extended_imaging.py`](extra/setup_extended_imaging.py) to jointly image across the full UV range without re-running calibration.

**Two-stage self-calibration.** For fields with clear artefacts around bright sources (calibration errors or residual RFI), [`extra/setup_2GC_twostage.py`](extra/setup_2GC_twostage.py) self-calibrates in two rounds. The first is restricted to high-significance pixels (`WSC_SHALLOWMASK`), the second is amplitude self-calibration on an intermediate image, then a final imaging pass. Its output MS is `<target>_stage2.ms`.

```python
# Intermediate image (two-stage self-calibration only)
WSC_INTER_LOCALRMS      = 0.33   # local-rms strength for intermediate image masking
WSC_INTER_AUTOMASK      = 3.0    # auto-mask threshold (sigma) for the intermediate image
WSC_INTER_AUTOTHRESHOLD = 1.0    # auto-threshold (sigma) for the intermediate image

WSC_SHALLOWMASK          = 30.0  # initial auto-mask threshold (sigma) for the first deconvolution
                                  # pass; calibrators use 2x this value in the two-stage workflow
WSC_SHALLOWMASK_LOCALRMS = 0.5   # local-rms strength for the first deconvolution pass

MOD_MODEL_SELFCAL = False  # If True, zero Stokes V in the self-calibration model before each
                            # predict step (two-stage workflow only). Recommended for polarisation
                            # observations of dynamic-range-limited sources (e.g., X-ray binaries)
```

With wsclean 3.5 every `localrms`-style parameter is a single knob, `False` disables it, `True` enables it at strength 0.5 and a float sets the strength.

**Amplitude self-calibration** YAMLs are in `data/quartical/`. [`2GC_complex.yaml`](data/quartical/2GC_complex.yaml) solves for complex gains (amplitude and phase); inspect your solutions carefully. 2GC is direction-independent only; to calibrate a problematic in-field source, use 3GC peeling (`setups/3GC_peel.py`).

Most 2GC imaging parameters are in `config.py` after `# wsclean and 2GC defaults` and map directly to wsclean options. **Consult the wsclean documentation for full explanations.** The defaults suit standard MeerKAT observations; the most commonly adjusted are below.

**Commonly customised `config.py` variables**

```python
# Data selection
WSC_MINUV_M = '' # Minimum baseline length in metres (empty for no restriction); set from
                 # CAL_1GC_BL_FLAG_UVRANGE when WSC_BASELINE_CUT = True. Used by wsclean and
                 # by every self-calibration solve
WSC_MAXUV_M = '' # Maximum baseline length in metres (empty for no restriction)
WSC_MINUVL = ''  # Minimum uv-distance in wavelengths (empty for no restriction), wsclean only
WSC_MAXUVL = ''  # Maximum uv-distance in wavelengths (empty for no restriction), wsclean only
                 # Useful for matching angular scales across frequency
WSC_TUKEYTAPER = 3000.0  # Inner Tukey taper in wavelengths; suppresses emission on scales
                         # larger than ~1/taper radians

# Weighting
WSC_WEIGHT = 'briggs 0.0'  # Imaging weights (default Briggs 0.0, the most sensitive before the
                            # MeerKAT beam becomes non-Gaussian)
WSC_UNIFORM_IMAGE = False  # Also make a high-resolution image with WSC_WEIGHT_HIGHRES
                           # (useful for proper motions)

# Polarisation and spectral settings
WSC_POL = 'IQUV'  # Stokes parameters to image. Designed for I or full IQUV; other subsets
                  # (e.g., QUV, UV) may work but later steps (e.g., RMSYNTH) may fail
WSC_SPLITPOL = True  # Image V/I and Q/U separately (needed for high RM and MFS fitting)
WSC_JOINPOLARIZATIONS = False  # Join polarisations during deconvolution
WSC_SQUARECHANS = True  # Sum-of-squares channel joining for peak finding (Q/U only when
                        # WSC_SPLITPOL = True)

# Frequency channels
WSC_BLIND_CHANNELSOUT = 8  # Channels for the initial blind image
WSC_PCAL_CHANNELSOUT = 64  # Channels for the final post-calibration image; increase for
                           # high-RM sources
WSC_DMASK_CHANNELSOUT = WSC_PCAL_CHANNELSOUT  # Channels for the datamask image
WSC_CAL_CHANNELSOUT = WSC_DMASK_CHANNELSOUT  # Channels for calibrator imaging
WSC_MAX_CHANNELS = 64      # Maximum channels imaged at once (memory). If WSC_PCAL_CHANNELSOUT is
                           # larger, imaging is done in blocks and the MFS is stacked in the image
                           # plane (qualitative only; do not report fluxes from it)
WSC_FITSPECTRALPOL = 4     # Polynomial order for spectral fitting
WSC_JOINCHANNELS = True    # Join channels during deconvolution

# Deconvolution constraints
WSC_NONEGATIVE = False     # Non-negative constraint during deconvolution
WSC_STOPNEGATIVE = False   # Stop deconvolution when negative components appear
WSC_CIRCULARBEAM = False   # Force a circular restoring beam

# Masking, blind image (mask generation only)
WSC_AUTOMASK_BLIND      = 5.0    # auto-mask threshold (sigma)
WSC_AUTOTHRESHOLD_BLIND = 3.0    # auto-threshold (sigma) at which CLEAN stops
WSC_THRESHOLD_BLIND     = False  # absolute flux threshold; False uses the auto-threshold
WSC_LOCALRMS_BLIND      = 0.5    # local-rms strength

# Masking, final image
# Standard 2GC applies these to both self-calibration imaging passes; two-stage 2GC applies them
# to the final imaging pass only (see WSC_SHALLOWMASK / WSC_INTER_* above for the others)
WSC_MASK          = False   # FITS mask; False means no mask (blind deconvolution)
WSC_THRESHOLD     = False   # absolute flux threshold (Jy); False uses the auto-threshold
WSC_AUTOMASK      = 3.0     # auto-mask threshold (sigma)
WSC_AUTOTHRESHOLD = 1.0     # auto-threshold (sigma) at which CLEAN stops
WSC_LOCALRMS      = False   # local-rms strength (False, True for 0.5, or a float)
```

**Multi-frequency weighting (IMPORTANT).** `WSC_MFWEIGHT` is `False` by default so that no artificial spectral structure is introduced for spectral work such as RM synthesis. **Set it to `True` only if you want a single MFS image with the lowest noise and do not plan spectral analysis** (see the [wsclean MF weighting documentation](https://wsclean.readthedocs.io/en/latest/mf_weighting.html)).

**Self-calibration control.** Solutions are set by the QuartiCal YAMLs in `data/quartical/`. The default (`2GC_phase.yaml`) is phase-only with a frequency-dependent slope and `time_interval='1'` (one integration). See the [QuartiCal documentation](https://quartical.readthedocs.io/en/latest/).

### Parallactic angle and self-calibration frame (`CAL_1GC_APPLYPARANG`)

```python
CAL_1GC_APPLYPARANG = False # True applies the parallactic angle correction to CORRECTED_DATA
                             # before splitting the target MS (sky-frame self-calibration). False
                             # applies it after the final self-calibration step (feed-frame
                             # self-calibration).
```

With `True` (default), `CORRECTED_DATA` is in the sky frame during self-calibration, so the diagonal (XX/YY) and off-diagonal (XY/YX) Jones terms can be mixed by the parallactic rotation. For phase-only self-calibration this is negligible. For **amplitude self-calibration, especially of the off-diagonal terms**, consider `False` to keep the solve in the feed frame; the correction is then applied after the final solve (`output.apply_p_jones_inv=true`, set automatically by `setups/2GC.py`). This is recommended only for **short tracks (≲1 hour)**, where the rotation over the track is usually small enough not to mix Q and U significantly. Check this for your own field, since a source transiting near zenith can accumulate parallactic angle quickly even in under an hour. For longer tracks where phase-only calibration is sufficient, leave it `True`.

For a longer track that still needs feed-frame amplitude self-calibration, the model cannot come from imaging the feed-frame data, because the polarisation angle is fixed in the sky frame but rotates over the track in the feed frame, so averaging smears the polarised signal. Build the model in the sky frame instead.

1. Parang-correct a copy of the data, split it out, and image/self-calibrate it to build a sky-frame model (safe to time-average for a non-variable source).
2. Predict that model onto the dataset you will self-calibrate in the feed frame. That dataset must **not** already be parang-corrected, or the P-Jones steps below solve against the wrong frame.
3. Calibrate with **both** `input_model.apply_p_jones=true` (rotates the sky-frame model into the instantaneous feed frame per timestep) and `output.apply_p_jones_inv=true` (rotates `CORRECTED_DATA` back to the sky frame at the end). The per-timestep rotation is deterministic and smears nothing; smearing only comes from building the model by averaging in the wrong frame.

Watch for **double correction**. If `CAL_1GC_APPLYPARANG = True` (data already sky frame) but `output.apply_p_jones_inv` is still `True`, the inverse rotation is applied a second time.

If the source is intrinsically variable over the track (flux, polarisation or both, beyond the apparent rotation that the P-Jones steps handle), a single static model is not enough and you need a time-resolved model. Attempt this path only if you are confident in your approach, and raise a discussion if it applies to you.

The QuartiCal YAML controls are

```yaml
input_model:
  apply_p_jones: false      # Rotate the model by P-Jones before solving. True when the data are
                            # feed frame (CAL_1GC_APPLYPARANG = False).
output:
  apply_p_jones_inv: true   # Apply the inverse P-Jones rotation when writing CORRECTED_DATA,
                            # returning the output to the sky frame.
```

**Output.** Final images have suffixes such as `pcalmask-MFS-I-image.fits` or `pcalmask-[CHAN_NUMBER]-I-image.fits`. 2GC also makes linear (`Plin`, $\sqrt{Q^2+U^2}$) and total (`Ptot`, $\sqrt{Q^2+U^2+V^2}$) polarisation intensity images.

---

## Feed-frame handling in 3GC

Both 3GC routines follow the frame 2GC used, set by `CAL_1GC_APPLYPARANG`, through the shared module [`oxkat/feed_frame.py`](oxkat/feed_frame.py).

With `CAL_1GC_APPLYPARANG = False`, 2GC solves in the feed frame and only rotates `CORRECTED_DATA` into the sky frame at the end. A 3GC solve in the feed frame needs the 2GC-corrected data without that final rotation, so it is rebuilt from `DATA` in one of three ways.

| How 2GC ran | What 3GC does |
| --- | --- |
| QuartiCal | Re-applies the latest `2GC_<target>_*.qc` gains (`*_stage2.qc` for `_stage2.ms`) with `load_from`, no solve and no P-Jones |
| CASA | Re-applies the latest `cal_<ms>_*_2GC` caltable with `applycal(parang=False)` (`tools/casa_apply_gains.py`) |
| QuartiCal parang solve failed and 2GC fell back to CASA parang (`<ms>_pre_parang.ms` exists) | Nothing to re-apply, since `DATA` already holds the 2GC-corrected feed-frame data |

`CAL_3GC_SELFCAL` (`'auto'`, `'quartical'`, `'casa'`), `CAL_3GC_SELFCAL_GAINS` and `CAL_3GC_SELFCAL_YAML` in the `# 3GC settings` section override the detection. If no gains are found, the setup reports it and skips the target.

With `CAL_1GC_APPLYPARANG = True`, the 2GC gains were solved in the sky frame and the data cannot be cleanly returned to the feed frame. Both routines then solve in the sky frame and print a warning that DD amplitude and full-Jones terms will absorb a time-variable rotation of Q/U.

---

## 3GC (peeling)

3GC peeling corrects direction-dependent effects (DDEs) around bright sources that direction-independent calibration cannot, for example strong off-axis sources or complex extended emission.

**How it works**

- Peel directions are DS9 region files, one per direction. Set `CAL_3GC_PEEL_REGION` in `config.py` to a comma-separated list, or put files named `[SOURCE_NAME]_peel[PEEL_NUMBER].reg` (e.g., `CygX1_peel1.reg`, `CygX1_peel2.reg`) in the working directory.
- Any number of directions is supported, but each adds a data column to the MS, which grows quickly.
- Each direction is amplitude and phase self-calibrated, which can interact with MeerKAT's substantial off-axis instrumental leakage. In testing, peeling has generally preserved source fidelity, including polarisation; please report cases where target flux densities, especially polarised, change significantly.
- The input is `<target>_stage2.ms` if two-stage 2GC was run, otherwise `<target>.ms`. Peeling overwrites `DATA` of that MS, so restore it from 2GC before re-running.

**Parallactic angle frame.** The peel follows the same frame as 2GC (`CAL_1GC_APPLYPARANG`); see [Feed-frame handling in 3GC](#feed-frame-handling-in-3gc).

- `CAL_1GC_APPLYPARANG = False`. The model images are made from the sky-frame 2GC `CORRECTED_DATA`. The 2GC gains are then re-applied to `DATA` without the parallactic rotation and copied to `DATA`, and the peel solve runs on that feed-frame data with `input_model.apply_p_jones=true` and `output.apply_p_jones_inv=true`, so the peeled `CORRECTED_DATA` is sky frame. A check step (`check_and_fix_parang_selfcal.py --stage=3GC_peel`) stops the chain with an error if that solve fails. There is no feed-frame fallback, because the model is sky frame.
- `CAL_1GC_APPLYPARANG = True`. The 2GC `CORRECTED_DATA` (sky frame) is copied to `DATA` and solved as before, with both P-Jones options off. The setup warns that DD amplitude terms do not commute with the parallactic rotation.

**Output.** Peeled MSs and images, residual images with the peeled sources removed, and diagnostic plots and logs per peeling iteration.

**Notes.** Peeling is computationally intensive. For most science it is only needed if strong artefacts remain around bright sources after 2GC. All parameters are in the `# 3GC settings` section of `config.py`, under `--- Peeling ---`; the model image and predicts use the 2GC datamask channelisation (`WSC_DMASK_CHANNELSOUT`) and the final peeled image the pcalmask channelisation (`WSC_PCAL_CHANNELSOUT`), as in 2GC. For background see [arXiv:1101.1765](https://arxiv.org/abs/1101.1765) and the [oxkat documentation](https://github.com/IanHeywood/oxkat).

---

## 3GC (DDFacet + killMS)

> **Work in progress.** This routine has not been validated on real data yet. Check the Q/U of a known polarised source before trusting its outputs.

[`setups/3GC_ddf.py`](setups/3GC_ddf.py) reinstates oxkat's facet-based 3GC (DDFacet imaging, PyBDSF source finding, ClusterCat tessellation, killMS DD solve, DDFacet with the solutions applied) and extends it to polkat's science case. oxkat solves scalar (Stokes I) DD gains; here the solve is **full-Jones** (killMS `IFull`) against an **IQUV** sky model, and every DDFacet image is IQUV. DDFacet only deconvolves polarisation with the Hogbom deconvolver, so `DDF_DECONVMODE = 'hogbom'` is required with `DDF_POLMODE = 'IQUV'` (the setup stops otherwise).

**Job chain** (`submit_3GC_ddf_jobs.sh`)

| Job | Step |
| --- | --- |
| `DDSPL` | Split the input MS to `<target>_ddfacet.ms` |
| `DDFFR` | Re-apply the 2GC gains in the feed frame (see below) |
| `DDDIR` | Convert a user directions file to ClusterCat format (only with `CAL_3GC_DDF_DIRS`) |
| `DDCMA` | DDFacet IQUV masked clean, no DD solutions (`img_<ms>_DDFdi`) |
| `DDCAT` | Stokes I plane of the restored image, PyBDSF, ClusterCat (skipped with a directions file) |
| `DDKSC`, `DDISC` | Optional (`CAL_3GC_DDF_SCALAR_FIRST = True`) scalar killMS solve and DDFacet IQUV with it (`DDFsc`) |
| `DDKFJ` | killMS full-Jones solve against the latest DicoModel |
| `DDIFJ` | Final DDFacet IQUV with the full-Jones solutions, with cubes (`DDFfj`) |

Every DDFacet and killMS job runs `CleanSHM.py` afterwards and keeps its exit status, so a failed job still stops the jobs that depend on it. All solution-applying passes use `--Facets-CatNodes` with the same nodes file as killMS, so the facets are the solution tessels.

**Input MS.** The setup takes the first of `<target>_peel.ms`, `<target>_stage2.ms` and `<target>.ms` that exists and prints which one it chose. Override with `CAL_3GC_DDF_MS`, a path, a wildcard (e.g., `'*_stage2.ms'`) or a dict `{targetname: msname}`.

**Feed frame.** Full-Jones DD terms do not commute with the parallactic rotation, so the solve is done on feed-frame data and DDFacet/killMS apply the rotation themselves (`ApplyPJones`, with a `UNITY` FITS beam when no beam cube is set; this needs the Cattery interpolator, which is in `polkat-0.2.6`).

- `CAL_1GC_APPLYPARANG = False`. `DATA` of the input MS is feed frame and the 2GC gains were solved in the feed frame. `DATA` is split and the 2GC gains are re-applied with no parallactic correction, with QuartiCal (`load_from`, no solve) or CASA (`applycal`, `parang=False`) depending on how 2GC was run. See [Feed-frame handling in 3GC](#feed-frame-handling-in-3gc).
- `CAL_1GC_APPLYPARANG = True`, or a `_peel.ms` input. The data and gains are sky frame and cannot be cleanly returned to the feed frame. `CORRECTED_DATA` is split as-is, DDFacet/killMS do not rotate, and the setup warns that the full-Jones leakage terms will absorb a time-variable rotation.

`DDF_FEEDANGLE` (and `KMS_FEEDANGLE`) must match `RECEPTOR_ANGLE` in `::FEED`, which polkat sets to 0 at 1GC, so the default of 0 is correct for polkat-calibrated data.

**Directions.** By default PyBDSF and ClusterCat split the field into `CLUSTERCAT_NDIR` directions (default 8; keep it modest, since each direction needs enough polarised flux to constrain its off-diagonal terms). To set them yourself, point `CAL_3GC_DDF_DIRS` at a text file of `RA DEC [name]` lines (degrees or sexagesimal). A plain path is used for every target and the setup fails if it is missing; a wildcard (e.g., `'*_dirs.txt'`) is matched per target by name, and targets without a match fall back to ClusterCat.

**Scalar round.** `CAL_3GC_DDF_SCALAR_FIRST = False` (default) follows oxkat's structure with the solve swapped to full-Jones. `True` adds a scalar killMS round and a DDFacet IQUV image before the full-Jones solve, so the leakage terms are solved against a cleaner polarised model, at the cost of one more killMS and DDFacet run.

**Channelisation.** As in 2GC, the model-building passes (`DDCMA`, `DDISC`) use the datamask channelisation (`DDF_NBAND_MODEL = WSC_DMASK_CHANNELSOUT`) and the final image the pcalmask channelisation (`DDF_NBAND = WSC_PCAL_CHANNELSOUT`); both are 64 by default. DDFacet models Q/U piecewise-linearly between bands, so fewer model bands depolarise high-RM sources in the model the full-Jones solve uses. A DicoModel's Q/U terms are tied to its band count, so if the two differ the final pass cleans from scratch instead of starting from the model DicoModel.

The final-pass products (image prefix, solutions, nodes file, frame) are recorded in `<target>_ddfacet.ms.3GC_ddf.json` for [`extra/setup_subtract_image.py`](#outer-field-subtraction-and-central-imaging).

**Commonly customised `config.py` variables** (`# 3GC settings` section). DDFacet imaging follows the 2GC wsclean settings where the two imagers share an option (image and cell size, weighting, mf-weighting, channels out, UV range, gain, auto-mask and auto-threshold, spectral fit order, iteration limit, Stokes), so change the `WSC_*` value to change both. The 2GC inner Tukey taper has no exact DDFacet equivalent and is not applied.

```python
CAL_3GC_DDF_MS = ''               # input MS override (path, wildcard or dict)
CAL_3GC_DDF_DIRS = ''             # user directions file (path, wildcard or dict); '' runs ClusterCat
CAL_3GC_DDF_SCALAR_FIRST = False  # scalar killMS round before the full-Jones solve
CAL_3GC_DDF_SCALAR_DT = 5         # scalar solution interval [min]
CAL_3GC_DDF_FULL_DT = 30          # full-Jones solution interval [min]
CAL_3GC_DDF_FULL_NCHANSOLS = 4    # full-Jones solutions across the band
DDF_POLMODE = 'IQUV'              # DDFacet polarisation mode (needs DDF_DECONVMODE = 'hogbom')
DDF_BEAM = ''                     # MeerKAT Jones beam cube pattern; '' means no primary beam model
KMS_POLMODE = 'IFull'             # killMS Scalar, IDiag or IFull
CLUSTERCAT_NDIR = 8               # number of directions from ClusterCat
```

**Known limitations**

- The final DDFacet products use DDFacet's naming, not wsclean's, so `homogenize_beams.py`, the pbcor tools and `RMSYNTH` do not pick them up yet.
- With `DDF_BEAM = ''` the off-axis instrumental polarisation is not modelled and the images are not primary beam corrected.
- An existing `_ddfacet.ms` is reused, and its frame is inferred from `CAL_1GC_APPLYPARANG` and the input MS type. Delete it if you change either between runs.

---

## Outer-field subtraction and central imaging

[`extra/setup_subtract_image.py`](extra/setup_subtract_image.py) subtracts a model of everything outside a central square from the visibilities into a new MS, `<target>_sub_<model>.ms`, then images the centre with wsclean at high channelisation (e.g. 1024 channels for RM synthesis) and makes the linear polarisation image. Run it after the stage whose model it uses.

| `SUB_MODEL` | Model | Data | How the outer field is predicted |
| --- | --- | --- | --- |
| `'pcalmask'` | 2GC wsclean model (`img_<ms>_pcalmask`) | 2GC `CORRECTED_DATA` (sky frame) | model images copied with the centre zeroed (`tools/mask_model_square.py`), then `wsclean -predict` |
| `'peel'` | 3GC_peel wsclean model (`img_<ms>_peel`) | peeled `CORRECTED_DATA` (sky frame) | as `'pcalmask'` |
| `'ddf'` | 3GC_ddf final DicoModel | `<target>_ddfacet.ms` `CORRECTED_DATA` (feed or sky frame) | DDFacet `--Output-Mode Predict --Predict-MaskSquare [0,N]` with the full-Jones solutions, tessels, beam and parallactic rotation of the final image |

The prediction is subtracted from `DATA` of the split MS, and `CORRECTED_DATA` is written in the sky frame (parang-corrected for feed-frame `'ddf'` data). wsclean then images `CORRECTED_DATA` at `SUB_NPIX` with `SUB_CHANNELSOUT` channels, in blocks of `SUB_MAX_CHANNELS` (by default all 1024 in one call, since the image is small); every other imaging setting follows 2GC. Block naming, beam homogenisation, primary beam correction of the MFS images and `make_pol_images.py` follow as in 2GC.

**Warning.** `'pcalmask'` and `'peel'` subtract the outer field without its direction-dependent errors, so residual sidelobes of bright outer sources can alias significantly into the central image; the setup prints this warning. `'ddf'` subtracts with the DD corrections. In every case a source straddling the square's edge is only partly subtracted, sources inside the square keep their own calibration (DI for all three), and the result is only as good as the outer-field model.

```python
SUB_MODEL = 'ddf'        # 'pcalmask', 'peel' or 'ddf'
SUB_NPIX = 2048          # side of the central square kept, and the image size (even); 'ddf' rounds the square to 2025
SUB_CHANNELSOUT = 1024   # channels out for the central image
SUB_MAX_CHANNELS = 1024  # channels per wsclean call (own setting, not WSC_MAX_CHANNELS)
SUB_DECONV = True        # False makes dirty images
SUB_MASK = False         # FITS clean mask matching SUB_NPIX; False uses 2GC auto-masking
SUB_SUFFIX = '_sub'      # output MS <target>_sub_<model>.ms
SUB_PLIN_ONLY = True     # Plin only; False also makes Ptot
```

---

## SNAP

SNAP does snapshot imaging following the Heywood-ian approach, subtracting a time-averaged model and imaging short intervals to search for image-plane variability, which is useful for transient or variable sources.

**Commonly customised `config.py` variables** (`# Snapshot imaging defaults` section)

```python
SNAP_FIELDS = ''  # Fields to snapshot image (comma-separated); empty processes all targets
SNAP_CHANNELSOUT = WSC_PCAL_CHANNELSOUT  # Channels per snapshot image
SNAP_INTBIN = 1   # Integrations binned per snapshot (1 is per-integration imaging)
SNAP_INTEND = True  # Discard an incomplete final bin so all snapshots have equal spacing
                    # (e.g., 17 integrations with INTBIN=4 gives images 1-16, 17 discarded)
SNAP_POL = True   # Full IQUV snapshots if True; Stokes I only if False
SNAP_IMSIZE = 2560  # Snapshot image size in pixels (not the model image)
SNAP_MODELIDENTIFIER = 'pcalmask'  # Identifier of the model image used for subtraction
                                    # (oxkat/polkat naming conventions)
SNAP_MODELMASK = ''  # Mask for initial model creation (empty uses the existing 2GC pcalmask model)
SNAP_DECONV = False  # Deconvolve during snapshot imaging (rarely needed for variability studies)
SNAP_DECONVMASK = ''  # Mask used if SNAP_DECONV = True
```

After SNAP, [`extra/setup_movies.py`](extra/setup_movies.py) makes MP4 movies in the `INTERVALS/` directories for visual inspection of variables.

---

## RMSYNTH

RMSYNTH extracts fluxes and polarisation properties of user-specified point sources from the images. **Check that the results are physically reasonable for your science case.**

1. Fits target MFS, channelised and/or snapshot images with user-specified Gaussians using CASA `imfit`.
2. If `CAL_1GC_DIAGNOSTICS = True`, quantifies calibration systematics from image-plane analysis of the calibrators.
3. Runs RM synthesis on every Gaussian component of every target, giving polarisation angles and rotation measures.
4. Runs Spinifex to estimate the ionospheric RM for post-processing corrections.

You may need to edit `data/rmsynth/rmsynth_info.json` for your dataset, for example

```json
{
    "image_directory": ["IMAGES", "INTERVALS"],
    "image_identifier": ["pcalmask", "restored"],
    "image_suffix": ["image.fits", "image.fits"],
    "image_timing": [false, true],
    "source_name": ["SwiftJ1727", "SwiftJ1727"],
    "label": ["", ""],
    "source_ulim": [[false], [false]],
    "rms_region": [false, false],
    "source_pos": [["17:27:43.307,-16.12.17.619"], ["17:27:43.307,-16.12.17.619"]],
    "pos_coeff": [[[]], [[]]],
    "time0": [[], []]
}
```

- `"image_directory"` Directory of the images to fit (`IMAGES` for 2GC, `INTERVALS` for snapshots).
- `"image_identifier"` Image identifier (`pcalmask` for 2GC, `restored` for snapshots).
- `"image_suffix"` Image file type (`image.fits`, or `image.homogenized.fits` for homogenised images).
- `"image_timing"` `true` if the images are time-split (e.g., snapshots).
- `"source_name"` Names of the sources to fit.
- `"label"` Optional output name override per entry. `""` uses `"source_name"` (default). When fitting several entries against the same field, e.g. separate jet ejecta or fits with different `"source_pos"`, give each its own label so outputs (JSON, plots) do not overwrite each other. `"source_name"` still drives image discovery and MS timing lookups.
- `"source_ulim"` Whether to fix the component position to `"source_pos"`.
- `"rms_region"` Manual RMS region (CASA format); otherwise an annulus is used.
- `"source_pos"` Component positions (CASA format); add entries for more components.

`"pos_coeff"` and `"time0"` can be ignored for most use cases. The default suits targeted point-source observations once `"source_name"` and `"source_pos"` are updated. Without snapshot imaging, remove the second entry from each list.

**Warning.** This step streamlines the process, but you should understand the underlying concepts, especially Faraday rotation and RM synthesis. See [Brentjens & de Bruyn 2005](https://arxiv.org/abs/astro-ph/0507349).

---

## The comprising packages

polkat is fundamentally a compilation of existing software; these packages deserve all the credit.

| Package | Stage | Purpose | Reference |
| --- | --- | --- | --- |
| [`oxkat`](https://github.com/IanHeywood/oxkat) | All | Framework polkat is built on | [Heywood, 2020](https://ui.adsabs.harvard.edu/abs/2020ascl.soft09003H) |
| [`astropy`](https://www.astropy.org/) | 1GC, 2GC, 3GC | Coordinates, time standards, FITS file manipulation | [Astropy Collaboration, 2013](https://ui.adsabs.harvard.edu/abs/2013A%26A...558A..33A/abstract), [Astropy Collaboration, 2018](https://ui.adsabs.harvard.edu/abs/2018AJ....156..123A/abstract) |
| [`CASA`](https://casa.nrao.edu/) | 1GC, 2GC, 3GC | Averaging, splitting, cross calibration, DI self-calibration, flagging | [The CASA Team et al., 2022](https://ui.adsabs.harvard.edu/abs/2022PASP..134k4501C/abstract) |
| [`QuartiCal`](https://github.com/ratt-ru/QuartiCal) | 2GC, 3GC | DI / DD self-calibration, gain re-application | [Kenyon et al., 2024](https://ui.adsabs.harvard.edu/abs/2024arXiv241210072K/abstract) |
| [`DDFacet`](https://github.com/saopicc/DDFacet) | 3GC | Facet imaging with direction-dependent corrections, ClusterCat tessellation | [Tasse et al., 2018](https://ui.adsabs.harvard.edu/abs/2018A%26A...611A..87T/abstract) |
| [`killMS`](https://github.com/saopicc/killMS) | 3GC | DD self-calibration | [Tasse, 2014](https://ui.adsabs.harvard.edu/abs/2014A%26A...566A.127T/abstract); [Smirnov & Tasse, 2015](https://ui.adsabs.harvard.edu/abs/2015MNRAS.449.2668S/abstract) |
| [`PyBDSF`](https://github.com/lofar-astron/PyBDSF) | 3GC | Source finding for direction clustering | [Mohan & Rafferty, 2015](https://ascl.net/1502.007) |
| [`MeqTrees Cattery`](https://github.com/ratt-ru/meqtrees-cattery) | 3GC | FITS beam interpolation used by DDFacet/killMS | - |
| [`owlcat`](https://github.com/ska-sa/owlcat/) | 2GC, 3GC | FITS file manipulation | - |
| [`ragavi`](https://github.com/ratt-ru/ragavi/) | 1GC, 2GC | Plotting gain solutions | - |
| [`shadeMS`](https://github.com/ratt-ru/shadeMS/) | 1GC | Plotting visibilities | [Smirnov et al., 2022](https://ui.adsabs.harvard.edu/abs/2022ASPC..532..385S/abstract) |
| [`Singularity and/or Apptainer`](https://apptainer.org/) | All | Containerisation | [Kurtzer, Sochat & Bauer, 2017](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0177459) |
| [`tricolour`](https://github.com/ska-sa/tricolour) | 2GC | Flagging | [Hugo et al., 2022](https://ui.adsabs.harvard.edu/abs/2022arXiv220609179H/abstract) |
| [`wsclean`](https://gitlab.com/aroffringa/wsclean) | 2GC, 3GC | Imaging, model prediction | [Offringa et al., 2014](https://ui.adsabs.harvard.edu/abs/2014MNRAS.444..606O/abstract) |
| [`pypher`](https://pypher.readthedocs.io/en/latest/) | 2GC, 3GC | Residual homogenisation | [Boucaud et al., 2016](https://ui.adsabs.harvard.edu/abs/2016A%26A...596A..63B/abstract) |
| [`RM-Tools`](https://github.com/CIRADA-Tools/RM-Tools) | RMSYNTH | Rotation measure synthesis | [Van Eck et al., 2026](https://doi.org/10.3847/1538-4365/ae3dea) |
| [`Spinifex`](https://spinifex.readthedocs.io/en/latest/) | RMSYNTH | Ionospheric RM estimation | - |

---

## To do

1. Validate `setups/3GC_ddf.py` on real data and connect its products to beam homogenisation, pbcor and RMSYNTH.
2. A dedicated processing guide for the X-KAT/ThunderKAT collaboration is in preparation and will be added when complete.
3. Improve the documentation and add a PDF with worked examples.
4. Make a QuartiCal-only branch.
