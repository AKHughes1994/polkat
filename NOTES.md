# NOTES

Current reduction file: [`tools/apply_xf_parang_correction.py`](tools/apply_xf_parang_correction.py)

Remember: this is the function that applies the XF solutions.

## VISIBILITY-PLANE CHECKS (post-processing)

Two standalone tools for checking image-plane fluxes against the visibilities. Edit the settings at the top of each, then run from the working directory with `singularity exec polkat-[version].sif python-pycasa tools/[tool].py`.

1. [`tools/make_sub_src_columns.py`](tools/make_sub_src_columns.py) adds two columns to the MS:
   - `SUB_DATA`: `DATA` − `MODEL_DATA`.
   - `SRC_MODEL_DATA`: the target-only model, predicted by WSClean from the zoom model images masked to `REGION`.

   Run this first.
2. [`tools/vis_vs_image_spectra.py`](tools/vis_vs_image_spectra.py) compares IQUV spectra from the visibilities with spectra from the images:
   - **Image spectra:** `imfit` on the full-FOV `pcalmask_zoom` images, free on the MFS image, then position and beam fixed per channel.
   - **Visibility spectra:** coherent averages of `SUB_DATA + SRC_MODEL_DATA` at the MFS position, at several |uvw| cuts (`UV_CUTS_M`). The phase-rotation sign is checked on `SRC_MODEL_DATA`.
   - **Noise:** visibility noise from random off-source positions; image noise from an annulus.
   - **Cross-hand delay and RM:** at the lowest-noise cut, it MAD-clips the channels and runs a (U + iV)² delay search over a range of channelisations, using an empirical noise floor. The S/N²-weighted median delay and phase are removed from both the native and 64 ch spectra, then `rmsynth1d` runs with super-resolution.
   - **Outputs:** comparison, delay, channelisation, RM and depolarisation plots, plus a summary, in `RESULTS/VIS_VS_IMAGE/`.

   **Caveats:**
   - The delay fit assumes the source is linearly polarised, and it minimises V by construction. The residual V only tests whether a linear phase ramp is adequate.
   - The phase φ₀ is only known modulo 180°. A flip would reverse the sign of the RM.
