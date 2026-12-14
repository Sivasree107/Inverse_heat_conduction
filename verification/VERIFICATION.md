# Verification of report, code, data and six video claims

**Audit date:** 14 December 2026. **Verdict:** all six supplied numerical claims reproduce, with scope qualifications. This is a check of the claims supplied in the request, not a frame-by-frame review of the final edited video (MP4/transcript not available).

## Independently executed checks

`verify_baseline.py` reads the archived MAT file and CSVs, reconstructs the causal response matrix on unequal grids, solves seven QR systems, calculates singular values, reconstructs both 81×901 fields from the original modal convolution, and compares to archived vectors and tables. The actual run output is `verification_results.json`. It casts the MAT time vectors to float before subtraction; otherwise uint16 underflow would corrupt causal lags. No original MATLAB/Python source or numeric archive was modified. Original CSV/MAT files, MATLAB script, plotting script and all 18 MATLAB figure sets were compared byte-for-byte to their respective uploads. All matched.

| Claim | Independently calculated | Assessment |
|---|---:|---|
| J=4 flux error ≈0.9645% | 0.964523593512% | Pass; direct norm from heat_flux.csv, QR reproduction also agrees |
| J=4 uses 9 coefficients | 9 | Pass; 2×4+1; coefficient CSV has 9 entries and values match QR |
| J=8 lowest tested ≈0.2496% | 0.249604619571% | Pass among original seven cases and archived noise only |
| J=8 uses 17 coefficients | 17 | Pass; independently assembled and solved 360×17 reduced system |
| Selected full temperature-field RMSE ≈0.290 K | 0.289782790043 K | Pass, J=4, all 81×901=72,981 entries |
| Peak delay ≈454 s | 454 s | Pass; sampled flux peak 601 s, clean sensor peak 1055 s |

## Definitions and numerical checks

Relative flux error = 100 × ||qhat−qtrue||₂/||qtrue||₂ on 900 equal 2 s bins. RMSE_sensor = sqrt(mean((Tfit−Tobs)²)) on the 360 observed samples. RMSE_field = sqrt(mean((TfieldHat−Tfield)²)) over all stored depth–time entries, including t=0; it is a uniformly sampled pointwise metric, not a volume-weighted continuous norm, uncertainty interval or experimental error. The reference field uses 600 modes; estimated field uses 200 modes, both on 2 s bins. Separate J=8 full-field RMSE is not supplied in the archive. The reconstructed J=4 field RMSE also recomputes to 0.289782790043 K; maximum reference/reconstructed array reproduction discrepancies are 2.16e-12 K and 1.48e-12 K.

| Distinct metric | Value |
|---|---:|
| J=4 noisy sensor RMSE | 0.459613594 K |
| J=4 clean sensor RMSE | 0.390750397 K |
| J=4 full sampled field RMSE | 0.289782790 K |
| J=4 maximum field discrepancy | 2.431450426 K |
| J=8 noisy sensor RMSE | 0.250863055 K |
| J=12 noisy sensor RMSE | 0.243969518 K |
| Actual sampled flux maximum | 32.124866220 kW/m² |
| Analytic peak | 32.125 kW/m² at 600 s |
| Clean sensor peak | 716.413610763 K at 1055 s |
| Clean sensor at final time | 625.960821129 K |
| Sample SD of archived noise (N−1 divisor) | 0.253920233 K |
| Population-form SD (N divisor) | 0.253567320 K |
| Specified noise SD | 0.25 K |

The 454 s delay is the difference between sampled peaks; using the analytic flux peak gives 455 s. The field metric rounds to 0.290 K, distinct from sensor RMSE, and should be explicitly labeled "J=4 full-field RMSE vs synthetic reference." The sampled flux maximum is close to, not exactly, the prescribed analytic maximum. The independently reconstructed A is 360×900, numerical rank 360, nullity 540; nonzero-spectrum ratio 5299.890773. Minimum norm clean/noisy errors are 0.008754143% and 71.505796523%. CSV and original arrays agree, and all seven QR metrics agree to the tolerances in the verifier.

## Peer-review correction trace

| Claude review concern | Evidence / final status |
|---|---|
| C1 asynchronous sampling | Original code already uses integrated step-response differences, clips negative lag, handles partial bins. Rev. 3 corrects report equations; verified rank/dimensions. |
| C2 single-draw optimum | J=8 is best in original seven cases only; extended paired 200-trial study reports J=10 lowest mean at 0.25 K. Retained both results with their scopes. |
| C3 radiation | Rev. 3 corrects distinction between net and absorbed flux. Radiation can be post-processed under limited assumptions; no radiation solver or experimental validation claimed. |
| C4 ill-posedness | Rev. 3 supplies Hilbert–Schmidt compactness, causal injectivity, unbounded inverse, discrete rank/nullity and SVD/noise demonstration. Verified baseline spectrum and minnorm again. |
| Missing pulse/seed/code in review | Actual source has normalized polynomial and seed 7. Files preserved and verified. |
| Model independence | Earlier Green-function forward and inverse share PDE/mode family. Later independent Python FV discretization compares the same ideal PDE. Archived code and convergence CSV supplied; no real measurements. |

The original review's physical-validity paragraph mentions a sensor relaxing from 626 K toward ~610 K. The actual clean sensor peaks at 716.414 K and ends at 625.961 K, while the analytic final mean rise gives ~609.777 K for the eventual uniform equilibrium. The review's wording is inaccurate; use the archived data. Its inferred pulse and many headline baseline results are consistent with actual files, but it lacked the actual MATLAB code/data and is not authoritative for archived residuals. An earlier conversational SD of 0.253567 K is the population-form SD; the sample SD is 0.253920 K. No numerical correction is made to the data.

## What is implemented, and what is not

- Original MATLAB: Green-function forward generation, partial-bin response, Fourier reduction, QR least squares and temperature fields. Fourier truncation is a restricted basis (implicit regularization), not a Tikhonov penalty.
- Extended Python: SVD/minimum norm, repeated-noise Monte Carlo, explicit identity/second-difference Tikhonov, discrepancy selection on parameter grids, independent finite-volume Crank–Nicolson, ramp/depth/property mismatch. The prior results, exact executable code and data are included. Full extended rerun was not performed in the present packaging audit; baseline/minimum norm/fields were rerun.
- Final MATLAB plotting script: independent baseline/SVD/minnorm computation; other plots read actual extended Python CSVs. No new MATLAB execution performed here.
- Theory only: continuous operator adjoint/compactness, radiative post-processing discussion. No separate PDE adjoint solver, radiation-coupled solver, spacecraft CFD, measured flight data or human peer review.
- Independent FV compares two solvers for the same linear PDE; it is **numerical verification, not experimental validation**. The reference pulse is synthetic and the model describes net conducted flux, not total incident aerodynamic heating.

## Unresolved items / publication safeguards

1. Final Manim code, scene project, final video, AI narration/audio, subtitles and DaVinci project are not accessible in the current files; supply them separately if desired. The video itself was not inspected in this audit. No claimed video timing or visuals are inferred beyond the six supplied metrics.
2. Separate instructor-issued assignment prompt not available; original assignment report retained privately for correction history. Instructor permission and institutional publication rules are not verified.
3. Full article scales (128.5 kW/m², 2200 s) and detailed comparisons in original source comments were not independently audited against full text. Citation metadata checked; no comparative performance claim.
4. Separate inverse-grid and kernel-mode convergence remain pending. FV space/time were refined jointly. The prior CI workflow has not been run on GitHub.
5. The archive preserves the final PDF and TeX; the new verification is supplemental, not a silent PDF revision. The field RMSE is newly checked here even if not explicitly listed in the final report. Add this document to the public repository as supporting evidence.
