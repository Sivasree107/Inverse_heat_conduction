# Scientific figures

`MATLAB_Exports/` contains all 18 user-generated MATLAB figure sets in PNG, PDF and editable FIG formats, copied byte-for-byte from `matlab_figures.zip`. PDFs were requested as vector exports; complex contour fills may contain raster components depending on MATLAB. Original labels and units are retained. Do not confuse the rendering environment with the numerical execution environment.

| Stem | Content / numerical origin |
|---|---|
| 01_flux_reconstruction | J=4 prescribed vs reconstructed flux, signed error; recomputed MATLAB QR |
| 02_sensor_temperature | Clean, noisy and J=4 fitted sensor temperature, observation residual; MATLAB QR |
| 03_depth_time_contours | Matched color scale reference and reconstructed J=4 fields; archived MATLAB arrays |
| 04_temperature_error | Absolute J=4 field discrepancy; archived arrays |
| 05_basis_comparison | Seven original basis errors and sensor RMSE; recomputed MATLAB QR |
| inversion | Unrestricted inversion and Fourier J=8; recomputed MATLAB |
| spectrum | Normalized singular values; recomputed MATLAB |
| picard_coefficients | Clean/noisy left singular-vector data coefficients; recomputed MATLAB |
| monte_carlo | Repeated-noise mean errors and empirical percentile bands; Python CSV |
| regularized | Fourier and Tikhonov comparison; Python CSV |
| lcurve | Residual versus second-difference penalty; Python CSV |
| regularization_sensitivity | Two penalty sweeps; Python CSV |
| ramp | Nonperiodic equal-energy input; Python CSV |
| sensor | Independent FV vs Green sensor history; Python CSV and archived MATLAB observations |
| fv_convergence | Joint space/time refinement; Python CSV |
| thermal_field | Reference field with sensor depth; archived MATLAB arrays |
| sensor_depth | Matched-model depth sensitivity; Python CSV |
| model_mismatch | Assumed depth/conductivity perturbations; Python CSV |

`Standalone_from_archived_data/` adds five single-panel views (300 dpi PNG + PDF) derived directly from the unchanged MAT arrays: reference and J=4 reconstructed flux, signed flux error, reference and reconstructed J=4 temperature field. Both fields use identical levels/color limits (Viridis, not Parula). These are newly rendered Python plots, **not original MATLAB exports**. Their generating script is included. They add no new numerical results. Use the original MATLAB comparison figures for the report and the standalone panels if needed for the GitHub readme or video.
