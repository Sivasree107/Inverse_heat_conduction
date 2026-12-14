# Numerical data and provenance

The five top-level files are byte-for-byte identical to the original user uploads; all SI units except percentages and dimensionless quantities.

| File | Contents |
|---|---|
| basis_metrics.csv | J, p=2J+1, observed sensor RMSE (K), relative flux L2 error (%), reciprocal condition estimate rcond(R). Seven original cases. |
| fourier_coefficients.csv | Index 1–9 and coefficients in W/m² for J=4, ordered c0,a1,b1,...,a4,b4. |
| heat_flux.csv | 900 bin midpoints `mid` (s), `qtrue`, `qhat` (W/m²); qhat is J=4. |
| sensor_temperatures.csv | 360 times `t` (s), clean/noisy/fitted temperatures `Tclean`, `Tobs`, `Tfit` (K); fit is J=4. |
| reentry_case_data.mat | P parameters; t, mid, edges (s); qtrue/qhat (W/m²); Tclean/Tobs/Tfit (K); x (m); Tfield/TfieldHat (81×901 K); archived MATLAB table `metrics` may load as opaque object in SciPy, use the CSV. Time vectors may load as uint16; cast to floating point before causal subtraction. |

`extended/` contains the previously executed Python outputs (unchanged):
- `baseline_reproduction.csv`: seven reconstructed cases.
- `reconstructions.csv`: sampled true/estimated flux curves, minnorm clean/noisy, Fourier J4/J8, second-difference Tikhonov and ramp variants (W/m²).
- `singular_values.csv`: index, singular value, normalized value, absolute noisy-data coefficient.
- `monte_carlo.csv`: J, noise SD in K, mean/SD and empirical 2.5/97.5 percentiles of relative flux error (%), clean bias and noise RMS component. 200 paired draws per setting; individual draws are regenerated from the code and seed, not separately archived.
- `tikhonov_sweep.csv`, `tikhonov_zero_sweep.csv`: scaled parameter, residual and regularizer norms and relative error. Scaling defined by script/report.
- `fv_comparison.csv`: joint refinement grid, time step, max/RMS sensor discrepancy and final mean temperature rise.
- `independent_forward.csv`: time, Green and FV temperature histories (K).
- `sensor_depth.csv`: assumed matched sensor depth (mm), nonzero spectrum ratio and mean/SD error.
- `model_mismatch.csv`: one perturbed inverse parameter and clean-data flux error.
- `summary.json`: headline extended metrics; not a substitute for arrays or executable code.

`matlab_checks/` contains the actual user-exported MATLAB baseline and singular-value CSVs. No generated values were written over these records. The new JSON verification output is separately located in `06_Verification/`.
