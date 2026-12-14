# Recovering hidden heat flux from internal temperature

**S Sivasree | M.Tech Thermal Science | National Institute of Technology Calicut**

An engineering portfolio extension of the Mathematical Methods for Thermal and Fluid Systems (ME6201E) mini-project. A controlled synthetic inverse heat conduction problem explores how thermal diffusion, ill-conditioning and measurement uncertainty affect the recovery of transient surface loading.

![One noisy measurement record, unrestricted and Fourier-reduced reconstructions](matlab_figures/inversion.png)

## Engineering question

Can an unknown time-dependent net heat flux be inferred from temperature at a single point inside a solid? The model is a 50 mm homogeneous slab, a sensor 8 mm below the hot face, an insulated rear surface and constant properties. All observations are simulated. This is neither a flight-data reconstruction nor an experimentally validated thermal protection system model.

## Key findings

| Method / check | Result |
|---|---:|
| Unrestricted minimum-norm inversion, clean data | 0.00875% relative flux error |
| Unrestricted minimum-norm inversion, archived noisy record | 71.5058% |
| Fourier-reduced inversion, J=8 (17 coefficients) | 0.2496% |
| Second-difference Tikhonov, discrepancy-selected | 0.3156% |
| Zeroth-order Tikhonov, discrepancy-selected | 1.2542% |
| Independent finite-volume sensor-history max difference | 0.0001553 K |
| Nonperiodic ramp: Fourier / second-difference Tikhonov | 11.8315% / 0.2393% |

The errors refer to the specific synthetic tests, not general guarantees. The ramp is a matched-model representation stress test, and its affine shape favors the second-difference prior. The 200-trial Monte Carlo study finds the lowest mean among the tested Fourier sizes at J=10 for 0.25 K noise; the optimum changes with noise and waveform. The 360 × 900 forward matrix has numerical rank 360 and nullity 540. The nonzero singular value ratio is about 5300.

![Monte Carlo noise sensitivity](matlab_figures/monte_carlo.png)

## Method

1. Derive a Neumann Green's function for transient one-dimensional conduction via eigenfunction expansion.
2. Form a causal response matrix on unequal observation (5 s) and input (2 s) grids using integrated step-response differences. This handles partially elapsed flux bins.
3. Reproduce the archived MATLAB Fourier-reduced QR solutions using the saved sensor record.
4. Diagnose noise amplification via SVD and the minimum-norm solution.
5. Compare basis truncation, zeroth-order Tikhonov and second-difference Tikhonov regularization.
6. Verify the forward solution using an independent cell-centered finite-volume Crank–Nicolson solver; study repeated noise, a nonperiodic ramp, sensor depth and parameter mismatch.

## Reproduce the results

Python 3.10+ is recommended. The extended numerical studies were executed in Python. The supplied MATLAB plotting run independently recalculates the baseline, SVD and minimum-norm solution; the other extended-study plots use the Python result CSVs. The exported MATLAB baseline and singular-value CSVs match the Python results to numerical roundoff.

```bash
python -m venv .venv
# Windows PowerShell
.venv\Scripts\Activate.ps1
# Linux/macOS: source .venv/bin/activate
python -m pip install -r requirements.txt
python src/analyze.py
```

The analysis overwrites only `results/`. It checks all seven original flux errors and temperature RMSEs within 1e-7 of the archived CSV and the original J=4 flux vector within 1e-6 W/m². Numerical roundoff can vary by BLAS implementation. Monte Carlo uses NumPy seed 20261213; the archived MATLAB noise uses `rng(7,'twister')`. The data file is the archived original, not regenerated measurements. The 25-point second-difference regularization sweep uses dense augmented least squares and can take time on machines with slower linear algebra. On Linux/macOS limiting `OPENBLAS_NUM_THREADS` or `OMP_NUM_THREADS` may improve performance.

To run the original baseline separately, open `src/baseline.m` in MATLAB R2016b or later and run it. It writes to `src/reentry_results/`, leaving the archived data unchanged. It requires base MATLAB only. To reproduce the MATLAB figures, run `generate_figures.m` at repository root (MATLAB R2020a or later, base MATLAB). The supplied exports are preserved in `matlab_figures/` including PNG, PDF and FIG files. To rebuild the report with a LaTeX distribution, run `pdflatex report.tex` twice in `docs/`. To rebuild the slides, install `pptxgenjs` via `npm install` in the repository root, then run `node docs/build_deck.js`.

## Repository layout

```text
src/baseline.m              Original MATLAB implementation
src/analyze.py              Executed Python reproduction and extended studies
data/                       Archived MAT file and CSV exports
results/summary.json        Machine-readable headline results
results/*.csv               Full numerical sweeps and reconstruction data
results/*.png               Regenerated, publication-style plots
generate_figures.m          MATLAB plotting and baseline check
matlab_figures/             User-run MATLAB exports and checks
docs/report.pdf             Revised technical note with diagnostic appendix
docs/report.tex             Editable LaTeX report source
docs/linkedin_portfolio.pptx  Editable presentation, with speaker notes
docs/linkedin_portfolio.pdf   PDF carousel version
docs/video_storyboard.md      Narration and timing guide
docs/linkedin_post.md         Suggested LinkedIn copy
```

## Technical scope and limitations

- Linear 1-D conduction with constant illustrative material properties and an insulated rear boundary.
- The recovered quantity is **net inward conductive flux**, not total aerodynamic heating.
- All data are synthetic; independent numerical discretization verifies implementation, not material physics.
- The Fourier basis favors periodic-compatible inputs; a single smooth-pulse error is not an accuracy guarantee.
- Tikhonov parameters are selected from finite grids using the discrepancy target, with fixed experiment-specific nondimensionalization. They are not transferable defaults.
- The finite-volume study refines space and time together, not separate order verification. Inversion-grid and mode convergence, abrupt pulses, real sensors and physical validation remain future work.
- No claim of a new inverse algorithm or peer-reviewed publication is made.

## References and provenance

- Carslaw & Jaeger, *Conduction of Heat in Solids*, 2nd ed., Oxford, 1959.
- Beck, Blackwell & St. Clair, *Inverse Heat Conduction: Ill-Posed Problems*, Wiley, 1985.
- Hansen, *Discrete Inverse Problems: Insight and Algorithms*, SIAM, 2010.
- Kumar & Mahulikar, *Applied Thermal Engineering* 103 (2016), 344–355, [DOI](https://doi.org/10.1016/j.applthermaleng.2016.04.100). Retained from the original assignment as application motivation; full article not re-audited here.

This is a revision of the student's original course project. AI-assisted peer review, code development, analysis and presentation drafting were used in the extension. All headline values in the revised note come from the executed script, not from a hypothetical result. Review and understand the implementation before presenting it. The original graded report and private review are intentionally omitted. No open-source license has been selected; choose one only after confirming permission to publish the course materials.

The optional GitHub Actions workflow reruns the analysis and uploads the generated results. It has been prepared but has not been run on GitHub. `requirements-tested.txt` records the numerical-library versions used for this package.

## Release audit (14 December 2026)

[Independent verification](verification/VERIFICATION.md) confirms the six supplied video metrics, including J=4 full-field RMSE 0.289783 K (distinct from noisy sensor RMSE 0.459614 K) and the sampled peak delay of 454 s. Run `python verification/verify_baseline.py` after installing requirements. The archived extended data are in `results/`; duplicate Python PNGs are generated only when `src/analyze.py` is run. The supplemental standalone plots are in `figures/`. The optional prior CI workflow is staged inactive in `docs/optional_ci/reproduce.yml`; move it to `.github/workflows/` only after reviewing it. The final cinematic video is not included. Private academic material, AI review PDF and draft posts are excluded. Check publication rights and select a license before uploading.
