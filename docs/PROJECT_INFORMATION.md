# Computational engineering portfolio information

**Author:** S. Sivasree  
**Programme:** M.Tech Thermal Science  
**Department:** Mechanical Engineering  
**Institution:** National Institute of Technology Calicut  
**Course:** Mathematical Methods for Thermal and Fluid Systems (ME6201E)

## Suggested repository title
Recovering Hidden Heat Flux — Inverse Heat Conduction, Regularization and Numerical Verification

**Repository slug:** `inverse-heat-conduction`  
**GitHub description:** Reproducible synthetic inverse heat conduction study using Green's functions, MATLAB/Python QR and SVD, Tikhonov regularization, finite-volume verification and uncertainty analysis.

## Technical abstract
A transient one-dimensional slab case study reconstructs unknown net inward heat flux from simulated temperature measurements at a single internal sensor. Eigenfunction expansion produces a Neumann Green-function forward operator, discretized with asynchronous observation and flux grids. Fourier-reduced QR least squares obtains 0.9645% relative flux error with nine coefficients and 0.2496% with seventeen coefficients for the original archived smooth pulse and noise record. The J=4 sampled full-field RMSE is 0.2898 K. The independent baseline verification reproduces these values and shows how an unrestricted minimum-norm solution amplifies 0.25 K measurement noise to approximately 71.51% flux error. Extended Python studies assess repeated-noise bias–variance, explicit Tikhonov regularization, an independent finite-volume forward discretization, nonperiodic input and sensor/property uncertainty. All results are synthetic; no experimental/flight validation or new inverse algorithm is claimed.

## Objectives and computational findings
- Derive the forward heat operator and distinguish the inverse estimation problem from direct conduction.
- Handle asynchronous time grids and solve an underdetermined inverse problem with reduced basis and QR.
- Demonstrate instability using SVD and minimum norm; study basis-size/noise trade-offs and alternative regularization.
- Verify forward computations with a distinct FV discretization and test limitations through input shape and parameter uncertainty.
- Publish executable source, raw data, figures, corrected derivations and quantitative verification rather than a result-only demonstration.

The 454 s sampled peak delay illustrates thermal response lag. J=8 is the best original seven-case flux result, not a universal optimum; repeated trials show J=10 has lowest tested mean at the baseline noise. Nonperiodic ramp test shows the Fourier assumption can fail and an affine-friendly regularizer can help. These are **case-specific insights gained**, not claims of scientific novelty. The independent FV comparison is numerical verification of the modeled PDE.

## Skills demonstrated
Thermofluid modeling; PDEs; Sturm–Liouville eigenfunctions; Green functions; inverse problems; numerical linear algebra; QR; SVD; regularization; finite-volume Crank–Nicolson; uncertainty and sensitivity analysis; MATLAB; Python/SciPy; data provenance and reproducible scientific visualization. The author reports Manim, AI narration and DaVinci Resolve for the completed cinematic visualization; those media/source files were not recovered here. AI-assisted analysis/code/documentation was used and should be acknowledged. Be prepared to explain and execute the implementation independently.

**Keywords:** inverse heat conduction, IHCP, transient heat transfer, ill-posedness, Volterra integral equation, Green function, Fourier basis, QR decomposition, SVD, Tikhonov, numerical verification, finite volume, Crank–Nicolson, sensor sensitivity, thermal science, MATLAB, Python, computational engineering.

## Public release
Use the staged public repository rather than uploading this whole source archive. Include the corrected report, data, code, verification, figures and optional presentation after permission checks. Keep the original academic submission, AI review and private drafts out of the public repo. Add the final video link only after publication; no link is invented here. Select a license only after confirming rights to share and license the code, data and course-derived materials.
