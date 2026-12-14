# Recovering hidden heat flux from internal temperature

**S. Sivasree — M.Tech Thermal Science, Mechanical Engineering, National Institute of Technology Calicut — ME6201E.** This summary follows the corrected Rev. 3 report and the actual archived MATLAB/Python implementations, with independent verification of the video metrics in `06_Verification`.

## Engineering motivation and problem definition

Transient thermal loading may be hard to measure at an exposed surface while internal temperature can be instrumented. The forward problem maps known heat input to temperature; the inverse problem estimates the unknown boundary loading from an internal sensor. Re-entry thermal protection provides motivation, but this is a synthetic linear one-dimensional slab, not external-flow CFD, an actual spacecraft material, or measured flight data. The unknown is the net inward conductive surface flux $q''(t)$ in W/m². The sensor response is simulated and corrupted with additive Gaussian noise.

## Governing equations and boundary conditions

For $0<x<L$ and $0<t\leq t_f$, Fourier conduction and energy conservation give

$$\rho c_p\,T_t=kT_{xx},\quad \alpha=k/(\rho c_p),\quad \theta=T-T_0.$$

$$\theta_t=\alpha\theta_{xx},\quad \theta(x,0)=0,\quad -k\theta_x(0,t)=q''(t),\quad \theta_x(L,t)=0.$$

Positive flux enters the slab; the rear is insulated. A point observation at $x_s$ gives $d_m=T_{obs}(\tau_m)-T_0=\theta(x_s,\tau_m)+\epsilon_m$. The physical model assumes homogeneous isotropic material, constant properties, no volumetric generation, no radiation coupling, no ablation, no contact resistance or sensor lag. The initially uniform temperature and adiabatic rear boundary are idealizations.

## Separation of variables and Green's function

Use $\theta_h=X(x)F(t)$ for the homogeneous Neumann operator. Then $X''+\mu X=0$, $F'+\alpha\mu F=0$, $X'(0)=X'(L)=0$. Integration by parts gives $\mu\int X^2 dx=\int(X')^2 dx\geq0$. The eigenfunctions are $X_0=1$, $\mu_0=0$, and $X_n=\cos(n\pi x/L)$, $\mu_n=(n\pi/L)^2$, $n\geq1$. Norms: $N_0=L$, $N_n=L/2$. For $t>s$:

$$G(x,t;\xi,s)=\frac1L+\frac2L\sum_{n=1}^\infty X_n(x)X_n(\xi)e^{-\beta_n(t-s)},\qquad \beta_n=\alpha\mu_n.$$

Expand $\theta=\sum a_n(t)X_n(x)$ and project the PDE. Twice integrating by parts retains the hot-face boundary term:

$$N_n\dot a_n+\beta_nN_na_n=(\alpha/k)X_n(0)q''(t),\quad a_n(0)=0.$$

Solving and summing yields $\theta(x,t)=\int_0^t K_x(t-s)q''(s)ds$, where

$$K_x(v)=\frac{1}{\rho c_pL}\left[1+2\sum_{n=1}^{\infty}\cos(n\pi x/L)e^{-\beta_n v}\right],\quad v>0.$$

The constant mode must be retained: $\rho c_pL\bar\theta(t)=\int_0^t q''(s)ds$. The kernel at the heated boundary has an integrable short-time singularity, while at the interior sensor the exact kernel tends to zero at zero elapsed time.

## Inverse integral formulation and stability

At the sensor, $d(t)=\int_0^tK_{x_s}(t-s)q''(s)ds$. This is first-kind Volterra convolution; extending its kernel by zero for future input gives first-kind Fredholm form on a fixed square. With unweighted real $L^2(0,t_f)$ inner products, $(\mathcal K^*z)(s)=\int_s^{t_f}K_{x_s}(t-s)z(t)dt$. The kernel is bounded at positive sensor depth and square-integrable on the finite square, so the operator is Hilbert–Schmidt and compact. The exact heat kernel has support beginning at zero; Titchmarsh's theorem gives injectivity on the finite causal interval. Time reversal gives adjoint injectivity. The range is dense and not closed, and its inverse on that range is unbounded. Exact compatible data are unique; noise need not be in the range. Orthogonality to the adjoint null space is necessary but vacuous here; the second-kind Fredholm alternative is not an existence or stability guarantee for this first-kind problem. No separate adjoint PDE solver is implemented.

## Numerical discretization: correction to the report

Flux is constant in bins $(e_{j-1},e_j]$ of width 2 s and temperature is sampled at $\tau_m$ every 5 s. Let $u_+=\max(u,0)$. The integrated, mode-truncated step response is

$$S_x(u)=\frac{u_++2\sum_{n=1}^{N_g}\frac{\cos(n\pi x/L)}{\beta_n}(1-e^{-\beta_nu_+})}{\rho c_pL}.$$

$$A_{mj}=S_{x_s}(\tau_m-e_{j-1})-S_{x_s}(\tau_m-e_j),\qquad d=Aq+\epsilon.$$

This handles partial elapsed bins, e.g. at 5 s only half of the 4–6 s bin has elapsed. Future bins have zero response. The matrix is 360×900, not square Toeplitz; the original assignment equations 26–29 described a matched-grid special case. `Matcode.m` already used the corrected formula. The finite mode truncation is a numerical approximation to the continuous kernel. The synthetic forward data use 0.5 s bins and 600 modes, while the inverse uses 2 s bins and 200 modes. The two archived depth–time fields both use 2 s bins and respectively 600/200 modes (not the same time grid as the synthetic sensor forward generation).

## Fourier reduced basis and least squares

$$q_j\approx c_0+\sum_{h=1}^J[a_h\cos(2\pi ht_j^*/t_f)+b_h\sin(2\pi ht_j^*/t_f)],\quad q=\Phi c.$$

$t_j^*$ is the bin midpoint. The coefficient vector has $p=2J+1$ entries. $B=A\Phi$ and $\hat c=\arg\min_c\|Bc-d\|_2^2$. The normal equations are $B^TB\hat c=B^Td$, but the implementation uses thin QR $B=QR$, $R\hat c=Q^Td$, avoiding explicit normal equations; $\hat q=\Phi\hat c$. A transpose under the Euclidean inner product is not a separate PDE adjoint solve. Restricting the basis is implicit regularization / dimensional reduction: it reduces variance at the expense of bias, with periodic compatibility built into the continuous Fourier representation.

## Conditioning, explicit regularization and extensions

For $A=U\Sigma V^T$, the minimum-norm estimate is $A^\dagger d=\sum_i v_i(u_i^Td)/\sigma_i$ over retained singular values. The actual matrix has rank 360, nullity 540 and nonzero spectrum ratio 5299.89. This ratio is not a claim of unique solvability of the full underdetermined system. Thermal diffusion smooths high-frequency forcing, so small singular values amplify noise. The SVD and Picard diagnostics expose this.

The later Python extension explicitly solves scaled Tikhonov problems. Define $z=q/q_p$, $y=d/T_r$, $\bar A=Aq_p/T_r$, $T_r=\max(T_{clean}-T_0)$. Minimize $\|\bar A z-y\|_2^2+\lambda^2\|Dz\|_2^2$. Compare $D=I$ and unscaled second differences $D_2$ on uniform bins. The latter favors affine signals. The augmented least-squares solution avoids normal equations; the zeroth-order sweep uses the SVD filter. Select the tested parameter nearest the scaled discrepancy target $\sigma_T\sqrt{M}/T_r$, not by minimizing true flux error or by claiming L-curve corner selection. The original MATLAB assignment did **not** implement explicit Tikhonov; the later Python extension did. MATLAB independently recomputed baseline, SVD and minimum norm; other extended-study figures were rendered from Python CSVs.

## Material properties, input and simulation settings

| Parameter | Value |
|---|---:|
| Slab thickness $L$ | 0.050 m |
| Sensor depth $x_s$ | 0.008 m |
| Conductivity $k$ | 1.5 W/(m K) |
| Density $\rho$ | 1800 kg/m³ |
| Specific heat $c_p$ | 900 J/(kg K) |
| Diffusivity $\alpha$ | 9.259259×10⁻⁷ m²/s |
| Initial temperature | 300 K |
| Duration | 1800 s |
| Analytic peak $q_p$ | 32125 W/m² |
| Forward step / modes | 0.5 s / 600 |
| Inverse step / modes | 2 s / 200 |
| Observations | every 5 s, 360 values |
| Gaussian noise SD | 0.25 K |
| MATLAB RNG | seed 7, twister |
| Selected baseline | J=4, p=9 |

No named thermal protection material is assigned. For $u=t/t_f$, $q_\star''=q_p(729/16)u^2(1-u)^4$. Its derivative vanishes at $u=1/3$ (peak 600 s). The sampled 2 s midpoint grid peaks at 601 s. Integrated energy is about 25.092 MJ/m²; final equilibrium mean rise is about 309.777 K. The sensor does not have to equal the mean at the final finite time.

## Numerical results and basis selection

The independently recalculated baseline results (same archived observations) are:

| J | Coefficients | Sensor RMSE (K) | Relative flux error (%) |
|---:|---:|---:|---:|
| 1 | 3 | 10.896714 | 12.095019 |
| 2 | 5 | 2.607255 | 3.909688 |
| 3 | 7 | 0.916670 | 1.765995 |
| 4 | 9 | 0.459614 | 0.964524 |
| 6 | 13 | 0.276116 | 0.396132 |
| 8 | 17 | 0.250863 | 0.249605 |
| 12 | 25 | 0.243970 | 0.320274 |

$E_q=100\|\hat q-q_\star\|_2/\|q_\star\|_2$ uses known synthetic flux. Sensor RMSE compares predicted and noisy observations. The J=4 full-field RMSE is separately $\sqrt{\operatorname{mean}[(T_{fieldHat}-T_{field})^2]}=0.289783$ K across 81×901 sampled points; the J=4 sensor RMSE is 0.459614 K against noise and 0.390750 K against clean data. Field max discrepancy is 2.43145 K. The sampled peak delay is 1055−601=454 s; analytic-peak reference gives 455 s. Peak clean sensor temperature is 716.414 K. The low J=4 error is specific to this smooth synthetic pulse. A small negative tail is retained as an approximation artifact.

Among the original seven tested J values, J=8 has minimum true-flux error, while J=12 minimizes sensor residual. That does not establish the global optimum. The later 200-trial paired Gaussian noise study tests J=1,2,3,4,6,8,10,12,16,20,30 and noise levels 0, 0.25 K, 0.1/0.5/1/2/5% of peak clean temperature rise. It finds J=10 gives the lowest tested mean at 0.25 K (0.2198%), with fewer terms preferred at higher noise. Percentile bands are empirical trial intervals, not confidence intervals on the mean. True-error selection is an oracle diagnostic in synthetic tests; in practice only the data discrepancy/noise model may be available.

## Extended computational findings (previous executed Python studies)

| Study | Archived result |
|---|---|
| Minimum norm, clean / noisy | 0.008754% / 71.5058% flux error; rechecked in this audit |
| Fourier J=8 on archived noisy data | 0.249605%; rechecked |
| Zeroth-order Tikhonov | scaled lambda 0.0125893; 1.25420% flux error; sensor RMSE 0.247253 K |
| Second-difference Tikhonov | scaled lambda 10; 0.315559% error; RMSE 0.246426 K |
| Independent FV | 800 cells, dt=0.125 s; max sensor discrepancy 0.000155288 K; RMSE 0.000093024 K; J=8 with archived noise 0.249607% |
| Equal-energy nonperiodic ramp | J=8 11.83146%; D2 Tikhonov 0.23931%; matched-model test favoring affine penalty |
| Parameter mismatch | ±0.5 mm depth ≈2.34–2.39%; ±5% conductivity ≈1.79–1.85%; baseline clean J=8 ≈0.205% |

The FV code is cell-centered Crank–Nicolson with prescribed hot-face flux and insulated rear face; space and time are jointly refined (100/200/400/800 cells; 1/0.5/0.25/0.125 s). This is a different discretization of the same PDE, not independent experimental physics. Monte Carlo and parameter sweeps are archived results with actual executable Python code; the six video claims and baseline fields were independently rerun in this packaging audit. Low measurement residual alone does not guarantee a reliable recovered flux. The ramp reveals Fourier periodicity limitations; deeper sensors lose more information, and model errors can dominate measurement noise.

## Comparison with published literature

Carslaw & Jaeger supplies the classical conduction context; Beck et al. and Hansen supply inverse-problem and numerical regularization background. Kumar & Mahulikar (2016), DOI [10.1016/j.applthermaleng.2016.04.100](https://doi.org/10.1016/j.applthermaleng.2016.04.100), concerns aero-thermal heating and thermal protection response of a reusable launch vehicle. In contrast, this project estimates a prescribed synthetic **net** flux in a single-layer homogeneous slab from an ideal embedded sensor. It is a controlled educational computational investigation rather than a replication or quantitative benchmark of the published vehicle analysis. Fernandes et al. (2015) is an original-assignment transfer-function reference, not an independently reproduced comparator. Bibliographic links and verification limits are in `01_Documentation/REFERENCES.md` (staged `docs/REFERENCES.md`). No third-party numerical accuracy or physical validation is claimed.

## Assumptions, limitations and future research

No real sensor or flight data, no multi-dimensional flow, real material identification, ablation, pyrolysis, radiation coupling, nonlinear properties, or sensor dynamics. Net conducted flux differs from absorbed surface heating. If radiation is the only separate loss, $q_{abs}=q_{net}+\epsilon\sigma_{SB}(T_s^4-T_{sur}^4)$ can be post-processed using reconstructed surface temperature, subject to assumed emissivity and surroundings; no radiation-coupled computation or experimental inference is claimed. If incident heating is parameterized directly or other mechanisms matter, additional modeling is required. The original and inverse Green methods share a model; independent FV reduces same-discretization risk but does not remove model uncertainty. Separate inverse-grid/mode convergence, more diverse sharp inputs, noise correlations, sensor lag and uncertainty, real data, constrained positivity where physically justified, and sequential/real-time methods remain research directions. The study does not invent a new inverse algorithm.

## Reproduce and audit

Run `python prepare_public_repo.py` from package root and follow `02_MATLAB_Source/RUN_INSTRUCTIONS.md`. Preserve the archived data. Original MATLAB source executes forward generation/QR; Python executes extensions; final MATLAB export script reproduces baseline/SVD and renders extended CSVs. `06_Verification/verify_baseline.py` (staged `verification/verify_baseline.py`) independently recomputes QR, singular spectrum, both temperature fields and video metrics. The full report source and MATLAB exports are retained. AI-assisted review, implementation extensions, documentation and narration were used; understand and review the artifacts before representing them publicly. Cite the final corrected Rev. 3 report, not the original academic submission.
