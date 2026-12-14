
# Recovering Hidden Heat Flux

### Inverse Heat Conduction | Computational Thermal Engineering

**S. Sivasree**  
Mechanical & Computational Engineer  
M.Tech Thermal Science — National Institute of Technology Calicut

---

Can an unknown surface heat load be reconstructed using temperature measurements from a single sensor embedded inside a solid?

This project investigates that challenge through mathematical modelling, numerical computation, inverse methods and independent solver verification.

![Inverse heat flux reconstruction](matlab_figures/inversion.png)

## Key Results

| Engineering metric | Result |
| :--- | ---: |
| Heat flux reconstruction error — J = 4 | 0.9645% |
| Heat flux reconstruction error — J = 8 | 0.2496% |
| Full temperature-field RMSE — J = 4 | 0.290 K |
| Sampled thermal response peak delay | 454 s |
| Unrestricted inversion error with noise | 71.51% |
| Second-difference Tikhonov error | 0.3156% |

Results are specific to the stated synthetic case and noise realization.

## 01 — Engineering Challenge

Direct measurement of transient surface heat flux can be difficult in high-temperature engineering environments.

This study investigates whether internal temperature measurements can be used to estimate unknown surface heating.

Potential application areas include:

- Thermal protection systems
- Aerospace thermal diagnostics
- Industrial thermal monitoring
- Transient heat transfer analysis
- Inverse thermal instrumentation

The computational model consists of a homogeneous, one-dimensional slab with an embedded temperature sensor and an insulated rear surface.

## 02 — Scientific Visualization


### Watch the Scientific Showcase

[**Watch / Download the Project Video**](https://github.com/Sivasree107/Inverse_heat_conduction/releases/latest)

A cinematic scientific visualization of transient heat conduction, inverse reconstruction and numerical analysis, developed using Manim, MATLAB numerical results, AI narration and DaVinci Resolve.

## 03 — Computational Methodology

```mermaid
flowchart TD
    A[Physical heat conduction model] --> B[Separation of variables]
    B --> C[Green's function formulation]
    C --> D[Inverse integral equation]
    D --> E[Response matrix discretization]
    E --> F[Fourier reduced-basis representation]
    F --> G[QR least-squares reconstruction]
    G --> H[Numerical verification]
    H --> I[Stability and uncertainty analysis]
```

The mathematical framework combines:

- Transient heat conduction
- Sturm-Liouville eigenfunction expansion
- Green's functions
- First-kind Volterra integral equations
- Adjoint operator theory
- Fourier basis approximation
- QR decomposition
- Singular value decomposition
- Tikhonov regularization

## 04 — Numerical Investigation

### Thermal Response

![Sensor temperature response](matlab_figures/sensor.png)

The internal temperature response exhibits a delay relative to the applied surface heat flux because of transient heat diffusion.

### Transient Temperature Field

![Transient temperature field](matlab_figures/thermal_field.png)

The reconstructed boundary heat flux is used to recover the temperature distribution throughout the slab.

### Numerical Conditioning

![Singular value spectrum](matlab_figures/spectrum.png)

Thermal diffusion attenuates rapidly varying information, making unrestricted inverse reconstruction sensitive to measurement noise.

The extended numerical investigation examines:

- Singular value decay
- Noise amplification
- Fourier basis selection
- Monte Carlo uncertainty analysis
- Explicit Tikhonov regularization
- Nonperiodic heat flux reconstruction
- Independent finite-volume verification

### Sensor Position Sensitivity

![Sensor depth sensitivity](matlab_figures/sensor_depth.png)

The investigation also considers the influence of sensor location on reconstruction reliability, connecting numerical stability to practical engineering instrumentation.

## 05 — Verification and Reproducibility

The original MATLAB baseline was independently reproduced using Python.

The extended investigation includes an independent Crank-Nicolson finite-volume forward solver and repeated-noise sensitivity studies.

| Verification activity | Status |
| :--- | :--- |
| Original MATLAB numerical reconstruction | Completed |
| Independent Python reproduction | Completed |
| Singular value analysis | Completed |
| Monte Carlo noise investigation | Completed |
| Tikhonov regularization study | Completed |
| Independent finite-volume verification | Completed |
| Experimental validation | Not performed |

The original MATLAB implementation and numerical datasets are preserved.

Extended numerical experiments were performed in Python, with scientific figures subsequently exported through MATLAB.

### Repository Resources

| Resource | Location |
| :--- | :--- |
| Mathematical report and documentation | [docs](docs/) |
| MATLAB and Python source code | [src](src/) |
| Original numerical datasets | [data](data/) |
| Extended numerical results | [results](results/) |
| Scientific figures | [matlab_figures](matlab_figures/) |
| Independent verification | [verification](verification/) |

### Running the MATLAB baseline

From the repository root, execute:

```matlab
run('src/baseline.m')
```

To regenerate the scientific figures:

```matlab
generate_figures
```

### Python environment

```bash
python -m pip install -r requirements.txt
```

Refer to the accompanying technical documentation and source files for the extended numerical workflow.

## 06 — Assumptions and Limitations

- One-dimensional homogeneous slab.
- Constant thermophysical properties.
- Perfectly insulated rear boundary.
- Synthetic temperature observations.
- Net conducted heat flux rather than incident aerodynamic heating.
- No ablation or coupled radiation model.
- Fourier reconstruction is sensitive to the chosen basis and heat flux profile.

This project represents a controlled computational engineering investigation, not an experimentally validated spacecraft re-entry simulation or a novel inverse algorithm.

The portfolio extension includes AI-assisted analysis and code development.

## 07 — Engineering Competencies

| Domain | Demonstrated capabilities |
| :--- | :--- |
| Thermal Engineering | Transient conduction and thermal diagnostics |
| Applied Mathematics | Eigenfunctions, integral operators and inverse problems |
| Numerical Methods | QR, SVD and regularization |
| Computational Engineering | Finite-volume methods and solver verification |
| Scientific Computing | MATLAB and Python |
| Engineering Communication | Technical documentation and scientific visualization |

## 08 — About the Engineer

**S. Sivasree**

Mechanical & Computational Engineer  
M.Tech Thermal Science  
Department of Mechanical Engineering  
National Institute of Technology Calicut

My engineering interests span mechanical design, product development, thermal-fluid sciences, CFD and scientific computing.

I am interested in engineering collaborations and freelance opportunities involving mechanical design, CAD modelling, fabrication-oriented product development and computational analysis.

[View my engineering portfolio](https://github.com/Sivasree107)

---

*Engineering through design, physics and computation.*
