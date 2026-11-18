<!-- Guide and handoff documentation for LLMs/Codex to configure, run, and analyze SpheroidShellVegasModel in VegasJetFit. -->
# `SpheroidShellVegasModel` — Technical Handoff & LLM Execution Guide

This document provides the complete specification for running and analyzing the spheroidal wind-bubble conduction-wall model (`SpheroidShellVegasModel`) in `VegasJetFit`.

---

## 1. File Locations & Registration

* **Model Implementation:** `jetfit/models/spheroidShellVegas.py`
  * Class: `SpheroidShellVegasModel`
  * Native Numba/C++ `@gil_free` density callback: `spheroid_shell_medium_native`
  * Vectorized Python density helpers: `spheroid_shell_number_density_cm3`, `spheroid_shell_density_cgs`, `spheroid_bubble_radius`
* **Registered Entry Points:**
  * `jetfit/ampy.py` (`model_factory("SpheroidShellVegasModel")`)
  * `scripts/generate_postfit_products.py` (`MODEL_CLASS_MAP["SpheroidShellVegasModel"]`)
  * `scripts/build_mass_vs_time_products.py` (`MODEL_CLASS_MAP["SpheroidShellVegasModel"]`)
* **GRB Parameter Files:**
  * `jetfit/resources/grbs/<GRB>/parameters_spheroid.toml` (configured for all 18 GRB directories)

---

## 2. Physical & Mathematical Formulation

### A. Power-Law Structured Jet
`SpheroidShellVegasModel` uses the same `VegasAfterglow.PowerLawJet` setup as `Vegas_powerlaw.toml`:
* Fitted jet parameters: `E52` ($\log_{10} E_{\text{iso},52}$), `lf0` ($\log_{10}\Gamma_0$), `theta_c` (core half-opening angle [rad]), `theta_v` (viewing angle [rad])
* Fixed structure indices: `k_e = 2`, `k_g = 2`, `s = 4`
* Microphysics & cosmology: `eps_e`, `eps_b`, `p`, `hmf = 0.7`, `z`, `dL28`

### B. Spheroidal Bubble Wall Medium (Volume-Symmetric Method B)
We assume the relativistic blast wave decelerates and produces the afterglow inside the swept-up bubble wall before breaking out into the ambient ISM. Therefore, **no ambient ISM density ($n_{\text{ISM}}$) or shell thickness ($\epsilon$) is defined**.

1. **Axisymmetric Spheroid Midpoint Radius $R_\theta(\theta, q)$:**
   With polar semiaxis $c = R_{\text{bubble}}$ along the jet axis ($\theta = 0$) and equatorial semiaxis $a = R_{\text{bubble}} / q$ ($\theta = \pi/2$):
   $$R_\theta(\theta, q) = \frac{R_{\text{bubble}}}{\sqrt{\cos^2\theta + q^2\sin^2\theta}}$$
   * $q = 1$: spherical bubble
   * $q > 1$: prolate along the jet axis
   * $q < 1$: oblate

2. **Interior Cavity Floor:**
   The inner wind-bubble cavity number density is fixed to $10^{-4}$ of the wall density:
   $$n_{\text{inside}} = 10^{-4}\,n_{\text{bubble}}$$

3. **Volume-Symmetric Logistic Transition:**
   $$n(r, \theta) = n_{\text{inside}} + \frac{n_{\text{bubble}} - n_{\text{inside}}}{1 + \exp\!\left[-\frac{2\ln 9}{3\omega}\left(\left(\frac{r\sqrt{\cos^2\theta + q^2\sin^2\theta}}{R_{\text{bubble}}}\right)^3 - 1\right)\right]}$$
   $$\rho(r, \theta) = \text{hmf}\cdot m_p\,n(r, \theta)$$
   * **At $r \ll R_\theta(\theta, q)$:** $n(r, \theta) \to n_{\text{inside}} = 10^{-4}\,n_{\text{bubble}}$
   * **At $r = R_\theta(\theta, q)$:** the sigmoid equals $\frac{1}{2}$, so $n(R_\theta, \theta) = \frac{1 + 10^{-4}}{2}\,n_{\text{bubble}} \approx \frac{1}{2}n_{\text{bubble}}$
   * **At $r \gg R_\theta(\theta, q)$:** $n(r, \theta) \to n_{\text{bubble}}$
   * **Why $2\ln(9)$:** Ensures $\omega$ is the exact fractional $10\%\text{--}90\%$ rise width ($\frac{0.90}{0.10} = 9 \implies \Delta z = 2\ln 9$).
   * **Why $\left(r / R_\theta\right)^3 - 1$ and $3\omega$:** Because the spherical volume element along any ray $\theta$ is $r^2\,dr = \frac{1}{3}R_\theta^3\,d[(r/R_\theta)^3]$, writing the sigmoid in terms of $(r/R_\theta)^3 - 1 \approx 3(r/R_\theta - 1)$ makes the transition antisymmetric in volume. **Changing $\omega$ preserves the exact 3D enclosed mass along every angle $\theta$.** (Note: changing $q$ at fixed polar radius $R_{\text{bubble}}$ scales the cavity volume as $V_{\text{bubble}} = \frac{4\pi}{3}R_{\text{bubble}}^3 / q^2$.)

---

## 3. Model Parameters in `parameters_spheroid.toml`

Every `jetfit/resources/grbs/<GRB>/parameters_spheroid.toml` matches `Vegas_powerlaw.toml` with `(n017, k)` replaced by `(R_bubble, q, n_bubble, omega)`:

| Parameter | Scale in TOML | Passed to Model (`__init__`) | Description | Default Prior / Fixed Value |
| :--- | :--- | :--- | :--- | :--- |
| `E52` | `log` | linear ($E_{\text{iso}} / 10^{52}\text{ erg}$) | Isotropic-equivalent energy | Uniform `[-2.0, 4.0]` |
| `lf0` | `log` | linear ($\Gamma_0$) | Initial Lorentz factor | Uniform `[1.69, 3.0]` |
| `R_bubble` | `log` | linear ($\text{cm}$) | Polar midpoint radius at $\theta = 0$ | Uniform `[16.5, 19.5]` |
| `q` | `log` | linear ($c/a$) | Spheroid axis ratio | Uniform `[-1.0, 1.0]` |
| `n_bubble` | `log` | linear ($\text{cm}^{-3}$) | Swept-up bubble wall number density | Uniform `[-6.0, 6.0]` |
| `omega` | `linear` | linear (dimensionless) | Fractional $10\%\text{--}90\%$ transition width | Uniform `[0.001, 0.5]` |
| `hmf` | `linear` | linear | Hydrogen mass fraction | Fixed `0.7` |
| `eps_e` | `log` | linear ($\epsilon_e$) | Electron energy fraction | Uniform `[-6.0, 0.0]` |
| `eps_b` | `log` | linear ($\epsilon_B$) | Magnetic energy fraction | Uniform `[-6.0, 0.0]` |
| `p` | `linear` | linear ($p$) | Electron power-law index | Uniform `[2.0, 3.0]` |
| `k_e` | `linear` | linear | Jet energy angular slope | Fixed `2` |
| `k_g` | `linear` | linear | Jet Lorentz factor angular slope | Fixed `2` |
| `s` | `linear` | linear | Structured jet smoothing factor | Fixed `4` |
| `theta_c` | `linear` | linear ($\text{rad}$) | Jet half-opening core angle | Uniform `[0.0, 1.5]` |
| `theta_v` | `linear` | linear ($\text{rad}$) | Observer viewing angle | Uniform `[0.0, 1.5]` |
| `z` | `linear` | linear | Source redshift | Fixed per GRB |
| `dL28` | `linear` | linear ($d_L / 10^{28}\text{ cm}$) | Luminosity distance | Fixed per GRB |

*(Backwards-compatible parameter aliases accepted by `SpheroidShellVegasModel.__init__`: `Radius_bubble` / `R_wall` / `R_pole` for `R_bubble`, `w` for `omega`, `dl28` for `dL28`, and `rho_bubble` if specifying mass density in $\text{g cm}^{-3}$.)*

---

## 4. Running the Model

### A. Command-Line MCMC Run (`jetfit/run.py`)
```bash
python -m jetfit.run \
    --event 050525A \
    --model jetfit/resources/grbs/050525A/parameters_spheroid.toml \
    --obs jetfit/resources/grbs/050525A/050525A.csv \
    --mcmc jetfit/mcmc/settings.toml \
    --results results/050525A_spheroid
```

### B. Direct Python Instantiation & Diagnostics
```python
import numpy as np
from jetfit.models.spheroidShellVegas import SpheroidShellVegasModel

model = SpheroidShellVegasModel(
    E52=10**0.45,
    lf0=10**2.35,
    R_bubble=10**18.0,
    q=1.0,
    n_bubble=10**(-0.31),
    omega=0.1,
    hmf=0.7,
    eps_e=10**(-0.49),
    eps_b=10**(-0.41),
    p=2.22,
    k_e=2,
    k_g=2,
    s=4,
    theta_c=0.2,
    theta_v=0.0,
    z=0.606,
    dL28=1.135,
)

# Evaluate number density n(r, theta) [cm^-3], mass density rho(r, theta) [g cm^-3], and local slope k(r, theta)
r_grid = np.geomspace(1e16, 1e19, 200)
n_profile = model.number_density_cm3(r_grid, theta=0.0)
rho_profile = model.mass_density_cgs(r_grid, theta=0.0)
k_profile = model.local_k(r_grid, theta=0.0)
```
