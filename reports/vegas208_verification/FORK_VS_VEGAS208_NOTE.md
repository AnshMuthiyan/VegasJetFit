# Why the historical fork and VegasAfterglow 2.0.8 differ by about a factor of two

Technical note for the team, 23 December 2026. Bounded investigation: four engines were built from source on
one machine and compared on identical inputs: the repository's vendored fork (`external/VegasAfterglow`, based
on v2.0.1), official v2.0.1, v2.0.7, and v2.0.8 (the PyPI wheel). The full engine was not re-verified.

## Result

At fixed parameters the fork's optical and X-ray fluxes are **0.46–0.51 × official v2.0.1** at every time tested
(60 s to 3×10⁵ s), while the fork's and official v2.0.1's blast-wave dynamics and electron parameters are
**identical**. So the factor of two comes from the **fork's synchrotron spectrum**, not from upstream changes
after 2.0.1. Upstream changes from 2.0.1 to 2.0.8 add a smaller, time-growing difference: official 2.0.1 is
2–16% brighter than 2.0.8 on the same fixture.

Most likely cause: **a different spectral normalization convention**.

- Official VegasAfterglow (`src/radiation/smooth-power-law-syn.cpp`: v2.0.1 line 71, v2.0.8 line 78) adds
  `log2_norm_ = 1/s` to the smoothed spectrum. The smoothed curve therefore passes through `I_nu_max` at the
  peak break, and its power-law asymptotes lie 2^(1/s) above the sharp broken power law, i.e. ×2 for the default
  s = 1.
- The fork replaces this with the AMPy / Dutton (2025) Granot & Sari (2002) form (`fork …/smooth-power-law-syn.cpp`
  line 93, `log2_flux = -log2_sum(term1, term2) / s23`) with no such term. Its asymptotes equal the sharp
  spectrum normalized by `I_nu_max`, and its peak lies 2^(-1/s) below `I_nu_max`.
- With identical `I_nu_max`, `nu_m`, `nu_c`, `nu_a` (checked in `details()`), these two conventions differ by
  close to 2 away from the breaks. That matches the measured 0.46–0.51. The residual departures and the radio
  difference (fork ×0.49–0.80 at 10 GHz, and very different at 1 GHz below the self-absorption break) come from
  the fork's regime-dependent GS02 sharpness and its different self-absorption treatment.

Neither convention is obviously a bug. They interpret `I_nu_max` differently: the sharp-spectrum peak flux
(Sari, Piran & Narayan 1998; GS02's asymptotic normalization) versus the value of the smoothed spectrum at the
break. The team, and probably the VegasAfterglow developers, should agree on which is intended, because it
shifts fluxes by 2× at fixed physical parameters.

## Items checked

| Possible source | Finding |
|---|---|
| Flux and energy normalization | **Main cause.** Spectral normalization convention above. Energy input identical: same `E_iso`, `Gamma0` and profile go to both engines; dynamics `Gamma(t)`, `r(t)` agree exactly between fork and official 2.0.1. |
| Units and reference frames | Same: both return erg s⁻¹ cm⁻² Hz⁻¹ for observer-frame t [s] and ν [Hz]; JetFit converts both identically. `t_src`/`t_obs` conventions unchanged. |
| Parameter transformations | Same JetFit code (`jet_energy.resolve_e_iso52`, `resolve_gamma0_axis`) on both branches; the adapter diff touches only the medium isotropy flag and Radiation keywords. |
| Adapter changes | `Medium(..., isotropic=True)` changes the solver branch; on 2.0.8 both branches agree (time-grid fix). Dropped `smooth_fast_to_slow_transition`: ≤2.2% X-ray at z = 0.54, ≤12% early X-ray at z = 6.3, 0 after 10⁵ s (fork, standalone). Dropped `cmb_cooling`: ≤0.03% at z ≤ 6.3. |
| Radiation and dynamics settings | Defaults identical (`xi_e = 1`, no SSC/KN, no reverse shock, `rtol` default). Upstream 2.0.2–2.0.8 changed the dynamics (wind start state, cooling-break 8π fix, energy-conserving start): Γ, r differ by ~1–8% and late-time `N_e`/`nu_m` by up to ~10× in an ISM test. This produces the 2–16% (2.0.1 vs 2.0.8) difference, growing with time. |
| Numerical defaults | Same resolutions (from config) and tolerances. The time-grid defect (fork only) is separate: about 104 lnL for 090424 (see the verification report). |
| Spectral prescription | Fork: AMPy/Dutton GS02 regime-blended smoothing, normalization as above. 2.0.5–2.0.6 briefly had GS02 sharpness upstream; 2.0.7/2.0.8 returned to uniform s = 1. The JetFit "DylanSpectrum" classes running on 2.0.8 therefore no longer evaluate the Dylan spectrum. |

Measured ratios (power-law jet with 090424-like parameters, isotropic radial density, θv = 0.0039, z = 0.544):

| ν [Hz] | fork / official 2.0.1, t = 300 s … 3×10⁵ s | official 2.0.1 / 2.0.8 |
|---|---|---|
| 1e10 | 0.80, 0.55, 0.51, 0.49 | 1.02–1.09 |
| 1e14 | 0.50, 0.48, 0.49, 0.49 | 1.02–1.16 |
| 5e14 | 0.49, 0.48, 0.49, 0.49 | 1.04–1.16 |
| 1e16 | 0.48, 0.47, 0.47, 0.47 | 1.07–1.16 |
| 1e18 | 0.46, 0.46, 0.46, 0.46 | 1.07–1.15 |

## What this does and does not establish

- The 090424 fixed-parameter likelihood drop on moving to 2.0.8 (median −3,469 over 10 saved seeds) is
  explained to first order by this factor of two. The seeds were fitted with the fork's half-normalized spectrum.
- **It does not establish how best-fit parameters or posteriors will change.** A uniform flux factor is largely
  absorbed by correlated shifts in E, n, ε_e and ε_B, but the radio and break-region differences and the
  upstream dynamics changes are not uniform. Only refits measure the consequence.
- Fits made with the fork and fits made with 2.0.8 must not be compared parameter by parameter until both
  are refitted with one engine.

## Decisions to raise

1. Which spectral normalization does the team intend: sharp-asymptote (fork/AMPy/GS02) or smoothed-peak
   (official VegasAfterglow)? Recommend asking the VegasAfterglow developers which interpretation of
   `I_nu_max` the official code intends, and recording the answer in the model documentation.
2. Should the "DylanSpectrum" model names stay in use on 2.0.8, where the Dylan spectrum is not implemented?
   Recommend keeping them working but labelling them in run metadata as "official VegasAfterglow spectrum";
   this is done in this branch via the recorded `vegas_radiation_options`.

Scripts: `reports/vegas208_verification/results/` (`spec_*.npy` and the commands in the release report).
