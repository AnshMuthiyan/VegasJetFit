# Fork vs official VegasAfterglow synchrotron spectrum: bounded comparison for discussion

Prepared 24 December 2026 for the team's conversation with the VegasAfterglow developers. This is a
description, not a verdict: **neither convention is asserted to be correct.** The four-engine
measurements are preserved in `results/` (`spec_*.npy`, `spec_compare.py`, `dyn_compare.py`).

## What was compared

Four engines were built on one machine (GCC 13.3, Release, pybind11 2.13.6). Identical inputs: power-law
structured jet with 090424-like parameters, isotropic r^-k density, θv = 0.0039, z = 0.544, default
radiation settings, resolutions (0.15, 0.5, 15).

| Engine | Source |
|---|---|
| fork | `external/VegasAfterglow` (AnshVegas v2.0.1 fork, branch `codex/gs02-smoothing-v201`, commit eb288506, dirty tree) |
| official 2.0.1 | tag v2.0.1 |
| official 2.0.7 | tag v2.0.7 |
| official 2.0.8 | PyPI wheel (tag v2.0.8, includes the time-grid fix faaba870) |

## Measured

- **Dynamics and electron parameters, fork vs official 2.0.1:** identical. Γ(t), r(t), ν_m, ν_c, ν_a,
  I_ν,max and N_e agree to all printed digits in `details()`.
- **Flux, fork ÷ official 2.0.1:**

  | ν [Hz] | Ratio, all times 300 s – 3×10⁵ s |
  |---|---|
  | 10¹⁴–10¹⁸ (optical to X-ray) | 0.46–0.51 |
  | 10¹⁰ | 0.80 → 0.49 |

  Far from the breaks the ratio is close to ½; it departs from ½ near the breaks and in the
  self-absorbed radio.
- **Flux, official 2.0.1 ÷ official 2.0.8:** 1.02–1.16, growing with time (upstream physics changes
  between those releases; not examined further).
- **The fork's optional `smooth_fast_to_slow_transition`:** changes fluxes by ≤2.2% (z = 0.54) and up
  to 12% in early X-ray at z ≈ 6. It is not the source of the factor of 2.

## Where the two codes differ

Both evaluate `I_ν = I_ν,max × 2^{f(log₂ν)}` per cell. They differ in f:

- **Official (v2.0.1 line 71, v2.0.8 line 78, `src/radiation/smooth-power-law-syn.cpp`).**
  f = `log2_norm_ + log2_optical_thin(...)` with `log2_norm_ = 1/s`. Here `log2_optical_thin` subtracts
  `softplus(sΔβ(x − x_b))/s` at each break. At the peak break that term equals −1/s, so adding
  `log2_norm_` makes the smoothed curve pass through **I_ν,max at the break**. Far from the breaks the
  smoothed curve then lies 2^{1/s} (= 2 for s = 1) **above** the sharp broken power law normalised to
  I_ν,max.
- **Fork (`src/radiation/smooth-power-law-syn.cpp` line 93; "translated from the AMPy / JetFit
  SpectralFluxModel.evaluate() path used for Dylan Dutton's thesis workflow").**
  f = `−log2_sum(term1, term2)/s23`, a Granot & Sari (2002)-type sum of segments with no `log2_norm_`.
  Far from the breaks it equals the **sharp broken power law normalised to I_ν,max**. At the break it lies
  2^{−1/s} below I_ν,max.

These are two interpretations of I_ν,max:

1. the normalisation of the sharp asymptotes, as in Sari, Piran & Narayan (1998) F_ν,max and GS02's F_n
   (fork / AMPy);
2. the value the smoothed spectrum actually reaches at its peak (official).

For s = 1 they differ by exactly 2 away from the breaks, which matches the measured ≈0.47–0.50. The fork
also uses regime-dependent GS02 sharpness and a different self-absorption treatment, which accounts for
the departures from ½ near the breaks and at radio frequencies.

## What this does and does not establish

- It explains, to first order, why parameters fitted with the fork are about 2× too faint under 2.0.8.
- It does **not** show which convention matches the intended physics, the calibration behind published
  VegasAfterglow results, or the AMPy/JetFit thesis analyses.
- It does **not** predict how best-fit parameters will move after refitting. A uniform factor is largely
  absorbed by degenerate shifts in E, n, ε_e and ε_B, but the break-region and radio differences are not
  uniform.

## Questions for the developers

1. Is `log2_norm_ = 1/s` intended to make I_ν,max the **peak of the smoothed spectrum**? If so, is
   I_ν,max computed accordingly, rather than as the sharp-spectrum F_ν,max of Sari et al. 1998?
2. Have VegasAfterglow fluxes been validated against a sharp or GS02 reference for absolute
   normalisation away from the breaks?
3. Would they accept an option to choose the normalisation convention, or do they consider one of the
   two a bug?
4. Any concerns about the fork's regime-dependent sharpness (GS02 Table 2) compared with uniform s = 1?

## Reproduce

Build the four engines (`git worktree add ../v201 v2.0.1`, etc.; `build.sh <tree>`), then run for each
engine:

```
PYTHONPATH=<engine> python3.13 -P spec_compare.py
PYTHONPATH=<engine> python3.13 -P dyn_compare.py
```

Both scripts are in `reports/vegas208_verification/results/`.
