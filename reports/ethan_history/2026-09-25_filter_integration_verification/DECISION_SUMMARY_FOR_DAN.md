# Filter Integration / Absorption Model — Decisions Requiring Project Input

Prepared 2026-09-25 from the forensic validation of the filter-integration change set. The details and evidence for every number here are in `FILTER_INTEGRATION_TECHNICAL_NOTE.md` (same folder).

## Current implementation status

These things are already established.

- **The infrastructure exists and is switchable.** Photon-weighted band integration exists for the eight bundled response curves: six Swift/UVOT and two HST/WFC3. It is off by default and switched on with `--bandpass-integration verified`.
- **It has been tested against a dense reference.** The production integrator was compared with an independent dense numerical integration: 10,852 convergence cases, plus a restored set of harder cases (see "Numerical integration status" below).
- **The real data were audited.** Every GRB event/filter pair in the repository was checked, with the redshift criterion and response-curve provenance recomputed independently.
- **The hydrogen implementation was examined independently.** The Trotter-IGM-inside-a-filter code was checked against a hand calculation from Trotter's equations. The outcome was that the uploaded code and the modified code implement two different readings of the thesis. Neither contains an arithmetic error.
- **The response conventions were audited.** This covers the UVOT effective-area files, the HST SVO files, the Bessell (1990) convention, and file checksums.

What remains is mainly **model definition**, not basic implementation. The scientific model is **not complete** until the four decisions below are made, because each changes predicted fluxes by more than the 0.1% integration target.

## Decision 1 — Synthetic-photometry weighting convention

**Trotter (2011).** Eq. 3.47 (§3.5.2, p. 154) averages the model over each filter as

  F_mod = Σ_k F_ν(ν_k) · f_n(ν_k)

on points ν_k spaced **evenly in linear frequency**. Here f_n is the normalized filter transmission times the telescope/instrument response. That is a frequency-uniform average:

  ⟨F_ν⟩ = ∫F_ν f(ν) dν / ∫f(ν) dν

**Current repository.** It uses the photon-counting, AB-equivalent mean (team decision of 2026-09-13; this predates the current work):

  ⟨F_ν⟩ = ∫ F_ν(λ) R(λ) dλ/λ / ∫ R(λ) dλ/λ

Here R(λ) is the ordinary response (effective area or throughput). This follows from counts C ∝ ∫F_λ R λ/(hc) dλ with F_λ = F_ν c/λ².

**Measured consequence.** On the real event/band pairs, using 090424's dust parameters, the two averages differ by:

- **−7.9% to +5.8%** on the UV bands (with dust);
- −0.1% to −1.5% without dust.

Neither convention is presented here as better.

**Caveat about the response-curve convention.** The measured difference assumes Eq. 3.47 is applied to the same ordinary R(λ) curves the repository stores. If Trotter's f_n were instead energy-counter (λ-weighted) curves, as Bessell's tabulated passbands are, then Eq. 3.47 would reduce algebraically to the photon-counting mean, and the two conventions would agree. The thesis does not state which kind of f_n was used. *(This caveat is an inference from the algebra, not something established from Trotter's code or data.)*

**Question for Dan:** Which weighting convention should AMPy/JetFit use as the project's intended synthetic-photometry convention?

## Decision 2 — Where does the IGM attenuation apply inside a filter?

This decision only matters when the `trotter2011` IGM model is selected. No event in the repository currently selects it.

**Uploaded code.** If any part of the filter overlaps the Lyα forest window [911.8(1+z), 1215.67(1+z)) Å, the single per-filter Trotter transmission T_f multiplies **every wavelength of the filter**, including the flux redward of observed Lyα.

**Modified code.** T_f multiplies **only the wavelengths inside the forest window**. Flux redward of observed Lyα is left unattenuated.

**What Trotter says** (§3.4.2, pp. 144–146):
- z_f and Δz_f are computed "from the portion of the filter that is blueward of Lyα and redward of the Lyman limit".
- Then: "the IGM model flux deficit **for filter f** is" Eq. 3.46.

The passage defines *where z_f comes from*. It does not state whether the deficit applies to the whole filter's flux or only to the forest part. My earlier report called the uploaded behaviour a bug and cited this passage as the justification. **That was too strong.** The cited passage does not mandate the forest-only reading.

The status now: the forest-only version is the physically motivated reading (the forest cannot absorb redward of Lyα). The whole-filter version is the literal "deficit for filter f" reading. They are **competing interpretations**, and the evidence available does not resolve which one Trotter intended.

**Size of the difference**, for filters that straddle observed Lyα:
- 4.4% for UVOT u at z = 1.85;
- up to 70.7% for F775W at z = 5.29.

Each code matches an independent hand calculation of its own reading to ≤ 10⁻⁶.

**Question for Dan:** Should the IGM attenuation apply only over the part of the response the forest physically affects, or should Trotter's filter-level deficit be applied to the whole filter, as in the uploaded code?

## Decision 3 — Per-filter IGM factor vs continuous, wavelength-dependent IGM

This is separate from Decision 2.

**Per-filter (Trotter's prescription; repository option `trotter2011`).**
- One transmission per filter from Eq. 3.46, evaluated at that filter's response-weighted mean absorber redshift z_f, with a per-filter scatter term δ_f (Eq. 3.45).
- Implemented in `jetfit/models/trotter_lyman_alpha.py` and `jetfit/core/hydrogen_absorption.py`.
- z_f and Δz_f must be supplied in the configuration. No code computes them yet, and no event configures them.

**Continuous alternative.**
- The same Eq. 3.46 relation evaluated at each wavelength's own absorber redshift, z_abs = λ/1215.67 Å − 1 (Δz = 0.15). This is how the thesis's Fig. 3.24 spectra are drawn.
- It exists **only in the audit script** `scripts/compare_trotter_lamb_reichart.py`, not in production.
- The repository's other IGM option, `inoue2014`, is also wavelength-resolved, but it is a different physical model and was not part of this comparison.

**Why they differ.** Transmission is a double exponential in redshift, so the transmission at the mean redshift is not the mean transmission across a wide forest window.

**Largest difference observed:** about **9.4%** (F775W at z = 7).

**Question for Dan:** Should the project keep Trotter's per-filter IGM treatment, or use a continuously wavelength-dependent treatment?

## Decision 4 — Hydrogen-off / dust-only configurations

**Finding.** With hydrogen absorption disabled, about **58% of the modeled 140506A UVW2 flux comes from below the rest-frame Lyman limit** (912 Å). This uses 090424's dust parameters as an example. Other affected pairs: 080413B UVW1 29%, UVM2 28%; 160131A UVW1 14%; 080319B UVW1 11%.

**Why it happens.** This follows from the current configuration and is not automatically a code defect:
- the Trotter dust law is deliberately set to 1 blueward of rest 912 Å (x > 10.97 µm⁻¹);
- both hydrogen models default to `none`;
- the only event that sets them explicitly (090424) sets them to `none`.

For context: Trotter states that total absorption is assumed blueward of the Lyman limit (p. 101; §3.4.1, p. 137).

**Question for Dan:** Is hydrogen-off meant as a diagnostic / model-comparison configuration, or should production GRB fits include hydrogen absorption by default where it applies physically?

## Numerical integration status

- **The earlier "0 of 10,852 cases above 0.1%" claim was too broad.** The test harness marked every kinked test spectrum as `sharp`, which routes it to full-resolution evaluation. It left out an earlier hard-kink case that was not flagged.
- **Hard kinks that are not flagged exceed 0.1%.** With those cases included, **204 of 1,920** exceed 0.1%, with a maximum of **≈0.76%**. For some of these cases the new cubic interpolation is worse than the old linear one.
- **The production spectra tested appear smooth.** The only known kinked model (`boosted`) flags itself.
- **090424 with the real VegasAfterglow spectrum:** the default 16-node result agreed with the full-curve calculation to **6.5×10⁻⁷**.
- **The 52 event/filter pairs that use production integration:** the old implementation reached **2.04%** error; the new one was within **0.0013%**.
- **All 331 current data points** tested have band transmission **T ≥ 0.068**. So the heavily absorbed regime, which cannot be certified, is not present in current data under the assumptions tested.

This supports the current implementation **for the production spectra tested**. It does **not** establish a universal 0.1% guarantee for arbitrary non-smooth spectra. The code routes a spectrum to the exact path only if its model declares `sharp = True`; it does not detect kinks itself.

## Bottom line

### What is already established

- The integrator follows the photon-counting mathematics as written, and has an exact legacy mode: with four environment variables, the uploaded results are reproduced bit-for-bit, including the full 090424 likelihood.
- For smooth spectra and self-declared sharp models, the default integrator agrees with an independent dense reference to ≤ 3.3×10⁻⁴ (T ≥ 10⁻⁴). On real 090424 posterior samples it changes the log-likelihood by ≤ 2.5×10⁻⁶ relative to full-curve evaluation.
- All eight bundled response files match their recorded checksums, units and conventions.
- Instrument provenance for the generic-label data points (88 campaign pairs) is not recorded anywhere in the repository, its 216-commit history, or the local checkout.
- The two 220101A HST points exist in the data file as F775W/F125W, but those rows are excluded (`Include = 0`). Identical copies labelled i/J are the ones used.
- One pre-existing regression test (`test_ccm_source_dust…`) now fails. Its expected value encodes the old integrator's 0.8% error; the new value agrees with the dense reference to 6.5×10⁻⁶.

### What Dan needs to decide

1. The weighting convention: photon-counting mean or Trotter Eq. 3.47.
2. Where the IGM factor applies: forest part only, or the whole filter.
3. Per-filter vs continuous IGM.
4. Whether hydrogen-off is intended for production fits.

Other open definitional items with no effect on current default fits are listed in the Technical Note, §19. These are:
- the definition of "crosses 3.3 µm⁻¹";
- the policy for generic labels;
- how the host term is defined;
- which 220101A rows to include;
- the near-IR remark.

### What remains technical rather than scientific

- Running the test suite in a full Python ≥ 3.12 environment with real numba, h5py, `jetsimpy` and LaTeX. The audit used Python 3.11 with numba and h5py stubbed.
- A real 090424 MCMC fit comparing the default and legacy settings.
- Missing response curves (SDSS, Bessell, UVOT White; no near-IR curves) and the missing instrument provenance.
- Updating the one CCM regression test once the dense-reference result is confirmed.
- The absence of automatic sharp-feature detection, which is a risk for any future model with kinked spectra that does not declare `sharp = True`.
