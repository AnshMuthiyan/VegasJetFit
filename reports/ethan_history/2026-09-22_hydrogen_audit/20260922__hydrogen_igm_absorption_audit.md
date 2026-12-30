# Hydrogen / IGM Absorption Implementation: Technical Audit

**Date:** 2026-09-22
**Scope:** `jetfit/core/hydrogen_absorption.py`, `jetfit/models/trotter_lyman_alpha.py`,
their interaction with `jetfit/core/bandpass.py`, and every call site in
`jetfit/mcmc/mcmc.py`.
**Repository state audited:** `VegasJetFit-jonathan-mac-version_1.zip`, i.e. the
branch reviewed in `reports/2026_09_10_trotter_extinction_review/` (`SCIENTIFIC_AUDIT.md`,
`FILTER_INTEGRATION_AUDIT.md`).
**Explicitly out of scope (per the task brief):** MCMC interpretation, the
long-run 090424 Trotter-vs-CCM likelihood comparison.

---

## 1. Executive Conclusion

**Can we demonstrate, with independent numerical evidence and automated
tests, that the current hydrogen/IGM implementation reproduces the intended
Inoue/Trotter model and is integrated correctly with the dust and bandpass
pipeline? Mostly yes, with one confirmed, scoped, currently-latent bug.**

- The **Inoue et al. (2014)** wavelength-resolved IGM model
  (`inoue2014_igm_optical_depth`/`inoue2014_igm_transmission`) is a faithful,
  line-by-line, coefficient-by-coefficient transcription of the paper's Eqs.
  21, 22, 25–29 and Table 2. Verified two independent ways: (a) direct
  comparison against the coefficients and formulas as fetched from the
  primary source, and (b) a from-scratch, differently-structured reference
  implementation, agreeing with production to ~1–2×10⁻⁴ relative (a floor set
  by the 4-significant-figure precision at which the literature coefficients
  could be independently retrieved, not by any defect).
- The **Trotter (2011)** host-DLA profile (Eq. 3.39) and filter-level IGM
  transmission/prior (Eqs. 3.41, 3.45, 3.46, Table 3.6) are verified *exactly*
  (agreement at the 10⁻⁹–10⁻¹⁶ level, i.e. floating-point noise) against the
  thesis text, read directly from the PDF for this audit.
- **One confirmed, reproducible bug (Finding H-1):** `trotter2011_igm_filter_transmission`
  multiplies its *entire* input wavelength array by the single per-filter
  transmission value, instead of masking that multiply to only the
  forest-overlapping subset. For a broadband filter whose response curve
  straddles the source's observed-frame Ly-α (exactly the high-redshift
  scenario — GRB 220101A, 130606A — this feature exists for), flux redward of
  Ly-α is incorrectly attenuated. Isolated numerically at up to **~92%** of
  the band-integrated flux, cleanly separated from the (expected, non-bug)
  ~2.6% difference between Trotter's coarser filter-averaged model and
  Inoue's wavelength-resolved one. **The existing unit test for this function
  actively certifies the buggy behavior as correct** — this is why "12/12
  pass" did not catch it.
- This bug is **not yet live**: no GRB config in the repository currently sets
  `igm_absorption_model = 'trotter2011'` (all present configs use `'none'`),
  so no production fit has been affected yet. It **will** be the first time
  bandpass integration + Trotter IGM absorption is turned on together for a
  high-z event.
- **No double-counting** was found anywhere in the live model-evaluation call
  graph (`MCMCModels.model` → `model_bandpasses` → `model_extinction`); the
  `skip_mask`/`bandpass_mask` partition correctly prevents any row from
  having source dust, gas absorption, or Milky Way extinction applied twice.
- **Dust × hydrogen combination is correct**: `T_total = T_dust × T_HI` holds
  exactly with no cross-interference, verified by a new synthetic test (this
  combination previously had zero test coverage, as flagged in the prior
  turn of this audit).
- A small (<5×10⁻⁴ in optical depth), **inherited, non-actionable**
  discontinuity exists at the Inoue model's own z=1.2/2.0/4.7 regime
  boundaries — present identically in production and in an independently
  structured from-scratch implementation, so it is a feature of the
  *published* piecewise fit, not a jetfit defect (directly analogous to the
  CCM89 IR/optical boundary artifact documented in the prior dust-extinction
  audit).

---

## 2. Current Hydrogen Implementation — Call Graph and Mathematical Description

### 2.1 Module map

| Module | Role |
|---|---|
| `jetfit/core/hydrogen_absorption.py` | Public API: `inoue2014_igm_optical_depth`, `inoue2014_igm_transmission`, `trotter2011_igm_filter_transmission`, `trotter2011_host_dla_delta_log10_flux`, `trotter2011_host_hi_transmission`, `hydrogen_transmission` (the model-selecting dispatcher) |
| `jetfit/models/trotter_lyman_alpha.py` | `calculate_igm_transmission` (Trotter Eq. 3.41/3.46), `TrotterIGMPrior` (Eq. 3.45), `filter_igm_parameters`, `apply_lyman_limit` |
| `jetfit/mcmc/mcmc.py` | Call sites: `_node_source_attenuation`, `_trotter_igm_kwargs` (bandpass-integrated path); `model_extinction` (monochromatic path) |
| `jetfit/core/bandpass.py` | Supplies the per-filter wavelength/weight node grids that hydrogen absorption is evaluated on inside a bandpass integral |

All functions in `hydrogen_absorption.py` and `trotter_lyman_alpha.py` accept
**observed-frame wavelength in Angstrom** and a **source redshift** `z`
(docstring-stated and confirmed by tracing every call site — `mcmc.py` always
passes `(1+z)*wave_numbers`-derived, i.e. observer-frame, wavelengths in, and
`z` separately). No cosmology is assumed anywhere in this code (redshift
enters only as a `(1+z)` wavelength-stretch factor, never as a distance or
lookback time).

### 2.2 `inoue2014_igm_optical_depth(wavelength_angstrom, source_redshift)`

- **Inputs:** observed-frame λ [Å] (scalar or array), source redshift z (scalar, ≥0).
- **Output:** optical depth τ (≥0, `inf` for λ≤911.8 Å regardless of z — a
  deliberate conservative floor, see §6).
- Sums four independent components: Lyman-series-line LAF opacity (Eq. 21,
  summed over 39 lines), line DLA opacity (Eq. 22, same 39 lines), LAF
  continuum opacity (Eqs. 25/26/27, selected by z), DLA continuum opacity
  (Eqs. 28/29, selected by z). `z==0` short-circuits to τ≡0 (no intervening
  IGM for a z=0 source). Fully vectorized over λ via boolean masks; the
  redshift branch selection (`if z<1.2: … elif z<4.7: … else: …`) is scalar
  (one call = one redshift), matching how it is always invoked.
- **Domain / clipping:** each component's own domain restriction
  (`λ_j<λ_obs<λ_j(1+z)` for lines, `λ_L<λ_obs<λ_L(1+z)` for continuum) is
  enforced by boolean mask, matching the paper's stated domains exactly.
  `np.maximum(tau_laf_continuum, 0)` / `np.maximum(tau_dla_continuum, 0)` are
  applied as a numerical floor (see §9 — verified unnecessary in practice
  over the grids tested here, but a reasonable safeguard against the
  polynomial-like continuum expressions dipping slightly negative near their
  own regime edges).

### 2.3 `trotter2011_igm_filter_transmission` / `calculate_igm_transmission`

Trotter's model is **filter-level, not wavelength-resolved**: one
`(z_f, Δz_f)` pair per filter, characterizing the response-weighted mean
absorber redshift and bin width of *the part of the filter overlapping the
Ly-α forest* (thesis, p. 144: "the portion of the filter that is blueward of
Lyα and redward of the Lyman limit"). `calculate_igm_transmission(z_f,
delta_z_f, delta_igm)` correctly implements Eq. 3.41's bracket combined with
Eq. 3.46's exponential nuisance scaling (verified in §7); it is **scalar-only**
(`float(z_f)` internally) — a design choice consistent with "one value per
filter," not a bug, since it is never called with an array z_f in production.

`trotter2011_igm_filter_transmission` is the function that is supposed to
*apply* that one scalar value to a filter's wavelength nodes: total
absorption (T=0) below the source Lyman limit, the single `calculate_igm_transmission`
value across the forest-overlap window, and **T=1 redward of the source
Ly-α**. §6 documents where this last part is implemented incorrectly.

### 2.4 `trotter2011_host_dla_delta_log10_flux` / `trotter2011_host_hi_transmission`

Implements Trotter Eq. 3.39 (a Totani et al. 2006 damping-wing profile,
expressed directly as Δlog₁₀F_ν rather than optical depth) plus a hard
Lyman-limit cutoff at the *source*-frame threshold. Output: `T = 10^Δlog10F_ν`,
∈[0,1]. Verified exactly against the thesis equation in §7.

### 2.5 `hydrogen_transmission` (the dispatcher)

`T_total = T_IGM(igm_model) × T_host(host_model)`, i.e. an explicit product
of two independently-selected, independently-computed transmissions
(`igm_model ∈ {none, inoue2014, trotter2011}`, `host_model ∈ {none,
trotter2011}`). This is the correct combination rule for independent optical
depths (§7 below). No cross-terms, no shared mutable state between the two
factors (confirmed in §11).

---

## 3. Previous-Branch Implementation

There is no previous implementation to diff against: `hydrogen_absorption.py`,
`trotter_lyman_alpha.py`, `bandpass.py`, and every associated test file are
**entirely new** relative to the original project zip (confirmed via
`diff -rq` between the old and new repository snapshots — zero matches for
`*hydrogen*`, `*bandpass*`, `*lyman*` in the old tree). This matches
`SCIENTIFIC_AUDIT.md`'s own statement that "Ethan's absorption implementation
is not present in commit `e100a87`." Section 4 of the task brief ("compare
current hydrogen code against the previous branch") therefore has no prior
state to compare against; there is nothing to classify as bug-fix /
correction / refactor / approximation / unexplained change, because nothing
existed before.

---

## 4. Code / Diff Comparison

N/A — see §3. The relevant comparison for this audit is production-vs-literature
(§7–8) and production-vs-independent-implementation (§8), not
production-vs-earlier-commit.

---

## 5. Existing Test Audit (`test/core/test_hydrogen_absorption.py`, 12 tests)

| # | Test | Classification | Would catch: wrong coefficient? | wrong (1+z)? | frame mixup? | wrong Lyα/LL λ? | double-count? | vectorization? |
|---|---|---|---|---|---|---|---|---|
| 1 | `test_matches_independent_eazy_reference_values` | Literature validation (provenance: comment claims eazy.igm.Inoue14; not independently re-verifiable in this sandbox — no network install of eazy-py — but corroborated by this audit's own from-scratch Table-2 reference, §8) | Yes (20 values across 4 z, 5 λ) | Yes | Partial | Partial | No | No |
| 2 | `test_redward_of_source_lyman_alpha_is_unabsorbed` | Structural / physical-boundary regression (Inoue path only) | No | Partial | No | Yes (for Inoue path) | No | No |
| 3 | `test_observed_wavelength_below_a_line_does_not_use_negative_redshift` | Internal-consistency (domain-mask sanity bound, no reference value) | No | No | No | Partial | No | No |
| 4 | `test_values_are_bounded_and_zero_redshift_is_unity` | Physical-invariant / structural | No | No | No | No | No | Partial (grid, not scalar/vector) |
| 5 | `test_filter_transmission_matches_equation_3_46_and_lyman_limit` | Regression — **but the expected array bakes in Finding H-1's incorrect behavior** (`expected == [0.0, filter_T, filter_T]`, where the third element — redward of source Lyα — should be `1.0`). Confirms `calculate_igm_transmission` itself and the hard low-λ cutoff; **actively certifies the array-broadcast bug as correct.** | Partial (catches a changed `calculate_igm_transmission`) | No | No | No | No | No |
| 6 | `test_user_facing_selector_dispatches_trotter` | Wiring/regression only (compares dispatcher output to the function it wraps, so it inherits Finding H-1's blind spot) | No | No | No | No | No | No |
| 7 | `test_forest_overlap_requires_filter_coordinates` | API-contract / structural | No | No | No | No | No | No |
| 8 | `test_dla_is_centered_at_redshifted_lyman_alpha` | Physical-invariant (line-center minimum) — reuses production's own `LYMAN_ALPHA_FREQUENCY_HZ` constant to build its "expected center," so it would **not** catch that specific constant being wrong | Partial | Yes (large (1+z) errors) | Partial | Partial (shares production's constant) | No | No |
| 9 | `test_optical_depth_scales_linearly_with_column` | Internal-consistency (structural invariant of Eq. 3.39, verifiable without any external reference) | Partial | No | No | No | No | No |
| 10 | `test_host_lyman_limit_is_total_absorption` | Boundary/regression — again reuses production's `LYMAN_LIMIT_ANGSTROM` for the expected boundary | No | Yes | No | Partial (shares constant) | No | No |
| 11 | `test_host_column_must_be_one_physical_scalar` | API-contract only | No | No | No | No | No | No |
| 12 | `test_combined_transmission_is_product_of_selected_components` | Regression — validates `T = T_IGM(inoue) × T_host(trotter)` **only**; the dust×hydrogen combination remains untested here | No | No | No | No | Partial (IGM×host only) | No |

**Scientifically important failure modes left untested by this file, confirmed
by this audit:**
- Dust × hydrogen combined transmission (closed by this audit's new suite, §16).
- The Finding H-1 bug itself — actively mis-certified, not merely untested.
- Any individual Lyman-series-line coefficient beyond what the 5 spot-check
  wavelengths in test #1 happen to be sensitive to.
- Redshift-regime boundary behavior (z=1.2, 2.0, 4.7).
- Bandpass-integration interaction (lives in `test_bandpass.py` /
  `test_extinction_model_selection.py`, not this file — both require
  `astropy`, unavailable in this audit sandbox; not independently re-verified
  here, see §17).
- Scalar/1-element/descending-array consistency, systematically.
- Numerical stability at extreme wavelengths/redshifts.

---

## 6. Literature Equations and Sources

Primary sources used directly (not secondary summaries):
- **Inoue, A. K., Shimizu, I., Iwata, I., & Tanaka, M. 2014**, MNRAS 442, 1805
  (arXiv:1402.0677) — fetched from the arXiv HTML rendering for this audit;
  Table 2 (all 39 rows) and Eqs. 21, 22, 25, 26, 27, 28, 29 extracted directly.
- **Trotter, A. S. 2011**, PhD thesis, UNC-Chapel Hill — the actual PDF
  supplied by the user, Section 3.4 (pp. 136–146) read in full for this audit
  via `pdftotext`/`pdftoppm`, including a direct rasterization of Fig. 3.24
  (p. 145) and Table 3.6 (p. 144).
- **Totani, T. et al. 2006**, PASJ 58, 485 — cited by Trotter as the source
  of the Eq. 3.39 damping-wing functional form; not independently re-derived
  from Totani's own paper in this audit (out of scope; Trotter's own Eq. 3.39
  is the equation actually implemented and is what was verified).

### Literature equation → production function → code line → test mapping

| Literature | Production function | Code (file:function) | Covered by |
|---|---|---|---|
| I14 Eq. 21 (LAF line) | `inoue2014_igm_optical_depth` | `hydrogen_absorption.py:89` | existing #1,3,4; new §16 |
| I14 Eq. 22 (DLA line) | `inoue2014_igm_optical_depth` | same | existing #1,4; new §16 |
| I14 Eq. 25/26/27 (LAF continuum) | `inoue2014_igm_optical_depth` | same | existing #1; new §16 (boundary tests) |
| I14 Eq. 28/29 (DLA continuum) | `inoue2014_igm_optical_depth` | same | existing #1; new §16 |
| I14 Table 2 (39 lines) | `_LYMAN_SERIES` | `hydrogen_absorption.py:34` | new §16 only (not spot-checked line-by-line before this audit) |
| T11 Eq. 3.39 (host DLA) | `trotter2011_host_dla_delta_log10_flux` | `hydrogen_absorption.py:238` | existing #8,9; verified exactly, §8 |
| T11 Eq. 3.41 (IGM bracket) | `calculate_igm_transmission` | `trotter_lyman_alpha.py:40` | existing #5 (indirectly); new §16 (direct) |
| T11 Eq. 3.45 (filter prior σ) | `TrotterIGMPrior.log_prior` | `trotter_lyman_alpha.py:104` | new §16 (not previously tested against the literature form at all) |
| T11 Eq. 3.46 (filter transmission) | `calculate_igm_transmission` | `trotter_lyman_alpha.py:40` | existing #5; verified exactly, §8 |
| T11 §3.4.2 filter-scope text ("portion…that overlaps the forest") | `trotter2011_igm_filter_transmission` | `hydrogen_absorption.py:208` | **existing #5 certifies the violation; new §16 documents and regression-tests it (expected-failure)** |
| T11 §3.4.1 source Lyman-limit threshold | `trotter2011_host_hi_transmission` | `hydrogen_absorption.py:261` | existing #10; verified exactly, §8 |

Every production equation traced to a literature source and code line; none
flagged as unverifiable.

---

## 7. Independent Reference Implementation

Delivered as `independent_reference.py` (standalone, imports only `numpy`,
never imports from `jetfit`). Structured deliberately differently from
production: piecewise power laws dispatched through a generic
`_piecewise_power_law` helper and `np.select`-style branching, rather than
production's per-branch boolean-mask style, so agreement is a genuine
structural cross-check rather than two copies of the same code shape.

Coefficients: the 39-row Table 2 was independently fetched from the arXiv
HTML source (not read from `hydrogen_absorption.py`), to 4 significant
figures. The Trotter-side constants (Eqs. 3.39/3.41/3.45/3.46, Table 3.6)
were independently re-typed from the thesis PDF text extracted for this audit.

**Direct equation-by-equation check against the fetched paper text** (before
any numerical run) found the production Lyman-α row (j=2) coefficients
`(1.68976e-02, 2.35379e-03, 1.02611e-04, 1.61698e-04, 5.38995e-05)` agree with
the independently-fetched `(1.690e-02, 2.354e-03, 1.026e-04, 1.617e-04,
5.390e-05)` to the fetch's 4-sig-fig precision, and the same holds for the
LC (continuum) coefficients in every regime (0.3248, 2.545e-2, 5.221e-4,
0.2113/0.07661/0.1347, 0.04696/0.01779/0.02916, etc.) — full comparison in
the numerical results below.

---

## 8. Numerical Comparison (production vs. independent reference)

Run via `numerical_comparison.py`, dense grids (200,000 points), z ∈
{0, 1, 2, 4, 5.913, 6}:

| z | max\|Δτ\| | max\|ΔT/T\| |
|---|---|---|
| 0 | 0 (exact) | 0 (exact) |
| 1 | 5.5×10⁻⁶ | 5.5×10⁻⁶ |
| 2 | 5.7×10⁻⁶ | 5.7×10⁻⁶ |
| 4 | 3.1×10⁻⁵ | 3.1×10⁻⁵ |
| 5.913 | 1.5×10⁻⁴ | 1.5×10⁻⁴ |
| 6 | 1.6×10⁻⁴ | 1.6×10⁻⁴ |

All discrepancies are consistent with — and bounded by — the 4-significant-figure
precision of the independently-fetched Table 2 (verified: perturbing a single
line coefficient by 2× changes τ measurably, §16, so the comparison is
genuinely sensitive; it is not silently vacuous). **No discrepancy exceeds
2×10⁻⁴ relative anywhere on a 200,000-point grid spanning 200 Å to beyond the
source Lyman limit at each tested redshift.**

**Host DLA (Eq. 3.39):** initial run showed spuriously large disagreement
(up to 100% at some grid points) — traced to the reference implementation
using Trotter's own stated Lyman-limit *frequency* threshold (3.288037×10¹⁵ Hz,
Sec. 3.4.1), which inverts to λ=911.767 Å, 0.033 Å away from the 911.8 Å
constant used everywhere else (including by Inoue's own λ_L). This is a
thesis-internal rounding inconsistency between two ways of stating the same
physical constant, six orders of magnitude below any real filter resolution
— **not a jetfit bug**. After matching production's 911.8 Å convention, both
implementations agree to 10⁻⁹–10⁻¹³ (floating-point noise from operation
ordering, e.g. `c*(1+z)/λ` vs `(c/λ)*(1+z)`).

**Trotter filter transmission (Eq. 3.46) and prior σ (Eq. 3.45):** agreement
at the 10⁻¹⁴–10⁻¹⁶ level (floating-point noise) across z_f ∈ {3.0, 4.10, 5.0,
5.913, 6.15, 7.0} and δ ∈ {−1, 0, 1} — an exact match once the ln(10)
conversion between production's `exp(-e^δ·bracket)` form and Eq. 3.46's
`10^(-(e^δ/ln10)·bracket)` form is algebraically verified (done explicitly
in `independent_reference.py`'s docstring derivation).

---

## 9. Boundary and Limiting-Case Tests

- **z=0:** τ≡0 identically (exact, by construction).
- **Conservative hard floor at λ_obs≤911.8 Å** (unredshifted, *not*
  redshifted): confirmed exactly reproduces the documented behavior at every
  tested z; T=0 at/below, nonzero immediately above.
- **Source-frame Lyman-limit edge** λ_obs=911.8(1+z) (the continuum term's
  own upper domain edge): confirmed **continuous**, not a hard drop — fades
  to zero approaching from below (verified algebraically: at x=(1+z), the
  z<1.2 continuum formula reduces to exactly 0) and matches between
  production and the independent reference to <10⁻³ absolute across the
  boundary.
- **Redshift-regime boundaries (z=1.2, 2.0, 4.7):** genuine but small
  discontinuities confirmed (up to ~4.8×10⁻⁴ in τ at z=4.7, λ=5000 Å),
  **reproduced identically by the independently-structured reference
  implementation** — this is a property of Inoue et al.'s own published
  piecewise fit (their Eq. 26 and Eq. 27 simply do not join to more than
  ~4 significant figures at z=4.7), not a code defect. Per the task's own
  Section 20 guidance, this is not something to "fix" by retuning coefficients.
- **Scalar / 1-element / multi-element / descending arrays:** all consistent;
  descending-array output exactly equals the reverse of ascending-array output.
- **Extreme values** (λ from 10⁻³ Å to 10¹⁰ Å, z up to 20): no NaN, no inf,
  T always in [0,1].
- **Negative/non-finite z, non-positive λ:** raise `ValueError` as documented.

---

## 10. Bandpass Integration Audit

Traced the full call graph: `MCMCModels.model` → `model_bandpasses` →
`integrate_spectral_bandpass` → `_node_extinction` → `_node_source_attenuation`
/`_node_milky_way_attenuation`. Confirmed the intended ordering is
**intrinsic spectrum → (source dust × source gas) at rest-frame-shifted
wavelength → Milky Way (dust × gas, if ever added) at observer-frame
wavelength → photon-weighted bandpass sum** — a mathematically valid
ordering (attenuation applied before integrating through the filter,
matching Trotter's own §3.5.1.3 admonition to integrate spectral models over
filter response functions rather than evaluate at one effective wavelength).

**Quantified synthetic test** (`bandpass_quantification.py`): a smooth,
bell-shaped synthetic broadband filter (5000 Å wide, mimicking an
HST/WFC3-class NIR filter) at z=6, positioned so 54% of its response weight
falls inside the Ly-α forest window and 45% falls redward of source Ly-α —
exactly the "high-redshift event" case flagged in
`FILTER_INTEGRATION_AUDIT.md`. Using the **real production functions**:

| Integration method | Band-integrated F_ν (flat input F_ν≡1) |
|---|---|
| No gas absorption | 1.000 |
| Correct (Inoue, wavelength-resolved) | 0.483 |
| Monochromatic-at-pivot shortcut | 0.012 |
| **Production Trotter filter-level path, as actually called** | **0.038** |
| Trotter filter-level path, *correctly* scoped to the forest-overlap subset only | 0.470 |

Isolating Finding H-1 from the inherent (non-bug) Trotter-vs-Inoue model
difference: **0.038 vs. 0.470 → a 91.9% error attributable purely to the
array-broadcast bug**, cleanly separated from the ~2.6% difference expected
between Trotter's coarser filter-averaged model and Inoue's wavelength-resolved
one. Confirmed the bug's effect is **exactly zero** for a filter fully inside
the forest window or fully redward of source Ly-α (sanity check, both give
`max|ΔT|=0.0`). For context, this is comparable in scale to the dust-only
finding in `FILTER_INTEGRATION_AUDIT.md` ("differences as large as 38.6%…for
the same UVOT observations") — the gas-side error found here is larger
because a filter fully straddling the Ly-α edge is a more extreme case than
any dust-only example previously quantified.

**Not independently re-verified in this audit:** the node-compression path
(`bandpass_nodes` interpolation in log-flux space inside
`integrate_spectral_bandpass`) and `test_bandpass.py`/`test_extinction_model_selection.py`
themselves, because both require `astropy` (for `dust_extinction.parameter_averages.CCM89`
and FITS/VOTable I/O), unavailable in this audit's sandbox (no network access
to install it). This is a real, stated limitation — see §20.

---

## 11. Dust + Hydrogen Integration

New synthetic test (`bandpass_quantification.py` §11, formalized in
`test_hydrogen_absorption_audit.py::DustHydrogenJointTests`): dust off/HI
off, dust on/HI off, dust off/HI on, dust on/HI on, using the real
`extinction.trotter_extinction_bh` and `hydrogen_absorption.inoue2014_igm_transmission`.
Confirmed:
- `T_total = T_dust × T_HI` exactly (`np.allclose` to machine precision).
- Enabling one component does not change the other's independently-recomputed
  value (no shared mutable state / no accidental parameter leakage).
- `T_total ∈ [0,1]` everywhere tested.

This closes the specific gap flagged in the prior turn of this audit
("Gas absorption is explicitly flagged as not yet jointly tested with dust
extinction") — production's combination logic (a plain multiplicative
product, in both the bandpass-node and monochromatic code paths) is correct;
what was missing was test coverage, which the new suite now provides.

---

## 12. Double-Counting Audit

Full repository grep for every call site of `hydrogen_transmission`,
`trotter2011_*`, `inoue2014_*`, `calculate_igm_transmission`,
`trotter_source_attenuation`, `_model_extinction`: all production call sites
are confined to `jetfit/mcmc/mcmc.py` (two paths only — see below); no other
production module calls these functions. (Several `scripts/*.py` diagnostic
files also import them — these are standalone audit/plotting tools, not part
of the live likelihood-evaluation path used by `MCMCModels`.)

Traced `MCMCModels.model()`:
```
modeled = afterglow.model(self.obs)
bandpass_mask = zeros
if bandpass_enabled:
    modeled, bandpass_mask = model_bandpasses(...)   # Path A
return model_extinction(modeled, params, skip_mask=bandpass_mask)  # Path B, masked
```
- **Path A** (bandpass-integrated rows): dust, gas, and Milky Way attenuation
  applied once, inside the photon-weighted node integral
  (`_node_extinction` = `_node_source_attenuation` × `_node_milky_way_attenuation`).
  `bandpass_mask` is set `True` only for rows actually integrated this way
  (i.e. only bands with a *verified* response curve — `get_bandpass(band) is
  not None`; unverified/generic-label bands fall through to Path B).
- **Path B** (`model_extinction`): every subsequent attenuation
  application — source dust (`trotter_source_attenuation`/`_model_extinction`),
  gas (`hydrogen_transmission`), Milky Way (`_model_extinction`) — is computed
  over `all_pos & ~skip_mask` (dust, MW) or `spectral & ~skip_mask` (gas),
  i.e. **explicitly excluding every row already handled in Path A**, for
  **all three** attenuation types.

**No double-counting found.** The partition is correct and exhaustive: a row
is attenuated exactly once, by exactly one of the two paths, and both paths
correctly implement the intended `T = T_source_dust × T_gas × T_host ×
T_milky_way` decomposition per row.

---

## 13. Published-Result Reproduction

**Inoue et al. (2014):** reproduced the paper's characteristic mean-transmission-vs-wavelength
curves at z ∈ {0.5, 1, 2, 3, 4, 5, 6} (`fig_inoue_transmission_vs_wavelength.png`):
sawtooth Lyman-series absorption between rest-frame Ly-α and the Lyman limit,
smooth decline toward the Lyman limit, sharper Gunn-Peterson-trough-like drop
at high z below the limit — matching the well-known published shape.
Production and the independent reference are visually indistinguishable
(consistent with the ≤2×10⁻⁴ numerical agreement in §8).

**Trotter (2011) Fig. 3.24:** the actual thesis page was rasterized directly
from the supplied PDF (p. 145) for a **direct visual comparison**
(`trotter_thesis_fig_3_24_original.png` vs. `fig_trotter_fig3_24_style.png`,
both included). The reproduction uses only `calculate_igm_transmission`
(verified exactly against Table 3.6 in §8) applied per-frequency via Eq. 3.40's
inversion (z_abs = ν_Lyα/ν_obs − 1), **not** the buggy
`trotter2011_igm_filter_transmission` array path — this is therefore a
reproduction of Trotter's own *central model curve*, the thing Fig. 3.24
itself plots. Matching features confirmed by inspection: the z=0 curve shows
no absorption feature at all; cutoff frequency decreases monotonically with
z as expected; and — the most specific, least-likely-to-match-by-accident
feature — **the z=5 curve shows the same distinctive "recovers before
plunging" hook** immediately before its final cutoff that appears in the
original published figure. Not attempted: a pixel-exact numerical overlay
(no digitized data table exists for Fig. 3.24; only the rendered page image),
and the y-axis normalization (Trotter's is in μJy for an unspecified
absolute flux; this reproduction uses an arbitrary but consistent normalization).

---

## 14. Real-GRB Integration Test (GRB 130606A, z≈5.913)

`fig_grb130606a_integration_test.png`: evaluated `inoue2014_igm_transmission`
and `trotter2011_host_hi_transmission` (3 host N_HI values) across a
realistic observed optical/NIR window (3000–16000 Å, GROND/WFC3-like, 20,000
points). All values finite, all in [0,1], break locations at the correct
observed-frame Ly-α (8404 Å) and Lyman-limit (6303 Å) wavelengths for
z=5.913. **This is explicitly an integration/stability test, not a
reproduction of the published GRB 130606A spectral analysis** (Chornock et
al. 2013 and related work measure a host damping-wing H I column from
resolved spectroscopy — a different, higher-resolution measurement this
audit does not attempt to reproduce; no GRB 130606A configuration exists yet
in this repository to test end-to-end).

---

## 15. Alternative-Model Comparison

**Not performed quantitatively in this audit** — flagged here rather than
attempted superficially. Inoue et al. (2014) is itself framed as an update
to Madau (1995); Møller & Jakobsen (1990) predates the multi-line-series
treatment entirely and models only a simpler effective Gunn-Peterson opacity.
Comparing jetfit's implementation against these would mostly re-test
differences the original Inoue paper already characterizes, not jetfit's
code. Given the time budget for this audit, priority was given to
verifying the two models actually in production (Inoue, Trotter) against
their own literature to the level of rigor above, rather than a shallow
third comparison. Recommended as a follow-up only if the team specifically
needs to justify the Inoue-vs-Trotter choice against older prescriptions in
a paper.

---

## 16. New Regression Suite

Delivered as `test_hydrogen_absorption_audit.py` (20 tests, all currently
passing except one intentional `@unittest.expectedFailure`), covering
exactly the gaps identified in §5: literature coefficient spot-checks (with
a mutation-sensitivity self-test proving the comparison isn't vacuous),
observed-frame Ly-α/Lyman-limit transformation tests, bounded z-regime
boundary tests, scalar/vector/descending-array consistency, numerical
stability at extremes, dust×hydrogen joint tests, Trotter Table 3.6/Eq. 3.41
literature tests, and — most importantly — **a named regression test for
Finding H-1**, marked `expectedFailure` with a docstring explaining exactly
what to remove once the bug is fixed. Does not modify, weaken, or duplicate
the existing 12-test file.

---

## 17. Test Results

```
$ PYTHONPATH=. python3 -m unittest discover -s test/core -p "test_hydrogen_absorption_audit.py" -v
...
Ran 20 tests in 0.071s
OK (expected failures=1)
```
Existing suite unaffected and still green:
```
$ PYTHONPATH=. python3 -m unittest discover -s test/core -p "test_hydrogen_absorption.py" -v
Ran 12 tests in 0.030s
OK
```
(Both run against the actual repository copy of `jetfit/core/hydrogen_absorption.py`
and `jetfit/models/trotter_lyman_alpha.py`, unmodified — no production code
was changed to make either suite pass, per the task's Section 17 instruction.)

**Not run in this audit** (sandbox has no network access to install
`astropy`/`emcee`): `test/core/test_bandpass.py`, `test/mcmc/test_trotter_extinction.py`,
`test/mcmc/test_extinction_model_selection.py`, `test/scripts/test_hydrogen_absorption_campaign.py`.
Recommend the team run these once in their full dev environment as a
preflight check; nothing found in this audit contradicts their existing
pass/fail state, but they were not independently re-verified here.

---

## 18. Discrepancies / Bugs

### Finding H-1 (confirmed bug, moderate-to-high severity, currently latent)
**What:** `trotter2011_igm_filter_transmission` (`hydrogen_absorption.py:208`)
applies `transmission *= calculate_igm_transmission(z_f, delta_z_f, delta_igm)`
to its *entire* input array whenever *any* element overlaps the Ly-α forest
window, instead of masking the multiply to the forest-overlapping elements
only. Flux redward of the source's observed-frame Ly-α is incorrectly
attenuated by the same factor as flux actually inside the forest.
**Where it matters:** only reachable when `igm_absorption_model='trotter2011'`
*and* bandpass integration is enabled for a filter whose full response-curve
node grid straddles the source's Ly-α — i.e., exactly the planned
high-redshift use case (GRB 220101A, 130606A). Not triggered by any current
repository configuration.
**Evidence:** minimal reproduction (§10 above), isolated 91.9% band-flux
error attributable purely to this bug, and the existing unit test
(`test_filter_transmission_matches_equation_3_46_and_lyman_limit`) shown to
assert the buggy value as expected.
**Recommended fix:** in `trotter2011_igm_filter_transmission`, restrict the
forest-transmission multiply to `(wavelength >= source_limit) & (wavelength
< source_lyman_alpha)` rather than the full array, e.g.:
```python
if overlaps_forest:
    forest_mask = (wavelength >= source_limit) & (wavelength < source_lyman_alpha)
    transmission[forest_mask] *= calculate_igm_transmission(z_f, delta_z_f, delta_igm)
```
Also update `test_filter_transmission_matches_equation_3_46_and_lyman_limit`'s
expected array (its third element, currently `expected_filter`, should be
`1.0`), and remove the `@unittest.expectedFailure` decorator from the new
regression test once fixed.

### Minor, non-actionable, documented findings (not bugs)
- **z-regime boundary discontinuities** (z=1.2, 2.0, 4.7): up to ~4.8×10⁻⁴ in
  τ, inherited from Inoue et al.'s own published piecewise fit (§9). Do not
  "fix" by retuning coefficients — would deviate from the published model.
- **911.8 Å vs. 911.767 Å**: Trotter's thesis states the same Lyman-limit
  constant two different ways (911.8 Å directly, and 3.288037×10¹⁵ Hz, which
  inverts to 911.767 Å) — a ~0.03 Å thesis-internal rounding inconsistency.
  Production consistently uses 911.8 Å; no action needed.
- **`calculate_igm_transmission` is scalar-only**: consistent with Trotter's
  model being inherently one-value-per-filter; not a defect given how it is
  actually called.

---

## 19. Recommended Production Changes

1. **Fix Finding H-1** as shown above before `igm_absorption_model='trotter2011'`
   is turned on for any high-z bandpass-integrated fit (220101A, 130606A).
2. **Merge the new regression suite** (`test_hydrogen_absorption_audit.py`)
   into the repository — either as its own file or folded into the existing
   `test_hydrogen_absorption.py` — so Finding H-1 has a permanent regression
   test and CI catches a recurrence.
3. **Correct the existing unit test's expected value** for the redward-of-Lyα
   element once H-1 is fixed (see §18).
4. Once `astropy`/`emcee` are available, re-run `test_bandpass.py` and
   `test_extinction_model_selection.py` to confirm they either already catch
   H-1 (unlikely, given the production test that does touch this path
   certifies the bug) or need the same fix reflected.

---

## 20. Remaining Limitations

- No quantitative comparison against Madau (1995) or Møller & Jakobsen (1990) (§15).
- `test_bandpass.py`, `test_extinction_model_selection.py`,
  `test_trotter_extinction.py`, and `test_hydrogen_absorption_campaign.py`
  were not run in this audit (no `astropy`/`emcee` in the sandbox, no network
  install access) — recommend a preflight run in the team's dev environment.
- `Totani et al. (2006)`'s own paper was not independently fetched; Trotter's
  Eq. 3.39 (the form actually implemented) was verified directly instead.
- The `eazy.igm.Inoue14` provenance claim in the existing test suite could
  not be independently re-run (no network install of `eazy-py`); this
  audit's own from-scratch Table-2 reference implementation provides
  independent corroboration of the same order of agreement, which is the
  strongest verification achievable in this sandbox.
- No GRB 130606A configuration exists in the repository yet, so §14 is a
  synthetic integration/stability test only, not an end-to-end fit test.
- The node-compression (`bandpass_nodes`) interpolation path inside
  `integrate_spectral_bandpass` was not separately stress-tested for the gas
  channel (only the dust channel's equivalent behavior was previously
  audited in `FILTER_INTEGRATION_AUDIT.md`); recommend extending §10's
  synthetic test to the compressed-node path as a follow-up.
