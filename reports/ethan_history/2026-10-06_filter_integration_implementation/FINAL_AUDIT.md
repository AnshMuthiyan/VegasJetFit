# Final audit: filter integration and absorption (2026-10-06)

This audit checks the implementation against two sources:
- the meeting transcript, now available (attachment `e644fa0d`);
- the 2026-09-25 forensic findings.

No production behaviour was changed in the audit. Code changes made during the audit:
- `trotter2011_igm_filter_transmission` is **restored** as a reference-only function (§2.3), with its original test;
- two docstrings are corrected (the meaning of `delta_igm`, and the Eq. 3.41 form);
- one new test file is added: `test/mcmc/test_filter_integration_audit.py`, 9 tests.

The scripts are in `scripts/implementation_2026_10/` and the audit data in `audit/`.

## 0. Transcript check

| Meeting statement | Implementation |
|---|---|
| Jonathan, 08:30–08:56: the weighting "depends on the definition of the response function… implement the way they planned for it". Trotter is "correct for some things and not others". | The measure is chosen per curve from its provenance (§1). |
| Dan, 10:28 and 11:09; Jonathan, 11:19: the deficit "changes as a function of wavelength"; the transmission is multiplied by the burst spectrum, and that product is filter-averaged. Extinction and hydrogen are done "first before you apply filters". | Attenuation is applied per wavelength, before weighting (§3). |
| Dan, 13:00: "Should be using the per filter prescription I think… one very generic top hat filter. But… it's the same deal. We take the actual function, multiply it [by] the actual attenuation… then do the filter weighting." | Implemented as the second sentence. **The first sentence is ambiguous on its own**, and the Trotter per-filter machinery is retained for that reason (§2.3). |
| Dan, 14:50–16:58; Jonathan, 14:34 and 17:13: integrate the filters that cross 3.3 µm⁻¹; "do it the right way" with the tails, measure the speed, and decide on shortcuts after an A/B test. | The full response is used, with no threshold (§4). |
| Not in the transcript: hydrogen off as a temporary state, refusing curves of unknown provenance, and Trotter scatter. | These come from the written handoff, not the meeting. |

## 1. Response types: definitions, code paths, equivalence

**Discrete definition** (`Bandpass._measure_weights`, `Bandpass.quadrature`). Here A_i is the tabulated value, λ_i the node and Δλ_i the cell width:

| Type | Weight w_i (before normalization) | Band mean | Continuous form |
|---|---|---|---|
| `photon` | A_i Δλ_i / λ_i | Σ F_ν(λ_i) w_i / Σ w_i | ∫F_ν R dλ/λ / ∫R dλ/λ (photon-counting, AB-equivalent) |
| `energy` | T_i Δλ_i / λ_i² | same | ∫F_ν T dν / ∫T dν: the frequency-uniform form of Trotter Eq. 3.47 |
| `unknown` | — | `ValueError` (refused) | none assumed |

**Cells:**
- `bins` (OGIP ARF): each bin's full width, edge bins included.
- `points` (SVO): halfway to each neighbour, with half cells at the two ends.

**Pivot:** λ_p² = ∫mλ² / ∫m. It is not used by production code.

**Code path by which each bundled response acquires its type:**

| Label | Path | Where the type comes from |
|---|---|---|
| `uvot-v`, `uvot-b`, `uvot-u`, `uvw1`, `uvm2`, `uvw2` | `get_bandpass` → `_UVOT_FILES` → `Bandpass.from_ogip_arf` | **Set by the loader** to `photon` for the OGIP ARF format. The files carry `HDUCLASS=OGIP`, `HDUCLAS1=RESPONSE`, `HDUCLAS2=SPECRESP`, `INSTRUME=UVOTA` (checked). The loader requires the `WAVE_MIN`/`WAVE_MAX`/`SPECRESP` columns but does **not** itself read `HDUCLAS2`. |
| `F775W`, `F125W` | `get_bandpass` → `_HST_FILES` → `from_svo_votable(path, name)` → `_svo_detector_type` | **Read from the file:** `<PARAM name="DetectorType" value="1">` → `photon` (both files checked). |
| Bessell (files absent) | `from_svo_votable(…, response_convention="energy")` | Stated in the loader and checked against the file tag; a contradiction raises. |
| SDSS (files absent) | `from_svo_votable(path, name)` | The file tag; with no tag the type is `unknown`. |
| UVOT White (file absent) | `from_ogip_arf` | `photon` |
| Generic labels | `get_bandpass` → `None` | No curve; the row stays monochromatic. |

**Equivalence with the previous implementation** (2026-09-25 tree; `scripts/implementation_2026_10/response_equivalence_dump.py`):
- **All eight bundled curves:** `quadrature(None)`, `quadrature(16)`, the cell edges and the pivot are **bit-identical**.
- **Energy path vs the old Bessell path.** The old path divided the curve by λ at load and then used the photon measure. On a synthetic `DetectorType=0` curve (`audit/synthetic_energy_counter_curve.xml`):
  - the stored values differ by exactly λ (as published vs ÷λ);
  - the normalized weights agree to **2.2×10⁻¹⁶**;
  - the nodes are identical, and the pivot is identical.
- **Production.** All 104 event/band cases (52 pairs × 2 IGM settings) are bit-identical. The 090424 likelihood is bit-identical with integration on, with integrate-all, and with integration off (20 walkers).
- **Not equivalent, deliberately.** An SVO file *without* a `DetectorType` tag previously loaded as photon. It now loads as `unknown` and refuses to integrate. No bundled file is affected.

## 2. Continuous Trotter IGM

### 2.1 Mapping and equations evaluated (`hydrogen_absorption.trotter2011_igm_transmission`)

- **Absorber redshift:** z_abs(λ) = λ_obs / 1215.67 Å − 1. This is Eq. 3.40, ν_obs = ν_Lyα / (1 + z_abs).
  - Trotter's ν_Lyα = 2.466028×10¹⁵ Hz corresponds to λ = 1215.690 Å.
  - Production uses 1215.67 Å, a relative difference of 1.6×10⁻⁵ in 1 + z_abs.
- **Forest window,** 911.8(1+z) ≤ λ < 1215.67(1+z):
  - T = exp(−e^δ τ(z_abs)), with τ = e^{b₁+tanθ₁(z_abs−z₁)} + e^{b₂+tanθ₂(z_abs−z₂)}.
  - This is Eq. 3.41, ln[−ln T_c] = ln[…], which is the same bracket as Eq. 3.46.
  - The constants are the Table 3.6 peak values (b₁ = −0.20184, θ₁ = 41.4538°, z₁ = 4.10, b₂ = 1.18711, θ₂ = 79.12°, z₂ = 6.15), with **δ = 0**.
- **Blueward of the source Lyman limit,** λ < 911.8(1+z): T = 0. This follows Trotter p. 101, §3.4.1 and the Fig. 3.24 caption.
- **Redward of observed Lyα,** λ ≥ 1215.67(1+z): T = 1.
- **z_abs ≤ 0:** T = 1. **This is an implementation choice and is not in the thesis.**
  - It makes a 2.2% step at observed 1215.67 Å for z < 0.333.
  - That wavelength lies inside no bundled response; the bluest UVW2 cell starts at 1595 Å.

**Not evaluated:**
- Eqs. 3.42–3.45 (the scatter widths);
- Eq. 3.46 applied at a per-filter z_f;
- Trotter's fitting of the secondary parameters (b₁, θ₁, b₂, θ₂, σ₀, α_σ under the Table 3.6 priors). Neither the old nor the new code fits these.

**Checks:**
- Production equals the 2026-09-25 continuous comparison curve (`calculate_igm_transmission(z_abs, …)` evaluated pointwise) with max |ΔT| = 0.
- The Fig. 3.24 read-off checks agree within 0.05 dex (6/6).
- Independent band integrals agree to ≤ 6.9×10⁻⁷ (`test_hydrogen_bandpass_regression.py`, §1–4).
- **Calibration range.** The relation is calibrated on S04 and F06 data with z_abs ≈ 2–6.3. Current events (z ≤ 2.15) would use it below that range if it were switched on.

### 2.2 Equations used by the superseded per-filter construct (for comparison)

- Eq. 3.46 at z_f, with the prior width from Eq. 3.45: σ_f = σ₀((1+z_f)/(1+z₀))^α_σ (Δz_f/Δz₀)^−½.
- z_f and Δz_f are the "response-weighted mean absorber redshift and effective binwidth" of the forest part of the filter (p. 144).

### 2.3 Legacy machinery

| Item | Status | Reason |
|---|---|---|
| `calculate_igm_transmission(z_f, Δz_f, δ)` | Kept | Published Eq. 3.46 |
| `TrotterIGMPrior` (Eq. 3.45) | Kept; still called by `log_prior_fn` | Returns 0 without `delta_igm_*` keys |
| `filter_igm_parameters`, `filter_parameter_suffix` | Kept | Per-filter coordinate lookup |
| `trotter_igm_optical_depth` | New | The Eq. 3.41 bracket, shared by both forms |
| `trotter2011_igm_filter_transmission` | **Restored in this audit**, reference only | Unchanged 2026-09-25 body and test. It is not reachable from `hydrogen_transmission`, which rejects its keyword arguments (tested). |
| `MCMCModels._trotter_igm_kwargs` | Not restored | It wired the per-filter scalar *into the band integral*, which is the operation decision 2 forbids. That is a demonstrated incompatibility. |
| Acceptance of the `z_f_*`/`delta_z_f_*`/`delta_igm_*` configuration triplets | Rejected with an explanation | Production has no consumer for them, so accepting them would silently ignore user parameters. If the team adopts Eq. 3.45 scatter, z_f and Δz_f regain their role as the prior width, and the 2026-09-25 validation can be reinstated. |

## 3. Attenuation applied exactly once, before weighting

**Integrated rows.**
- `model()` → `model_bandpasses` → `integrate_spectral_bandpass`.
- At every node the code forms `attenuation = _node_extinction(…)` = source dust × H I (IGM × host) × Milky Way. `intrinsic * attenuation * weights` is summed once.
- `transmitted_weight` is used only to place the nodes.
- `model_extinction(…, skip_mask=integrated)` then applies source dust and Milky Way dust only to `extinguishable & ~skip`, and H I only to `spectral & ~skip`.

**Test** (`test_filter_integration_audit.py::AttenuationAppliedOnceTests`):
- The band is 4300–6300 Å at z = 3.4. Source dust (A_V = 1), continuous Trotter IGM, a host DLA (10²⁰ cm⁻²) and Milky Way dust (E(B−V) = 0.15) are all on.
- A(λ) varies by more than 10× across the band.
- The full `model()` value equals the dense ∫F_ν A W dλ / ∫W dλ to < 10⁻³.
- Each of four wrong alternatives differs from the correct value by > 1%:
  - integrate, then A(pivot);
  - integrate, then the band-mean A;
  - correct integral × A(pivot) (double application);
  - correct integral × the band-mean A (double application).
- A monochromatic row in the same observation gets A at its own wavelength exactly once (to 10⁻⁹).
- `model()` on the integrated row is bit-equal to `integrate_spectral_bandpass`, so nothing is re-applied.

**Finding (pre-existing, latent).** The additive host-galaxy term `params['host']` behaves differently on the two paths:
- On monochromatic rows it is added *before* Milky Way extinction, so the host flux is Milky-Way-attenuated.
- On integrated rows it is added *after* a band integral that already contains the Milky Way factor, so it is not.

No host group sits on a band with a response curve in any repository observation file, so this has no effect today. Not changed.

## 4. The 3.3 µm⁻¹ crossing

**Rule.** A band is integrated when x_max = (1+z)·10⁴ / λ_blue ≥ 3.3, where λ_blue is the **lower edge** of the bluest cell with nonzero response (`Bandpass.support_angstrom`, from `_cell_edges`). Bin centres are not used, zero-response cells never count, and there is no fractional threshold.

**Tests** (`CrossingOnCellEdgesTests`, plus the decision and selection tests):

| Case | Result |
|---|---|
| No crossing | Monochromatic |
| Ordinary crossing | Integrated |
| Only a 10⁻⁹ tail bin [4990, 5000] Å beyond the boundary | Integrated; with that bin and the next zeroed, monochromatic |
| **Boundary exactly on a cell edge** (z = 0.65 puts the boundary at 5000.0 Å exactly; (1+z)·10⁴/5000 == 3.3 in IEEE double) | Integrated (x_max ≥ 3.3) although the bin centre is below the boundary; the same band shifted 1 part in 10¹² redward is not integrated |
| Zero-response bins beyond the boundary | Ignored |
| Point samples | The half cell toward the boundary counts |
| Configurability | Selective is the default; `bandpass_selective=False` or `JETFIT_BANDPASS_SELECTIVE=0` integrates every verified band (tested) |

- "On the boundary" counts as crossing. The Trotter dust law is continuous at x = 3.3 (CCM–FM splice), so this choice adds a zero-measure point.
- `bandpass_x_threshold` / `JETFIT_BANDPASS_X_THRESHOLD` predate this work. They set the boundary itself (default 3.3), not a tail cutoff. No new cutoff was introduced.

**Current data.**
- All 52 event/band pairs integrate.
- The edge rule and a centre rule agree on every pair.
- Four pairs cross only through a tail (< 1% of the weight beyond the boundary). All four are integrated:

| Pair | Weight beyond the boundary |
|---|---:|
| 050525A V | 1.4×10⁻³ |
| 090424 V | 6.0×10⁻⁴ |
| 221009A B | 3.4×10⁻⁵ |
| 221009A V | 6.6×10⁻⁵ |

## 5. VegasAfterglow time-grid dependence (investigated, not modified)

**Where it enters.**
1. **Jetfit wrapper.** `powerlawVegasModel.spectral_flux` (`jetfit/models/powerlawVegas.py`) passes the requested times to `vegas_model.flux_density(t, ν)`. `model(obs)` calls it once for all F_ν rows and once for the X-ray band-flux rows. `integrate_spectral_bandpass` calls it once per band with that band's rows.
2. **Grid built from the call's own time range.** `PyModel::flux_density` → `compute_emission` → `solve_fwd_shock(…, t_obs, …)` builds its burst-frame time grid with `auto_grid` → `build_time_grid` (`src/core/grid-refinement.h`), from **the minimum and maximum of the times requested in that call**. The first grid time is estimated per cell as 0.99·t_min(1−β₀)/(1−β₀cos α)/(1+z), using the *initial* β₀ = β(Γ₀).
3. **Cells start later than the earliest requested time.** For 090424 (Γ₀ ≈ 316, θ_v = 0.0039 rad) the shell has already decelerated at the grid start (Γ ≈ 178 on axis). For a call starting at 644 s, the grid's first observer time exceeds 644 s in **2,945 of 5,886 cells** (up to 1,679 s).
4. **Those cells contribute nothing at early times.** `Observer::specific_flux_series` (`src/core/observer.h`) skips every requested time earlier than a cell's first grid observer time (`iterate_to(lg2_t(i,j,0), …)`). So those cells contribute zero flux there, and the flux is underestimated at times within about 3× of the call's earliest time.

**Evidence:**
- **Not a resolution effect.** It is unchanged when the (φ, θ, t) resolutions go from (0.15, 0.5, 15) to (0.15, 0.5, 60) and (0.3, 1, 60).
- **Not t_max.** It is unchanged when a time 100× later is added.
- **It disappears when the grid starts earlier.** With one extra time at 10⁻² × the earliest observation, the result converges: 10⁻² and 10⁻³ anchors agree to 2.4×10⁻⁴.

**Effect on 090424.** The comparison is current behaviour against the anchored diagnostic, which is not a proposed fix:

| | max \|ΔlnL\| (10 walkers) | Rows > 1% off |
|---|---:|---:|
| Integration on: as is vs anchored | 151 | 424 of 607 |
| Integration off: as is vs anchored | 148 | 424 of 607 |
| Integrated vs monochromatic, **as is** | 6.6 | — |
| Integrated vs monochromatic, anchored | 1.0 | — |

- **Per band** (walker 0, monochromatic `model(obs)`): UVOT u −41% at 0.0036 d (29 of 38 rows > 1%); X-ray −44% at 0.0029 d (232 of 503 rows > 1%); the other UVOT bands 8–14% at their first rows; r and i < 2.2×10⁻⁴.
- **Can it affect the correctness of the integrated likelihood?** **Yes.** It also affects the monochromatic likelihood, by the same amount. It is a pre-existing model-evaluation defect, not a filter-integration defect. Because integration calls the model per band, it also inflates the apparent integrated-vs-monochromatic difference about 6× (6.6 vs 1.0 in lnL).
- **Is it a blocker for interpreting the regression?** **No.** The regression compares old and new code making identical VegasAfterglow calls, and the results are bit-identical. The conclusion "the implementation did not change production numbers" stands.
- **What it does block:**
  - any claim about the *size* of the integration effect on 090424-type fits;
  - absolute early-time accuracy for every VegasAfterglow-based fit.

  The earlier "16 nodes vs full curve 6.5×10⁻⁷" result is relative (same calls) and still holds.

## 6. Test results (Python 3.11 venv; numba and h5py stubbed)

**pytest:** 254 passed, 5 failed, 5 errors, 3 skipped. The 254 include the 13 decision tests, the 9 audit tests and the restored reference test. The standalone scripts all pass: 14 of 14 (210 checks; 5 checks "unavailable" because the Bessell source files are missing, and these are not counted as passes).

| Category | Items |
|---|---|
| Genuine implementation failures | **None** |
| Environment | `test/models/test_jetsimpy.py` (`jetsimpy` not installed)<br>`test/scripts/test_hydrogen_absorption_campaign.py`, `test/test_plot_extinction.py` (no network)<br>`test_plots.py::test_plot_sharply_broken_spectrum`, `::test_plot_smoothing` (no LaTeX) |
| Obsolete tests | `test/mcmc/test_priors.py` (imports a removed `PowerLawPrior`)<br>`test/models/test_original_jetfit.py` (imports a removed `jetfit.core.defns`)<br>`test_values.py::test_from_csv` (fixture lacks the now-required `Filter` column) |
| Known pre-existing (model code, not investigated) | `test_basemodels.py::test_vdh_wind` (0.953 vs 1 ± 0.01)<br>`test_models.py::test_absorption_frequency_amc` (0.870 vs 1 ± 0.01) |

All 10 failures and errors are identical in the unmodified upload, in the 2026-09-25 tree and in the current tree.

## 7. Summary table

| Decision | Implemented? | Evidence / test | Remaining scientific question |
|---|---|---|---|
| Response-dependent weighting | **Yes**: photon R/λ, energy T/λ², unknown refused | 8 bundled curves bit-identical to before; energy ≡ old Bessell path to 2.2×10⁻¹⁶; `ResponseMeasureTests` (alternatives differ > 1%) | SDSS type unknown until files are fetched; ARF type is set by the loader, not read from `HDUCLAS2`; Bessell U is UX (includes atmosphere) |
| Attenuation before integration | **Yes**, applied exactly once | `AttenuationAppliedOnceTests` (A varies > 10×; 4 scalar/double alternatives each > 1% off); `AttenuationOrderingTests` | Host-galaxy term not Milky-Way-attenuated on integrated rows (latent; no current data) |
| Continuous H/IGM | **Yes**: Eq. 3.41 at z_abs = λ/1215.67 − 1; Lyman limit kept | Equal to the 2026-09-25 continuous curve (ΔT = 0); Fig. 3.24 checks; dense band integrals ≤ 6.9×10⁻⁷ | Use below the calibrated z_abs ≈ 2; T = 1 for z_abs ≤ 0 (2.2% step); λ_Lyα 1215.67 vs Trotter 1215.69 Å; Dan's 13:00 "per filter prescription" remark |
| Trotter scatter | **No** (δ = 0); per-filter machinery kept or restored as reference | `TrotterIGMPrior` kept; `trotter2011_igm_filter_transmission` restored and tested | How Eq. 3.44/3.45 scatter enters a continuous model (z_f and Δz_f define the width); whether to fit the secondary IGM parameters, as Trotter did |
| 3.3 µm⁻¹ crossing | **Yes**: cell-edge support, no threshold, configurable | `CrossingOnCellEdgesTests` (none, ordinary, 10⁻⁹ tail, exactly on edge, zeros, points); 52/52 pairs; 4 tail-only pairs integrated | Whether to shortcut tails, decided by an A/B benchmark after the time-grid issue is fixed |
| Unknown provenance handling | **Yes**: `unknown` loads but refuses; `MCMCModels` raises at construction | `test_unknown_convention_is_refused_not_guessed`; tag-contradiction tests | Generic labels (`g`, `r`, `R`, `Ic`, `J`, …) remain monochromatic with no instrument recorded; mapping them is a team decision |
| Production regression | **Unchanged**: bit-identical | 104/104 cases; 090424 likelihood with on, integrate-all and off (20 walkers) | None from this change. Trotter IGM changes (if enabled) are quantified in `data/trotter_igm_before_vs_after.md` |
| VegasAfterglow time-grid consistency | **Not fixed** (outside scope; not modified) | Located in `build_time_grid` and `specific_flux_series`; resolution-independent; 2,945/5,886 cells start late; 090424 ΔlnL ≈ 150 for both paths | **Blocker** for interpreting integration effects and early-time fit accuracy. Fix options: anchor each call's grid start, evaluate all times in one call, or fix the grid start estimate upstream. Needs a decision. |
