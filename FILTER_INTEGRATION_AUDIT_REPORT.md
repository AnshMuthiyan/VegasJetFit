# Filter integration: verification audit (sections A–L)

Date: 2026-09-25. Branch base: `jonathan-mac-version`, diffed against the upload
I was given. This report replaces the earlier `FILTER_INTEGRATION_AUDIT_REPORT.md`.
Where it disagrees with the earlier report or with my earlier chat replies, this
report is the one to trust. The corrections are listed in B.3.

How to read the status words used below:

- **verified** means it was run here and checked against something that does not
  share the production code: an independent implementation, a primary source, or a
  file's own metadata.
- **implemented** means the code exists and its tests pass, but the check shares
  code with production or ran only under stubs.
- **blocked** means it could not be checked here, and why.

All numbers were produced by the scripts named next to them. Every script is in
the change set and can be rerun.

---

## A. Executive status

### Verified complete

1. **Hydrogen fix H-1 (Trotter IGM forest factor).**
   - The fix: the factor now multiplies only the wavelengths that overlap the forest. Before, it multiplied the whole band.
   - Independent check: a reference built from Trotter Eqs. 3.46 and 3.39 as written, with no production hydrogen code.
   - The pre-fix code fails this check: −4.4 % for `uvot-u` at z = 1.852 and −70.7 % for F775W at z = 5.291.
   - The fixed code matches it to ≤ 5×10⁻⁵ in all 7 cases, including redward, blueward, forest, Lyman-limit, DLA, Inoue and dust×H.
   - Test: `test_hydrogen_bandpass_regression.py`, 19/19.
2. **Order of dust and hydrogen inside the integral.**
   - Attenuation is a product at each wavelength, evaluated inside the band integral.
   - "Average each factor, then multiply" would be off by 3.3 % in the combined case, and the tests can tell the two orderings apart.
3. **Convergence of the new default integrator (16 nodes) to the 0.1 % target.**
   - Dense reference: 0 of 10,852 cases above 0.1 %; maximum relative error 3.3×10⁻⁴.
   - Coverage: all 8 bundled real curves, z = 0–10, dust, IGM, host H I and DLA, and three intrinsic-spectrum families.
   - For comparison, the integrator as uploaded had 1,776 cases above 0.1 % (maximum 64 %).
   - Caveat: the reference is certified only to about 2×10⁻⁴ for T ≥ 10⁻⁴, and to 2.8×10⁻³ below that (see G.5).
4. **Legacy path.** With the four legacy environment variables (see "How to install"), results are bit-identical to the upload in all 408 probe configurations.
5. **Bessell (1990) Table 2 transcription.**
   - All 138 values were checked against the PDF you supplied.
   - UX matches SVO `Generic/Bessell.U` at 25 of 25 points.
6. **Bessell weighting convention.**
   - The 1990 paper itself is silent on photon vs energy counting. I read it in full.
   - The λ·R(λ) convention is supported by three later, independent sources, quoted in D.5.
   - The conversion is implemented in `bessell_convention.py` and tested (17/17).
7. **Real bundled curves.**
   - Covers the 6 UVOT ARFs and 2 HST VOTables.
   - Checked: units, monotonic grid, photon weighting applied once, ARF bin widths read from the file, no extrapolation.
   - HST pivots match SVO's published `WavelengthPivot` to ~5×10⁻⁹.
   - Test: 80/80.
8. **Criterion x = 3.3 µm⁻¹, calculated for every GRB/filter pair in the repository.**
   - Uses actual response support where a curve exists and nominal wavelengths only for bounds.
   - Two inventories: 138 pairs from the campaign inventory, and 167 pairs read directly from 18 observation files.
   - Results in E.
9. **Trotter Fig. 3.24 anchor features.** At z = 3, 5, 7 and 9, all 6 read-off anchor features are reproduced within 0.05 dex.

### Implemented but not fully verified

1. **Changes to the default integrator** (attenuation-step refinement, cubic interpolation, transmitted-weight nodes, full-width ARF edge bins).
   - Verified numerically against the reference (A.3).
   - Only run with stubbed astropy/emcee, in a copy of the repo requoted to run on Python 3.11. Not yet run inside a real fit on your machine.
   - Only active when bandpass integration is switched on (`JETFIT_BANDPASS_INTEGRATION=verified`). **Default fits (integration off) are unchanged.**
2. **Selective integration** (`bandpass_selective`, off by default).
   - The wiring is tested (8/8).
   - The provenance record in `best_fit.json` is tested (2/2), but only with an import-only h5py stub.
3. **`response_source()` / `bandpass_treatment()` provenance reporting.** Tested 8/8 under stubs.
4. **Cost measurements** (G.6).
   - Measured in this sandbox with numba replaced by a pass-through.
   - Absolute milliseconds will differ on your machine; the ratios are what carries over.

### Blocked by environment

1. **The existing tests that need real `astropy.units` / `astropy.constants`, `emcee`, `dust_extinction.CCM89`, `jetsimpy`, `scienceplots` or `synphot`.**
   - Affected: `test_values`, `test_priors`, `test_basemodels`, `test_jetsimpy`, `test_original_jetfit`, `test_spectral_flux`, `test_plot_extinction`, plus 3 CCM89 cases in `test_bandpass` and 1 in `test_extinction_model_selection`.
   - These fail or error identically on the upload and on the modified tree under the same stubs. That shows I introduced no regression that the stubs can detect. It does not show that they pass.
2. **SDSS, Bessell and UVOT White response files.** Not downloadable from here (HTTP 403 from SVO and HEASARC). None is bundled, and the loaders return `None`.
3. **Instrument provenance for 88 generic-label GRB/filter pairs.**
   - Not recorded anywhere in the repository.
   - `reports/220101A_data_decisions/` is referenced but absent, and the manifest and Share_Folder are external.
4. **A real fit with the new integrator** (best-fit parameter shifts, wall-clock time per likelihood).
5. **SVO `DetectorType` of the SDSS curves.** Could not be retrieved. The loader follows whatever the file says.

### Scientifically unresolved (decisions for you or Dan, not code defects)

1. **Generic labels.**
   - Dan wants generic SDSS/Cousins canonical curves.
   - That conflicts with the team decision of 2026-09-13 ("generic labels stay monochromatic until instrument recorded") and with protocol §8.
   - I did not map generic labels. The effect of adopting Bessell is shown only as decision support: `hypothetical_bessell_candidates.csv`.
2. **Dan's "NIR only matters at z ~ 10".** The literal 3.3 rule puts nominal J on the high side for z ≥ 3.07. His remark fits Lyα reaching J (z ≈ 9), not the 3.3 rule. Needs his confirmation.
3. **Meaning of "crosses".**
   - Production rule (unchanged): any nonzero response support at x ≥ 3.3.
   - Consequence: UVOT b and v always "cross", because of wings at the 10⁻⁵ level.
   - I report a weighted classification alongside it (below / tail / material / beyond) so a threshold can be chosen deliberately.
4. **Host term not MW-extincted on integrated rows (pre-existing asymmetry, not changed).**
   - Monochromatic rows: `(F·T_dust·T_gas + host)·T_MW`.
   - Integrated rows: `⟨F·T_dust·T_gas·T_MW⟩ + host`.
5. **Far-UV leak in dust-only configurations.**
   - The Trotter dust law returns T = 1 blueward of rest 912 Å (outside 0.3 < x < 10.97).
   - Both H I models default to `none`, so nothing absorbs there.
   - Trotter's thesis assumes total absorption beyond the Lyman limit. The repository's defaults do not.
6. **Bessell U is UX, which includes one airmass of atmosphere.** Decide which U you mean before any U-band data use it.
7. **Trotter's filter-level IGM approximation vs a continuous transmission.** They differ by up to 9.4 % (F775W, z = 7). That is a model choice, not an integration error (see I.1).

### Recommended next action

Install on your machine (Python ≥ 3.12, your real environment), then:

1. Run `RUN_TESTS.sh` and the existing pytest suite.
2. Run one real 090424 fit, with and without the legacy environment variables, and compare `best_fit.json`.
3. Take the generic-label decision (unresolved item 1) to Dan together with the E tables.

Your local checkout: see K.8. It already contains an earlier version of three of these files.

---

## B. Command / task audit

### B.1 Interpretation

The requirement, reconstructed from the meeting transcript and screenshots (quotes in `reports/2026_09_25_filter_integration_verification/`):

- **Integration rule** (Reichart): "if a filter function crosses 3.3 inverse microns, we're going to want to integrate it … If it's all on the lower side, then we won't. We'll just use the central frequency."
  - Literal reading: integrate unless all of the response support lies at rest x < 3.3.
  - A filter lying entirely on the high side is also integrated.
- **Accuracy target:** "a 10th of a percent or something, that's probably the equivalent of a hundred bins." I treated 0.1 % as the acceptance target and did not assume that 100 bins would achieve it.
- **Canonical systems** named in the meeting:
  - UVOT: CALDB effective areas, including White.
  - SDSS: canonical 2.5 m response.
  - Johnson–Cousins: Bessell (1990), explicitly "standardized representative passbands".
- **Screenshot advice:** do not truncate the tiny response wings.
- **Figures:** Trotter at z = 0, 1, 3, 5, 7, 9. Lamb & Reichart at z = 1, 3, 5, 10, 20, with a 20 %-width top hat, filter-integrated. Dan himself doubted the second can be made with real filters, because every filter is different.

### B.2 Ambiguities found

- **"Crosses" has two defensible meanings:** any support, or a material fraction. Resolved as in A, unresolved item 3.
- **Generic labels** (B, V, R, I, g, r, i, z, J, H, K, Rc, Ic): the canonical curves requested in the meeting conflict with the recorded team decision. Left as a decision.
- **"W"** in the data is a 97 GHz radio channel (9.7×10¹⁰ Hz), not UVOT White. White appears in none of the data files.
- **Lamb & Reichart citation.** The Δν = 0.2ν top hat is in astro-ph/0002034 ("Detectability…"), not in astro-ph/0002035.

### B.3 Corrections to my own earlier statements (protocol constraint 11)

1. **220101A K crossing.** I said K crosses. It is **undetermined**: nominal x = 2.545, and a response blueward of 1.700 µm would be needed.
2. **"090424 r, i never cross".** Also **undetermined**. Without the curve, the red side of r/i cannot be placed.
3. **My earlier crossing table** used "typical filter edges" that I made up. It is superseded by E, which uses real curves or nominal-only bounds.
4. **Suggestion to map g → SDSS, B → Bessell, etc.** Withdrawn. It conflicts with the team decision and with protocol §8.
5. **Adversarial numbers "0.67 % (UVW1) / 1.49 %" for a self-absorption turnover.**
   - Those were for *linear* log-log interpolation on a *kinked* test spectrum.
   - On a smooth `SpectralFluxModel` peak, linear gives 0.311 % and the new cubic gives 0.0043 %.
   - A spectrum with a true kink defeats any interpolant: 1.635 % with cubic vs 1.488 % with linear on the same case.
   - `test_adversarial_narrow_feature_undersampling.py` now reports both, as parts 4a and 4b.
6. **Earlier report, section 8: "N = 100 gives ≤ 0.02 % on every sharp case".** That measured the `photon_quadrature` primitive, not production. Production was worse than I said:
   - attenuation steps inside cells;
   - half-width ARF edge bins;
   - response-placed nodes when the host Lyman limit removes most of the band.

   The legacy integrator had errors up to 64 %. These are the reasons for the integrator changes in G.
7. **Earlier report, section 11: "attenuation is never compressed, so narrow features are safe".** True for compression, but incomplete.
   - A step inside a single tabulated cell (the dust-law domain edge at rest 912 Å, the Lyman series, the Lyman limit, the DLA) was still integrated as if it were constant across the cell.
   - Errors reached 4.6–16 % for bands with T ≥ 10⁻².
   - Fixed by step refinement.
8. **Comment on the node-placement example.**
   - I first wrote that IGM-only absorption at z = 3.5 shows the red-leak failure. It does not: with IGM only, the main band still dominates.
   - The failure needs a host Lyman-limit cut.
   - Corrected in `test_bandpass_numerics.py` and in the `mcmc.py` comment.
9. **Two `test_bandpass.py` expectations encoded the old algorithm to 12 decimal places.**
   - I changed them to "rel < 5×10⁻⁴ under the default, exact under the legacy environment".
   - Evidence: against the dense reference, the old sums are off by −7.26×10⁻⁵ and +9.12×10⁻⁵; the new ones by about 1.3×10⁻⁶.
   - This is the only place where I changed a pre-existing expected value, other than the H-1 case in `test_hydrogen_absorption.py`.

### B.4 Work from the interrupted run

Two items came from the run that was interrupted: `audit_filter_integration_criterion.py` and the provenance / metadata tests. I re-audited both. The criterion script reproduces its CSVs byte-for-byte, and the tests pass (8/8 and 2/2).

---

## C. Repository-context audit

### C.1 Files inspected

- **Core code:**
  - `jetfit/core/bandpass.py`
  - `jetfit/mcmc/mcmc.py` (`MCMCModels.__init__`, `model`, `model_bandpasses`, `model_extinction`, `integrate_spectral_bandpass`, `_node_extinction`)
  - `jetfit/core/hydrogen_absorption.py`
  - `jetfit/mcmc/trotter_extinction.py`
  - `jetfit/mcmc/input.py` (the `extinguishable` mask)
  - `jetfit/run.py` (`best_fit.json`)
  - `jetfit/models/base.py` (the `SpectralFluxModel` GS02 break shapes)
- **Data:**
  - `jetfit/resources/grbs/*/parameters.toml` and the observation CSVs
  - `run_configs/…/090424/obs.csv`
  - `filter_integration_inventory.csv` (the campaign inventory)
- **Earlier work:**
  - `reports/2026_09_10_trotter_extinction_review/FILTER_INTEGRATION_AUDIT.md` (team decision, 2026-09-13)
  - `scripts/audit_filter_integration.py`
- **Response files:** the six UVOT ARFs (FITS headers and checksums) and the two HST VOTables (PARAMs and checksums).
- **Existing tests** under `test/`.

### C.2 How the change fits the architecture

- **Where integration happens.** `MCMCModels.model()` evaluates the afterglow monochromatically at the CSV frequency. `model_bandpasses` then replaces the rows whose label has a verified response (`get_bandpass(label)` is not None) with `integrate_spectral_bandpass`.
- **No double counting.** `model_extinction` skips source dust, gas and MW on those rows, because they were applied inside the integral. This skip mask was already there, and I kept it.
- **What the changes touch:**
  - how `integrate_spectral_bandpass` places its sample points and quadrature cells;
  - how `Bandpass` reports its cell widths;
  - which bands are routed to integration (`bandpass_selective`, off by default).
- **What they do not touch:**
  - the attenuation physics (`_node_extinction`, the dust law, the Inoue / Trotter hydrogen models), apart from fix H-1;
  - the likelihood;
  - the priors;
  - monochromatic rows.
- **Switching it off.** Every numerical change has an environment switch back to the uploaded behavior (see "How to install").

---

## D. Scientific convention audit

**D.1 F_ν / F_λ.**
- `spectral_flux(t, ν)` returns F_ν in mJy at the observer-frame ν in Hz.
- The band average is the photon-weighted, AB-equivalent mean F_ν: ⟨F_ν⟩ = Σᵢ F_ν(c/λᵢ)·Tᵢ·wᵢ, with wᵢ ∝ R(λᵢ)Δλᵢ/λᵢ normalized to Σwᵢ = 1.
- A constant F_ν integrates to itself (checked for every real curve).

**D.2 Units.**
- Wavelengths are in Å inside `Bandpass`.
- The dust law takes x in µm⁻¹. Rest frame: x = (1+z)·10⁴/λ_obs[Å], the same as `mcmc.py`'s `(1+z)*wave_numbers` (`test_units_and_frame_conversion.py`, 7/7).
- Frequencies are in Hz.

**D.3 Frames.**
- Source dust is evaluated at the rest-frame x.
- IGM and host H I are evaluated at observed λ, using their own z-dependent rest-frame thresholds.
- MW dust is evaluated at the observed x = 1/λ.
- All attenuation is inside the integral, as a product at each wavelength (D.10).

**D.4 Photon vs energy counting.**
- Photon counting throughout. Count rate ∝ ∫F_λ A λ/(hc) dλ ∝ ∫F_ν A/λ dλ, which gives the weight R Δλ/λ.
- Energy counting would be weighted R Δλ/λ² relative to F_λ. `test_photon_vs_energy_weighting.py` shows the two differ (5/5).

**D.5 Bessell convention.**
- **What the paper says.** Bessell (1990) Table 2 tabulates the filter transmission × the 1P21 tube response (× atmosphere for UX/BX), normalized to the peak, in nm. The paper never states photon or energy counting.
- **Why λ·R(λ).** Treating the tabulated curve as λ·R(λ) rests on three later, independent sources:
  - Maíz Apellániz (2014) §2, quoted verbatim;
  - Bessell & Murphy (2012), App. A Eq. A9 (S′ = S·λ), and the Fig. 9 caption "Photonic passbands … Bessell (1990a)";
  - SVO `Generic/Bessell.*`, which has `DetectorType = 0` ("energy counter"). I retrieved this tag for U only.
- **Implementation.**
  - `lambda_weighted_to_ordinary_response` divides by λ.
  - `from_svo_votable` follows the file's DetectorType and raises if an explicit argument contradicts the tag.
- **What remains open.** Whether Young's (1963) 1P21 curve was a per-watt sensitivity is not stated.

**D.6 UVOT convention.**
- The CALDB ARFs give effective area in cm² (`HDUCLAS2 = SPECRESP`). That is an ordinary R(λ), not photon-pre-weighted. Wavelengths are vacuum (space instrument).
- **Correction:** the ARF rows are 10 Å *bin averages* (WAVE_MIN..WAVE_MAX). Edge bins therefore have full width.
  - The uploaded code gave the two edge bins half width, as for point samples.
  - It now uses full width. Legacy switch: `JETFIT_BANDPASS_ARF_EDGES=half`.
  - Effect: of order 10⁻⁴ on a band average (see B.3 item 9).
- **Photometric system:** some legacy UVOT values may be on a Vega or flight system rather than AB (the team's 2026-09-13 caveat). Not re-examined here.

**D.7 SDSS convention.** No file is present. The meeting describes the canonical 2.5 m on-sky response (1.3 airmass at APO), which I have not verified. The loader follows the file's DetectorType.

**D.8 NIR convention.** There is no NIR curve in the repository. J, H and K in the data are generic labels with no instrument recorded. 2MASS was not added, because no data row could justify it without inventing provenance.

**D.9 Normalization.** Weights are normalized to 1 over the curve's nonzero support. No extrapolation outside the curve (checked for every curve).

**D.10 Extinction and hydrogen.**

Integrated rows:
⟨F⟩ = Σ F_int(c/λᵢ) · T_dust((1+z)/λᵢ) · T_HI(λᵢ) · T_MW(1/λᵢ) · wᵢ

Source dust on monochromatic rows is only applied when 9×10¹³ ≤ ν ≤ 2.99×10¹⁵ Hz. This is the pre-existing `input.py` mask, marked "TODO: Temp use CCM range", and I did not change it.

Dust domain:
- The Trotter dust law is defined for 0.3 < x < 10.97. 10.97 corresponds to rest 912 Å.
- Outside that range T = 1, which is a step at the domain edge.
- These limits are now named constants (`TROTTER_X_MIN/MAX_INV_MICRON`), so the integrator knows where the step is. The values are unchanged.

---

## E. Filter inventory and the 3.3 µm⁻¹ calculation

Full tables (every pair, with nominal λ, x_nominal, the λ at which x = 3.3, the support, f_beyond and the evidence) are in `reports/2026_09_25_filter_integration_verification/`:

- `criterion_table.{csv,md}`: 138 pairs, 15 events, from the campaign inventory.
- `observation_files/criterion_table.{csv,md}`: 167 pairs, 18 events, read directly from the observation files in the repository (`inventory_from_observation_files.py`).

Definitions:

- λ₃.₃ = (1+z)/3.3 µm. A response crosses if it has nonzero weight at λ < λ₃.₃.
- f_beyond = the photon-weight fraction at x ≥ 3.3. Classes: below (0), tail (< 10⁻³), material, beyond (> 1 − 10⁻³).

| class | campaign (138) | observation files (167) |
|---|---:|---:|
| UVOT/HST, real curve: entirely beyond | 30 | 35 |
| UVOT/HST, real curve: material | 11 | 12 |
| UVOT/HST, real curve: tail only | 3 | 3 |
| UVOT/HST, real curve: below | 0 | 0 |
| generic label, certain to cross (nominal λ itself beyond) | 32 | 42 |
| generic label, undetermined (no curve) | 56 | 68 |
| radio / mm (not applicable) | 6 | 7 |

- **Tail-only pairs:** 090424 V (6.0×10⁻⁴), 221009A B (3.4×10⁻⁵) and 221009A V (6.6×10⁻⁵). The production rule still integrates them, which is the correct literal reading.
- **All 44 verified pairs are integrated by the production default.**

High-z pairs (campaign inventory):

| event | z | λ₃.₃ (µm) | filter | nominal λ (µm) | x_nominal | result |
|---|---|---|---|---|---|---|
| 220101A | 4.610 | 1.700 | F775W / F125W | 0.769 / 1.249 | 7.30 / 4.49 | real curve, entirely beyond |
| 220101A | 4.610 | 1.700 | r, R, i, I, z, J | 0.62–1.25 | 4.49–9.00 | certain |
| 220101A | 4.610 | 1.700 | H | 1.647 | 3.406 | certain (3 % margin) |
| 220101A | 4.610 | 1.700 | **K** | 2.204 | 2.545 | **undetermined** (corrected, B.3) |
| 210905A | 6.318 | 2.218 | i, Ic, z, J, H | 0.76–1.65 | 4.44–9.62 | certain |
| 210905A | 6.318 | 2.218 | K | 2.204 | 3.320 | certain but marginal (0.6 %) |

- In the observation files, the 220101A HST points carry generic labels (`i`, `J`) rather than F775W / F125W. So production integrates them only via the campaign inventory. Check which file the fits actually read.
- **UVOT b and v "cross" even at z = 0** under the any-support rule. Their blue wings reach 1900 / 2220 Å at about 10⁻⁵ of peak. This is why the tail class is reported.
- `hypothetical_bessell_candidates.csv` shows how the 12 undetermined B/V/R/I rows would be classified if the team adopted Bessell. Decision support only; no production code uses it.

---

## F. Response provenance (responses actually used)

| label | source file | instrument / system | kind | tabulation | convention → transformation | status |
|---|---|---|---|---|---|---|
| uvw2 | `swuw2_20041120v105.arf` | Swift/UVOT (TELESCOP=SWIFT, INSTRUME=UVOTA) | instrument, actual | 10 Å bins | effective area cm² → R Δλ/λ | SHA-256 ✓, CAL_QUAL latest per CALDB index 2026-09-13 |
| uvm2 | `swum2_20041120v105.arf` | Swift/UVOT | instrument | bins | same | ✓ |
| uvw1 | `swuw1_20041120v106.arf` | Swift/UVOT | instrument | bins | same | ✓ |
| uvot-u | `swuuu_20041120v104.arf` | Swift/UVOT | instrument | bins | same | ✓ |
| uvot-b | `swubb_20041120v104.arf` | Swift/UVOT | instrument | bins | same | ✓ |
| uvot-v | `swuvv_20041120v104.arf` | Swift/UVOT | instrument | bins | same | ✓ |
| F775W | SVO `HST/WFC3_UVIS2.F775W` VOTable | HST/WFC3 (filter + CCD + instrument) | instrument | points | DetectorType = 1 (photon) → as-is → R Δλ/λ | pivot matches SVO to 5×10⁻⁹ |
| F125W | SVO `HST/WFC3_IR.F125W` VOTable | HST/WFC3 | instrument | points | DetectorType = 1 | same |

- **Slots with no file, which return `None`:**
  - SDSS u, g, r, i, z;
  - Bessell U, B, V, R, I (the canonical system);
  - UVOT White (candidate file `swuwh_20041120v104.arf`; not in any data).
- **What `response_source(label)` returns:** `{kind, reason, file}`. Every other label is `monochromatic` with a reason, and none is mapped by guesswork.
- **`best_fit.json` records** the treatment of each band at the best-fit z, plus every integrator setting.
- **Fetch instructions** (URLs, checksums, what to verify): `RESPONSE_CURVE_PROVENANCE.md`.

---

## G. Numerical validation

### G.1 Reference method

`test/reference/dense_bandpass_reference.py` shares no quadrature code with production:

- it resamples each curve at 16 sub-points per cell, linear in λ;
- it evaluates the intrinsic spectrum at every point;
- it splits cells exactly at every attenuation breakpoint.

It calls production only for the physics functions (dust, H I, spectral model). That is deliberate: the integration is under test here, not the physics. The physics is tested independently in H.

### G.2 Production method

**Uploaded:**
- Cells: trapezoid on the tabulated grid.
- Intrinsic spectrum: 16 response-quantile nodes, interpolated linearly in log-log.
- Attenuation: evaluated at tabulated points only.

**New default** (only when `JETFIT_BANDPASS_INTEGRATION=verified`):
1. Build the photon cells. ARF bins have full-width edges.
2. **Refine at attenuation steps.** Split a cell into 8 wherever an attenuation breakpoint falls inside it, or where |Δln T| > 0.1 across it. Weight is conserved exactly. Breakpoints: the dust domain edges, the Lyman series λ_j(1+z), and the Lyman limit.
3. **Place the 16 intrinsic-spectrum nodes at quantiles of the transmitted weight w·T,** not of w.
4. **Interpolate** ln F in ln λ with a not-a-knot cubic spline. Models flagged `sharp` are evaluated at every point.
5. **Sum** Σ F·T·w.

### G.3 Results

Source: `reports/.../convergence/convergence_summary.md`. 10,852 cases:
- all 8 real curves;
- z from 0 to 10;
- A_V from 0 to 2;
- IGM none, Inoue or Trotter;
- host H I none or Trotter, with N_HI from 10²⁰ to 10²²;
- three intrinsic families: power laws; GS02 breaks including self-absorption; kinked.

| variant | cases > 0.1 % | max rel. error |
|---|---:|---:|
| legacy16 (uploaded) | 1,776 | 6.4×10⁻¹ |
| legacy_full (uploaded, every point) | 1,287 | 6.4×10⁻¹ |
| new8 | 0 | 4.0×10⁻⁴ |
| **new16 (default)** | **0** | **3.3×10⁻⁴** |
| new32 | 0 | 3.3×10⁻⁴ |
| new_full | 0 | 3.3×10⁻⁴ |

- The residual floor of about 3×10⁻⁴ is shared by every new variant, including full resolution. So it is not caused by node compression. It is some mix of the tabulated-cell rule and the reference's own error (G.5), and I did not separate the two.
- Split by transmitted fraction T:
  - for T ≥ 10⁻², new16's maximum is 2.6×10⁻⁴ (study C) and 8.9×10⁻⁵ (study A);
  - as absolute error in units of the unattenuated band flux, the maximum is 2.1×10⁻⁴.

### G.4 Worst cases, and which change fixes each

| mechanism | uploaded error | fixed by |
|---|---|---|
| step inside a cell (dust domain edge at rest 912 Å, Lyman series, Lyman limit, DLA) | 4.6–16 % for bands with T ≥ 10⁻²; up to 64 % for T < 10⁻⁴ | refinement |
| ARF half-width edge bins | about 10⁻⁴ | full-width bins |
| self-absorption turnover between nodes, linear interpolation | 0.2–0.3 % | cubic |
| host Lyman limit removes the main band, leaving the red leak | 2.9 % | transmitted-weight nodes |
| intrinsic spectrum with a true kink | 1.6 % (cubic), 1.5 % (linear) | not fixable by any interpolant. `sharp = True` forces full evaluation. The production GS02 models are smooth. |

- **Rejected:** an adaptive fallback driven by |cubic − linear|. It missed kinked cases with 0.19 % error.

### G.5 Limits of the claim

The reference was self-checked on a random subset of 434 cases, comparing 16 against 32 sub-points (`convergence_reference_selfcheck.txt`). Largest change, by transmitted fraction:

| T | cases | largest change |
|---|---:|---:|
| T ≥ 10⁻² | 335 | 1.9×10⁻⁴ |
| 10⁻³ ≤ T < 10⁻² | 17 | 1.1×10⁻⁴ |
| 10⁻⁴ ≤ T < 10⁻³ | 28 | 2.3×10⁻⁴ |
| T < 10⁻⁴ | 54 | 2.8×10⁻³ (at T ≈ 10⁻¹⁴) |

- **T ≥ 10⁻⁴:** a conservative bound on production's true error is the measured 3.3×10⁻⁴ plus the reference's uncertainty of 2.3×10⁻⁴, about 5.6×10⁻⁴. That is still inside the 0.1 % target.
- **T < 10⁻⁴:** the target cannot be certified. The absolute errors there are below 2×10⁻⁸ of the unattenuated flux.

### G.6 Cost

Source: `benchmark_bandpass_integration.txt`. This sandbox, numba shimmed.

| band | new default | uploaded default | extra per band evaluation |
|---|---:|---:|---:|
| uvw1, z = 0.544 | 3.8 ms | 1.7 ms | +2.1 ms |
| uvw1, z = 2.5 | 4.9 ms | 1.4 ms | +3.5 ms |
| F775W, z = 6.3 | 14.4 ms | 5.2 ms | +9.1 ms |

- Refinement dominates the extra cost.
- The number of model evaluations per band is unchanged.
- Against the team's measured 0.82 s per 16-node likelihood for 090424, the estimate is about +15 ms, i.e. < 2 %. This is an estimate, not a measurement on your machine (see A, implemented item 4).

### G.7 Effect on fluxes vs the upload

Probe: 8 bands × 17 redshifts × 3 absorption configurations (408 configurations, 790 finite values).

- Median change: 3.6×10⁻⁴.
- 36 % of values change by more than 0.1 %.
- Largest change: 22.9 %, for uvw2 at z = 2.9 with Inoue IGM + host H I, where the band flux is about 6×10⁻⁵ of unattenuated. That is the regime in which the legacy integrator had its largest errors (G.4).
- These are changes relative to the upload, not errors. Their correctness is established by G.3.

---

## H. Hydrogen validation

**Old bug (H-1).** `trotter2011_igm_filter_transmission` applied the per-filter forest factor to every wavelength in the band, including flux redward of observed Lyα, which the forest cannot absorb.

**Correct behavior** (Trotter 2011 §3.4.2): the factor applies only where the band overlaps the forest window. Blueward of the source Lyman limit the flux is dark.

**Independent reference** (inside `test_hydrogen_bandpass_regression.py`):
- Eq. 3.46 written out directly: b₁ = −0.20184, θ₁ = 41.4538°, z₁ = 4.10, b₂ = 1.18711, θ₂ = 79.12°, z₂ = 6.15.
- Eq. 3.39 for the host DLA, with ν_Lyα = 2.46605×10¹⁵ Hz.
- Integrated on its own dense grid.
- It does not use production's hydrogen formulas. It does use production's source-dust law in case 7 and the Inoue model in case 6; that shared physics is labelled as such in the test output.

| case | old error | new error |
|---|---:|---:|
| 1. straddles Lyα, uvot-u z = 1.852 | 4.4 % | 6×10⁻⁷ |
| 1. straddles Lyα, F775W z = 5.291 | 70.7 % | 3×10⁻⁸ |
| 2. entirely redward | 3×10⁻⁹ (bug inactive) | 3×10⁻⁹ |
| 3. entirely inside the forest | 3×10⁻⁹ (bug inactive) | 3×10⁻⁹ |
| 4. straddles the Lyman limit, z = 7.388 | — | 4×10⁻⁸ |
| 5. host DLA, N_HI = 10²⁰ / 10²¹ / 10²² | — | 4×10⁻⁶ / 1×10⁻⁶ / 3×10⁻⁷ |
| 6. Inoue, straddling (u z = 1.85; F775W z = 5.29 and 7.39) | — (shared physics; integration only) | ≤ 9×10⁻⁷ |
| 7. dust × Trotter IGM × DLA | — | 5×10⁻⁵ (averaging each factor first would give 3.3 %) |

- **Old vs new code:** the pre-fix function body is re-typed in the test and swapped in for the fixed function, so both run through the same production integrator.
- **Test results:** `test_hydrogen_bandpass_regression.py` 19/19; `test_hydrogen_absorption_audit.py` 20/20; `test_hydrogen_absorption.py` 12/12. One expectation in the last file was updated to the corrected behavior; the old value encoded the bug.

---

## I. Trotter and Lamb–Reichart validation

### I.1 Trotter Fig. 3.24 (z = 0, 1, 3, 5, 7, 9)

Source: `compare_trotter_lamb_reichart.py` → `trotter_lamb_reichart/`.

**Reproduced.** Six anchor features read off the published figure agree within 0.05 dex:
- log T just blueward of observed Lyα: z = 3 gives −0.134 vs −0.13; z = 5 gives −0.789 vs −0.80;
- the source Lyman-limit cutoff frequency at z = 3, 5, 7 and 9: agreement to 0.003 dex.

**Filter-integrated version.** Each real band's integrated transmission at its pivot, compared with the continuous curve:
- **No forest or Lyman limit in the band (15 points):**
  - production filter integration matches the continuous-curve integral to 2×10⁻⁶;
  - monochromatic evaluation at the pivot differs by up to 1.3 % (uvw1 at z = 0).
- **Forest or Lyman limit inside the band (19 points):**
  - monochromatic can be wrong by 100 %;
  - Trotter's filter-level IGM (one factor per filter, Eq. 3.46) differs from integrating a continuous transmission by up to 9.4 % (F775W at z = 7).
  - That 9.4 % is the difference between two models (Trotter's filter-level parameterization vs a continuous forest), not an integration error. Which one is intended is a modelling choice.
- **Fully absorbed (14 points):** drawn as open markers below the plotting floor. They are not used in comparisons.

Figure: `fig_trotter_324_filter_integrated.png`.

**Not reproduced:** the pixel-level figure. I do not have the numerical data behind it, and I did not digitize it beyond the six anchors.

### I.2 Lamb & Reichart (2000)

**Reproduced.** The Δν = 0.2ν frequency-space top hat (`test_lamb_reichart_tophat.py`, 5/5). Figure `fig_lamb_reichart_style.png` compares, at z = 1, 3, 5, 10 and 20:
- the unfiltered transmission;
- the 20 % top hat;
- real-filter integration.

**What differs, and why.**
- **Substitutions:**
  - The absorption model is Inoue 2014, not L&R's Zuo & Lu / Reichart forest model, which is not in the repository and which I did not implement.
  - The spectrum is ν⁻¹, not GRB 970228's SED, which is not available.
- **Agreement with the top hat.** Real filters agree with the 20 % top hat to a few percent where the band is unabsorbed.
- **Where they diverge, by orders of magnitude.** At z ≥ 10, the real UVOT band averages are set entirely by the red-leak wings. For uvot-b at z = 20, the real filter-integrated value is 10¹⁴⁴ times the top hat's. A top hat has no wings.
- This confirms Dan's doubt: a Lamb & Reichart-style continuous curve cannot be "filter-integrated" with real filters in any way that is meaningful across filters.

---

## J. Tests

Results are from a copy built by applying `filter_integration.patch` to the upload and running under the stub set described in K. The uploaded tree was run the same way for comparison.

```text
Targeted tests:      205 passed / 205 run
                     14 standalone scripts; plus 5 checks UNAVAILABLE (not counted as passing):
                     test_bessell_table2_primary_source needs the Bessell data files, which are not present
  test_hydrogen_bandpass_regression         19/19
  test_real_response_curves                 80/80
  test_bandpass_convergence                  8/8
  test_bandpass_selection                   10/10
  test_independent_reference_integration    11/11
  test_adversarial_narrow_feature_undersampling 7/7
  test_bessell_convention                   17/17
  test_bessell_table2_primary_source        13/13 (+5 unavailable)
  test_dust_hydrogen_ordering                5/5
  test_lamb_reichart_tophat                  5/5
  test_trotter_filtered_vs_unfiltered_consistency 5/5
  test_photon_vs_energy_weighting            5/5
  test_sdss_bessell_uvot_white_slots        13/13
  test_units_and_frame_conversion            7/7
Bandpass tests:      41 passed / 44 run   (test_bandpass_numerics 14/14, test_bandpass_provenance 8/8,
                     test_bandpass_selective_integration 8/8, test_bandpass 11/14: 1 failure + 2 errors,
                     all need real dust_extinction.CCM89; identical on the upload)
Hydrogen tests:      32 passed / 32 run   (test_hydrogen_absorption 12/12, test_hydrogen_absorption_audit 20/20)
                     plus test_hydrogen_bandpass_regression 19/19 (counted under Targeted)
Extinction tests:    104 passed / 105 run (test_extinction 5/5, test_extinction_full_original 79/79,
                     test_trotter_extinction 7/7, test_extinction_model_selection 13/14: 1 error, needs real CCM89;
                     identical on the upload)
Full suite:          suites that import under stubs: 200 passed / 2 failed / 3 errors / 0 skipped of 205 run
                     (the above + test_utils 4/4, test_plots 2/2, test_run_metadata 2/2,
                      test_structjet_swept_mass_core_params 2/2,
                      test_models 13/14 with 1 failure identical on the upload)
                     plus test_values: 0/7 (7 errors, astropy.units stub), identical on the upload
Unavailable tests:   test_priors (ImportError: `PowerLawPrior` from `jetfit.mcmc.priors`; identical on the upload),
                     test_basemodels (astropy.constants m_e), test_jetsimpy (jetsimpy),
                     test_original_jetfit (jetfit.core.defns, absent from the upload),
                     test_spectral_flux (scienceplots), test_plot_extinction (synphot),
                     test_hydrogen_absorption_campaign (synphot),
                     test_dynamic_dispatch_policy and test_core_physical_parameterization (pytest not installed),
                     plus the CCM89 cases above.
                     None of these is counted as passing.
```

Notes on these results:

- **Every failure and error is reproduced exactly on the uploaded tree under the same stubs.** That rules out a regression the stubs can see. It does not make those tests pass.
- **The `test_models` failure (`test_absorption_frequency_amc`, 0.870 vs 1.0) is not explained.** It appears identically on the upload, and I did not determine its cause. Recheck it on your machine.
- **The acceptance tests do not share the code under test.** This covers the hydrogen regression, real curves, independent reference, convergence and Bessell tests. They compare against independent references (`test/reference/`), primary sources (the Bessell PDF), or file metadata (FITS WAVE_MIN/MAX, SVO pivots).
- **Where a test shares production physics, it says so** in its output (H, case 6).
- **The wiring tests call production directly** (`test_bandpass_selection`, `test_bandpass_provenance`, `test_bandpass_numerics`). They show that the code does what it was designed to do, not that the design is scientifically right.

---

## K. Environment limitations

| # | limitation | what it prevents me from verifying |
|---|---|---|
| 1 | PyPI blocked, so no real astropy, emcee, dust_extinction, jetsimpy, synphot or scienceplots | Any test in J's unavailable list; whether `test_models` (0.870 vs 1.0) is only a stub artefact; the CCM89 values |
| 2 | Numpy-equipped Python here is 3.11. `jetfit/mcmc/parameters.py` and `scripts/plot/base.py` use 3.12-only f-strings, and `priors.py`, `utils.py` and `ampy.py` need ≥ 3.10 (all in the upload). | Import of the unmodified repo. I tested in copies with those lines requoted, giving identical runtime strings. My changes add no syntax newer than 3.9. |
| 3 | SVO and HEASARC downloads blocked (403) | SDSS, Bessell and White curves; SDSS DetectorType; the Bessell V/B/R/I DetectorType tags (only U retrieved); latest CAL_QUAL for White |
| 4 | Instrument provenance for generic labels is absent (no Instrument column; `reports/220101A_data_decisions/` missing; manifest and Share_Folder external) | The 3.3 classification of the 56–68 undetermined pairs; whether any generic label should use an instrument curve |
| 5 | Lamb & Reichart forest model and 970228 SED unavailable | A like-for-like L&R figure (I.2 uses substitutes) |
| 6 | Trotter Fig. 3.24 underlying data unavailable | A pixel-level match beyond the 6 anchors |
| 7 | No real fit run (needs your environment and VegasAfterglow) | Best-fit parameter shifts and real likelihood time with the new integrator |
| 8 | **Your computer (seen through the link this session gained at the end):** your `PycharmProjects/VegasJetFit` folder on Windows, branch `jonathan-mac-version` | Details below this table |

Details for item 8, your linked checkout:

- **What is already applied.** It contains my *earlier* versions of `bandpass.py`, `hydrogen_absorption.py` and `mcmc.py`, plus the current `bessell_convention.py`. The file hashes match my earlier delivery.
- **What is not.** None of the new tests or scripts, and not the `trotter_extinction.py` / `run.py` changes.
- **Its environment cannot run the repo.** The PyCharm interpreter and `.venv` are Python **3.9**, but the repo needs ≥ 3.12 even before my changes (item 2).
- **I could not run tests there.** The linked shell has Python 3.10, no scipy and no package access.
- **I made no changes to that folder.**

---

## L. Remaining work

### L.1 Required for scientific correctness

1. Run the unavailable tests (J) in a real ≥ 3.12 environment. Confirm the `test_models` and CCM89 results match the upload's behavior.
2. Decide how generic labels are handled (A, unresolved item 1). Then either record instrument provenance per data row (preferred, with an SVO filter ID) or adopt canonical systems explicitly.
3. Ask Dan to confirm the meaning of "crosses" (any support vs material fraction) and the NIR / z remark.
4. Decide on Lyman-limit handling in dust-only configurations (A, unresolved item 5).
5. Decide on the host term's MW extinction on integrated rows (A, unresolved item 4).
6. Decide which filter-level IGM model is intended: Trotter's per-filter factor or a continuous forest. They differ by up to 9.4 %.
7. Confirm that the 220101A fits read the HST labels (F775W / F125W), not the generic `i` / `J` of the observation file.

### L.2 Required for production readiness

1. Install the change set (see "How to install") and run one real 090424 fit with the default settings and with the legacy settings. Compare `best_fit.json` and the likelihood time.
2. If any data will use SDSS, Bessell or White, fetch those files following `RESPONSE_CURVE_PROVENANCE.md`. Then run `test_bessell_table2_primary_source` (the 5 unavailable checks become live) and extend `EXPECTED_PIVOT_WINDOW`.
3. Move your PyCharm interpreter to Python ≥ 3.12.

### L.3 Useful but optional

1. Cache `photon_quadrature` and the refined cells per `(band, z)` inside `get_bandpass`'s cache boundary. Refinement is most of the +2–9 ms.
2. Numba-compile `_refined_attenuation_quadrature`.
3. Digitize Trotter Fig. 3.24 for a full-curve comparison.

---

## Intentional behavior changes (old / new / why / test)

Changes 3–6 apply only when bandpass integration is on.

1. **H-1, Trotter IGM filter transmission** (`hydrogen_absorption.py`).
   - Old: forest factor on the whole band.
   - New: only on the forest overlap.
   - Why: Trotter §3.4.2.
   - Test: H.
2. **Selective integration** (`mcmc.py`). Opt-in `bandpass_selective`, off by default. Test: `test_bandpass_selective_integration`.
3. **Attenuation-step refinement.**
   - Old: steps inside a cell were ignored.
   - New: cells split.
   - Why: G.4.
   - Test: `test_bandpass_numerics`, convergence study.
   - Legacy: `JETFIT_BANDPASS_REFINE=0`.
4. **Cubic log-log interpolation.**
   - Old: linear.
   - Why: turnovers.
   - Test: `test_bandpass_numerics`, adversarial 4b.
   - Legacy: `JETFIT_BANDPASS_INTERPOLATION=linear`.
5. **Transmitted-weight node placement.**
   - Old: response-weight quantiles.
   - Why: absorbed bands.
   - Test: `test_bandpass_numerics`.
   - Legacy: `JETFIT_BANDPASS_NODE_PLACEMENT=response`.
6. **ARF edge bins at full width.**
   - Old: half width.
   - Why: ARF rows are bins (D.6).
   - Test: `test_real_response_curves`, `test_bandpass`.
   - Legacy: `JETFIT_BANDPASS_ARF_EDGES=half`.
7. **SVO loader follows DetectorType.** Bundled HST files are tagged 1, so there is no change for them. Test: `test_bessell_convention`.
8. **`best_fit.json` records all integrator settings and each band's treatment.** Test: `test_run_metadata`.

## Design pseudocode (per change)

```text
refine_photon_cells(λ, w, lo, hi, select, breakpoints, n=8):
    select = breakpoint in (lo,hi)  or  |ln T(lo) − ln T(hi)| > 0.1  or  exactly one edge dark
    for each selected cell: cut at breakpoints inside it, split each piece into n equal parts,
        node = midpoint, sub-weight = w · ∫dλ/λ(part) / ∫dλ/λ(cell)      # Σw conserved exactly
integrate_spectral_bandpass(model, band, t, params):
    λ, w, lo, hi = band.photon_cells()
    if refine: λ, w = refine_photon_cells(..., T=_node_extinction at unique edges, breakpoints=_attenuation_breakpoints(z))
    T = _node_extinction(λ)                       # dust((1+z)/λ) · H I(λ) · MW(1/λ)
    if nodes is None or model.sharp: F = model(λ)
    else:
        idx = quantile_nodes(λ, w·T, N) (or response quantiles) ∪ {ends}
        F = exp(CubicSpline(ln λ[idx], ln model(λ[idx]))(ln λ))   # linear if <4 nodes
    return Σ F·T·w
requires_bandpass_integration(band, z): any(w>0 where (1+z)·1e4/λ ≥ 3.3)
response_source(label): instrument | canonical_system | monochromatic(reason)
```

## File changes (against the upload)

**Modified:**
- `jetfit/core/bandpass.py`: cell widths, bins vs points, `photon_cells`, `quantile_nodes`, `refine_photon_cells`, DetectorType, `response_source`, the 3.3 predicate, and the SDSS / Bessell / White slots.
- `jetfit/mcmc/mcmc.py`: integrator (G.2), selective mode, `bandpass_treatment`, breakpoints.
- `jetfit/core/hydrogen_absorption.py`: H-1 and `hydrogen_step_wavelengths`.
- `jetfit/mcmc/trotter_extinction.py`: named domain constants; values unchanged.
- `jetfit/run.py`: metadata.
- `test/core/test_bandpass.py`: two expectations (B.3 item 9).
- `test/core/test_hydrogen_absorption.py`: one H-1 expectation.
- `test/test_run_metadata.py`: one new test.

**New:**
- **Production:** `jetfit/core/bessell_convention.py`.
- **Tests:**
  - 16 in `test/core`: the 14 standalone scripts listed in J, plus `test_extinction_full_original.py` and `test_hydrogen_absorption_audit.py`;
  - 3 in `test/mcmc`: `test_bandpass_numerics`, `test_bandpass_provenance`, `test_bandpass_selective_integration`;
  - `test/reference/` with 4 modules, none of which imports the production quadrature.
- **Scripts:** `audit_bandpass_convergence.py`, `audit_filter_integration_criterion.py`, `inventory_from_observation_files.py`, `compare_trotter_lamb_reichart.py`, `benchmark_bandpass_integration.py`, `hypothetical_bessell_classification.py`. Each regenerates its report files.
- **Reports:** `reports/2026_09_25_filter_integration_verification/`.
- **Docs:** this file and `RESPONSE_CURVE_PROVENANCE.md`.

## How to install and test on your machine

1. Use Python ≥ 3.12 with your normal requirements.
2. **Install the files. Easiest route:** copy everything under `repo_files/` over the repository root. The paths match, and this also replaces the earlier versions already in your checkout.
3. **Or, with git:** first restore the three earlier-patched files with `git checkout -- jetfit/core/bandpass.py jetfit/core/hydrogen_absorption.py jetfit/mcmc/mcmc.py`, then run `git apply --check filter_integration.patch && git apply filter_integration.patch`.
4. Run the tests: `./RUN_TESTS.sh .` and then `python -m pytest test/`.
5. Run a fit with integration on: `JETFIT_BANDPASS_INTEGRATION=verified`.
6. To reproduce the uploaded numerics exactly, set:
   ```text
   JETFIT_BANDPASS_REFINE=0
   JETFIT_BANDPASS_INTERPOLATION=linear
   JETFIT_BANDPASS_NODE_PLACEMENT=response
   JETFIT_BANDPASS_ARF_EDGES=half
   ```
7. Regenerate the reports, if wanted: each script's docstring gives its command line. The convergence study takes about 10 minutes.
8. `reports/` is in `.gitignore`. To track the new report folder in git, add it with `git add -f`, as was done for the existing `reports/2026_09_10_trotter_extinction_review/`.
