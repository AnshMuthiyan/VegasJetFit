# Filter integration and absorption: implementation of the 2026-10 team decisions

> **2026-10-06 final audit:** see `FINAL_AUDIT.md`. Two corrections to this report.
> 1. `trotter2011_igm_filter_transmission` has been **restored** as a reference-only function. It is not reachable from production.
> 2. The VegasAfterglow time-grid issue (section 12, item 1) also affects the *monochromatic* model at every call's earliest times: up to −41% (UVOT u) and −44% (X-ray) for 090424, with ΔlnL ≈ 150. It is not specific to integration.
>
> The meeting transcript is now available, and section 0 of `FINAL_AUDIT.md` checks the implementation against it.

Prepared 2026-10-06. The implementation follows the handoff "Implementation handoff — filter integration and absorption". No meeting transcript was available to me, so the handoff text is the record of the decisions used here. This report supersedes the open questions in `reports/2026_09_25_filter_integration_verification/DECISION_SUMMARY_FOR_DAN.md`. Decisions 1–3 of that summary are now resolved. Decision 4 is now treated as temporary, as the handoff instructs.

Supporting data are in `data/` next to this file. The scripts that produced them are in `scripts/implementation_2026_10/`.

## Bottom line

**Five changes were made:**
- Each response curve now carries a documented convention, and that convention selects the integration measure.
- Attenuation is a function of wavelength. It is multiplied into the spectrum before response integration, everywhere.
- The Trotter IGM is now evaluated continuously in wavelength. The per-filter scalar has been removed.
- The 3.3 µm⁻¹ rule is "any part of the actual response crosses". There is no fractional threshold, and it is now the default whenever integration is on.
- An observed band whose convention is unknown is refused rather than guessed.

**Current production fits are unchanged.**
- GRB 090424: across 20 posterior walkers, fluxes and log-likelihoods are bit-identical before and after, with integration on and with it off.
- The 52 real event/band pairs: all 104 cases (no IGM and Inoue IGM) are bit-identical. Their error against the independent dense reference is ≤ 0.0013%.
- The only numerical change appears when the `trotter2011` IGM is switched on, which no event does today. On the real pairs that change is at most 0.88%. At high redshift it reaches 22–71%.

**One pre-existing problem outside this change was found and needs a decision.**
- For the VegasAfterglow model, `spectral_flux` depends on which other times are requested in the same call.
- Band integration requests only one band's times, so the earliest rows of each band differ by up to 31% from what the monochromatic path evaluates. The details are in "Issues needing a decision", item 1.

All tests pass apart from 5 failures and 5 collection errors. Those 10 are pre-existing, identical in the before tree, and caused by the environment or by stale tests (see "Full test results").

## 1. Files changed

Twenty-one files were changed relative to the 2026-09-25 tree: 20 modified and 1 new test file. This report, its `data/` folder and the three `scripts/implementation_2026_10/` scripts are also new.

| File | What changed |
|---|---|
| `jetfit/core/bandpass.py` | **Module docstring:** states the three conventions, their measures and the attenuation ordering.<br>**`Bandpass`:** gains `response_convention` (`photon` / `energy` / `unknown`) and `convention_basis`.<br>**`from_ogip_arf`:** sets `photon`.<br>**`from_svo_votable`:** follows the file's `DetectorType` tag; with no tag the band is `unknown`; an explicit convention that contradicts the tag raises; values are kept as published (no division by λ).<br>**Quadrature:** `quadrature()`, `quadrature_cells()` and `support_angstrom()` are new. `photon_quadrature` and `photon_cells` remain as aliases. Weights come from `_measure_weights()`, and the photon arithmetic is bit-identical to before.<br>**`pivot_wavelength_angstrom`:** convention-aware.<br>**`requires_bandpass_integration`:** uses the blue edge of the bluest nonzero cell. The `min_crossing_weight_fraction` knob was removed.<br>**Bessell loader:** uses `energy`.<br>**`response_source`:** reports the convention and its basis. |
| `jetfit/core/bessell_convention.py` | The docstring is rewritten: Bessell curves are stored as published and integrated with the energy measure. `lambda_weighted_to_ordinary_response` is kept as the documented equivalence. |
| `jetfit/core/hydrogen_absorption.py` | `trotter2011_igm_filter_transmission`, the per-filter scalar, is **removed**.<br>It is replaced by `trotter2011_igm_transmission(λ, z)`: Eq. 3.41 at z_abs = λ/1215.67 − 1, zero blueward of the source Lyman limit, one redward of observed Lyα.<br>`hydrogen_transmission` no longer takes `igm_z_f`, `igm_delta_z_f` or `igm_delta`. |
| `jetfit/models/trotter_lyman_alpha.py` | `trotter_igm_optical_depth()` is new: vectorized Eq. 3.41 with named Table 3.6 constants. `calculate_igm_transmission` uses it, with identical arithmetic. The per-filter helpers and `TrotterIGMPrior` are kept, documented as reference only. |
| `jetfit/mcmc/mcmc.py` | **Selective integration:** now the default (`JETFIT_BANDPASS_SELECTIVE` defaults to `1`; `=0` integrates every verified band).<br>**Unknown conventions:** `MCMCModels.__init__` raises if an observed band has an `unknown` convention while integration is on.<br>**Hydrogen:** `_trotter_igm_kwargs` is removed. Every band-path and monochromatic-path call to `hydrogen_transmission` is per-wavelength.<br>**Documentation:** the pipeline docstrings are rewritten, and the comments now cite the 2026-09-25 numbers, including the warning that kinks are not auto-detected.<br>**Metadata:** `bandpass_treatment` reports the convention. |
| `jetfit/mcmc/parameters.py` | The per-filter Trotter parameters (`z_f_*`, `delta_z_f_*`, `delta_igm_*`) are now rejected with an explanation instead of validated. |
| `jetfit/resources/grbs/090424/parameters.toml` | One reference-comment line. The settings are unchanged (gas `none`). |
| `README.md` | The neutral-hydrogen section and the bandpass paragraph now state the continuous Trotter IGM, pre-integration attenuation, the measures and the 3.3 µm⁻¹ rule. |
| `RESPONSE_CURVE_PROVENANCE.md` | The provenance table is rewritten around conventions (see section 4). |
| `scripts/audit_bandpass_convergence.py`, `scripts/compare_trotter_lamb_reichart.py`, `scripts/audit_filter_integration_criterion.py` | Moved off the removed API. The Trotter comparison script now computes the superseded filter-level variant independently, as a comparison column. |
| `test/...` (10 files) | See section 7. |
| `scripts/forensic_2026_09_25/*` | **Not changed.** They are historical audit scripts and still describe the 2026-09-25 state. |

## 2. Behaviour preserved and behaviour replaced

**Preserved** (decision resolved in the existing code's favour, or not affected):
- **Photon-counting integration** for the six UVOT ARFs and the two HST curves. The weights are bit-identical.
- **The integrator internals:**
  - refinement at attenuation steps;
  - cubic interpolation;
  - transmitted-weight node placement;
  - full-width ARF edge bins;
  - `sharp` routing;
  - the legacy environment variables.
- **The extinction evaluator.** It was not touched. The filter layer still consumes `trotter_source_attenuation` and the Milky Way screen as functions of wavelength.
- **Inoue (2014) IGM and the Trotter host DLA**, both unchanged.
- **Lyman-limit behaviour:** zero blueward of the source-frame 911.8 Å whenever any hydrogen model is on.
- **The hydrogen off switch.** `igm_absorption_model` and `host_hi_absorption_model` still default to `none`, and unmarked legacy configurations stay gas-off. This is left as it was and is not a new policy.
- **Monochromatic treatment of generic labels**, unchanged.

**Replaced** (superseded by the team decisions):

| Old behaviour | Now |
|---|---|
| One universal photon measure | Measure chosen per curve (`photon` R/λ, `energy` T/λ², `unknown` refused) |
| Bessell curves divided by λ at load time | Stored as published and integrated with the energy measure (algebraically the same result; agreement tested to 1e-12) |
| Per-filter Trotter scalar at z_f, in either the uploaded whole-filter form or the September forest-only form | Continuous Eq. 3.41 per wavelength, inside the integral |
| Per-filter Trotter parameters accepted | Rejected with an explanation |
| Selective mode opt-in, with a fraction knob | Default on; any nonzero support beyond the boundary means integrate; no knob |

## 3. Attenuation ordering

The ordering is documented in `bandpass.py` (module docstring), in `MCMCModels.model_bandpasses` and in `integrate_spectral_bandpass`:

```
F_ν(λ) × T_src-dust((1+z)/λ) × T_HI(λ) [IGM × host, incl. Lyman limit] × T_MW(1/λ)
    → Σ_i (…)(λ_i) · w_i ,   w_i = measure of the response (normalized)
```

No attenuation anywhere is applied as a scalar to a band-integrated flux. Monochromatic rows are the same product evaluated at the row's catalogue wavelength.

## 4. Response curves audited and their conventions

| Family | Source | Quantity | Convention / measure | Loader encoding | Honoured? |
|---|---|---|---|---|---|
| Swift/UVOT V, B, U, UVW1, UVM2, UVW2 | Bundled CALDB ARFs (SHA-256 verified 2026-09-25) | Effective area of a photon counter, bin averages | `photon`, R dλ/λ | `from_ogip_arf` → `photon` (basis: "OGIP ARF SPECRESP") | Yes |
| HST/WFC3 F775W, F125W | Bundled SVO VOTables | Throughput; file tag `DetectorType=1` | `photon` | `from_svo_votable` reads the tag | Yes |
| Bessell (1990) UBVRI | **Missing** | Energy-counter passbands (Maíz Apellániz 2014; Bessell & Murphy 2012 Eq. A9; SVO `DetectorType=0`) | `energy`, T dλ/λ² (= Trotter Eq. 3.47 form) | `get_bandpass` → `energy`; raises if the file's tag disagrees | Yes, once the files exist |
| SDSS ugriz | **Missing** | SVO total system response | **Not established**: it follows the file's tag; untagged → `unknown`, which will not integrate | `from_svo_votable(…, None)` | Yes; nothing is invented |
| Swift/UVOT White | **Missing**; no data use it | Effective area (expected) | `photon` once sourced | Filename registered | n/a |
| Generic labels (`g r R Ic J i …`) | No instrument recorded | Unknown | None; no curve is assigned | `get_bandpass` → `None` (monochromatic) | Yes; no silent mapping |

## 5. Hydrogen / IGM changes

- **`trotter2011` IGM:** T(λ) = exp(−τ(z_abs)), with τ from Eq. 3.41 and the Table 3.6 peak values (the mean relation, δ = 0).
  - T is 0 below the source Lyman limit, 1 redward of observed Lyα, and τ = 0 for z_abs ≤ 0.
  - The same function serves the band path (inside the integral) and the monochromatic path (at the catalogue wavelength).
- **Configuration:** `trotter2011` now needs only the fixed source redshift. Old per-filter triplets fail with a message explaining why.
- **Effect against the 2026-09-25 per-filter forest-only scalar** (`data/trotter_igm_before_vs_after.md`; 090424 dust; F_ν ∝ ν^−0.8):
  - On the real pairs that overlap the forest (36 of 52), the band flux changes by at most **0.88%** (250129A UVOT u, z = 2.151). Most change by less than 0.1%.
  - With the forest across the whole band (synthetic F775W at z = 6.3 and z = 7.0): **−22% and −24%**. This is the gap between the transmission at the mean redshift and the mean transmission.
  - Against the *uploaded* whole-filter scalar, for bands straddling observed Lyα: **4.9%** (UVOT u, z = 1.85) and **71%** (F775W, z = 5.29). This comes from the dense reference in `test/core/test_hydrogen_bandpass_regression.py`.
- **Production and the reference agree:** production matches the independent continuous reference to ≤ 6.9×10⁻⁷ in every Trotter case, and to ≤ 4.7×10⁻⁵ for dust × Trotter × host DLA combined.
- **Sight-line scatter (δ, Eq. 3.45): not implemented.** The team has not decided how it should enter a continuous model. `TrotterIGMPrior` is retained but never receives parameters.

## 6. 3.3 µm⁻¹ handling

- **The rule.** A band is integrated when x_max = (1+z)·10⁴ / λ_blue ≥ 3.3, where λ_blue is the lower edge of the bluest cell with nonzero response. This covers bands crossing the boundary and bands lying entirely beyond it. Faint tails count, and nothing is clipped. Bands entirely below the boundary keep the monochromatic path.
- **Default.** This is now the default whenever integration is enabled. `JETFIT_BANDPASS_SELECTIVE=0` or `bandpass_selective=False` integrates every verified band, as before.
- **Current data.** Every integrated pair crosses (44 of 44 campaign pairs, 50 of 50 observation-file pairs), so selective and integrate-all give identical fits.
- **Tail-only case in real data: 090424 UVOT V at z = 0.544.**
  - Only **6.0×10⁻⁴** of its photon weight lies beyond the boundary, yet it is integrated, as decided.
  - Removing every cell beyond the boundary would change the integrated V flux by at most **2.3×10⁻⁴**. However, the band would then fall to the monochromatic path, which differs from the integrated value by about 0.7% on rows unaffected by issue 1.
  - So the tail shortcut is **not** justified at the 0.1% target. No optimization was made.

## 7. Tests added or modified

- **New: `test/mcmc/test_filter_integration_decisions.py`** (13 tests). It uses independent dense references and a re-typed Eq. 3.41. It covers:
  - the photon and energy measures, each against the alternative (difference > 1%), the real curves' conventions, and refusal of an unknown convention;
  - attenuation ordering against both scalar orderings (each > 1% off);
  - partial-band hydrogen across observed Lyα, which catches the whole-filter scalar;
  - continuous IGM over F775W at z = 5.29 and z = 6.3;
  - the four crossing cases (below, above, clean crossing, 10⁻⁴ tail) plus the real UVOT V tail;
  - the absence of a fractional-threshold parameter.
- **Mutation checks**, each caught by the new file:
  - energy measure → photon measure: 1 test fails;
  - continuous IGM → one scalar per band: 3 fail;
  - a 10⁻³ fractional crossing threshold: 2 fail.
- **Updated:**
  - `test_bandpass.py`: the CCM test is checked against the dense reference; the Trotter test is per-wavelength against the dense reference; the integrate-all test passes `bandpass_selective=False`; one selective-default test was added.
  - `test_bandpass_selection.py`: tail-only crossing; no fraction knob.
  - `test_bessell_convention.py`: energy measure on the published curve equals photon measure on the converted curve; tag handling; unknown and contradicting tags.
  - `test_hydrogen_absorption.py`: continuous model; the old keyword arguments raise.
  - `test_hydrogen_absorption_audit.py`: H-1 replaced by continuous-model invariants.
  - `test_hydrogen_bandpass_regression.py`: continuous reference; quantifies both superseded readings.
  - `test_bandpass_selective_integration.py`: default on; `=0` reproduces the old behaviour.
  - `test_extinction_model_selection.py`: Trotter IGM selectable without coordinates; triplets rejected.
- **Tests weakened to pass:** none. The CCM test is *stronger*: it was checked against the old integrator's output and now requires agreement with the dense reference within 5×10⁻⁵.

## 8. Full test results

**Environment:** Python 3.11 venv with real numpy, scipy, astropy 7.2.2, dust_extinction 1.5, emcee 3.1.6 and synphot. numba and h5py are stubbed. VegasAfterglow was built locally. The trial copies have 3.12-only f-strings re-quoted.

**pytest (`test/`):**

| | passed | failed | errors | skipped |
|---|---:|---:|---:|---:|
| before (2026-09-25 tree) | 225 | 6 | 5 | 3 |
| after | **244** | **5** | **5** | 3 |

- **No failures are introduced.** The one before-only failure was the CCM regression, which is now fixed.
- **The 10 failures and errors common to both trees are unrelated to this work:**
  - `jetsimpy` not installed;
  - stale imports (`PowerLawPrior`, `jetfit.core.defns`);
  - no network (2);
  - no LaTeX (2 plot tests);
  - `test_from_csv` (CSV format), `test_vdh_wind` and `test_absorption_frequency_amc`, which are numerical assertions in model code this change does not touch.

**Standalone verification scripts:** all 14 pass (210 checks). The 5 checks that need the Bessell paper's source table are reported as "unavailable", not as passes.

**Not run here:** Python 3.12 with real numba and h5py, `jetsimpy`, LaTeX, and an MCMC fit.

## 9. Regression

| Comparison | Result |
|---|---|
| 52 real event/band pairs × {no IGM, Inoue}, before vs after | 104/104 **bit-identical**; error against the dense reference ≤ 0.0013% (`data/dataset_before_vs_after_dense_reference.md`) |
| 090424, 20 walkers: integration default, integrate-all, and monochromatic | Fluxes and log L **bit-identical** to before in every variant (`data/fit_level_090424.md`) |
| Trotter IGM switched on (no event does this) | See section 5 |

## 10. Runtime benchmark (before → after)

| Measurement | Before | After |
|---|---:|---:|
| `integrate_spectral_bandpass` UVW1, z = 0.544 (new default settings) | 4.32 ms | 4.30 ms |
| same, F775W, z = 6.32 | 14.9 ms | 14.2 ms |
| 090424 likelihood, integration on (default) | 1.78 s | 1.74 s |
| 090424 likelihood, integrate-all | n/a | 1.71 s |
| 090424 likelihood, monochromatic | 0.49 s | 0.48 s |

- **Integrator cost** is unchanged within noise (`data/benchmark_components_*.txt`).
- **No band is newly integrated** for current data relative to the previous default.
- **Cost of the tail-only band:** integrating 090424 UVOT V (12 rows) costs 0.16 s per likelihood, which is 9% of the likelihood. The most expensive band is UVOT u (38 rows) at 0.48 s.
- **Where the time goes:** the cost is in VegasAfterglow `spectral_flux` calls, not in the quadrature.

## 11. Remaining gaps

1. **Missing curves:**
   - SDSS ugriz (convention unknown until fetched);
   - Bessell UBVRI;
   - UVOT White;
   - no near-IR curves.

   Fetch instructions are in `RESPONSE_CURVE_PROVENANCE.md`. No current data row needs them.
2. **Generic labels** (88 campaign pairs) have no recorded instrument. They stay monochromatic. The two 220101A HST points are used as generic i/J; the F775W/F125W rows have `Include = 0`.
3. **Bessell U is UX**, which includes one airmass of atmosphere. Decide before fitting U data.
4. **The Trotter sight-line scatter δ is not implemented** (see section 5).
5. **There is no automatic kink detection.** Models with hard spectral breaks must declare `sharp = True`. Undeclared kinks reach about 0.76%.
6. **Monochromatic rows inside the Lyα forest** (generic labels at high z) get T at one catalogue wavelength. This is a property of the monochromatic path, not a band average.
7. **Remote history.** GitHub access from here was refused (403), so history newer than `03e4097` could not be checked.

## 12. Issues needing a decision from Dan / the team

1. **VegasAfterglow `spectral_flux` depends on the set of requested times.** This is pre-existing, outside this change, and not fixed.
   - **The observation.** For 090424 (walker 0), evaluating `spectral_flux` on one band's own rows, as the integrator does, differs from `model(obs)` by up to **31%** at that band's earliest rows (t ≲ 0.02 d).
   - **Extent.** It affects UVW2, UVM2, UVW1, B and V: 22 of 79 integrated rows differ by more than 1%. UVOT u, whose first row is the global earliest, is unaffected.
   - **Cause.** Adding one earlier time to the call moves the first V row by 7%. The result therefore depends on the start of the time range VegasAfterglow evaluates over.
   - **Consequence for earlier work.** The earlier "16 nodes vs full curve 6.5×10⁻⁷" result is still true, because both use the same calls. It does not certify absolute accuracy at early times.
   - **Fix options:**
     - evaluate all bands' node times in one `spectral_flux` call;
     - pad the time range;
     - fix the wrapper's time grid.

     Each changes the 090424 likelihood, so it needs a decision. Diagnostic: `scripts/implementation_2026_10/tail_probe_090424.py`.
2. **Trotter δ (Eq. 3.45) in the continuous model:** one global δ, a per-sight-line δ, or none.
3. **Confirm selective mode as the default.** It changes nothing for current data.
4. **Generic-label policy and the 220101A rows.**
5. **SDSS convention** once the files are fetched; **Bessell U (UX) vs atmosphere-free U.**
