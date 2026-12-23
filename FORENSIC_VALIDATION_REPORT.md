# Forensic validation of the filter-integration change set

2026-09-25. This is an audit pass only. No production code was changed. The only additions are audit scripts (`scripts/forensic_2026_09_25/`) and their outputs (`reports/2026_09_25_filter_integration_verification/forensic/`).

This report takes precedence over `FILTER_INTEGRATION_AUDIT_REPORT.md` wherever the two disagree. The disagreements are listed under ERRORS IN EARLIER REPORTS.

## What was different about this pass

**Real dependencies instead of stubs.** Real `astropy` 7.2.2, `dust_extinction` 1.5 (real CCM89), `emcee` 3.1.6, `synphot`, `scienceplots` and `pytest` were built from their GitHub sources. So was the repository's vendored **VegasAfterglow** engine. Its third-party headers are missing from the upload, so they were taken from upstream v2.0.1; the engine code itself is the vendored copy.

**What is still stubbed:**
- `numba`: `njit` is a pass-through. `cfunc` is emulated with a ctypes C callback, which runs the same Python arithmetic.
- `h5py`: import only.
- Python version: 3.11, with 6 f-string lines re-quoted in trial copies of the repo. The runtime strings are identical.

**What this made possible:**
- the full pytest suite on both the uploaded tree and the modified tree;
- a likelihood-level comparison for GRB 090424 on the team's own posterior samples.

**Which tree is "old".** Every "old" number below comes from executing the **uploaded tree itself**, not from an emulation. The earlier harness's `legacy16` emulation was re-checked against the uploaded tree on the worst cases and agreed exactly (§1).

---

## VERIFIED

(Established by executed tests or by direct reading of the source.)

1. **The earlier large errors were real properties of the uploaded integrator, not audit bugs.** All were re-run on the uploaded tree against the dense reference.
   - Synthetic UVOT-White-like band, kinked turnover: −1.488% at 16 nodes; −7.02%, −5.57%, −4.62%, −3.95% at 3–6 nodes.
   - UVW1: −0.665% at 16 nodes.
   - The earlier audit's "truth" (the same code at full resolution) agreed with the independent reference to ≤ 0.014%. [§1]
2. **Why the headline improved (0 of 10,852 cases above 0.1%, vs 1,776 for the upload).** The improvement splits cleanly by mechanism:
   - 395 cases: kinked spectra rescued only because the harness **declared** them `sharp`, so they were evaluated at every point.
   - 1,151 cases (1,005 + 146): attenuation steps, fixed by refinement together with full-width edge bins.
   - 215 cases (90 + 125): smooth spectral shapes and absorbed bands, fixed by cubic interpolation.
   - 15 cases: bands whose surviving photons are the red leak, fixed by node placement by transmitted weight.
   - Total: 395 + 1,151 + 215 + 15 = 1,776. [§1]
3. **The new default does not meet 0.1% for a spectrum with a hard kink that is not declared `sharp`.** With the earlier worst case restored to the harness:
   - 204 of 1,920 cases on real curves exceed 0.1% (max 0.764%, UVW1); the upload has 216 of 1,920.
   - Cubic interpolation is **worse** than linear at some positions: UVOT-V goes from 0.059% (upload) to 0.652% (new). [§1, §5]
4. **The documented defaults reproduce the reported numbers in a fresh process.** In a clean-environment process with no `JETFIT_*` variables, 8 convergence cases reproduce the stored `new16` errors bit-for-bit. This includes the worst legacy case (uvw2, z = 0.8: 16.2% in the upload, 7.4×10⁻⁷ now). The same run confirms the defaults listed in §4. [§4]
5. **Legacy environment = upload, bit-for-bit, at the fit level.** On GRB 090424 (10 posterior samples, 607 rows, VegasAfterglow model, Milky Way CCM89 inside the integral), the modified tree with the four legacy variables reproduces the uploaded tree's fluxes and log-likelihoods exactly. [§18]
6. **Effect on 090424.** Compared with the new code at full resolution:
   - New 16-node default: max |ΔF/F| = 6.5×10⁻⁷ on the 79 integrated rows; max |ΔlnL| = 2.5×10⁻⁶.
   - Uploaded 16-node code: max |ΔF/F| = 2.1×10⁻⁴; max |ΔlnL| = 1.9×10⁻³.
   - Cost per likelihood is indistinguishable (1.920 s new vs 1.925 s upload, sandbox).
   - Both tails of the comparison come from the same code family, so this checks compression and interpolation on a real engine spectrum. It does not check absolute accuracy. [§18]
7. **Real data pairs.** On the 52 event/band pairs that production actually integrates (50 from the observation files plus the two 220101A HST points), with a power law and 090424's dust:
   - uploaded code: up to 2.04% error (140506A UVW2, z = 0.889), 7 pairs above 0.1%;
   - new code: ≤ 0.0013% on every pair. [§3]
8. **How absorbed the real data are.** Every one of the 331 included data points with a bundled response has band-level transmission T ≥ 0.068, even with Inoue IGM plus 090424's dust. So the regime that cannot be certified (T < 10⁻⁴) is not populated by the current data under those assumptions.
   - Fractional uncertainties σ/F: median 0.183, minimum 0.027.
   - The new code's conservative error bound for T ≥ 10⁻² is 4.9×10⁻⁴. That is ≤ 5.3×10⁻⁴ mag, and at most 0.018σ of residual shift. [§3]
9. **The reference is independent in integration but not in physics.** The dense reference is independent in response interpretation, grid, weighting, normalization and quadrature. It shares with production:
   - the physics functions (spectrum, dust law, H I transmission),
   - the Lyman-series table used for breakpoints,
   - the astropy FITS reader. [§2]
10. **Hydrogen worked example (UVOT u, observed Lyα at the band pivot, z = 1.85196).**
    - Eq. 3.46 typed from the thesis gives T_f = 0.917523.
    - The uploaded code equals the independent "whole-filter" integral to 1×10⁻⁶.
    - The modified code equals the independent "forest-only" integral to 6×10⁻⁷.
    - The regression test **fails on the uploaded tree** (3 of 19 checks) and passes on the modified tree (19 of 19).
    - What this establishes is which *reading* each code implements. See decision 2. [§10]
11. **Response files.** All 8 bundled files have SHA-256 values identical in the repository, the upload and the tested copies, and matching their README entries. Units, ranges, sampling and conventions are tabulated in §9. [§9]
12. **The x formula.** It was re-derived independently for all 138 campaign rows and all 167 observation-file rows, with zero mismatches. The weighted fractions agree with the earlier table to 5×10⁻⁵. [§6]
13. **Instrument provenance for generic labels is absent from the repository and its full git history (216 commits).** It is also absent from your local checkout. There is no Instrument or Telescope column in any current or historical CSV. Three partial exceptions are listed in §8.
14. **Host-term asymmetry has no effect on current data.** Host groups exist only on generic-label rows (g, r, i, z) and never on a row with a bundled response. [§12]
15. **Configured gas models.**
    - The default is "none" for both hydrogen models. The only explicit setting in the repository is 090424's `igm/host = none`.
    - No configuration anywhere sets the Trotter per-filter coordinates z_f.
    - Dust is unity blueward of rest 912 Å by explicit design (docstring: "intentionally unity … Lyman absorption are separate physical effects"). [§13]

## PARTIALLY VERIFIED

1. **The 0.1% accuracy claim.** It holds for:
   - smooth GS02 spectra;
   - any model that declares `sharp = True`;
   - T ≥ 10⁻⁴. The conservative bound there is about 5.6×10⁻⁴, and the reference's own self-check limit is 2.3×10⁻⁴.

   It does not hold for undeclared kinked spectra (VERIFIED 3). Among the repository's models:
   - only `boosted` declares `sharp`;
   - the SpectralFluxModel-based models call the smooth `evaluate`;
   - the VegasAfterglow-based models use the compiled engine's spectrum. That spectrum is "smooth" according to a code comment, and it is smooth to 6.5×10⁻⁷ in the 090424 comparison, but this was not proven in general;
   - `jetsimpy` was not examined, because the package is not available.
2. **T < 10⁻⁴.** The new code's measured error there is ≤ 2.9×10⁻⁴, but the reference itself moves by up to 2.8×10⁻³ (at T ≈ 10⁻¹⁴). This is not certified, and it is not populated by current data (VERIFIED 8).
3. **Physics of dust, IGM and DLA.** These are shared by production and the reference. Only Eqs. 3.46 and 3.39 were independently re-typed. The Inoue coefficients and the Trotter dust law are covered by the pre-existing extinction tests, not by this audit.
4. **Fit-level validation.** One event (090424), 10 posterior samples, likelihood evaluation only; no sampling was run. It was done under Python 3.11 with the ctypes emulation of numba `cfunc`.
5. **Test results under real dependencies**, but with Python 3.11, numba and h5py stubbed, and LaTeX, `jetsimpy` and STScI network access missing.

## BLOCKED

1. **SDSS ugriz, Bessell UBVRI and UVOT White response curves.** SVO and HEASARC return 403 here. Without them the following cannot be completed:
   - 5 checks of `test_bessell_table2_primary_source`;
   - any canonical-system integration;
   - the SDSS `DetectorType` check;
   - the White `CAL_QUAL` check.
2. **NIR (J, H, K) response curves** do not exist in the repository. The J/H/K crossing statements can only be given as bounds (§7).
3. **Instrument provenance for the 88 generic-label campaign pairs** (110 in the observation files). It would need external literature or data manifests (§8).
4. **Tests that need something missing:**
   - `test_jetsimpy`: `jetsimpy` not available;
   - `test_plot_extinction` and `test_hydrogen_absorption_campaign`: `synphot` downloads Johnson curves from ssb.stsci.edu, which is blocked;
   - `test_plots` (2 tests): the LaTeX package `type1ec.sty` is missing.
5. **The rest of the dependency stack is not your real environment.** Python ≥ 3.12, real numba and h5py are not available here. Your local VM (via the link) has Python 3.10 with no scipy and no package access. Your PyCharm interpreter is Python 3.9, which cannot import this repository (it needs ≥ 3.10 in 3 modules and ≥ 3.12 in `parameters.py`).
6. **A full MCMC fit** (sampling, posterior shifts). Not attempted here.
7. **The Lamb & Reichart (2000) forest model and GRB 970228 SED.** Not available, so no like-for-like figure is possible (§15).
8. **Trotter Fig. 3.24 numerical data.** Not available; only 2 values were read off the figure by eye (§14).

## SCIENTIFIC DECISIONS REQUIRED

1. **Weighting convention.** The repository uses the photon-counting AB mean (w ∝ R dλ/λ; team decision of 2026-09-13, present before this work). Trotter (2011) Eq. 3.47 sums F_ν f_n(ν) on an **evenly spaced frequency grid**, i.e. w ∝ R dν ∝ R dλ/λ².
   - On the real pairs the two differ by −0.1% to −1.5% without dust.
   - With 090424's dust they differ by −7.9% to +5.8%.
   - Neither is chosen here. If the goal is to "match Trotter's thesis", this matters.
2. **Where Trotter's per-filter IGM factor applies (the "H-1 fix").**
   - The thesis defines z_f and Δz_f from "the portion of the filter that is blueward of Lyα and redward of the Lyman limit". It then says "the IGM model flux deficit **for filter f** is" Eq. 3.46.
   - The uploaded code applied the factor to the whole filter, a literal reading. The modified code applies it to the forest part only, a physical reading: the forest cannot absorb redward of Lyα.
   - The text does not say which. They differ by 4.4% (u, z = 1.85) and up to 70.7% (F775W, z = 5.29).
3. **Trotter filter-level vs continuous IGM.**
   - The filter-level version is one Eq. 3.46 value per filter at the response-weighted z_f.
   - The continuous version is my construction: Eq. 3.46 evaluated at each wavelength's absorber redshift, with Δz = 0.15, which is how the thesis's own Fig. 3.24 is drawn.
   - They differ by up to 9.4% (F775W, z = 7), because T(z) is strongly nonlinear.
   - `scripts/CODEX_HANDOFF.md` states the project's `trotter2011` option follows the filter-level prescription. No event is configured to use it, and z_f is not computed by any code (listed as Ansh's next step).
4. **What "crosses 3.3 µm⁻¹" means.** Consequences on the campaign's 44 pairs with bundled responses:
   - any support: 44 integrate;
   - support at ≥ 10⁻³ of peak: 42;
   - support at ≥ 10⁻² of peak: 40;
   - weighted fraction ≥ 10⁻³: 41; ≥ 10⁻²: 40; ≥ 0.5: 39.

   The pairs that change are 050525A V, 090424 V, and 221009A B and V. Switching them to monochromatic changes their model flux by +0.4% to +1.6%. This only matters when selective mode is on; it is off by default.
5. **Dan's "NIR only at z ~ 10".**
   - Literal 3.3 rule with nominal wavelengths: J crosses at z ≥ 3.07, H at z ≥ 4.44, K at z ≥ 6.27.
   - Observed Lyα reaches nominal J at z ≈ 9.1.
   - Dataset pairs affected under the literal rule: 220101A (z = 4.61) J and H; 210905A (z = 6.32) J, H and K (K by 0.6%).
   - No effect on the current implementation, because no NIR curves are loaded.
6. **Hydrogen absorption in dust-only configurations.** With 090424's dust and H I off, the share of the band flux coming from rest < 912 Å (where the model has no absorption at all) is:

   | pair | share from rest < 912 Å |
   |---|---:|
   | 140506A UVW2 | 58% |
   | 080413B UVW1 | 29% |
   | 080413B UVM2 | 28% |
   | 160131A UVW1 | 14% |
   | 080319B UVW1 | 11% |

   Trotter's thesis assumes total absorption there. This is a configuration choice, not a code bug.
7. **Host term.**
   - Monochromatic rows: (F·T_src·T_gas + host)·T_MW.
   - Integrated rows: ⟨F·T_src·T_gas·T_MW⟩ + host.

   Which is right depends on whether `host` means the host galaxy's observed flux (already MW-extincted) or its intrinsic flux. That definition is not documented. It has no effect on current data (VERIFIED 14).
8. **Generic labels.** Keep them monochromatic (team decision of 2026-09-13), or adopt canonical systems (Dan). 111228A's J and K calibration groups are annotated "2MASS" and one offset "USNO B1". That is photometric-system information, not instrument information.
9. **`test_bandpass::test_ccm_source_dust_does_not_extrapolate_past_its_uv_limit`.**
   - Its expected value is exactly the uploaded algorithm, whose CCM x = 10 step falls inside a UVM2 bin.
   - The new code differs from it by +0.81% and agrees with a dense independent reference (real CCM89) to 6.5×10⁻⁶.
   - The same situation as two other `test_bandpass` expectations I updated in an earlier round. I have **not** changed this one. Whether to update it (proposed diff in §17) is yours to decide.

## ERRORS IN EARLIER REPORTS

1. **"0 of 10,852 cases exceed 0.1%", stated as the accuracy of the new default.** Overstated. The study declared every kinked spectrum `sharp` and did not include the earlier worst case. With it restored: 204 of 1,920 cases, max 0.764%.
2. **"The accuracy target is met; kinks defeat any interpolant."** Incomplete. For undeclared kinks, cubic is sometimes worse than the old linear interpolation (UVOT-V 0.652% vs 0.059%). "New is better" is not true for that class.
3. **Hydrogen H-1 was called a "bug" and justified by quoting Trotter §3.4.2.** The quoted phrase defines z_f and Δz_f, not where the deficit applies. The "old code wrong by 4.4% / 70.7%" figures are relative to the forest-only reading, which the regression test itself encodes. The uploaded code was a faithful implementation of the other reading (to 10⁻⁶). This is now decision 2, not a verified bug fix. The same misattribution is in the comment in `hydrogen_absorption.py` and in `test_hydrogen_absorption.py`.
4. **"Six Trotter Fig. 3.24 features reproduced within 0.05 dex."** Only 2 were read off the figure (log T just blueward of Lyα at z = 3 and 5). The other 4 compare two formulas for the Lyman-limit frequency (log ν_LL = 15.52 vs c/911.8 Å). That is a constant check, not figure validation. The "reproduced" values also use production's `calculate_igm_transmission`.
5. **"Existing tests fail identically on the upload, so no regression" (for the CCM89 tests).** False once real CCM89 is available. `test_ccm_source_dust_does_not_extrapolate_past_its_uv_limit` passes on the upload and fails on the modified tree (decision 9). The other two CCM89 cases and `test_extinction_model_selection` now pass on both trees.
6. **"14 existing test files are blocked here; every one fails the same way on the upload, so I found no regression."** Wrong in kind. An environment-blocked test is evidence of nothing. The corrected accounting is in TEST RESULTS.
7. **`test_models` 0.870 vs 1.0 (and, in an earlier draft, "caused by the astropy.constants stub").** With real astropy it still fails, identically on both trees. It is a pre-existing failure unrelated to this work. So are `test_vdh_wind` (0.953) and `test_values::test_from_csv` (its test CSV has no Filter column).
8. **"In the observation files the 220101A HST points carry generic labels."** Incomplete. The file has the HST measurements twice: labelled F775W and F125W with `Include = 0`, and labelled `i` and `J` with `Include = 1` (same time and value). So the instrument is recorded in the file, and the included copies discard it.
9. **The comments in `mcmc.py` quote quick-run numbers from before the full study.** They are "0.35% (IGM) and 2% (IGM + DLA)" for refinement, and "0.21% linear, below 0.009% cubic" for interpolation. The full study found up to 16% (T ≥ 10⁻²) and 64% overall for the unrefined upload, and 0.24% / 9×10⁻⁵ for the interpolation. This is a documentation inconsistency, left as is in this pass.
10. **The 9.4% "Trotter per-filter vs continuous" was presented as comparing two models without saying the continuous one was my construction** (decision 3).
11. **The earlier convention audit (D.4) said "photon counting throughout" and did not note that Trotter's Eq. 3.47 uses frequency-uniform weighting** (decision 1).
12. **The earlier report stated `requirements.txt` needs "Python ≥ 3.12" but missed a conflict.** `requirements.txt` pins `numpy==1.23.5`, which has no Python 3.12 build, and it omits astropy, scipy and emcee. The environment specification is internally inconsistent. This is pre-existing.

## REMAINING WORK

Each item gives why it matters, the exact action, and where it can be done: **Sandbox** (here), **Machine** (yours), **Dan** (project input).

**Required for scientific correctness**

1. **Weighting convention (decision 1).**
   - Why: a −8% to +6% effect on real UV pairs.
   - Action: Dan chooses photon-count AB or Trotter Eq. 3.47. If Eq. 3.47, the change is one line in the photon weights, plus the tests.
   - Sandbox: no (decision). Machine: no. Dan: **yes**.
2. **Where the IGM factor applies (decision 2).**
   - Why: 4–71% for Lyα-straddling bands when `trotter2011` IGM is used.
   - Action: Dan decides the reading. The legacy reading can be restored behind a switch if wanted.
   - Sandbox: no. Machine: no. Dan: **yes**.
3. **Hydrogen off in dust-only fits (decision 6).**
   - Why: up to 58% of UVW2 flux on 140506A comes from a region the model does not absorb.
   - Action: decide the per-event `igm_absorption_model` and `host_hi_absorption_model`.
   - Sandbox: no. Machine: config edit. Dan: **yes**.
4. **Undeclared kinked spectra.**
   - Why: up to 0.76% error (VERIFIED 3).
   - Action: confirm that every production model producing kinks declares `sharp = True`. Run `production_cases.py` with the real `jetsimpy` and VegasAfterglow spectra of each model used.
   - Sandbox: partly (VegasAfterglow works here). Machine: yes, for `jetsimpy`. Dan: no.
5. **`test_ccm_source_dust` expectation (decision 9).**
   - Why: the only real test failure introduced by the change set.
   - Action: accept the proposed test diff (§17), or ask for different evidence.
   - Sandbox: yes. Machine: no. Dan: no (you).
6. **Trotter IGM coordinates.**
   - Why: `trotter2011` IGM is unusable without z_f and Δz_f.
   - Action: implement a response-weighted z_f and Δz_f computation if that option will be used (decision 3).
   - Sandbox: yes. Machine: no. Dan: yes (which IGM option).

**Required for production readiness**

7. **Your real environment.**
   - Why: the only authoritative test environment.
   - Action: on Python ≥ 3.12 with your packages, apply the change set and run `RUN_TESTS.sh` and `pytest test/`. Expect the failures listed in TEST RESULTS and nothing else.
   - Sandbox: no. Machine: **yes**. Dan: no.
8. **Fix the environment specification.**
   - Why: `requirements.txt` cannot build on Python 3.12, and your PyCharm interpreter is Python 3.9.
   - Action: update the interpreter; pin numpy, astropy, scipy and emcee.
   - Sandbox: no. Machine: yes. Dan: no.
9. **One real 090424 MCMC comparison (default vs legacy).**
   - Why: posterior-level confirmation.
   - Action: run `scripts/run_090424_extinction_long_variant.sh` twice, once with the four legacy variables, then compare posteriors.
   - Sandbox: no (hours of compute). Machine: yes. Dan: no.
10. **Fetch SDSS, Bessell or White files if any data will use them.**
    - Why: this completes the 5 unavailable Bessell checks.
    - Action: follow `RESPONSE_CURVE_PROVENANCE.md`.
    - Sandbox: no. Machine: yes. Dan: only for the choice of canonical systems.
11. **220101A HST rows.**
    - Why: two points with a known instrument are fit monochromatically.
    - Action: decide whether the `F775W`/`F125W` copies should be the included rows.
    - Sandbox: no. Machine: data edit. Dan: yes.

**Optional**

12. **Update the stale numbers in the `mcmc.py` comments and the H-1 citation in comments.** Sandbox: yes. Machine: no. Dan: no.
13. **Data QA observed in passing, not touched.** 080413B has 6 time/value pairs present as both `r` and `i`; 111228A has one pair as both `H` and `K`. Sandbox: no. Machine: check the sources. Dan: no.
14. **Cache refined cells per (band, z).** For speed. The cost is currently not measurable at the likelihood level. Sandbox: yes. Machine: no. Dan: no.

## FILES CHANGED

**In this pass (no production or test changes):**

- `FORENSIC_VALIDATION_REPORT.md` (this file).
- `scripts/forensic_2026_09_25/`, 10 scripts:
  - `production_cases.py`, `compare_worst_cases.py`, `restored_kinked_sweep.py`;
  - `crossing_definitions.py`, `response_file_audit.py`;
  - `dataset_relevance.py`, `dataset_old_vs_new.py`, `leak_and_weighting.py`;
  - `hydrogen_worked_example.py`, `fit_level_090424.py`.
- `reports/2026_09_25_filter_integration_verification/forensic/`: the outputs of those scripts.

**The change set under audit (unchanged since the last delivery), relative to the upload:**

- **Production code, modified:** `jetfit/core/bandpass.py`, `jetfit/core/hydrogen_absorption.py`, `jetfit/mcmc/mcmc.py`, `jetfit/mcmc/trotter_extinction.py`, `jetfit/run.py`.
- **Production code, new:** `jetfit/core/bessell_convention.py`.
- **Tests, modified:** `test/core/test_bandpass.py`, `test/core/test_hydrogen_absorption.py`, `test/test_run_metadata.py`.
- **Tests, new:** 16 files in `test/core`, 3 in `test/mcmc`, and 4 modules in `test/reference/`.
- **Scripts, new:** 6 in `scripts/`.
- **Reports and docs:** `reports/2026_09_25_filter_integration_verification/`, `FILTER_INTEGRATION_AUDIT_REPORT.md`, `RESPONSE_CURVE_PROVENANCE.md`.

The classification of every production hunk is in §16.

## TEST RESULTS

Real astropy, dust_extinction, emcee, synphot, scienceplots and pytest; Python 3.11; numba and h5py stubbed. Both trees were run the same way.

```text
                                modified tree              uploaded tree
Standalone verification checks  205 passed / 0 failed      (files absent)
                                5 NOT EXECUTED (Bessell files missing)
pytest collected                239                        109
  passed                        225                        96
  FAILED - introduced by change 1  (test_ccm_source_dust…; expectation encodes old step error, see decision 9)
  FAILED - pre-existing, real   3  (test_from_csv, test_vdh_wind, test_absorption_frequency_amc)   3 (same)
  FAILED - environment          2  (test_plots: LaTeX type1ec.sty missing)                         2 (same)
  NOT EXECUTED - environment    3  (test_jetsimpy: no jetsimpy; test_plot_extinction,
                                    test_hydrogen_absorption_campaign: synphot needs ssb.stsci.edu) 3 (same)
  NOT EXECUTED - pre-existing   2  (test_priors: PowerLawPrior absent; test_original_jetfit:
                                    jetfit.core.defns absent)                                       2 (same)
  skipped (test-declared)       3  ("for visual inspection only")                                   3 (same)
Hydrogen regression script      19/19                      16/19 (fails on the Lyα-straddling cases, as designed)
Tests common to both trees      109; outcome differs for exactly 1 (test_ccm_source_dust: pass → fail)
```

## RECOMMENDED NEXT STEP

**Put decisions 1–3 to Dan together:** the weighting convention, where the IGM factor applies, and filter-level vs continuous IGM. Use the three evidence tables in the forensic folder:
- `leak_and_weighting.md`
- `../trotter_lamb_reichart/trotter_fig324_filter_integrated.csv`
- `hydrogen_worked_example.md`

Each is a one-line choice with a quantified consequence on your actual pairs. Every other open item either depends on those answers or is mechanical.

---

# Evidence by protocol section

## §1 Why the earlier and current numbers differ

| Question | Earlier (adversarial audit) | Current (convergence study) |
|---|---|---|
| Node placement | Quantiles of the response weight | Quantiles of response × transmission, plus both tails |
| Interpolation | Linear in (ln λ, ln F) | Not-a-knot cubic (linear below 4 nodes); `sharp` models evaluated at every point |
| Attenuation evaluation | None in the kink test; production used the tabulated grid with no step handling | Tabulated grid plus cells split at steps or where \|Δln T\| > 0.1 |
| Response interpolation | Synthetic 20,000-point band; real UVOT through the loader | Loader (production) vs raw bins or points (reference) |
| Edge bins | Half width (ARF) | Full width (ARF) |
| Reference grid | None: "truth" = the same code at every tabulated point | Independent: 16 sub-steps per bin or interval, breakpoints exact |
| Reference integration | Production's own midpoint sum | Independent trapezoid, own weights and normalization |
| Spectral cases | Hard-kinked turnover, **not declared sharp** | Smooth GS02 (5 families) and `evaluate_sharp` families **declared sharp** |
| Response curves | White-like synthetic, plus 6 UVOT (recheck) | 8 real (UVOT ×6, HST ×2) |
| Absorption | None | Dust, Inoue, Trotter IGM, DLA, combinations; z 0–7 |
| Convergence criterion | N-node vs full-grid of the same code | \|prod − ref\|/ref per transmitted-fraction bucket, target 10⁻³ |

**The earlier worst cases, re-run** (`forensic/worst_cases.md`). err = production / dense reference − 1. The reference's own 16→32 change is ≤ 7×10⁻⁸ for these cases.

| band | peak | nodes | upload | new default (undeclared) | new, declared sharp | new + legacy env |
|---|---:|---:|---:|---:|---:|---:|
| white-like | 1900 Å | 3 | −7.021% | −3.365% | 0.000% | −7.021% |
| white-like | 1900 Å | 16 | −1.488% | −0.398% | 0.000% | −1.488% |
| UVW1 | 4450 Å | 16 | −0.665% | −0.075% | 0.000% | −0.665% |
| UVW2 | 2650 Å | 16 | −0.540% | −0.296% | 0.000% | −0.540% |
| UVW2 | 2650 Å | 4 | −1.361% | **+1.390%** | 0.000% | −1.361% |

**Restored sweep** (`forensic/restored_kinked_sweep.md`): 60 break positions × 4 undeclared kinked spectra × 9 bands, 16 nodes, clean environment.
- Real curves: new max |err| 0.764%, with 204 of 1,920 cases above 0.1%; upload 216 of 1,920.
- Per band, new vs upload max: UVW1 0.764% vs 0.657%; UVOT-V 0.652% vs 0.059%; UVW2 0.575% vs 0.541%; HST ≤ 0.049% for both.

**Attribution of the 1,776 → 0 improvement**, from `convergence_cases.csv.gz`, split by study and spectral type:

| subset | cases | upload > 0.1% | fixed by |
|---|---:|---:|---|
| A, sharp, no attenuation | 2,400 | 301 | Declared `sharp` → full evaluation |
| A, smooth, no attenuation | 2,424 | 90 | Cubic interpolation (linear with refinement still fails 89) |
| B, power law with attenuation | 4,528 | 1,005 | Refinement + full-width edges (linear + response nodes already 0) |
| C, sharp (declared) | 350 | 94 | Guard + refinement |
| C, smooth | 1,150 | 286 | Refinement + full-width edges (−146), cubic (−125), transmitted-weight nodes (−15) |

**Was the harness faithful to the upload?** The harness's `legacy16` equals the uploaded tree on the top 4 legacy cases (16.2%, 12.4%, 11.1%, 11.1%) and on 4 others, to 10⁻⁹.

## §2 Dependency audit of the dense reference

```
Production (new16):  file ─astropy.fits/votable→ Bandpass(tabulation, _cell_widths) → photon_cells
   → refine_photon_cells(breakpoints: hydrogen_step_wavelengths, TROTTER_X_*, CCM x_range)
   → _node_extinction[trotter_source_attenuation · hydrogen_transmission(+_trotter_igm_kwargs) · CCM89]
   → quantile_nodes(w·T) → spectral_flux(nodes) → CubicSpline → Σ F·T·w
Reference:           file ─astropy.fits (ARF) / own ElementTree (VOTable)→ own bins|points model
   → own dense grid (breakpoints supplied by harness: (1+z)1e4/10.97, /0.3, LL(1+z), Lyα(1+z), _LYMAN_SERIES·(1+z))
   → caller's integrand [SpectralFluxModel · trotter_source_attenuation · hydrogen_transmission]
   → own w = A/λ, own trapezoid, own normalization
```

**Shared between the two:**
- the spectral model, dust law and H I functions (intentional);
- `_LYMAN_SERIES` and the Lyman constants (breakpoint locations only; a wrong line wavelength would move both);
- the astropy FITS reader. In the sandbox runs this was one stub reader for both; it is now confirmed to give identical results with real astropy (§4);
- `C_ANGSTROM_PER_SECOND`.

**Independent:** response interpretation, grid, step placement logic, photon weights, normalization, quadrature, parameter wiring (the reference calls `hydrogen_transmission` directly).

**Consequence:** the convergence study establishes integration accuracy given the physics. It does not establish the physics.

## §3 Transmission cutoff and relevance

- **What T is.** T is the band-level transmitted fraction ⟨F·att⟩/⟨F⟩ from the reference, weighted by spectrum and photons. It is not a pointwise transmission.
- **Where 10⁻⁴ came from.** The bucket edges (10⁻², 10⁻³, 10⁻⁴) were my decade choices. The certification limit comes from the reference's own 16→32 self-check on 434 random cases:

  | T | largest self-check change |
  |---|---:|
  | ≥ 10⁻² | 1.9×10⁻⁴ |
  | 10⁻³ to 10⁻² | 1.1×10⁻⁴ |
  | 10⁻⁴ to 10⁻³ | 2.3×10⁻⁴ |
  | < 10⁻⁴ | 2.8×10⁻³ (at T ≈ 10⁻¹⁴) |

- **Conditioning.** Relative error is ill-conditioned for nearly extinguished bands: the absolute error there is below 2×10⁻⁸ of the unattenuated flux, while the relative error is dominated by the reference's own resolution.
- **Relevance to current data.** All 331 data points and 50 pairs have T ≥ 0.068 under IGM + dust. So the T < 10⁻² buckets are empty for current data.

**Error propagation** (T ≥ 10⁻², conservative bound 4.9×10⁻⁴):
- magnitude: ≤ 5.3×10⁻⁴ mag;
- likelihood: residual shift ≤ 0.018σ at the most precise point (σ/F = 0.027); median σ/F = 0.183; the fitted `slop_uvot` ≈ 0.175 widens σ further;
- measured on 090424: |ΔlnL| ≤ 2.5×10⁻⁶ (new) and 1.9×10⁻³ (upload).

**Real pairs, old vs new** (`forensic/dataset_old_vs_new.md`):
- Upload errors: 140506A UVW2 +2.04%, 080319B UVW1 −0.37%, 140506A UVW1 +0.26%, 080413B UVM2 +0.22%, 080319B UVM2 −0.20%.
- 090424: ≤ 0.038% (consistent with the team's own 16-node vs full-curve 0.031%).
- New code: ≤ 0.0013% on all pairs.

## §4 Production defaults (fresh process, no JETFIT_* variables)

- **Integration:** off by default (`MCMCModels` `bandpass_integration=None` → `'none'`; CLI `--bandpass-integration none`). With integration on (`verified`) the defaults are:
  - `bandpass_nodes`: 16;
  - refinement: on (ln T tolerance 0.1, 8 subdivisions);
  - interpolation: `cubic`;
  - node placement: `transmitted`;
  - ARF edges: `full`;
  - selective mode: off (threshold 3.3).
- **Caching:** `get_bandpass` is `lru_cache`d. `JETFIT_BANDPASS_ARF_EDGES` is therefore read only when a band is first loaded in a process; changing it later in the same process has no effect. Quadrature and refinement are not cached.
- **Environment variables that affect results:**
  - `JETFIT_BANDPASS_INTEGRATION`, `_NODES`, `_SELECTIVE`, `_X_THRESHOLD`;
  - `JETFIT_BANDPASS_REFINE`, `_REFINE_SUBDIVISIONS`, `_INTERPOLATION`, `_NODE_PLACEMENT`, `_ARF_EDGES`;
  - also `JETFIT_USE_VEGAS_NATIVE_POWERLAW` and `JETFIT_FORCE_PY_POWERLAW_MEDIUM` (models; not touched here).
- **Reproduction:** in the clean process, 8 stored convergence results were reproduced bit-for-bit, using real astropy (the study itself ran with the stub FITS reader).

## §5 Spectral test inventory (convergence study unless noted)

| feature | tested? | how |
|---|---|---|
| simple power law | yes | Studies A, B and C; p = 2.05, 2.3, 2.8 |
| broken power law | yes | GS02 `cooling_break` and `num_peak`, smooth and sharp |
| synchrotron spectrum | partly | GS02 analytic (5 families); VegasAfterglow real spectra only in the 090424 fit-level run |
| self-absorption break | yes | GS02 `self_absorption`, plus the restored hard-kink turnover (§1) |
| cooling break | yes | GS02 `cooling_break`; `fast_nuc_peak` |
| extinction | yes | Trotter dust, A_V 0.3 / 1 / 3; CCM89 source and MW only in the pytest and 090424 runs |
| Lyα | yes | Inoue; Trotter IGM |
| Lyman limit | yes | Inoue; Trotter; host |
| combined dust + H I | yes | Study C random combinations; hydrogen test case 7 |
| realistic redshifts | yes | z 0–7 sweep; plus the 52 actual event/band pairs at their catalogued z |

**Restored:** the earlier worst case (the undeclared hard kink) is now in `restored_kinked_sweep.py`.

## §6 The 3.3 µm⁻¹ decision

Source: `forensic/crossing_definitions_*.csv`.

- The x = (1+z)/λ[µm] values in both tables were recomputed with zero mismatches.
- **Definition used by production:** `requires_bandpass_integration` returns true if any tabulated node with nonzero photon weight has x ≥ 3.3 (definition D1). It is used only in selective mode, which is off by default.
- **UVOT B and V blue edges:**

  | band | edge of nonzero support | edge at ≥ 10⁻³ of peak | edge at ≥ 10⁻² of peak |
  |---|---:|---:|---:|
  | B | 1900 Å | 3590 Å | 3700 Å |
  | V | 2220 Å | 3730 Å | 4940 Å |

- The weighted fraction beyond 3.3 is listed per pair. For example, 090424 V has 6.0×10⁻⁴ beyond and 0.9994 below.
- The consequences of each definition are listed under decision 4.

## §7 NIR and Dan's remark

**Formula:** λ_obs,threshold = (1+z)/3.3 µm. A band crosses iff its blue response edge λ_b < (1+z)/3.3, i.e. z > 3.3 λ_b − 1. Each 0.1 µm of blue edge moves the threshold redshift by 0.33.

**Nominal thresholds:**

| band | nominal λ | crosses for |
|---|---:|---|
| J | 1.2337 µm | z ≥ 3.07 |
| H | 1.6472 µm | z ≥ 4.44 |
| K | 2.2044 µm | z ≥ 6.27 |

No NIR response curve exists, so edges cannot be given.

**What the transcript says** (Reichart, 00:25): "…Griz and UBVI the redder ones anyway could be on the wrong side… I don't think we have to ever worry about near infrared unless it's redshift ten or something."

**Other features, for comparison:** observed Lyα reaches nominal J at z ≈ 9.1, and the 2175 Å bump (x = 4.6) reaches J at z ≈ 4.7. So the remark is numerically consistent with a Lyα criterion, not with the 3.3 rule. Whether "crossing" was meant in that sense is not stated in the transcript.

**Implementation impact:** none today, because J/H/K have no curves and stay monochromatic. It would matter once NIR curves are added.

## §8 Provenance search

**Searched:**
- all 50 CSVs;
- all TOML, JSON, MD and TXT files;
- the complete git history (216 commits, including deleted `boosted/`, `final/` and `done/` data);
- your local checkout, including ignored files.

**Findings:**
- There is no Instrument or Telescope column anywhere, now or historically. The CSV headers seen historically carry only CalGroup, SlopGroup, HostGroup, DataGroup and Include.
- Calibration groups are numbered (`r1`, `r2`, …) without names.
- **Partial exceptions:**
  1. 220101A: HST-labelled copies of two points exist with `Include = 0` (ERRORS 8).
  2. 080319B: parameters.toml comments give per-group literature sources: "PANDEY 2009", "NATURE 2008", "BLOOM 2009". The instrument could be inferred from those papers; that requires external access.
  3. 111228A: offset comments name calibration catalogues ("USNO B1", "2MASS"). That is the photometric system, not the instrument.

**The loader does not expose any of these.** Nothing was converted; generic labels remain monochromatic.

## §9 Response files

Source: `forensic/response_files.md`, computed from the bytes with the standard library.

**All 8 files:**
- SHA-256 identical across the repository, the upload and the tested copies, and equal to the README values;
- space instruments, so no atmosphere.

**Swift/UVOT ARFs:**
- Header: TELESCOP = SWIFT, INSTRUME = UVOTA, HDUCLAS = OGIP/RESPONSE/SPECRESP, CVSD0001 = 2004-11-20.
- Units: WAVE in angstrom, SPECRESP in cm².
- Rows: 641 contiguous 10 Å bins, 1595–8005 Å, stored in energy order (WAVE_MIN > WAVE_MAX in the file).
- Effective area is unnormalized; the peak is 20–50 cm².
- **Truncation:** UVW2 is still 1.009 cm² in its first bin (1595–1605 Å) and 0.0079 cm² at 8000 Å. UVM2 is 0.008 cm² at 1600 Å. The true responses extend beyond the file on these sides.

| filter | nonzero range |
|---|---|
| UVW2 | 1595–8005 Å |
| UVM2 | 1595–4575 Å |
| UVW1 | 1605–6965 Å |
| U | 2835–4885 Å |
| B | 1895–7005 Å |
| V | 2215–7005 Å |

**HST/WFC3 VOTables:**
- SVO `DetectorType` = 1 (photon counter); pivots 7648.31 Å and 12486.07 Å.
- Point samples: F775W has 2,168 points over 6728–8698 Å (spacing as small as 0.0005 Å); F125W has 1,098 points over 10640–14390 Å.
- Dimensionless throughput; peaks 0.2306 (F775W) and 0.5503 (F125W).

**Missing:** SDSS ×5, Bessell ×5, UVOT White (see BLOCKED 1). No substitute curves were used.

## §10 Hydrogen worked example

Source: `forensic/hydrogen_worked_example.md`.

**Setup:**
- ARF bins, 205 nonzero, 2835–4885 Å.
- Pivot 3467.04 Å, so z = 1.85196.
- Observed Lyα = 3467.04 Å. The observed Lyman limit, 2600.41 Å, lies below the band.
- Eq. 3.46 at z_f = 1.55196: τ₁ = 0.086078, τ₂ = 1.3×10⁻¹⁰, so T_f = 0.917523.
- 51.5% of the photon weight is blueward of Lyα.
- The bin at 3465–3475 Å is split at Lyα.

**Band averages (independent midpoint integral, 400 sub-steps per bin):**

| quantity | relative to forest-only |
|---|---:|
| no absorption | +4.245% |
| forest-only reading | 0 |
| whole-filter reading | −4.353% (and exactly T_f × the unabsorbed value) |
| uploaded production | −4.353% (= whole-filter + 0.0001%) |
| modified production | +0.00006% |

The regression test run against the uploaded tree fails 3 of 19 checks: both Lyα straddles and the combined case.

## §11 Trotter per-filter vs continuous

**Eq. 3.46** (thesis p. 146): Δlog F_ν^IGM = −(e^δ_f/ln10)[e^(b₁+tanθ₁(z_f−z₁)) + e^(b₂+tanθ₂(z_f−z₂))], with z_f and Δz_f from the forest part of filter f (p. 144–146).

**Current code:** `calculate_igm_transmission(z_f, Δz_f, δ)` is applied to the forest part of the band. z_f is a configured parameter, not computed from the response.

**Continuous alternative** (mine, mirroring Fig. 3.24's curves): the same relation evaluated at z_abs = λ/1215.67 − 1 at every wavelength, with Δz = 0.15.

**Source of the 9.4% difference** (F775W, z = 7): T is a double exponential in z, so T(mean z) ≠ mean T(z) across a wide forest window.

**Project intent:** `CODEX_HANDOFF.md` says the filter-level prescription. It is not used by any configured event. Status: **unresolved** (decision 3).

## §12 Host term

Traced from `MCMCModels.model_extinction` and `model_bandpasses`. The order is:
1. intrinsic flux;
2. for integrated rows, source dust, H I and MW applied per wavelength inside the integral; for monochromatic rows, source dust (in the CCM ν range), then H I;
3. host flux added to all rows of its host group;
4. MW applied to monochromatic extinguishable rows only.

**Classification:**
- The docstring documents the monochromatic order; the integrated-row order is a consequence of the skip mask.
- Pre-existing; the upload has it.
- Ambiguous in definition (decision 7).
- No effect on current data.

## §13 Far-UV "leak"

**Configuration facts:**
- Hydrogen defaults are `none` / `none` (`_normalize_model_name(None)`).
- The dust law's domain is 0.3–10.97 µm⁻¹, and "intentionally unity" outside it.
- Only 090424 sets gas explicitly, and it sets it to `none`.

**Does the science require H I?** Trotter's thesis assumes total absorption beyond the Lyman limit (Fig. 3.24 caption). The code permits no H I by design.

**Magnitude on real pairs:** see decision 6 and `forensic/leak_and_weighting.md`.

## §14 Trotter Fig. 3.24

| # | feature | source value | current | difference | nature of the check |
|---|---|---:|---:|---:|---|
| 1 | log T just blueward of Lyα, z = 3 | −0.13 (read by eye) | −0.134 | 0.004 dex (0.9% in T) | visual read-off vs production function |
| 2 | same, z = 5 | −0.80 (read by eye) | −0.789 | 0.011 dex (2.6%) | visual read-off vs production function |
| 3–6 | log ν of the Lyman-limit cutoff, z = 3, 5, 7, 9 | 15.52 − log(1+z) | log(c/911.8 Å(1+z)) | 0.003 dex each | formula vs formula (not the figure) |

This is visual agreement at two points, not a quantitative validation. The underlying data were not available.

## §15 Lamb & Reichart

| item | status |
|---|---|
| paper | Lamb & Reichart 2000, astro-ph/0002034 (the Δν = 0.2ν top hat is quoted from it) |
| figure | the spectral-flux-vs-redshift figure (z = 1, 3, 5, 10, 20) |
| filter model | top hat Δν = 0.2ν (implemented and tested 5/5), plus the 8 real responses as points |
| spectrum | **substituted**: F_ν ∝ ν⁻¹ instead of the GRB 970228 SED |
| attenuation | **substituted**: Inoue 2014 instead of their forest model; dust off (as instructed) |
| result | agreement with the top hat within a few % at z = 1; at z ≥ 10 the real UV bands are dominated by red leaks (orders of magnitude) |

**Status: incomplete, not a reproduction.**

## §16 Patch classification (production files)

| file / hunk | class |
|---|---|
| bandpass: `tabulation` field, `_cell_widths`, full-width ARF edges | numerical change (accuracy); legacy switch |
| bandpass: ARF contiguity and uniformity check (raises) | robustness (new failure mode for irregular ARFs; bundled ARFs pass) |
| bandpass: `photon_cells`, `quantile_nodes` (refactor, bit-identical), `refine_photon_cells` | numerical change |
| bandpass: `from_svo_votable` DetectorType handling, `_svo_detector_type`; `bessell_convention.py` | required scientific convention (inert for bundled files, which are tagged 1) |
| bandpass: SDSS / Bessell / White slots, aliases, `response_source` | provenance plumbing (inert until files exist) |
| bandpass: `requires_bandpass_integration`, threshold constant | requested feature (selective mode, off by default) |
| hydrogen: forest-only application (H-1) | scientific change **of interpretation** (decision 2) |
| hydrogen: `hydrogen_step_wavelengths` | numerical support |
| trotter_extinction: named domain constants | incidental refactor (values unchanged) |
| mcmc: selective mode, `bandpass_treatment` | requested feature and provenance |
| mcmc: refinement, cubic, transmitted placement, `sharp` guard, breakpoints, environment variables | numerical change, with legacy switches |
| mcmc: comments with quick-run numbers | documentation (stale; ERRORS 9) |
| run.py: metadata fields | documentation / provenance |

**Out of scope or unexplained:** none found.

**Caveats:**
- The `sharp` guard changes behaviour only for models that declare `sharp`. Only `boosted` does, and its declaration predates this work.
- `from scipy.interpolate import CubicSpline` adds a direct scipy import to `mcmc.py`. scipy was already used elsewhere but is absent from `requirements.txt`.

## §17 Test reconciliation

Categories are as in TEST RESULTS. "No regression" is claimed only for the 109 tests that executed on both trees; exactly one of them changed outcome.

**Proposed change** (not applied) to `test/core/test_bandpass.py::test_ccm_source_dust_does_not_extrapolate_past_its_uv_limit`. Follow the pattern already used for the two other tests in the same file:
- keep the current exact expectation under the legacy settings;
- by default, require agreement to < 5×10⁻⁴ with the current expected value **or**, preferably, with a dense sub-binned expected value computed in the test.

Evidence: the dense reference with real CCM89 gives 0.589521 in the test's normalization (converged to 6×10⁻⁸ between 16 and 64 sub-steps). New code: 0.589525 (+6.5×10⁻⁶). Old expectation: 0.584777 (−0.80%).

## §18 Fit-level 090424

**Setup:**
- Data and configuration: `run_configs/bandpass_integration/090424_trotter/{obs.csv, model.toml, initial_positions_long.npz}`, the same inputs as the team's run.
- Model: PowerlawJetVegasDylanSpectrumModel on the vendored VegasAfterglow; Trotter dust; fixed MW E(B−V) = 0.022 through real CCM89.
- 10 lowest-temperature walkers; deterministic, so no random seed is involved.

| variant | median s per likelihood (sandbox) | max \|ΔF/F\| vs new full-curve | max \|ΔlnL\| |
|---|---:|---:|---:|
| new default, 16 nodes | 1.920 | 6.5×10⁻⁷ | 2.5×10⁻⁶ |
| uploaded, 16 nodes | 1.925 | 2.1×10⁻⁴ | 1.9×10⁻³ |
| new + legacy env, 16 nodes | 1.911 | identical to the uploaded tree | identical |
| new full curve (reference) | 16.8 | 0 | 0 |
| uploaded full curve | 16.8 | 3.2×10⁻⁴ (UVW2; edge bins and steps) | 1.4×10⁻³ |

Uploaded 16 nodes vs uploaded full curve: max 3.5×10⁻⁴, median 7.8×10⁻⁶. This independently matches the team's 2026-09-13 figure for this event (max 0.031%, median 0.0008%).

**What is still needed for a real-fit validation:** real numba, h5py and Python ≥ 3.12 on your machine, plus hours of sampling.
