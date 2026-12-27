# Ethan Nipper — research implementation and validation report

**Extinction, hydrogen absorption, filter integration, the VegasAfterglow investigations, and production readiness (September–December 2026)**

| | |
|---|---|
| Prepared | 27 December 2026, as the single handoff document for the VegasJetFit team and their agents |
| Branch | `ethan/production-filter-vegas208` |
| Implementation commit | `85856042520b932f4cf270cbe8bcac27e7072dce`: the last code-bearing commit, unchanged since 24 Dec. This report's own commit adds documentation only (§1.8). |
| Team bases | `0254add1` = `codex/vegas208-wall-reproduction-20261201` (Ansh Muthiyan, VEGAS 2.0.8 adapter); `534fa384` = `jonathan-mac-version` (Jonathan Keohane, 7 Oct 2026) |
| Pushed to GitHub? | **No.** Checked 27 Dec: no `ethan/*` branch exists on `origin`. The branch travels as a git bundle (§17.1). |
| Engine | VegasAfterglow 2.0.8 (PyPI wheel; contains upstream fix `faaba870`) |
| Verified environment | Linux x86-64, CPython 3.12.3 (clean install) and 3.13.18 |

## How to read this report

This document replaces no detailed report. It synthesises them and records which of their findings
still hold. When this report and an older report disagree, **this report is authoritative**: §15
lists every finding that was later corrected.

Every claim carries one of these evidence labels:

| Label | Meaning |
|---|---|
| **[Code]** | Read from the final code at `85856042` |
| **[M-final]** | Measured on the final code (24–27 Dec 2026) |
| **[M-hist]** | Measured historically on an earlier tree; the source document is named. Still valid unless §15 says otherwise. |
| **[Record]** | Stated in a meeting transcript, mandate, commit message or team document; not independently measured |
| **[Inference]** | Reasoned from the evidence; not measured |

**Attribution.** "I" and "my" mean Ethan Nipper, working with an AI assistant. Work by Jonathan Keohane,
Ansh Muthiyan, the team's independent VEGAS investigation, and the VegasAfterglow developers is
attributed to them by name (§3.6).

**Fixed parameters are not fits.** Every likelihood or flux difference here is a fixed-parameter
evaluation unless it says otherwise. None is a converged posterior or a refit.

---

## Contents

1. Executive summary
2. Evidence base and authoritative state
3. Chronology and attribution
4. Scientific references and mathematical specification
5. Dust extinction
6. Hydrogen absorption
7. Attenuation and photometry architecture
8. Filter integration
9. Response curves: inventory and provenance
10. VegasAfterglow time-grid defect
11. Historical fork vs official VegasAfterglow spectrum
12. Event-specific work and results
13. Production infrastructure and integration with team work
14. Validation and testing report
15. Findings that were corrected or qualified
16. Decisions and action register
17. Quick-start and handoff
18. Repository map and artifact index
19. Self-audit and limits of this document

---

## 1. Executive summary

### 1.1 Original objectives

1. **September 2026.** Implement the deterministic, vectorised Trotter (2011) §3.3 source-frame dust
   extinction evaluator: the CCM89 + Fitzpatrick–Massa hybrid with Trotter's splice. Connect it to the
   existing C2-dependent prior machinery, which was the team's separate responsibility.
2. **Independently audit** the team's preliminary neutral-hydrogen (Lyman-α forest, Lyman limit,
   host DLA) code against Trotter (2011) §3.4 and Inoue et al. (2014).

### 1.2 How the work grew

The hydrogen audit showed that a single attenuation factor per filter is inadequate wherever absorption
varies strongly across a band. That led to the **filter-integration** project:

- response conventions;
- attenuation applied before integration;
- continuous wavelength-dependent absorption;
- numerical convergence;
- canonical and instrument response curves.

Filter integration in turn exposed a **pre-existing VegasAfterglow defect**. At fixed parameters, the
flux at one time and frequency depended on which other times were in the same request. That led to:

- reproduction of the defect;
- the team's independent investigation and fit-exposure survey;
- an upstream repair in VegasAfterglow 2.0.8;
- verification of the repair.

Migrating to 2.0.8 then exposed a separate **factor-of-two spectral-normalisation difference** between
the team's historical vendored fork and official VegasAfterglow.

The final stage integrated all of this with Jonathan's attenuation audit and Ansh's 2.0.8 adapter.
It added production safeguards, event-specific fixes, end-to-end validation and a release.

### 1.3 Final status

Three kinds of readiness are separated throughout:

| Kind | Status |
|---|---|
| **Software implementation** | **Ready.** All components are implemented, tested and protected by a production preflight. `verify_production.py` passes 30 of 30 checks on Python 3.12 and 3.13 [M-final, re-run 27 Dec]. |
| **Scientific readiness of a specified configuration** | **Conditional.** Ready for fits that use the official 2.0.8 spectrum, the Inoue IGM, the canonical responses (recorded as approximations), and data whose photometric preparation is confirmed. Blocked for any fit whose intended spectrum is the historical AMPy/Dylan prescription (S1). |
| **Interpretation of publication-quality results** | **Not yet.** It needs refits, convergence diagnostics, and decisions S1–S5, plus external confirmations E1–E3. No converged posterior has been produced in this work. |

### 1.4 Most important findings

1. **Attenuation must be applied per wavelength, before response integration** (October team decision;
   production does this everywhere [Code]).
   - Scalar shortcuts differ from it by more than 1% in tests: attenuation applied after integration, or
     applied twice [M-hist].
   - The earlier filter-level Trotter forms differ by up to ~70% for bands that straddle observed Ly-α
     (F775W, z = 5.29) [M-hist].
   - Those filter-level forms were competing prescriptions, not bugs (§15.1).
2. **Integration accuracy.**
   - Smooth VegasAfterglow spectra: max relative error 2.5×10⁻⁶ against a dense reference [M-final].
   - Kinked spectra **not** declared `sharp = True`: up to 0.76% (204 of 1,920 adversarial cases above
     0.1%) [M-hist].
   - The smooth-spectrum figure is not a universal guarantee.
3. **The 2MASS curves needed photon weighting** (corrected 24 Dec). The bundled speclite files equal the
   official IPAC response ÷ λ [M-final].
4. **VegasAfterglow ≤ 2.0.7 had a request-grouping defect.**
   - Fixed-time flux errors reached tens of percent: up to 69% on the Lyra build and 45.8% on 2.0.7.
   - Saved-fit likelihoods changed by up to 142 [Record: team survey].
   - Upstream commit `faaba870` (VegasAfterglow 2.0.8) repairs it. The worst residual is 0.092% on the
     original 25 cases [M-final].
5. **Official 2.0.8 is about twice as bright as the historical fork** at the same parameters. The cause
   is a spectral-normalisation convention, not the time-grid repair. Neither convention is asserted
   correct. The "DylanSpectrum" model classes now evaluate the official spectrum.
6. **Limits of the recommended Inoue-only configuration.** It does not impose total absorption blueward
   of the **source** Lyman limit. At the 140506A seed, 24% of the UVW2 band flux comes from rest
   λ < 911.8 Å [M-final, new in this report]. This is decision S5.

### 1.5 Principal limitations

- Canonical responses stand in for unknown instruments (2,485 of the 2,829 included spectral-flux rows; 331 use instrument curves, 13 are radio).
- Trotter's IGM sight-line scatter is not implemented.
- Monochromatic and integrated rows depend on the photometric preparation of each CSV (AB conversion,
  Milky Way de-reddening), which is not recorded.
- Spreading jets keep a 0.12–0.15% request dependence on 2.0.8. **The team's wave-v2 spheroid-wall
  campaign enables spreading in 16 configurations** (§10.5).
- Verified on Linux only.

### 1.6 Decisions the team must make

Expanded in §16.

| ID | Question | Blocks |
|---|---|---|
| **S1** | Which synchrotron spectral prescription is intended: official 2.0.8 (smoothed-peak normalisation) or the AMPy/Dylan/GS02 convention? | Any fit meant to reproduce or extend fork-era work; the meaning of "DylanSpectrum" fits |
| **S2** | Per event: were magnitudes converted to AB, was Milky Way extinction already removed, and can the real instrument be identified? | Absolute-flux interpretation of every event |
| **S3** | Do external host-flux priors represent flux before Galactic extinction (`intrinsic`, the default) or observed flux? | Events with host terms (e.g. 090424) |
| **S4** | 220101A: adopt the HST-corrected file? Fit HST calibration offsets? | 220101A |
| **S5** | Must production impose total absorption blueward of the source Lyman limit when the IGM model is Inoue and host H I is off? | Low-z UV bands (140506A UVW2, 160131A UVW1, …) |

### 1.7 Status table

| Workstream | Implementation status | Validation evidence | Remaining limitations | Required action |
|---|---|---|---|---|
| Trotter dust extinction (deterministic evaluator) | Complete; `jetfit/core/extinction.py`, called by `trotter_source_attenuation` | 79-test original suite passes on final code; matches Jonathan's independent evaluator to 5.6×10⁻¹⁵ in A_λ (re-measured 27 Dec; 4.3×10⁻¹⁵ originally) | Unity outside 0.3 < x < 10.97 µm⁻¹ by design; C2 priors are the team's | None |
| C2-dependent dust priors | The team's (Jonathan, Ansh); not modified by me | Constants checked against thesis Tables 3.2–3.5 [M-hist] | Conditional peak-hyperparameter approximation (team choice) | None from this work |
| Inoue (2014) IGM | Complete; recommended baseline | Independent reference agrees to ≤ 2×10⁻⁴ (limited by 4-figure coefficients) | Small inherited discontinuities at z = 1.2/2.0/4.7 (< 5×10⁻⁴ in τ); no source Lyman-limit cut | S5 |
| Trotter IGM (continuous central relation) | Complete; alternative | Equals pointwise Eq. 3.41 exactly; band integrals ≤ 6.9×10⁻⁷ vs independent reference | No sight-line scatter; extrapolated below z_abs ≈ 2; 2.2% step at z_abs = 0 | Scatter deferred (team) |
| Trotter host DLA + source Lyman limit | Complete; optional (`nhi_host`) | Eq. 3.39 to 10⁻⁹–10⁻¹³ | Needs an N_HI prior | Per event |
| Filter integration | Complete; integrate-all default; response-convention aware | Dense-reference agreement 2.5×10⁻⁶ (smooth); attenuation-once tests; e2e on 8 events | Undeclared kinks up to 0.76%; T < 10⁻⁴ not certified | New models with kinks must set `sharp = True` |
| Response curves | UVOT ×6, HST/WFC3 ×2 (instrument); SDSS, Bessell, 2MASS (canonical) | Checksums; Bessell = Table 2 exactly; 2MASS and SDSS spot checks; HST pivots vs SVO | Canonical stand-ins for 2,485 rows; Doi Table 4 and full IPAC tables not compared; 2MASS H not spot-checked | E3; S2 |
| Host flux convention | `intrinsic` default (historical); `observed` available | Historical order from `e6a8198d`; monochromatic rows unchanged (tested) | Host light not attenuated by H I under either convention | S3 |
| VegasAfterglow time grid | Fixed upstream (2.0.8, `faaba870`); verified | 47-case matrix ≤ 0.092% (original 25) / 0.15% (extended); 090424 as-is vs anchored ΔlnL ≤ 0.13 | Spreading-jet residual 0.12–0.15% | Upstream report if spreading is used |
| Fork vs official spectrum | Documented; not changed (by instruction) | Four engines built; fork/2.0.1 = 0.46–0.51 at optical to X-ray, identical dynamics | Unresolved convention | S1 (ask developers) |
| Production safeguards | Preflight, provenance, model identity, option disclosure, output preservation | 27 infrastructure tests; smoke runs | emcee resume keeps only the latest segment in the HDF5 (earlier segments archived) | None |
| 250129A | Migrated config (original kept) | Equivalence check vs 2025 code; e2e | ν_a differs below 5×10¹⁰ Hz (no radio data) | Not yet fitted |
| 220101A HST | Corrected data file (4 rows) | e2e; HST vs canonical +7.6% / +9.5% at prior point | Adoption and offsets undecided | S4 |
| Environment | Pinned `requirements-production.txt` | 30/30 on 3.12 and 3.13 (Linux) | Windows and macOS arm64 not executed; macOS Intel not installable | E4 |

### 1.8 Branch, commit and where to start

- **Use:** branch `ethan/production-filter-vegas208`.
  - Implementation commit `85856042520b932f4cf270cbe8bcac27e7072dce`.
  - This report is committed on top of it, documentation only: this file, a historical-report archive
    under `reports/ethan_history/`, a regenerated `filter_inventory.csv`, and two corrected code comments.
    The handoff message gives that commit's hash.
- **Install and verify:** §17, or `BOOTCAMP_QUICKSTART.md`. One command,
  `python scripts/production/verify_production.py`, must print `30 of 30 checks passed`.
- **Release details:** `reports/production/PRODUCTION_RELEASE_REPORT.md`.

---

## 2. Evidence base and authoritative state

### 2.1 Repository state (checked 27 December 2026)

| Question | Answer | Evidence |
|---|---|---|
| Latest production branch and commit | `ethan/production-filter-vegas208` @ `85856042` (24 Dec), plus this report's documentation commit | `git log` |
| Is `85856042` still current? | **Yes** for code. Nothing has changed since then except this report's documentation commit. | `git log`; tests re-run 27 Dec (§14.7) |
| Pushed? | **No.** `git ls-remote --heads origin 'ethan/*'` returns nothing. Neither environment holds GitHub credentials. | §17.1 |
| Have the bases moved? | **No.** `origin/codex/vegas208-wall-reproduction-20261201` = `0254add1`; `origin/jonathan-mac-version` = `534fa384` (fetched 27 Dec). | `git fetch` |
| How the branch was built | `45031d2d` merges `jonathan-mac-version` into the 2.0.8 line (conflict-free). All later commits are mine. | `git log` |
| Earlier implementation included | Yes. My Oct 7 commit `9aac94f5`, Jonathan's audit commits `1ee3c215` and `534fa384`, and the team's September dust, IGM and bandpass commits are all ancestors. | `git merge-base --is-ancestor` |

Other remote branches relevant to the history:

- `codex/ethan-filter-audit-2026-10-07` = `534fa384`: Jonathan's audit worktree.
- `codex/trotter-extinction-production` (`afe4c833`) and `codex/lyman-absorption-production`
  (`03e40972`): September team branches whose content reached `jonathan-mac-version`.

### 2.2 Documents recovered

**My earlier reports** were never committed to the repository; `reports/` is git-ignored. They are now
archived **unchanged** under `reports/ethan_history/` (see its `README.md`).

| Document | Date | Location now | Status |
|---|---|---|---|
| Trotter extinction implementation report (+ Figs. 3.5/3.6, splice, CCM cross-check; `validate_extinction.py`) | 11 Sep | `reports/ethan_history/2026-09-11_trotter_extinction/` | Valid; see §15 for one qualification |
| 79-test extinction suite | 11 Sep | `test/core/test_extinction_full_original.py` (byte-identical to the original bundle) | Valid; passes on final code |
| Hydrogen/IGM absorption audit; H-1 fix addendum; independent reference scripts; figures | 22 Sep | `reports/ethan_history/2026-09-22_hydrogen_audit/` | H-1 conclusion **superseded** (§15.1); Inoue/Trotter equation checks valid |
| `DECISION_SUMMARY_FOR_DAN.md`, `FILTER_INTEGRATION_TECHNICAL_NOTE.md` | 25 Sep | `reports/ethan_history/2026-09-25_filter_integration_verification/` | Decisions 1–3 resolved in October; Decision 4 is still open as S5 |
| `FORENSIC_VALIDATION_REPORT.md`, `FILTER_INTEGRATION_AUDIT_REPORT.md`, `RESPONSE_CURVE_PROVENANCE.md` | 25 Sep | repository root | Historical; convergence numbers valid; response-provenance parts superseded by `CANONICAL_RESPONSES.md` |
| `IMPLEMENTATION_REPORT.md`, `FINAL_AUDIT.md` | 6 Oct | `reports/ethan_history/2026-10-06_filter_integration_implementation/` | Selective-default statements **superseded** by Jonathan's integrate-all default; host finding resolved Dec |
| VegasAfterglow time-grid technical report; upstream bug-report draft; `reproduce_time_grid_coverage.py` | 20 & 28 Oct | `reports/ethan_history/2026-10_vegas_time_grid/` | Superseded by the 2.0.8 fix; historical record |
| `VEGAS_2.0.8_VERIFICATION.md`, `FORK_VS_VEGAS208_NOTE.md`, `SPECTRAL_PRESCRIPTION_COMPARISON_FOR_UPSTREAM.md`, `results/` | 23–24 Dec | `reports/vegas208_verification/` | Current |
| `PRODUCTION_RELEASE_REPORT.md`, `LYRA_FILES_NEEDED.md`, `filter_inventory.csv`, `e2e_validation.json` | 24 Dec | `reports/production/` | Current (inventory regenerated 27 Dec; §9.6) |
| `BOOTCAMP_QUICKSTART.md` | 24 Dec | repository root | Current |
| `CANONICAL_RESPONSES.md` | 24 Dec | `jetfit/resources/filters/` | Current |

**Team documents (not mine).** These are in the team share, not in the repository. The archive I was given
was `Ethan-20261223T222622Z-1-001.zip`.

| Document | Date | Author / audience | Use here |
|---|---|---|---|
| `VEGAS_time_grid_independent_audit_2026-10-27.md` + `vegas_time_grid_audit_20261027/` (25-case matrices, `test_upstream_time_grid.py`) | 27 Oct | Team's independent audit, addressed to Jonathan Keohane, Ethan and Ansh. The author is not named in the document. | §10.2 |
| `vegas_time_grid_fit_exposure_20261117/REPORT_20261117_FIT_EXPOSURE.md` + run tables | 17 Nov | Team meeting result for Jonathan, Ethan and Ansh | §10.3 |
| `vegas_time_grid_bug_report_20261119/` (upstream packet, 2.0.7 reproducer, ablation) | 19 Nov | Team, prepared for Ethan's review | §10.2 |
| `reports/2026_09_10_trotter_extinction_review/*` (in the repository) | 10–13 Sep | Jonathan Keohane | §5.6 (independent evaluator comparison) |

**Meeting records.**

- Filter-integration sync transcript (22 Sep; Dan Reichart, Jonathan Keohane, Ethan).
- A later team meeting transcript (October; Dan, Jonathan, Ethan) that records the decisions implemented
  in October. It is the transcript cited in `FINAL_AUDIT.md` §0, which calls it "attachment `e644fa0d`".
  The copy available to me is a different upload of the same meeting. I could not confirm it is
  byte-identical.
- Written mandates from Ethan (Sept–Dec), including the 24 Dec decisions (§16.1).

**Not recovered or not available:**

- the 15 saved fork-era fits on Lyra (needed to re-measure the exposure survey on 2.0.8; see
  `reports/production/LYRA_FILES_NEEDED.md`);
- the full IPAC 2MASS tables and Doi et al. (2010) Table 4 as files (the network was blocked; spot values
  only);
- the data-preparation records for each event CSV (AB conversion, de-reddening);
- any record of how the October bug report reached the VegasAfterglow maintainers. The fix commit's
  message says "Reported and diagnosed by Ethan Nipper and Jonathan Keohane".

### 2.3 What remains valid, and what was superseded

Summary; the full list is in §15.

| Earlier result | Status now |
|---|---|
| Extinction evaluator validation (79 tests; Figs. 3.5/3.6) | **Valid**. Evaluator unchanged since 11 Sep (diff-checked) |
| Inoue equation and coefficient checks; Trotter Eq. 3.39/3.41/3.46 checks | **Valid** |
| "H-1 is a bug" (whole-filter Trotter scalar) | **Superseded**: a competing reading, not a bug. Production now uses neither filter-level form (§6.4) |
| "0 of 10,852 cases above 0.1%" | **Qualified**: true only for smooth or declared-sharp spectra; 204/1,920 undeclared-kink cases exceed 0.1% |
| Selective integration as default (Oct 6) | **Superseded**: integrate-all is the default (Jonathan, `1ee3c215`) |
| Fig. 3.24 "reproduced" | **Qualified**: visual agreement at two read-off points |
| 2MASS curves = "energy" convention (23 Dec) | **Corrected**: photon (24 Dec) |
| 090424 integrated − monochromatic = +13.1 | **Corrected**: +20.9 with consistent host handling (§12.3) |
| Python 3.11–3.13 supported | **Corrected**: 3.12–3.13 |
| VegasAfterglow time-grid defect | **Fixed upstream** in 2.0.8; fork-era fits still carry it |
| "No production configuration uses spreading" | **Corrected**: true for this branch's configs, false for the team's wave-v2 campaign (§10.5) |

---

## 3. Chronology and attribution

### 3.1 Phase A: dust extinction (10–13 September)

- **Assignment** [Record: task brief `attachment.txt`, 11 Sep].
  - Dan Reichart asked for Trotter's (2011) dust machinery, §§3.3–3.4.
  - My part was the deterministic, vectorised evaluator of the source-frame extinction curve.
  - The C2-dependent nuisance-parameter priors (`TrotterDustPrior`: Eqs. 3.32–3.38, Tables 3.2–3.5) were
    the team's. The task forbade modifying them.
- **Team work done in parallel.** Jonathan Keohane implemented and tested his own Trotter source-frame
  extinction and its fitted priors on 10 Sep (`e08431a9`, `jetfit/mcmc/trotter_extinction.py`).
- **My implementation** (11 Sep; `6d679c30`, after an initial commit `2d2062e9` and its revert `f1ce5a52`).
  - `jetfit/core/extinction.py`: CCM89 IR/optical, the FM88 colour excess with Drude bump and far-UV
    curvature, and Trotter's Eq. 3.29 splice.
  - The 79-test suite.
  - Reproductions of Trotter Figs. 3.5 and 3.6.
  - The `mcmc.py` glue, through dependency injection of `get_physical_dust_params`.
- **Key finding.** Trotter's Eq. 3.29 splice differs from Reichart (2001) Eq. 61, which the task brief had
  quoted. The thesis form was made the default; the Reichart form is kept as `splice="reichart"`.
  The two differ by up to 0.077 mag for the Fig. 3.5 parameters [M-hist].
- **Integration** (13 Sep; Jonathan, `9b994532` "Integrate Ethan's Trotter extinction evaluator").
  - Ported my module selectively. Mapped the sampled `c4` key, which my default `c4_source_frame` would
    have missed. Kept his `0.3 < x < 10.97` validity guard. Added 5 tests.
  - Measured agreement with his independent evaluator: 4.3×10⁻¹⁵ maximum relative difference over
    0.3 < x < 10.97 µm⁻¹.
  - From then on, `trotter_source_attenuation` calls my evaluator. His original law survives only in git
    history (`e08431a9`).

### 3.2 Phase B: hydrogen absorption audit (14–22 September)

- **Team implementation.**
  - Jonathan added redshift-dependent Lyman absorption on 14 Sep (`8c3f6914`): Inoue (2014) IGM and the
    Trotter host DLA.
  - Ansh Muthiyan implemented the Trotter Lyman-α forest and limit on 15 Sep (`4dc8bb06`, `2d923549`;
    `jetfit/models/trotter_lyman_alpha.py`).
  - Jonathan unified the IGM selector on 15 Sep (`03e40972`).
- **My audit** (22 Sep; `reports/ethan_history/2026-09-22_hydrogen_audit/`).
  - A from-scratch, differently structured reference for Inoue, with coefficients re-fetched from the
    arXiv paper, agreed with production to ≤ 2×10⁻⁴ (z = 0–6).
  - Trotter Eqs. 3.39, 3.45 and 3.46 agreed to 10⁻⁹–10⁻¹⁶.
  - No double counting was found, and the dust × hydrogen product was shown to be exact.
- **"Finding H-1".**
  - `trotter2011_igm_filter_transmission` multiplied the single per-filter forest transmission onto
    **every** wavelength of a filter, including wavelengths redward of observed Ly-α.
  - An isolated case showed a 91.9% band-flux difference.
  - I called this a bug and supplied a forest-only fix the same day.
- **Correction** (25 Sep). The thesis passage I had cited defines z_f; it does not say where the
  deficit applies. Whole-filter and forest-only are **competing readings**, each matching its own hand
  calculation to ≤ 10⁻⁶ (§6.4, §15.1).

### 3.3 Phase C: filter integration and response conventions (13 September – 7 October)

**Starting point.**

- Jonathan's photon-weighted integrator for the six UVOT ARFs and two HST curves (13 Sep, `9ad746f0`).
- Selective integration across the source-frame 3.3 µm⁻¹ boundary, agreed at the 22 Sep sync
  [Record: transcript, Dan: "if a filter function crosses 3.3 inverse microns, we're going to want to
  integrate it"].

| Date | Step | Who |
|---|---|---|
| 22 Sep | Sync meeting: 3.3 µm⁻¹ rule; "get some generic Sloan filters and Cousins filters"; use the Bessell realisation for Johnson–Cousins; near-IR "only at redshift ~10"; the photon-counting 1/λ weight | Dan, Jonathan, Ethan [Record] |
| 22–25 Sep | My change set to the integrator: routing of declared-`sharp` models to full resolution (the `sharp` attribute predates this work; it is set by the `boosted` model, 2025, git author `astrodyl`); refinement of cells at attenuation steps; full-width ARF edge bins; cubic log–log interpolation; node placement by transmitted weight; independent dense reference; convergence harness | Ethan |
| 25 Sep | Forensic validation with real dependencies (Python 3.11; numba/h5py stubbed). Corrected my own earlier claims ("0 of 10,852" was too broad; H-1 was not a bug; Fig. 3.24 agreement at two points only). Four decisions sent to Dan | Ethan |
| Oct (meeting) | Decisions: weighting follows each response's definition; attenuation is a function of wavelength applied before integration; continuous rather than filter-level H I; integrate filters crossing 3.3 µm⁻¹ "the right way", including tails, then measure speed | Dan, Jonathan, Ethan [Record: transcript] |
| 6 Oct | Implementation: `photon`/`energy`/`unknown` conventions; continuous Trotter IGM; per-filter scalar removed from production (later restored as reference-only); any-support crossing rule with no fractional threshold; unknown conventions refused; selective made the default. Final audit against the transcript | Ethan |
| 7 Oct | Committed as `9aac94f5` | Ethan |
| 7 Oct | **Audit commits** `1ee3c215`, `534fa384`: **integrate-all made the default** (selective became opt-in); refinement sub-weights use the response's own measure (energy-weighted refinement); Trotter IGM described as a "continuous mean-curve approximation motivated by Fig. 3.24, not the fitted per-filter prescription"; benchmark and native time-grid probe scripts | Jonathan |

### 3.4 Phase D: VegasAfterglow time-grid defect (6 October – 23 December)

| Date | Event | Who |
|---|---|---|
| 6 Oct | During the filter-integration audit, VegasAfterglow flux was found to depend on the other times in a call. Located in `build_time_grid` / `specific_flux_series`. 090424: 2,945 of 5,886 cells start late; ΔlnL ≈ 150 | Ethan (`FINAL_AUDIT.md` §5) |
| 7 Oct | Native time-grid probe (`scripts/diagnose_vegas_time_grid.py`) | Jonathan |
| 20 Oct | Technical report: −37 to −41% at the earliest request; affects monochromatic fits; integration amplifies the apparent effect ~6× | Ethan |
| 27 Oct | **Independent audit.** Reproduced the defect on the official 2.0.6 wheel (36.71%). 2.0.7 still fails on per-angle and angular media (36.8%, 45.83%). A one-line global-start ablation localised it. 25-case matrix | Team (§2.2) |
| 28 Oct | Upstream bug-report draft with a standalone reproducer: azimuthal grid-start mechanism on the structured path; −21% in the reproducer | Ethan |
| 17 Nov | **Fit-exposure survey** of 15 saved fits (7 with \|ΔlnL\| > 1, 5 with > 10); 100-seed 090424 test (median −113) | Team |
| 19 Nov | Upstream packet: official 2.0.7 standalone reproducer, ablation | Team, for Ethan's review |
| 25 Nov | **Upstream fix** `faaba870`: "start each shared theta row for its farthest azimuth…"; "Reported and diagnosed by Ethan Nipper and Jonathan Keohane". Released as **v2.0.8** the same day | Yihan Wang (VegasAfterglow maintainer) |
| 1–23 Dec | Pinned 2.0.8 spheroidal-wall campaign code (`e90b25a0`, Jonathan); 2.0.8 adapter in `powerlawVegas.py` (`Medium(..., isotropic=True)`, `a9ce177e`) and Sycamore campaigns (Ansh); branch `codex/vegas208-wall-reproduction-20261201` | Jonathan, Ansh |
| 23 Dec | My verification on 2.0.8: adapted team reproducer and matrix (25 + 22 cases), JetFit grouping invariance, engine decomposition, four-engine spectral comparison | Ethan |

### 3.5 Phase E: production integration (23–24 December)

Merged `jonathan-mac-version` into the 2.0.8 line (`45031d2d`). Then:

- canonical SDSS, Bessell and 2MASS responses, with a generic-filter policy and per-label overrides;
- production preflight;
- run provenance, effective model identity, and disclosure of unsupported VegasAfterglow options;
- the host-flux convention;
- grid evaluation of band integrals;
- end-to-end validation, smoke runs, pinned requirements, quick-start and release report;
- release-closure fixes: 2MASS convention, 250129A migration, 220101A HST file, MCMC output
  preservation, offline plotting, cross-platform verifier, Python 3.12–3.13 support.

Commits `c7ca1ad6` … `85856042`; §18.2.

### 3.6 Attribution summary

| Component in the final branch | Author(s) |
|---|---|
| Deterministic Trotter extinction evaluator (`jetfit/core/extinction.py`) | Ethan; integrated by Jonathan |
| `TrotterDustPrior`, Trotter dust wrapper, hyperparameter toggle | Jonathan; Ansh (documentation, toggle) |
| Bandpass infrastructure (initial photon integrator, UVOT/HST files) | Jonathan |
| Integrator accuracy changes; response conventions; continuous Trotter IGM; unknown-convention refusal; refinement | Ethan |
| Integrate-all default; energy-weighted refinement; IGM terminology | Jonathan |
| Inoue IGM; Trotter host DLA; IGM selector | Jonathan |
| Trotter Lyman-α forest module (`trotter_lyman_alpha.py`) | Ansh |
| Hydrogen audit; independent references | Ethan |
| Time-grid discovery, October reports, first reproducer | Ethan |
| Independent time-grid audit, 25-case matrix, 15-fit exposure survey, Nov packet | Team investigation (§2.2) |
| Upstream repair `faaba870`, VegasAfterglow 2.0.8 | Yihan Wang (VegasAfterglow) |
| VegasAfterglow 2.0.8 adapter, spheroid-wall and medium models, Sycamore campaigns | Ansh (adapter `a9ce177e`, campaigns); Jonathan (pinned spheroidal-wall campaign `e90b25a0`) |
| 2.0.8 verification; fork-vs-official comparison; canonical responses; preflight, provenance and safeguards; event fixes; release | Ethan |
| `sharp` model attribute; JetFit/AMPy analytic spectral models | JetFit upstream (2025, git author `astrodyl`); the fork's spectrum is described in its source as Dylan Dutton's thesis workflow |

---

## 4. Scientific references and mathematical specification

Each entry says what the reference supports, and whether the implementation uses it as a **published
formula** [P], an **independently derived equivalence** [D], or a **project decision** [J].

### 4.1 Trotter (2011)

Trotter, A. S. 2011, *The Gamma-Ray Burst Afterglow Modeling Project: Foundational Statistics and
Absorption & Extinction Models*, PhD dissertation, University of North Carolina at Chapel Hill.

- <https://cdr.lib.unc.edu/concern/dissertations/1544bq461>; DOI 10.17615/2gjp-g156.
- UNC's repository blocks automated retrieval. The PDF was supplied directly and read for §§3.3–3.5.

| Item | Content | Role here |
|---|---|---|
| §3.3, Eqs. 3.10–3.12 | CCM89 a(x), b(x) for IR (x < 1.1) and optical/near-UV (1.1 ≤ x ≤ 3.3); A_λ = A_V[a + b/R_V] | [P] `ccm_ab`, `ccm_extinction` |
| Eqs. 3.13–3.15 | Full CCM89 including UV/FUV, for Milky Way extinction | Not used by my evaluator. Milky Way extinction uses `dust_extinction.CCM89` (pre-existing) |
| Eqs. 3.25–3.28 | FM colour excess k(x) = c₁ + c₂x + c₃D(x; x₀, γ) + c₄F(x); Drude D; far-UV curvature F (x > 5.9); A_λ = A_V[1 + k/R_V] | [P] `drude`, `fm_curvature`, `fm_color_excess`, `fm_extinction` |
| Eq. 3.26 | Bump height BH = c₃/γ² | [P] `trotter_extinction_bh` rebuilds c₃ = BH·γ² |
| **Eq. 3.29** (p. 111) | Splice for 1.82 ≤ x ≤ 3.3: A_CCM(x)·[1 + (A_FM(3.3)/A_CCM(3.3) − 1)(x − 1.82)/1.48] | [P] default `splice="thesis"`. It differs from Reichart (2001) Eq. 61 (§3.1) |
| Eqs. 3.32–3.38, Tables 3.2–3.5 | C2-dependent relations and nuisance priors for c₁, R_V, BH, x₀, γ | [P] team's `TrotterDustPrior` (not mine); constants checked [M-hist] |
| p. 101 | "We do not model dust extinction at frequencies above the Lyman limit (x > 10.97), since we assume total absorption" | Dust law unity for x > 10.97. Basis of S5 |
| **Eq. 3.39** | Host DLA: Δlog₁₀F_ν = −2.9979×10⁶ (ν/ν_α)⁴ N_HI / [39.4784 (ν − ν_α)² + 9.78275×10¹⁶ (ν/ν_α)⁶], rest-frame ν (following Totani et al. 2006) | [P] `trotter2011_host_dla_delta_log10_flux` |
| §3.4.1 | Source Lyman limit, 911.8 Å; total absorption blueward | [P] host model and Trotter IGM set T = 0 there |
| Eq. 3.40 | ν_obs = ν_Lyα/(1 + z_abs), i.e. **z_abs = λ_obs/λ_Lyα − 1** | [P] continuous Trotter IGM (λ_Lyα = 1215.67 Å; Trotter's ν_α implies 1215.69 Å, a 1.6×10⁻⁵ difference in 1 + z_abs) |
| **Eq. 3.41** + **Table 3.6** | Central relation ln[−ln T] = ln[e^{b₁+tanθ₁(z−z₁)} + e^{b₂+tanθ₂(z−z₂)}]; peak values b₁ = −0.20184, θ₁ = 41.4538°, z₁ = 4.10, b₂ = 1.18711, θ₂ = 79.12°, z₂ = 6.15 | [P] relation; **[J]** evaluated continuously per wavelength (§6.3) |
| Eqs. 3.42–3.45 | Sight-line scatter: σ_f = σ₀((1+z_f)/(1+z₀))^{α_σ}(Δz_f/Δz₀)^{−½}; per-filter δ_f prior | [P] in `TrotterIGMPrior` (reference only); **not used** (deferred, §6.5) |
| Eq. 3.46 | Per-filter deficit at the response-weighted forest redshift z_f: Δlog F = −(e^{δ_f}/ln10)[…] | [P] `calculate_igm_transmission`, `trotter2011_igm_filter_transmission` (reference only) |
| **Eq. 3.47** (§3.5.2, p. 154) | Filter average F = Σ_k F_ν(ν_k) f_n(ν_k) on points evenly spaced in ν | [D] equals the photon mean if f_n is an energy-type (λ-multiplied) curve (§8.1) |
| Fig. 3.5 | E(λ−V)/E(B−V) for c₁ = c₂ = 0.6, R_V = 3.1, x₀ = 4.6, γ = 0.85, BH = 3, c₄ = 0.5 | Reproduced at 4 checkpoints exactly (§5.6) |
| Fig. 3.6 | Parameter-independence panels (A_V, c₂, BH, c₄) | Reproduced qualitatively |
| Fig. 3.24 (p. 145) | Model spectra with forest and Lyman limit, z = 0–9 | Visual agreement at 2 read-off points (§15.4) |

### 4.2 Inoue et al. (2014)

Inoue, A. K., Shimizu, I., Iwata, I., & Tanaka, M. 2014, MNRAS, 442, 1805, *An updated analytic model for
attenuation by the intergalactic medium*. arXiv:1402.0677.

- **Physical model.** The mean IGM transmission e^{−τ} along a random sight line to a source at z_S.
  Absorbers are of two populations: the Lyman-α forest (LAF) and damped Lyman-α systems (DLA). Each
  contributes Lyman-series line opacity and Lyman-continuum opacity. The model is a fit to a Monte Carlo
  simulation calibrated on absorber statistics.
- **Line opacity, Eqs. 21–22.** Lines j = 2…40 (39 lines; **Table 2** gives λ_j and coefficients A_j).
  The term applies for λ_j < λ_obs < λ_j(1 + z_S):
  - LAF: τ = A_j^{LAF,1}(λ/λ_j)^{1.2} for λ < 2.2λ_j; A^{LAF,2}(λ/λ_j)^{3.7} for 2.2λ_j ≤ λ < 5.7λ_j;
    A^{LAF,3}(λ/λ_j)^{5.5} above.
  - DLA: A^{DLA,1}(λ/λ_j)^{2} for λ < 3λ_j; A^{DLA,2}(λ/λ_j)^{3} above.
- **Lyman-continuum opacity** for λ_L < λ_obs < λ_L(1 + z_S), with λ_L = 911.8 Å and x = λ/λ_L:
  - LAF, Eqs. 25–27: branches at z_S < 1.2, 1.2 ≤ z_S < 4.7, z_S ≥ 4.7.
  - DLA, Eqs. 28–29: branches at z_S < 2.0, z_S ≥ 2.0.
  - Coefficients: 0.3248, 2.545×10⁻², 5.221×10⁻⁴, 0.2496, 0.2182, 3.140×10⁻²; 0.2113, 0.07661, 0.1347,
    0.04696, 0.01779, 0.02916, 0.6340, 0.2905. All are transcribed in `inoue2014_igm_optical_depth`.
- **Implementation choices.** Transmission is 0 for observed λ ≤ 911.8 Å, which is outside all data.
  There is a floor of 0 on the continuum terms.
- **Small discontinuities** (≤ 4.8×10⁻⁴ in τ) at the z_S = 1.2, 2.0 and 4.7 branch changes are inherited
  from the published piecewise fit. They appear identically in the independent reference, so they are not
  code defects.
- **Inoue alone does not set T = 0 blueward of the source Lyman limit.** Light emitted at rest
  λ < 911.8 Å is attenuated only by the *intervening* Lyman continuum. This is the subject of S5 (§6.6).

### 4.3 Lamb & Reichart (2000)

Lamb, D. Q., & Reichart, D. E. 2000, *The Detectability of Gamma-Ray Bursts and Their Afterglows at Very
High Redshifts*. arXiv:astro-ph/0002034, <https://arxiv.org/abs/astro-ph/0002034>; DOI 10.1063/1.1291721
(conference proceedings).

- **Use.** Its broadband smoothing uses a frequency-space top-hat of width Δν = 0.2ν. I reproduced that
  kernel (`test/reference/lamb_reichart_smoothing.py`; `test_lamb_reichart_tophat.py`, 5/5 tests).
- **This was a qualitative comparison, not a reproduction.**
  - It used substitutes: F_ν ∝ ν⁻¹ instead of GRB 970228's SED, and Inoue (2014) instead of their forest
    model. Dust was off, per the meeting.
  - Real filters were shown as points [M-hist].
  - At z = 1, real filters agree with the top hat within a few percent. At z ≥ 10, real UVOT band
    averages are dominated by red-leak wings, by orders of magnitude.

### 4.4 Response-curve references

| Reference | What it establishes | Use |
|---|---|---|
| Bessell, M. S. 1990, PASP, 102, 1181, **Table 2** | "Normalized standard passbands" UX, BX, B, V, R, I (filter × 1P21 sensitivity; UX and BX include one airmass) | [P] `bessell-*.ecsv` equal the Table 2 transcription (`test/reference/bessell1990_table2.py`, all 138 values) |
| Bessell, M., & Murphy, S. 2012, PASP, 124, 140, App. A, Eq. A9 | S′(λ) = S(λ)·λ: tabulated standard passbands are λ-multiplied | [P] → the `energy` convention for Bessell |
| Maíz Apellániz, J. 2014, MNRAS, 444, 392, §2 | "both Bessell (1990b) and Cohen et al. (2003) system response functions are photon-counting, i.e., they are already multiplied by λ" | [P] same conclusion; note the opposite naming |
| Doi, M., et al. 2010, AJ, 139, 1628, Table 4 | SDSS 2.5 m system response (QE × throughput), at 1.3 airmass | [P] `sdss2010-*.ecsv`, `photon` |
| Cohen, M., Wheaton, W. A., & Megeath, S. T. 2003, AJ, 126, 1090 | 2MASS relative spectral responses (λ-multiplied) | [P] source of the 2MASS curves |
| IPAC 2MASS Explanatory Supplement §6.4a, tables 1–3 | Official RSR tables: <https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec6_4a.html>, [tbl1](https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec6_4a.tbl1.html), [tbl2](https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec6_4a.tbl2.html), [tbl3](https://www.ipac.caltech.edu/2mass/releases/allsky/doc/sec6_4a.tbl3.html) | [P] spot values in `compare_response_tables.py`; bundled = official/λ (§9.4) |
| HEASARC Swift/UVOTA CALDB | `swu*_20041120v10[4-6].arf` effective areas | [P] instrument responses, `photon` |
| SVO Filter Profile Service (<https://svo2.cab.inta-csic.es/theory/fps/>) | `HST/WFC3_UVIS2.F775W`, `HST/WFC3_IR.F125W`, with `DetectorType` metadata (0 = energy counter, 1 = photon counter) | [P] HST curves; the loader reads `DetectorType` |
| speclite 1.0.0 (DESI; PyPI; BSD-3) | Redistribution of the SDSS, Bessell and 2MASS tables | Source of the bundled canonical files (bytes unchanged) |
| Zhu et al. (2023), as cited in `jetfit/resources/filters/hst_wfc3/README.md` | Identifies the 220101A HST observations as WFC3 F775W and F125W | Basis of the 220101A correction. The full citation is not recorded in the repository. |
| Breeveld et al. (UVOT AB/Vega offsets) | Constants in `scripts/sandbox/create_input.py` | Data-preparation context (§9.7) |

### 4.5 Synchrotron spectrum references

| Reference | Relevance |
|---|---|
| Sari, R., Piran, T., & Narayan, R. 1998, ApJ, 497, L17 | Sharp broken power law with peak F_ν,max: the sharp-asymptote reading of I_ν,max |
| Granot, J., & Sari, R. 2002, ApJ, 568, 820 | Smoothly broken spectral segments with regime-dependent sharpness; the fork's AMPy prescription is a GS02-type sum |
| AMPy/JetFit `SpectralFluxModel`, Dylan Dutton (2025) | The spectrum translated into the vendored fork (`external/VegasAfterglow`, `codex/gs02-smoothing-v201`, `eb288506`, uncommitted modifications at copy time) |
| VegasAfterglow v2.0.1, v2.0.7, v2.0.8 (Yihan Wang et al.; <https://github.com/YihanWangAstro/VegasAfterglow>) | Official engine. `log2_norm_ = 1/s` in `src/radiation/smooth-power-law-syn.cpp` (v2.0.1 line 71; v2.0.8 line 78); fix `faaba870` in v2.0.8 |

### 4.6 Other references

- Reichart, D. E. 2001, ApJ, 553, 235 (astro-ph/9912368): the earlier form of the hybrid dust law
  (Eqs. 54–61), including the pointwise splice (Eq. 61).
- Cardelli, J. A., Clayton, G. C., & Mathis, J. S. 1989, ApJ, 345, 245 (CCM89): the IR/optical branches,
  and the Milky Way law via `dust_extinction`.
- Fitzpatrick & Massa: the UV colour-excess parameterisation, as given by Trotter Eqs. 3.25–3.28. The
  coefficients were taken from the thesis, not re-derived from the FM papers.
- Totani, T., et al. 2006, PASJ, 58, 485: the damping-wing form behind Trotter Eq. 3.39. It was not
  re-derived; Trotter's equation was verified.

---

## 5. Dust extinction

### 5.1 Mathematical structure (Trotter 2011 §3.3)

Wavenumber x = 1/λ[µm], evaluated in the **source frame**: x_rest = (1 + z)·10⁴/λ_obs[Å]. The law
returns A_λ in magnitudes.

**CCM89 branches** (x ≤ 3.3), A_λ,CCM = A_V[a(x) + b(x)/R_V]:

- x < 1.1: a = 0.574 x^1.61, b = −0.527 x^1.61. Following Trotter Eq. 3.11 there is no lower bound
  (Reichart uses 0.3); a(0) = b(0) = 0.
- 1.1 ≤ x ≤ 3.3, with y = x − 1.82:
  - a = 1 + 0.17699y − 0.50447y² − 0.02427y³ + 0.72085y⁴ + 0.01979y⁵ − 0.77530y⁶ + 0.32999y⁷;
  - b = 1.41338y + 2.28305y² + 1.07233y³ − 5.38434y⁴ − 0.62251y⁵ + 5.30260y⁶ − 2.09002y⁷.

**FM law**, A_λ,FM = A_V[1 + k(x)/R_V], with k = c₁ + c₂x + c₃D(x; x₀, γ) + c₄F(x):

- D = x²/[(x² − x₀²)² + x²γ²];
- F = 0.5392(x − 5.9)² + 0.05644(x − 5.9)³ for x > 5.9, else 0;
- c₃ = BH·γ².

**Hybrid with splice** (`splice="thesis"`, Eq. 3.29):

| Region | A_λ |
|---|---|
| x < 1.82 | A_CCM(x) |
| 1.82 ≤ x ≤ 3.3 | A_CCM(x)·[1 + (A_FM(3.3)/A_CCM(3.3) − 1)(x − 1.82)/1.48] |
| x > 3.3 | A_FM(x) |

- The splice is continuous at both ends; the slope has a kink there by construction.
- `splice="reichart"` (Eq. 61) is A_CCM + w(A_FM − A_CCM) pointwise, with w = (x − 1.82)/1.48.
- Transmission: T_λ = 10^{−0.4 A_λ}.

### 5.2 Inputs, units, domain and validation

| Input | Meaning | Unit |
|---|---|---|
| `x` | rest-frame inverse wavelength | µm⁻¹ |
| `Av` | V-band extinction | mag |
| `Rv` | A_V/E(B−V) | — |
| `c1`, `c2` | FM linear terms | — |
| `BH` or `c3` | bump height, or c₃ = BH·γ² | — |
| `c4` | far-UV curvature | — |
| `x0`, `gamma` | bump centre and width | µm⁻¹ |

- **Invalid inputs.** Non-finite or non-positive `x` raises `ValueError`, with a message pointing to an
  upstream zero or negative wavelength. Non-finite parameters raise. `Rv = 0` raises. If
  A_CCM(3.3) = 0, the thesis splice raises.
- **`Av = 0`** returns exact zeros before any shape arithmetic.
- **Array behaviour.** Scalars, 1-D and N-D arrays all work, with boolean masks and no Python loops.
  Scalar in gives scalar out.
- **No frame conversion inside the kernel.** No function takes `z`; the caller supplies x_rest.
- **Production domain.** `trotter_source_attenuation` returns **1 outside 0.3 < x_rest < 10.97**.
  Jonathan's guard is kept so the law is never extrapolated into the Lyman continuum. It makes the dust
  transmission a **step** at those x values, which the integrator handles as refinement breakpoints
  (§8.3).

### 5.3 Milky Way dust and the CCM alternative

- **Milky Way** extinction is not my evaluator. It is `dust_extinction.parameter_averages.CCM89`,
  evaluated at the **observed** x = 10⁴/λ_obs over its calibrated `x_range` (0.3–10 µm⁻¹). Outside that
  range it is unity. Parameters: `ebv_milky_way`, `rv_milky_way` (default 3.1).
- **`source_extinction_model = 'ccm89'`** uses the same CCM89 class for the source with
  `ebv_source_frame`, `rv_source_frame`. The Sycamore wave-v2 campaigns use this.
- **`'trotter2011'`** uses the hybrid law. It is the default when the key is unset
  (`DEFAULT_SOURCE_EXTINCTION_MODEL`).

### 5.4 Pseudocode (as implemented)

```text
trotter_source_attenuation(x_rest, ext):                          # jetfit/mcmc/trotter_extinction.py
    T = ones_like(x_rest)
    valid = finite(x_rest) & (0.3 < x_rest < 10.97)
    if none valid: return T
    c1, Rv, BH, x0, gamma = TrotterDustPrior.get_physical_dust_params(ext['c2'], ext)   # team's
    T[valid] = resolve_source_frame_transmission(x_rest[valid], ext, ..., c4_key='c4')  # mine
    return T

resolve_source_frame_transmission(x, ext, get_params, c4_key):    # jetfit/core/extinction.py
    c1, Rv, BH, x0, gamma = get_params(ext['c2'], ext)
    Av = ext['av_source_frame'] if present else Rv * ext['ebv_source_frame'] (else ValueError)
    c4 = ext.get(c4_key, 0.0)
    return 10**(-0.4 * trotter_extinction_bh(x, Av, Rv, c1, c2, BH, c4, gamma, x0, splice='thesis'))
```

### 5.5 Where it lives and how it is called

| Item | Location |
|---|---|
| Evaluator | `jetfit/core/extinction.py`: `ccm_ab`, `ccm_extinction`, `drude`, `fm_curvature`, `fm_color_excess`, `fm_extinction`, `trotter_extinction`, `trotter_extinction_bh`, `transmission`, `delta_log10_flux`, `TrotterExtinction`, `resolve_source_frame_transmission`; constants `X_LOW = 1.82`, `X_HIGH = 3.30`, `X_FUV = 5.9`, `CCM_X_IR_MAX = 1.1` |
| Production wrapper | `jetfit/mcmc/trotter_extinction.py`: `trotter_source_attenuation`, `TROTTER_X_MIN_INV_MICRON = 0.3`, `TROTTER_X_MAX_INV_MICRON = 10.97` |
| Priors (team) | same file: `TrotterDustPrior` (`hyperparams`, `delta_sigmas`, `log_prior`, `get_physical_dust_params`, `float_hyperparams`) |
| Call sites | `MCMCModels._node_source_attenuation` (integrated rows, per node); `MCMCModels.model_extinction` (monochromatic rows); `MCMCModels._attenuation_breakpoints` (domain steps) |
| Configuration | top-level `source_extinction_model = 'trotter2011'`; `[[extinction]]`: `av_source_frame`, `c2`, `c4`, `delta_c2_c1`, `delta_c1`, `delta_c2_rv`, `delta_rv`, `delta_c2_bh`, `delta_bh`, `delta_x0`, `delta_gamma`, `ebv_milky_way` (see `run_configs/bandpass_integration/090424_trotter/model.toml`) |
| Parameter transformations | sampled `c2` → (c₁, R_V, BH, x₀, γ) by the team's priors; `BH → c₃ = BH·γ²` in `trotter_extinction_bh`; `A_V` from `av_source_frame` or R_V·`ebv_source_frame` |

**Changes since 11 September.** The evaluator file is unchanged (diff against the original bundle:
none). Jonathan's integration on 13 Sep changed only the call site: the `c4` key mapping and the domain
guard.

**Division of labour.** The C2-dependent prior evaluates prior probabilities and maps c₂ to the shape
parameters. The deterministic evaluator turns those parameters into A_λ. Neither computes the other's
quantity.

### 5.6 Validation

| Check | Result | Status |
|---|---|---|
| 79-test original suite (`test/core/test_extinction_full_original.py`). Controls: A_V = 0 → 0; independent Horner-method CCM; FM baseline with BH = c₄ = 0; Drude peak and width; FUV on/off at 5.9; splice continuity with a 20,001-point scan; unit round trips; BH-vs-c₃ regression guard; one-at-a-time independence; input validation; glue isolation | 79/79 pass on the final code | [M-final, 27 Dec] |
| Jonathan's 5 core tests (`test/core/test_extinction.py`) | pass | [M-final] |
| Independent thesis evaluator (Jonathan, `e08431a9`) vs final production | Originally **4.3×10⁻¹⁵** maximum relative difference over 0.3 < x < 10.97 µm⁻¹, including the splices [Record: `SCIENTIFIC_AUDIT.md`; parameter sets not recorded]. **Re-measured 27 Dec:** 60 random parameter sets (A_V 0.05–3, c₂ −0.2–1.5, c₄ 0–1, nuisance deltas ~N(0, 0.05)), 200,007 points each including 1.1, 1.82, 3.3 and 5.9 → max relative difference in A_λ **5.6×10⁻¹⁵** (|A| > 10⁻³ mag), in T **2.6×10⁻¹⁴** | [M-final]; script `reports/ethan_history/2026-09-11_trotter_extinction/` (see README) |
| Fig. 3.5, caption parameters | E(λ−V)/E(B−V): x = 0 → −3.100 and x = 1.82 → 0.000 (identities); bump peak x = 4.6 → 6.360 and x = 9 → 9.480 (hand-derived from the caption parameters, not read from the figure); plus a visual side-by-side with the scanned figure | Re-run 27 Dec: identical [M-final]. Analytic checkpoints exact; figure agreement visual only |
| Fig. 3.6 defaults: c₁(c₂ = 0) = 2.565, R_V(c₂ = 0) = 4.436 from Eqs. 3.32/3.34 | Matches the thesis's 2.57/4.44; all four panels qualitatively | [M-hist] |
| Thesis vs Reichart splice | max 0.077 mag (Fig. 3.5 parameters) | [M-hist] |
| CCM89 IR/optical boundary (x = 1.1) | Jump of 3.1×10⁻⁴ in a(x) (0.046% relative; the 11 Sep report quoted ~0.03% for A_λ); a property of the published CCM89 fit. The independent Horner CCM agrees to 2.1×10⁻¹⁵ elsewhere | [M-final]; documented, not "corrected" |
| Comparison with `dust_extinction.CCM89` | Not done on 11 Sep (no network). Since then the production CCM path uses `dust_extinction` directly, and the bandpass CCM test checks it against a dense reference (5×10⁻⁵) | Partial |

---

## 6. Hydrogen absorption

### 6.1 Physical effects and how each is represented

Dust extinction and neutral-hydrogen absorption are **separate physical effects**. Each is a
transmission factor, and they are multiplied **per wavelength**:

T(λ) = T_src-dust · T_HI,host · T_IGM · T_MW

| Effect | Physics | Representation in the code |
|---|---|---|
| Host neutral hydrogen, DLA damping wing | Lorentzian wings of host Ly-α absorption for column N_HI, centred at observed 1215.67(1+z) Å | `host_hi_absorption_model = 'trotter2011'`, Eq. 3.39, `nhi_host` |
| Source (host) Lyman limit | Photoionisation of host H I blueward of rest 911.8 Å; Trotter assumes total absorption | Hard T = 0 for λ_obs < 911.8(1+z) in the **Trotter host** model and in the **Trotter IGM** model. **Not** imposed by Inoue alone (§6.6) |
| Intervening Lyman-series absorption (Ly-α forest + higher lines) | Absorbers at 0 < z_abs < z remove light at λ_obs = λ_j(1 + z_abs) | Inoue: 39 lines, LAF + DLA populations. Trotter: an effective forest relation in z_abs |
| Intervening Lyman continuum | Absorbers photoionised by light at λ_obs < 911.8(1 + z_abs) | Inoue LC terms (Eqs. 25–29). The Trotter IGM instead uses total absorption below the source Lyman limit |

### 6.2 Inoue (2014): implementation

- **Function.** `inoue2014_igm_optical_depth(λ_obs[Å], z)` returns τ. `inoue2014_igm_transmission`
  returns e^{−τ}. Both are in `jetfit/core/hydrogen_absorption.py`.
- **Coefficients.** `_LYMAN_SERIES` holds 39 rows (λ_j, LAF₁₋₃, DLA₁₋₂). The formulae and branches are
  as in §4.2.
- **Frames.** λ is observed; z is the source redshift. Each line's domain is λ_j < λ < λ_j(1+z); the
  continuum domain is 911.8 < λ < 911.8(1+z).
- **Edge cases.** z = 0 gives τ ≡ 0. For λ_obs ≤ 911.8 Å, τ = ∞.
- **Independent testing** [M-hist, 22 Sep].
  - Reference implementation: `reports/ethan_history/2026-09-22_hydrogen_audit/scripts/independent_reference.py`.
    It imports nothing from `jetfit`, uses a different branching structure, and takes coefficients
    re-fetched from the arXiv paper to 4 significant figures.
  - On 200,000-point grids at z = 0, 1, 2, 4, 5.913 and 6: max |ΔT/T| ≤ 1.6×10⁻⁴. That floor is set by
    the 4-figure coefficients; a mutation test shows the comparison is sensitive.
  - Retained in `test/core/test_hydrogen_absorption_audit.py` (literature spot checks, regime boundaries,
    scalar/vector consistency, stability).
- **Inherited discontinuities.** At the z_S = 1.2, 2.0 and 4.7 branch changes, up to 4.8×10⁻⁴ in τ. They
  come from the published fit and must not be "fixed" by retuning coefficients.

### 6.3 Trotter IGM: continuous central relation (production option `trotter2011`)

`trotter2011_igm_transmission(λ_obs, z, delta_igm=0)` in `hydrogen_absorption.py`:

| Region (observed λ) | T |
|---|---|
| λ < 911.8(1+z) | 0 (source Lyman limit, total absorption) |
| 911.8(1+z) ≤ λ < 1215.67(1+z) | exp(−e^δ τ(z_abs)), with z_abs = λ/1215.67 − 1 and τ = e^{b₁+tanθ₁(z_abs−z₁)} + e^{b₂+tanθ₂(z_abs−z₂)} (Eq. 3.41, Table 3.6 peak values) |
| … where z_abs ≤ 0 | τ = 0 |
| λ ≥ 1215.67(1+z) | 1 |

- **Implementation of τ.** `jetfit/models/trotter_lyman_alpha.py::trotter_igm_optical_depth`
  (vectorised). Production uses δ = 0, the mean relation; no configuration sets it.
- **Nature of this option** [J]. The October team decision was that the deficit "changes as a function
  of wavelength", multiplied into the spectrum before filter weighting [Record: transcript]. Jonathan's
  wording in `1ee3c215` is precise: "a continuous mean-curve approximation motivated by Trotter's
  Fig. 3.24, **not** the fitted per-filter prescription of Eqs. 3.45–3.46."
- **Calibration range.** The relation is calibrated on absorbers at z_abs ≈ 2–6.3. For current events
  (z ≤ 2.2 apart from 220101A and 210905A) it is evaluated partly below that range: an extrapolation.
- **z_abs ≤ 0 choice** [J; not in the thesis]. Setting τ = 0 gives a 2.2% step at observed 1215.67 Å for
  z < 0.333. No bundled response reaches that wavelength: the bluest UVW2 cell starts at 1595 Å.
- **Validation** [M-hist].
  - Production equals pointwise `calculate_igm_transmission(z_abs, …)` exactly (ΔT = 0).
  - Band integrals agree with an independent continuous reference to ≤ 6.9×10⁻⁷
    (`test/core/test_hydrogen_bandpass_regression.py`).
  - With dust × Trotter × host DLA combined: ≤ 4.7×10⁻⁵.
  - Fig. 3.24: two read-off points agree within 0.004 and 0.011 dex.

### 6.4 The per-filter question: history and resolution

| Stage | What happened |
|---|---|
| Team code (Sept) | `trotter2011_igm_filter_transmission` computed one Eq. 3.46 transmission T_f for a filter (from configured z_f, Δz_f, δ_f). It multiplied T_f onto **every** wavelength of the filter whenever any part overlapped the forest window, and set T = 0 below the source Lyman limit. |
| 22 Sep diagnostic | Flux redward of Ly-α was attenuated by the forest factor. An isolated example differed from a forest-only treatment by **91.9%** of band flux. I called it "Finding H-1", a bug, and supplied a forest-only mask. |
| 25 Sep correction | Trotter §3.4.2 says z_f and Δz_f come "from the portion of the filter that is blueward of Lyα and redward of the Lyman limit", and then gives "the IGM model flux deficit **for filter f**". That defines z_f; it does **not** say the deficit applies only to the forest part. The whole-filter code was a faithful implementation of the literal reading (matching an independent whole-filter integral to 10⁻⁶). The forest-only code matched the physical reading (6×10⁻⁷). Differences: 4.4% (UVOT u, z = 1.85) to 70.7% (F775W, z = 5.29). **These are two legitimate prescriptions, not a bug and its fix.** |
| October decision | Attenuation is a function of wavelength, applied before filter weighting [Record]. Dan also said "Should be using the per filter prescription I think… one very generic top hat filter. But… we take the actual function, multiply it [by] the actual attenuation… then do the filter weighting." The first sentence is ambiguous, so the per-filter machinery was retained for reference. |
| Production now | **Neither filter-level form.** The continuous relation (§6.3) is applied inside the band integral. Compared with the forest-only scalar on the real pairs: ≤ 0.88% (36 of 52 overlapping pairs; most < 0.1%). Synthetic F775W with the forest across the whole band: −22% (z = 6.3) and −24% (z = 7.0), because T at the mean redshift ≠ the mean of T across the window. |
| Reference-only functions kept | `trotter2011_igm_filter_transmission` (restored unchanged in the 6 Oct audit; not reachable from `hydrogen_transmission`, which rejects its keyword arguments); `calculate_igm_transmission` (Eq. 3.46); `filter_igm_parameters`, `filter_parameter_suffix`; `TrotterIGMPrior` (Eq. 3.45) |
| Deprecated settings | Per-filter configuration triplets `z_f_<f>`, `delta_z_f_<f>`, `delta_igm_<f>` are **rejected** by `jetfit/mcmc/parameters.py` with an explanation, because production has no consumer and accepting them would silently ignore them. The production preflight also names them as errors. |

### 6.5 Sight-line scatter (deferred)

- **Trotter's prescription.** Each filter's forest deficit is offset by a nuisance δ_f with prior width
  σ_f = σ₀((1+z_f)/(1+z₀))^{α_σ}(Δz_f/Δz₀)^{−½} (Eqs. 3.42–3.45). It represents the real variance
  between sight lines around the central relation. It matters for inference because it lets the fit
  absorb a sight line that is more or less opaque than the mean, rather than biasing intrinsic
  parameters. Its absence can make posteriors over-confident for bands dominated by the forest.
- **Status.** **Not implemented.** δ = 0 everywhere. Per the 24 Dec decision, it is deferred until after
  the initial production fits.
- **What a continuous implementation must preserve** [Inference]. A single per-filter δ_f is undefined
  once absorption is continuous. A continuous version needs a stochastic transmission field in z_abs whose
  correlations are physically meaningful:
  - overlapping filters sample the same absorbers, so their deficits are correlated;
  - all epochs of one burst share one sight line, so δ is fixed in time;
  - the variance should shrink with the redshift path length averaged, which is the role of the Δz_f
    term.
  
  A per-wavelength independent nuisance would violate all three. This needs a team design decision; no
  such model exists in the code.

### 6.6 Lyman-limit behaviour by configuration

This depends on the models selected. **The prescriptions do not all impose the same cutoff.**

| IGM | Host H I | Flux emitted at rest λ < 911.8 Å |
|---|---|---|
| `none` | `none` | **Unattenuated by hydrogen.** Trotter dust is unity for x > 10.97, so it is not removed at all. Production refuses this when bands reach blueward of observed Ly-α, unless set explicitly (§13.3). |
| `inoue2014` | `none` | Attenuated **only** by the intervening Lyman continuum (finite; small at low z) |
| `trotter2011` | `none` | T = 0 (built into the continuous Trotter IGM) |
| any | `trotter2011` | T = 0 (host Lyman limit) plus the DLA damping wing for `nhi_host` |

**S5 (new in this report).** With the recommended baseline (Inoue, host off), the source Lyman limit is
not imposed. I measured the share of the integrated band flux originating at rest λ < 911.8 Å at the
e2e parameter points [M-final, 27 Dec; script `reports/production/lyman_limit_share_20261227.py`]:

| Event | Band | Share |
|---|---|---:|
| 140506A (z = 0.889, seed) | UVW2 | **23.7%** |
| 140506A | UVW1 | 6.9% |
| 140506A | UVM2 | 2.4% |
| 160131A (z = 0.97, prior guess) | UVW1 | 11.9% |
| 160131A | UVM2 | 4.9% |
| 090424, 250129A | UVOT | 0.0% |

Trotter assumed total absorption there (p. 101; §3.4.1). Options:

- **(a)** accept Inoue's intervening-only treatment;
- **(b)** set `host_hi_absorption_model = 'trotter2011'` with an `nhi_host` parameter. That imposes the
  limit but also adds a damping wing;
- **(c)** add a separate source-Lyman-limit switch, which would be new code.

This is a scientific decision, not a code defect. It is the September "Decision 4" in a narrower form.

### 6.7 Configuration interface

| Key / flag | Values | Notes |
|---|---|---|
| `igm_absorption_model` (TOML top level) / `--igm-absorption-model` | `none`, `inoue2014`, `trotter2011` | The command line overrides the TOML. An unset value is recorded with origin `legacy_default_off`. |
| `host_hi_absorption_model` / `--host-hi-absorption-model` | `none`, `trotter2011` | `trotter2011` requires an `[[absorption]]` parameter named `nhi_host`. With `scale = "log"` it is sampled as log₁₀ N_HI; the model receives linear cm⁻². |
| Redshift | `z` must be fixed and on a linear scale when any hydrogen model is on | Enforced in `parameters.py` |
| Dispatcher | `hydrogen_transmission(λ, z, igm_model=, host_model=, nhi_host_cm2=)` | `jetfit/core/hydrogen_absorption.py` |
| Step locations | `hydrogen_step_wavelengths(z, igm_model=, host_model=)` | Used for refinement breakpoints |

---

## 7. Attenuation and photometry architecture

### 7.1 Observation categories (do not conflate)

`jetfit/core/input.py` gives each row a `DataType`. The masks are on `obs.as_arrays`.

| Category | Mask | Model quantity | Filter integration? | Dust / H I |
|---|---|---|---|---|
| Spectral flux density (optical/NIR/UV photometry, radio) | `sflux_loc` | F_ν [mJy] at a catalogue frequency, **or** the response-weighted ⟨F_ν⟩ if the label resolves to a response | Yes, for rows whose label resolves (§8, §9) | Integrated rows: inside the integral. Monochromatic rows: dust only if `extinguishable`; H I on all spectral rows |
| Integrated flux (X-ray band flux, e.g. 0.3–10 keV) | `iflux_loc` | ∫F_ν dν between `int_lower` and `int_upper`, from the model's own `integrated_flux` | **No.** This is the repository's energy-band category and is unrelated to optical filter integration. | None: outside the `extinguishable` range, and gas applies only to spectral rows |
| Spectral index | `sindex_loc` | model spectral index between two frequencies | No | None |

- **`extinguishable`** = 9×10¹³ ≤ ν ≤ 2.99×10¹⁵ Hz (observed). It is a pre-existing mask marked
  "TODO: Temp use CCM range". It gates dust on **monochromatic** rows only.
- **Integrated rows** apply dust at every node, wherever the dust law's own domain allows.

### 7.2 Model-evaluation pathway (actual order)

```text
MCMCModels.model(params)                                            # jetfit/mcmc/mcmc.py
  afterglow = afg_model(**params['model'], **afg_kw)                # one model object per evaluation
  modeled   = afterglow.model(obs)          # intrinsic: F_nu at catalogue nu (sflux), band flux (iflux), index (sindex)
  if bandpass_enabled:                                              # --bandpass-integration verified
      modeled, integrated = model_bandpasses(afterglow, modeled, params)
         for each spectral band label with a resolved response (resolve_response; §9.5):
             [skip if bandpass_selective and the response does not reach x_rest >= 3.3]
             plan = _band_plan(band, times):
                 (lambda_i, w_i)  = response.quadrature(None)       # full curve, measure from convention
                 refine cells at attenuation steps / steep transmission   (_refined_attenuation_quadrature)
                 T_i = _node_extinction(1e4/lambda_i)               # = T_src-dust * T_HI * T_MW at every node
                 sample wavelengths: all nodes if afterglow.sharp or nodes=0,
                                     else 16 nodes at quantiles of w*T, plus both ends
             sampled = afterglow.spectral_flux_grid(times, nu)      # engine grid (default)  [or spectral_flux]
             <F_nu>  = sum_i F_nu(lambda_i) * T_i * w_i             # _finish_band; log-log cubic between samples
             modeled[rows] = <F_nu>;  integrated[rows] = True
  return model_extinction(modeled, params, skip_mask=integrated):
      pos = extinguishable & ~integrated                            # monochromatic dust-eligible rows
      1. source dust on pos           (Trotter at x_rest = (1+z)*x_obs, or CCM89 with ebv_source_frame)
      2. H I on spectral & ~integrated (hydrogen_transmission at each row's catalogue wavelength)
      3. host terms (host_flux_convention):
            intrinsic (default): add host; on integrated rows multiply the host by the
                                 response-averaged MW transmission sum_i w_i T_MW(lambda_i)
      4. Milky Way dust on pos         (observed x)
      5. observed convention only: add host after everything
log_likelihood_fn: calibration offsets -> slop -> chi^2 (unchanged JetFit machinery)
```

### 7.3 Stage table

| Stage | Entry point | Input → output | Units / shape | Configuration | Integrated vs monochromatic |
|---|---|---|---|---|---|
| Parameters | `Parameters.from_toml`, `samples_to_dict` | TOML → dict of categories (`model`, `extinction`, `absorption`, `host`, `offsets`, `slop`) | scalars (linear scale after transform) | model TOML | shared |
| Response resolution | `MCMCModels.band_response` → `jetfit.core.bandpass.resolve_response` | label (+ catalogue ν) → `Bandpass` or `None` | — | `generic_filter_policy`, `[filter_overrides]` | integrated only |
| Quadrature | `Bandpass.quadrature`, `quadrature_cells`, `refine_photon_cells` | curve → nodes λ_i [Å], weights w_i (Σ = 1) | (N_nodes,) | `JETFIT_BANDPASS_*` environment variables, `--bandpass-nodes` | integrated |
| Intrinsic spectrum | `afterglow.spectral_flux(t, ν)` / `spectral_flux_grid(t, ν)` | (t [d], ν [Hz]) → F_ν [mJy] | (N_t·N_samples,) or (N_t, N_samples) | model class | both |
| Source dust | `_node_source_attenuation` / `model_extinction` | x_rest [µm⁻¹] → T | per node / per row | `source_extinction_model`, `[[extinction]]` | distinct call sites, same functions |
| H I | `hydrogen_transmission` | λ_obs [Å], z → T | per node / per row | `igm_absorption_model`, `host_hi_absorption_model`, `nhi_host` | same function |
| Milky Way | `_node_milky_way_attenuation` / `model_extinction` | x_obs → T | per node / per row | `ebv_milky_way`, `rv_milky_way` | same law |
| Band sum | `_finish_band` | (N_t, N_nodes) → (N_t,) | mJy | `JETFIT_BANDPASS_INTERPOLATION` (cubic) | integrated |
| Host terms | `model_extinction` | adds `params['host'][name]` to its rows | mJy | `host_flux_convention`, `[[host]]` | convention-dependent (§7.5) |
| Likelihood | `log_likelihood_fn` → `calibration_offsets`, `slop`, `chi_squared` | model, observations → lnL | scalar | `[[offsets]]`, `[[slop]]` | shared |

### 7.4 How double attenuation is prevented

- `model_bandpasses` returns the `integrated` mask, and `model_extinction(…, skip_mask=integrated)`
  applies **nothing** to those rows except the host term.
  - Dust and the Milky Way are restricted to `extinguishable & ~skip`.
  - H I is restricted to `sflux_loc & ~skip`.
- Inside the integral, the attenuation is the product at each node, summed **once**.
  `transmitted_weight` is used only to place nodes.
- **Tests** (`test/mcmc/test_filter_integration_audit.py::AttenuationAppliedOnceTests`).
  - The case has source dust, Trotter IGM, a host DLA and Milky Way dust, with A(λ) varying more than
    10× across the band.
  - The full `model()` value equals the dense ∫F_ν A W / ∫W to < 10⁻³.
  - Four wrong alternatives each differ by more than 1%: A(pivot) after integration; band-mean A; and
    each of those applied twice.
  - A monochromatic row in the same observation gets its attenuation exactly once (10⁻⁹).
  - Averaging each factor separately and then multiplying would be 3.3% off (`test_dust_hydrogen_ordering.py`).

### 7.5 Host-galaxy flux

**Historical definition** (recovered from commit `e6a8198d`, 2025-06-11). The `model_extinction`
docstring orders the corrections:

1. source-frame dust;
2. host galaxy contribution;
3. Milky Way dust.

So the host term is added **before** Galactic extinction and is dimmed by the Milky Way. It is **not**
dimmed by the GRB's source-frame dust.

| Convention | Monochromatic rows | Integrated rows |
|---|---|---|
| `intrinsic` (**default**, historical) | (F·T_src·T_HI + host)·T_MW(λ_row) | ⟨F·T_src·T_HI·T_MW⟩ + host·Σw_i T_MW(λ_i) (host taken flat in F_ν across the band) |
| `observed` | F·T_src·T_HI·T_MW + host | ⟨F·T_src·T_HI·T_MW⟩ + host |

- **Earlier inconsistency, now corrected.** Before 24 Dec, the code with the key unset dimmed the host
  by the Milky Way on monochromatic rows but **not** on integrated rows. My 6 Oct audit found this; it was
  latent then because no host group sat on a band with a response. Once canonical responses integrated
  SDSS r and i, it became live for 090424, whose host terms are on r and i.
  - Monochromatic lnL is unchanged from historical fits.
  - The 090424 integrated − monochromatic comparison moved from +13.1 to +20.9 (§12.3).
- **Origin recorded.** `host_flux_convention_origin` is `config` or `default_historical`. An unset key
  with host terms present gives a preflight **warning**, not an error.
- **Neither convention attenuates the host by H I.** The host is added after the H I factor. This is
  irrelevant redward of Ly-α. For high-z hosts with host terms on forest-affected bands, it would need
  thought [Inference; no current event has that].
- **External priors (S3).** A host prior taken from published photometry must match the convention:
  corrected for Galactic extinction → `intrinsic`; not corrected → `observed`.

### 7.6 Response-integrated vs monochromatic: what each represents

- **Integrated row.** The AB-equivalent mean flux density the detector would report for the attenuated
  spectrum: photon-weighted for photon-type curves, or with the equivalent energy-measure algebra for
  λ-multiplied curves.
- **Monochromatic row.** F_ν at the catalogue frequency, times attenuation at that one wavelength. It
  ignores the spectral shape across the band and any partial-band absorption.

The two agree for smooth spectra in unattenuated bands. They differ substantially wherever attenuation
or the spectrum varies across the band (§12.4).

---

## 8. Filter integration

### 8.1 Physical measure

For a model in F_ν and a photon-counting detector with ordinary response R(λ) (effective area or
throughput), the count rate is C ∝ ∫F_λ R λ/(hc) dλ. With F_λ = F_ν c/λ²:

  C ∝ (1/h) ∫ F_ν R dλ/λ  ⇒  **⟨F_ν⟩ = ∫F_ν R dλ/λ / ∫R dλ/λ**  (photon measure; AB-equivalent)

A curve tabulated as S(λ) = λ·R(λ), "λ-multiplied" (SVO `DetectorType = 0`, "energy counter";
Bessell & Murphy 2012 Eq. A9), gives the same quantity with the energy measure:

  **⟨F_ν⟩ = ∫F_ν S dλ/λ² / ∫S dλ/λ²**

- **Why the weighting follows the file.** It depends on how the supplied curve is tabulated, not only on
  the detector's operating principle. The same physical photon-counting system can be published either
  as R or as λR, and the measure must remove λ exactly once.
  - Applying the photon measure to a λR curve gives an energy-weighted mean (one λ too many).
  - Applying the energy measure to an R curve double-removes λ.
  - The 2MASS case (§9.4) is a concrete example: identical system, two tabulations.
- **Relation to Trotter Eq. 3.47.** Trotter sums F_ν f_n on points evenly spaced in ν, i.e.
  ∫F_ν f dν / ∫f dν. Since dν ∝ dλ/λ²:
  - with f = λR (energy-type curve), Eq. 3.47 equals the photon mean [D, exact];
  - with f = R it differs by a factor of ν in the weight: −0.1% to −1.5% without dust, −7.9% to +5.8% with
    090424 dust, on the real UV pairs [M-hist, 25 Sep].
  - The thesis does not say which kind of curve it used. The October decision was that the weighting
    follows each curve's definition [Record]. That resolved Decision 1.
- **Discrete form** (`Bandpass._measure_weights`). w_i ∝ A_i Δλ_i/λ_i (photon) or T_i Δλ_i/λ_i²
  (energy), normalised so Σw_i = 1. `unknown` raises. Absolute normalisation of the curve and the constants
  cancel.

### 8.2 Selective vs full integration

- **The 3.3 µm⁻¹ rule** (22 Sep sync). Above source-frame x = 3.3 µm⁻¹ the dust law has UV structure
  (the 2175 Å bump region), and further blueward lie the Ly-α forest and Lyman limit.
  - `requires_bandpass_integration(response, z, x_threshold=3.3)` computes
    x_max = (1+z)·10⁴/λ_blue, where λ_blue is the **lower edge of the bluest cell with nonzero response**
    (`Bandpass.support_angstrom`).
  - "Crossing" includes faint tails, bands entirely beyond the boundary, and a boundary exactly on a cell
    edge. Zero-response cells never count. There is no fractional threshold.
- **History.**
  - 22 Sep: selective integration agreed.
  - 6 Oct: any-support rule; selective made the default (mine).
  - 7 Oct: **integrate-all made the default; selective became opt-in** (Jonathan, `1ee3c215`). The
    24 Dec decision confirmed integrate-all.
- **Final default.** Every row whose label resolves to a response is integrated, at every redshift.
  Selective mode (`JETFIT_BANDPASS_SELECTIVE=1` or `bandpass_selective=True`) skips only bands lying
  entirely at x_rest < 3.3. It is an optimisation, recorded in provenance as `bandpass_selective`.
- **Why the shortcut is kept but not the default** [M-hist, M-final].
  - Faint tails can make "crossing" bands of almost any UVOT filter: UVOT B and V have nonzero response
    down to 1900 Å and 2220 Å.
  - Cutting a 6×10⁻⁴ tail (090424 V) changes the integrated flux by only 2.3×10⁻⁴. But the band then falls
    back to the monochromatic path, which differs by ≈0.7%.
  - Generic r and i at z = 0.544 never cross, so selective mode leaves them monochromatic. For 090424 that
    changes lnL by −20.0 relative to integrate-all (6684.586 vs 6704.582 at the seed) [M-final].
  - Runtime gain: 090424 0.35 s vs 0.45 s; 111228A 2.8 s vs 5.6 s.

### 8.3 Numerical algorithm (final)

```text
_band_plan(band, times):
  (lambda_i, w_i) = Bandpass.quadrature(None)            # every tabulated cell; ARF bins full-width incl. edges,
                                                         #   SVO points with half cells at the ends
  if JETFIT_BANDPASS_REFINE (default on):
      steps = _attenuation_breakpoints(z):               # (1+z)1e4/{10.97, 0.3} (Trotter dust), CCM x_range edges,
                                                         #   MW x_range edges, Inoue line red edges, Trotter Ly-a and LL,
                                                         #   host Ly-a centre
      split a cell into 8 sub-cells (cut exactly at steps) if it contains a step,
          or |Delta ln T| > 0.1 across it, or exactly one edge has T = 0
      sub-weights share the cell weight in proportion to the response's measure:
          log(b/a) for photon, 1/a - 1/b for energy      # refine_photon_cells (energy branch: Jonathan, 1ee3c215)
  T_i = _node_extinction(1e4/lambda_i)                   # dust x H I x MW at every node
  if afterglow.sharp or nodes == 0: sample at every node
  else: 16 nodes at quantiles of w_i*T_i ('transmitted'; falls back to response quantiles if sum = 0)
        plus first and last node
_finish_band:
  F at samples (engine grid: spectral_flux_grid(times, nu) when the model provides it)
  F_i = exp(CubicSpline(ln lambda_s, ln F_s)(ln lambda_i))   # linear if < 4 samples; F must be > 0
  <F_nu>(t) = sum_i F_i * T_i * w_i
```

- **Repository mapping.** `jetfit/core/bandpass.py` (`Bandpass`, `quadrature`, `quadrature_cells`,
  `_cell_edges`, `support_angstrom`, `quantile_nodes`, `refine_photon_cells`,
  `requires_bandpass_integration`). `jetfit/mcmc/mcmc.py` (`_band_plan`, `_finish_band`,
  `_refined_attenuation_quadrature`, `_attenuation_breakpoints`, `_node_extinction`,
  `integrate_spectral_bandpass`, `model_bandpasses`).
- **Interpolation investigation** (25 Sep).
  - Linear log–log interpolation reaches 0.24% for a smooth self-absorption turnover.
  - Cubic stays below 9×10⁻⁵ for every smooth GS02 shape tested.
  - Neither resolves an undeclared hard kink; cubic can then be worse: UVOT-V 0.652% vs 0.059%.
- **Refinement and full-width ARF edges.** Together these fixed 1,151 of the uploaded integrator's
  1,776 failures. Without refinement, errors reached 16% for bands with T ≥ 10⁻² and 64% overall
  [M-hist].
- **Transmitted-weight node placement.** For UVW2 behind a host Lyman limit, where only the red wing
  survives, response-based nodes gave 2.9% error [M-hist].
- **Engine grid** (23 Dec). For VegasAfterglow models, `spectral_flux_grid` evaluates the t × ν outer
  product in one call. Results are identical to paired requests. With 2.0.8 the grouping no longer
  matters (≤ 2.6×10⁻⁴ per band; §10.4). `JETFIT_BANDPASS_BATCH=1` (off by default) evaluates all bands
  in one call.
- **Caching.** `get_bandpass` and the file checksum are `lru_cache`d. Quadrature, refinement and nodes
  depend on the sampled parameters (dust, z, N_HI) and are recomputed every call.
- **Settings and provenance.** Each setting can be changed through an environment variable (§18.3) or
  through the command line (`--bandpass-integration`, `--bandpass-nodes`).
  - `bandpass_treatment(z)` records, per band: integrated/monochromatic, response, convention,
    assignment, file path and SHA-256.
  - `run_provenance.json` and `best_fit.json` record the settings.
- **Legacy reproduction** [M-hist]. Four variables reproduce the September integrator bit-for-bit
  (408 probe configurations; 090424 fluxes and lnL for 10 samples): `JETFIT_BANDPASS_REFINE=0`,
  `JETFIT_BANDPASS_INTERPOLATION=linear`, `JETFIT_BANDPASS_NODE_PLACEMENT=response` and
  `JETFIT_BANDPASS_ARF_EDGES=half`.

### 8.4 Accuracy and its limits

| Regime | Result | Source |
|---|---|---|
| Smooth production spectra (VegasAfterglow 2.0.8; 090424, 111228A, 050922C, 140506A; all bands), 16 nodes vs dense full resolution | **max 2.5×10⁻⁶** | [M-final], `e2e_validation.json` |
| Same, 4/6/8 nodes (090424, 111228A) | ≤ 3.4×10⁻⁶ | [M-final] |
| Smooth GS02 shapes and declared-sharp spectra, 10,852 cases | 0 above 0.1%; max 3.3×10⁻⁴ | [M-hist, 25 Sep] |
| **Undeclared kinked spectra**: 60 break positions × 4 spectra × 9 bands, real curves, 16 nodes | **204 of 1,920 above 0.1%; max 0.764% (UVW1)** | [M-hist, 25 Sep] |
| Declared `sharp = True` (only `jetfit/models/boosted.py`) | Evaluated at every node: exact to quadrature | [Code] |
| FireballModel (smooth GS02 spectrum; **not** declared sharp) at the e2e points | 16 nodes vs full resolution ≤ 1.8×10⁻⁷ | [M-final] |
| The reference integral itself (16→32 self-check) | ≤ 2.3×10⁻⁴ for T ≥ 10⁻⁴; 2.8×10⁻³ for T < 10⁻⁴ (**not certified**) | [M-hist] |
| Near-zero transmission in real data | All 331 included instrument-response rows have band T ≥ 0.068 (25 Sep, 090424 dust) | [M-hist] |
| 52 real event/band pairs (Sept data) | Uploaded integrator up to 2.04% (140506A UVW2); current ≤ 0.0013% | [M-hist] |

The 2.5×10⁻⁶ figure is **not** a universal guarantee. Nothing detects kinks automatically. An indicator
comparing cubic and linear interpolation was tried and rejected: it missed cases with 0.19% error.

**What a developer adding a spectral model must do:**

1. If the spectrum has hard breaks or discontinuous derivatives anywhere it could be evaluated, set the
   class attribute `sharp = True`. That routes it to full-resolution evaluation.
2. Otherwise, demonstrate smoothness with `test/core/test_adversarial_narrow_feature_undersampling.py`,
   or compare 16-node and full-resolution (`nodes = 0`) band values on the event's real bands
   (`scripts/production/e2e_validation.py` does this as `dense_ref`).
3. Ensure the spectrum is strictly positive at sample points. Non-positive flux raises, which makes the
   likelihood −∞.
4. Provide `spectral_flux_grid(times, nu)` only if it is exactly equivalent to paired `spectral_flux`.

---

## 9. Response curves: inventory and provenance

### 9.1 Response families

| Family | JetFit names / data labels | Files (`jetfit/resources/filters/`) | Source | Quantity and convention | Atmosphere | Kind | Checksums |
|---|---|---|---|---|---|---|---|
| Swift/UVOT | `uvot-v`, `uvot-b`, `uvot-u`, `uvw1`, `uvm2`, `uvw2` | `swift_uvot/swu{vv,bb,uu}_20041120v104.arf`, `swuw1_20041120v106.arf`, `swum2_20041120v105.arf`, `swuw2_20041120v105.arf` | HEASARC Swift/UVOTA CALDB, `CAL_QUAL=0` (index of 2026-09-13) | Effective area, cm², 10 Å bins; OGIP SPECRESP → **photon** | none (space) | instrument | `swift_uvot/README.md` |
| HST/WFC3 | `F775W` (`hst-wfc3-uvis2-f775w`), `F125W` (`hst-wfc3-ir-f125w`) | `hst_wfc3/HST_WFC3_UVIS2_F775W.xml`, `HST_WFC3_IR_F125W.xml` | SVO FPS, retrieved 2026-09-13 | Total-system throughput; `DetectorType = 1` → **photon**; pivots match SVO to 5×10⁻⁹ | none | instrument | `hst_wfc3/README.md` |
| SDSS 2.5 m | generic `u g r i z` → `sdss-*` | `sdss/sdss2010-{u,g,r,i,z}.ecsv` (+ `sdss2010noatm-*` as reference only) | Doi et al. 2010 Table 4, via speclite 1.0.0 (bytes unchanged) | QE × throughput → **photon** | **included** (1.3 airmass, the SDSS reference definition) | canonical | `sdss/SHA256SUMS` |
| Bessell (Johnson–Cousins) | generic `B V R Rc I Ic` → `bessell-*` | `bessell/bessell-{B,V,R,I}.ecsv`; `bessell-U.ecsv` (= UX) | Bessell 1990 Table 2, via speclite | λ-multiplied standard passband → **energy** | not in B, V, R, I; **included** in UX | canonical | `bessell/SHA256SUMS` |
| 2MASS | generic `J H K Ks` → `2mass-{j,h,ks}` | `twomass/twomass-{J,H,Ks}.ecsv` | Cohen et al. 2003 via kcorrect/speclite | **official RSR ÷ λ** → **photon** (§9.4) | included (PLEXUS model) | canonical | `twomass/SHA256SUMS` |

**Not available or not used:**

- **UVOT White** (`uvot-white`, slot `swuwh_20041120v104.arf`). The file is not bundled and no data
  use it. Label `W` in 080319B is a 97 GHz radio channel.
- **Upper-case `U`.** Bessell's only U passband is UX, which includes the atmosphere and is meant for
  U−B colours (Bessell §9). `bessell-u` is bundled but **not mapped** by the canonical policy; no current
  observation uses `U`.

**Provenance tracking.** `CANONICAL_RESPONSES.md` documents the canonical files. Each band's
`response_file` (path relative to the repository) and `response_file_sha256` go into run metadata
(`resolve_response(...).describe()`; `_file_sha256`).

### 9.2 Conventions and refusal to guess

- **`Bandpass.response_convention`** is one of `photon`, `energy`, `unknown`.
  - OGIP ARFs → photon, set by the loader. It requires the `WAVE_MIN`/`WAVE_MAX`/`SPECRESP` columns; it
    does not read `HDUCLAS2`.
  - SVO VOTables → from `DetectorType` (0 → energy, 1 → photon). With no tag the convention is
    `unknown`, and an explicit convention that contradicts the tag raises.
  - ECSV canonical files → the convention stated in `_CANONICAL_FILES`.
- **`unknown` is refused.** A band with an unknown convention loads but cannot be integrated.
  `MCMCModels` raises at construction rather than produce NaN likelihoods later.
- **SVO naming is confusing.** `DetectorType` 0 is called "energy counter" by SVO and Bessell & Murphy.
  Maíz Apellániz calls the same λ-multiplied curves "photon-counting … already multiplied by λ". The
  mathematics agrees; only the naming differs.

### 9.3 Generic labels, overrides and consistency checks

| Mechanism | Behaviour | Code |
|---|---|---|
| `generic_filter_policy` | `none` (default): generic labels stay monochromatic. `canonical`: map through `CANONICAL_GENERIC_MAP` | TOML key or `--generic-filter-policy`; env `JETFIT_GENERIC_FILTER_POLICY` |
| Case sensitivity | `u g r i z` → SDSS; `B V R Rc I Ic` → Bessell; `J H K Ks` → 2MASS. **`U` (upper case) is not mapped**; `u` is SDSS u | `CANONICAL_GENERIC_MAP` |
| Instrument overrides | `[filter_overrides]` table, e.g. `i = "hst-wfc3-uvis2-f775w"`; assignment `override` | `Parameters.filter_overrides` → `resolve_response(..., overrides=)` |
| Catalogue-frequency check | A label whose catalogue frequency is more than 1.25× from the response pivot is **not** integrated: radio `K` = 22 GHz and `W` = 97 GHz are caught. Production preflight reports it as an error | `LABEL_FREQUENCY_TOLERANCE = 1.25`, `RADIO_FREQUENCY_LIMIT_HZ = 1e13` |
| Radio | Always monochromatic (`radio_monochromatic`) | — |
| Several catalogue frequencies on one label | Preflight warning ("2 distinct catalogue frequencies share one response", e.g. 090424 r) | `jetfit/core/preflight.py` |

### 9.4 The 2MASS correction (24 December)

- **Published convention.** The official IPAC/Cohen RSRs (§6.4a tables 1–3) are **already multiplied by
  λ**, an energy-type tabulation.
- **What the bundled files are.** The speclite/kcorrect copies bundled here are **not those tables**.
  At the spot wavelengths:
  - bundled × λ ÷ official is constant to **0.07%** (J, 9 points) and **0.03%** (Ks, 6 points);
  - bundled ÷ official varies by 24% and 15%.
  
  So R_bundle ∝ S_published/λ, and the photon measure on the bundled file equals the energy measure on
  the official table:
  
  R_bundle dλ/λ ∝ S_published dλ/λ²
- **The correction.** My 23 Dec release labelled the bundled files `energy` because the official tables
  are λ-multiplied. That was the inference §15.5 retracts. On 24 Dec the convention became `photon`.
  - Pivots moved by about +0.3%: J 12320 → 12355 Å; H 16420 → 16458 Å; Ks 21567 → 21603 Å. Cohen's
    isophotal values are 12350/16620/21590.
  - Effect on e2e integrated lnL at fixed points: 111228A +66.8 (many J/H/K rows; total lnL ≈ −1.2×10⁵);
    140506A −0.14; 210905A +0.001 [M-final].
- **Limitations.**
  - **H was not spot-checked.** It is assumed to share the J/Ks provenance (same files, same source).
  - Full-table comparison is pending (E3).
  - Reproduce with `python scripts/production/compare_response_tables.py`. Supply
    `--twomass-j/-h/-ks FILE` for full tables.

### 9.5 Bessell: what the paper does and does not establish

**Bessell (1990) establishes:**

- Table 2 "normalized standard passbands" (nm, peak 1);
- construction from filter × 1P21 photomultiplier sensitivity;
- UX and BX include one airmass and are intended for U−B (Bessell §9).

**It does not state** photon vs energy counting, and gives no synthetic-photometry integral.

**The convention comes from later work:** Bessell & Murphy (2012) Eq. A9, Maíz Apellániz (2014) §2, and
SVO `DetectorType = 0`. Hence `energy`.

**Checks:**

- The 138-value Table 2 transcription was checked against the PDF.
- The bundled B, V, R, I and UX files equal it with max |Δ| = 0.0000 (`test_production_infrastructure`).
- UX equals SVO `Generic/Bessell.U` at 25 of 25 points [M-hist].

**Open item.** Whether the 1P21 "sensitivity" is per watt is not stated in the 1990 paper.

### 9.6 Atmosphere

Atmospheric transmission is **part of a ground-based response definition**, not a separate universal
attenuation.

- The SDSS reference system is defined at 1.3 airmass, so the bundled SDSS curves include it.
  - Check: airmass-1.3 ÷ no-atmosphere = T₁^1.3 to 0.14% at 3205–3480 Å and 0.04% at 5380–5430 Å.
  - The steep ozone edge below 3200 Å is limited by the grids. Doi Table 4 itself was not compared.
- Bessell B, V, R, I exclude it; UX includes it. 2MASS includes its atmospheric model.
- Satellite instruments (UVOT, HST) have none.
- JetFit never applies an additional atmospheric factor.
- Photometry calibrated to a given standard system should be modelled with that system's definition,
  atmosphere included.

### 9.7 Inventory and completeness

**Snapshot.** Every `jetfit/resources/grbs/<event>/<event>.csv` (18 directories, including
`080319B_nature_mix`), regenerated 27 Dec on the final code. The 2MASS convention column was stale and is
now `photon`; the counts are unchanged.

```bash
python scripts/production/filter_inventory.py --out reports/production/filter_inventory.csv
```

| Assignment under `canonical` | Event/label pairs | Included observation rows |
|---|---:|---:|
| Instrument response (UVOT, HST) | 50 | 331 |
| Canonical approximation (SDSS/Bessell/2MASS) | 110 | 2,485 |
| Radio, monochromatic by design | 7 | 13 |
| **Total** | **167** | **2,829** |

- **Coverage is not correctness.** Complete coverage does not mean every response reproduces the
  observing instrument. Instrument provenance for the generic-label rows is recorded nowhere in the
  repository, its history, or the CSVs [M-hist, 25 Sep]. Some partial hints exist: calibration catalogues
  in 111228A, literature sources in 080319B.
- **Where instrument curves matter most.** At high redshift, Ly-α or the Lyman limit fall inside
  generic bands:
  - 210905A (z = 6.32): `i` lies wholly blueward of Ly-α; Ly-α is inside `Ic` and `z`.
  - 220101A (z = 4.61): Ly-α inside `r`, `R`, `i`.
  - 250129A (z = 2.15): Ly-α inside `B`, `g`.
  - 050922C (z = 2.20): Ly-α inside `B`.
  
  There a canonical curve's blue edge decides how much absorbed flux is included. The real instrument
  (e.g. GROND, Gemini, NOT) can differ materially.
- **Data preparation (S2).** `scripts/sandbox/create_input.py` converts Vega to AB with constant offsets:
  U 0.79, B −0.09, V 0.02, R 0.21, I 0.45, J 0.91, H 1.39, K/Ks 1.85, and Breeveld's offsets for UVOT.
  - JetFit's integrated value is the AB-equivalent mean, so it matches **if** the CSVs were produced
    this way.
  - The script can also de-redden for Milky Way extinction at an effective wavelength. Combined with
    `ebv_milky_way`, that would count it twice.
  - The CSVs record neither step.
  - A constant offset is itself an approximation for non-Vega spectra: typically ≲ 0.02–0.05 mag
    [Inference].

---

## 10. VegasAfterglow time-grid defect

### 10.1 Discovery and mechanism

- **Why filter integration exposed it.** Band integration calls the afterglow model **once per band**,
  with only that band's times. The monochromatic path calls it once for all spectral rows. On 6 Oct the
  two paths disagreed at the earliest rows of each band by up to 31%, although both make the same physics
  request [M-hist, `IMPLEMENTATION_REPORT.md`].
- **What it is.** A defect in VegasAfterglow's model-time grid, not in filter integration. At identical
  physical parameters, observer time and frequency, the returned flux depended on **which other times
  were requested in the same call**.
- **Mechanism** [Code, 6 Oct / 28 Oct; confirmed by the upstream fix].
  - `PyModel::flux_density` → `compute_emission` → `solve_fwd_shock` builds a burst-frame time grid
    (`auto_grid` → `build_time_grid`, `src/core/grid-refinement.h`) from the minimum and maximum
    requested times.
  - Each angular cell's first grid time comes from an arrival-time estimate.
  - On the structured path with `axisymmetric=True`, a θ row is solved once and shared by every
    azimuth. Its start was set for the azimuth **nearest** the line of sight, `coord.phi(0)`, which
    needs the latest start.
  - Cells at other azimuths therefore had no grid node before the earliest requested time.
    `Observer::specific_flux_series` skips requested times earlier than a cell's first node, so those
    cells contributed **zero**. The flux was underestimated near the earliest time in the call.
  - Example: for a 090424 V-band call starting at 644 s, the first grid observer time exceeded 644 s in
    2,945 of 5,886 cells (up to 1,679 s).
- **Not a resolution or t_max effect.** Unchanged at higher (φ, θ, t) resolution and with a 100× later
  time added. It disappears when one earlier time is added: anchors at 10⁻² and 10⁻³ × t_min agree to
  2.4×10⁻⁴.
- **Original 090424 diagnostics** [M-hist; fork engine; 10 walkers].

| Quantity | Value |
|---|---|
| Per band, monochromatic `model(obs)`, walker 0 | UVOT u −41% at 0.0036 d (29/38 rows > 1%); X-ray −44% at 0.0029 d (232/503 > 1%); other UVOT 8–14% at first rows; r, i < 2.2×10⁻⁴ |
| As-is vs anchored, max \|ΔlnL\| | 151 (integration on), 148 (off); 424 of 607 rows > 1% |
| Integrated vs monochromatic, max \|ΔlnL\| | 6.6 as-is vs 1.0 anchored: grouping inflated the apparent integration effect ~6× |

**Conclusions of the October work, still true for fork-era runs:**

- the old-vs-new filter-integration regression (bit-identical) is unaffected;
- every VegasAfterglow-based fit's early-time accuracy, monochromatic or integrated, was affected;
- the size of any integration effect on 090424-type fits could not be stated.

### 10.2 Independent reproduction (team) and the upstream report

**27 Oct independent audit** (team; numbers from the audit document [Record]):

- **Fixture.** Saved 090424 Trotter walker 0 at 644 s, 5×10¹⁴ Hz: power-law jet, k_e = k_g = 2,
  θ_v = 0.0039 rad, density ∝ r^−1.39.
- **Results.**
  - Lyra runtime 36.82%; official 2.0.6 wheel 36.71%; first included `uvot-v` row 36.95%.
  - **2.0.7** improved one path but not all: isotropic custom density (`isotropic=True`) 0.0078%;
    the same density on the per-angle solver 36.81%; genuinely angular density 36.80%; off-axis top-hat
    with angular medium 45.83%.
  - The 2.0.7 wheel and an independent source build agreed bit-for-bit in all 25 cases.
- **Experimental global-start ablation.** In a throwaway build, one line made per-angle cells share
  the earliest start, reducing 36.80% to 0.0075%. It localised the fault for that fixture. It was
  **explicitly not a validated repair** and was never used in production.
- **The 25-case matrix** (`test_upstream_time_grid.py`) covers:
  - isotropic, per-angle and angular media;
  - power-law, top-hat and Gaussian jets;
  - Lorentz-factor indices 0.2–4;
  - viewing angles 0, θ_c and 2θ_c;
  - ISM and wind;
  - time resolutions 15–120;
  - frequencies 10¹⁰ and 10¹⁸ Hz;
  - epochs 100–10⁵ s.
  
  Each case compares six request groups against a 0.1%-time anchor.

**28 Oct upstream bug-report draft** (mine; `reports/ethan_history/2026-10_vegas_time_grid/`):

- the azimuthal mechanism on the structured path with `axisymmetric=True`;
- a standalone reproducer: top-hat jet, non-isotropic constant-density custom medium,
  θ_obs = 0.03; about −21% at the earliest time;
- reproduced on master `45f78985` and on a v2.0.1-based tree.

**19 Nov upstream packet** (team): an official-2.0.7 standalone reproducer (36.7975% at 644 s), the
ablation output, and a spheroid-wall impact test. Prepared "for Ethan's review", to be consolidated with
his report.

**What this evidence establishes.** It shows request-group *instability*. It does not establish which of
two fluxes is physically correct; the anchor is a diagnostic reference, not truth.

### 10.3 Exposure of historical fits (team survey, 17 November)

The 15 structured-jet (power-law jet / power-law CSM) saved best fits from
`scripts/build_powerlaw_radius_ranges.py` (a script in the team's Lyra checkout; not in this repository), fork engine. Change in the full calibrated likelihood when one
unused time at 0.01·t_min is added to each request (anchored − original) [Record]:

| GRB | ΔlnL | Spectral rows > 1% | Integrated-flux rows > 1% |
|---|---:|---:|---:|
| **111228A** | **−141.765** | 148/441 | 66/147 |
| **090424** | **−107.179** | 35/102 | 207/503 |
| **160131A** | **−48.815** | 27/263 | 59/272 |
| **050922C** | **−16.509** | 1/120 | 32/132 |
| **210905A** | **−12.356** | 8/34 | 14/41 |
| 221009A | +5.388 | 3/111 | 18/1542 |
| 220101A | −4.131 | 3/57 | 103/451 |
| 130612A | −0.966 | 9/30 | 5/19 |
| 050525A | +0.137 | 11/78 | 10/31 |
| 080319B | +0.117 | 0/176 | 0/2080 |
| 131030A | +0.049 | 0/91 | 0/285 |
| 080413B | −0.016 | 0/254 | 0/225 |
| 090618 | −0.006 | 0/396 | 0/627 |
| 140506A | −0.002 | 0/52 | 0/153 |
| 171010A | −0.001 | 0/24 | 0/68 |

- **Thresholds.** 7 of 15 have |ΔlnL| > 1, and 5 of 15 exceed 10. The 0.1% vs 1% anchors agree within
  0.323 in lnL, but individual rows differ by up to 5.56%.
- **Separate 090424 Trotter test** with 100 cold seed positions, full wrapper including bandpass
  integration: median **−113.083** (range −156.025 to −73.260). All 100 exceed 10. The first `uvot-v`
  point (644.4 s) shifts by a median 40.1%, and the 249 s X-ray point by 54.3%.
- **Status.** These are **saved parameters and seed positions, not refitted posteriors.** The meeting
  decision was a pinned native repair and refits of the exposed GRBs, **not** an ad hoc production anchor.

### 10.4 Upstream resolution and verification

- **Fix.** `faaba870` (Yihan Wang, 25 Nov 2026): "grid: start each shared theta row for its farthest
  azimuth so off-axis early-time flux is complete".
  - It sets `cos_phi = −1` for shared rows and fixes a banded-grid start offset.
  - It adds `tests/python/test_time_grid_coverage.py`.
  - Its message says the per-cell start "came in with a v2.0.0 performance optimization", and
    "Reported and diagnosed by Ethan Nipper and Jonathan Keohane".
  - Released in **v2.0.8** (tag `74a897dc`) the same day.
- **Attribution.** I discovered and first diagnosed the defect. The team's investigation reproduced it
  independently and measured its exposure. The repair is upstream's.
- **Engine used for all final validation.**
  - VegasAfterglow **2.0.8** PyPI wheel; Linux native SHA-256 `4bb8551a…127a` (cp313), `0358e6be…`
    (cp312). The package and native extension load from the same site-packages.
  - Recorded in every `run_provenance.json`.
  - Comparison builds from source: v2.0.1, v2.0.7, and the vendored fork. The fork reproduces the
    archived Lyra matrix to every printed digit, so Lyra's `0.0.0` binary behaves as the fork.

**Matrix on 2.0.8** [M-final, 23 Dec; `reports/vegas208_verification/results/matrix_comparison.txt`].
These are the team's 25 cases (fixtures and groups unchanged) plus 22 extended ones: per-angle variants,
far off-axis ISM/wind, spreading jets, 5 frequencies in one request, time resolution 5–60. Each request
uses a fresh `Model`, in reversed group order.

| Case group | Lyra (archived) | 2.0.7 | 2.0.8 radiative | 2.0.8 adiabatic |
|---|---:|---:|---:|---:|
| Per-angle saved density | 36.82% | 36.81% | 0.0059% | 0.0030% |
| Genuinely angular medium | 36.81% | 36.80% | 0.0041% | 0.0029% |
| Angular medium, off-axis top-hat | 45.50% | 45.83% | 0.0017% | 0.0048% |
| Per-angle, θ_v = θ_c / 2θ_c | — | 47.13% / 67.67% | 0.064% / 0.0015% | 0.067% / 0.0009% |
| All 25 original, max | 69.17% | 45.83% | **0.092%** (epoch 100 s) | 0.091% |
| Extended, max | — | 67.67% | **0.15%** (spreading jet) | 0.15% |

- Zero exceptions in 94 runs on 2.0.8.
- The adapted reproducer (`scripts/vegas208_verification/reproduce_vegas_time_grid.py --expected-version 2.0.8`)
  reports **PASS**: −0.0041%, −0.0059%, −0.0079%.
- The residual at time resolution 15 is time discretisation: it falls to ≤ 0.001% at resolution 60–120.

**JetFit level, 090424** [M-final]. Max |ΔF/F| against one full-array call, 102 spectral rows:

| Grouping | Result |
|---|---|
| One call per filter | 2.6×10⁻⁴ |
| Every row alone | 1.3×10⁻³ (converges with time resolution) |
| Bands in reverse order | 0 (2.0.8 rejects unsorted times) |

| Likelihood comparison (10 walkers) | Result |
|---|---|
| As-is vs anchored, max / median \|ΔlnL\| | 0.131 / 0.015 (fork: 151 / 104) |
| Rows with > 1% flux change | **0 of 607** (fork: 424) |

### 10.5 Residual: laterally spreading jets

- **Measurement.** Spreading jets keep a 0.12–0.15% request dependence on 2.0.8 that does **not**
  fall with time resolution: a top-hat at θ_v = θ_c/2 gives 0.150 / 0.150 / 0.151% at resolution
  15 / 30 / 60. It exceeds the 0.1% integration target but is two orders below the old defect.
- **Correction to an earlier statement.** The 23–24 Dec reports said production configurations do not
  enable spreading. That is true for this branch's own configurations and e2e set. **It is not true for
  the team's campaigns.**
  - `campaigns/sycamore_wave_v2_vegas208/` (Ansh, in base `0254add1`) has **16** `model.toml` files with
    `lateral_spreading = true` (spheroid-wall variants).
  - Its builder also sets `anchor_seconds = 0.01` on wall cases. On 2.0.8 that anchor changes lnL by
    ≤ 0.13 at the 090424 points, so it is harmless but unnecessary.
- **Consequence.** For those campaigns, expect request-grouping effects of order 0.1–0.2%. The spheroid
  wall geometry was not measured; the figure is from the top-hat/power-law spreading cases. If spreading
  is used for science, report it upstream with the spreading cases of the matrix.

---

## 11. Historical fork vs official VegasAfterglow spectrum

This is a **separate scientific issue** from the time-grid defect. The time-grid repair changes 090424
lnL by about 104. The spectral difference changes it by about 3,500.

### 11.1 Controlled comparison (23–24 December)

- **Engines.** Four, built on one machine (GCC 13.3, Release, pybind11 2.13.6):
  1. the vendored fork `external/VegasAfterglow`: an AnshVegas v2.0.1 fork, branch
     `codex/gs02-smoothing-v201`, commit `eb288506`, with uncommitted modifications at copy time (per
     `README_LOCAL.md`);
  2. official v2.0.1;
  3. official v2.0.7;
  4. official v2.0.8 (wheel).
- **Inputs.** Identical: power-law jet with 090424-like parameters, isotropic r^−k density,
  θ_v = 0.0039, z = 0.544, default radiation settings, resolutions (0.15, 0.5, 15).

| Item compared | Finding |
|---|---|
| Dynamics Γ(t), r(t); electron and spectral parameters ν_m, ν_c, ν_a, I_ν,max, N_e (`details()`) | **Identical** between fork and official 2.0.1 to all printed digits |
| Units and frames | Both return erg s⁻¹ cm⁻² Hz⁻¹ for observer t [s] and ν [Hz]; JetFit converts both identically |
| Parameter transformations | Same JetFit code (`jet_energy.resolve_e_iso52`, `resolve_gamma0_axis`) on both sides |
| Numerical settings | Same resolutions and tolerances |
| Adapter changes | `Medium(..., isotropic=True)` (grouping-stable on 2.0.8); `cmb_cooling` and `smooth_fast_to_slow_transition` absent from 2.0.8's `Radiation` |
| **Flux, fork ÷ official 2.0.1** | **0.46–0.51** at 10¹⁴–10¹⁸ Hz, all times 300 s–3×10⁵ s; 0.80 → 0.49 at 10¹⁰ Hz; very different below the self-absorption break at 1 GHz |
| Flux, official 2.0.1 ÷ 2.0.8 | 1.02–1.16, growing with time (upstream physics changes 2.0.2–2.0.8: wind start state, cooling-break 8π fix, energy-conserving start) |

**Direction.** **Official 2.0.8 is about twice as bright as the historical fork at the same
parameters.** Fork-era parameters are therefore about 2× too faint when evaluated on 2.0.8.

### 11.2 Where the prescriptions differ

Both codes compute I_ν = I_ν,max · 2^{f(log₂ν)} per cell.

- **Official** (`src/radiation/smooth-power-law-syn.cpp`, v2.0.1 line 71, v2.0.8 line 78):
  - f = `log2_norm_` + `log2_optical_thin(...)`, with **`log2_norm_ = 1/s`**.
  - At the peak break the softplus term is −1/s, so the smoothed curve passes **through I_ν,max at
    the break**.
  - Away from the breaks it lies 2^{1/s} (= 2 for s = 1) **above** the sharp broken power law normalised
    to I_ν,max.
- **Fork** (line 93; "translated from the AMPy / JetFit SpectralFluxModel.evaluate() path used for Dylan
  Dutton's thesis workflow"):
  - f = −log2_sum(term1, term2)/s₂₃, a Granot & Sari (2002)-type sum of segments with **no** norm term.
  - Asymptotes equal the sharp spectrum normalised to I_ν,max; the peak lies 2^{−1/s} below I_ν,max.
- **Two readings of I_ν,max.** Sari, Piran & Narayan's sharp-spectrum F_ν,max (fork/AMPy) versus the
  value the smoothed spectrum reaches (official). For s = 1 they differ by exactly 2 away from the breaks,
  which matches the measured 0.46–0.51.
- **Why a uniform factor would not reconcile them.** The fork also uses regime-dependent GS02 sharpness
  and a different self-absorption treatment. That produces departures from ½ near the breaks and in the
  self-absorbed radio, and the 2.0.1→2.0.8 dynamics changes are time-dependent. A uniform flux factor is
  largely absorbed by correlated shifts of E, n, ε_e and ε_B; the non-uniform parts are not.

**Status: no verdict.** Neither convention is asserted correct. The bounded comparison and four
questions for the developers are in
`reports/vegas208_verification/SPECTRAL_PRESCRIPTION_COMPARISON_FOR_UPSTREAM.md` (§16.2 lists them).
By instruction, VegasAfterglow's normalisation was **not modified**.

### 11.3 Likelihood consequence at saved positions (090424, 10 seeds)

[M-final, `VEGAS_2.0.8_VERIFICATION.md` §5]

| Configuration | Engine | lnL median [range] |
|---|---|---:|
| Historical baseline | fork | 11908.4 [11903.9, 11920.4] |
| Early-anchor diagnostic | fork | 11803.0 [11759.3, 11824.1] |
| Final | official 2.0.8 | 8338.7 [6123.6, 11407.6] |

- **Time-grid effect.** About **−104** (median; −81 to −151). The archived 100-seed survey gave −113.
- **Everything else that changed with the engine.** **−3,469** (median; −5,636 to −416).
  - 2.0.8 flux ÷ anchored fork − 1: median +0.81 to +0.89 in UVOT bands and +0.89 in X-ray, near 0 in
    r and i.
  - A standalone check with no JetFit code gives 2.0.7 = 2.0.8 ≈ 1.97 × fork in optical and X-ray.
- **Fork-era fits cannot be compared parameter by parameter with 2.0.8 fits.** Both must be refitted on
  one engine, with the intended spectrum agreed (S1).

### 11.4 Effective model identity

The "DylanSpectrum" classes (`PowerlawJetVegasDylanSpectrumModel` and siblings) were written for the
fork's AMPy/Dylan spectrum. On 2.0.8 they evaluate the **official** spectrum: uniform s = 1, smoothed-peak
normalisation. The name therefore describes a spectrum that is not being computed.

**How this is disclosed** (`jetfit/core/runtime.py::model_identity`):

- **Console** at start-up:

  ```
  MODEL: configured PowerlawJetVegasDylanSpectrumModel -> evaluates official VegasAfterglow 2.0.8
  synchrotron spectrum (uniform smoothing s=1, smoothed-peak normalisation); the Dylan/AMPy fork
  spectrum named by the class is NOT available in this engine
  MODEL WARNING: the configured class name does not describe the spectrum this engine evaluates
  ```
- **Preflight** warning.
- **Provenance:** `provenance.model_identity` = {`configured_model`, `module`, `uses_vegasafterglow`,
  `effective_spectrum`, `name_matches_spectrum: false`}.
- **Non-VEGAS models** are labelled "(JetFit analytic model; VegasAfterglow not used)".

**Team decision needed (S1).** Keep using these classes on 2.0.8, with the disclosure? Rename them? Or
restore the AMPy prescription, which would need upstream agreement or a maintained fork?

### 11.5 Unsupported radiation settings

| Option | Requested by | 2.0.8 | Measured effect when the fork applied it (standalone fork, power-law fixture; re-run 27 Dec) |
|---|---|---|---|
| `smooth_fast_to_slow_transition` | All "DylanSpectrum" models (default `True`) | **Not implemented**; dropped | z = 0.544: 10¹⁴ Hz 0.07%, 5×10¹⁴ 0.15%, 10¹⁶ 0.43%, **10¹⁸ 2.2%**. z = 4.6: up to 9.7% (10¹⁸). **z = 6.3: 0.45% (10¹⁴), 1.2% (5×10¹⁴), 3.9% (10¹⁶), 11.6% (10¹⁸).** All 0 after 10⁵ s. Max over 60 s–3×10⁶ s |
| `cmb_cooling` | Some configurations | **Not implemented**; dropped | ≤ 0.03% at z ≤ 6.3 |

- **Disclosure.** `jetfit/core/runtime.py`:
  - `engine_supports` inspects the binding signature;
  - `radiation_kwargs` drops unsupported options with a `VegasOptionWarning`;
  - the console prints `VEGAS OPTION NOT APPLIED: …`;
  - provenance records requested vs applied in `vegas_radiation_options`.
- **Do not generalise.** The 23 Dec verification quoted "< 0.3%" for the 090424 fixture's optical rows.
  The effect grows with frequency and redshift and is concentrated at early times. For high-z X-ray fits,
  ~10% matters.
- **Earlier adapter.** It used an exact version test (`not in ('2.0.7', '2.0.8')`). The branch now uses
  signature detection, so 2.0.9 cannot silently misbehave.

---

## 12. Event-specific work and results

### 12.1 GRB 250129A: configuration migration

- **Problem.** `jetfit/resources/grbs/250129A/parameters.toml` names parameters `E`, `rho0`, `X`, `dL`,
  which the current `FireballModel` rejects.
- **History** [Code/git].
  - The file was last edited at `f5b1b94b` (2025-06-23), for `FireballModel(E, p, eps_b, eps_e, z, dL,
    rho0, k, X)`.
  - FireballModel was later re-parameterised (`fe75dafa`, `9c5f8436`).
- **Physical meaning, unchanged.**
  - `E` = isotropic-equivalent energy in 10⁵² erg → `E52`.
  - `rho0` = number density in cm⁻³ at 10¹⁷ cm → `n017`.
  - `X` = hydrogen mass fraction → `hmf`.
  - `dL` = luminosity distance in 10²⁸ cm → `dL28`.
- **Diagnosis.** A **migration problem, not a missing capability.** The mapping is one-to-one with the
  same units.
- **Files.**
  - Original kept unchanged.
  - Migrated: `jetfit/resources/grbs/250129A/parameters_migrated_20261224.toml`, whose header documents
    this history.
- **Equivalence check** (`scripts/production/check_250129A_migration.py`). It `git archive`s `f5b1b94b`
  to a temporary directory and compares spectra over time [M-final]:
  - f_peak, ν_m and ν_c agree to ≤ 7×10⁻⁵;
  - **ν_a differs by up to 52% below 5×10¹⁰ Hz** near the ν_a ≈ ν_m crossing, from a later JetFit
    self-absorption change;
  - 250129A has **no radio rows**, so this does not affect the available observations.
- **E2E.** Production preflight passes; all variants are finite (§12.4).
- **Not done.** No fit of 250129A has been run. "Ready to fit" means the configuration loads and
  evaluates. It does not mean the priors were re-examined.

### 12.2 GRB 220101A: HST observations

- **Finding.** `220101A.csv` has each HST measurement twice.
  - `F775W` at 36.97 d (8.24×10⁻⁵ mJy) and `F125W` at 37.04 d (2.208×10⁻⁴ mJy) are present with
    `Include = 0`.
  - Exact duplicates labelled `i` and `J` (same time, value and uncertainties) have `Include = 1`.
  - So fits used HST photometry as generic i/J, which the canonical policy maps to SDSS i and 2MASS J.
- **Correction file** (`jetfit/resources/grbs/220101A/220101A_hst_corrected_20261224.csv`) changes
  exactly four rows:
  - HST rows: `Include` → 1, `CalGroup` → `i_offset`/`J_offset` (the groups those measurements had in
    the fits, so `parameters.toml` is unchanged);
  - the duplicates: `Include` → 0;
  - the 23 other `i`/`J` rows are untouched. Not every generic i/J row was reassigned.
- **Response assignment.** F775W → `hst-wfc3-uvis2-f775w`; F125W → `hst-wfc3-ir-f125w`; both
  instrument responses.
- **Impact** [M-final, prior point]. Model flux through HST is **+7.6%** (F775W vs SDSS i) and **+9.5%**
  (F125W vs 2MASS J). The lnL changes by < 10⁻⁴ there, because the prior point is far from the late data.
- **Open (S4).** Adopt the file? Optionally un-comment `F775W_offset` (σ 0.03) and `F125W_offset`
  (σ 0.04) to fit HST calibration offsets separately (`HST_CORRECTION_20261224.md`).

### 12.3 GRB 090424: reconciling integrated − monochromatic ΔlnL

Same seed file (`run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz`), walker 0
unless stated, VegasAfterglow 2.0.8 [M-final].

| Calculation | Bands integrated | Host treatment | Integrated − mono |
|---|---|---|---:|
| Earlier study (before canonical curves) | UVOT only | any | **+0.859** (10 walkers: median \|Δ\| 1.37, max 2.02) |
| 23–24 Dec report | UVOT + SDSS r, i | legacy: MW dims host on mono rows only | +13.145 |
| **Final** | UVOT + SDSS r, i | `intrinsic` / `observed` (consistent) | **+20.855 / +20.818** |

- **These are different calculations, not contradictory results.**
- **The +13.1 mixed two effects.** It combined the r and i integration (+20.0) with the legacy host
  inconsistency (−7.67 = 6683.727 − 6676.055 in monochromatic lnL).
  - Check: the old integrated value 6696.872 is reproduced exactly as `observed`-integrated
    (6676.055 + 20.818).
- **Range over 10 walkers** (current default): median +15.2, range −14.0 to +20.9.
- **Interpretation.** The final difference comes from integrating r and i through SDSS curves, which the
  earlier study left monochromatic. It is correct for these data only if they are SDSS-like AB
  photometry (S2).

### 12.4 End-to-end validation

Eight unique events; **nine configuration evaluations**, because 220101A runs with both observation files
[M-final; `reports/production/e2e_validation.json`, regenerated on the final code].

- **Points.** Fixed-parameter evaluations at a saved seed (090424: `initial_positions_long.npz[0,0]`;
  Sycamore 2.0.8 campaign seeds for 111228A, 050922C, 140506A) or the prior's initial guess (others).
  **Not best fits.**
- **Settings.** `--bandpass-integration verified`, `canonical`, 16 nodes; Inoue unless stated.
- **Columns.** ΔlnL(int) = integrated − monochromatic. ΔlnL(IGM) = Inoue − integrated without IGM.
  Ratios are per-band model flux at the middle epoch.

| Event | z | Model | Parameter source | ΔlnL(int) | ΔlnL(IGM) | Notable ratios | Preflight | Qualification |
|---|---|---|---|---:|---:|---|---|---|
| 090424 | 0.544 | VEGAS Dylan (official spectrum) | saved seed | +20.9 | +0.04 | r, i now integrated (SDSS) | pass | S1, S2, S3 |
| 111228A | 0.714 | VEGAS Dylan | campaign seed | +4603 | +138 | uvw2 mono/int 0.86 | pass | S1, S2; ≈450 optical rows |
| 050922C | 2.198 | VEGAS Dylan | campaign seed | −33.7 | −0.10 | Inoue 0.994 of B | pass | S1, S2 |
| 140506A | 0.889 | VEGAS Dylan | campaign seed | −151 | +2.8 | **uvw2 mono/int 0.055**; Inoue 0.946, Trotter 0.728 of uvw2 | pass | S1, S5 (24% of UVW2 from below source LL) |
| 220101A | 4.61 | FireballModel | prior guess | +0.02 | −0.06 | Inoue 0.36 of r, 0.62 of R (Trotter 0.50, 0.68) | pass | S2, S4 |
| 220101A (HST file) | 4.61 | FireballModel | prior guess | +0.02 | −0.06 | F775W/F125W through WFC3 | pass | S4 |
| 210905A | 6.318 | FireballModel | prior guess | +0.16 | −1.31 | Inoue 0.04 of i, 0.06 of Ic, 0.45 of z; NIR via 2MASS | pass | S2; generic bands across Ly-α |
| 250129A | 2.151 | FireballModel (migrated) | prior guess | +0.48 | −0.01 | at E(B−V) = 0.5: mono/int 0.022 uvot-u, 0.57 R, 1.59 I; Inoue 0.886 of uvot-u | pass | not yet fitted |
| 160131A | 0.97 | FireballModel | prior guess | +227 | −1.3 | g mono/int 0.88 | pass | S5 (12% of UVW1) |

- **Finiteness.** All dust and hydrogen toggles gave finite likelihoods: none, Inoue, Trotter, host DLA,
  and no-dust.
- **Integration accuracy.** 16 nodes vs full resolution: ≤ 2.5×10⁻⁶ (VEGAS) and ≤ 1.8×10⁻⁷
  (FireballModel).
- **Inoue vs Trotter differences** are model differences, not integration error.

### 12.5 Physics examples

All are fixed-parameter illustrations, not fit results.

- **Red-wing dominance (140506A UVW2).** Strong source-frame UV dust suppresses the main band, so the
  integrated UVW2 flux is dominated by the filter's red wing. The monochromatic value at the catalogue
  frequency is only **0.055×** the integrated value. A single-wavelength model is wrong by a factor
  of ~18.
- **Ly-α inside r (220101A, z = 4.61).** Observed Ly-α at 6820 Å falls inside SDSS r. Inoue transmits
  36% of r and 62% of R; Trotter transmits 50% and 68%. The partial-band absorption comes out of the
  integral; a scalar would get it wrong.
- **Suppressed i (210905A, z = 6.32).** SDSS i lies wholly blueward of observed Ly-α (8896 Å). Inoue
  transmits 4% of i and 6% of Ic.
- **Inoue vs Trotter.** They differ by tens of percent in forest-dominated bands (140506A UVW2: 0.946 vs
  0.728). That reflects different absorption models: mean IGM with line structure, versus total
  absorption below the source limit plus a central forest relation.
- **Additional canonical bands matter.** Integrating 090424's r and i changes lnL by +20 at the seed.
  Selective mode would leave them monochromatic (§8.2).

---

## 13. Production infrastructure and integration with team work

### 13.1 Integration with Jonathan's and Ansh's work

| Item | What was done | Where |
|---|---|---|
| Jonathan's 7 Oct commits (`1ee3c215`, `534fa384`) | Merged unchanged: integrate-all default; energy-measure refinement (`refine_photon_cells(..., response_convention=)`); "continuous mean-curve approximation" wording; `scripts/benchmark_ethan_filter.py`, `diagnose_bandpass_vs_grid.py`, `diagnose_vegas_time_grid.py`. My selective-default tests were aligned with his default (`c7ca1ad6`) | `jetfit/core/bandpass.py`, `jetfit/mcmc/mcmc.py`, `test/core/test_bandpass*.py` |
| Ansh's 2.0.8 adapter and medium models | Merged by `45031d2d` (conflict-free). `Medium(rho, isotropic=True)` for radial power-law media; the spheroid-wall models declare `isotropic=False`. Both paths are grouping-stable on 2.0.8 (§10.4). I did not author the medium or wall infrastructure. Its relevance here: the solver path it selects was part of the time-grid investigation, and its campaigns use spreading (§10.5) | `jetfit/models/powerlawVegas.py`, `structuredSpheroidShellVegasDylanSpectrum.py`, `campaigns/*` |
| Branch management | Built on the team's 2.0.8 line, which was the active line; Jonathan's branch merged in. No team branch was modified. Not pushed (no credentials) | §2.1 |
| Compatibility | `jetfit/core/runtime.py` detects supported `Radiation` keywords from the binding signature instead of exact version strings | §11.5 |

### 13.2 Feature map

| Feature | Behaviour | Code |
|---|---|---|
| Production preflight | `--production` runs `run_preflight(models, params, mode="production", reference_theta=…)`. Errors raise `PreflightError` before sampling | `jetfit/core/preflight.py::run_preflight`, called from `jetfit/run.py` |
| Missing-response safeguard | **Errors:** integration disabled; generic labels left monochromatic under policy `none`; unknown response convention; an optical band with no response; catalogue frequency inconsistent with the response; no `z` or z outside [0, 20); host H I without `nhi_host`; deprecated per-filter Trotter parameters; non-finite model at the reference point | same |
| Intentional vs omitted absorption | IGM `none` set explicitly (origin `config`) → **warning**. Unset (origin `legacy_default_off`) with bands reaching blueward of observed Ly-α → **production error** | same; origins recorded in preflight `settings` |
| Canonical vs instrument response | Each band's `response_assignment` (`instrument` / `canonical_approximation` / `override`) and a `PREFLIGHT WARNING … canonical …` line | `resolve_response(...).describe()`; `MCMCModels.bandpass_treatment` |
| Host-flux convention | `intrinsic` (default) / `observed`; origin recorded; warning when defaulted | `MCMCModels.__init__`, `model_extinction`; env `JETFIT_HOST_FLUX_CONVENTION` |
| Effective spectrum identity | Console `MODEL:` and `MODEL WARNING`; preflight warning; `provenance.model_identity` | `jetfit/core/runtime.py::model_identity`; `jetfit/run.py` |
| Unsupported VegasAfterglow options | `VEGAS OPTION NOT APPLIED: …`; `VegasOptionWarning`; `vegas_radiation_options` (requested vs effective) | `runtime.radiation_kwargs`, `unsupported_options` |
| Run provenance | `run_provenance.json`, written before sampling, and copied into `best_fit.json`. Contents: JetFit commit, branch and dirty state; VegasAfterglow version, package and native paths, SHA-256 and same-directory check; Python and package versions; model identity; preflight settings, bands, warnings, errors; `run_class` | `runtime.provenance`, `vegas_runtime`, `jetfit_source`, `environment`; `jetfit/run.py` |
| Response checksums | Per band: `response_file` (repository-relative) and `response_file_sha256` | `bandpass._file_sha256`, `_relative_resource_path` |
| Dependency pinning | `requirements-production.txt` (VegasAfterglow 2.0.8, numpy 2.5.5, scipy 1.18.1, astropy 8.0.3, emcee 3.1.6, ptemcee 1.0.0, h5py 3.16.0, pandas 3.1.2, matplotlib 3.11.2, dust_extinction 1.7, synphot 1.9.0, numba 0.68.1, corner 2.3.0, arviz 0.23.4, toml 0.10.2, typing_extensions 4.16.0, tomli 2.5.0, pytest 9.2.0) | repository root |
| MCMC output preservation | Before writing, copies these to `previous_runs/<UTC>/` with `PRESERVED.json` (reason: resume or new run): `<event>_chain.h5`, `chain.npz`, `pt_resume_state.npz`, `best_fit.json`, `run_provenance.json`, `initial_positions.npz`. Prints `Preserved earlier outputs in …`. Never deletes | `jetfit/run.py::PRESERVED_OUTPUTS`, `preserve_previous_outputs` |
| Resume behaviour | **emcee:** a fresh run resets the HDF5. `--resume` continues but calls `sampler.reset()` after burn-in, so the new HDF5 holds **only the new production segment**; earlier segments survive only in `previous_runs/`. **Parallel tempering:** `--resume` appends (verified 4 + 2 = 6 steps); a fresh run overwrites, but the old files are archived | `jetfit/mcmc/mcmc.py::MCMC.run`, `PTSampler.save_resume_state`, `load_resume_state` |
| Offline plotting | Plot labels use synphot's standard filters when cached, otherwise bundled pivots with a warning; importing never needs the network. Each plot runs in `attempt()` → `PLOT SKIPPED -- …`; the whole plotting step is wrapped → `PLOTTING FAILED (fit outputs are complete and saved)` | `scripts/plot/visualize.py::_standard_pivots`; `jetfit/run.py::plot_results` |
| Known plot limitation | The FireballModel corner plot fails with `KeyError 'theta_c'` in `derive_jet_energy_posterior`. This predates the branch; it is now isolated | `scripts/generate_postfit_products.py::derive_jet_energy_posterior` |
| Cross-platform verification | `scripts/production/verify_production.py`: VegasAfterglow identity, the time-grid reproducer (`--tolerance-percent 0.1`), 14 unittest files, 14 standalone scripts. Prints `N of 30 checks passed` | repository |
| Performance | Engine-grid band evaluation (`spectral_flux_grid`; `JETFIT_BANDPASS_ENGINE_GRID=1` default); optional one-call batch (`JETFIT_BANDPASS_BATCH=1`); selective mode opt-in | `jetfit/mcmc/mcmc.py` |

### 13.3 What the console shows for a production run

From the 090424 smoke run, abridged:

```
  source_extinction_model: trotter2011 (config)
  hydrogen_absorption: IGM=inoue2014 (command_line_override), host_HI=none (legacy_default_off)
MODEL: configured PowerlawJetVegasDylanSpectrumModel -> evaluates official VegasAfterglow 2.0.8 ...
MODEL WARNING: the configured class name does not describe the spectrum this engine evaluates ...
PREFLIGHT WARNING: band 'i' uses canonical sdss-i (standard-system approximation, not the observing instrument)
PREFLIGHT WARNING: band 'r': 2 distinct catalogue frequencies share one response
PREFLIGHT WARNING: host terms ['i_host', 'r_host']: host_flux_convention not set; using 'intrinsic' ...
VEGAS OPTION NOT APPLIED: smooth_fast_to_slow_transition=[True] requested; ...
```

---

## 14. Validation and testing report

**For readers who skip the implementation.** Every row below names what was compared, against what,
with what result, over what domain, and what it does not show.

### 14.1 (A) Scientific-reference validation

| Model / component | Reference | Test method | Numerical result | Domain tested | Limitations |
|---|---|---|---|---|---|
| Trotter dust law (evaluator) | Trotter Eqs. 3.10–3.12, 3.25–3.29; Figs. 3.5, 3.6 | 79 unit tests; analytic checkpoints of Fig. 3.5; visual figure comparison; independent Horner CCM | Checkpoints exact; CCM agrees to 2.1×10⁻¹⁵ except the published x = 1.1 jump (0.046% in a(x)) | 0 < x ≤ 10.97 µm⁻¹, A_V 0–3, scalar to N-D | Coefficients are the thesis's; FM papers not re-derived |
| Trotter dust law vs independent implementation | Jonathan's thesis-checked evaluator (`e08431a9`) | Pointwise comparison (re-run 27 Dec) | **5.6×10⁻¹⁵** in A_λ (originally 4.3×10⁻¹⁵) | 0.3 < x < 10.97; 60 random parameter sets; splices included | Both implementations read the same thesis |
| C2 prior constants (team code) | Trotter Tables 3.2–3.5, Eqs. 3.32/3.34/3.36 | Constant-by-constant check | Exact to the 5 significant figures given | — | Not my code; conditional peak approximation is a team choice |
| Inoue (2014) IGM | Inoue Eqs. 21–22, 25–29, Table 2 | Independent reference with re-fetched coefficients | max \|ΔT/T\| ≤ 1.6×10⁻⁴ (4-figure coefficient floor); mutation-sensitive | z = 0, 1, 2, 4, 5.913, 6; 200,000 points, 200 Å to beyond the Lyman limit | Madau (1995) and Møller & Jakobsen not compared |
| Trotter IGM, continuous | Eq. 3.41, Table 3.6; Fig. 3.24 | Pointwise vs `calculate_igm_transmission`; dense band integrals; Fig. 3.24 read-off | ΔT = 0; bands ≤ 6.9×10⁻⁷; Fig. 3.24 within 0.004/0.011 dex at 2 points | z_abs 0–7; F775W at z = 5.29, 6.3, 7 | Fig. 3.24 has no data table; calibration z_abs ≈ 2–6.3 |
| Trotter host DLA + Lyman limit | Eq. 3.39; §3.4.1 | Independent re-typed formula | 10⁻⁹–10⁻¹³ (after matching 911.8 Å vs Trotter's 911.767 Å frequency form) | N_HI up to 10²² cm⁻² | Totani (2006) not re-derived |
| Dust × H I combination | Product of transmissions | Joint tests; ordering test | Exact product; averaging factors separately would be 3.3% off | Synthetic bands | — |
| Response conventions | Bessell & Murphy 2012; Maíz Apellániz 2014; SVO `DetectorType`; photon-counting algebra | Energy measure on λR ≡ photon measure on R; each alternative > 1% off | Agreement 2.2×10⁻¹⁶ (weights); measure mutations caught | All bundled curves | — |
| Bessell curves | Bessell 1990 Table 2 (PDF) | Value-by-value | Bundled = transcription, max \|Δ\| = 0.0000; UX = SVO Generic/Bessell.U at 25/25 | U(X), B, V, R, I | Photon vs energy not stated in the 1990 paper (later sources) |
| 2MASS curves | IPAC §6.4a tables | Spot values | bundled × λ / official constant to 0.07% (J), 0.03% (Ks) | 9 J, 6 Ks wavelengths | H not checked; full tables pending (E3) |
| SDSS curves | Doi 2010 (airmass convention) | airmass-1.3 / no-atmosphere vs T₁^1.3 | 0.14% (u, 3205–3480 Å), 0.04% (r) | 7 wavelengths | Doi Table 4 itself not compared (E3) |
| HST curves | SVO `WavelengthPivot` | Pivot comparison | 5×10⁻⁹ | F775W, F125W | — |
| Photon-counting mean vs Trotter Eq. 3.47 | Trotter §3.5.2 | Algebra; measured difference | equal for λR curves; −7.9% to +5.8% for R curves with dust | Real UV pairs | Which curves Trotter used is unknown |
| Lamb & Reichart (2000) top-hat | astro-ph/0002034 (Δν = 0.2ν) | Kernel reproduction; qualitative figure | 5/5 tests; real filters within a few % of the top hat at z = 1 | z = 1–20 | **Not a reproduction**: substitute SED and IGM |

### 14.2 (B) Numerical accuracy and convergence

| Experiment | Spectral / model assumptions | Reference calculation | Maximum error | Typical error | Interpretation |
|---|---|---|---|---|---|
| Production smooth spectra, 16 nodes | VegasAfterglow 2.0.8, real bands of 4 events | Full-resolution (every tabulated node, refined) | 2.5×10⁻⁶ | ≤ 10⁻⁶ | Excellent for these spectra |
| FireballModel, 16 nodes | Smooth GS02 analytic, 5 events | Full resolution | 1.8×10⁻⁷ | ≤ 10⁻⁹ | Excellent at these points |
| Node count 4/6/8 | 090424, 111228A | Full resolution | 3.4×10⁻⁶ | — | Robust to node count |
| Smooth GS02 + declared sharp, 10,852 cases | Synthetic | Independent dense Simpson reference | 3.3×10⁻⁴ | — | 0 cases above 0.1% |
| **Undeclared kinks**, 1,920 cases | Hard-kinked turnover, 60 break positions × 4 × 9 bands | Dense reference | **0.764%** (UVW1) | 204 cases > 0.1% | Must declare `sharp = True` |
| Declared sharp | `boosted` | Full resolution by construction | 0 (quadrature only) | — | Routing works |
| Faint response tails | UVOT B/V wings to 1900/2220 Å; 090424 V tail 6×10⁻⁴ | Tail removed | 2.3×10⁻⁴ in band flux | — | Tails included by design |
| Near-zero transmission | Reference self-check 16→32 | Itself | 2.8×10⁻³ for T < 10⁻⁴ | 2.3×10⁻⁴ for T ≥ 10⁻⁴ | Below T = 10⁻⁴ **not certified**; real data T ≥ 0.068 |
| Integrator before vs after (52 real pairs, Sept data) | Power law, 090424 dust, ± Inoue | Dense reference | old 2.04%; new 0.0013% | — | Old integrator superseded |
| Without refinement | Steps inside 10 Å cells | Dense reference | 16% (T ≥ 10⁻²), 64% overall | — | Why refinement is on |
| Response vs transmitted nodes | UVW2 behind a host Lyman limit, z ~ 3.5 | Dense | 2.9% vs < 10⁻³ | — | Why transmitted nodes are used |
| Monochromatic vs integrated (not an error) | Real data | — | Factor 18 (140506A UVW2) | — | Physics, not numerics |

### 14.3 (C) Event-level impact

See §12.4 for the full table. Fixed-parameter evaluations at seeds or prior guesses, not optimised
posteriors.

- All 9 configurations pass the production preflight.
- All attenuation variants are finite.
- The largest integration effects are 111228A (+4603) and 160131A (+227), large data sets at their seeds,
  and 140506A (−151; UVW2 red wing).

### 14.4 (D) VegasAfterglow verification

| Measurement | Fork / Lyra (historical) | 2.0.7 | 2.0.8 (final) |
|---|---|---|---|
| Standalone 25-case max request-group drift | 69.17% | 45.83% | **0.092%** |
| Extended 22 cases max | — | 67.67% | 0.15% (spreading) |
| Per-angle / angular / off-axis top-hat | 36.82 / 36.81 / 45.50% | 36.81 / 36.80 / 45.83% | 0.0059 / 0.0041 / 0.0017% |
| Reproducer | — | 36.80%, 36.81% | PASS (−0.0041%, −0.0059%, −0.0079%) |
| 090424 JetFit as-is vs anchored, max \|ΔlnL\| | 151 | — | 0.131 |
| 090424 rows > 1% flux change | 424/607 | — | 0/607 |
| Per-filter grouping vs one call | — | — | 2.6×10⁻⁴ |

Solver paths covered: isotropic radial, per-angle (`isotropic=False`) radial, angular media, built-in ISM
and wind, spreading. Jets: power-law, top-hat, Gaussian. On- and off-axis. Radiative and adiabatic.

### 14.5 (E) Workflow smoke tests

All on Linux; these show **workflow operation, not convergence**.

| Run | Configuration | Result |
|---|---|---|
| 090424, emcee, 68 walkers, 3 iterations + 2 burn | `run_configs/bandpass_integration/090424_trotter/{obs.csv,model.toml}`, seeds `run_configs/production_smoke/090424_seed_68walkers.npz`, `mcmc_smoke_ensemble.toml`, `--production`, canonical, Inoue (Python 3.13) | Completed. Console showed model identity and option disclosure. Outputs: `090424_chain.h5`, `best_fit.json`, `run_provenance.json`, corner/trace/light-curve/spectrum plots. All plots produced after the arviz pin (one `trace_burn` plot had failed on arviz 1.x before the pin; isolated as `PLOT SKIPPED`) |
| 090424 rerun and `--resume` | same | Earlier outputs archived in `previous_runs/<UTC>/`; the archived HDF5 differs from the new one |
| 220101A (z = 4.61), parallel tempering 3 temperatures × 40 walkers, and emcee | `jetfit/resources/grbs/220101A/{220101A.csv,parameters.toml}`, `run_configs/production_smoke/mcmc_smoke_pt.toml` / `mcmc_smoke_ensemble.toml`, `--production`, canonical, Inoue; Python 3.12 (clean install) and 3.13 | Completed. Checkpoint and `--resume` OK (chain 4 + 2 = 6 steps). `chain.npz`, `pt_resume_state.npz`, `previous_runs/` produced. FireballModel corner plot skipped (known `theta_c` issue); other plots produced |

### 14.6 (F) Performance

- **Final** (24 Dec): one core of a 2-core Linux x86-64 cloud machine, CPython 3.13.18,
  VegasAfterglow 2.0.8, numpy 2.5.5. Time per model evaluation at the e2e seed, 16 nodes, engine grid on
  [M-final].

| Event | Monochromatic | Integrate-all | Selective | Dense (every node) |
|---|---:|---:|---:|---:|
| 090424 (607 rows) | 0.13 s | 0.45 s | 0.35 s | 5.6 s |
| 111228A | 1.1 s | 5.6 s | 2.8 s | — |
| FireballModel events | ≤ 0.03 s | ≤ 0.03 s | — | — |

- **Earlier, not directly comparable** (Jonathan's machine, fork engine, September integrator;
  `reports/2026_09_10_trotter_extinction_review/090424_bandpass_timing.json`): 090424 0.16 s
  monochromatic, 0.82 s at 16 nodes, 9.3 s full curve.
- **Component timings** (25 Sep, synthetic GS02). The September accuracy changes cost about 2–3× per band
  (uvw1: 3.8 vs 1.7 ms), mostly refinement.
- **Gains.** No controlled before/after timing of the 23 Dec engine-grid change exists. Its results are
  identical by construction.

### 14.7 (G) Regression status

Re-run on **27 December** on the final code; the same numbers as 24 Dec.

| Suite | Python 3.12.3 (clean install) | Python 3.13.18 |
|---|---|---|
| `python scripts/production/verify_production.py` | **30 of 30** | **30 of 30** |
| `RUN_TESTS.sh` (27 standalone/unittest files) | — | 27/27 files (24 Dec) |
| `pytest test/` (14 standalone scripts ignored, as they run under the two lines above) | 290 passed, **3 failed, 4 errors**, 2 skipped | 291 passed, **3 failed, 4 errors**, 1 skipped |

**The full pytest suite is not clean.** All seven items below fail identically on the team base
`jonathan-mac-version` @ `534fa384`. They are not production regressions; none touches the fitting path
used here.

| Item | Kind | Cause |
|---|---|---|
| `test/core/test_values.py::TestSpectralFlux::test_from_csv` | failure | Fixture CSV lacks the now-required `Filter` column (`OSError`) |
| `test/models/test_basemodels.py::TestCharacteristicModels::test_vdh_wind` | failure | Characteristic-model numerics: 0.953 vs 1 ± 0.01 |
| `test/test_models.py::TestSpectralFunctions::test_absorption_frequency_amc` | failure | 0.870 vs 1 ± 0.01 |
| `test/mcmc/test_priors.py` | collection error | Imports a removed `PowerLawPrior` |
| `test/models/test_original_jetfit.py` | collection error | Imports a removed `jetfit.core.defns` |
| `test/models/test_jetsimpy.py` | collection error | Optional package `jetsimpy` not installed |
| `test/models/test_spectral_flux.py` | collection error | Optional package `scienceplots` not installed |

**Skipped:**

- `test_basemodels.py:21`: "for visual inspection only".
- On 3.12 only, `test_production_infrastructure.py:75`: "speclite not installed", the optional byte
  comparison with the speclite package.

**Unavailable reference data:** `test_bessell_table2_primary_source` reports 5 checks UNAVAILABLE. It
looks for SVO XML files; the bundled curves are checked against Table 2 elsewhere. Unavailable checks are
not counted as passes.

**Running production-critical tests without optional plotting packages:**

- `verify_production.py` imports no plotting code.
- For pytest, add `--ignore=test/models/test_jetsimpy.py --ignore=test/models/test_spectral_flux.py`.

**History.** The September and October audits ran under Python 3.11 with numba and h5py stubbed, and
without network. Their "pre-existing failure" lists included environment errors (LaTeX, jetsimpy,
synphot network) that no longer apply. The final measurements use the real pinned environment.

### 14.8 (H) Reproduction index

| Result | Command / script | Output artifact | Configuration / version | External requirement |
|---|---|---|---|---|
| Installation check | `python scripts/production/verify_production.py` | console | pinned requirements | — |
| Extinction 79 tests | `python -m pytest test/core/test_extinction_full_original.py` | console | — | — |
| Extinction vs independent evaluator | `python reports/ethan_history/2026-09-11_trotter_extinction/independent_evaluator_comparison_20261227.py` | console | git object `e08431a9` | — |
| Figs. 3.5/3.6 | `PYTHONPATH=. python -P reports/ethan_history/2026-09-11_trotter_extinction/validate_extinction.py --out-dir <dir>` | PNGs + `validation_report.txt` (archived PNGs in the same folder) | — | matplotlib |
| Inoue/Trotter independent reference | `reports/ethan_history/2026-09-22_hydrogen_audit/scripts/numerical_comparison.py` | logs | written against the 22 Sep API; may need path edits | — |
| Hydrogen regression | `python -m unittest test.core.test_hydrogen_absorption_audit test.core.test_hydrogen_bandpass_regression` (also in `verify_production.py`) | console | — | — |
| Convergence (25 Sep) | `scripts/audit_bandpass_convergence.py`; `scripts/forensic_2026_09_25/restored_kinked_sweep.py` | `reports/ethan_history/2026-09-25_…/` (the numbers) | Sept tree | — |
| E2E validation | `PYTHONPATH=. python -P scripts/production/e2e_validation.py --out reports/production/e2e_validation.json` | `reports/production/e2e_validation.json` | final code, 2.0.8 | — |
| S5 Lyman-limit share | `PYTHONPATH=. python -P reports/production/lyman_limit_share_20261227.py` | console | final code | — |
| Filter inventory | `python scripts/production/filter_inventory.py --out reports/production/filter_inventory.csv` | CSV | final code | — |
| Response tables | `python scripts/production/compare_response_tables.py [--twomass-j/-h/-ks F] [--doi-table4 F]` | console ("RESULT: consistent") | — | Full IPAC / Doi tables (E3) |
| 250129A migration | `python scripts/production/check_250129A_migration.py` | console | git object `f5b1b94b` | — |
| VegasAfterglow matrix | `python scripts/vegas208_verification/test_upstream_time_grid.py [--extended]` | `reports/vegas208_verification/results/m208_*.json`, `matrix_comparison.txt` | 2.0.8; comparison builds need source checkouts | — |
| Reproducer | `python scripts/vegas208_verification/reproduce_vegas_time_grid.py --expected-version 2.0.8` | `results/repro208.json` | 2.0.8 | — |
| 090424 grouping invariance | `scripts/vegas208_verification/grouping_invariance.py` | `results/grouping_090424_v208.json` | 2.0.8 | — |
| Engine decomposition | `scripts/vegas208_verification/engine_decomposition_090424.py` | `results/decomp_*.npz`, `lnl_090424_v208.txt` | fork build + 2.0.8 | fork build (`external/VegasAfterglow`) |
| Four-engine spectra | `PYTHONPATH=<engine> python -P reports/vegas208_verification/results/spec_compare.py`; `dyn_compare.py` | `results/spec_*.npy` | four builds | source checkouts of v2.0.1, v2.0.7 |
| Option effects | `PYTHONPATH=<fork build> python -P reports/vegas208_verification/results/opt_effects.py` | console | fork build | — |
| 15-fit exposure on 2.0.8 | `scripts/vegas208_verification/archive_audit/audit_ansh_selected_fits.py` | — | — | **Lyra fits (E2)** |

---

## 15. Findings that were corrected or qualified

Use this section to avoid re-adopting a superseded finding from an older report.

| # | Earlier statement (where) | Current authoritative interpretation |
|---|---|---|
| 15.1 | "Finding H-1: the whole-filter Trotter scalar is a confirmed bug" (22 Sep audit and H-1 addendum; the same claim sat in code comments) | **Overstated.** Trotter §3.4.2 defines z_f from the forest part; it does not say the deficit applies only there. The whole-filter and forest-only forms are competing readings, each implemented correctly (10⁻⁶). The 91.9% figure measures the difference between readings, not an error. Production now uses **neither**: a continuous relation inside the integral (§6.4). |
| 15.2 | "0 of 10,852 cases exceed 0.1%" as the new default's accuracy (Sept audit report) | **Conditional.** True for smooth spectra and declared-sharp spectra only. The harness had marked every kinked spectrum `sharp`. Undeclared kinks: 204 of 1,920 above 0.1%, max 0.764%. Likewise, the final 2.5×10⁻⁶ applies to the spectra tested, not universally. |
| 15.3 | "Production integration agrees to ≤ 3.3×10⁻⁴" and similar global statements | Valid only with T ≥ 10⁻⁴. Below that the reference itself is not certified (2.8×10⁻³). |
| 15.4 | Fig. 3.24 "reproduced"; "matching features confirmed" (22 Sep) | **Limited.** Two values read by eye from the page agree within 0.004 and 0.011 dex. The other "features" checked two formulas for the Lyman-limit frequency, not the figure. The computed values used production code. Visual agreement at two points only. |
| 15.5 | The bundled 2MASS files carry the official tables' λ-multiplied convention → `energy` (23 Dec release) | **Wrong inference, corrected 24 Dec.** The official IPAC tables are λ-multiplied, but the bundled speclite files equal official ÷ λ. They are integrated with the **photon** measure. A file's convention must be established from the file, not from its original publication. |
| 15.6 | Host term: "pre-existing, latent, no effect today" (6 Oct audit) | Became **live** once canonical r and i were integrated for 090424. The unset-key behaviour dimmed the host by the Milky Way on monochromatic rows only. Now consistent under both conventions; `intrinsic` is the documented historical default (§7.5). |
| 15.7 | 090424 integrated − monochromatic ΔlnL "≈ 1.4–2.0" (23 Dec) and "+13.1" (23–24 Dec) | Three different calculations (§12.3): UVOT-only +0.86 (median \|Δ\| 1.37 over 10 walkers); UVOT + r, i with inconsistent host +13.1; UVOT + r, i, consistent host **+20.9**. The October "6.6 vs 1.0" was inflated by the time-grid defect. |
| 15.8 | Time-grid and engine changes discussed together | **Two separate issues.** The time-grid defect (≈104 lnL for 090424; fixed upstream) is distinct from the fork-vs-official spectral normalisation (≈3,470 lnL; unresolved convention, S1). Fixing the grid does not reconcile fork and official fluxes. |
| 15.9 | "Python 3.11–3.13 supported" (`requirements-production.txt` header, 23 Dec) | **Wrong.** numpy 2.5.5 requires ≥ 3.12. Supported: 3.12–3.13. Verified on Linux; Windows and macOS arm64 have wheels but were not executed; macOS Intel is not installable as pinned. |
| 15.10 | The "DylanSpectrum" classes compute the AMPy/Dylan spectrum, with `smooth_fast_to_slow_transition` applied by the runtime (class docstrings) | On 2.0.8 they evaluate the **official** spectrum, and both options are dropped. This is disclosed in the console and provenance (§11.4–11.5). |
| 15.11 | "Models with `sharp = True` (FireballModel) are integrated at full resolution" (24 Dec quick-start and release report) | **Wrong; corrected 27 Dec in both files.** Only `boosted` declares `sharp`. FireballModel is compressed and agrees with full resolution to ≤ 1.8×10⁻⁷ at the e2e points. |
| 15.12 | "JetFit production configs do not enable spreading" (23–24 Dec) | True for this branch's configurations and e2e set. **False** for the team's `campaigns/sycamore_wave_v2_vegas208` (16 configs with `lateral_spreading = true`) (§10.5). |
| 15.13 | "Lyman-limit behaviour: zero blueward of the source-frame 911.8 Å whenever any hydrogen model is on" (6 Oct implementation report) | **Not true for Inoue alone.** Inoue applies only intervening Lyman-continuum opacity. The hard source limit comes from the Trotter IGM or the Trotter host model (§6.6, S5). |
| 15.14 | `smooth_fast_to_slow_transition` "< 0.3%" (23 Dec verification) | True for 090424's optical rows only. Up to 2.2% in X-ray at z = 0.54, and 11.6% in early X-ray at z = 6.3 (§11.5). |
| 15.15 | "Checked at 17 wavelengths" (2MASS comment in `bandpass.py` and the script docstring) | 15 values (9 J, 6 Ks); comments corrected 27 Dec. H not spot-checked. |
| 15.16 | Earlier sandbox test results (Sept–Oct: Python 3.11, numba/h5py stubbed, no network; 22 Sep: no astropy/emcee) | Superseded by the real pinned environment (§14.7). "No regression" claims from those rounds covered only the tests that executed. |
| 15.17 | Selective integration is the default (6 Oct) | Superseded by Jonathan's integrate-all default (7 Oct), confirmed 24 Dec. |

---

## 16. Decisions and action register

### 16.1 Status of decisions already taken

**Status key:**

- **Team-approved**: recorded in a team meeting with Dan.
- **Working decision**: instructed in Ethan's written mandates. Not recorded as approved by Dan.
- **Implemented assumption**: chosen in code, documented, open to change.
- **Recommended**, **Deferred**, **Unresolved**.

| Item | Status | Source |
|---|---|---|
| Weighting follows each response's definition (photon/energy/unknown refused) | Team-approved | October meeting [Record] |
| Attenuation is a function of wavelength, applied before filter weighting | Team-approved | October meeting |
| Continuous rather than filter-level H I | Team-approved (Dan's "per filter prescription" remark noted as ambiguous) | October meeting |
| Integrate across 3.3 µm⁻¹ including tails; decide shortcuts after measuring | Team-approved | October meeting |
| Integrate-all default; selective as opt-in optimisation | Implemented by Jonathan (7 Oct); confirmed as a working decision (24 Dec) | `1ee3c215`; mandate |
| Inoue (2014) as initial IGM baseline; continuous Trotter as alternative | Working decision (24 Dec) | mandate |
| Trotter sight-line scatter deferred until after initial fits | Working decision; **Deferred** | mandate |
| Canonical SDSS/Bessell/2MASS for generic labels, labelled as approximations | Working decision (24 Dec) | mandate |
| Host convention default `intrinsic` (historical) | Implemented assumption, based on `e6a8198d`; S3 remains | §7.5 |
| 220101A: correct only the actual HST rows | Working decision; adoption is S4 | mandate |
| Do not modify VegasAfterglow's normalisation pending discussion | Working decision | mandate |
| T = 1 for z_abs ≤ 0 in the continuous Trotter IGM | Implemented assumption (2.2% step, outside all bands) | §6.3 |
| Dust law unity outside 0.3 < x < 10.97 | Implemented assumption (Jonathan's guard; Trotter p. 101) | §5.2 |

### 16.2 High-priority scientific decisions

| ID | Question or action | Proposed owner | Recommendation | Scientific consequence | Blocks | Evidence needed |
|---|---|---|---|---|---|---|
| **S1** | Adopt official 2.0.8's synchrotron prescription, or retain or reintroduce AMPy/Dylan/GS02? What to call the "DylanSpectrum" classes? | Dan, Jonathan, Ansh, with the VegasAfterglow developers | Ask the developers the four questions below. Until answered, treat 2.0.8 fits as official-spectrum fits, never compare them parameter by parameter with fork-era fits, and keep the disclosure | ~2× flux at fixed parameters; non-uniform near breaks and in radio; historical posteriors not transferable | Any fit meant to reproduce or extend fork-era work; thesis comparisons | Developers' answer; then a controlled refit on one engine |
| **S2** | Per event: AB conversion status, Milky Way de-reddening status, photometric system, recoverable instrument | Whoever built each CSV (not recorded in the repository) | Record a per-event table. If MW de-reddening was applied, set `ebv_milky_way` to 0 or remove it. Use `[filter_overrides]` where the instrument is known | Double-counted MW extinction biases dust parameters. Vega/AB mix-ups shift fluxes by 0.02–1.85 mag (band-dependent) | Absolute-flux interpretation of every event | The data-preparation records |
| **S3** | Are external host-flux priors intrinsic (Galactic-extinction-corrected) or observed? | Whoever set the host priors | Keep `intrinsic` unless the prior is from uncorrected photometry; then set `host_flux_convention = "observed"` for that event | Host flux mis-dimmed by the MW transmission | Events with host terms (090424 r, i; others) | Source of each host prior |
| **S4** | 220101A: adopt `220101A_hst_corrected_20261224.csv`? Fit HST offsets (`F775W_offset` σ 0.03, `F125W_offset` σ 0.04)? | Dan, Jonathan | Adopt the file. Offsets are optional; choose them by whether HST calibration should float independently of the ground-based i/J | Late-time points modelled 7.6% / 9.5% higher through HST curves | 220101A fits | — |
| **S5** | Impose total absorption blueward of the **source** Lyman limit with Inoue-only configurations? | Dan | Decide explicitly. Option (b) (Trotter host model with an `nhi_host` prior) works today; a dedicated switch would be new code | Up to 24% of UVW2 band flux (140506A seed) from the rest-frame EUV | Low-z UV bands: 140506A, 160131A, 080413B, 080319B | Trotter p. 101 / §3.4.1 versus the intended Inoue-only physics |

**Questions for the VegasAfterglow developers (S1)**, from
`reports/vegas208_verification/SPECTRAL_PRESCRIPTION_COMPARISON_FOR_UPSTREAM.md`:

1. Is `log2_norm_ = 1/s` intended to make I_ν,max the **peak of the smoothed spectrum**? If so, is
   I_ν,max computed accordingly, rather than as the sharp-spectrum F_ν,max of Sari et al. (1998)?
2. Have VegasAfterglow fluxes been validated against a sharp or GS02 reference for absolute
   normalisation away from the breaks?
3. Would they accept an option to choose the normalisation convention, or do they consider one of the
   two a bug?
4. Any concerns about the fork's regime-dependent sharpness (GS02 Table 2) compared with uniform s = 1?

### 16.3 Deferred scientific improvements (do not block initial production runs)

| Item | Why deferred | What it would take |
|---|---|---|
| Continuous Trotter sight-line scatter | Needs a correlated-field design (§6.5) | Team design; new parameters |
| Trotter relation below its calibrated z_abs ≈ 2 | Data at lower z_abs are outside Trotter's sample | Inoue baseline avoids it; or a documented extension |
| Instrument-specific responses for generic data near sharp boundaries | Instrument metadata is missing | S2; then `[filter_overrides]` |
| Spectral decisions tied to the two unavailable 2.0.8 options | Depends on S1 | Upstream support or a fork |
| Spreading-jet residual (0.12–0.15%) | No production config in this branch uses spreading | Report upstream if the wave-v2 campaign results are used (§10.5) |

### 16.4 External requirements

| ID | Action | Owner |
|---|---|---|
| E1 | Per-event data-preparation records needed for S2: AB conversion, Milky Way de-reddening, photometric system, instrument | Data owners |
| E2 | Provide the 15 historical saved fits from Lyra (`reports/production/LYRA_FILES_NEEDED.md`; `scripts/production/package_lyra_fits.py`) so the exposure survey can be re-measured on 2.0.8 | Team (Lyra access) |
| E3 | Supply the full IPAC 2MASS tables (tbl1–3) and Doi et al. (2010) Table 4 to `compare_response_tables.py` | Anyone with web access |
| E4 | Run `verify_production.py` once on the team's Windows and macOS (arm64) machines | Each team member |
| E5 | **Push and distribute** `ethan/production-filter-vegas208` (§17.1). Not yet pushed | Ethan |

Numbering matches `PRODUCTION_RELEASE_REPORT.md` §15.

### 16.5 Ordinary implementation limitations (not decisions)

- emcee `--resume` keeps only the latest segment in the HDF5; earlier segments are archived, not merged.
- The FireballModel corner plot fails (pre-existing; isolated).
- No automatic kink detection (models must declare `sharp`).
- Seven pre-existing pytest failures and errors (§14.7).
- The old comment block in `bandpass.py` above the canonical-file registry says SDSS/Bessell "could NOT
  be sourced"; the registry below it supersedes that (cosmetic).

---

## 17. Quick-start and handoff

Full operational detail is in `BOOTCAMP_QUICKSTART.md`.

### 17.1 Get the branch

The branch is **not on GitHub yet.** Ethan has the bundle `patches/ethan-production-filter-vegas208.bundle`.
From a clone of `AnshMuthiyan/VegasJetFit` that has `jonathan-mac-version`:

```bash
git fetch origin codex/vegas208-wall-reproduction-20261201
git fetch patches/ethan-production-filter-vegas208.bundle ethan/production-filter-vegas208:ethan/production-filter-vegas208
git switch ethan/production-filter-vegas208
git push -u origin ethan/production-filter-vegas208      # Ethan, with credentials; never into a team branch
```

### 17.2 Install and verify

| Platform | Status |
|---|---|
| Linux x86-64, CPython 3.12 / 3.13 | **Verified** (clean install, 30/30) |
| Windows x64, macOS arm64, 3.12 / 3.13 | Supported (all pins have wheels or are pure Python); **not executed** |
| macOS Intel | Not installable as pinned (no numba 0.68.1 wheel) |
| Python ≤ 3.11 | Not supported |

```bash
python3.13 -m venv .venv_prod && source .venv_prod/bin/activate     # Windows: .venv_prod\Scripts\activate
python -m pip install -r requirements-production.txt
python scripts/production/verify_production.py                      # expect: "30 of 30 checks passed"
```

- Run from the repository root. A working directory inside `external/VegasAfterglow` shadows the
  installed engine.
- The verifier needs no network and no plotting packages.
- Optional, once online, to cache synphot filters for plot labels:

```bash
python -c "from synphot import SpectralElement as S; [S.from_filter(f) for f in ('johnson_u','johnson_b','johnson_v','johnson_r','johnson_i','bessel_j','bessel_h','bessel_k','cousins_r','cousins_i')]"
```

### 17.3 Tested run commands

**Low redshift** (090424; tested as a smoke run; lengthen the MCMC file for science):

```bash
python -m jetfit.run --event 090424 \
  --obs   run_configs/bandpass_integration/090424_trotter/obs.csv \
  --model run_configs/bandpass_integration/090424_trotter/model.toml \
  --mcmc  run_configs/production_smoke/mcmc_smoke_ensemble.toml \
  --initial-positions run_configs/production_smoke/090424_seed_68walkers.npz \
  --results jetfit/results/090424_prod_test \
  --bandpass-integration verified --generic-filter-policy canonical \
  --igm-absorption-model inoue2014 --production
```

For a real run use `--mcmc run_configs/bandpass_integration/mcmc_5temp_100x800.toml` (or `_25x100`),
which needs matching initial positions.

**High redshift** (220101A, z = 4.61; tested with parallel tempering):

```bash
python -m jetfit.run --event 220101A \
  --obs   jetfit/resources/grbs/220101A/220101A_hst_corrected_20261224.csv \
  --model jetfit/resources/grbs/220101A/parameters.toml \
  --mcmc  run_configs/production_smoke/mcmc_smoke_pt.toml \
  --results jetfit/results/220101A_prod_test \
  --bandpass-integration verified --generic-filter-policy canonical \
  --igm-absorption-model inoue2014 --production
```

The smoke run used the original `220101A.csv`. The HST-corrected file passed the same preflight in e2e
(S4).

### 17.4 Choosing the physics

| Goal | How |
|---|---|
| Enable filter integration | `--bandpass-integration verified` (required by `--production`) |
| Canonical responses for generic labels | `--generic-filter-policy canonical` or top-level `generic_filter_policy = "canonical"` |
| Instrument-specific response for a label | `[filter_overrides]` table, e.g. `i = "hst-wfc3-uvis2-f775w"` |
| Inoue IGM (baseline) / Trotter IGM (alternative) / none (explicit) | `igm_absorption_model = "inoue2014"` / `"trotter2011"` / `"none"`, or `--igm-absorption-model` |
| Host neutral hydrogen (DLA + source Lyman limit) | `host_hi_absorption_model = "trotter2011"` plus `[[absorption]]` `name = "nhi_host"`, `scale = "log"` with a prior on log₁₀ N_HI |
| Host-flux convention | `host_flux_convention = "intrinsic"` (default) or `"observed"` |
| Source dust law | `source_extinction_model = "trotter2011"` (default) or `"ccm89"` |
| Selective shortcut (not recommended) | `JETFIT_BANDPASS_SELECTIVE=1` |

### 17.5 Checking what a run actually did

1. **Console.**
   - `MODEL: configured X -> evaluates Y`; for "DylanSpectrum" classes, `MODEL WARNING`.
   - `VEGAS OPTION NOT APPLIED`.
   - `PREFLIGHT WARNING` lines for canonical bands and the defaulted host convention.
   - `Preserved earlier outputs in …`.
2. **`run_provenance.json`** (also merged into `best_fit.json`):
   - `provenance.vegas.version` = 2.0.8, with native SHA-256;
   - `provenance.jetfit.commit` and `tracked_changes`;
   - `provenance.model_identity.name_matches_spectrum`;
   - `provenance.vegas_radiation_options`;
   - `preflight.settings` (all physics choices and their origins);
   - `preflight.bands` (per band: response, assignment, file, SHA-256);
   - `preflight.run_class` = `production`.

### 17.6 Resuming without losing samples

- Before writing, every run copies existing chain, state, best-fit and provenance files to
  `previous_runs/<UTC>/` (`PRESERVED.json` gives the reason). Nothing is deleted automatically.
- **Parallel tempering:** `--resume` appends.
- **emcee:** `--resume` restarts burn-in and stores only the new segment in `<event>_chain.h5`.
  Concatenate it with the archived chain yourself, after checking that model and data are unchanged in
  both provenance files.

### 17.7 Event files

- **250129A.** Use `--model jetfit/resources/grbs/250129A/parameters_migrated_20261224.toml` with
  `--obs jetfit/resources/grbs/250129A/250129A.csv`.
- **220101A.** Use `--obs jetfit/resources/grbs/220101A/220101A_hst_corrected_20261224.csv`; decision
  S4.

### 17.8 Configurations that remain scientifically blocked or qualified

| Configuration | Blocked / qualified by |
|---|---|
| Any "DylanSpectrum" fit meant to represent the AMPy/Dylan spectrum, or to be compared with fork-era fits | **Blocked** by S1 |
| Absolute-flux claims for any event | Qualified by S2 |
| Events with host terms | Qualified by S3 |
| 220101A as a final data set | S4 |
| Low-z UV bands with Inoue-only absorption (140506A UVW2, 160131A UVW1, 080413B, 080319B) | S5 |
| Spreading-jet campaigns (wave-v2 walls) at < 0.2% precision | §10.5 |
| Any publication-level posterior | Needs refits plus convergence diagnostics; not done in this work |

---

## 18. Repository map and artifact index

All paths are relative to the repository root.

### 18.1 Concept → implementation → configuration → test → artifact

| Concept | File | Function / class | Configuration key | Validation test | Report / artifact |
|---|---|---|---|---|---|
| Trotter source dust law | `jetfit/core/extinction.py` | `trotter_extinction`, `trotter_extinction_bh`, `resolve_source_frame_transmission` | `source_extinction_model`; `[[extinction]] av_source_frame, c2, c4, delta_*` | `test/core/test_extinction_full_original.py`, `test/core/test_extinction.py` | `reports/ethan_history/2026-09-11_trotter_extinction/` |
| Dust wrapper and domain | `jetfit/mcmc/trotter_extinction.py` | `trotter_source_attenuation`, `TROTTER_X_{MIN,MAX}_INV_MICRON` | — | `test/mcmc/test_trotter_extinction.py` | `reports/2026_09_10_trotter_extinction_review/SCIENTIFIC_AUDIT.md` |
| C2 priors (team) | same | `TrotterDustPrior` | `delta_*` parameters | same | same |
| CCM89 source / Milky Way | `jetfit/mcmc/mcmc.py` (`dust_extinction.CCM89`) | `_model_extinction`, `_node_milky_way_attenuation` | `ebv_source_frame`, `rv_source_frame`, `ebv_milky_way`, `rv_milky_way` | `test/core/test_bandpass.py` (CCM vs dense) | — |
| Inoue IGM | `jetfit/core/hydrogen_absorption.py` | `inoue2014_igm_optical_depth`, `_LYMAN_SERIES` | `igm_absorption_model = "inoue2014"` | `test/core/test_hydrogen_absorption{,_audit}.py` | `reports/ethan_history/2026-09-22_hydrogen_audit/` |
| Trotter IGM (continuous) | same; `jetfit/models/trotter_lyman_alpha.py` | `trotter2011_igm_transmission`; `trotter_igm_optical_depth` | `igm_absorption_model = "trotter2011"` | `test/core/test_hydrogen_bandpass_regression.py`, `test/mcmc/test_filter_integration_decisions.py` | `reports/ethan_history/2026-10-06_…/` |
| Trotter per-filter (reference only) | same | `trotter2011_igm_filter_transmission`, `calculate_igm_transmission`, `TrotterIGMPrior` | rejected: `z_f_*`, `delta_z_f_*`, `delta_igm_*` | `test/mcmc/test_filter_integration_audit.py` | `FINAL_AUDIT.md` §2.3 |
| Host DLA + Lyman limit | `jetfit/core/hydrogen_absorption.py` | `trotter2011_host_hi_transmission` | `host_hi_absorption_model`; `[[absorption]] nhi_host` | hydrogen tests | 22 Sep audit |
| Attenuation once, before integration | `jetfit/mcmc/mcmc.py` | `model`, `model_bandpasses`, `model_extinction(skip_mask)` | — | `test/mcmc/test_filter_integration_audit.py`, `test/core/test_dust_hydrogen_ordering.py` | `FINAL_AUDIT.md` §3 |
| Response conventions and measure | `jetfit/core/bandpass.py` | `Bandpass`, `_measure_weights`, `quadrature`, `_svo_detector_type` | — | `test/core/test_photon_vs_energy_weighting.py`, `test_bessell_convention.py` | §8.1 |
| Integration algorithm | `jetfit/mcmc/mcmc.py`, `jetfit/core/bandpass.py` | `_band_plan`, `_finish_band`, `_refined_attenuation_quadrature`, `refine_photon_cells`, `quantile_nodes` | `JETFIT_BANDPASS_*`, `--bandpass-nodes` | `test/core/test_bandpass*.py`, `test_adversarial_narrow_feature_undersampling.py`, `test_independent_reference_integration.py`, `test/mcmc/test_bandpass_numerics.py` | `FORENSIC_VALIDATION_REPORT.md` |
| 3.3 µm⁻¹ selective rule | `jetfit/core/bandpass.py` | `requires_bandpass_integration`, `support_angstrom` | `JETFIT_BANDPASS_SELECTIVE`, `JETFIT_BANDPASS_X_THRESHOLD` | `test/mcmc/test_bandpass_selective_integration.py`, `test/core/test_bandpass_selection.py` | `FINAL_AUDIT.md` §4 |
| Response resolution / generic labels | `jetfit/core/bandpass.py` | `resolve_response`, `CANONICAL_GENERIC_MAP`, `get_bandpass` | `generic_filter_policy`, `[filter_overrides]` | `test/core/test_production_infrastructure.py`, `test_sdss_bessell_uvot_white_slots.py` | `jetfit/resources/filters/CANONICAL_RESPONSES.md` |
| Response files | `jetfit/resources/filters/{swift_uvot,hst_wfc3,sdss,bessell,twomass}/` | — | — | `test/core/test_real_response_curves.py` | READMEs and `SHA256SUMS` in each folder |
| Response-table comparison | `scripts/production/compare_response_tables.py` | `twomass_spot`, `sdss_atmosphere_spot`, `twomass_full` | — | `test_production_infrastructure.py` (spot checks) | §9.4 |
| Host-flux convention | `jetfit/mcmc/mcmc.py` | `model_extinction` | `host_flux_convention` | `test_production_infrastructure.py` (host tests) | §7.5 |
| Preflight | `jetfit/core/preflight.py` | `run_preflight`, `PreflightError` | `--production` | `test_production_infrastructure.py` | `run_provenance.json` |
| Provenance, model identity, options | `jetfit/core/runtime.py` | `provenance`, `model_identity`, `radiation_kwargs`, `unsupported_options`, `vegas_runtime` | — | `test_production_infrastructure.py`, `test/test_run_metadata.py` | `run_provenance.json`, `best_fit.json` |
| Output preservation | `jetfit/run.py` | `PRESERVED_OUTPUTS`, `preserve_previous_outputs` | — | `test_production_infrastructure.py` | `previous_runs/<UTC>/PRESERVED.json` |
| Plot isolation | `jetfit/run.py`; `scripts/plot/visualize.py` | `plot_results.attempt`; `_standard_pivots` | `--skip-plots` | smoke runs | — |
| VegasAfterglow time grid | engine (2.0.8) | — | — | `scripts/vegas208_verification/*` | `reports/vegas208_verification/VEGAS_2.0.8_VERIFICATION.md` |
| Fork vs official spectrum | engine | — | — | `reports/vegas208_verification/results/spec_compare.py` | `FORK_VS_VEGAS208_NOTE.md`, `SPECTRAL_PRESCRIPTION_COMPARISON_FOR_UPSTREAM.md` |

### 18.2 Significant commits

| Commit | Date | Author | Content |
|---|---|---|---|
| `e6a8198d` | 2025-06-11 | git author `astrodyl` | `model_extinction` docstring: source dust → host → Milky Way |
| `f5b1b94b` | 2025-06-23 | git author `astrodyl` | Last edit of 250129A `parameters.toml` (old FireballModel names) |
| `e08431a9` | 2026-09-10 | Jonathan | Independent Trotter source-frame extinction and priors |
| `6d679c30` | 2026-09-11 | Ethan | Deterministic Trotter evaluator (`jetfit/core/extinction.py`) |
| `9b994532` | 2026-09-13 | Jonathan | Integrated Ethan's evaluator (4.3×10⁻¹⁵ agreement) |
| `9ad746f0` | 2026-09-13 | Jonathan | Verified photometric bandpasses (UVOT, HST) |
| `8c3f6914`, `03e40972` | 2026-09-14/15 | Jonathan | Inoue + Trotter host absorption; unified IGM selector |
| `4dc8bb06`, `2d923549` | 2026-09-15 | Ansh | Trotter Lyman-α forest and limit module |
| `9aac94f5` | 2026-10-07 | Ethan | Filter integration, conventions, continuous Trotter IGM, refinement/cubic/nodes |
| `1ee3c215`, `534fa384` | 2026-10-07 | Jonathan | Integrate-all default; energy refinement; benchmarks; time-grid probe |
| `faaba870` | 2026-11-25 | Yihan Wang (upstream) | VegasAfterglow time-grid fix (v2.0.8) |
| `e90b25a0`, `a9ce177e` | 2026-12-01/04 | Jonathan, Ansh | 2.0.8 campaign code; 2.0.8 adapter |
| `0254add1` | 2026-12-23 | Ansh | Team base (2.0.8 line) |
| `45031d2d` | 2026-12-23 | Ethan | Merge `jonathan-mac-version` into the 2.0.8 line |
| `44c32f06` | 2026-12-23 | Ethan | Verification suites, independent references, audit reports added to git |
| `c7ca1ad6` | 2026-12-23 | Ethan | VegasAfterglow 2.0.8 verification |
| `e66b41d7`, `d46d4952`, `d4eb17f6`, `64fb6885`, `f83b68c1` | 2026-12-23 | Ethan | Canonical responses, preflight, provenance, host convention, e2e, pins, quick-start, release report |
| `0d937df0` | 2026-12-24 | Ethan | 2MASS photon convention; SDSS atmosphere check |
| `91c9eec1` | 2026-12-24 | Ethan | 250129A migrated config |
| `877f67c8` | 2026-12-24 | Ethan | Host convention default `intrinsic` |
| `eeafd42e` | 2026-12-24 | Ethan | 220101A HST correction |
| `e43131d7` | 2026-12-24 | Ethan | Output preservation; model identity; response SHA-256; offline plotting |
| `3734cad1` | 2026-12-24 | Ethan | Cross-platform verifier; clean-install fixes |
| `0f553114`, `367dbaba`, `85856042` | 2026-12-24 | Ethan | Release closure; upstream spectral comparison; final test table |

### 18.3 Environment variables (`jetfit/mcmc/mcmc.py`, `jetfit/core/bandpass.py`)

| Variable | Default | Effect |
|---|---|---|
| `JETFIT_BANDPASS_INTEGRATION` | — | Same as `--bandpass-integration` |
| `JETFIT_BANDPASS_NODES` | 16 | Compressed spectrum samples (0 = every node) |
| `JETFIT_BANDPASS_SELECTIVE` | 0 | 3.3 µm⁻¹ shortcut |
| `JETFIT_BANDPASS_X_THRESHOLD` | 3.3 | Boundary for the shortcut |
| `JETFIT_BANDPASS_REFINE` / `_REFINE_SUBDIVISIONS` | 1 / 8 | Cell refinement at attenuation steps |
| `JETFIT_BANDPASS_INTERPOLATION` | cubic | `linear` reproduces September |
| `JETFIT_BANDPASS_NODE_PLACEMENT` | transmitted | `response` reproduces September |
| `JETFIT_BANDPASS_ARF_EDGES` | full | `half` reproduces September |
| `JETFIT_BANDPASS_ENGINE_GRID` / `_BATCH` | 1 / 0 | Outer-product engine evaluation; one call for all bands |
| `JETFIT_GENERIC_FILTER_POLICY` | none | Same as `--generic-filter-policy` |
| `JETFIT_HOST_FLUX_CONVENTION` | (intrinsic) | Same as `host_flux_convention` |

### 18.4 Data and configuration

- **Observations and configs:** `jetfit/resources/grbs/<event>/{<event>.csv, parameters.toml}`.
  - `250129A/parameters_migrated_20261224.toml`.
  - `220101A/220101A_hst_corrected_20261224.csv`, `HST_CORRECTION_20261224.md`.
- **Run configurations:** `run_configs/bandpass_integration/090424_{trotter,ccm}/`,
  `run_configs/production_smoke/`.
- **Team campaigns (2.0.8):** `campaigns/sycamore_3model_vegas208/`, `campaigns/sycamore_wave_v2_vegas208/`,
  `campaigns/spheroid_wall_vegas208/`.

### 18.5 Reports and results

| Path | Content |
|---|---|
| `reports/ETHAN_RESEARCH_IMPLEMENTATION_AND_VALIDATION_REPORT.md` | This document |
| `reports/production/PRODUCTION_RELEASE_REPORT.md`; `BOOTCAMP_QUICKSTART.md` (repository root) | Release report; operational guide |
| `reports/production/e2e_validation.json`, `filter_inventory.csv`, `lyman_limit_share_20261227.py`, `LYRA_FILES_NEEDED.md` | Event results; inventory; S5 evidence; Lyra list |
| `reports/vegas208_verification/` | 2.0.8 verification, fork note, upstream comparison, `results/` |
| `reports/ethan_history/` | My Sept–Oct reports, unchanged (index in its `README.md`) |
| `reports/2026_09_10_trotter_extinction_review/` | Jonathan's Trotter review, 090424 timing and residuals |
| `FORENSIC_VALIDATION_REPORT.md`, `FILTER_INTEGRATION_AUDIT_REPORT.md`, `RESPONSE_CURVE_PROVENANCE.md` (root) | 25 Sep audit documents |
| `scripts/forensic_2026_09_25/`, `scripts/implementation_2026_10/`, `scripts/audit_*.py`, `scripts/compare_trotter_lamb_reichart.py` | Historical audit scripts (written against their own trees) |
| `test/reference/` | Independent references: dense and independent bandpass integrators, Bessell Table 2, Lamb–Reichart kernel |

### 18.6 External resources

- Trotter thesis <https://cdr.lib.unc.edu/concern/dissertations/1544bq461>
- Inoue et al. arXiv:1402.0677
- Lamb & Reichart <https://arxiv.org/abs/astro-ph/0002034>
- IPAC 2MASS §6.4a (§4.4 links)
- SVO FPS <https://svo2.cab.inta-csic.es/theory/fps/>
- HEASARC Swift CALDB <https://heasarc.gsfc.nasa.gov/FTP/caldb/data/swift/uvota/cpf/arf/>
- VegasAfterglow <https://github.com/YihanWangAstro/VegasAfterglow>
- Team share `Share_Folder/Ethan/` (Oct 27, Nov 17, Nov 19 VEGAS investigation)

---

## 19. Self-audit and limits of this document

| Check | Result |
|---|---|
| Covers the whole history, not only the release | Phases A–E (§3), with the superseded findings (§15) |
| Distinguishes my work, team work and upstream work | §3.6 and inline attributions. The team's VEGAS investigation is described from its documents, not re-run |
| Describes the final code | Function names, defaults and orders checked against `85856042` on 27 Dec |
| Numerical results traceable | Each carries a label and a source; reproduction index in §14.8 |
| Fixed-parameter vs optimised | Every likelihood is fixed-parameter; no posterior is claimed |
| Old vs new implementations distinguished | §6.4, §8.2, §15 |
| Earlier errors corrected | §15 (17 items, 4 of them new in this report: 15.11–15.13 and 15.15) |
| Current default configuration clear | §17.4; integrate-all, Inoue, canonical, `intrinsic`, Trotter dust |
| Scientific assumptions vs implementation details | Decisions register (§16) separate from code (§§5–8) |
| Open questions prominent | §1.6 and §16 |
| Enough to start a correctly configured fit | §17 |
| Unresolved science vs defects vs environment | §16.2 / §16.5 / §17.2 |

**What this report could not establish:**

- whether the October bug report reached the developers directly (the fix commit credits it);
- the exact parameter sets behind Jonathan's original 4.3×10⁻¹⁵ figure (re-measured here instead);
- the authorship of the 27 Oct team audit (unsigned);
- byte-identity of the October meeting transcript copy;
- Jonathan's 7 Oct benchmark notes (`ETHAN_FILTER_VALIDATION_AND_SPEED_2026_10_07.md`; local to his
  machine);
- the full Zhu et al. (2023) citation;
- any data-preparation records.

**Measurements made during this synthesis** (27 Dec), all on the final code:

- extinction 79-test suite and the independent-evaluator comparison;
- the option-effect table;
- the S5 Lyman-limit shares;
- the regenerated inventory;
- the full test suite on Python 3.12 and 3.13.

No production code was changed. Two code comments, the release report and the quick-start were corrected
(§15.11–15.15).
