# Ethan Nipper: historical reports (September–October 2026), archived unchanged

These are my earlier reports and supporting scripts, which were never committed (`reports/` is
git-ignored). They are copied **byte for byte** from the delivered originals and kept for traceability.

**Read them through `reports/ETHAN_RESEARCH_IMPLEMENTATION_AND_VALIDATION_REPORT.md`.** Its §15 lists
every finding here that was later corrected. Do not adopt a statement from these files without checking
that list.

| Folder | Date | Content | Status |
|---|---|---|---|
| `2026-09-11_trotter_extinction/` | 11 Sep | Implementation report for `jetfit/core/extinction.py`; Fig. 3.5/3.6, splice and CCM cross-check plots; `validate_extinction.py` (regenerates the plots). The 79-test suite is in the repository as `test/core/test_extinction_full_original.py` (identical). `independent_evaluator_comparison_20261227.py` (new, 27 Dec) re-measures agreement with Jonathan's independent evaluator | Valid. Evaluator unchanged |
| `2026-09-22_hydrogen_audit/` | 22 Sep | Hydrogen/IGM audit; Finding H-1 fix addendum; figures; independent Inoue/Trotter reference (`scripts/independent_reference.py`) and comparison scripts, written against the 22 Sep API | Equation checks valid. **H-1 "bug" conclusion superseded** (master report §15.1). Fig. 3.24 claim limited (§15.4) |
| `2026-09-25_filter_integration_verification/` | 25 Sep | `DECISION_SUMMARY_FOR_DAN.md`, `FILTER_INTEGRATION_TECHNICAL_NOTE.md`. The companion `FORENSIC_VALIDATION_REPORT.md`, `FILTER_INTEGRATION_AUDIT_REPORT.md` and `RESPONSE_CURVE_PROVENANCE.md` are at the repository root | Decisions 1–3 resolved in October; Decision 4 now S5. Response-provenance parts superseded by `jetfit/resources/filters/CANONICAL_RESPONSES.md` |
| `2026-10-06_filter_integration_implementation/` | 6 Oct | `IMPLEMENTATION_REPORT.md` (with its final-audit correction note), `FINAL_AUDIT.md` | Selective-default statements superseded (integrate-all, `1ee3c215`). The host finding was resolved 24 Dec. The "zero below the source Lyman limit whenever any hydrogen model is on" statement is not true for Inoue alone (§15.13) |
| `2026-10_vegas_time_grid/` | 20 & 28 Oct | VegasAfterglow time-grid technical report; upstream bug-report draft; `scripts/reproduce_time_grid_coverage.py` | Historical. Defect fixed upstream in 2.0.8 (`faaba870`) |

**Not mine, and not copied here:** the team's independent VEGAS investigation (27 Oct audit, 17 Nov
exposure survey, 19 Nov upstream packet). It is in the team share under `Share_Folder/Ethan/`. Its adapted
scripts are in `scripts/vegas208_verification/`.
