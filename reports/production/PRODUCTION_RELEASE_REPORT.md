# Filter integration, dust and hydrogen absorption: production release report

23 December 2026 · branch `ethan/production-filter-vegas208` (base `0254add1`, team branch
`codex/vegas208-wall-reproduction-20261201`, merged with `jetfit/jonathan-mac-version` @ `534fa384`).
Measured results are marked as such; everything else is labelled as an estimate or an assumption.

## 1. Executive summary

**Classification: CONDITIONALLY READY.**

Production-ready (validated end to end, with `--production`):
- VEGAS-model and FireballModel fits whose photometric labels resolve to responses;
- Swift/UVOT and HST bands (instrument responses);
- generic optical/NIR labels through the canonical SDSS/Bessell/2MASS set, labelled as approximations;
- Trotter or CCM source dust;
- Inoue (2014) or Trotter (2011) IGM, optional Trotter host DLA.

Usable, subject to documented approximations:
- canonical responses for generic labels (instrument unknown);
- Trotter continuous IGM as a central relation without sight-line scatter;
- "DylanSpectrum" model names on VegasAfterglow 2.0.8, where the fork's spectrum and
  `smooth_fast_to_slow_transition` are not implemented.

Blocked:
- GRB 250129A (config does not load);
- the historical 15-fit comparison (saved fits on Lyra);
- fits with `[[host]]` terms until D5 is decided;
- 220101A HST rows until D6;
- plotting is uncertified here (network).

## 2. Repository and dependency versions (measured)

| Item | Value |
|---|---|
| Base | `codex/vegas208-wall-reproduction-20261201` @ `0254add1` (Ansh, 23 Dec) — team's active line with VEGAS 2.0.8 adapter |
| Merged | `jonathan-mac-version` @ `534fa384` (Ethan's 9aac94f + Jonathan's two Oct 7 audit commits); merge was conflict-free |
| Ethan's local checkout | fast-forwarded 9aac94f → 534fa38; 54 untracked suites/reports committed on this branch |
| Python | CPython 3.13.18 (Linux x86-64) |
| VegasAfterglow | 2.0.8 PyPI wheel; native `VegasAfterglowC…so` SHA-256 `4bb8551a…127a` (= team pin) |
| Key libraries | numpy 2.5.5, scipy 1.18.1, astropy 8.0.3, emcee 3.1.6, ptemcee 1.0.0, dust_extinction 1.7 (`requirements-production.txt`) |

## 3. Previous implementation status

- **Still valid, unchanged:**
  - attenuation-before-integration pipeline;
  - photon/energy response measures;
  - Trotter dust evaluator (float-precision agreement with the independent implementation);
  - Inoue and continuous Trotter IGM, Trotter host DLA;
  - independent dense-reference integration suites;
  - Bessell Table 2 primary-source transcription.

  All suites re-run here: 27/27 standalone files pass.
- **Adapted:**
  - integrate-all is now the default (Jonathan, `1ee3c215`; accepted). Two tests that encoded the old
    default were updated; the selective option and its tests remain.
  - Jonathan's energy-weighted refinement and the "central-relation approximation" wording are preserved.

## 4. New changes (this release)

| Area | Change | Files |
|---|---|---|
| Response curves | SDSS ugriz, Bessell UBVRI, 2MASS JHKs bundled with provenance, conventions, checksums | `jetfit/resources/filters/{sdss,bessell,twomass}/`, `CANONICAL_RESPONSES.md`, `bandpass.py` (`Bandpass.from_ecsv`) |
| Generic labels | Explicit, recorded `generic_filter_policy` (`none` / `canonical`); case-sensitive map; `[filter_overrides]`; radio channels never integrated; catalogue-frequency vs pivot check | `bandpass.py` (`resolve_response`), `mcmc.py`, `parameters.py`, `ampy.py`, `run.py` |
| Preflight | `jetfit.core.preflight` (legacy: report; production: refuse) | new; wired in `run.py` (`--production`) |
| Provenance | JetFit commit/branch/dirty, VEGAS version + package/native paths + SHA-256, library versions, preflight report → `run_provenance.json` and `best_fit.json` | `jetfit/core/runtime.py`, `run.py` |
| Unsupported VEGAS options | `smooth_fast_to_slow_transition`, `cmb_cooling`: detected from the binding signature; warn once; record requested vs effective | `runtime.py`, `powerlawVegas.py`, `vegasafterglow.py` |
| Host terms | `host_flux_convention` = `observed` / `intrinsic` (both paths consistent); unset = legacy, refused in production when host terms exist | `mcmc.py`, `preflight.py` |
| Performance | Band samples evaluated with `Model.flux_density_grid` (identical values, ≈1.7× faster band integration) | `powerlawVegas.py`, `mcmc.py` |
| VEGAS verification | Adapted team reproducer + 25-case matrix (+22 cases), JetFit grouping checks, fork-vs-2.0.8 note | `scripts/vegas208_verification/`, `reports/vegas208_verification/` |
| Tooling | Filter inventory, e2e validation, Lyra packaging, smoke configs, pinned requirements | `scripts/production/`, `run_configs/production_smoke/` |

## 5. Mathematical and architectural conventions

- Band value = AB-equivalent mean ⟨F_ν⟩ = Σ F_ν(λᵢ) T_src T_HI T_MW (λᵢ) wᵢ. The weights are R dλ/λ for
  photon responses and S dλ/λ² for energy responses. Attenuation is applied per node before the sum,
  exactly once. Source-frame dust is evaluated at x = (1+z)/λ_obs[µm]; IGM at z_abs = λ/1215.67 − 1;
  Milky Way at x = 1/λ_obs.
- Integrated rows are skipped by the scalar extinction path (no double attenuation; tested).
- Integrate-all is the default. The selective rule integrates when any response cell reaches
  x ≥ 3.3 µm⁻¹.
- Unknown convention → refuses to integrate. No curve is inferred, none is invented.

## 6. Response-curve completeness and provenance

`reports/production/filter_inventory.csv` covers 167 event/label pairs with included rows.

Under `canonical`:
- 50 use instrument responses;
- 110 use canonical approximations;
- 7 are radio (monochromatic by design);
- **0 optical/NIR labels lack a response.**

Provenance details:
- **Bessell files:** identical to the primary-source Table 2 transcription (max |Δ| = 0); U = UX
  (includes atmosphere), not mapped.
- **SDSS (Doi+2010, airmass 1.3) and 2MASS (Cohen+2003):** not checked against primary tables offline.
- **2MASS convention:** "energy" in JetFit's sense, per Maíz Apellániz 2014 §2 ("already multiplied
  by λ").
- **Source of the files:** SVO and HEASARC are blocked from this environment, so the curves come from
  speclite 1.0.0 with unchanged bytes; `CANONICAL_RESPONSES.md` gives exact SVO replacement steps.
- **Atmosphere:** recorded per family (SDSS includes it; Bessell B, V, R, I do not). No extra atmospheric
  correction exists anywhere, so nothing is double-applied.

## 7. VEGAS fix verification

See `reports/vegas208_verification/VEGAS_2.0.8_VERIFICATION.md`.

**Upstream fix:** `faaba870`, released in v2.0.8.

**Standalone matrix, max request-group drift:**

| Cases | Lyra (archived) | 2.0.7 | 2.0.8 |
|---|---:|---:|---:|
| 25 original | 69.17% | 45.83% | **0.092%** |
| Per-angle and angular media, any jet | ≤45.8% | ≤45.8% | **≤0.064%** |

**Through JetFit on 090424:**
- per-filter grouping ≤2.6×10⁻⁴;
- as-is vs anchored ΔlnL ≤0.13 (was 151 on the fork);
- 0 of 607 rows change by more than 1%.

**Residuals:**
- **Lateral spreading:** 0.12–0.15% grouping dependence that does not converge with resolution.
  Documented; no production config uses spreading.

**Engine-change caveat:** the fork and 2.0.8 differ by about 2× in flux at fixed parameters. Most
likely cause: the fork's synchrotron spectral normalization, not upstream physics
(`FORK_VS_VEGAS208_NOTE.md`). Fixed-parameter likelihood changes do not predict best-fit or posterior
changes; refits are required.

## 8. Literature-reference validation

These checks are unchanged from the October audit and were re-run here: all pass.
- Trotter dust vs independent thesis implementation, Figs. 3.5/3.6.
- Inoue coefficients, regimes and boundaries.
- Trotter IGM central relation vs Fig. 3.24: only two values were read by eye from the published figure
  (agree within 0.05 dex). The other checks are formula consistency, not figure reproduction.
- Host DLA.
- Lamb & Reichart: qualitative comparison (different spectrum and prescription).
- Bessell Table 2.

## 9. Numerical accuracy and convergence

**Measured on real configurations:**

| Comparison | Result |
|---|---|
| Compressed (16 nodes) vs dense full-resolution integral, all bands of 090424, 111228A, 050922C, 140506A | max relative error **2.5×10⁻⁶** |
| FireballModel bands | evaluated at full resolution (`sharp`) |
| 4, 6, 8 nodes (090424, 111228A) | ≤3.4×10⁻⁶ |
| `flux_density_grid` vs paired requests | identical (0.0) |

The earlier 0.76% sharp-spectrum issue does not arise for VEGAS spectra, which are smooth. Sharp models
are already forced to full resolution. Adversarial undersampling tests remain in the suite and pass.

## 10. Actual GRB validation

Measured; `reports/production/e2e_validation.json`. Every evaluation is at an existing initialization
(saved seed or campaign initial positions; prior initial guess where no saved position exists), **not
at best fits**.

| Event | z | Model | Notes |
|---|---|---|---|
| 090424 | 0.544 | VEGAS Dylan | production preflight passes. Integrated − mono ΔlnL = +13.1; Inoue/Trotter IGM changes ≤0.05 |
| 111228A | 0.714 | VEGAS Dylan | passes; uvw2 mono/integrated 0.86 |
| 050922C | 2.198 | VEGAS Dylan | passes; Rc/B/Ic canonical Bessell |
| 140506A | 0.889 | VEGAS Dylan | passes; **uvw2 monochromatic flux is 0.055 × integrated**: with strong UV dust, the integrated band is dominated by its red leak, as the integration should show. Inoue IGM reduces uvw2 by 5% |
| 160131A | 0.97 | FireballModel | evaluated (prior point) |
| 220101A | 4.61 | FireballModel | Inoue transmits 0.36 of r and 0.62 of R (Ly-α inside the bands); Trotter 0.50 and 0.68 |
| 210905A | 6.318 | FireballModel | i (wholly blueward of Ly-α, contains the Lyman limit) transmits 0.04, Ic 0.06, z 0.45; NIR integrated through 2MASS |
| 250129A | 2.151 | — | **blocked**: config parameters `E`, `X` are not accepted by FireballModel (pre-existing) |

All dust and hydrogen toggles produced finite likelihoods. Differences between Inoue and Trotter are
model differences, not integration error.

## 11. MCMC smoke tests (measured)

| Run | Workflow | Result |
|---|---|---|
| 090424 Trotter config | emcee, 68 walkers, 2 burn + 3 production steps, `--production`, canonical + Inoue | finished; chain HDF5, `best_fit.json` with provenance and `run_class: production`; `--resume` continues from the last sample (the stored chain keeps only the latest segment, pre-existing behaviour) |
| 220101A | parallel tempering, 3×40 walkers, 2 + 4 steps, `--production` | finished; `chain.npz`, checkpoint, resume OK |
| Plotting | — | **not exercised**: `scripts/plot/visualize.py` downloads synphot filters from `ssb.stsci.edu` at import, which this environment blocks. Needs one online run to cache. |

These are workflow checks only, not convergence.

## 12. Performance (measured; this machine, one core)

| Event | Monochromatic | Integrated (16 nodes) | Selective | Dense reference |
|---|---:|---:|---:|---:|
| 090424 | 0.13 s | 0.47 s | 0.36 s | 5.7 s |
| 111228A (≈450 optical rows) | 1.2 s | 4.4 s | 2.9 s | 45 s |
| 140506A | 1.3 s | 6.1 s | 5.0 s | 53 s |
| FireballModel events | ≤0.03 s | ≤0.03 s | — | — |

The previously reported 1.74 s / 0.48 s for 090424 came from a different machine and engine. The
cost is dominated by VegasAfterglow point evaluations. No caches of parameter-dependent results were
added.

## 13. Regression test results (measured)

| Suite | Result |
|---|---|
| `pytest test/` (standalone scripts excluded, as before) | 280 passed, 3 failed, 6 errors |
| `RUN_TESTS.sh` | 27/27 files pass |
| New `test_production_infrastructure.py` | 21 tests, included in the pytest count |

- **The 3 failures are pre-existing:**
  - `test_values::from_csv` needs network;
  - `test_vdh_wind` and `test_absorption_frequency_amc` are old characteristic-model numerics outside
    the fitting path, unchanged by this work.
- **The 6 errors are environment:** missing `scienceplots` and other optional plotting packages, or
  network.
- `test_bessell_table2_primary_source` still reports 5 UNAVAILABLE, because it looks for SVO XML files.
  The bundled Bessell files are verified equal to Table 2 in the new test instead.

## 14. Known limitations

- Canonical responses are approximations for unknown instruments.
- SDSS and 2MASS tables are not checked against their primary sources offline.
- Trotter IGM is a central relation without scatter. It is extrapolated below its calibrated absorber
  redshift (z_abs ≈ 2), which covers every z < 2 event, and has a 2.2% step at z_abs = 0. This matters only
  if Trotter is selected.
- Lateral-spreading residual of 0.12–0.15%.
- "DylanSpectrum" models on 2.0.8 evaluate the official spectrum. The requested smoothing is not
  applied: measured ≤2.2% X-ray at z = 0.54, ≤12% early X-ray at z ≈ 6.
- `cmb_cooling` is unavailable (≤0.03% effect measured; no config requests it).
- Integrated likelihoods are 3–5× slower than monochromatic for large VEGAS datasets.
- Validated on Linux only.

## 15. Decisions

Summarized in the handoff. Each lists the question, recommendation and consequences, and whether it
blocks release.

## 16. Release instructions

`BOOTCAMP_QUICKSTART.md`.

1. Push the branch: commands are in the handoff.
2. Install `requirements-production.txt` on Python 3.11–3.13.
3. Run the verification commands in quick-start §2.
4. Run fits with `--bandpass-integration verified --generic-filter-policy canonical
   --igm-absorption-model <choice> --production`.
