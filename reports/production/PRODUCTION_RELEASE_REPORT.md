# Filter integration, dust and hydrogen absorption: production release report

24 December 2026 (release closure; supersedes the 23 December report).

- Branch: `ethan/production-filter-vegas208`.
- Base: `0254add1`, team branch `codex/vegas208-wall-reproduction-20261201`, merged with
  `jetfit/jonathan-mac-version` @ `534fa384`.
- The exact commit is given in the handoff.

Measured results are marked as such. Everything else is labelled as an estimate or an assumption.

## 1. Executive summary

**Classification: the software is release-ready; science readiness is conditional.** The code paths are
validated and the safeguards are in place. Whether a fit serves its intended scientific purpose still
depends on the open items in §15.

**Validated end to end with `--production` (measured):**

- VEGAS-model and FireballModel fits whose photometric labels resolve to responses;
- Swift/UVOT and HST bands (instrument responses);
- generic optical/NIR labels through the canonical SDSS/Bessell/2MASS set, recorded as approximations;
- Trotter or CCM source dust;
- Inoue (2014) IGM (baseline) or the continuous Trotter (2011) central relation, with an optional Trotter
  host DLA;
- host-flux terms (historical `intrinsic` default; `observed` available);
- GRB 250129A through its migrated config;
- GRB 220101A through its HST-corrected file.

**Not ready for the intended use until a decision or external input is received:**

| Configuration | What blocks it | Item |
|---|---|---|
| Any fit meant to reproduce or extend the fork/AMPy "DylanSpectrum" spectrum | 2.0.8 evaluates the official spectrum, about 2× brighter; the intended normalisation is under discussion with the VEGAS developers | S1 |
| Absolute-flux interpretation of any event | per event: whether the CSV holds AB-converted magnitudes, and whether Milky Way extinction was already removed | S2 / E1 |
| The 15-fit historical comparison | saved fits are on Lyra | E2 |
| 220101A as the team's adopted data file | adoption of the corrected file, and whether to fit HST calibration offsets | S4 |
| Low-z UV bands under the Inoue-only baseline (140506A UVW2, 160131A UVW1) | whether to impose total absorption blueward of the source Lyman limit | S5 |

**Usable now with documented approximations:**

- canonical responses for labels whose instrument is unknown;
- the Trotter IGM without sight-line scatter;
- `smooth_fast_to_slow_transition` / `cmb_cooling` requested but not applied (both reported).

## 2. Repository and environment (measured)

| Item | Value |
|---|---|
| Base | `codex/vegas208-wall-reproduction-20261201` @ `0254add1` (Ansh, 23 Dec), the team's active line with the VEGAS 2.0.8 adapter |
| Merged | `jonathan-mac-version` @ `534fa384`; the merge was conflict-free |
| VegasAfterglow | 2.0.8 PyPI wheel; Linux native SHA-256 `4bb8551a…127a` (cp313, the team pin), `0358e6be…` (cp312) |
| Python | supported 3.12–3.13; verified on Linux x86-64 with CPython 3.12.3 (clean install) and 3.13.18 |
| Pins | `requirements-production.txt` (numpy 2.5.5, scipy 1.18.1, astropy 8.0.3, emcee 3.1.6, ptemcee 1.0.0, dust_extinction 1.7, synphot 1.9.0, arviz 0.23.4, typing_extensions 4.16.0, …) |

**Installability of the pins** (checked with `pip download --only-binary` for each platform tag):

- Every pin has a wheel or is pure Python for 3.12/3.13 on Linux x86-64, Windows x64 and macOS arm64.
  Windows and macOS were **not executed**.
- macOS Intel has no numba 0.68.1 wheel.
- Python 3.11 is impossible, because numpy 2.5.5 needs ≥ 3.12. The previous report's "3.11–3.13" was
  wrong.

**Two install defects** were found by the clean 3.12 install and fixed:

- `typing_extensions` was imported but not pinned.
- arviz 1.x breaks `from_dict(posterior=…)`, so arviz is now pinned to 0.23.4.

## 3. Changes since the previous delivery (`f83b68c1`)

| Commit | Change |
|---|---|
| `0d937df0` | **2MASS convention corrected** to photon (§6). Comparison script for the official tables; SDSS no-atmosphere curves bundled for the atmosphere check |
| `91c9eec1` | 250129A migrated config (original kept), equivalence check against the 2025 code, e2e entry |
| `877f67c8` | `host_flux_convention` defaults to the historical order (`intrinsic`); its origin is recorded. This also removes the legacy inconsistency in which integrated rows left the host term undimmed by the Milky Way (§7) |
| `eeafd42e` | 220101A HST-corrected data file (4 rows) and its documentation |
| `e43131d7` | earlier MCMC outputs are preserved before reruns and resumes; the model actually evaluated is identified in the console, preflight and provenance; response-file path and SHA-256 are recorded for every band; plotting labels work offline; one failing plot no longer stops the others |
| `3734cad1` | cross-platform `verify_production.py`; clean-install fixes; console notice for unapplied VEGAS options |
| `0f553114`, `367dbaba`, closing commit | Python 3.12–3.13 header, quick-start, this report, the upstream spectral comparison, refreshed e2e JSON |

## 4. Decisions applied

| # | Decision | Implementation |
|---|---|---|
| D1 | Inoue (2014) is the initial IGM baseline | recommended in the quick-start; production refuses an unset IGM when bands reach Ly-α |
| D2 | Continuous Trotter central relation kept as the alternative; sight-line scatter deferred | `igm_absorption_model = 'trotter2011'`; scatter not implemented |
| D3 | Canonical SDSS/Bessell/2MASS for generic labels | `generic_filter_policy = 'canonical'`. Each band records `response_assignment = canonical_approximation`, the file path and SHA-256 |
| D4 | Integrate-all by default | unchanged. Selective integration only with `JETFIT_BANDPASS_SELECTIVE=1` |
| D5 | Keep both host conventions; default from history | `intrinsic` (§8.2); preflight warning when the key is unset |
| D6 | 220101A: only the actual HST rows | `220101A_hst_corrected_20261224.csv` (§10) |
| D7 | Do not modify VEGAS's spectral normalisation | not modified; bounded comparison prepared (§7) |

## 5. Conventions

- **Band value.** The band value is the AB-equivalent mean ⟨F_ν⟩ = Σ F_ν(λᵢ) T_src T_HI T_MW (λᵢ) wᵢ.
  - Weights are R dλ/λ for photon responses and S dλ/λ² for energy responses.
  - Attenuation is applied per node, before the sum, exactly once.
- **Where each attenuation is evaluated.**
  - Source-frame dust: x = (1+z)/λ_obs[µm].
  - IGM: z_abs = λ/1215.67 − 1.
  - Milky Way: x = 1/λ_obs.
- **Integrated rows** are skipped by the scalar extinction path (tested).
- **Unknown convention.** JetFit refuses to integrate; no curve is inferred.

## 6. Response validation and photometric normalisation

**2MASS (a material defect, now corrected).** The bundled files (speclite copies of Cohen et al. 2003)
are **not** the official IPAC tables. They equal the official relative spectral response **divided by
λ**. The previous release labelled them "energy" (already multiplied by λ), which applied an extra λ
weight.

- Measured: official/bundled ∝ λ at 15 spot wavelengths, spread 0.07% (J) and 0.03% (Ks). If the
  files were the official tables themselves, the spread would be 24% and 15%.
- The convention is now photon, so the bundled curve with R dλ/λ reproduces the official response
  integrated with S dλ/λ².
- Pivots changed by +0.3%: J 12320 → 12355 Å, H 16420 → 16458 Å, Ks 21567 → 21603 Å.
- Fluxes at fixed parameters change correspondingly little (§10).

**SDSS.** The atmosphere convention was verified against the no-atmosphere curves. Airmass-1.3 ÷
no-atmosphere = T₁^1.3 to 0.14% at 3205–3480 Å and 5380–5430 Å. The bundled values were not compared
with Doi et al. Table 4 itself: the tables could not be fetched (network blocked).

To compare the bundled curves with the full official tables, supply these files to
`scripts/production/compare_response_tables.py`:

- IPAC 2MASS `sec6_4a` tables 1–3 (J, H, Ks);
- Doi et al. 2010 Table 4.

Use `--twomass-j/-h/-ks FILE` and `--doi-table4 FILE`. Without the files, the script runs the
spot-value checks.

**Absolute calibration (not established by integration accuracy).**

- JetFit's integrated value is the photon-weighted ⟨F_ν⟩, which is what an AB magnitude measures.
- `scripts/sandbox/create_input.py` converts Vega magnitudes to AB with constant offsets: U 0.79,
  B −0.09, V 0.02, R 0.21, I 0.45, J 0.91, H 1.39, K/Ks 1.85, and Breeveld's offsets for UVOT. These are
  based on the same Bessell and 2MASS systems as the canonical curves, so the conventions agree **if**
  the CSVs were built that way.
- The script can also de-redden for Milky Way extinction at an effective wavelength. Combined with
  `ebv_milky_way`, that would count the extinction twice.
- The CSVs record neither step. Confirming both, per event, is external requirement **E1**.
- A constant offset is itself an approximation for an afterglow spectrum that differs from Vega's. The
  error is typically ≲0.02–0.05 mag for optical/NIR (an estimate, not measured here).

## 7. VEGAS engine and the fork's spectrum

- **Upstream fix** `faaba870` (v2.0.8): maximum request-group drift **0.092%**, against 45.8% in 2.0.7.
  Details are in `reports/vegas208_verification/VEGAS_2.0.8_VERIFICATION.md`.
- **Fork vs official.** Dynamics and electron parameters are identical. The flux differs:
  - fork ÷ official 2.0.1 = 0.46–0.51 at optical to X-ray;
  - official 2.0.1 ÷ 2.0.8 = 1.02–1.16.
- **Where the codes differ.** Official VEGAS adds `log2_norm_ = 1/s`, so its smoothed spectrum passes
  through I_ν,max at the break. The fork's AMPy/GS02 sum does not, so its asymptotes equal the sharp
  spectrum normalised to I_ν,max.
- **No verdict.** Neither convention is asserted correct. The bounded comparison and the questions for
  the developers are in `reports/vegas208_verification/SPECTRAL_PRESCRIPTION_COMPARISON_FOR_UPSTREAM.md`.
- **Effective spectrum.** "DylanSpectrum" classes on 2.0.8 evaluate the official spectrum. The console
  prints `MODEL: configured … -> evaluates …` and a `MODEL WARNING`, and `provenance.model_identity`
  records it with `name_matches_spectrum: false`.

**090424 integrated-vs-monochromatic ΔlnL** (measured with the same seed file; walker 0 unless
stated). The three numbers measure different things:

| Configuration | Bands integrated | Host terms | Integrated − mono |
|---|---|---|---:|
| Earlier study, before the canonical curves | UVOT only | any | +0.859 (10 walkers: median \|Δ\| 1.37, max 2.02) |
| Previous report (+13.1) | UVOT + SDSS r, i | legacy: MW dims host on monochromatic rows only | +13.145 |
| This release, either consistent convention | UVOT + SDSS r, i | `intrinsic` / `observed` | **+20.855 / +20.818** |

- **The +13.1 was an artefact.** The legacy host handling was inconsistent: the Milky Way dimmed host
  light on monochromatic rows but not on integrated rows.
  - That mismatch contributed −7.67 (6683.727 vs 6676.055 for the monochromatic lnL).
  - With either consistent convention, integrating r and i contributes ≈ +20.0 and UVOT +0.86.
  - Measured check: the old integrated value 6696.872 is reproduced exactly as
    `observed`-integrated (6676.055 + 20.818).
- **10 walkers, current default:** median +15.2, range −14.0 to +20.9.
- **What this shows.** The difference comes from integrating r and i through the SDSS curves, which the
  earlier study left monochromatic. It is not a discrepancy in the UVOT integration.
- **What it does not show.** The SDSS curve is right for these data only if they are SDSS-like r, i
  in AB (E1).

## 8. Safeguards

### 8.1 Preflight and provenance

What the preflight distinguishes:

| It tells apart | How |
|---|---|
| Intentional absorption choice vs omitted setting | each setting records its origin (`config` / `default`). An explicit `none` gives a warning; an unset IGM with bands blueward of Ly-α is a production error |
| Canonical vs verified instrument response | each band records `response_assignment` (`instrument` / `canonical_approximation` / `override`), plus `response_file` and `response_file_sha256` |
| Unsupported vs implemented VEGAS option | detected from the binding signature. Each option records requested vs effective values; a `VEGAS OPTION NOT APPLIED` console line appears |
| Historical model name vs evaluated spectrum | `model_identity`, in the console and in `run_provenance.json` / `best_fit.json` |

### 8.2 Host flux convention

The historical definition is unambiguous. Commit `e6a8198d` (2025-06-11) documents the order:

1. source-frame dust on the afterglow;
2. add the host galaxy term;
3. Milky Way dust on the sum.

That is `intrinsic`. The host term is a flux density before Galactic extinction and is never dimmed by
the GRB's own dust. It is now the default (`host_flux_convention_origin = default_historical`).

- Monochromatic likelihoods are identical to historical fits (tested).
- On integrated rows, the host is dimmed by the response-averaged Milky Way transmission. The legacy
  code skipped that step, which was the inconsistency in §7.
- `observed` (host added after all attenuation) remains available.
- **Remaining check (S3).** A host prior taken from published host photometry must be in the same
  sense, i.e. corrected for Galactic extinction for `intrinsic`. Otherwise use `observed` for that event.

### 8.3 MCMC outputs on rerun and resume

Behaviour **before** this release (measured):

- A fresh emcee run reset the HDF5.
- An emcee `--resume` also reset it after burn-in (`sampler.reset()`). Earlier samples were therefore
  lost from the file, and the stored chain was only the latest production segment.
- A fresh parallel-tempering run overwrote `chain.npz` and `pt_resume_state.npz`.
- A parallel-tempering `--resume` already combined old and new samples (measured 4 + 2 = 6 steps).

**Safeguard.** Before anything is written, these files are copied to `previous_runs/<UTC>/`, with
`PRESERVED.json` recording why (resume or new run):

- `<event>_chain.h5`, `chain.npz` and `pt_resume_state.npz`;
- `best_fit.json`, `run_provenance.json` and `initial_positions.npz`.

Nothing is deleted. Tested: the archived HDF5 differs from the new one, and the archived `chain.npz`
keeps its shape. The procedure is in quick-start §3.

### 8.4 Plotting

- Importing the plotting code no longer needs the network. It falls back to the bundled pivots, and
  the cache-population command is in quick-start §2.
- Each plot is isolated, so a failing plot prints `PLOT SKIPPED`. Plotting failures cannot affect the
  chain, `best_fit.json` or the likelihood.
- Measured: the VEGAS 090424 run produced all plots.
- One pre-existing failure remains: the FireballModel corner plot (`KeyError 'theta_c'` in
  `derive_jet_energy_posterior`), now skipped and reported.

## 9. Numerical accuracy

| Comparison (measured) | Result |
|---|---|
| Compressed 16 nodes vs dense full resolution, all bands of 090424, 111228A, 050922C, 140506A (smooth VEGAS spectra) | max relative error 2.5×10⁻⁶ |
| 4, 6, 8 nodes (090424, 111228A) | ≤3.4×10⁻⁶ |
| Undeclared kinked spectra, 16 nodes, real curves (`FORENSIC_VALIDATION_REPORT.md`) | **up to 0.764%**; 204 of 1,920 cases above 0.1% |
| Models with `sharp = True` (only `boosted`) | integrated at every node |
| FireballModel (not declared sharp; smooth GS02 spectrum), 16 nodes vs full resolution at the e2e points | ≤ 1.8×10⁻⁷ (corrected 27 Dec: an earlier version of this table wrongly listed FireballModel as `sharp`) |

The smooth-spectrum result is **not** a universal guarantee. It holds for the spectra tested. A new
model with broken power laws must set `sharp = True`, or it can see errors of up to ~0.8%.

## 10. GRB validation (measured, `reports/production/e2e_validation.json`)

All evaluations are at existing initialisations (saved seed or campaign positions, or the prior's
initial guess), **not at best fits**.

Columns: ΔlnL(int) = integrated − monochromatic; ΔlnL(IGM) = Inoue − integrated, without IGM.
Ratios are per-band model flux at the middle epoch. Every event passes the production preflight.

| Event | z | Model | ΔlnL(int) | ΔlnL(IGM) | Notes |
|---|---|---|---:|---:|---|
| 090424 | 0.544 | VEGAS Dylan | +20.9 | +0.04 | UVOT + SDSS r, i (§7) |
| 111228A | 0.714 | VEGAS Dylan | +4603 | +138 | ≈450 optical rows; uvw2 mono/integrated 0.86 |
| 050922C | 2.198 | VEGAS Dylan | −33.7 | −0.10 | Rc/B/Ic through Bessell; Inoue transmits 0.994 of B |
| 140506A | 0.889 | VEGAS Dylan | −151 | +2.8 | **uvw2 mono/integrated 0.055**: with strong UV dust the integrated band is dominated by its red wing. Inoue 0.946, Trotter 0.728 of uvw2 |
| 220101A | 4.61 | FireballModel | +0.02 | −0.06 | Inoue transmits 0.36 of r, 0.62 of R; Trotter 0.50, 0.68 |
| 220101A (HST file) | 4.61 | FireballModel | +0.02 | −0.06 | F775W, F125W through WFC3. lnL differs from the original file by <10⁻⁴, because the prior point is far from the late data |
| 210905A | 6.318 | FireballModel | +0.16 | −1.31 | i transmits 0.04, Ic 0.06, z 0.45 (Inoue); NIR through 2MASS (photon) |
| 250129A | 2.151 | FireballModel | +0.48 | −0.01 | migrated config. At the prior point (E(B−V) = 0.5) mono/integrated is 0.022 for uvot-u, 0.57 for R and 1.59 for I. Inoue 0.886 of uvot-u |
| 160131A | 0.97 | FireballModel | +227 | −1.3 | g mono/integrated 0.88 |

- **Compressed vs dense integral:** largest per-band relative difference 2.5×10⁻⁶ (111228A).
Changes in integrated lnL relative to the previous JSON:

- **2MASS photon correction:**
  - 111228A +66.8 (many J/H/K rows; total lnL ≈ −1.2×10⁵ at this point);
  - 140506A −0.14;
  - 210905A +0.001.
- **Host default** (§7, §8.2): 090424 +7.7. It has no J/H/K bands.
- **Unchanged:** monochromatic values everywhere, and every event without J/H/K or host terms.

All dust and hydrogen toggles gave finite likelihoods. Inoue–Trotter differences are model
differences, not integration error.

**250129A.**

- **History.** The original config was last edited at `f5b1b94b` (2025-06-23) for
  `FireballModel(E, p, eps_b, eps_e, z, dL, rho0, k, X)`. FireballModel was later re-parameterised
  (`fe75dafa`, `9c5f8436`).
- **Diagnosis.** This was a migration problem, not a missing capability. The parameters map one-to-one
  with the same units and meaning: E→E52, rho0→n017 (number density at 10¹⁷ cm), X→hmf (hydrogen mass
  fraction), dL→dL28.
- **Check.** `check_250129A_migration.py` compares against the 2025 code. f_peak, ν_m and ν_c agree to
  ≤7×10⁻⁵. ν_a differs by up to 52% below 5×10¹⁰ Hz near the ν_a ≈ ν_m crossing, from a later
  self-absorption change; 250129A has no radio rows.
- **Files.** The migrated file is `parameters_migrated_20261224.toml`; the original is unchanged.

**220101A HST.**

- Only the two HST points changed: F775W at 36.97 d and F125W at 37.04 d. They now use the WFC3 curves,
  with CalGroup set to `i_offset` / `J_offset`, and their exact generic i/J duplicates are excluded.
- The other 23 i/J rows are untouched.
- At the prior point, the model flux through HST is +7.6% (F775W vs SDSS i) and +9.5% (F125W vs 2MASS J).
- Fitting calibration offsets is optional (S4). See `HST_CORRECTION_20261224.md`.

## 11. MCMC smoke tests (measured; workflow checks, not convergence)

| Run | Result |
|---|---|
| 090424 Trotter config, emcee 68 walkers, `--production`, canonical + Inoue, with plots (3.13) | finished; console model identity; provenance records the unapplied smoothing; all plots produced |
| 090424 `--resume` and rerun | earlier outputs archived in `previous_runs/` |
| 220101A, parallel tempering 3×40 and emcee (3.12 and 3.13) | finished; checkpoint and resume OK |

## 12. Performance (measured, one core)

| Event | Mono | Integrated (16 nodes) | Selective | Dense |
|---|---:|---:|---:|---:|
| 090424 | 0.13 s | 0.45 s | 0.35 s | 5.6 s |
| 111228A | 1.1 s | 5.6 s | 2.8 s | — |
| FireballModel events | ≤0.03 s | ≤0.03 s | — | — |

## 13. Tests (measured on the final tree)

| Suite | Python 3.12.3 (clean install) | Python 3.13.18 |
|---|---|---|
| `scripts/production/verify_production.py` | **30/30 checks passed** | **30/30 checks passed** |
| `RUN_TESTS.sh` | — | 27/27 files pass |
| `pytest test/` (standalone scripts excluded, as before) | 290 passed, 3 failed, 4 errors, 2 skipped | 291 passed, 3 failed, 4 errors, 1 skipped |
| `test_production_infrastructure.py` | 27 tests pass (included above) | 27 |

`test_bessell_table2_primary_source` reports 5 UNAVAILABLE, because it looks for SVO XML files. The bundled
Bessell curves are checked against Table 2 in `test_production_infrastructure` instead.

**The `pytest` failures are pre-existing.** All 7 fail identically on `jonathan-mac-version` @ `534fa384`.

- Failures:
  - `test_values::test_from_csv` (CSV column format);
  - `test_vdh_wind` and `test_absorption_frequency_amc` (characteristic-model numerics outside the
    fitting path).
- Collection errors:
  - `test_priors` imports a non-existent `PowerLawPrior`;
  - `test_original_jetfit` needs `jetfit.core.defns`;
  - `test_jetsimpy` needs `jetsimpy`;
  - `test_spectral_flux` needs `scienceplots`.

The previous report's 6 errors included two network errors at import of the plotting code
(`test_hydrogen_absorption_campaign`, `test_plot_extinction`). These are gone now that the import is
offline-safe.

## 14. Known limitations

- Canonical responses are approximations for unknown instruments. The full-table comparison with
  IPAC/Doi is pending (spot checks pass).
- Trotter IGM is a central relation without scatter. It is extrapolated below z_abs ≈ 2 and has a 2.2%
  step at z_abs = 0.
- Lateral spreading shows a 0.12–0.15% grouping residual. No configuration in this branch's e2e or smoke
  set uses spreading, but the team's `campaigns/sycamore_wave_v2_vegas208` has 16 configs with
  `lateral_spreading = true` (corrected 27 Dec).
- "DylanSpectrum" models evaluate the official spectrum. The unapplied smoothing affects X-ray by ≤2.2%
  at z = 0.54 and by ≤12% in early X-ray at z ≈ 6. `cmb_cooling` is unavailable (≤0.03%).
- Undeclared kinked spectra: up to 0.76% (§9).
- An emcee resume keeps only the latest segment in the HDF5. Earlier segments are archived, not merged.
- The FireballModel corner plot fails (pre-existing; isolated).
- Verified on Linux only.

## 15. Remaining decisions, clarifications and external requirements

**Scientific clarifications** (numbering aligned on 27 Dec with
`reports/ETHAN_RESEARCH_IMPLEMENTATION_AND_VALIDATION_REPORT.md` §16, which expands each item):

- **S1 — Spectral normalisation.** Which convention is intended for VEGAS fits: the official smoothed
  peak, or the sharp-asymptote/AMPy one? Raise with the developers using the comparison document. Until
  then, 2.0.8 fits are not comparable with fork-based results.
- **S2 — Data preparation, per event.** AB conversion, Milky Way de-reddening, photometric system,
  recoverable instrument (needs E1).
- **S3 — Host priors.** Where a host prior comes from published photometry, confirm it is
  Galactic-extinction-corrected (`intrinsic`, the default) or set `observed` for that event. This is a
  data-level check, not a code decision.
- **S4 — 220101A.** Adopt the corrected file? Fit the HST calibration offsets (σ 0.03 / 0.04)?
- **S5 — Source Lyman limit with Inoue.** The Inoue IGM applies only intervening Lyman-continuum
  opacity. With host H I off, flux emitted blueward of rest 911.8 Å is not removed (Trotter assumes total
  absorption): 24% of 140506A UVW2 at its seed (`reports/production/lyman_limit_share_20261227.py`).
  Decide whether to impose it, e.g. via the Trotter host model.

**External requirements:**

- **E1 — Data provenance, per event.** Confirm AB conversion and Milky Way de-reddening status.
- **E2 — Historical fits.** Provide the Lyra fits (`reports/production/LYRA_FILES_NEEDED.md`).
- **E3 — Official tables.** Supply the IPAC 2MASS tables and Doi Table 4 for the full comparison.
- **E4 — Other platforms.** Run `verify_production.py` once on Windows and macOS arm64.
- **E5 — Push.** Push the branch (needs GitHub credentials).

**Already decided (no action):** D1–D7 (§4). Trotter scatter is deferred until after the first production
fits.

## 16. Release instructions

1. Push the branch (commands are in the handoff).
2. Install `requirements-production.txt` on Python 3.12 or 3.13.
3. Run `python scripts/production/verify_production.py`. It must report 30/30.
4. Run fits with `--bandpass-integration verified --generic-filter-policy canonical
   --igm-absorption-model inoue2014 --production` (quick-start §3).
