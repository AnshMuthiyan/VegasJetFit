# JetFit bootcamp quick-start: filter integration, dust and hydrogen absorption

Branch `ethan/production-filter-vegas208`. This page is enough to start a valid fit; details are in
`reports/production/PRODUCTION_RELEASE_REPORT.md`.

## 1. Install

| Environment | Status |
|---|---|
| Linux x86-64, CPython 3.12 and 3.13 | **verified**: clean install from the pins, `verify_production.py` 30/30 |
| Windows x64, macOS arm64, CPython 3.12/3.13 | supported: every pin has a wheel or is pure Python; **not executed** |
| macOS Intel | not installable as pinned (no numba 0.68.1 wheel) |
| Python ≤ 3.11, or the old Windows `.venv` (3.9) | not supported (numpy 2.5.5 needs ≥ 3.12) |

```bash
git fetch origin
git switch ethan/production-filter-vegas208
python3.13 -m venv .venv_prod             # or python3.12
source .venv_prod/bin/activate            # Windows: .venv_prod\Scripts\activate
python -m pip install -r requirements-production.txt
```

Run fits from the repository root, never from inside `external/VegasAfterglow`: Python would import
the vendored source tree instead of the installed engine.

## 2. Verify the installation (3–5 minutes, any OS, no network)

```bash
python scripts/production/verify_production.py
```

It checks the VegasAfterglow identity and runs the time-grid reproducer (must PASS). It also runs the
production tests and the 27 attenuation and filter-integration suites. The last line must read
`30/30 checks passed`. None of these import the plotting code.

On Linux x86-64 with the PyPI wheel, the native SHA-256 is
`4bb8551a1ce68cdc36ccc760f888c714da1271f098f6e9d94e2273fb5a44127a` (cp313) or `0358e6be…` (cp312).
Other platforms have different checksums; what matters is version 2.0.8 and a PASS from the reproducer.

**Full `pytest test/`** also collects older, unrelated tests. With these pins it reports:

- **3 failures:** `test_values::test_from_csv`, `test_basemodels::test_vdh_wind` and
  `test_models::test_absorption_frequency_amc`.
- **4 collection errors:**
  - `test_priors`: imports a `PowerLawPrior` that does not exist;
  - `test_jetsimpy`: needs `jetsimpy`;
  - `test_original_jetfit`: needs `jetfit.core.defns`;
  - `test_spectral_flux`: needs `scienceplots`.

All seven also fail on the team base `jonathan-mac-version` (534fa384). They are listed, not fixed.

- To run only production-critical tests, use `verify_production.py`.
- To run pytest without the optional packages, add
  `--ignore=test/models/test_jetsimpy.py --ignore=test/models/test_spectral_flux.py`.

**Plotting** (optional, after a fit) uses synphot's standard Johnson/Bessell curves for marker positions.
It works offline because it falls back to the bundled pivots, with a warning. To use synphot's own
curves, populate its cache once while online:

```bash
python -c "from synphot import SpectralElement as S; [S.from_filter(f) for f in ('johnson_u','johnson_b','johnson_v','johnson_r','johnson_i','bessel_j','bessel_h','bessel_k','cousins_r','cousins_i')]"
```

A failing plot prints `PLOT SKIPPED -- …` and never affects the chain, `best_fit.json` or the
likelihood.

## 3. A production fit

```bash
python -m jetfit.run --event 090424 \
  --obs   run_configs/bandpass_integration/090424_trotter/obs.csv \
  --model run_configs/bandpass_integration/090424_trotter/model.toml \
  --mcmc  run_configs/bandpass_integration/mcmc_5temp_25x100.toml \
  --results jetfit/results/090424_trotter_prod_v1 \
  --bandpass-integration verified --generic-filter-policy canonical \
  --igm-absorption-model inoue2014 --production
```

`--production` runs the strict preflight. It **refuses to start** if anything would silently compute the
wrong physics (sections 6–7). Without it the run proceeds as a legacy/exploratory run and records that.

### Re-running into an existing results folder

Before a run writes anything, it copies these files into `previous_runs/<UTC time>/` and records why
(`PRESERVED.json`): the existing chain (`<event>_chain.h5` or `chain.npz`), `pt_resume_state.npz`,
`best_fit.json`, `run_provenance.json` and `initial_positions.npz`.

What a resume keeps:

| Sampler | Fresh run into a used folder | `--resume` |
|---|---|---|
| emcee (HDF5) | old chain archived, new chain starts empty | old chain archived; the new HDF5 holds **only the new production segment** (burn-in is reset) |
| parallel tempering | old `chain.npz` archived | new `chain.npz` = earlier samples **+** new samples |

To combine emcee segments, concatenate the archived and new chains yourself, after checking that the
model and data files are unchanged in both `run_provenance.json` files. Nothing is ever deleted
automatically. Remove `previous_runs/` yourself when you no longer need it.

## 4. Choosing the physics (model TOML keys, or the matching command-line flags)

| Setting | TOML key | Values | Recommendation |
|---|---|---|---|
| Filter integration | flag `--bandpass-integration` | `none`, `verified` | `verified` for production (integrate-all) |
| Generic labels (g, r, R, Ic, J…) | `generic_filter_policy` / `--generic-filter-policy` | `none` (monochromatic), `canonical` | `canonical` (SDSS 2.5 m / Bessell 1990 / 2MASS) |
| Per-label override | `[filter_overrides]` table, e.g. `i = "hst-wfc3-uvis2-f775w"` | any registered response | when the instrument is known |
| Selective 3.3 µm⁻¹ shortcut | env `JETFIT_BANDPASS_SELECTIVE=1` | off (default) / on | leave off; it is an optimisation only |
| Source dust | `source_extinction_model` | `trotter2011`, `ccm89` | as in your config |
| IGM H I | `igm_absorption_model` / `--igm-absorption-model` | `none`, `inoue2014`, `trotter2011` | `inoue2014`; `trotter2011` (continuous central relation) is the alternative |
| Host H I (DLA + Lyman limit) | `host_hi_absorption_model` + `[[absorption]] nhi_host` (log cm⁻²) | `none`, `trotter2011` | only with a column-density prior |
| Host galaxy flux terms | `host_flux_convention` | `intrinsic` (default), `observed` | see below |

- **Host flux.** `intrinsic` is how JetFit has always applied host terms: source dust, then host
  flux, then Milky Way dust (commit e6a8198d). Monochromatic likelihoods are therefore unchanged from
  older fits. `observed` adds the host after all attenuation. When `[[host]]` terms exist and the key is
  not set, the preflight prints a warning naming the default. It does not refuse.
- **Lyman-limit cut.** There is no separate switch. The cut is part of the IGM models (Trotter: zero
  below the source Lyman limit; Inoue: Lyman-continuum opacity) and of the Trotter host model.
  **Inoue alone does not remove flux emitted blueward of the source Lyman limit.** At the 140506A seed
  that is 24% of the UVW2 band flux. Whether to impose it is open decision S5.
- **Missing IGM choice.** With the IGM model unset, production refuses any band that reaches blueward of
  observed Ly-α. Writing `igm_absorption_model = 'none'` explicitly is accepted as an intentional choice
  and reported as a warning.
- Trotter's sight-line scatter is not implemented (deferred until after the first production fits).

## 5. Response curves available

| Family | Labels in data | Kind |
|---|---|---|
| Swift/UVOT (CALDB ARFs) | `uvot-v, uvot-b, uvot-u, uvw1, uvm2, uvw2` | instrument |
| HST/WFC3 | `F775W, F125W` | instrument |
| SDSS 2.5 m (Doi+2010, airmass 1.3) | generic `u g r i z` | canonical approximation |
| Bessell 1990 (Johnson–Cousins) | generic `B V R/Rc I/Ic` | canonical approximation |
| 2MASS (Cohen+2003, photon-counting RSR) | generic `J H K/Ks` | canonical approximation |

- **Not available:**
  - UVOT White;
  - upper-case `U`: Bessell's only U passband includes the atmosphere and is meant for U−B colours.
- **Radio labels** (`K` at 22 GHz, `W`, `Ka`…) are always monochromatic.
- **Per-event table:** `reports/production/filter_inventory.csv`.
- **Canonical curves:** their sources and checks are in
  `jetfit/resources/filters/CANONICAL_RESPONSES.md`. To compare them with the official IPAC or Doi
  tables, run `python scripts/production/compare_response_tables.py` (add `--twomass-j FILE` etc.
  for the full tables).

**Absolute calibration.** An accurate integral does not by itself make the absolute photometry right.
JetFit's integrated model is the photon-weighted ⟨F_ν⟩, which is what an **AB** magnitude measures. The
repository's data pipeline converts Vega magnitudes to AB with constant offsets based on the same
Bessell and 2MASS systems. The CSVs do not record whether each event went through that conversion, or
whether Milky Way extinction was already removed (which would double-count `ebv_milky_way`). Confirm
both for each event with whoever built the CSV.

## 6. Check that a fit used the physics you intended

At start-up the console prints:

```
MODEL: configured VEGASDylanSpectrumGaussian -> evaluates official VegasAfterglow 2.0.8 synchrotron spectrum (...)
MODEL WARNING: the configured class name does not describe the spectrum ...
VEGAS OPTION NOT APPLIED: smooth_fast_to_slow_transition=[True] requested; ...
```

All "DylanSpectrum" classes evaluate the **official** 2.0.8 spectrum. The fork's AMPy/Dutton spectrum
is not available in 2.0.8.

Each run writes `run_provenance.json` before sampling and adds the same information to `best_fit.json`.
Check:

- `run_class` is `production`.
- `provenance.vegas.version` is `2.0.8`, with the native path and SHA-256.
- `provenance.jetfit.commit`.
- `provenance.model_identity`: the configured class, the spectrum evaluated and `name_matches_spectrum`.
- `photometry.band_treatment`, for every band:
  - `integrated` or `monochromatic`;
  - the response used, with `response_file` and `response_file_sha256`;
  - `response_assignment` (`instrument` / `canonical_approximation` / `override`) and the convention.
- `photometry.igm_absorption_model`, `host_hi_absorption_model`, `host_flux_convention` (and its
  origin) and `generic_filter_policy`.
- `provenance.vegas_radiation_options`: whether `smooth_fast_to_slow_transition` or `cmb_cooling` was
  requested but not applied.

## 7. Warnings and errors that need attention

- **`PreflightError`** (production only) names exactly what is missing:
  - a band with no response;
  - a catalogue frequency that does not match the assigned response;
  - a missing IGM choice;
  - a non-finite model at the starting point;
  - deprecated per-filter Trotter parameters.
- **`VegasOptionWarning` / `VEGAS OPTION NOT APPLIED`**: the model asked for
  `smooth_fast_to_slow_transition=True` (all "DylanSpectrum" models do) or `cmb_cooling`, and
  VegasAfterglow 2.0.8 does not implement it, so the setting is not applied. In the fork the option
  changed fluxes by ≤2% at z ≈ 0.5 and up to ~12% in early X-ray at z ≈ 6.
- **`PREFLIGHT WARNING … canonical …`**: expected. The band uses a standard-system approximation, not
  the observing instrument.
- **`PREFLIGHT WARNING … host_flux_convention not set`**: the historical `intrinsic` order is being used.

## 8. Event-specific files

- **GRB 250129A.**
  - Use `jetfit/resources/grbs/250129A/parameters_migrated_20261224.toml`. The original
    `parameters.toml` was written for the 2025 `FireballModel(E, …, rho0, X)` and is kept unchanged.
  - The migration is a pure rename (`E→E52`, `rho0→n017`, `X→hmf`, `dL→dL28`; same units and meaning).
    `scripts/production/check_250129A_migration.py` checks it against the 2025 code.
- **GRB 220101A.**
  - `220101A_hst_corrected_20261224.csv` assigns the two HST points (F775W at 36.97 d, F125W at 37.04 d)
    to the WFC3 curves and drops their exact generic duplicates. No other row changes.
  - See `HST_CORRECTION_20261224.md`, including the optional HST calibration offsets (a team decision).

## 9. What has actually been tested

On Linux with VegasAfterglow 2.0.8:

- **Short real MCMC runs:**
  - 090424 Trotter config (VEGAS model, emcee, 68 walkers, resume and plots tested);
  - 220101A (FireballModel, parallel tempering and emcee, checkpoint and resume, on 3.12 and 3.13).
- **Fixed-parameter likelihood evaluations** through every dust and hydrogen combination, for:
  - 090424, 111228A, 050922C, 140506A, 160131A and 210905A;
  - 220101A, including the HST-corrected file;
  - 250129A (migrated config).

**Smooth-spectrum validation is not universal.** The compressed 16-node integration agrees with the
dense integral to 2.5×10⁻⁶ for the smooth VEGAS spectra tested. For spectra with a kink that the model
does **not** declare `sharp = True`, it errs by up to 0.76%: 204 of 1,920 cases exceeded 0.1%
(`FORENSIC_VALIDATION_REPORT.md`). Only models with `sharp = True` (currently `boosted`) are integrated at
full resolution. FireballModel is not declared sharp; at the e2e points its 16-node and full-resolution
band values agree to ≤ 1.8×10⁻⁷. A new model with broken power laws must set `sharp = True`.

**Compare like with like.** Fits made with the old vendored fork are about 2× fainter than
VegasAfterglow 2.0.8 at the same parameters. The two codes use different conventions for normalising
the smoothed spectrum, and neither is asserted correct
(`reports/vegas208_verification/SPECTRAL_PRESCRIPTION_COMPARISON_FOR_UPSTREAM.md`). Compare new fits
only with fits made on 2.0.8.
