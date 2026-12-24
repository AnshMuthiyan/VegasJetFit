# JetFit bootcamp quick-start: filter integration, dust and hydrogen absorption

Branch `ethan/production-filter-vegas208`. This page is enough to start a valid fit; details are in
`reports/production/PRODUCTION_RELEASE_REPORT.md`.

## 1. Install

Python **3.11–3.13** (tested: 3.13.18 on Linux). VegasAfterglow 2.0.8 needs numpy ≥ 2, so the old Windows
`.venv` (Python 3.9, numpy 1.23) cannot be used.

```bash
git fetch origin
git switch ethan/production-filter-vegas208
python3.13 -m venv .venv_prod
source .venv_prod/bin/activate            # Windows: .venv_prod\Scripts\activate
pip install -r requirements-production.txt
```

Run fits from the repository root, never from inside `external/VegasAfterglow`: Python would import
the vendored source tree instead of the installed engine.

## 2. Verify the installation (≈2 minutes)

```bash
python -c "from jetfit.core.runtime import vegas_runtime as v; import json; print(json.dumps(v(), indent=1))"
python scripts/vegas208_verification/reproduce_vegas_time_grid.py --expected-version 2.0.8   # must print PASS
python -m pytest test/core/test_production_infrastructure.py -q                              # 21 passed
bash RUN_TESTS.sh .                                                                          # 27 files passed
```

On Linux x86-64 with the PyPI wheel the native SHA-256 is
`4bb8551a1ce68cdc36ccc760f888c714da1271f098f6e9d94e2273fb5a44127a`. Other platforms have a different
checksum; version 2.0.8 and the reproducer PASS are what matter.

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

`--production` runs the strict preflight and **refuses to start** if anything would silently compute
the wrong physics (section 6). Without it the run proceeds as a legacy/exploratory run and records that.

## 4. Choosing the physics (model TOML keys, or the matching command-line flags)

| Setting | TOML key | Values | Recommendation |
|---|---|---|---|
| Filter integration | flag `--bandpass-integration` | `none`, `verified` | `verified` for production |
| Generic labels (g, r, R, Ic, J…) | `generic_filter_policy` / `--generic-filter-policy` | `none` (monochromatic), `canonical` | `canonical` (SDSS 2.5 m / Bessell 1990 / 2MASS) |
| Per-label override | `[filter_overrides]` table, e.g. `i = "hst-wfc3-uvis2-f775w"` | any registered response | when the instrument is known |
| Selective 3.3 µm⁻¹ shortcut | env `JETFIT_BANDPASS_SELECTIVE=1` | off (default) / on | leave off (integrate-all is the baseline) |
| Source dust | `source_extinction_model` | `trotter2011`, `ccm89` | as in your config |
| IGM H I | `igm_absorption_model` / `--igm-absorption-model` | `none`, `inoue2014`, `trotter2011` | `inoue2014` (decision D1) |
| Host H I (DLA + Lyman limit) | `host_hi_absorption_model` + `[[absorption]] nhi_host` (log cm⁻²) | `none`, `trotter2011` | only with a column-density prior |
| Host galaxy flux terms | `host_flux_convention` | `observed`, `intrinsic` | must be set when `[[host]]` terms exist (decision D5) |

Lyman-limit cut: there is no separate switch. It is part of the IGM models (Trotter: zero below the source
Lyman limit; Inoue: Lyman-continuum opacity) and of the Trotter host model. With `igm_absorption_model =
'none'`, production refuses any configuration whose bands reach blueward of observed Ly-α, unless you
write `igm_absorption_model = 'none'` explicitly. An explicit `none` is treated as an intentional choice
and is reported as a warning.

## 5. Response curves available

| Family | Labels in data | Kind |
|---|---|---|
| Swift/UVOT (CALDB ARFs) | `uvot-v, uvot-b, uvot-u, uvw1, uvm2, uvw2` | instrument |
| HST/WFC3 | `F775W, F125W` | instrument |
| SDSS 2.5 m (Doi+2010, airmass 1.3) | generic `u g r i z` | canonical approximation |
| Bessell 1990 (Johnson–Cousins) | generic `B V R/Rc I/Ic` | canonical approximation |
| 2MASS (Cohen+2003) | generic `J H K/Ks` | canonical approximation |

Not available: UVOT White; upper-case `U` (Bessell's only U passband includes the atmosphere and is for
U−B colours). Radio labels (`K` at 22 GHz, `W`, `Ka`…) are always monochromatic. Full per-event table:
`reports/production/filter_inventory.csv`.

## 6. Check that a fit used the physics you intended

Each run writes `run_provenance.json` before sampling and adds the same information to `best_fit.json`.
Check:

- `run_class` is `production`.
- `provenance.vegas.version` is `2.0.8`, with the native path and SHA-256.
- `provenance.jetfit.commit`.
- `photometry.band_treatment`: for every band, `integrated` or `monochromatic`, the response used,
  `response_assignment` (`instrument` / `canonical_approximation` / `override`) and its convention.
- `photometry.igm_absorption_model`, `host_hi_absorption_model`, `host_flux_convention` and
  `generic_filter_policy`.
- `provenance.vegas_radiation_options`: whether `smooth_fast_to_slow_transition` or `cmb_cooling` was
  requested but not applied.

## 7. Warnings and errors that need attention

- `PreflightError` (production only) names exactly what is missing: a band with no response, a
  catalogue frequency that does not match the assigned response, a missing IGM choice, an unset host
  convention, a non-finite model at the starting point, or deprecated per-filter Trotter parameters.
- `VegasOptionWarning`: the model asked for `smooth_fast_to_slow_transition=True` (all "DylanSpectrum"
  models do) or `cmb_cooling`, and VegasAfterglow 2.0.8 does not implement it. The setting is not applied.
  The effect is ≤2% on X-ray at z ≈ 0.5, but up to ~12% on early X-ray at z ≈ 6.
- `PREFLIGHT WARNING … canonical …`: expected. It means the band uses a standard-system approximation,
  not the observing instrument.

## 8. What has actually been tested

All on Linux with VegasAfterglow 2.0.8:

- Short real MCMC runs:
  - 090424 Trotter config (VEGAS model, emcee, 68 walkers, resume tested);
  - 220101A (FireballModel, parallel tempering, 3 temperatures, checkpoint and resume tested).
- Fixed-parameter likelihood evaluations through every dust and hydrogen combination, for 090424,
  111228A, 050922C, 140506A, 160131A, 220101A and 210905A.

Not tested here:

- the plotting step: it downloads synphot filter files from `ssb.stsci.edu` on first use, which this
  build environment could not reach;
- Windows and macOS.

GRB 250129A's `parameters.toml` does **not** load with the current FireballModel (it uses parameters
`E` and `X`). Fix that config before fitting 250129A.

Fits made with the old vendored fork are about 2× fainter than VegasAfterglow 2.0.8 at the same
parameters (`reports/vegas208_verification/FORK_VS_VEGAS208_NOTE.md`). Compare new fits only with fits
made on 2.0.8.
