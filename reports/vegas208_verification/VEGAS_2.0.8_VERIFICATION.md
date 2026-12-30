# VEGAS 2.0.8 time-grid fix: verification for JetFit

23 December 2026. Branch `ethan/production-filter-vegas208` (local; not pushed), built on team branch
`codex/vegas208-wall-reproduction-20261201` @ `0254add1` merged with `jonathan-mac-version` @ `534fa384`.
Raw outputs are in `results/` next to this file.

## Conclusion

The request-grouping defect is fixed in official VegasAfterglow 2.0.8, on every path the team found it on,
including the per-angle (`isotropic=False`) and genuinely angular media that 2.0.7 still failed. Through the real
JetFit 090424 model path the as-is versus early-anchor likelihood difference fell from about 105-150 to at most
0.13 (10 walkers), and no row's flux changes by more than 1%.

Switching engines changes 090424 predictions far more than the time-grid fix does. At fixed saved
parameters, official 2.0.8 is about twice as bright as the vendored fork in UVOT and X-ray bands, and lnL
falls by about 3,500 (median; range 400-5,600). This is upstream physics changes between 2.0.1 and 2.0.8 plus fork-specific
modifications, not the grid fix. Fits made with the fork need refitting before any comparison; their
parameters are not transferable.

## 1. The upstream repair

- Commit `faaba870` (2026-11-25), "grid: start each shared theta row for its farthest azimuth so off-axis
  early-time flux is complete"; first released in tag **v2.0.8** (`74a897dc`, same day). Credits Ethan Nipper and
  Jonathan Keohane. It sets `cos_phi = -1` when a theta row is shared by all azimuths (`scan_time_bounds`), so
  each row starts for its farthest azimuth, and fixes a banded-grid start offset. Adds
  `tests/python/test_time_grid_coverage.py`.
- Later master commits (to `33b12a64`, 2026-12-17) touch only the fitter and CI.

## 2. Runtime used here (pinned)

| Item | Value |
|---|---|
| Python | CPython 3.13.18, `/home/claude/venv208/bin/python` (isolated venv) |
| VegasAfterglow | 2.0.8 from PyPI wheel `vegasafterglow-2.0.8-cp313-cp313-manylinux_2_27_x86_64.manylinux_2_28_x86_64.whl` (SHA-256 `e9008105…cf`) |
| Python package | `venv208/lib/python3.13/site-packages/VegasAfterglow/__init__.py` |
| Native extension | `…/site-packages/VegasAfterglow/VegasAfterglowC.cpython-313-x86_64-linux-gnu.so` |
| Native SHA-256 | `4bb8551a1ce68cdc36ccc760f888c714da1271f098f6e9d94e2273fb5a44127a` — identical to the x86-64 2.0.8 pin in `campaigns/spheroid_wall_vegas208/README.md` |
| NumPy / SciPy | 2.5.5 / 1.18.1 |
| Numerical settings | resolutions from each config (090424: 0.15, 0.5, 15); `rtol` default; `axisymmetric=True` |

JetFit imports this module: every JSON in `results/` records the module and native paths it actually loaded.
Package and native extension come from the same site-packages directory (the Lyra ambiguity, package from
`external/` but binary from `.venv`, does not arise). Warning found while doing this: running Python with the
working directory inside a VegasAfterglow source tree silently shadows the installed package. Run fits from the
repository root, never from `external/VegasAfterglow`.

Comparison builds (source, this machine, GCC 13.3, Release, pybind11 2.13.6):
official v2.0.7 (`6b250a7c…`) and the repository's vendored fork `external/VegasAfterglow` (`9ad0fa40…`).
The 2.0.7 build reproduces the archived official-wheel reproducer to 1e-5 (36.7976% vs 36.797526%).
The vendored fork reproduces the archived **Lyra** 25-case matrix to every printed digit (e.g. 36.8224%,
45.5045%, 69.1692%), which is good evidence that Lyra's unidentified `0.0.0` binary behaves as this fork.

## 3. Standalone regression matrix (no JetFit)

`scripts/vegas208_verification/test_upstream_time_grid.py` is the team's 25-case matrix, unchanged in fixture and
request groups, plus 22 extended cases (`--extended`): per-angle variants of top-hat, Gaussian and viewing-angle
cases; far off-axis built-in ISM/wind; laterally spreading jets; five frequencies in one request; time
resolutions 5-60. All runs use a fresh `Model` per request and reversed group order. Metric: largest drift of
the six request groups from the 0.1%-time anchor.

| Case group | Lyra (archived) | 2.0.7 | 2.0.8 radiative | 2.0.8 adiabatic |
|---|---:|---:|---:|---:|
| Per-angle saved density | 36.82% | 36.81% | 0.0059% | 0.0030% |
| Genuinely angular medium | 36.81% | 36.80% | 0.0041% | 0.0029% |
| Angular medium, off-axis top-hat | 45.50% | 45.83% | 0.0017% | 0.0048% |
| Per-angle, θv = θc / 2θc | — | 47.13% / 67.67% | 0.064% / 0.0015% | 0.067% / 0.0009% |
| Isotropic saved density | 36.82% | 0.066% | 0.066% | 0.068% |
| All 25 original cases, max | 69.17% | 45.83% | **0.092%** (epoch 100 s) | 0.091% |
| Extended, max | — | 67.67% | **0.15%** (spreading jet) | 0.15% |

Zero exceptions in all 2.0.8 runs (47 + 47 cases). Full table: `results/matrix_comparison.txt`.
The adapted reproducer (`reproduce_vegas_time_grid.py --expected-version 2.0.8`) reports PASS: pair deficits
-0.0041%, -0.0059%, -0.0079% (archived 2.0.7: 36.80%, 36.81%, -0.0078%). Its old hard `== "2.0.7"` guard is now an option.

Residuals:
- At configured time resolution 15 the remaining drift is time discretization: it falls to ≤0.001% at
  resolution 60 and 120.
- **Laterally spreading jets** keep a 0.12-0.15% request dependence that does **not** fall with time
  resolution (15/30/60 give 0.150/0.150/0.151% for a top-hat at θv = θc/2). It exceeds the 0.1% integration
  target but is two orders below the old defect. JetFit production configs do not enable spreading; if the
  team adopts spreading this should go upstream.

## 4. JetFit model path, GRB 090424 (Trotter config, real observations)

`grouping_invariance.py`, walkers 0-2 of the saved cold seed, a fresh afterglow object per grouping, 102
spectral rows. Max |ΔF/F| relative to one full-array call:

| Grouping | res (0.15,0.5,15) | (0.3,1,15) | (0.15,0.5,60) |
|---|---:|---:|---:|
| one call per filter | 2.6e-4 | 2.2e-4 | 3.4e-6 |
| every row alone | 1.3e-3 | 1.3e-3 | 1.4e-5 |
| plus earlier time | 1.3e-4 | 1.0e-4 | 2.8e-6 |
| plus later time | 1.5e-4 | 1.1e-4 | 1.8e-6 |
| plus 25 unrelated times | 6.2e-6 | 5.3e-6 | 3.3e-7 |
| bands in reverse order | 0 | 0 | 0 |

VegasAfterglow 2.0.8 rejects unsorted times (`ValueError`), so order cannot silently change results; JetFit's
band path passes ascending times. The per-filter grouping used by bandpass integration is ≤2.6e-4, inside the
0.1% target; single-row requests reach 1.3e-3 at the configured time resolution and converge with resolution.

Likelihood (10 walkers, full calibrated likelihood, 16 response nodes):

| Comparison | fork (Oct 2026) | 2.0.8 |
|---|---:|---:|
| Integration on: as-is vs anchored, max / median abs ΔlnL | 151 / 104 | **0.131 / 0.015** |
| Integration off: as-is vs anchored | 148 | 0.131 |
| Rows with >1% flux change | 424 of 607 | **0 of 607** |
| Integrated vs monochromatic, as-is, max / median abs ΔlnL | 6.6 | 2.02 / 1.37 |
| Integrated vs monochromatic, anchored | 1.0 | 2.02 / 1.37 |

With 2.0.8 the as-is and anchored integration effects agree, so the filter-integration likelihood effect at
these seeds is about 1.4 (median) to 2.0 (max). The earlier 6.6 was inflated by the grid defect. The 2.0.8
value differs from the fork's anchored 1.0 because the engines predict different spectra (section 5).

## 5. Separating engine changes from our attenuation/filter work (090424, 10 walkers)

The same filter/attenuation code runs on both sides: the filter implementation in `jonathan-mac-version` and
in the merged branch is identical; the merge adds only the team's 2.0.8 adapter.

| Configuration | Engine | JetFit code | lnL median [range] |
|---|---|---|---:|
| Historical baseline | vendored fork | `jonathan-mac-version` | 11908.4 [11903.9, 11920.4] |
| Same, early-anchor diagnostic | vendored fork | `jonathan-mac-version` | 11803.0 [11759.3, 11824.1] |
| Final | official 2.0.8 | merged branch | 8338.7 [6123.6, 11407.6] |

- Time-grid defect at these seeds: anchoring lowers the fork's lnL by 104 (median; 81 to 151). The archived 100-seed survey gave −113 (anchored minus original).
- Everything else that changed with the engine (2.0.8 minus anchored fork): −3,469 (median; −5,636 to −416). At fixed parameters,
  2.0.8 flux ÷ anchored-fork flux − 1 has median +0.81 to +0.89 in UVOT bands and +0.89 in X-ray (range
  −0.22 to +1.06), near 0 in i and r. A standalone check with identical inputs and no JetFit code gives 2.0.7
  = 2.0.8 ≈ 1.97 × fork in optical and X-ray. Upstream lists several physics corrections after 2.0.1 (cooling
  break 8π error, spectral smoothing reverted, wind start state, SSC). The fork's
  `smooth_fast_to_slow_transition` changes fluxes by <0.3% and is not the cause.
- **The "previous JetFit" adapter cannot run on 2.0.8 unchanged**: 2.0.8 requires `Medium(rho, isotropic)`
  and its `Radiation` has no `cmb_cooling` or `smooth_fast_to_slow_transition`. So the engine-only cell of
  the requested matrix is the merged branch's adapter on 2.0.8 with our filter code unchanged.
- These are fixed-parameter likelihood changes, not parameter shifts. The seeds were fitted with the fork, so
  a large drop is expected; only refits measure astrophysical consequences.

## 6. Adapter compatibility (team branch, now in the merged branch)

`jetfit/models/powerlawVegas.py` on the 2.0.8 line:
- sets `isotropic=True` for the radial power-law medium (correct: the density depends on r only; 2.0.8
  cross-checks the declaration on an angular probe grid). The spheroid-wall models declare `isotropic=False`
  (correct, angular). With the fix both paths are grouping-stable.
- **drops `cmb_cooling` and `smooth_fast_to_slow_transition` without warning when the version is 2.0.7 or
  2.0.8.** The Dylan-spectrum models default `smooth_fast_to_slow_transition=True`, and their docstring still says
  the compiled runtime applies the AMPy smoothing. On 2.0.8 that setting is ignored. Effect measured <0.3% on the
  090424 fixture, but run metadata does not currently show it was ignored. Recommended: record and warn
  (decision listed below).
- Version test is an exact string match (`not in ('2.0.7','2.0.8')`): a future 2.0.9 would pass the removed
  keywords and raise `TypeError`. Safer to test for the keyword's presence.

## 7. Archive findings: still applicable vs superseded

| Finding (archive) | Status |
|---|---|
| 2.0.7 per-angle/angular media request dependence up to 45.8% | Superseded by 2.0.8 (≤0.064% here) |
| One-line global-start ablation | Diagnostic only; superseded by upstream farthest-azimuth fix (2.0.8 matches the ablation's residuals) |
| Early anchor | Diagnostic reference only; not used in production |
| Lyra binary provenance `0.0.0` | Still applies to any fork-based run; fork source reproduces Lyra matrix exactly |
| Constructor incompatibilities (`Medium`, `Radiation`) | Resolved on 2.0.8 line by the team adapter, with the silent-drop caveat above |
| 15-fit exposure ΔlnL (111228A −141.8, 090424 −107.2, 160131A −48.8, …) | Historical record of fork-era fits; needs remeasurement on 2.0.8 — **blocked: saved fits not available here** |
| 100-seed 090424 Trotter median −113.1 | Consistent with −105 here (10 seeds); seeds, not posterior samples |
| Spreading-jet residual | New: 0.12-0.15% remains on 2.0.8 |

## 8. Not done yet / blocked

- 15-event exposure survey on 2.0.8: `audit_ansh_selected_fits.py` needs `jetfit/results/<tag>/{model.toml,
  obs.csv,best_fit.json,chain.npz}` for the 15 tags in the archive's `source_hashes.csv` and
  `scripts/build_powerlaw_radius_ranges.py`; none are in the repository, the archive or Ethan's checkout.
- 111228A / 160131A / 050922C fixed-parameter checks: the same saved fits are needed (the team's
  `results/sycamore_3model_vegas208/*/powerlaw/best_fit.json` are new 2.0.8 fits, usable for engine-consistent
  checks but not for the historical comparison).
