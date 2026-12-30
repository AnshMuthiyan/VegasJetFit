# Lyra integration handoff (30 December 2026)

Branch: `codex/lyra-hackathon-20261230`. This is an integration candidate for
Ansh and Jonathan to inspect, not a production-fit approval.

## Source

- Ansh's Sycamore wall and Wave v2b branch through `32c5fbb1` (30 December).
- Ethan's filter/absorption and official-2.0.8 branch through `02084c0d`.
- The merge preserves Ethan's time-major `spectral_flux_grid(t, nu)` contract
  and adapts Ansh's integrated-flux/spectral-index shortcut and spheroidal-wall
  optional-anchor override to that layout. A three-case regression test covers
  unsorted times, the shortcut and the wall anchor. The grid method now converts
  Python lists to numeric arrays before day-to-second conversion.

## Lyra checks

All checks used the isolated, official VegasAfterglow 2.0.8 package and native
extension SHA-256 `8a816096e8b63dc06d05ac38b56cf5835a5e36c7d6696ab176143b4e5c95f674`.

- `scripts/production/verify_production.py`: 30/30 checks passed.
- Collectable pytest suite: 293 passed, 3 failed, 2 skipped. The three failures
  are the existing CSV fixture without Filter/Band and two old 1% analytic
  self-absorption assertions; the new layout tests all passed.
- `scripts/production/e2e_validation.py --events 090424`: eight variants finite.
  Relative per-band diagnostics match the clean Ethan branch exactly. The
  merged likelihood is lower by `0.0004494713` in all variants at this seed;
  direct flux comparison localizes the change to two spectral-index rows in
  Ansh's grid shortcut (largest relative index change `1.01e-5`). This is
  a numerical difference, not evidence of a physical model preference.
- Saved 080319B fixed-q and free-q wall seeds: finite 2,372-point predictions
  and accepted production preflights. Preflights retain warnings about generic
  standard-system filters and the official engine's spectrum.

## Modeling boundary

Keep lateral spreading off in quantitative fits, per Yihan's advice that the
current prescription is experimental. Before production inference, resolve the
documented request-grouping sensitivity, historical-versus-official spectral
normalization, original instrument responses, source Lyman-limit policy and
reverse-shock solver stalls; then check full-chain convergence. The older dirty
`jonathan-mac-version` checkout and experimental VegasAfterglow 2.0.1 fork
were not folded into this official-2.0.8 branch.
