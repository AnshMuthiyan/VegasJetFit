# Early-time flux deficit: time grid does not cover all azimuths (structured grid, `axisymmetric=True`, off-axis observer)

## Summary

When `Coord::detect_symmetry()` selects `Symmetry::structured` (the jet spreads, or the medium is not isotropic, e.g. any `Medium(rho=...)` not declared isotropic) and the model is built with `axisymmetric=True` (the default), each θ row's time grid is started using the arrival-time estimate at the first azimuth node `coord.phi(0)` only. That start is then shared by every φ cell of the row. For an observer with θ_obs > 0, `phi(0)` is the azimuth nearest the line of sight, which needs the *latest* start. Cells at other azimuths have their first grid node arrive after the earliest requested time. The observer skips requested times that precede a cell's first node, so those cells contribute zero.

The result is that the flux at a fixed (t, ν) depends on the earliest time in the same call. It is too low near that time: about −21% at the earliest requested time in the reproducer, and about −41% / −44% in the real-data case below. The deficit decays at later times.

The deficit is present on master (`45f78985`, after v2.0.7) and in a v2.0.1-based tree. It appears in plain single-frequency `Model.flux_density` calls and in `Model.flux` band integration.

## Versions and environment

| Build | What it is | Result |
|---|---|---|
| master `45f78985` | 2026-10-28, after the v2.0.7 tag; built from source | reproduced |
| v2.0.1-based tree | A third-party fork of v2.0.1. Files on this code path are identical to v2.0.1: `observer.h/.cpp`, `mesh.h`, `forward-shock.tpp`, `shock_dispatch.h`, `grid-refinement.cpp`. `grid-refinement.h` differs only in the deceleration-time estimate for media with mass. | reproduced |
| Official v2.0.1 | Source read; same logic (line numbers below); not built | not run |

- Platform: Linux x86_64, GCC 13.3, Release build, Python 3.13, numpy 2.5.3, pybind11 2.13.6.
- A PyPI wheel was not tested.

## Reproduction

The script `reproduce_time_grid_coverage.py` is attached; it needs only numpy and VegasAfterglow. Run it with `python reproduce_time_grid_coverage.py`. It exits with status 1 when the defect is present.

The script builds this model:
- `TophatJet(theta_c=0.1, E_iso=1e53, Gamma0=300)`
- a constant-density custom `Medium(rho=lambda phi, theta, r: m_p)`, equal to `ISM(n_ism=1)` but declared non-isotropic
- `Observer(lumi_dist=1e28, z=0.5, theta_obs=0.03)`
- `resolutions=(0.15, 0.5, 15)`
- ν = 5e14 Hz, 12 log-spaced times from 1e3 to 1e7 s

Each flux is compared with the same model evaluated on the same times plus one extra time at 1e-2 t_min, which is then discarded (`F_ext`). Output on master (excerpt):

```
[grid] cells whose first node arrives after t_min=1000 s: 1298 of 2208; first-node arrival range 326.2 .. 1.831e+04 s
[grid] theta row j=49 (theta=0.0503); this row's first node t_src = 17.24 s for every phi
        phi      first-node arrival [s]   start this phi would need [s]
       0.008          638.6                 17.24
       0.494         1171.8                 9.333  <- not covered at t_min
       1.763         5957.3                 1.824  <- not covered at t_min
       3.030         9543.7                 1.138  <- not covered at t_min

     t [s]    F_call/F_ext-1   F(axisymmetric=False)/F_ext-1   F(native ISM(1))/F_ext-1
      1e+03        -0.2119                +0.0001                    -0.0008
   2.31e+03        -0.0531                +0.0001                    -0.0006
   5.34e+03        -0.0166                +0.0001                    -0.0006
   1.23e+04        -0.0061                +0.0001                    -0.0006
   2.85e+04        -0.0000                +0.0000                    -0.0006

[other] ISM(1) + TophatJet(spreading=True), theta_obs=0.03: F(t_min) call-alone/extended-1 = -0.2141
[other] Medium(rho=const), on-axis (theta_obs=0):                  F(t_min) call-alone/extended-1 = +0.0000
[other] t=1.23e+04 s requested alone (it is then t_min): F/F_ext-1 = -0.1278; inside the 12-point call it was -0.0061
```

The v2.0.1-based build gives the same picture: −0.2110 at t_min, −0.2108 with spreading, and −0.1255 for the single-time call.

**Expected:** a model's flux at a given (t, ν) should not depend on which other times are requested in the same call. The three controls agree with `F_ext` to ≤1e-3. Remaining differences at that level appear in every column, including at late times, and are consistent with ordinary grid-discretization differences.

## Mechanism

Line numbers refer to master `45f78985`, with v2.0.1 in brackets.

1. **The grid window comes from the call's own times.** `auto_grid` takes t_min/t_max from the requested times (`grid-refinement.h:695–696`). It then calls `detect_symmetry` (698) and `build_time_grid` (699). `Model.details(t_min, t_max)` uses the same path (`pybind/pymodel.cpp:315`), which is how the script inspects the grid.

2. **Symmetry selection.** `detect_symmetry` selects `structured` when `jet.spreading || !medium.isotropic` (`mesh.h:125` [`grid-refinement.h:432`]).

3. **The start is evaluated at φ(0) only.** In `build_time_grid`, `phi_size = is_axisymmetric ? 1 : coord.phi.size()` (596 [542]).
   - `scan_time_bounds` loops `i < phi_size` (480 [514]). So with `axisymmetric=True` it evaluates the coasting arrival estimate `ts = 0.99 t_min (1−β₀)/(1−β₀ cos α)/(1+z)` (485 [519]) only at `coord.phi(0)`.
   - The structured branch builds each row's grid from `t_start(0, j)` (618–624 [586–600, `t_raw` at 594]).
   - The dynamics array has shape (1, n_θ, n_t), so that start is shared by every azimuth.
   - With cos α = cos θ cos θ_v + sin θ sin θ_v cos φ, the start a cell needs falls steadily as φ moves away from the observer's side. The shortest start is at φ = π.

4. **The observer skips times before a cell's first node.** `specific_flux` initialises `F_nu` to 0 (`observer.h:560` [410]). For each cell it advances past requested times earlier than the cell's first node (`iterate_to(row.t[0], …)`, 579 [`iterate_to(lg2_t(i,j,0), …)`, 370/416]). Requested times before a cell's first node therefore get no contribution from that cell. No warning is raised.

**Measured.**
- In the structured branch, `t_src[0, j, 0]` equals the formula above evaluated at φ(0), to six digits, for every θ row.
- The arrival time of each cell's first node grows with |φ| (table above).
- Prepending one earlier time removes the deficit. So do `axisymmetric=False` (per-cell starts) and θ_obs = 0 (cos α independent of φ).

These results identify this as a grid-coverage (grid-origin) problem: a start computed for the wrong azimuth. It is not an interpolation or resolution problem, and not an off-by-one error:
- Resolution changes leave it unchanged: (φ, θ, t) resolution 0.15/0.5/15 → 60 in t, or → 0.3/1.0/15, gives −0.211 to −0.212 at t_min.
- The coasting estimate itself is accurate. Deceleration makes the true arrival earlier, so the estimate errs on the safe side.

"Off-axis" here does not need a large angle. The φ-dependence of 1 − β₀ cos α is set by sin θ sin θ_v compared with 1/(2Γ₀²). With θ_obs = 0.0039 rad and Γ₀ ≈ 455, the real-data case below still loses ~40% at its earliest time.

**The φ-symmetric branch.** This branch also sizes its start at φ(0), but it uses one start for all rows: the minimum over θ (`min_t_start`, 611 [579]). That leaves a large margin.
- Some far-side cells still start after t_min there: 252 of 3648 cells on master and 421 on the v2.0.1-based tree, for the native-ISM case.
- In every case tested their contribution was below 1e-3.
- I have not shown that this holds in general.

## Dependence on the call

Same model as the reproducer, except z = 0.544 and ν = 5.5e14 Hz. Values are F/F_ext − 1, v2.0.1-based build (master in brackets).

| Configuration | Earliest requested time | Second requested time |
|---|---|---|
| custom Medium, θ_obs = 0 | −0.0011 (0.0000) | |
| custom Medium, θ_obs = 0.01 | −0.263 (−0.266) | |
| custom Medium, θ_obs = 0.03 | −0.211 (−0.215) | |
| custom Medium, θ_obs = 0.05 | −0.210 (−0.214) | |
| custom Medium, θ_obs = 0.03, `axisymmetric=False` | −0.0007 (0.0000) | |
| native ISM, θ_obs = 0.03 (φ-symmetric) | −0.0008 (0.0000) | |
| native ISM + `spreading=True`, θ_obs = 0 | +0.0035 (+0.004) | |
| native ISM + `spreading=True`, θ_obs = 0.03 | −0.212 (−0.215) | |
| same, `axisymmetric=False` | +0.001 | |
| t_min = 1e2 s, 12 points to 1e7 | −0.420 (−0.418) | |
| t_min = 1e3 s, 12 points to 1e7 | −0.211 (−0.215) | |
| t_min = 1e4 s, 12 points to 1e7 | −0.127 (−0.132) | |
| t_min = 1e5 s, 12 points to 1e7 | −0.028 (−0.025) | |
| t_min = 1e3 s, 4 points to 1e7 | same as above | −0.0002 (2nd point at 2.2e4 s) |
| t_min = 1e3 s, 60 points to 1e7 | same | −0.155 (−0.159) (2nd point at 1.17e3 s) |
| t_min = 1e3 s, 12 points to 3e3 | same | −0.173 (−0.175) (2nd point at 1.1e3 s) |

The error at a requested time t depends on t relative to the call's earliest time, and on θ_obs, θ and Γ₀. The number of points and their spacing matter only through that ratio. A single-time call is affected at that time.

When times for several bands share one call, a band's early points can be protected by an earlier time in another band. When each band is evaluated in a separate call, they are not. In the real-data case below, UVOT V at 644 s is:
- −0.369 when V is evaluated alone;
- −0.108 when all optical bands share the call.

## Impact

The three levels below are distinct and should not be conflated.

**1. Grid and evaluation.** This is shown directly, in the code and in `details()`. The share of cells left uncovered grows with θ_obs: 2128 of 3648 at θ_obs = 0.03 in the reproducer (v2.0.1-based).

**2. Model fluxes.** This is shown for the configurations above and for one real-data parameter set:
- Data: GRB 090424, the lowest-temperature walker of a fit.
- Model: `PowerLawJet` with E_iso = 4.9e53 erg, Γ₀ = 455, θ_c = 0.091, k_e = k_g = 2; θ_obs = 0.0039; z = 0.544.
- Medium: a custom `Medium(rho = ρ₀ (r/1e17)^-1.39)`.
- Evaluation: rebuilt with VegasAfterglow alone, at the observed epochs.

Results:
- UVOT u at 309 s: −0.414 (v2.0.1-based), −0.417 (master).
- X-ray via `Model.flux(t, 7.25e16, 2.42e18, 33)` at 249 s: −0.440 / −0.439. 233 of 503 X-ray rows are off by more than 1%.
- After anchoring each call with one earlier time, the same fluxes match the same model built with the native `Wind(..., k_m=1.39)`, which is on the φ-symmetric branch: max |Δ| 2.2e-4 optical and 2.8e-4 X-ray on the v2.0.1-based tree; 7e-5 / 1e-5 on master.
- So, for this parameter set, the flux discrepancies are accounted for by this coverage problem to ≤3e-4.

These magnitudes are specific to the configuration and the times requested. They are not bounds.

**3. Likelihood.**
- In the downstream fit where this was found (v2.0.1-based engine), evaluating as-is versus anchored changed lnL by up to 151 (median 104) across 10 walkers. 424 of 607 data rows changed by more than 1%.
- That figure was computed in the downstream fitting pipeline and was not recomputed here.
- The flux-level attribution above was checked for one walker only.
- The figure shows the size of the effect on that fit. It is not a general estimate.

Some configurations are not affected; others are affected but easy to miss.
- **Not affected:**
  - θ_obs = 0;
  - native isotropic media (`ISM`, `Wind`) without spreading;
  - `axisymmetric=False`;
  - on master, a custom `Medium` declared `isotropic=True`.
- **Affected, but tests may not show it:**
  - tests that evaluate only late times;
  - tests that vary resolution or t_max;
  - tests that compare two methods making the same calls (both inherit the same grid);
  - relative convergence tests.

  These do not trigger the defect, and they do not rule it out.

Not tested:
- reverse shock;
- `flux_density_grid` and the other public entry points (they appear to share `auto_grid`, but I have not checked);
- non-axisymmetric jets with `axisymmetric=True`.

## Possible fixes

These are options for the maintainers to weigh; I have not implemented or benchmarked any of them.

| Option | Advantage | Concern |
|---|---|---|
| In `scan_time_bounds` / the structured branch, when `axisymmetric=True`, compute each row's start as the minimum over all `coord.phi`. For a φ-independent Γ₀ this is the value at φ = π, i.e. cos α = cos(θ + θ_obs). | Local change; makes the coasting estimate cover every azimuth. Anchored runs, which start every row earlier, agree with the φ-symmetric path to ≤3e-4, so an earlier start does not appear to bias the solution. | Earlier starts widen each row's span. `t_num` is sized from the global start, so node count and run time rise. How much needs measuring. |
| Apply the same minimum-over-φ in the φ-symmetric branch. | Removes the remaining (so far negligible) uncovered cells there too. | Changes results slightly on the most common path; costs extra nodes where no problem has been observed. |
| Extend every start backward by a fixed factor. | Simple. | The margin is arbitrary. The needed factor can exceed 10 (17.24 s vs 1.14 s above) and grows with Γ₀ and θ_obs. |
| In the observer, count, warn about, or extrapolate requested times that precede a cell's first node, instead of silently contributing zero. | Makes any future coverage gap visible. Counting is cheap. | Extrapolating before the first node needs an assumed early-time behaviour. A warning alone does not correct the flux. |
| Regression test: flux at fixed (t, ν) unchanged when an earlier time is prepended. Use a custom non-isotropic `Medium` or spreading, θ_obs > 0, `axisymmetric=True`. | Catches this class of defect independent of the fix chosen. | Test only; needs a tolerance, ~1e-3 here. |

Evaluating every request on one grid that covers all times does not help by itself: the deficit occurs within a single call.

## Workarounds for users until a fix

- Prepend one time well below the earliest requested time (here 1e-2 t_min was ample) and discard it.
- For radial density profiles, use the native media (`ISM`, `Wind(..., k_m=...)`). On master, a custom `Medium` can instead be declared `isotropic=True`.
- Use `axisymmetric=False`, at higher cost.

## Notes

- **Separate wind issue.** Separately, the v2.0.1-based tree shows a +3–5% early-time offset for native `Wind` media at θ_obs = 0. That offset is gone on master and matches the v2.0.7 changelog entry on the wind-medium start state. It is a different issue from the one reported here.
- **Commit `097b1b46`.** This commit ("start every theta row at one per-azimuth time…") changes how the dynamics solver chooses its start across lockstep batches. It does not change the grid coverage described above, which is still present at `45f78985`.
