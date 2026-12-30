# VegasAfterglow time-grid dependence in JetFit model evaluation

**Technical report for the VegasJetFit team**
Prepared 2026-10-20 for Ethan Nipper, from the 2026-10 filter-integration audit and follow-up measurements.

**Status: open defect, not fixed.**
- The issue is pre-existing. It sits in the VegasAfterglow model evaluation, not in the filter-integration change.
- Nothing in JetFit or VegasAfterglow has been modified to address it. Every measurement in this report was made with read-only diagnostic scripts.

**How to read this report.** Every claim carries one of four tags:

| Tag | Meaning |
|---|---|
| **[Measured]** | Reproduced numerically in this project (scripts in Appendix B) |
| **[Code]** | Established by reading the source at the locations in Appendix A |
| **[Hypothesis]** | Consistent with the evidence but not directly confirmed |
| **[Not tested]** | Open; no evidence either way |

---

## 1. Summary

1. **The flux depends on what else is in the call.** When JetFit asks VegasAfterglow for fluxes, the value at a given time and frequency depends on which other times are in the same request.
   - At times near the **earliest time in a request**, the flux comes out too low: by about 37–41% at the earliest point, falling to a few percent by 2–3× that time, and to below 1% by about 4× in the cases measured. **[Measured]**
2. **The deficit is in VegasAfterglow's grid and summation, not in the physics.** VegasAfterglow builds its time grid from that call's time range. For about half the angular cells of the jet, the grid's first point reaches the observer later than the earliest requested time. The observer-time summation then skips those cells at earlier times, so they contribute nothing. **[Code + Measured]**
   - The dynamics on the grid are solved correctly; the missing contribution comes from where the grid starts.
3. **Ordinary single-wavelength fits are affected, not just filter integration.** For GRB 090424, the earliest optical and X-ray points are underestimated by up to 41–44%. Across 10 posterior samples, the log-likelihood changes by about 100–150 when every call is given an early-enough start. **[Measured]**
4. **Filter integration amplifies it.** Integration evaluates each band in its own call, so every band's first rows become "earliest" and are hit. This inflates the apparent integrated-vs-single-wavelength difference about 6× (max ΔlnL 6.6 vs 1.0 once the grid start is fixed). **[Measured]**
5. **The September/October regression comparison is unaffected.** Old and new code made identical VegasAfterglow calls, and their results are bit-identical. The comparison shows the code change preserved behaviour, not that either version is accurate at early times. **[Measured]**
6. **A cheap diagnostic fix works.** Adding one extra time at 1% of the earliest observation to each call removes the deficit to ≤4×10⁻⁴ and costs up to about 20% runtime per call. **[Measured]**
   - **Why the grid starts too late is not confirmed.** The leading explanation is that VegasAfterglow estimates the grid start assuming the shell still moves at its initial speed, while the shell has already slowed down by then. **[Hypothesis]**

**Decision needed.** Choose a remediation path (Section 8). Until one is in place, treat early-time model fluxes as biased and do not interpret integrated-vs-single-wavelength differences from current runs (Section 10, step 8).

---

## 2. Background: how JetFit calls VegasAfterglow

**Each call is an independent simulation.** The VegasAfterglow-based models in `jetfit/models/` evaluate fluxes through `spectral_flux(t, ν)`, which calls `vegas_model.flux_density(t_sec, ν)`. These models include `powerlawVegasModel` and its subclasses (e.g. `PowerlawJetVegasDylanSpectrumModel`, used for 090424) and the bubble variants. Inside VegasAfterglow, each call:
- builds a time grid and angular grid **from the times in that call**;
- solves the blast-wave dynamics on that grid;
- sums the emission of all angular cells at each requested observer time.

Nothing is cached or shared between calls. **[Code]**

**One likelihood evaluation makes several calls:**

| Path | Calls VegasAfterglow with |
|---|---|
| Single-wavelength model, `model(obs)` | Once for all flux-density rows (optical/UV/IR together) |
| X-ray band-flux rows (`integrated_flux`) | Its own calls, at the lower and upper band frequencies |
| Filter integration (`integrate_spectral_bandpass`) | **Once per band**, with that band's rows × its filter sample points |

**[Code]**

The configuration used for GRB 090424 (`run_configs/bandpass_integration/090424_trotter/`):
- source redshift z = 0.544;
- VegasAfterglow resolutions (φ, θ, t) = (0.15, 0.5, 15);
- walker 0 of the team's seed file has Γ₀ (core average) ≈ 316, θ_c ≈ 0.091 rad and viewing angle θ_v ≈ 0.0039 rad (slightly off-axis).

---

## 3. Mechanism

### 3.1 The chain of events

1. **The grid is built from the call's own time range.** `flux_density` → `compute_emission` → `solve_fwd_shock` → `auto_grid`. `auto_grid` builds the burst-frame time grid from the **minimum and maximum of the observer times passed in that call** (`grid-refinement.h:688–691`). **[Code]**
2. **The grid start is an estimate.** `scan_time_bounds` / `build_time_grid` estimate, per angular cell, the burst-frame time whose light arrives at the earliest requested time:

   t_start ≈ 0.99 · t_min · (1 − β₀) / (1 − β₀ cos α) / (1 + z)

   - β₀ is the *initial* shell velocity from Γ₀, and α is the angle between the cell and the line of sight.
   - A floor of min(0.01 t_dec, 0.01 s) is applied, with one extra early point.
   - In the φ-symmetric branch used here, one grid is shared by each group of θ cells. **[Code]**
3. **Many cells start too late.** For a call whose earliest time is 644 s (the first V-band row of 090424), the grid VegasAfterglow builds has its **first point arriving after 644 s in 2,945 of 5,886 angular cells**. Those first arrival times reach up to 1,891 s. For one θ ring, they range from 368 s to 1,679 s depending on the azimuth φ. **[Measured]**, via `vegas_model.details(t_min, t_max)`, which uses the same `solve_fwd_shock`/`auto_grid` path **[Code]**.
4. **Late-starting cells contribute zero.** `Observer::specific_flux_series` (`observer.h`, from line 400) advances past every requested time earlier than a cell's first grid arrival time (`iterate_to(lg2_t(i,j,0), …)`, line 416). It does not extrapolate, so such a cell **adds nothing** to the flux at those times. **[Code]**
5. **Result: an early-time deficit.** The total flux is underestimated at times close to the call's earliest time. Once a few times later, every cell's grid covers the requested times and the result converges. **[Measured]**
6. **The dynamics are fine.** The shock ODE is integrated from a much earlier time, min(first grid time, 0.1 s, 0.1 t_dec) (`forward-shock.tpp:194–195`). Dynamics at the grid points are therefore physically evolved. The deficit comes from where the grid *starts*, not from wrong dynamics. **[Code]**

### 3.2 Why the error depends on how calls are grouped

The missing window is tied to **each call's own earliest time**. The same physical time therefore gives different fluxes in different calls (worked example in §4.2):
- A V-band point at 0.00746 d is only about 11% low in the combined optical call, which starts at 0.0036 d.
- The same point is about 37% low in the V-band-only call used by filter integration. **[Measured]**

### 3.3 What is not happening

| Ruled out | How | Tag |
|---|---|---|
| A resolution effect | Raising the time resolution from 15 to 60 points per decade, and the angular resolution from (0.15, 0.5) to (0.3, 1.0), leaves the deficit unchanged (−36.9% / −36.9% / −37.1% at the first V row) | **[Measured]** |
| A late-end effect | Adding a time 10× or 100× later than the last observation changes the latest rows by ≤2×10⁻⁵ | **[Measured]** |
| Wrong dynamics | Covered in §3.1, step 6 | **[Code]** |

---

## 4. Evidence and numerical examples

All numbers are for GRB 090424, using posterior samples from the team's seed file (`initial_positions_long.npz`, lowest temperature).

### 4.1 Reference used

The "converged reference" is the same call with **one extra time at 1% of the earliest observation** prepended and then discarded. That makes every cell's grid start early enough. The reference is stable:
- extra time at 1% vs 0.1% of the earliest row: rows agree to 2.4×10⁻⁴;
- extra time at 10% vs 1%: rows agree to ≤4.2×10⁻⁴. **[Measured]**

A residual call-to-call difference of about 3×10⁻⁴ remains even far from the edge. That is the level at which "converged" holds.

### 4.2 Deficit at the first rows of each band (walker 0, flux density, no extinction applied)

| Band | t (d) | t / earliest time in the band-only call | t / earliest time in the all-rows call | Band-only call (as integration does) | All-rows call (as `model(obs)` does) |
|---|---:|---:|---:|---:|---:|
| UVOT u | 0.00358 | 1.00 | 1.00 | −41.4% | −41.5% |
| UVOT u | 0.00381 | 1.06 | 1.06 | −36.1% | −36.1% |
| UVOT u | 0.00404 | 1.13 | 1.13 | −31.6% | −31.6% |
| UVOT v | 0.00746 | 1.00 | 2.09 | −36.9% | −10.8% |
| UVOT v | 0.00947 | 1.27 | 2.65 | −23.8% | −6.8% |
| UVOT v | 0.01214 | 1.63 | 3.39 | −15.8% | −2.7% |
| UVOT v | 0.01413 | 1.89 | 3.95 | −11.7% | 0.0% |
| UVOT v | 0.01612 | 2.16 | 4.51 | −8.1% | +0.03% |
| UVW1 | 0.00804 | 1.00 | 2.25 | −37.3% | −10.1% |
| UVW1 | 0.01871 | 2.33 | 5.23 | −5.4% | +0.03% |
| UVOT b | 0.00660 | 1.00 | 1.85 | −37.6% | −13.6% |
| UVOT b | 0.01728 | 2.62 | 4.83 | −4.1% | +0.03% |

**[Measured]**

**Pattern.** The deficit depends on the time's position relative to the call's earliest time, not on the band. In the measured cases it is about −37 to −41% at that earliest time, −4 to −8% at 2.2–2.6×, and below 1% by about 4×.

### 4.3 Whole-model effect, single-wavelength path (walker 0)

As-is `model(obs)` compared with the converged reference:

| Band | Rows | Earliest t (d) | Max deficit | Rows off by > 1% |
|---|---:|---:|---:|---:|
| X-ray (band flux) | 503 | 0.0029 | −44.0% | 232 |
| UVOT u | 38 | 0.0036 | −41.4% | 29 |
| UVOT b | 13 | 0.0066 | −13.6% | 3 |
| UVM2 | 3 | 0.0078 | −10.9% | 1 |
| UVOT v | 12 | 0.0075 | −10.8% | 3 |
| UVW1 | 11 | 0.0080 | −10.1% | 2 |
| UVW2 | 2 | 0.0092 | −7.9% | 1 |
| r, i | 23 | ≥ 0.31 | ≤ 2.2×10⁻⁴ | 0 |

**[Measured]**

### 4.4 Likelihood level (10 posterior samples)

| Comparison | max \|ΔlnL\| | median \|ΔlnL\| | max \|ΔF/F\| |
|---|---:|---:|---:|
| Integration on: as is vs anchored | 150.7 | 104.1 | 44.0% |
| Integration off: as is vs anchored | 147.9 | 99.5 | 44.0% |
| Integrated vs single-wavelength, **as is** | 6.6 | 3.1 | 36.1% |
| Integrated vs single-wavelength, **anchored** | 1.0 | 0.6 | 9.8% |

**[Measured]**

424 of the 607 data rows differ by more than 1% for at least one sample, whether integration is on or off.

### 4.5 Where the measured deficit comes from in the grid (V-band-only call, t_min = 644 s)

| Grid start | Cells whose first grid arrival is after the first V row | Range of first arrival times (min / median / max) |
|---|---:|---|
| As built for the call (earliest time = 644 s) | 2,945 of 5,886 | 303 / 644 / 1,891 s |
| Call starting at 0.1 × the earliest observation | 0 of 5,886 | 27 / 31 / 301 s |

**[Measured]**

When the grid starts early enough, no cell is skipped and the deficit disappears. This supports, but does not by itself prove, that the skipped cells account for the whole deficit; see §5.

---

## 5. Tests performed: what they establish and what they do not

| # | Test | Result | Establishes | Does **not** establish |
|---|---|---|---|---|
| T1 | Same rows evaluated alone, with all rows, and with an early extra time | Flux at a fixed (t, ν) changes by up to 37% depending on the other times | The model output is not a function of (t, ν) alone, which is a correctness defect | Which value is physically right (T4 addresses this) |
| T2 | Resolution sweep (t 15 → 60 per decade; φ, θ up to 0.3, 1.0) | Deficit unchanged to 0.2% | It is not a resolution-convergence problem | The cause |
| T3 | Extra late time (10× and 100× the last observation) | ≤ 2×10⁻⁵ change | The late end of the grid is not affected, in this case | Behaviour for other events or for reverse-shock models |
| T4 | Extra early time at 10%, 1% and 0.1% of the earliest observation | Converges to ≤ 4×10⁻⁴ | The early-started grid gives a stable answer, a natural reference | That the reference is physically accurate. **No comparison with an independent afterglow code was made.** |
| T5 | Cell inspection with `details()` for the same time range | 2,945 / 5,886 cells start after t_min; 0 when started early | Cells are missing from the summation at early times (with the code reading of `specific_flux_series`) | That skipped cells explain the deficit **quantitatively**; this needs an instrumented build (§10, step 6) |
| T6 | Likelihood comparison, 10 samples | ΔlnL ≈ 100–150 | The effect is large enough to matter for fitting | How much **posteriors** shift; no MCMC was rerun |
| T7 | Integrated vs single-wavelength, as is vs anchored | Difference shrinks from 6.6 to 1.0 in lnL | Most of the current integration effect on 090424 is this artefact | The true integration effect for other events |
| T8 | Old vs new filter-integration code (regression) | Bit-identical fluxes and lnL (52 event/band pairs; 090424, 20 samples) | The code change preserved behaviour | The absolute accuracy of either version at early times |
| T9 | Runtime with an extra early time (3 samples, all flux-density rows) | −2% to +19% per call (98–105 ms → 102–125 ms; timing noise of a few %) | A JetFit-side workaround is affordable | Cost at production scale, or with the per-band integration calls |

**Scope limits.**
- All measurements are for **one event (090424)**, one model class (`PowerlawJetVegasDylanSpectrumModel`, forward shock only) and one slightly off-axis geometry.
- Other events, on-axis geometries, bubble or top-hat models, and reverse-shock models (which use a different grid builder) are **[Not tested]**.

---

## 6. Consequences

### 6.1 Ordinary single-wavelength fits

- **Biased early fluxes.** Every VegasAfterglow-based fit underestimates model fluxes at times within a few times the earliest time of each call. For 090424 that is the earliest UVOT u points and the earliest X-ray points. **[Measured for 090424; Code inference for other VegasAfterglow-based models]**
- **Possible parameter shifts.** Early-time data drive constraints on Γ₀, the deceleration time and the jet structure, so fitted parameters may be biased. The size of any posterior shift is **[Not tested]**.
- **Run-to-run inconsistency.** Results depend on which rows are included. Changing the data selection (e.g. the `Include` flags or adding an early point) changes the model at other rows. **[Code + Measured]**

### 6.2 Filter integration

- **The per-band calls make it worse.** Integration calls the model once per band, so every band's first rows sit at the start of their own call and take the largest deficit. **[Measured]**
- **Current integrated results overstate the integration effect.** On 090424 the largest integrated-vs-single-wavelength difference is ΔlnL 6.6 as is, but only 1.0 once the grid start is fixed. Most of the current difference is the artefact, not filter physics. **[Measured]**
- **The filter-integration implementation itself is not implicated.** Its weighting, attenuation ordering and 3.3 µm⁻¹ selection are validated separately. The filter sample points are evaluated correctly; the model values fed to them are biased at early times.
- **Some earlier results are relative, not absolute.** The audit's "16 nodes vs full curve, 6.5×10⁻⁷" agreement compares two integrations that made the same calls. It certifies the numerical integration, not the absolute model flux.

### 6.3 Regression results from the filter-integration work

Still valid, as **relative** statements (T8). They are not a statement of absolute accuracy.

### 6.4 Data and events most at risk

- **Most at risk:** events with dense early-time coverage, where the earliest points carry weight (early UVOT and early X-ray), and off-axis geometries.
- **Not affected in the measured case:** late-time optical/IR and radio points. **[Measured for 090424 r and i; Not tested for radio]**

---

## 7. Root cause

### 7.1 Verified

1. **[Code]** The grid start follows each call's earliest time.
2. **[Code]** Requested times earlier than a cell's first grid arrival get **zero** contribution from that cell, with no extrapolation.
3. **[Measured]** About half the cells start after the call's earliest time in the measured case. Starting the grid earlier removes both the late cells and the deficit.
4. **[Measured]** The effect is independent of resolution and of the late end.

### 7.2 Hypotheses (to confirm)

- **H1, the leading candidate: initial-speed assumption.** The grid-start estimate (`grid-refinement.h:550`) uses the *initial* velocity β₀. At the chosen start the shell has already decelerated: Γ ≈ 178 on axis at the first grid point, versus a core-average Γ₀ ≈ 316. A slower shell means later arrival for cells away from the line of sight, so their first grid point arrives after t_min. Consistent with T5, but not isolated.
- **H2, shared grids per θ group.** The φ-symmetric branch shares one start per θ group, plus a single extra early point (`grid-refinement.h:607–616`), while arrival times vary strongly with φ for an off-axis observer (368–1,679 s for one θ ring). This could compound H1.
- **H3, time-coordinate convention.** We could not fully reconcile the reported `t_src` values with a lab-frame interpretation of the start-time formula. The exact convention should be confirmed with the VegasAfterglow code owners before writing an upstream fix.

---

## 8. Remediation options

| Option | What | Pros | Cons / risks | Changes likelihood? |
|---|---|---|---|---|
| **R1. Anchor every call (JetFit side)** | In the VegasAfterglow wrappers' `spectral_flux` (`powerlawVegas.py`, `vegasafterglow.py`), prepend one time at a fixed fraction (e.g. 1%) of the dataset's earliest time to every `flux_density` call, and drop it from the output | Small, contained change; no C++ rebuild; measured to converge (≤4×10⁻⁴); up to about 20% runtime per call | The anchor fraction must be validated per event or geometry; a ~3×10⁻⁴ call-to-call residual remains; it hides rather than fixes the upstream behaviour | **Yes**, substantially for early data |
| **R2. One call per likelihood** | Evaluate all model rows and all bands' filter sample points in a single, sorted `flux_density` call, then scatter the results | Removes path-to-path inconsistency (integrated vs single-wavelength); one dynamics solve instead of 1 + N_bands, so possibly faster | Larger refactor of `model()`, `model_bandpasses` and the X-ray `integrated_flux` path; **does not fix** the dataset's own earliest rows (still needs R1 or R3) | Yes |
| **R3. Fix upstream in VegasAfterglow** | Make the grid start conservative, e.g. account for deceleration, take the minimum over the cells' actual arrival times, or add a safety margin; or treat requested times before a cell's first point explicitly | Fixes the cause for every user and code path | Vendored C++ (`2.0.1+vendored`); needs a rebuild everywhere, maintainer coordination and its own validation; risk of side effects in other grid branches (reverse shock, jet spreading) | Yes |
| **R4. Data-side stopgap** | Down-weight or exclude points within about 4× of each call's earliest time | No code change to the model | Throws away the most informative early data; still inconsistent between paths; not a fix | Yes |

**Recommendation.**
1. **R1 now**, behind a configuration flag, validated as in §10 (steps 2–3).
2. **R3 in parallel:** report upstream with a minimal reproducer.
3. **R2 later**, if performance or consistency between paths still matters once R1 is in place.

R4 only as a temporary sensitivity check.

---

## 9. Risks

- **Results will change.** Any fix changes the 090424 likelihood by about 100–150 in lnL across samples. Earlier fits, including published or circulated campaign results, will not be reproducible bit-for-bit under the fix. Record the setting in the run metadata.
- **Partial fixes can mislead.** Fixing only the integration path, or only some models, leaves inconsistent comparisons. Apply any fix to every VegasAfterglow-based model at once.
- **The anchor choice is not universal.** One fraction validated on 090424 may not suffice for events with very early data or different geometry. A convergence check is needed per event class.
- **The reference has not been independently validated.** If the early-started grid itself has an unknown bias, R1 would carry it in. A comparison against an independent calculation would close this.
- **Other untested paths:** reverse-shock models (`solve_shock_pair`, different grid refinement), jet spreading, exactly on-axis geometry and bubble models.
- **Runtime.** Measured up to about 20% per call. With per-band integration calls this multiplies by the number of calls per likelihood (not measured at production scale).

---

## 10. Recommended next steps

| # | Step | Owner | Output |
|---|---|---|---|
| 1 | **Decision (team / Dan):** adopt R1 as an opt-in flag now; report R3 upstream; defer R2 | Team | Decision recorded |
| 2 | **Add a call-invariance test.** Flux at fixed (t, ν) must not change when other times are added to the call (tolerance about 10⁻³). It fails today; it should pass with the fix. | Ethan | `test/models/` test |
| 3 | **Implement R1** in `powerlawVegasModel.spectral_flux` and `VegasAfterglowModel.spectral_flux`, with the anchor fraction configurable and recorded in run metadata. Include a convergence check (1% vs 0.1% must agree to ≤10⁻³ on the event's earliest rows). | Ethan | Code + test |
| 4 | **Re-measure on more cases:** at least one on-axis event, one bubble or top-hat model, one reverse-shock configuration, and more posterior samples | Ethan | Extended §4 tables |
| 5 | **Quantify the impact on fits:** a short 090424 MCMC with and without the fix; compare posteriors for Γ₀, θ_c, θ_v, E_iso and the dust parameters | Jonathan / Ethan | Posterior comparison |
| 6 | **Confirm the root cause:** an instrumented VegasAfterglow build that records, per call, the flux from cells whose first arrival is after each requested time. Check that this equals the measured deficit (confirms or refutes H1/H2). | Ethan / VegasAfterglow maintainers | Short note |
| 7 | **Upstream report** with a minimal reproducer (Appendix B scripts) | Ethan | Issue filed |
| 8 | **Until fixed:**<br>• flag early-time points in fit reports;<br>• do not interpret integrated-vs-single-wavelength differences from current runs;<br>• keep the filter-integration regression conclusions as relative statements | All | — |

---

## Appendix A: code locations

Line numbers are where each function starts, in the copies used for this work. They may drift in other checkouts.

**VegasAfterglow** (vendored 2.0.1):

| Location | What |
|---|---|
| `pybind/pymodel.cpp:322` | `PyModel::flux_density`: requires ascending times; calls `compute_emission` |
| `pybind/pymodel.h:889` | `PyModel::compute_emission`: builds grid and dynamics per call |
| `pybind/shock_dispatch.h:15` | `solve_fwd_shock`: `auto_grid` then `generate_fwd_shock` |
| `src/core/grid-refinement.h:536` | `scan_time_bounds`; start estimate at line 550 |
| `src/core/grid-refinement.h:570` | `build_time_grid`; φ-symmetric shared grid at 607–616 |
| `src/core/grid-refinement.h:641` | `auto_grid`; time range from the call's min and max at 688–691 |
| `src/dynamics/forward-shock.tpp:188` | `grid_solve_fwd_shock`: ODE starts before the grid (194–195) |
| `src/core/observer.h:400` | `Observer::specific_flux_series`; the skip at line 416 |
| `pybind/pymodel.cpp:275` | `PyModel::details`: same grid path, used for the cell inspection |

**JetFit:**

| Location | What |
|---|---|
| `jetfit/models/powerlawVegas.py:792` | `spectral_flux` → `flux_density` |
| `jetfit/models/powerlawVegas.py:842` | `integrated_flux` (X-ray), with separate calls at the band edges |
| `jetfit/models/powerlawVegas.py:894` | `model(obs)`: one call for all flux-density rows |
| `jetfit/models/vegasafterglow.py:652` | The same pattern for `VegasAfterglowModel` |
| `jetfit/mcmc/mcmc.py:1438` | `afterglow.model(self.obs)` |
| `jetfit/mcmc/mcmc.py:1472`, `1547`, `1620` | Per-band `spectral_flux` calls in filter integration |

## Appendix B: reproduction

All scripts are read-only diagnostics and modify nothing. Run them with the repository and the VegasAfterglow build on `PYTHONPATH`, giving `run_configs/bandpass_integration/090424_trotter` as `<config_dir>`.

| Script | Produces |
|---|---|
| `vegas_timegrid_probe.py <config_dir>` | T1, T2, T3 (V-band rows under different call compositions and resolutions) |
| `vegas_timegrid_cells.py <config_dir>` | T5 (cell-level first arrival times) |
| `vegas_timegrid_rows.py <config_dir>` | §4.3 per-band table and the reference convergence |
| `vegas_timegrid_likelihood.py <config_dir> <n_walkers>` | §4.4 / T6–T7 |
| `vegas_timegrid_table.py <config_dir>` | §4.2 row table and the T3 late-end check |
| `vegas_anchor_cost.py <config_dir>` | T9 runtime |

The first four ship in `scripts/implementation_2026_10/` (filter-integration package). The last two are new for this report and accompany it.

**Environment.** Python 3.11 venv with real numpy, scipy and astropy; numba and h5py stubbed; VegasAfterglow 2.0.1 (vendored) built locally. The JetFit tree was the 2026-10 filter-integration implementation, whose VegasAfterglow calls are identical to the prior code (T8).

## Appendix C: glossary

| Term | Meaning |
|---|---|
| **Call** | One `flux_density` request to VegasAfterglow; VegasAfterglow builds its grids and dynamics anew for each |
| **Earliest time of a call (t_min)** | The smallest observer time in that request; it sets where the grid starts |
| **Angular cell** | One (φ, θ) patch of the jet in VegasAfterglow's grid |
| **Arrival (observer) time of a grid point** | When light emitted by that cell at that grid time reaches the observer |
| **Anchored / converged reference** | The same call with one extra early time (1% of the earliest observation) prepended and discarded, so every cell's grid starts early enough |
