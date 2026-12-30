# Trotter Dust Extinction Model: Implementation Report

Date: 2026-09-11

## Summary

Implemented, tested, and validated a vectorized, deterministic evaluator
for the Trotter/Reichart hybrid (CCM89 + FM88) source-frame dust extinction
law, and wired it into the existing `MCMCModels.model_extinction` flux
correction as an additive, backward-compatible change. The previous
`ebv_source_frame`-only CCM89 shortcut is preserved unchanged for events
that don't sample `c2`.

**A discrepancy between the task brief and the primary source was found and
resolved in favor of the primary source**: see "Splice equation" below.
This was only discoverable once the actual dissertation PDF was supplied
(it is not accessible via automated web fetch -- UNC's Carolina Digital
Repository disallows robots -- so the first pass of this work was validated
against the equivalent equations in Reichart (2001), which turned out to
differ from Trotter's own revised formula in one place).

## Files added / changed

| File | Status | Purpose |
|---|---|---|
| `jetfit/core/extinction.py` | new | The deterministic evaluator (this task's primary deliverable). |
| `test/core/test_extinction.py` | new | 79 unit tests. |
| `scripts/plot/validate_extinction.py` | new | Reproduces Trotter's Figs. 3.5 & 3.6, splice comparison, CCM cross-check. |
| `reports/extinction_validation/*.png` | new | Validation plots (see below). |
| `jetfit/mcmc/mcmc.py` | modified | 2-line import + ~14-line additive branch in `MCMCModels.model_extinction`. |

No other files were touched. `TrotterDustPrior` (the c2-dependent prior
machinery) was not modified, per the task's constraint; it is called, not
reimplemented.

## Equations implemented, and where they appear in the reference

Primary reference used: Trotter, A. S. 2011, Ph.D. dissertation, UNC-Chapel
Hill ("The Gamma-Ray Burst Afterglow Modeling Project..."), **Sections
3.3.3-3.3.4**, as supplied directly (PDF, 227 pp., dvips/Ghostscript 2011).
Cross-checked throughout against Reichart, D. E. 2001, ApJ, 553, 235
(preprint arXiv:astro-ph/9912368), which contains the same model in an
earlier form (Section 3, Eqs. 54-61) and is fetchable (UNC's CDR blocks
automated access; arXiv does not).

| Component | Thesis eq. | Reichart eq. | Implemented as |
|---|---|---|---|
| CCM IR branch (`x<1.1`) | 3.11 | 55/56 (`0.3<=x<1.1`) | `ccm_ab` |
| CCM optical/near-UV branch (`1.1<=x<=3.3`) | 3.12 | 55/56 | `ccm_ab` |
| CCM extinction `Av[a+b/Rv]` | 3.10 | 54 | `ccm_extinction` |
| Drude bump `D(x;x0,gamma)` | 3.26 | 58 | `drude` |
| FUV curvature `F(x)` | 3.27 | 59 | `fm_curvature` |
| FM color excess `k(x)=c1+c2x+c3D+c4F` | 3.25 | 57 | `fm_color_excess` |
| FM extinction `Av[1+k/Rv]` | 3.28 | 60 | `fm_extinction` |
| CCM/FM splice | **3.29** | **61** | `trotter_extinction` (see below) |
| `BH = c3/gamma^2` | 3.26 | -- | `trotter_extinction_bh` |

## Splice equation: task brief vs. primary source (the key finding)

The task brief's Section 4 gives the splice as a **pointwise linear blend**
of the two curves, matching Reichart (2001) Eq. 61 verbatim:

```
A_lambda = A_CCM(x) + [(x-1.82)/1.48] * [A_FM(x) - A_CCM(x)]        (1.82<=x<=3.3)
```

Trotter's dissertation, Eq. 3.29 (p. 111) — the explicitly named primary
source for this task — instead **rescales the CCM curve's own shape** by a
single ratio anchored at the fixed boundary point x=3.3:

```
A_lambda = A_CCM(x) * [1 + (A_FM(3.3)/A_CCM(3.3) - 1) * (x-1.82)/1.48]   (1.82<=x<=3.3)
```

Both are continuous at x=1.82 and x=3.3 (verified numerically, see Control
F tests), but they are **not algebraically identical in between** — form
(1) blends the actual FM shape (including any bump/curvature contribution
already appearing within the transition zone) pointwise into the CCM
shape, while form (2) only ever needs the FM curve at the single anchor
point x=3.3 and otherwise scales CCM's own polynomial shape.

`scripts/plot/validate_extinction.py` quantifies this for the exact
parameters of Trotter's Fig. 3.5 (`c1=0.6, c2=0.6, Rv=3.1, x0=4.6,
gamma=0.85, BH=3, c4=0.5`): **max |thesis - reichart| = 0.077 mag**, i.e. a
few percent of A_V in the transition zone — not negligible for precision
work (see `splice_formula_comparison.png`).

**Resolution**: per the task's own stated hierarchy ("Trotter/Reichart
equations > published numerical parameters > independent implementations >
visual plot agreement") and because Trotter Sections 3.3-3.4 are the named
primary reference, `trotter_extinction(..., splice="thesis")` (Trotter Eq.
3.29) is the **default**. `splice="reichart"` (Eq. 61 / the task brief's
literal text) is retained as an explicit, clearly-labeled alternative for
reproducibility of anything derived against the older formulation. This is
documented at length in the module docstring so a future maintainer does
not "fix" one to match the other without re-reading this note.

## Other discrepancies noted (both resolved in favor of the thesis)

- **CCM IR branch lower bound.** Reichart restricts the IR power law to
  `0.3<=x<1.1`. Trotter's Eq. 3.11 states only `x<1.1`, and his own Fig.
  3.5 plots the combined curve smoothly down to `x=0` using exactly that
  formula (`a(0)=b(0)=0`, giving `E(lambda-V)/E(B-V) = -Rv` at `x=0`,
  matching the figure's `-Rv` tick mark). `ccm_ab` therefore accepts any
  `0 < x < 1.1` with no artificial floor at 0.3. This never matters for
  real photometric data (`x` is always well above 0.3 there) but is needed
  to reproduce Fig. 3.5 exactly.
- **CCM89's own IR/optical internal discontinuity.** An independent,
  structurally different re-implementation (Horner's method via
  `np.polyval`, `test_extinction.py::TestIndependentCCMCrossCheck`)
  reproduces `ccm_ab` to machine precision everywhere **except** a small
  (~0.03% relative) jump at the `x=1.1` branch boundary. This is a genuine,
  well-known artifact of the original Cardelli, Clayton & Mathis (1989) fit
  (the IR power law and the optical/NIR polynomial were fit independently
  and only approximately meet), not a bug in either implementation. Bounded
  and documented rather than "corrected," per the task's Section 20
  guidance not to tune an implementation to paper over a real feature of
  the source equations.

## Parameter conventions

- **Wavelength**: `x = 1/lambda_um`, matching the project's own
  `ObsArray.wave_numbers` (`jetfit/core/input.py`, already computed this
  way at data-ingestion time). All core functions take `x` directly, not a
  wavelength; `wavelength_to_x()` is a standalone convenience for
  tests/scripts only, not used on the production data path.
- **BH vs. c3**: the project's `TrotterDustPrior` produces bump *height*
  (`BH`), not `c3`. `trotter_extinction_bh` reconstructs `c3 = BH*gamma**2`
  internally; `trotter_extinction` takes `c3` as given and does no such
  reconstruction. `test_bh_and_direct_c3_entry_points_agree_exactly` and
  `test_using_bh_as_c3_directly_is_wrong_and_detectably_different` lock
  this in as a permanent regression test, per the task's explicit request
  ("this is an easy place for a future refactor to introduce a subtle
  bug").
- **Return value**: `A_lambda` (magnitudes) is the fundamental return
  value of the core functions, per the task's stated preference.
  `transmission()` (`T_lambda = 10**(-0.4*A_lambda)`) and
  `delta_log10_flux()` are provided as thin, tested conveniences.
  `TrotterExtinction.extinguish()` returns `T_lambda` directly, matching
  `dust_extinction`'s calling convention at the one call site
  (`MCMCModels._model_extinction`) that needs it in that form.
- **Milky Way extinction is out of scope and was not touched.** Trotter
  models Milky Way extinction with the *full* CCM89 law extended through
  the original UV/far-UV polynomial branches to the Lyman limit (Eqs.
  3.13-3.15), not the CCM+FM hybrid — a materially different model from the
  source-frame law this task covers. That is already correctly implemented
  via `dust_extinction.parameter_averages.CCM89` (`jetfit/ampy.py`,
  `jetfit/mcmc/mcmc.py`) and untouched here.

## Validation performed

**Unit tests** (`test/core/test_extinction.py`, 79 tests, all passing):
scalar/vector/2-D-array consistency; `Av=0` (Control A); CCM cross-check
against an independent Horner-method re-implementation plus the `a(1.82)=1,
b(1.82)=0` V-band identity (Control B); FM linear baseline when
`BH=c4=0` (Control C); Drude bump peak/width/position independence and the
`c3*D(x0)=BH` identity (Control D); far-UV curvature on/off at x=5.9
(Control E); splice continuity at both boundaries for both splice
conventions, plus a dense 20,001-point scan for hidden branch-selection
bugs (Control F); wavelength-unit round-trips including the task's own
2175 Å and 912 Å examples (Section 15); the BH-vs-c3 regression guard
(Section 16); one-parameter-at-a-time independence for `Av, Rv, c1, c2, BH,
c4` (Section 17); parameter validation for non-finite/non-positive inputs
without duplicating physical-sign priors (Section 12); and the new
`mcmc.py` integration glue, tested in isolation via a stand-in
`get_physical_dust_params` callable (no `emcee`/`astropy` dependency
needed for these tests).

**Published-curve reproduction** (`scripts/plot/validate_extinction.py`,
run with only `numpy`+`matplotlib`; outputs in `reports/extinction_validation/`):

| Figure | Parameters | Normalization | Result |
|---|---|---|---|
| `fig_3_5_reproduction.png` | Trotter Fig. 3.5 caption verbatim (`c1=0.6, c2=0.6, Rv=3.1, x0=4.6, gamma=0.85, BH=3, c4=0.5`) | `E(lambda-V)/E(B-V)` | Matches at 4 independent checkpoints: x=0 -> -3.100 (=-Rv, exact); x=1.82 -> 0.000 (V band, exact); x=4.6 (bump peak) -> 6.360 (hand-derived from the figure's stated params: c1+c2*x0+BH = 6.36); x=9 -> 9.480 (hand-derived: k(9)=9.48). Side-by-side against the scanned original is included in the PNG. |
| `fig_3_6_parameter_independence.png` | Trotter Fig. 3.6 defaults (`Av=1, c2=0, BH=0, c4=0`, with `c1(c2=0)=2.565`, `Rv(c2=0)=4.436` reproduced from Trotter's own Eqs. 3.32/3.34 -- matches the thesis's stated rounded values `c1=2.57, Rv=4.44` to 3 d.p.) | synthetic `F_nu ~ nu^-1`, `T_lambda` applied | Qualitatively matches all four panels (increasing Av/c2/BH/c4 in turn); the BH panel shows the same bump-shaped dip near the bump frequency the published figure shows. |
| `splice_formula_comparison.png` | as above | `A_lambda`, `Av=1` | Quantifies the thesis-vs-Reichart splice discrepancy (see above); confirms exact agreement at both endpoints. |
| `ccm_crosscheck_and_boundary_continuity.png` | n/a | `a(x)`, `A_lambda` | Independent-implementation cross-check (agrees to ~1e-15) and boundary-continuity zooms at x=1.82 and x=3.3 (no discontinuity, only the expected kink in slope, which a linear splice is expected to produce). |

**Cross-check of the surrounding, already-implemented `TrotterDustPrior`
machinery** (not part of this task's deliverable, but performed as due
diligence since the primary source was in hand): every numeric constant in
`TrotterDustPrior.hyperparams` (`b_c1, theta_c1, b_rv1, theta_rv1, b_rv2,
theta_rv2, b_bh1, theta_bh1, b_bh2, theta_bh2, x0_base, gamma_base`) and
every slop width in `TrotterDustPrior.deltas` matches the corresponding
entry in the thesis's Tables 3.2, 3.3, 3.4 and 3.5 exactly (to the 5
significant figures given), and the `logaddexp`-based functional forms
match Eqs. 3.32, 3.34, and 3.36. No changes were made to this code.

**Not performed / not possible in this environment**: a direct numeric
comparison against `dust_extinction.parameter_averages.CCM89` (the
independent package this project already depends on for Milky Way
extinction) could not be run here because this sandboxed environment has
no network access to install it (it is listed in
`requirements_working.txt` as `dust_extinction==1.5`). The Horner-method
cross-check above substitutes for this to the extent it can (it catches
transcription errors but, being derived from the same published
coefficients, cannot catch an error present in the source paper itself).
Running `CCM89(Rv=...).evaluate(x)` against `ccm_ab`/`ccm_extinction` in
the full dev environment is a five-minute follow-up and is recommended
before this code is relied on for a publication-quality fit.

## `mcmc.py` integration: what changed, and what a user needs to do next

`MCMCModels.model_extinction` now branches on `'c2' in ext`:

- If **absent** (every existing event's parameter file except
  `jetfit/resources/grbs/090424/parameters.toml`): behavior is **byte-for-byte
  unchanged** — the original `ebv_source_frame` + CCM89 path.
- If **present** (currently only `090424/parameters.toml`): the full
  Trotter hybrid law is now actually applied to the modeled flux, using
  `c1, Rv, BH, x0, gamma` derived from the sampled `c2` by the existing,
  untouched `TrotterDustPrior.get_physical_dust_params`.

**This surfaces a pre-existing gap, not something this change introduces**:
before this change, sampling `c2` (as `090424/parameters.toml` already
does) had its prior evaluated but had **zero effect on the likelihood**,
because `model_extinction` never looked at `c2`, `c1`, `BH`, `x0`, or
`gamma` at all — only at `ebv_source_frame`/`ebv_milky_way`, neither of
which that file defines for the source frame. Concretely, the Trotter
branch also needs an absolute normalization `Av`, which
`TrotterDustPrior` deliberately does not provide (Trotter models it with a
flat prior, independent of `c2`). `resolve_source_frame_transmission`
looks for this normalization, in order, as:

1. `ext['av_source_frame']` (new, optional key), else
2. `Rv * ext['ebv_source_frame']` (reusing the existing E(B-V) convention,
   with the c2-derived `Rv`), else
3. raises `ValueError` with an actionable message.

`090424/parameters.toml` currently has neither, so **running that event's
MCMC today will raise a clear error** the moment `'c2'` is sampled, instead
of silently doing nothing. To activate the Trotter dust correction for
that event, add one `[[extinction]]` block, e.g.:

```toml
[[extinction]]
name  = "av_source_frame"
scale = "linear"
[extinction.prior]
    type  = "uniform"
    lower = 0.0
    upper = 5.0
    initial_guess = 1.0
    initial_sigma = 0.5
```

No other code changes are needed to pick this up — `Parameters` already
treats any name under `[[extinction]]` generically. A `c4_source_frame`
key is supported the same way (defaults to 0.0 if absent — no event
currently samples far-UV curvature).

This gap-surfacing was a judgment call, not a requirement stated verbatim
in the task brief (whose Section 2 scope is the deterministic function
itself). It was made because (a) Section 21 explicitly describes this
wiring as the intended architecture, (b) leaving the new module unwired
would leave `c2`'s prior probability evaluation without any corresponding
effect on the model, which seemed more likely to be an oversight worth
surfacing than an intended no-op, and (c) the change is small, additive,
and fully backward-compatible for every other event. Flagging it here in
case the maintainer intended something else for `090424`.

## Acceptance checklist (task Section 25)

- [x] Trotter/Reichart hybrid CCM/FM equations implemented faithfully (with the splice-equation discrepancy identified and resolved toward the primary source, documented above).
- [x] `BH = c3/gamma**2` handled correctly (dedicated entry point + regression test).
- [x] CCM/FM transition at x=1.82 and x=3.3.
- [x] FM far-UV curvature activates at x=5.9.
- [x] Drude profile implemented and validated (peak location, peak value, width/height independence).
- [x] Vectorized (no Python loops over wavelength; boolean masks throughout).
- [x] Scalar and array inputs behave consistently (including 2-D+ shapes).
- [x] Wavelength units explicit and tested (`x=1/lambda_um`, matching `ObsArray.wave_numbers`).
- [x] No redshift conversion inside the kernel (frame conversion is the caller's job; documented and enforced by not accepting a `z` argument anywhere in this module).
- [x] No Ly-alpha/Lyman-limit absorption mixed into dust extinction.
- [x] No prior calculation performed by the extinction function (`TrotterDustPrior` untouched; `get_physical_dust_params` is only ever *called*, via dependency injection, never reimplemented).
- [x] CCM results agree with an independent (structurally distinct) implementation; full `dust_extinction` package comparison flagged as a recommended follow-up (no network access here).
- [x] Trotter's published Figs. 3.5 and 3.6 reproduced, numerically and visually, with the actual primary-source PDF.
- [x] Boundary behavior tested numerically (dense scans, both splice conventions).
- [x] `Av=0` produces zero extinction exactly.
- [x] `T_lambda` derived from `A_lambda` is correct and tested.
- [x] The intrinsic AMPy afterglow model (`model_afterglow`) was not touched.
- [x] Structured for future filter integration: pure, cheap, vectorized functions of `x`; no hidden state.
