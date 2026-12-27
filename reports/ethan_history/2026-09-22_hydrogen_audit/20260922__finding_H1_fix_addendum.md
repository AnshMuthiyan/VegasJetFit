# Finding H-1 Fix Addendum

**Addendum to:** `HYDROGEN_IGM_ABSORPTION_AUDIT.md` (2026-09-22)
**Scope:** Fix, regression-test, and re-validate `trotter2011_igm_filter_transmission`
(`jetfit/core/hydrogen_absorption.py`) for Finding H-1 only. No other scientific or
architectural change was made.

---

## 1. The fix (isolated, minimal)

**Bug:** `trotter2011_igm_filter_transmission` computed a single per-filter transmission
scalar via `calculate_igm_transmission(...)` whenever *any* wavelength in the input array
overlapped the Lyα-forest window, then multiplied the **entire** wavelength array by that
scalar — incorrectly attenuating flux redward of the source's observed-frame Lyα, where no
Lyα-forest absorption applies.

**Fix:** mask the multiply to the forest-overlap subset only.

```diff
--- hydrogen_absorption.py.orig
+++ hydrogen_absorption.py
@@ -225,11 +225,16 @@
     source_limit = LYMAN_LIMIT_ANGSTROM * (1.0 + z)
     source_lyman_alpha = LYMAN_ALPHA_ANGSTROM * (1.0 + z)
     transmission[wavelength < source_limit] = 0.0
-    overlaps_forest = np.any(
-        (wavelength >= source_limit) & (wavelength < source_lyman_alpha)
-    )
-    if overlaps_forest:
-        transmission *= calculate_igm_transmission(
+    forest_overlap = (wavelength >= source_limit) & (wavelength < source_lyman_alpha)
+    if np.any(forest_overlap):
+        # Apply the single per-filter transmission only to the wavelengths
+        # actually inside the forest-overlap portion of the filter (Trotter
+        # 2011, Sec 3.4.2: "the portion of the filter that is blueward of
+        # Lya and redward of the Lyman limit"). Flux at or redward of the
+        # source's observed-frame Ly-alpha is a different physical regime
+        # (no Ly-alpha-forest absorption) and must be left at transmission=1,
+        # not multiplied by the same filter-level factor.
+        transmission[forest_overlap] *= calculate_igm_transmission(
             z_f, delta_z_f, delta_igm
         )
     return float(transmission[0]) if scalar else transmission
```

This is the entire change. Not touched: the Trotter Eq. 3.41/3.46 equations and
coefficients inside `calculate_igm_transmission` (`jetfit/models/trotter_lyman_alpha.py`,
file untouched), the redshift prescription (`source_limit`, `source_lyman_alpha`
definitions, unchanged), and `hydrogen_transmission`'s `igm_model`/`host_model`
dispatch/selection logic (`jetfit/core/hydrogen_absorption.py`, function untouched — only
`trotter2011_igm_filter_transmission` was edited).

---

## 2. Wavelength partition — verified numerically

Filter straddling source Lyα, z=6, z_f=5.6, Δz_f=0.35 (`fix_verification.py` Section 1,
full output in `postfix_fix_verification.txt`):

```
z=6.0  source Lyman limit (obs) = 6382.60 A   source Ly-alpha (obs) = 8509.69 A
    wl [A]         region    T_fixed   T_old(buggy)
   6009.69    below-limit   0.000000       0.000000
   6259.69    below-limit   0.000000       0.000000
   6509.69         forest   0.038320       0.038320
   6759.69         forest   0.038320       0.038320
   7009.69         forest   0.038320       0.038320
   7259.69         forest   0.038320       0.038320
   7509.69         forest   0.038320       0.038320
   7759.69         forest   0.038320       0.038320
   8009.69         forest   0.038320       0.038320
   8259.69         forest   0.038320       0.038320
   8509.69        redward   1.000000       0.038320
   8759.69        redward   1.000000       0.038320
   9009.69        redward   1.000000       0.038320
        ...(21 nodes total)...
```

Partition check:
- below-limit count=2, all `T_fixed==0.0`: **True**
- forest count=8, all `T_fixed == calculate_igm_transmission(z_f, Δz_f, 0)` (0.038320): **True**
- redward count=11, all `T_fixed==1.0` exactly (not attenuated, not omitted, not
  double-counted): **True**
- boundary location == `1215.67*(1+z)` exactly = 8509.69 Å: **True**
- partition exhaustive/non-overlapping (`below_limit + forest + redward == 1` everywhere,
  asserted in code): **True**

The blue/forest-overlap portion is attenuated; the redward portion is not attenuated by
this forest term; the transition occurs at the correct observed-frame Lyα wavelength; no
wavelength is omitted or double-counted.

---

## 3. Regression tests

**Existing test updated** (`test/core/test_hydrogen_absorption.py`,
`test_filter_transmission_matches_equation_3_46_and_lyman_limit`): the expected value at
the redward probe wavelength (6000 Å, redward of source Lyα at z=3.375) was changed from
the old (buggy) `expected_filter` scalar to the scientifically correct `1.0`.

**Dedicated regression test** (`test/core/test_hydrogen_absorption_audit.py`,
`TrotterFilterTransmissionBugRegressionTest.test_redward_of_lyman_alpha_is_unaffected_by_the_filter_transmission`):
asserts `T[redward] == np.ones(...)` for a 400-node filter straddling source Lyα at z=6.
Its expected value (`np.ones(...)`) is a **hardcoded physical invariant** taken directly
from Trotter (2011) Sec. 3.4.2's definition of the filter's scope, **not** obtained by
calling `trotter2011_igm_filter_transmission` or any other production code. Previously
marked `@unittest.expectedFailure`; that marker has been removed since the test now passes
against the fixed implementation.

**Proof the regression test specifically catches the old bug:** the pre-fix
`hydrogen_absorption.py` (`prefix_backup/hydrogen_absorption.py.orig`) was temporarily
restored into the repo and both tests were re-run against it:

```
test_filter_transmission_matches_equation_3_46_and_lyman_limit ... FAIL
  AssertionError: Not equal to tolerance rtol=1e-07, atol=0
  Mismatched elements: 1 / 3 (33.3%)
   ACTUAL: array([0.      , 0.769316, 0.769316])
   DESIRED: array([0.      , 0.769316, 1.      ])

test_redward_of_lyman_alpha_is_unaffected_by_the_filter_transmission ... FAIL
  AssertionError: Arrays are not equal
  flux redward of the source's Ly-alpha must be unabsorbed by the Ly-alpha forest term
  Mismatched elements: 200 / 200 (100%)
   ACTUAL: array([0.03832, 0.03832, ...])   (all nodes forced to the single filter value)
   DESIRED: array([1., 1., ...])

FAILED (failures=2)
```

The sanity test `test_filter_fully_inside_or_fully_redward_of_forest_is_unaffected_by_the_bug`
(non-straddling filter) still passed against the pre-fix code, exactly as expected — it is
a no-op case for this bug. The fixed implementation was then restored and verified
byte-identical (`diff` empty) to the version that produced all the results in this
addendum. This directly demonstrates: reverting the masking back to
`transmission *= calculate_igm_transmission(...)` applied over the whole array (the exact
pre-fix formula) makes the regression test fail.

---

## 4. Independent bandpass validation

Synthetic bell-shaped filter straddling source Lyα at z=6 (`fix_verification.py` Section
2 / `bandpass_quantification.py`, both run against the fixed code):

| Quantity | Value |
|---|---|
| (1) Unattenuated integral (T_gas≡1) | 1.000000 |
| (2) Independently attenuated integral (`independent_reference.t11_filter_transmission`, masked to forest-overlap by hand, production never called) | 0.470298 |
| (3) Production result, **fixed** code | 0.470298 |
| Old buggy result (pre-fix formula, reproduced standalone) | 0.037930 |

- Absolute difference (production fixed vs. independent): **5.551e-17**
- Relative difference: **1.180e-16 (0.0000%)**
- **Old buggy error vs. independent reference: 91.93%**
- **New fixed error vs. independent reference: 0.0000%**

> The previously reported ~91.9% error is eliminated: 91.9% (old) → 0.0000% (fixed).

A second, independent run through `bandpass_quantification.py` (the exact script that
originally quantified the bug using the *real* production call path mirroring
`mcmc.py`'s bandpass integration) confirms the same result with a different synthetic
filter and grid:

| Integration method | Band-integrated F_ν |
|---|---|
| No gas absorption | 1.000000 |
| Correct (Inoue, wavelength-resolved) | 0.482570 |
| Monochromatic-at-pivot shortcut | 0.012285 |
| **Production Trotter filter-level shortcut, fixed code, AS CALLED** | **0.470298** |

Production (fixed) now matches the *correctly-scoped* Trotter filter-level value from the
original audit's manual reference table (0.470) to floating-point precision, in place of
the old buggy production value of 0.038 reported in `HYDROGEN_IGM_ABSORPTION_AUDIT.md`
Section 10. The remaining 2.54% gap between the fixed production result (0.470298) and
Inoue's wavelength-resolved integration (0.482570) is the **pre-existing, expected,
non-bug difference** between Trotter's coarser filter-averaged model and Inoue's
wavelength-resolved one, previously estimated at "~2.6%" in the same report section — not
a residual defect from Finding H-1.

---

## 5. Non-straddling filters — fix is localized

Three cases, each compared fixed vs. old-buggy formula (`fix_verification.py` Section 3):

```
fully redward of Lya                                       : max|T_fixed - T_old| = 0.000e+00
fully inside forest (blueward of Lya, redward of limit)     : max|T_fixed - T_old| = 0.000e+00
fully below the Lyman limit (fully absorbed regime)          : max|T_fixed - T_old| = 0.000e+00
```

Confirms the patch changes nothing for filters that don't straddle source Lyα — the fix
is localized to exactly the straddling case, not a blanket change to Trotter transmission
values.

---

## 6. Full physical validation re-run (every result, not just pass count)

### 6a. 20-test hydrogen regression suite + existing 12-test suite (32 tests total)

Ran via `python3 -m unittest discover -s test/core -p "test_hydrogen_absorption*.py" -v`
(full log: `postfix_full_32_test_suite.txt`). All 32 individual test IDs:

**`test_hydrogen_absorption.py` (12/12 OK):**
`Inoue2014Tests.test_matches_independent_eazy_reference_values`,
`Inoue2014Tests.test_redward_of_source_lyman_alpha_is_unabsorbed`,
`Inoue2014Tests.test_observed_wavelength_below_a_line_does_not_use_negative_redshift`,
`Inoue2014Tests.test_values_are_bounded_and_zero_redshift_is_unity`,
`Trotter2011IGMTests.test_filter_transmission_matches_equation_3_46_and_lyman_limit` (updated expectation — now OK),
`Trotter2011IGMTests.test_forest_overlap_requires_filter_coordinates`,
`Trotter2011IGMTests.test_user_facing_selector_dispatches_trotter`,
`TrotterHostHITests.test_combined_transmission_is_product_of_selected_components`,
`TrotterHostHITests.test_dla_is_centered_at_redshifted_lyman_alpha`,
`TrotterHostHITests.test_host_column_must_be_one_physical_scalar`,
`TrotterHostHITests.test_host_lyman_limit_is_total_absorption`,
`TrotterHostHITests.test_optical_depth_scales_linearly_with_column` — **all OK**.

**`test_hydrogen_absorption_audit.py` (20/20 OK, zero expected-failures remaining):**
`DustHydrogenJointTests.test_all_four_switch_combinations`,
`DustHydrogenJointTests.test_combined_equals_product_and_no_cross_talk`,
`HostDlaPhysicalInvariantTests.test_delta_log10_flux_is_exactly_linear_in_column_density`,
`HostDlaPhysicalInvariantTests.test_transmission_bounded_for_wide_column_density_range`,
`LiteratureCoefficientTests.test_lyman_series_wavelengths_match_inoue_2014_table_2`,
`LiteratureCoefficientTests.test_mutation_sensitivity_line_coefficient`,
`NumericalStabilityTests.test_extreme_wavelengths_stay_finite_and_bounded`,
`NumericalStabilityTests.test_negative_or_nonfinite_redshift_raises`,
`NumericalStabilityTests.test_nonpositive_wavelength_raises`,
`RedshiftRegimeBoundaryTests.test_z_regime_boundary_jumps_are_small_and_bounded`,
`ScalarVectorConsistencyTests.test_descending_array_matches_reversed_ascending`,
`ScalarVectorConsistencyTests.test_nonuniform_spacing_does_not_change_pointwise_result`,
`ScalarVectorConsistencyTests.test_scalar_one_element_and_multi_element_agree`,
`TrotterFilterTransmissionBugRegressionTest.test_filter_fully_inside_or_fully_redward_of_forest_is_unaffected_by_the_bug`,
`TrotterFilterTransmissionBugRegressionTest.test_redward_of_lyman_alpha_is_unaffected_by_the_filter_transmission` (previously `expectedFailure`, decorator removed, **now a normal passing test**),
`TrotterIgmPriorLiteratureTests.test_eq_3_41_bracket_reference_values`,
`TrotterIgmPriorLiteratureTests.test_table_3_6_peak_values`,
`WavelengthRedshiftTransformationTests.test_observed_frame_lyman_alpha_location`,
`WavelengthRedshiftTransformationTests.test_observed_frame_lyman_limit_hard_floor_is_unredshifted`,
`WavelengthRedshiftTransformationTests.test_source_frame_lyman_limit_edge_is_continuous_not_a_hard_drop` — **all OK**.

`Ran 32 tests in 0.062s / OK`. No failures, no errors, no expected-failures, no skips.

### 6b. Independent Inoue comparison (`numerical_comparison.py`, full log `postfix_numerical_comparison.txt`)

Dense-grid (200,000-point) comparison of `inoue2014_igm_optical_depth`/`inoue2014_igm_transmission`
against the independent reference across z ∈ {0, 1, 2, 4, 5.913, 6}: worst
`max|rel diff|` across all 12 rows = **1.56e-4** (z=6.0, `T_IGM`), all others smaller —
unchanged from the expected floating-point-level agreement documented in the original
audit (this code path does not call `trotter2011_igm_filter_transmission` and is
untouched by the fix).

### 6c. Independent Trotter comparison (`numerical_comparison.py` Sections 4–5)

Single-node `trotter2011_igm_filter_transmission` calls (18 parameter combinations) and
`TrotterIGMPrior` σ values (12 combinations) vs. independent reference: **all
`max|abs| ≤ 8.7e-17`, `max|rel| ≤ 5.2e-14`** — floating-point-level agreement, unchanged
(single in-forest-node calls are unaffected by the redward-masking fix by construction).

### 6d. Trotter Fig. 3.24 reproduction + Inoue transmission curves + GRB 130606A (`validation_plots.py`)

```
Wrote fig_inoue_transmission_vs_wavelength.png, fig_trotter_fig3_24_style.png,
fig_grb130606a_integration_test.png -- all assertions passed.
```
All embedded assertions (`T_igm` finite and in [0,1] across the full GRB 130606A
window; `T_host` finite and in [0, 1+1e-9]) passed. This script exercises
`inoue2014_igm_transmission` and `calculate_igm_transmission` directly, not the fixed
function, so no change from the original audit's plots was expected or observed.

### 6e. Dust × hydrogen integration tests

Covered by `DustHydrogenJointTests` (2/2 OK, §6a) and `bandpass_quantification.py`
Section 11, re-run against the fixed code:
```
dust off / HI off : max|1-T| = 0.0
dust on  / HI off : matches dust_T() alone : True
dust off / HI on  : matches hi_T() alone   : True
dust on  / HI on  : matches product        : True
enabling HI does not silently change dust_T(): True
enabling dust does not silently change hi_T(): True
T_total in [0,1]: True
```
All checks pass, unchanged from the original audit — this path does not invoke
`trotter2011_igm_filter_transmission`.

### 6f. Double-counting tests

`mcmc.py`'s `model()` → `model_bandpasses()` (Path A) → `model_extinction(..., skip_mask=bandpass_mask)`
(Path B) architecture, previously verified by code-level audit
(`HYDROGEN_IGM_ABSORPTION_AUDIT.md` §10) to prevent double-application of dust/gas/Milky
Way attenuation. `jetfit/mcmc/mcmc.py` was **not** touched this session (confirmed by the
file-modification check in §8 below), so this architecture is structurally unchanged.
`mcmc.py` cannot be executed in this sandbox because it imports `emcee`, which is not
installed here (see §7) — the double-counting audit therefore remains a verified
code-level (static) confirmation, not a fresh executable one, exactly as in the original
audit. The executable dust×hydrogen double-counting check available in this
environment (§6e, `DustHydrogenJointTests`) re-passed cleanly.

### 6g. Bandpass integration tests

`bandpass_quantification.py` Section 1 (re-run against fixed code, §4 above): production
Trotter filter-level result **as actually called through the real production function**
now equals 0.470298, matching the independently-scoped reference to floating-point
precision, versus 0.038 previously. No new failures.

**No new failures were introduced anywhere in this re-run.**

---

## 7. Previously unavailable tests

Attempted `pip install --break-system-packages astropy emcee dust_extinction` in this
sandbox. Install failed:
```
ERROR: Could not find a version that satisfies the requirement astropy (from versions: none)
ERROR: No matching distribution found for astropy
```
Diagnosed the cause directly: a bare `curl -sS -o /dev/null -w '%{http_code}' https://pypi.org/simple/astropy/`
returns **HTTP 403 Forbidden**, and `npm view lodash version` against
`registry.npmjs.org` (a known-good, unrelated package, as an independent cross-check)
**also** returns 403 Forbidden — i.e. this sandboxed session's network policy is
currently rejecting *all* new package downloads from both of the standard registries it
lists as allowed, not rejecting `astropy` specifically (already-satisfied packages like
`numpy`/`requests` resolve fine because no network fetch is needed for them). Confirmed
locally that none of the three packages are already present
(`ModuleNotFoundError` for all of `astropy`, `emcee`, `dust_extinction`).

Consequently, per the instruction not to retry a refused network route:

| Test file | Exact reason it cannot run here |
|---|---|
| `test/core/test_bandpass.py` | `ModuleNotFoundError: No module named 'dust_extinction'` (line 6: `from dust_extinction.parameter_averages import CCM89`) |
| `test/mcmc/test_extinction_model_selection.py` | `ModuleNotFoundError: No module named 'dust_extinction'` (line 5, same import) |
| `test/mcmc/test_trotter_extinction.py` | `ModuleNotFoundError: No module named 'emcee'`, raised transitively when it imports `jetfit.mcmc.mcmc`, which does `import emcee` at module load |

This sandbox is not "the actual development environment where astropy and emcee are
available" referenced in the request; that environment is outside what this session can
reach. These three files remain unexecuted here for that reason alone — not because of
any code issue introduced by the fix.

---

## 8. Final diff review

1. **Exact production-code change:** shown in full in §1 above — one function
   (`trotter2011_igm_filter_transmission`), one masking edit, six lines net.
2. **No unrelated files or physics modified:** a full repository mtime scan
   (`find <repo> -newer <backup-of-hydrogen_absorption.py.orig-taken-before-any-edit>
   -type f`) lists exactly three modified files in the entire tree:
   - `jetfit/core/hydrogen_absorption.py` (the fix)
   - `test/core/test_hydrogen_absorption.py` (corrected expected value, §3)
   - `test/core/test_hydrogen_absorption_audit.py` (removed `expectedFailure`, §3)

   No other file — including `jetfit/models/trotter_lyman_alpha.py`,
   `jetfit/core/bandpass.py`, `jetfit/mcmc/mcmc.py`, or any extinction/dust module — was
   touched.
3. **Regression test fails under the pre-fix implementation:** demonstrated directly in
   §3 by temporarily restoring the pre-fix file and re-running both tests (2 failures,
   with the exact failure diagnostics shown), then restoring and byte-verifying the fixed
   file.
4. **Independent reference implementation not modified:** `independent_reference.py` is
   outside the repository tree entirely (lives in the audit working directory) and was
   only ever `import`ed by validation scripts this session, never opened with `Edit`/`Write`.
   Its use in §4 (`ref.t11_filter_transmission`) is the same unmodified function used in
   the original audit.

---

## 9. Final conclusion

1. **Is the 91.9% bandpass error eliminated?** Yes. Production (fixed) vs. independent
   reference: 0.0000% relative error (was 91.93%), shown in §4.
2. **Does the corrected implementation agree with the independent reference?** Yes, to
   floating-point precision (abs diff 5.6e-17, rel diff 1.2e-16) for the straddling
   synthetic filter, and to floating-point precision for all 18 single-node
   parameter combinations checked in §6c.
3. **Does the regression suite catch reintroduction of the bug?** Yes — demonstrated
   directly in §3 by reverting to the exact pre-fix formula and showing the new/updated
   tests fail (2/2 fail as expected), then confirming the fixed file passes cleanly again.
4. **Did any existing validation results change unexpectedly?** No. Every previously
   passing check in the 20-test suite, the Inoue comparison, the Trotter single-node
   comparison, the Fig. 3.24 / GRB 130606A plots, and the dust×hydrogen joint tests still
   passes with results at the same floating-point-level agreement as before (§6b–6e); the
   only value that changed is the one the bug was reported against (the straddling-filter
   bandpass integral), and it changed in the intended direction, to the value the original
   audit's manual "correctly scoped" reference table already predicted (0.470).
5. **Are there any remaining scientifically important failures?** None identified. All 32
   executable regression tests pass; the only non-zero discrepancy found anywhere in this
   re-validation is the pre-existing, expected ~2.5% difference between Trotter's
   filter-averaged model and Inoue's wavelength-resolved integration (§4, §6g) — a model
   choice, not an implementation defect, and was already flagged as expected in the
   original audit.
6. **Remaining validation gap to a production-ready Inoue/Trotter hydrogen model:**
   (a) `test_bandpass.py`, `test_extinction_model_selection.py`, and
   `test_trotter_extinction.py` remain unexecuted in this sandbox for the dependency
   reasons in §7 — they need to be run in an environment with `astropy`, `emcee`, and
   `dust_extinction` installed before those code paths (in particular `mcmc.py`'s
   `model_extinction`/`skip_mask` double-counting logic and the node-compression /
   log-flux interpolation path inside `integrate_spectral_bandpass`) can be
   independently exercised end-to-end; (b) the ~2.5% Trotter-vs-Inoue filter-averaging
   gap quantified in §4/§6g is intrinsic to using a single filter-level transmission
   value rather than integrating transmission wavelength-by-wavelength through the
   filter, and would persist in any correct implementation of the Trotter (2011) filter
   model — closing it would require switching the model itself (e.g. to Inoue everywhere,
   or to a wavelength-resolved Trotter variant), which is explicitly out of scope here;
   (c) as before this fix, the broader Madau (1995) and Møller–Jakobsen comparisons and
   any MCMC likelihood analysis have not been started, per the explicit instruction not to
   begin them until this fix and its regression validation were complete.

This fix and its regression validation are now complete.
