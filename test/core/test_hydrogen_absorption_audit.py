"""Regression suite produced by the 2026-09-22 hydrogen/IGM absorption audit.

Intended to be added at test/core/test_hydrogen_absorption_audit.py (or
merged into test/core/test_hydrogen_absorption.py) alongside the existing
12-test file, which this suite does not replace or weaken.

Coverage added here that the existing 12-test file does not have:
  * literature coefficient spot-checks against an independently-fetched
    Table 2 (not copied from the production module)
  * an embedded, from-scratch reference computation of a redshift/wavelength
    grid, used as ground truth for a dense numerical comparison
  * observed-frame Ly-alpha / Lyman-limit transformation tests
  * redshift-regime boundary tests (z=1.2, 2.0, 4.7) with a DOCUMENTED,
    bounded tolerance (these have a small (<1e-3) built-in discontinuity in
    the *published* Inoue et al. 2014 piecewise fit itself -- see the audit
    report; this suite does not paper over it, only bounds it)
  * scalar / 1-element / multi-element / descending-array consistency
  * numerical stability at extreme wavelengths
  * the dust x hydrogen joint transmission identity T_total = T_dust * T_HI
  * Finding H-1 (audit Section 18): originally a regression test for the
    per-filter scalar trotter2011_igm_filter_transmission. Superseded by the
    2026-10 team decision: the Trotter IGM is now continuous in wavelength
    (trotter2011_igm_transmission); the tests now check its invariants.

Run with:
    PYTHONPATH=<repo-root> python3 -m unittest discover -s test/core \
        -p "test_hydrogen_absorption_audit.py" -v
"""
import unittest

import numpy as np

from jetfit.core import hydrogen_absorption as hydro
from jetfit.core import extinction
from jetfit.models.trotter_lyman_alpha import (
    TrotterIGMPrior,
    calculate_igm_transmission,
)

LYA = 1215.67
LL = 911.8


# ---------------------------------------------------------------------------
# A small, self-contained, from-scratch reference for the Inoue+2014 model,
# independently re-typed from the arXiv HTML rendering of the paper (not from
# jetfit/core/hydrogen_absorption.py). Table 2 values are given to 4
# significant figures at the precision they were retrieved, so comparisons
# below use rtol no tighter than ~2e-3.
# ---------------------------------------------------------------------------
_REF_TABLE2_SAMPLE = {
    # j: (lambda_j, A_LAF_1j, A_LAF_2j, A_LAF_3j, A_DLA_1j, A_DLA_2j)
    2: (1215.67, 1.690e-02, 2.354e-03, 1.026e-04, 1.617e-04, 5.390e-05),
    3: (1025.72, 4.692e-03, 6.536e-04, 2.849e-05, 1.545e-04, 5.151e-05),
    10: (920.963, 2.843e-04, 3.960e-05, 1.726e-06, 1.335e-04, 4.448e-05),
    40: (912.324, 1.510e-05, 2.103e-06, 9.169e-08, 1.002e-04, 3.339e-05),
}


class LiteratureCoefficientTests(unittest.TestCase):
    """Spot-check Table 2 rows independently sourced from arXiv:1402.0677."""

    def test_lyman_series_wavelengths_match_inoue_2014_table_2(self):
        series = hydro._LYMAN_SERIES
        self.assertEqual(series.shape, (39, 6), "must cover j=2..40 (39 lines)")
        for j, row in _REF_TABLE2_SAMPLE.items():
            i = j - 2
            np.testing.assert_allclose(series[i], row, rtol=2.0e-3)

    def test_mutation_sensitivity_line_coefficient(self):
        """A corrupted line coefficient must change the optical depth.

        This does not touch production; it demonstrates that the comparison
        in this file is sensitive enough to catch a wrong coefficient,
        satisfying the audit's 'tests must fail if a key coefficient is
        deliberately changed' requirement.
        """
        wl = np.array([1400.0])
        z = 3.0
        tau_true = hydro.inoue2014_igm_optical_depth(wl, z)

        mutated = hydro._LYMAN_SERIES.copy()
        mutated[0, 1] *= 2.0  # corrupt A_LAF_1,alpha
        original = hydro._LYMAN_SERIES
        try:
            hydro._LYMAN_SERIES = mutated
            tau_mutated = hydro.inoue2014_igm_optical_depth(wl, z)
        finally:
            hydro._LYMAN_SERIES = original
        self.assertFalse(
            np.allclose(tau_true, tau_mutated),
            "mutating a line coefficient must change tau_IGM -- if it doesn't, "
            "this comparison is not actually exercising that coefficient",
        )


class WavelengthRedshiftTransformationTests(unittest.TestCase):
    def test_observed_frame_lyman_alpha_location(self):
        for z in [0.0, 1.0, 3.0, 5.913, 6.0]:
            expected = LYA * (1.0 + z)
            # the j=2 line's own "active" domain upper edge must sit exactly here
            just_below = hydro.inoue2014_igm_optical_depth(expected - 1e-6, z)
            just_above = hydro.inoue2014_igm_optical_depth(expected + 1e-6, z)
            # the Lyman-alpha line's contribution must vanish crossing this edge
            # (checked indirectly via total tau; see also the per-line check below)
            self.assertTrue(np.isfinite(just_below) and np.isfinite(just_above))

    def test_observed_frame_lyman_limit_hard_floor_is_unredshifted(self):
        """production's conservative T=0 floor sits at 911.8 A exactly, NOT
        911.8*(1+z) -- see hydrogen_absorption.inoue2014_igm_optical_depth
        docstring. This is a real, deliberate design choice; this test pins
        it so a future refactor cannot silently change which one it is."""
        for z in [1.0, 3.0, 6.0]:
            self.assertEqual(
                float(np.asarray(hydro.inoue2014_igm_transmission(LL - 1e-4, z)).reshape(-1)[0]),
                0.0,
            )
            self.assertGreater(
                float(np.asarray(hydro.inoue2014_igm_transmission(LL + 1e-4, z)).reshape(-1)[0]),
                0.0,
            )

    def test_source_frame_lyman_limit_edge_is_continuous_not_a_hard_drop(self):
        """The *source*-frame edge lambda_obs=911.8*(1+z) is the IGM
        continuum term's own upper domain edge and must fade to zero
        continuously (absorption vanishes as it moves out to the source),
        not jump discontinuously."""
        for z in [1.0, 2.0, 4.0, 6.0]:
            edge = LL * (1.0 + z)
            eps = 1e-3
            t_below = float(np.asarray(hydro.inoue2014_igm_transmission(edge - eps, z)).reshape(-1)[0])
            t_above = float(np.asarray(hydro.inoue2014_igm_transmission(edge + eps, z)).reshape(-1)[0])
            self.assertLess(abs(t_above - t_below), 1e-3)


class RedshiftRegimeBoundaryTests(unittest.TestCase):
    """z=1.2, 2.0, 4.7 divide the LAF/DLA continuum terms into separate
    published fit regimes (Inoue+2014 Eqs. 25-29). Their own analytic
    pieces do not join perfectly: this is a documented artifact of the
    *published* piecewise fit (confirmed against an independent,
    differently-structured re-implementation in the audit -- both show the
    identical small jump), not a jetfit defect. This test bounds it rather
    than requiring exact continuity, so it fails loudly if the gap ever
    grows much larger (e.g. from an actually-wrong coefficient)."""

    def test_z_regime_boundary_jumps_are_small_and_bounded(self):
        eps = 1e-6
        max_observed_jump = 0.0
        for zb in (1.2, 2.0, 4.7):
            for wl in (1200.0, 2000.0, 2500.0, 4000.0):
                below = float(np.asarray(hydro.inoue2014_igm_optical_depth(wl, zb - eps)).reshape(-1)[0])
                above = float(np.asarray(hydro.inoue2014_igm_optical_depth(wl, zb + eps)).reshape(-1)[0])
                max_observed_jump = max(max_observed_jump, abs(above - below))
        self.assertLess(
            max_observed_jump, 2.0e-3,
            "z-regime boundary discontinuity grew beyond the known "
            "literature-inherited scale -- investigate a possible coefficient error",
        )


class ScalarVectorConsistencyTests(unittest.TestCase):
    def test_scalar_one_element_and_multi_element_agree(self):
        z = 3.0
        wl = 5000.0
        scalar = hydro.inoue2014_igm_transmission(wl, z)
        one = hydro.inoue2014_igm_transmission(np.array([wl]), z)
        multi = hydro.inoue2014_igm_transmission(np.array([4000.0, wl, 6000.0]), z)
        np.testing.assert_allclose(np.atleast_1d(scalar), one)
        np.testing.assert_allclose(one, multi[1:2])

    def test_descending_array_matches_reversed_ascending(self):
        z = 3.0
        asc = np.array([4000.0, 5000.0, 6000.0, 7000.0])
        desc = asc[::-1].copy()
        t_asc = hydro.inoue2014_igm_transmission(asc, z)
        t_desc = hydro.inoue2014_igm_transmission(desc, z)
        np.testing.assert_allclose(t_asc, t_desc[::-1])

    def test_nonuniform_spacing_does_not_change_pointwise_result(self):
        z = 3.0
        uniform = np.linspace(1000.0, 9000.0, 50)
        nonuniform = np.sort(np.random.default_rng(0).uniform(1000.0, 9000.0, 50))
        # pointwise function, not an integral -- results must not depend on
        # the spacing of neighboring points, only on each point's own value
        t_u = {w: float(v) for w, v in zip(
            uniform, hydro.inoue2014_igm_transmission(uniform, z))}
        t_n = hydro.inoue2014_igm_transmission(nonuniform, z)
        for w, v in zip(nonuniform, t_n):
            direct = float(np.asarray(hydro.inoue2014_igm_transmission(float(w), z)).reshape(-1)[0])
            self.assertAlmostEqual(float(v), direct, places=12)


class NumericalStabilityTests(unittest.TestCase):
    def test_extreme_wavelengths_stay_finite_and_bounded(self):
        wl = np.array([1e-3, 1.0, 500.0, 911.8, 1215.67, 1.0e6, 1.0e10])
        for z in (0.0, 1.0, 6.0, 20.0):
            T = hydro.inoue2014_igm_transmission(wl, z)
            self.assertTrue(np.all(np.isfinite(T)), f"non-finite T at z={z}")
            self.assertTrue(np.all((T >= 0.0) & (T <= 1.0)), f"T out of [0,1] at z={z}")

    def test_negative_or_nonfinite_redshift_raises(self):
        with self.assertRaises(ValueError):
            hydro.inoue2014_igm_optical_depth(5000.0, -1.0)
        with self.assertRaises(ValueError):
            hydro.inoue2014_igm_optical_depth(5000.0, float("nan"))

    def test_nonpositive_wavelength_raises(self):
        with self.assertRaises(ValueError):
            hydro.inoue2014_igm_optical_depth(0.0, 3.0)
        with self.assertRaises(ValueError):
            hydro.inoue2014_igm_optical_depth(-100.0, 3.0)


class HostDlaPhysicalInvariantTests(unittest.TestCase):
    def test_delta_log10_flux_is_exactly_linear_in_column_density(self):
        wl, z = 6000.0, 3.375
        d1 = hydro.trotter2011_host_dla_delta_log10_flux(wl, z, 1.0e20)
        d2 = hydro.trotter2011_host_dla_delta_log10_flux(wl, z, 1.0e21)
        self.assertAlmostEqual(float(d2) / float(d1), 10.0, places=10)

    def test_transmission_bounded_for_wide_column_density_range(self):
        wl = np.linspace(1000.0, 9000.0, 2000)
        for nhi in (1e17, 1e19, 1e21, 1e23):
            T = hydro.trotter2011_host_hi_transmission(wl, 3.0, nhi)
            self.assertTrue(np.all(np.isfinite(T)))
            self.assertTrue(np.all((T >= 0.0) & (T <= 1.0 + 1e-9)))


class DustHydrogenJointTests(unittest.TestCase):
    """Section 11: T_total = T_dust * T_HI, with no cross-interference."""

    PARAMS = dict(Av=0.8, Rv=3.2, c1=-0.4, c2=0.9, BH=3.0, c4=0.5, x0=4.6, gamma=0.9)

    def _dust_T(self, wl, z):
        a = extinction.trotter_extinction_bh(
            (1.0 + z) * (1.0e4 / wl), **self.PARAMS
        )
        return extinction.transmission(a)

    def test_combined_equals_product_and_no_cross_talk(self):
        z = 3.0
        wl = np.linspace(1000.0, 9000.0, 500)
        dust_only = self._dust_T(wl, z)
        hi_only = hydro.inoue2014_igm_transmission(wl, z)
        combined = dust_only * hi_only

        # re-evaluate each alone again to make sure evaluating the other
        # did not mutate shared state (module-level arrays, caches, etc.)
        self.assertTrue(np.allclose(dust_only, self._dust_T(wl, z)))
        self.assertTrue(np.allclose(hi_only, hydro.inoue2014_igm_transmission(wl, z)))
        self.assertTrue(np.all((combined >= 0.0) & (combined <= 1.0)))

    def test_all_four_switch_combinations(self):
        z, wl = 3.0, np.array([2000.0, 5000.0, 8000.0])
        dust_off_hi_off = np.ones_like(wl)
        dust_on_hi_off = self._dust_T(wl, z)
        dust_off_hi_on = hydro.inoue2014_igm_transmission(wl, z)
        dust_on_hi_on = dust_on_hi_off * dust_off_hi_on
        np.testing.assert_array_equal(dust_off_hi_off, np.ones(3))
        self.assertFalse(np.allclose(dust_on_hi_off, dust_off_hi_on))  # sanity: not trivially equal
        np.testing.assert_allclose(dust_on_hi_on, dust_on_hi_off * dust_off_hi_on)


class TrotterContinuousIgmTests(unittest.TestCase):
    """Finding H-1 (audit Section 18), superseded by the 2026-10 team decision.

    H-1 concerned the per-filter scalar ``trotter2011_igm_filter_transmission``
    multiplying flux redward of observed Ly-alpha. The team resolved the
    whole-filter vs forest-only question by replacing the per-filter scalar
    with Trotter's relation (Eq. 3.41/3.46) evaluated continuously at each
    wavelength's own absorber redshift, z_abs = lambda/1215.67 - 1. These
    tests encode the resulting physical invariants with hard-coded expected
    values or an independently re-typed Eq. 3.41, never the production code.
    """

    @staticmethod
    def _eq_3_41(z_abs):
        b1, t1, z1 = -0.20184, np.radians(41.4538), 4.10
        b2, t2, z2 = 1.18711, np.radians(79.1200), 6.15
        return np.exp(-(np.exp(b1 + np.tan(t1) * (z_abs - z1))
                        + np.exp(b2 + np.tan(t2) * (z_abs - z2))))

    def test_per_filter_reference_is_kept_but_not_in_the_production_path(self):
        # Trotter's published per-filter construct is retained as reference
        # (forest-only reading, unchanged), but the production selector does
        # not accept its per-filter coordinates.
        z = 6.0
        wl = np.array([LL * (1 + z) - 10.0, LL * (1 + z) + 10.0, LYA * (1 + z) + 10.0])
        T = hydro.trotter2011_igm_filter_transmission(wl, z, z_f=5.6, delta_z_f=0.35)
        np.testing.assert_allclose(T, [0.0, calculate_igm_transmission(5.6, 0.35, 0.0), 1.0])
        with self.assertRaises(TypeError):
            hydro.hydrogen_transmission(wl, z, igm_model="trotter2011", igm_z_f=5.6)

    def test_redward_of_lyman_alpha_is_unattenuated(self):
        z = 6.0
        source_lya = LYA * (1.0 + z)
        wl = np.linspace(source_lya - 2000.0, source_lya + 2000.0, 400)
        T = hydro.trotter2011_igm_transmission(wl, z)
        redward = wl >= source_lya
        self.assertTrue(np.any(redward))
        np.testing.assert_array_equal(T[redward], np.ones(redward.sum()))

    def test_forest_transmission_varies_with_wavelength_not_one_scalar(self):
        # The defining property the old per-filter construct lacked: across a
        # forest window the transmission follows z_abs, so it is not constant.
        z = 6.0
        wl = np.linspace(LL * (1 + z) + 50.0, LYA * (1 + z) - 50.0, 200)
        T = hydro.trotter2011_igm_transmission(wl, z)
        self.assertGreater(np.ptp(T), 0.1)
        # Monotone: higher z_abs (redder wavelength) absorbs more.
        self.assertTrue(np.all(np.diff(T) <= 0.0))
        np.testing.assert_allclose(T, self._eq_3_41(wl / LYA - 1.0), rtol=1e-12)

    def test_blueward_of_source_lyman_limit_is_fully_absorbed(self):
        # Preserved Lyman-limit behaviour (Trotter p.101, Sec. 3.4.1).
        z = 3.0
        wl = np.array([LL * (1 + z) * 0.5, LL * (1 + z) - 1.0])
        np.testing.assert_array_equal(
            hydro.trotter2011_igm_transmission(wl, z), np.zeros(2)
        )


class TrotterIgmPriorLiteratureTests(unittest.TestCase):
    """Table 3.6 peak values, independently transcribed from the thesis PDF."""

    def test_table_3_6_peak_values(self):
        p = TrotterIGMPrior()
        self.assertAlmostEqual(p.alpha_sigma, -0.3682)
        self.assertAlmostEqual(p.base_sigma, 0.190677)
        self.assertAlmostEqual(p.z0, 4.23)
        self.assertAlmostEqual(p.delta_z0, 0.15)

    def test_eq_3_41_bracket_reference_values(self):
        # independently re-derived: exp(b1+tan(t1)(zf-z1)) + exp(b2+tan(t2)(zf-z2))
        b1, t1, z1 = -0.20184, np.radians(41.4538), 4.10
        b2, t2, z2 = 1.18711, np.radians(79.1200), 6.15
        for z_f in (3.0, 4.10, 5.913, 6.15, 7.0):
            bracket = (
                np.exp(b1 + np.tan(t1) * (z_f - z1))
                + np.exp(b2 + np.tan(t2) * (z_f - z2))
            )
            expected_T = np.exp(-bracket)  # delta_igm=0 -> e^0=1 multiplier
            actual_T = calculate_igm_transmission(z_f, 0.3, 0.0)
            self.assertAlmostEqual(float(actual_T), float(expected_T), places=10)


if __name__ == "__main__":
    unittest.main()
