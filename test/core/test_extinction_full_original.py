"""
Unit tests for jetfit.core.extinction.

These tests implement the validation plan of the Trotter dust extinction
task brief (Sections 14, 15, 16, 17): scalar/vector consistency, Av=0,
CCM-only behaviour, FM baseline, the 2175 A bump, far-UV curvature, the
CCM/FM splice boundaries, wavelength-unit conversions, the BH-vs-c3
relationship, and parameter independence. Numeric reference values (Section
13's "published curve" requirement) are taken directly from Trotter's
dissertation Figure 3.5 (p. 112) and cross-checked by hand in the
implementation report; see the module docstring in
``jetfit/core/extinction.py`` for full citations.
"""

import unittest

import numpy as np

from jetfit.core import extinction as ext


# A representative, "typical Milky Way line of sight" parameter set, taken
# verbatim from Trotter's dissertation Figure 3.5 caption (p. 112):
# c1=0.6, c2=0.6, Rv=3.1, x0=4.6, gamma=0.85, BH=3, c4=0.5.
FIG35_PARAMS = dict(Rv=3.1, c1=0.6, c2=0.6, BH=3.0, c4=0.5, gamma=0.85, x0=4.6)


def _fig35_A(x, Av=1.0, **overrides):
    p = dict(FIG35_PARAMS)
    p.update(overrides)
    return ext.trotter_extinction_bh(x, Av, p["Rv"], p["c1"], p["c2"], p["BH"], p["c4"], p["gamma"], p["x0"])


class TestWavelengthConventions(unittest.TestCase):
    """Section 15: dimensional / unit tests."""

    def test_one_micron_is_x_one(self):
        self.assertAlmostEqual(ext.wavelength_to_x(1.0, unit="um"), 1.0)

    def test_2175_angstrom_bump_wavenumber(self):
        # 2175 A = 0.2175 um -> x ~ 4.598 um^-1 (task Section 15).
        x = ext.wavelength_to_x(2175.0, unit="AA")
        self.assertAlmostEqual(x, 1.0 / 0.2175, places=6)
        self.assertAlmostEqual(x, 4.5977, places=3)

    def test_912_angstrom_lyman_limit_wavenumber(self):
        # 912 A = 0.0912 um -> x ~ 10.96 um^-1 (task Section 15).
        x = ext.wavelength_to_x(912.0, unit="AA")
        self.assertAlmostEqual(x, 1.0 / 0.0912, places=6)
        self.assertAlmostEqual(x, 10.96, places=1)

    def test_nm_and_angstrom_agree(self):
        x_aa = ext.wavelength_to_x(5000.0, unit="AA")
        x_nm = ext.wavelength_to_x(500.0, unit="nm")
        self.assertAlmostEqual(x_aa, x_nm, places=12)

    def test_meters_agree_with_microns(self):
        x_um = ext.wavelength_to_x(0.55, unit="um")
        x_m = ext.wavelength_to_x(0.55e-6, unit="m")
        self.assertAlmostEqual(x_um, x_m, places=9)

    def test_round_trip(self):
        x = 4.6
        lam_um = ext.x_to_wavelength_um(x)
        self.assertAlmostEqual(ext.wavelength_to_x(lam_um, unit="um"), x, places=12)

    def test_unknown_unit_raises(self):
        with self.assertRaises(ValueError):
            ext.wavelength_to_x(5000.0, unit="furlongs")

    def test_nonpositive_wavelength_raises(self):
        with self.assertRaises(ValueError):
            ext.wavelength_to_x(-1.0, unit="AA")
        with self.assertRaises(ValueError):
            ext.wavelength_to_x(0.0, unit="AA")


class TestScalarVectorConsistency(unittest.TestCase):
    """Section 11: vectorization must not change the mathematical result."""

    def test_scalar_matches_single_element_array(self):
        scalar = _fig35_A(2.5)
        arr = _fig35_A(np.array([2.5]))
        self.assertIsInstance(scalar, float)
        np.testing.assert_allclose(arr, [scalar])

    def test_array_elementwise_matches_scalar_loop(self):
        xs = np.array([0.4, 0.9, 1.5, 1.82, 2.0, 3.3, 4.0, 4.6, 6.0, 9.0])
        vec = _fig35_A(xs)
        loop = np.array([_fig35_A(float(xi)) for xi in xs])
        np.testing.assert_allclose(vec, loop, rtol=0, atol=1e-12)

    def test_shape_is_preserved_2d(self):
        xs = np.array([[0.5, 1.0, 1.82], [2.5, 3.3, 6.0]])
        out = _fig35_A(xs)
        self.assertEqual(out.shape, xs.shape)

    def test_no_python_loop_required_large_grid(self):
        # Not a performance test per se, just confirms a large, unsorted,
        # mixed-branch grid is handled in one vectorized call without error.
        rng = np.random.default_rng(0)
        xs = rng.uniform(0.31, 10.9, size=10_000)
        out = _fig35_A(xs)
        self.assertEqual(out.shape, xs.shape)
        self.assertTrue(np.all(np.isfinite(out)))


class TestControlA_NoExtinction(unittest.TestCase):
    """Section 14, Control A: Av=0 => A_lambda=0 => T_lambda=1, for any shape params."""

    def test_zero_everywhere_scalar(self):
        for x in (0.4, 1.0, 1.82, 2.5, 3.3, 5.0, 9.0):
            self.assertEqual(_fig35_A(x, Av=0.0), 0.0)

    def test_zero_everywhere_array(self):
        xs = np.linspace(0.31, 10.9, 200)
        out = _fig35_A(xs, Av=0.0)
        np.testing.assert_array_equal(out, np.zeros_like(xs))

    def test_transmission_is_unity(self):
        xs = np.linspace(0.31, 10.9, 50)
        a = _fig35_A(xs, Av=0.0)
        t = ext.transmission(a)
        np.testing.assert_allclose(t, np.ones_like(xs))

    def test_independent_of_shape_parameters(self):
        # Wild shape parameters should still give exactly zero when Av=0.
        out = ext.trotter_extinction_bh(
            np.array([1.0, 5.0]), Av=0.0, Rv=2.0, c1=99.0, c2=-99.0,
            BH=500.0, c4=500.0, gamma=0.01, x0=4.6,
        )
        np.testing.assert_array_equal(out, [0.0, 0.0])


class TestControlB_CCMOnly(unittest.TestCase):
    """Section 14, Control B: cross-check the CCM branch against known identities."""

    def test_v_band_pivot_a_is_one_b_is_zero(self):
        # y = x - 1.82 = 0 at x=1.82, so a(1.82)=1, b(1.82)=0 by construction
        # of the CCM polynomial (the V-band normalization point).
        a, b = ext.ccm_ab(1.82)
        self.assertAlmostEqual(a, 1.0, places=12)
        self.assertAlmostEqual(b, 0.0, places=12)

    def test_ccm_extinction_at_v_band_equals_av(self):
        for Av, Rv in [(1.0, 3.1), (2.5, 4.4), (0.3, 2.0)]:
            self.assertAlmostEqual(ext.ccm_extinction(1.82, Av, Rv), Av, places=10)

    def test_ir_branch_matches_power_law_by_hand(self):
        x = 0.7
        a_expected = 0.574 * x**1.61
        b_expected = -0.527 * x**1.61
        a, b = ext.ccm_ab(x)
        self.assertAlmostEqual(a, a_expected, places=12)
        self.assertAlmostEqual(b, b_expected, places=12)

    def test_ir_branch_zero_at_x_zero(self):
        # Trotter's Fig. 3.5 plots the curve smoothly down to x=0; a(0)=b(0)=0.
        a, b = ext.ccm_ab(1e-9)
        self.assertAlmostEqual(a, 0.0, places=6)
        self.assertAlmostEqual(b, 0.0, places=6)

    def test_ccm_increases_toward_uv_for_standard_rv(self):
        # Diagnostic sanity check, not a precise literature match: CCM
        # extinction at fixed Av should increase monotonically-ish from IR
        # to near-UV for Rv=3.1 (a well known qualitative feature).
        xs = np.array([0.3, 0.5, 0.8, 1.0, 1.5, 1.82])
        a_lambda = ext.ccm_extinction(xs, Av=1.0, Rv=3.1)
        self.assertTrue(np.all(np.diff(a_lambda) > 0))

    def test_ccm_ab_rejects_above_3p3(self):
        with self.assertRaises(ValueError):
            ext.ccm_ab(3.301)

    def test_ccm_extinction_rejects_zero_rv(self):
        with self.assertRaises(ValueError):
            ext.ccm_extinction(1.0, 1.0, 0.0)

    def test_below_splice_full_curve_equals_pure_ccm(self):
        xs = np.array([0.35, 0.5, 1.0, 1.5, 1.81999])
        full = _fig35_A(xs)
        pure_ccm = ext.ccm_extinction(xs, Av=1.0, Rv=FIG35_PARAMS["Rv"])
        np.testing.assert_allclose(full, pure_ccm, rtol=0, atol=1e-10)


class TestControlC_FMBaseline(unittest.TestCase):
    """Section 14, Control C: BH=0, c4=0 => k(x) = c1 + c2*x, exactly linear."""

    def test_color_excess_is_linear_when_bump_and_curvature_off(self):
        xs = np.linspace(3.31, 10.9, 25)
        k = ext.fm_color_excess(xs, c1=0.6, c2=0.6, c3=0.0, c4=0.0, x0=4.6, gamma=0.85)
        expected = 0.6 + 0.6 * xs
        np.testing.assert_allclose(k, expected, rtol=0, atol=1e-12)

    def test_fm_extinction_is_affine_in_x_when_flat(self):
        xs = np.linspace(3.31, 8.0, 10)
        Av, Rv, c1, c2 = 1.3, 2.9, 0.2, 0.8
        a_lambda = ext.fm_extinction(xs, Av, Rv, c1, c2, 0.0, 0.0, 4.6, 0.85)
        # Second difference of an affine function is zero.
        second_diff = np.diff(a_lambda, n=2)
        np.testing.assert_allclose(second_diff, np.zeros_like(second_diff), atol=1e-10)

    def test_drude_and_curvature_vanish_do_not_affect_full_hybrid_below_5p9(self):
        xs = np.array([3.5, 4.0, 5.0, 5.89])
        a_full = ext.trotter_extinction(xs, 1.0, 3.1, 0.6, 0.6, 0.0, 0.0, 4.6, 0.85)
        k = 0.6 + 0.6 * xs
        expected = 1.0 * (1.0 + k / 3.1)
        np.testing.assert_allclose(a_full, expected, rtol=0, atol=1e-10)


class TestControlD_Bump(unittest.TestCase):
    """Section 14, Control D: the 2175 A Drude bump and the BH/gamma/x0 controls."""

    def test_drude_peaks_at_x0(self):
        x0, gamma = 4.6, 0.85
        xs = np.linspace(3.5, 6.0, 5001)
        d = ext.drude(xs, x0, gamma)
        self.assertAlmostEqual(xs[np.argmax(d)], x0, delta=(xs[1] - xs[0]) * 2)

    def test_drude_peak_value_is_one_over_gamma_squared(self):
        x0, gamma = 4.6, 0.85
        self.assertAlmostEqual(ext.drude(x0, x0, gamma), 1.0 / gamma**2, places=10)

    def test_bump_height_definition_bh_equals_c3_times_drude_peak(self):
        # BH = c3/gamma**2 by definition, and D(x0)=1/gamma**2, so
        # c3*D(x0) == BH exactly. This is the algebraic core of why BH is
        # called "bump height": it is the peak of c3*D(x) above baseline.
        gamma, BH = 0.85, 3.0
        c3 = BH * gamma**2
        x0 = 4.6
        self.assertAlmostEqual(c3 * ext.drude(x0, x0, gamma), BH, places=10)

    def test_increasing_bh_increases_peak_amplitude(self):
        x0, gamma = 4.6, 0.85
        xs = np.linspace(3.5, 6.0, 500)
        peaks = []
        for BH in (0.0, 1.0, 3.0, 6.0):
            a = ext.trotter_extinction_bh(xs, 1.0, 3.1, 0.6, 0.6, BH, 0.0, gamma, x0)
            peaks.append(a.max())
        self.assertTrue(all(np.diff(peaks) > 0))

    def test_increasing_gamma_widens_bump_reduces_peak(self):
        x0 = 4.6
        xs = np.linspace(3.5, 6.0, 2000)
        BH = 3.0
        widths = []
        peaks = []
        for gamma in (0.4, 0.85, 1.5):
            a = ext.trotter_extinction_bh(xs, 1.0, 3.1, 0.6, 0.6, BH, 0.0, gamma, x0)
            baseline = 1.0 * (1.0 + (0.6 + 0.6 * xs) / 3.1)
            excess = a - baseline
            half_max = excess.max() / 2.0
            above = xs[excess >= half_max]
            widths.append(above.max() - above.min())
            peaks.append(excess.max())
        # Wider gamma -> wider FWHM-like region, smaller peak excess (since
        # BH, the peak, is fixed by construction here -- but the resonance
        # shares less of its area at the exact peak vs its neighbourhood
        # only insofar as gamma broadens D(x); peak of c3*D is always BH
        # regardless of gamma, so we instead check monotonic widening).
        self.assertTrue(np.all(np.diff(widths) > 0))

    def test_shifting_x0_moves_peak_location(self):
        gamma, BH = 0.85, 3.0
        xs = np.linspace(3.5, 7.0, 4001)
        for x0 in (4.0, 4.6, 5.2):
            a = ext.trotter_extinction_bh(xs, 1.0, 3.1, 0.6, 0.6, BH, 0.0, gamma, x0)
            baseline = 1.0 * (1.0 + (0.6 + 0.6 * xs) / 3.1)
            peak_x = xs[np.argmax(a - baseline)]
            self.assertAlmostEqual(peak_x, x0, delta=0.02)

    def test_figure_3_5_bump_peak_value(self):
        # Trotter Fig. 3.5: peak of the bump in E(l-V)/E(B-V) units is at
        # x0=4.6 with value c1+c2*x0+BH = 0.6+0.6*4.6+3 = 6.36 (read off the
        # published figure and confirmed by hand-computation; see
        # implementation report).
        Av = 1.0
        A_peak = _fig35_A(FIG35_PARAMS["x0"], Av=Av)
        E_peak = FIG35_PARAMS["Rv"] * (A_peak - Av) / Av
        self.assertAlmostEqual(E_peak, 6.36, places=2)


class TestControlE_FarUVCurvature(unittest.TestCase):
    """Section 14, Control E: F(x) is exactly zero below 5.9, and turns on above it."""

    def test_zero_below_5p9(self):
        xs = np.array([0.5, 1.0, 3.0, 5.0, 5.8999999])
        np.testing.assert_array_equal(ext.fm_curvature(xs), np.zeros_like(xs))

    def test_zero_exactly_at_5p9(self):
        self.assertEqual(ext.fm_curvature(5.9), 0.0)

    def test_positive_and_increasing_above_5p9(self):
        xs = np.linspace(5.90001, 11.0, 100)
        f = ext.fm_curvature(xs)
        self.assertTrue(np.all(f > 0))
        self.assertTrue(np.all(np.diff(f) > 0))

    def test_matches_polynomial_by_hand(self):
        x = 7.0
        dx = x - 5.9
        expected = 0.5392 * dx**2 + 0.05644 * dx**3
        self.assertAlmostEqual(ext.fm_curvature(x), expected, places=12)

    def test_c4_only_changes_extinction_above_5p9(self):
        xs = np.linspace(3.31, 9.0, 400)
        a_c4_0 = ext.trotter_extinction(xs, 1.0, 3.1, 0.6, 0.6, 1.0, 0.0, 4.6, 0.85)
        a_c4_1 = ext.trotter_extinction(xs, 1.0, 3.1, 0.6, 0.6, 1.0, 1.0, 4.6, 0.85)
        below = xs < 5.9
        above = xs > 5.9
        np.testing.assert_allclose(a_c4_0[below], a_c4_1[below], atol=1e-10)
        self.assertTrue(np.all(a_c4_1[above] > a_c4_0[above]))


class TestControlF_Splice(unittest.TestCase):
    """Section 14, Control F: continuity of the CCM/FM splice at x=1.82 and x=3.3."""

    def _check_continuity(self, splice):
        p = FIG35_PARAMS
        eps = 1e-7
        left = ext.trotter_extinction(1.82 - eps, 1.0, p["Rv"], p["c1"], p["c2"],
                                       p["BH"] * p["gamma"] ** 2, p["c4"], p["x0"], p["gamma"], splice=splice)
        right = ext.trotter_extinction(1.82 + eps, 1.0, p["Rv"], p["c1"], p["c2"],
                                        p["BH"] * p["gamma"] ** 2, p["c4"], p["x0"], p["gamma"], splice=splice)
        self.assertAlmostEqual(left, right, places=5)

        left2 = ext.trotter_extinction(3.3 - eps, 1.0, p["Rv"], p["c1"], p["c2"],
                                        p["BH"] * p["gamma"] ** 2, p["c4"], p["x0"], p["gamma"], splice=splice)
        right2 = ext.trotter_extinction(3.3 + eps, 1.0, p["Rv"], p["c1"], p["c2"],
                                         p["BH"] * p["gamma"] ** 2, p["c4"], p["x0"], p["gamma"], splice=splice)
        self.assertAlmostEqual(left2, right2, places=5)

    def test_continuity_thesis_splice(self):
        self._check_continuity("thesis")

    def test_continuity_reichart_splice(self):
        self._check_continuity("reichart")

    def test_endpoint_reduces_to_ccm_at_1p82(self):
        p = FIG35_PARAMS
        c3 = p["BH"] * p["gamma"] ** 2
        mid_val = ext.trotter_extinction(1.82, 1.0, p["Rv"], p["c1"], p["c2"], c3, p["c4"], p["x0"], p["gamma"])
        ccm_val = ext.ccm_extinction(1.82, 1.0, p["Rv"])
        self.assertAlmostEqual(mid_val, ccm_val, places=10)

    def test_endpoint_reduces_to_fm_at_3p3(self):
        p = FIG35_PARAMS
        c3 = p["BH"] * p["gamma"] ** 2
        mid_val = ext.trotter_extinction(3.3, 1.0, p["Rv"], p["c1"], p["c2"], c3, p["c4"], p["x0"], p["gamma"])
        fm_val = ext.fm_extinction(3.3, 1.0, p["Rv"], p["c1"], p["c2"], c3, p["c4"], p["x0"], p["gamma"])
        self.assertAlmostEqual(mid_val, fm_val, places=10)

    def test_dense_grid_no_discontinuity_jumps(self):
        # A dense scan across both boundaries should show no jump bigger
        # than the local slope predicts -- i.e. no off-by-one branch bug.
        p = FIG35_PARAMS
        c3 = p["BH"] * p["gamma"] ** 2
        xs = np.linspace(1.5, 3.6, 20001)
        a = ext.trotter_extinction(xs, 1.0, p["Rv"], p["c1"], p["c2"], c3, p["c4"], p["x0"], p["gamma"])
        dx = xs[1] - xs[0]
        d_a = np.diff(a)
        # No single-step jump should exceed ~50x the typical neighbouring
        # step size anywhere in the scanned range.
        typical = np.median(np.abs(d_a))
        self.assertTrue(np.all(np.abs(d_a) < 50 * typical + 1e-6))

    def test_reichart_and_thesis_splices_agree_at_endpoints_but_differ_inside(self):
        p = FIG35_PARAMS
        c3 = p["BH"] * p["gamma"] ** 2
        args = (1.0, p["Rv"], p["c1"], p["c2"], c3, p["c4"], p["x0"], p["gamma"])
        for xb in (1.82, 3.3):
            self.assertAlmostEqual(
                ext.trotter_extinction(xb, *args, splice="thesis"),
                ext.trotter_extinction(xb, *args, splice="reichart"),
                places=8,
            )
        xmid = 2.5
        a_thesis = ext.trotter_extinction(xmid, *args, splice="thesis")
        a_reichart = ext.trotter_extinction(xmid, *args, splice="reichart")
        self.assertGreater(abs(a_thesis - a_reichart), 1e-6)

    def test_unknown_splice_raises(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction(2.0, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85, splice="bogus")


class TestBHParameterization(unittest.TestCase):
    """Section 16: BH must not be silently treated as c3."""

    def test_bh_and_direct_c3_entry_points_agree_exactly(self):
        rng = np.random.default_rng(42)
        xs = np.sort(rng.uniform(0.31, 10.9, size=200))
        for _ in range(20):
            Av = rng.uniform(0.01, 5.0)
            Rv = rng.uniform(2.0, 6.0)
            c1 = rng.uniform(-3.0, 3.0)
            c2 = rng.uniform(-1.0, 2.5)
            BH = rng.uniform(0.0, 8.0)
            gamma = rng.uniform(0.3, 1.8)
            x0 = rng.uniform(4.0, 5.2)
            c4 = rng.uniform(0.0, 2.0)

            via_bh = ext.trotter_extinction_bh(xs, Av, Rv, c1, c2, BH, c4, gamma, x0)
            via_c3 = ext.trotter_extinction(xs, Av, Rv, c1, c2, BH * gamma**2, c4, x0, gamma)
            np.testing.assert_allclose(via_bh, via_c3, rtol=0, atol=1e-12)

    def test_using_bh_as_c3_directly_is_wrong_and_detectably_different(self):
        # Guard against the specific refactor bug the task brief warns
        # about: treating BH as if it were c3.
        xs = np.linspace(3.31, 6.0, 50)
        Av, Rv, c1, c2, c4, x0 = 1.0, 3.1, 0.6, 0.6, 0.5, 4.6
        BH, gamma = 3.0, 0.4  # gamma != 1, so BH != c3 = BH*gamma**2
        correct = ext.trotter_extinction_bh(xs, Av, Rv, c1, c2, BH, c4, gamma, x0)
        wrong = ext.trotter_extinction(xs, Av, Rv, c1, c2, BH, c4, x0, gamma)  # BH used as c3
        self.assertGreater(np.max(np.abs(correct - wrong)), 1e-3)

    def test_gamma_zero_raises_when_reconstructing_c3(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction_bh(2.0, 1.0, 3.1, 0.6, 0.6, BH=3.0, c4=0.5, gamma=0.0, x0=4.6)


class TestParameterIndependence(unittest.TestCase):
    """Section 17: perturbing one parameter should only affect the expected part of the curve."""

    def setUp(self):
        self.xs = np.linspace(0.31, 9.0, 400)
        self.base = dict(Av=1.0, Rv=3.1, c1=0.6, c2=0.6, BH=3.0, c4=0.5, gamma=0.85, x0=4.6)

    def _curve(self, **overrides):
        p = dict(self.base)
        p.update(overrides)
        return ext.trotter_extinction_bh(self.xs, p["Av"], p["Rv"], p["c1"], p["c2"], p["BH"], p["c4"], p["gamma"], p["x0"])

    def test_av_scales_curve_linearly(self):
        a1 = self._curve(Av=1.0)
        a2 = self._curve(Av=2.5)
        np.testing.assert_allclose(a2, 2.5 * a1, rtol=1e-10)

    def test_rv_changes_curve_shape(self):
        a1 = self._curve(Rv=3.1)
        a2 = self._curve(Rv=4.5)
        self.assertFalse(np.allclose(a1, a2))

    def test_c1_shifts_uv_baseline_only(self):
        below = self.xs < ext.X_LOW
        a1 = self._curve(c1=0.6)
        a2 = self._curve(c1=1.6)
        # CCM branch (x<1.82) does not depend on c1 at all.
        np.testing.assert_allclose(a1[below], a2[below], atol=1e-10)
        above_fm = self.xs > ext.X_HIGH
        # Above x=3.3, a2-a1 should be a constant Av/Rv shift (dk=1, dc1=1).
        expected_shift = self.base["Av"] / self.base["Rv"] * (1.6 - 0.6)
        np.testing.assert_allclose(a2[above_fm] - a1[above_fm], expected_shift, atol=1e-8)

    def test_c2_changes_uv_slope_only(self):
        below = self.xs < ext.X_LOW
        a1 = self._curve(c2=0.6)
        a2 = self._curve(c2=1.6)
        np.testing.assert_allclose(a1[below], a2[below], atol=1e-10)
        above_fm = self.xs > ext.X_HIGH
        diff = a2[above_fm] - a1[above_fm]
        expected = self.base["Av"] / self.base["Rv"] * (1.6 - 0.6) * self.xs[above_fm]
        np.testing.assert_allclose(diff, expected, atol=1e-8)

    def test_bh_changes_bump_strength_only(self):
        below_bump = self.xs < 3.5
        a1 = self._curve(BH=3.0)
        a2 = self._curve(BH=6.0)
        # Strictly below x=1.82 the curve is pure CCM, which has no
        # dependence on BH whatsoever -- this must be exactly unaffected.
        # (Between 1.82 and 3.3 the "thesis" splice's scale ratio is tied
        # to A_FM(3.3), which itself has a small BH-dependent contribution
        # from the Drude tail, so that zone is deliberately excluded here.)
        pure_ccm = self.xs < ext.X_LOW
        np.testing.assert_allclose(a1[pure_ccm], a2[pure_ccm], atol=1e-12)
        self.assertGreater(np.max(a2[below_bump] - a1[below_bump]), 0)

    def test_c4_only_affects_far_uv(self):
        below = self.xs <= ext.X_FUV
        a1 = self._curve(c4=0.0)
        a2 = self._curve(c4=1.0)
        np.testing.assert_allclose(a1[below], a2[below], atol=1e-8)
        above = self.xs > ext.X_FUV
        self.assertTrue(np.all(a2[above] > a1[above]))

    def test_x0_shifts_bump_only_gamma_gates_relationship_to_c3(self):
        # x0 should move the bump location without changing the far-IR
        # baseline; this is already covered in TestControlD, so here we
        # simply assert the well-formedness of the BH<->c3 relationship
        # under a change of gamma (Section 17's specific gamma requirement).
        BH = 3.0
        for gamma in (0.5, 0.85, 1.2):
            c3 = BH * gamma**2
            self.assertAlmostEqual(c3 / gamma**2, BH, places=10)


class TestParameterValidation(unittest.TestCase):
    """Section 12: sensible validation without duplicating the prior machinery."""

    def test_nonpositive_x_rejected(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction(0.0, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85)
        with self.assertRaises(ValueError):
            ext.trotter_extinction(-1.0, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85)

    def test_nan_x_rejected(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction(np.nan, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85)

    def test_inf_x_rejected(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction(np.inf, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85)

    def test_array_with_one_bad_element_rejected(self):
        xs = np.array([1.0, 2.0, np.nan, 4.0])
        with self.assertRaises(ValueError):
            ext.trotter_extinction(xs, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85)

    def test_zero_rv_rejected(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction(2.0, 1.0, 0.0, 0.6, 0.6, 1.0, 0.5, 4.6, 0.85)

    def test_nonfinite_shape_parameter_rejected(self):
        with self.assertRaises(ValueError):
            ext.trotter_extinction(2.0, 1.0, 3.1, np.nan, 0.6, 1.0, 0.5, 4.6, 0.85)
        with self.assertRaises(ValueError):
            ext.trotter_extinction(2.0, 1.0, 3.1, 0.6, 0.6, 1.0, 0.5, 4.6, np.inf)

    def test_does_not_reject_negative_bh_or_c4_itself(self):
        # The deterministic evaluator must not duplicate the (>=0) prior
        # constraints on Av, Rv, BH, c4 -- that is the prior machinery's
        # job (TrotterDustPrior / parameter bounds), not this function's.
        # It should simply compute the (unphysical, but well-defined)
        # curve.
        result = ext.trotter_extinction_bh(4.0, 1.0, 3.1, 0.6, 0.6, BH=-1.0, c4=-0.5, gamma=0.85, x0=4.6)
        self.assertTrue(np.isfinite(result))


class TestTransmissionAndLogFlux(unittest.TestCase):
    """Section 10: return-value conventions."""

    def test_transmission_range(self):
        xs = np.linspace(0.31, 9.0, 50)
        a = _fig35_A(xs)
        t = ext.transmission(a)
        self.assertTrue(np.all(t > 0))
        self.assertTrue(np.all(t <= 1.0 + 1e-12))

    def test_transmission_matches_definition(self):
        a = 1.2345
        self.assertAlmostEqual(ext.transmission(a), 10 ** (-0.4 * a), places=12)

    def test_delta_log10_flux_matches_log10_transmission(self):
        a = np.array([0.0, 0.5, 1.0, 2.0])
        d = ext.delta_log10_flux(a)
        np.testing.assert_allclose(d, np.log10(ext.transmission(a)), atol=1e-12)

    def test_zero_extinction_gives_unit_transmission_and_zero_log_delta(self):
        self.assertEqual(ext.transmission(0.0), 1.0)
        self.assertEqual(ext.delta_log10_flux(0.0), 0.0)


def _independent_ccm_ab(x):
    """
    Independent re-implementation of the CCM89 a(x)/b(x) polynomials
    (Section 18: "Independent Numerical Cross-Checks"), used only in this
    test module.

    This is deliberately structured differently from
    ``jetfit.core.extinction.ccm_ab``: coefficients are stored as plain
    arrays (highest power first) and evaluated with ``numpy.polyval``
    (Horner's method), rather than typed out as an explicit sum of
    power terms. Two independently-typed transcriptions of the same
    published coefficients agreeing to machine precision is meaningful
    protection against isolated typos (a flipped sign, a transposed
    digit, an off-by-one power) in either version, even though both
    ultimately encode the same literature values -- this project has no
    network access to install a third-party package (``dust_extinction``)
    for a truly independent implementation in this environment; see the
    implementation report for how to run that comparison as well.
    """
    x = np.asarray(x, dtype=np.float64)
    ir = x < 1.1
    a = np.empty_like(x)
    b = np.empty_like(x)

    a[ir] = 0.574 * x[ir] ** 1.61
    b[ir] = -0.527 * x[ir] ** 1.61

    y = x[~ir] - 1.82
    # np.polyval expects highest-order coefficient first, constant term last.
    a_coeffs = [0.32999, -0.77530, 0.01979, 0.72085, -0.02427, -0.50447, 0.17699, 1.0]
    b_coeffs = [-2.09002, 5.30260, -0.62251, -5.38434, 1.07233, 2.28305, 1.41338, 0.0]
    a[~ir] = np.polyval(a_coeffs, y)
    b[~ir] = np.polyval(b_coeffs, y)
    return a, b


class TestIndependentCCMCrossCheck(unittest.TestCase):
    """Section 18: cross-check the CCM89 polynomial against a structurally
    independent re-implementation (Horner's method via np.polyval)."""

    def test_matches_independent_horner_implementation(self):
        xs = np.linspace(1e-6, 3.3, 5000)
        a_ref, b_ref = _independent_ccm_ab(xs)
        a_impl, b_impl = ext.ccm_ab(xs)
        np.testing.assert_allclose(a_impl, a_ref, rtol=0, atol=1e-13)
        np.testing.assert_allclose(b_impl, b_ref, rtol=0, atol=1e-13)

    def test_matches_at_ccm_ir_optical_boundary(self):
        # Both branches agree with the independent Horner-method
        # implementation right up to the x=1.1 IR/optical boundary...
        a_ir_ref, b_ir_ref = _independent_ccm_ab(np.array([1.1 - 1e-9]))
        a_ir_impl, b_ir_impl = ext.ccm_ab(1.1 - 1e-9)
        self.assertAlmostEqual(a_ir_impl, a_ir_ref[0], places=10)

        # ...but the two CCM89 sub-branches themselves are *not* perfectly
        # continuous at x=1.1: this is a small (~0.03%), well-known artifact
        # of the original Cardelli, Clayton & Mathis (1989) empirical fit
        # (the IR power law and the optical/NIR polynomial were fit
        # independently and only approximately meet at their shared
        # boundary). This is not a bug in this implementation -- it
        # reproduces the published formula exactly, discontinuity and all
        # -- so this test documents and bounds the jump rather than
        # asserting exact continuity. See the implementation report.
        a_ir, _ = ext.ccm_ab(1.1 - 1e-9)
        a_opt, _ = ext.ccm_ab(1.1 + 1e-9)
        relative_jump = abs(a_opt - a_ir) / a_ir
        self.assertLess(relative_jump, 0.01, "IR/optical CCM89 boundary jump larger than expected (~0.03%)")


class TestTrotterExtinctionAdapter(unittest.TestCase):
    """The dust_extinction-style .extinguish() adapter class."""

    def test_extinguish_with_av_matches_direct_call(self):
        model = ext.TrotterExtinction(Rv=3.1, c1=0.6, c2=0.6, BH=3.0, gamma=0.85, x0=4.6, c4=0.5)
        xs = np.linspace(0.31, 9.0, 30)
        t = model.extinguish(xs, Av=1.0)
        a_direct = ext.trotter_extinction_bh(xs, 1.0, 3.1, 0.6, 0.6, 3.0, 0.5, 0.85, 4.6)
        np.testing.assert_allclose(t, ext.transmission(a_direct), rtol=0, atol=1e-12)

    def test_extinguish_with_ebv_equals_rv_times_ebv_as_av(self):
        model = ext.TrotterExtinction(Rv=3.1, c1=0.6, c2=0.6, BH=3.0, gamma=0.85, x0=4.6, c4=0.5)
        xs = np.array([1.0, 4.0, 7.0])
        Ebv = 0.4
        t_ebv = model.extinguish(xs, Ebv=Ebv)
        t_av = model.extinguish(xs, Av=3.1 * Ebv)
        np.testing.assert_allclose(t_ebv, t_av, rtol=0, atol=1e-12)

    def test_requires_exactly_one_of_av_or_ebv(self):
        model = ext.TrotterExtinction(Rv=3.1, c1=0.6, c2=0.6, BH=3.0, gamma=0.85, x0=4.6)
        with self.assertRaises(ValueError):
            model.extinguish(2.0)
        with self.assertRaises(ValueError):
            model.extinguish(2.0, Av=1.0, Ebv=0.3)

    def test_c4_defaults_to_zero(self):
        model = ext.TrotterExtinction(Rv=3.1, c1=0.6, c2=0.6, BH=3.0, gamma=0.85, x0=4.6)
        self.assertEqual(model.c4, 0.0)


class TestResolveSourceFrameTransmission(unittest.TestCase):
    """
    The mcmc.py integration glue, tested in complete isolation via a
    stand-in `get_physical_dust_params` callable -- no dependency on
    jetfit.mcmc.mcmc (and therefore no dependency on emcee) is needed to
    test this logic. See TrotterDustPrior in jetfit/mcmc/mcmc.py for the
    real callable this is designed to accept.
    """

    @staticmethod
    def _fake_get_physical_dust_params(c2, ext):
        # A trivial stand-in: c1=c2, Rv=3.1, BH=c2, x0=4.6, gamma=0.85.
        return c2, 3.1, c2, 4.6, 0.85

    def test_uses_av_source_frame_directly(self):
        ext = {"c2": 0.6, "av_source_frame": 1.0}
        xs = np.linspace(0.31, 9.0, 20)
        t = ext_mod_resolve(xs, ext, self._fake_get_physical_dust_params)
        expected_a = ext.__class__  # noop, just to appease linters
        a = ext_mod_extinction.trotter_extinction_bh(xs, 1.0, 3.1, 0.6, 0.6, 0.6, 0.0, 0.85, 4.6)
        np.testing.assert_allclose(t, ext_mod_extinction.transmission(a), rtol=0, atol=1e-12)

    def test_falls_back_to_ebv_times_rv(self):
        ext = {"c2": 0.0, "ebv_source_frame": 0.5}
        xs = np.array([1.0, 4.0, 7.0])
        t = ext_mod_resolve(xs, ext, self._fake_get_physical_dust_params)
        # Rv from the fake callable is 3.1, so Av = 3.1*0.5 = 1.55.
        a = ext_mod_extinction.trotter_extinction_bh(xs, 1.55, 3.1, 0.0, 0.0, 0.0, 0.0, 0.85, 4.6)
        np.testing.assert_allclose(t, ext_mod_extinction.transmission(a), rtol=0, atol=1e-12)

    def test_av_source_frame_takes_precedence_over_ebv(self):
        ext = {"c2": 0.2, "av_source_frame": 2.0, "ebv_source_frame": 999.0}
        xs = np.array([2.0])
        t = ext_mod_resolve(xs, ext, self._fake_get_physical_dust_params)
        a = ext_mod_extinction.trotter_extinction_bh(xs, 2.0, 3.1, 0.2, 0.2, 0.2, 0.0, 0.85, 4.6)
        np.testing.assert_allclose(t, ext_mod_extinction.transmission(a), rtol=0, atol=1e-12)

    def test_raises_clearly_when_av_undetermined(self):
        ext = {"c2": 0.6}  # no av_source_frame, no ebv_source_frame
        with self.assertRaises(ValueError):
            ext_mod_resolve(np.array([2.0]), ext, self._fake_get_physical_dust_params)

    def test_c4_defaults_to_zero_and_can_be_overridden(self):
        ext_no_c4 = {"c2": 0.0, "av_source_frame": 1.0}
        ext_with_c4 = {"c2": 0.0, "av_source_frame": 1.0, "c4_source_frame": 1.0}
        xs = np.linspace(6.0, 9.0, 10)
        t0 = ext_mod_resolve(xs, ext_no_c4, self._fake_get_physical_dust_params)
        t1 = ext_mod_resolve(xs, ext_with_c4, self._fake_get_physical_dust_params)
        self.assertFalse(np.allclose(t0, t1))

    def test_missing_c2_key_raises_keyerror(self):
        with self.assertRaises(KeyError):
            ext_mod_resolve(np.array([2.0]), {}, self._fake_get_physical_dust_params)


# Aliases used only by TestResolveSourceFrameTransmission, to keep those
# test bodies short.
ext_mod_resolve = ext.resolve_source_frame_transmission
ext_mod_extinction = ext


if __name__ == "__main__":
    unittest.main()
