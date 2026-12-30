"""Numerical behaviour of bandpass integration changed in the 2026-09-25
verification audit. Each test would fail if its change were reverted.

  * ARF edge bins own their full width ("bins" tabulation); point-sampled
    curves (SVO) keep half-cells at the ends, bit-identical to before.
    JETFIT_BANDPASS_ARF_EDGES=half restores the earlier edge treatment.
  * Cells containing an attenuation step are split at the step (refinement);
    with no step or steep cell the result is bit-identical to no refinement.
  * Intrinsic spectrum between compressed nodes: cubic spline by default,
    linear on request; nodes at quantiles of the TRANSMITTED photon weight by
    default, response quantiles on request; the earlier combination is
    reproduced exactly by the legacy settings.
  * Models declaring ``sharp = True`` are sampled at every node.

The measured accuracy of these choices over ~10,800 cases is in
reports/2026_09_25_filter_integration_verification/convergence/. The
real-curve tests below need astropy (to read the bundled response files).

Run with your usual runner, e.g.
    python -m pytest test/mcmc/test_bandpass_numerics.py
"""
import os
import unittest
from unittest.mock import patch

import numpy as np

from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    Bandpass,
    get_bandpass,
    quantile_nodes,
    refine_photon_cells,
)
from jetfit.mcmc.mcmc import MCMCModels


class _Arrays:
    times = np.ones(1)
    frequencies = np.ones(1)
    wave_numbers = np.ones(1)
    bands = np.array(["uvw1"], dtype="U10")
    sflux_loc = np.ones(1, dtype=bool)


class _Obs:
    length = 1
    hosts = None
    extinguishable = np.ones(1, dtype=bool)
    as_arrays = _Arrays()


class _PowerLaw:
    def __init__(self, slope=-0.8):
        self.slope = slope
        self.calls = []

    def spectral_flux(self, t, nu):
        nu = np.asarray(nu, dtype=float)
        self.calls.append(nu.size)
        return (nu / 1e15) ** self.slope


class _SelfAbsorbed(_PowerLaw):
    """F_nu ~ nu^2.5 below nu_a, nu^-0.65 above: a turnover inside the band."""

    def __init__(self, nu_a):
        super().__init__()
        self.nu_a = nu_a

    def spectral_flux(self, t, nu):
        nu = np.asarray(nu, dtype=float)
        self.calls.append(nu.size)
        x = nu / self.nu_a
        return 1.0 / (x ** -2.5 + x ** 0.65)


class _Sharp(_PowerLaw):
    sharp = True


def _dust(av):
    return {"av_source_frame": av, "c2": 1.0, "c4": 0.5, "delta_c2_c1": 0.0,
            "delta_c1": 0.0, "delta_c2_rv": 0.0, "delta_rv": 0.0, "delta_c2_bh": 0.0,
            "delta_bh": 0.0, "delta_x0": 0.0, "delta_gamma": 0.0}


def _models(**settings):
    wrapper = MCMCModels(_Obs(), _PowerLaw, ext_model=None, bandpass_integration="verified",
                         source_extinction_model="trotter2011",
                         igm_absorption_model=settings.pop("igm", "none"),
                         host_hi_absorption_model=settings.pop("host", "none"),
                         bandpass_nodes=settings.pop("nodes", 16))
    for key, value in settings.items():
        setattr(wrapper, key, value)
    return wrapper


LEGACY = dict(bandpass_refine=False, bandpass_interpolation="linear",
              bandpass_node_placement="response")


class TabulationTests(unittest.TestCase):
    def setUp(self):
        self.wl = np.linspace(3000.0, 4000.0, 101)
        self.area = np.exp(-((self.wl - 3500.0) / 250.0) ** 2) + 0.2

    def test_bins_edge_cells_have_full_width(self):
        widths = Bandpass("t", self.wl, self.area, None, tabulation="bins")._cell_widths()
        np.testing.assert_allclose(widths, 10.0)

    def test_points_edge_cells_are_half_width_and_weights_unchanged(self):
        band = Bandpass("t", self.wl, self.area, None)
        widths = band._cell_widths()
        self.assertEqual(widths[0], 5.0)
        self.assertEqual(widths[-1], 5.0)
        # the earlier formula, written out, must give bit-identical weights
        delta = np.empty_like(self.wl)
        delta[0] = 0.5 * (self.wl[1] - self.wl[0])
        delta[-1] = 0.5 * (self.wl[-1] - self.wl[-2])
        delta[1:-1] = 0.5 * (self.wl[2:] - self.wl[:-2])
        old = self.area * delta / self.wl
        old = old / old.sum()
        np.testing.assert_array_equal(band.photon_quadrature(None)[1], old)

    def test_photon_cells_tile_the_band_and_match_quadrature(self):
        for tabulation in ("points", "bins"):
            band = Bandpass("t", self.wl, self.area, None, tabulation=tabulation)
            nodes, weights, lower, upper = band.photon_cells()
            q_nodes, q_weights = band.photon_quadrature(None)
            np.testing.assert_array_equal(nodes, q_nodes)
            np.testing.assert_array_equal(weights, q_weights)
            np.testing.assert_allclose(lower[1:], upper[:-1])
            np.testing.assert_allclose(upper - lower, band._cell_widths())

    def test_quantile_nodes_reproduce_photon_quadrature_exactly(self):
        band = Bandpass("t", self.wl, self.area, None)
        wl, w = band.photon_quadrature(None)
        for n in (2, 8, 16):
            a = band.photon_quadrature(n)
            b = quantile_nodes(wl, w, n, normalize=False)
            np.testing.assert_array_equal(a[0], b[0])
            np.testing.assert_array_equal(a[1], b[1])

    def test_arf_edge_switch(self):
        """JETFIT_BANDPASS_ARF_EDGES=half restores the earlier half-width edge
        bins (needed to reproduce earlier runs); anything else is refused."""
        path = get_bandpass("uvw2").source_file
        try:
            with patch.dict(os.environ, {"JETFIT_BANDPASS_ARF_EDGES": "half"}):
                self.assertEqual(Bandpass.from_ogip_arf(path, "uvw2").tabulation, "points")
            with patch.dict(os.environ, {"JETFIT_BANDPASS_ARF_EDGES": "full"}):
                self.assertEqual(Bandpass.from_ogip_arf(path, "uvw2").tabulation, "bins")
            with patch.dict(os.environ, {"JETFIT_BANDPASS_ARF_EDGES": "wide"}):
                with self.assertRaises(ValueError):
                    Bandpass.from_ogip_arf(path, "uvw2")
        finally:
            get_bandpass.cache_clear()

    def test_refine_photon_cells_conserves_weight(self):
        band = Bandpass("t", self.wl, self.area, None)
        wl, w, lo, hi = band.photon_cells()
        split = np.zeros(wl.size, bool)
        split[[10, 50]] = True
        new_wl, new_w = refine_photon_cells(wl, w, lo, hi, split, breakpoints=[3503.3], subdivisions=8)
        self.assertAlmostEqual(new_w.sum(), 1.0, places=14)
        self.assertEqual(new_wl.size, wl.size - 2 + 8 + 16)   # cell 50 is also cut at the step
        self.assertTrue(np.all(np.diff(new_wl) > 0))


class RefinementTests(unittest.TestCase):
    band = "uvw1"

    def test_no_step_in_band_is_bit_identical_to_unrefined(self):
        params = {"model": {"z": 0.2}, "extinction": {}, "absorption": {}}
        a = _models(bandpass_refine=True).integrate_spectral_bandpass(
            _PowerLaw(), self.band, [1.0, 2.0], params)
        b = _models(bandpass_refine=False).integrate_spectral_bandpass(
            _PowerLaw(), self.band, [1.0, 2.0], params)
        np.testing.assert_array_equal(a, b)

    def test_dust_domain_step_inside_a_cell_is_resolved(self):
        # Dust ends at x = 10.97 um^-1 (rest 911.6 A): at z = 1.25 that step
        # lands at 2051 A, inside UVM2. Put it mid-cell and compare with an
        # exact sum over sub-cells, treating the response as constant per cell.
        response = get_bandpass("uvm2")
        wl, w, lo, hi = response.photon_cells()
        step = 0.5 * (lo[np.searchsorted(lo, 2050.0)] + hi[np.searchsorted(lo, 2050.0)]) + 1.7
        z = step * 10.97 / 1.0e4 - 1.0
        params = {"model": {"z": z}, "extinction": _dust(1.0), "absorption": {}}
        refined = _models(nodes=0).integrate_spectral_bandpass(
            _PowerLaw(), "uvm2", [1.0], params)[0]
        unrefined = _models(bandpass_refine=False, nodes=0).integrate_spectral_bandpass(
            _PowerLaw(), "uvm2", [1.0], params)[0]
        # exact: every cell split into 4000 pieces
        from jetfit.mcmc.trotter_extinction import trotter_source_attenuation
        exact = 0.0
        for c, weight, a, b in zip(wl, w, lo, hi):
            edges = np.linspace(a, b, 4001)
            mid = 0.5 * (edges[1:] + edges[:-1])
            frac = np.log(edges[1:] / edges[:-1]) / np.log(b / a)
            f = (C_ANGSTROM_PER_SECOND / mid / 1e15) ** -0.8
            t = trotter_source_attenuation((1 + z) * 1e4 / mid, _dust(1.0))
            exact += weight * np.sum(frac * f * t)
        self.assertLess(abs(refined / exact - 1), 2e-4)
        self.assertGreater(abs(unrefined / exact - 1), 1e-3)


class InterpolationAndPlacementTests(unittest.TestCase):
    def test_invalid_settings_are_rejected(self):
        with patch.dict(os.environ, {"JETFIT_BANDPASS_INTERPOLATION": "quadratic"}):
            with self.assertRaises(ValueError):
                _models()
        with patch.dict(os.environ, {"JETFIT_BANDPASS_NODE_PLACEMENT": "random"}):
            with self.assertRaises(ValueError):
                _models()

    def test_defaults(self):
        with patch.dict(os.environ, {}, clear=False):
            for key in ("JETFIT_BANDPASS_INTERPOLATION", "JETFIT_BANDPASS_NODE_PLACEMENT",
                        "JETFIT_BANDPASS_REFINE"):
                os.environ.pop(key, None)
            m = _models()
        self.assertEqual((m.bandpass_interpolation, m.bandpass_node_placement, m.bandpass_refine),
                         ("cubic", "transmitted", True))

    def test_legacy_settings_reproduce_the_earlier_algorithm_exactly(self):
        response = get_bandpass("uvw1")
        params = {"model": {"z": 0.5}, "extinction": _dust(0.3), "absorption": {}}
        spec = _SelfAbsorbed(8e14)
        m = _models(**LEGACY)
        got = m.integrate_spectral_bandpass(spec, "uvw1", [1.0, 3.0], params)
        # the pre-2026-09-25 body, written out
        wl, w = response.photon_quadrature(None)
        cw, _ = response.photon_quadrature(16)
        s = np.unique(np.concatenate((wl[:1], cw, wl[-1:])))
        sampled = spec.spectral_flux(None, np.tile(C_ANGSTROM_PER_SECOND / s, 2)).reshape(2, s.size)
        intrinsic = np.exp(np.asarray([np.interp(np.log(wl), np.log(s), np.log(r)) for r in sampled]))
        att = m._node_extinction(1e4 / wl, params, band="uvw1")
        expected = np.sum(intrinsic * att[np.newaxis, :] * w[np.newaxis, :], axis=1)
        np.testing.assert_array_equal(got, expected)

    def test_cubic_meets_target_where_linear_does_not(self):
        # Self-absorption turnover inside UVW1 (measured worst class for linear).
        params = {"model": {"z": 0.0}, "extinction": {}, "absorption": {}}
        worst = {"cubic": 0.0, "linear": 0.0}
        for nu_a in np.geomspace(8e14, 1.6e15, 13):
            full = _models(nodes=0).integrate_spectral_bandpass(
                _SelfAbsorbed(nu_a), "uvw1", [1.0], params)[0]
            for kind in worst:
                est = _models(bandpass_interpolation=kind).integrate_spectral_bandpass(
                    _SelfAbsorbed(nu_a), "uvw1", [1.0], params)[0]
                worst[kind] = max(worst[kind], abs(est / full - 1))
        self.assertLess(worst["cubic"], 1e-3)
        self.assertGreater(worst["linear"], 1e-3)

    def test_transmitted_placement_follows_surviving_photons(self):
        # z = 3.5 with a host absorber: its Lyman-limit cut removes all light
        # blueward of 911.8 * (1+z) = 4103 A, i.e. UVW2's whole main band; the
        # surviving photons are in its red wing. (With the Inoue IGM alone the
        # main band still dominates -- checked -- so the host cut is essential.)
        z = 3.5
        params = {"model": {"z": z}, "extinction": {}, "absorption": {"nhi_host": 1e21}}
        m = _models(igm="inoue2014", host="trotter2011")
        wl, w = get_bandpass("uvw2").photon_quadrature(None)
        att = m._node_extinction(1e4 / wl, params, band="uvw2")
        limit = 911.8 * (1 + z)
        self.assertGreater((w * att)[wl > limit].sum() / (w * att).sum(), 0.999)
        nodes, _ = quantile_nodes(wl, w * att, 16)
        response_nodes, _ = get_bandpass("uvw2").photon_quadrature(16)
        self.assertEqual(np.mean(nodes > limit), 1.0)
        self.assertEqual(np.mean(response_nodes > limit), 0.0)


class SharpModelTests(unittest.TestCase):
    def test_sharp_model_is_sampled_at_every_node(self):
        params = {"model": {"z": 0.3}, "extinction": {}, "absorption": {}}
        n_nodes = get_bandpass("uvw1").photon_quadrature(None)[0].size
        sharp, smooth = _Sharp(), _PowerLaw()
        _models().integrate_spectral_bandpass(sharp, "uvw1", [1.0], params)
        _models().integrate_spectral_bandpass(smooth, "uvw1", [1.0], params)
        self.assertEqual(sharp.calls, [n_nodes])
        self.assertLessEqual(smooth.calls[0], 18)


if __name__ == "__main__":
    unittest.main()
