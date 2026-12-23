"""Final-audit tests (2026-10-06) for the filter-integration implementation.

Two properties that the decision tests do not pin down on their own:

A. Attenuation is applied EXACTLY ONCE and BEFORE response weighting, through
   the full ``MCMCModels.model`` path (band integral + ``model_extinction``),
   with source dust, H I (IGM + host) and Milky Way dust all switched on and
   varying strongly across the band. The production value must equal
       <F> = int F_nu A W dlambda / int W dlambda
   and must differ from every scalar-after-integration alternative and from
   double application.

B. The 3.3 um^-1 crossing decision uses the edges of the cells the quadrature
   integrates (``Bandpass.support_angstrom``), not bin centres, including a
   bluest nonzero cell whose lower edge lies EXACTLY on the boundary.

References are computed independently (dense grid, numpy, re-typed Trotter
Eq. 3.41); production attenuation functions are used only where the test is
about ordering rather than the law itself, and that is stated.
"""
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from dust_extinction.parameter_averages import CCM89

from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    Bandpass,
    requires_bandpass_integration,
)
from jetfit.core.hydrogen_absorption import trotter2011_host_hi_transmission
from jetfit.mcmc.mcmc import MCMCModels
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation

LYA, LL = 1215.67, 911.8


class _Arrays:
    def __init__(self, frequencies, bands):
        self.frequencies = np.asarray(frequencies, dtype=float)
        self.times = np.ones(self.frequencies.size)
        self.wave_numbers = self.frequencies / (C_ANGSTROM_PER_SECOND / 1.0e4)
        self.bands = np.asarray(bands, dtype='U16')
        self.sflux_loc = np.ones(self.frequencies.size, dtype=bool)


class _Observation:
    def __init__(self, frequencies, bands):
        self.as_arrays = _Arrays(frequencies, bands)
        self.length = len(bands)
        self.extinguishable = np.ones(self.length, dtype=bool)
        self.hosts = None


class _PowerLaw:
    def __init__(self, slope=-1.0, **kwargs):
        self.slope = float(slope)

    def spectral_flux(self, times, frequencies):
        return np.ones_like(np.asarray(times, float)) * (
            np.asarray(frequencies, float) / 1.0e15) ** self.slope

    def model(self, observation):
        a = observation.as_arrays
        return self.spectral_flux(a.times, a.frequencies)


def _dust(av):
    return {'av_source_frame': av, 'c2': 1.0, 'c4': 0.5, 'delta_c2_c1': 0.0,
            'delta_c1': 0.0, 'delta_c2_rv': 0.0, 'delta_rv': 0.0,
            'delta_c2_bh': 0.0, 'delta_bh': 0.0, 'delta_x0': 0.0,
            'delta_gamma': 0.0}


def _band(name, wavelength, response, tabulation='points'):
    return Bandpass(canonical_name=name, wavelength_angstrom=np.asarray(wavelength, float),
                    effective_area_cm2=np.asarray(response, float),
                    source_file=Path(f'<synthetic {name}>'), tabulation=tabulation,
                    response_convention='photon', convention_basis='synthetic test curve')


def _trapezoid(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def _dense_average(band, integrand, substeps=16):
    wl = band.wavelength_angstrom
    dense = np.linspace(wl[0], wl[-1], (wl.size - 1) * substeps + 1)
    w = np.interp(dense, wl, band.effective_area_cm2) / dense       # photon measure
    return _trapezoid(integrand(dense) * w, dense) / _trapezoid(w, dense)


def _eq_3_41(wl, z):
    """Re-typed Trotter (2011) Eq. 3.41 (Table 3.6 peaks) at z_abs = lambda/LyA - 1,
    zero below the source Lyman limit, one redward of observed LyA."""
    wl = np.asarray(wl, float)
    t = np.ones_like(wl)
    t[wl < LL * (1 + z)] = 0.0
    f = (wl >= LL * (1 + z)) & (wl < LYA * (1 + z))
    za = wl[f] / LYA - 1.0
    tau = (np.exp(-0.20184 + np.tan(np.radians(41.4538)) * (za - 4.10))
           + np.exp(1.18711 + np.tan(np.radians(79.12)) * (za - 6.15)))
    t[f] = np.exp(-np.where(za > 0, tau, 0.0))
    return t


# --- A. attenuation exactly once, before weighting --------------------------------
class AttenuationAppliedOnceTests(unittest.TestCase):
    Z, AV, EBV_MW, NHI = 3.4, 1.0, 0.15, 1.0e20

    def setUp(self):
        wl = np.arange(4000.0, 6600.0 + 1.0, 1.0)
        resp = 0.5 * (np.tanh((wl - 4300.0) / 60.0) - np.tanh((wl - 6300.0) / 60.0))
        self.band = _band('syn-strong', wl, resp)
        pivot_nu = C_ANGSTROM_PER_SECOND / self.band.pivot_wavelength_angstrom
        # Row 0: integrated synthetic band. Row 1: a generic label (monochromatic).
        self.generic_nu = C_ANGSTROM_PER_SECOND / 7000.0
        self.obs = _Observation([pivot_nu, self.generic_nu], ['syn-strong', 'generic'])
        self.params = {
            'model': {'z': self.Z, 'slope': -1.0},
            'extinction': {**_dust(self.AV), 'ebv_milky_way': self.EBV_MW},
            'absorption': {'nhi_host': self.NHI},
        }

    def _attenuation(self, wl):
        """A(lambda) = source dust x Trotter IGM x host DLA x Milky Way.
        The IGM is the independent re-typed Eq. 3.41; dust and host DLA laws
        are production's evaluators (this test is about ORDERING)."""
        z = self.Z
        return (trotter_source_attenuation((1 + z) * 1e4 / wl, _dust(self.AV))
                * _eq_3_41(wl, z)
                * trotter2011_host_hi_transmission(wl, z, self.NHI)
                * CCM89(Rv=3.1).extinguish(1e4 / wl, Ebv=self.EBV_MW))

    def test_full_model_path_equals_integral_of_attenuated_spectrum(self):
        getter = lambda n: self.band if str(n) == 'syn-strong' else None  # noqa: E731
        with patch('jetfit.mcmc.mcmc.get_bandpass', getter):
            m = MCMCModels(self.obs, _PowerLaw, ext_model=CCM89,
                           bandpass_integration='verified', bandpass_nodes=16,
                           source_extinction_model='trotter2011',
                           igm_absorption_model='trotter2011',
                           host_hi_absorption_model='trotter2011')
            got_band, got_generic = m.model(self.params)

        flux = lambda wl: _PowerLaw().spectral_flux(np.ones(wl.size), C_ANGSTROM_PER_SECOND / wl)  # noqa: E731
        a_dense = self._attenuation(np.linspace(4000, 6600, 2601))
        a_dense = a_dense[a_dense > 0]
        self.assertGreater(a_dense.max() / a_dense.min(), 10.0,
                           'attenuation does not vary strongly enough across the band')

        right = _dense_average(self.band, lambda wl: flux(wl) * self._attenuation(wl))
        unatt = _dense_average(self.band, flux)
        pivot = np.array([self.band.pivot_wavelength_angstrom])
        a_pivot = float(self._attenuation(pivot)[0])
        a_mean = _dense_average(self.band, self._attenuation)
        wrong = {
            'integrate, then A(pivot)': unatt * a_pivot,
            'integrate, then band-mean A': unatt * a_mean,
            'attenuated integral, then A(pivot) again (double)': right * a_pivot,
            'attenuated integral, then band-mean A again (double)': right * a_mean,
        }
        self.assertLess(abs(got_band / right - 1), 1e-3)
        for label, value in wrong.items():
            self.assertGreater(abs(value / right - 1), 1e-2, label)
            self.assertGreater(abs(got_band / value - 1), 1e-2, label)

        # The monochromatic row receives the same attenuation exactly once,
        # at its own wavelength.
        wl_g = np.array([C_ANGSTROM_PER_SECOND / self.generic_nu])
        expected_generic = float(flux(wl_g)[0] * self._attenuation(wl_g)[0])
        self.assertLess(abs(got_generic / expected_generic - 1), 1e-9)

    def test_integrated_row_is_not_touched_by_model_extinction(self):
        getter = lambda n: self.band if str(n) == 'syn-strong' else None  # noqa: E731
        with patch('jetfit.mcmc.mcmc.get_bandpass', getter):
            m = MCMCModels(self.obs, _PowerLaw, ext_model=CCM89,
                           bandpass_integration='verified', bandpass_nodes=16,
                           source_extinction_model='trotter2011',
                           igm_absorption_model='trotter2011',
                           host_hi_absorption_model='trotter2011')
            band_only = float(m.integrate_spectral_bandpass(
                _PowerLaw(), 'syn-strong', [1.0], self.params)[0])
            full = float(m.model(self.params)[0])
        self.assertEqual(full, band_only)


# --- B. 3.3 um^-1 crossing on cell edges -------------------------------------------
class CrossingOnCellEdgesTests(unittest.TestCase):
    # z = 0.65 puts the boundary at exactly 5000.0 A observed:
    # (1 + 0.65) * 1e4 / 5000.0 == 3.3 in IEEE double.
    Z = 0.65
    EDGE = 5000.0

    def test_float_premise(self):
        self.assertEqual((1.0 + self.Z) * 1e4 / self.EDGE, 3.3)

    def _bins(self, lowest_edge, n=200, width=10.0, faint=None, zero_bins_blueward=0):
        """10 A contiguous bins ("bins" tabulation, OGIP-ARF-like) starting at
        ``lowest_edge``; optional zero-response bins blueward of it."""
        lower = lowest_edge - width * zero_bins_blueward
        centres = lower + width * (np.arange(n + zero_bins_blueward) + 0.5)
        resp = np.ones_like(centres)
        resp[:zero_bins_blueward] = 0.0
        if faint is not None:
            resp[zero_bins_blueward] = faint
        return _band('syn-bins', centres, resp, tabulation='bins')

    def test_no_crossing(self):
        band = self._bins(self.EDGE + 300.0)
        self.assertGreater(band.support_angstrom()[0], self.EDGE)
        self.assertFalse(requires_bandpass_integration(band, self.Z))

    def test_ordinary_crossing(self):
        band = self._bins(self.EDGE - 500.0)
        self.assertTrue(requires_bandpass_integration(band, self.Z))

    def test_crossing_only_through_a_tiny_tail(self):
        # Main response 5200-7200 A (all redward); a 1e-9 wing in 10 A bins
        # from 4990 A, so exactly one tail bin [4990, 5000] lies beyond x = 3.3.
        centres = 4995.0 + 10.0 * np.arange(221)
        resp = np.where(centres > 5200.0, 1.0, 1e-9)
        band = _band('syn-tail', centres, resp, tabulation='bins')
        self.assertEqual(band.support_angstrom()[0], 4990.0)
        self.assertTrue(requires_bandpass_integration(band, self.Z))
        # Same curve with that one tail bin zeroed: no part reaches past the
        # boundary any more (its blue edge is then exactly 5000 A -> see the
        # edge test), and with two bins zeroed it is clearly below.
        resp2 = resp.copy(); resp2[:2] = 0.0
        self.assertFalse(requires_bandpass_integration(
            _band('syn-tail2', centres, resp2, tabulation='bins'), self.Z))

    def test_boundary_exactly_on_a_cell_edge(self):
        band = self._bins(self.EDGE)                    # bluest nonzero cell is [5000, 5010]
        lo, _ = band.support_angstrom()
        self.assertEqual(lo, self.EDGE)
        centre_x = (1 + self.Z) * 1e4 / band.wavelength_angstrom[0]
        self.assertLess(centre_x, 3.3)                  # a bin-centre rule would say "no"
        self.assertTrue(requires_bandpass_integration(band, self.Z))   # edge rule: x_max >= 3.3
        # One part in 1e12 redward of the boundary: no longer reaches it.
        nudged = self._bins(self.EDGE * (1 + 1e-12))
        self.assertFalse(requires_bandpass_integration(nudged, self.Z))
        # A zero-response cell beyond the boundary does not count.
        with_zero = self._bins(self.EDGE + 10.0, zero_bins_blueward=2)
        self.assertLess(with_zero.wavelength_angstrom[0], self.EDGE)
        self.assertFalse(requires_bandpass_integration(with_zero, self.Z))

    def test_point_samples_use_half_cells_toward_the_boundary(self):
        # Point-sampled curve: the bluest nonzero sample owns half the gap to
        # its (zero) neighbour, the cell the quadrature integrates.
        wl = np.array([4990.0, 5010.0, 5100.0, 5200.0])
        band = _band('syn-points', wl, [0.0, 1.0, 1.0, 1.0])
        self.assertEqual(band.support_angstrom()[0], 5000.0)
        self.assertTrue(requires_bandpass_integration(band, self.Z))

    def test_selection_stays_configurable(self):
        band = self._bins(self.EDGE + 300.0)            # below the boundary
        getter = lambda n: band  # noqa: E731
        obs = _Observation([C_ANGSTROM_PER_SECOND / band.pivot_wavelength_angstrom], ['syn-bins'])
        p = {'model': {'z': self.Z, 'slope': 1.5}, 'extinction': {}, 'absorption': {}}
        with patch('jetfit.mcmc.mcmc.get_bandpass', getter):
            sel = MCMCModels(obs, _PowerLaw, bandpass_integration='verified', bandpass_nodes=None,
                             bandpass_selective=True)
            default = MCMCModels(obs, _PowerLaw, bandpass_integration='verified', bandpass_nodes=None)
            self.assertFalse(default.bandpass_selective)   # integrate-all default (1ee3c215)
            alln = MCMCModels(obs, _PowerLaw, bandpass_integration='verified', bandpass_nodes=None,
                              bandpass_selective=False)
            self.assertTrue(sel.bandpass_selective)
            self.assertFalse(alln.bandpass_selective)
            mono = float(sel.model(p)[0])
            integ = float(alln.model(p)[0])
        self.assertEqual(mono, float(_PowerLaw(1.5).spectral_flux(np.ones(1), obs.as_arrays.frequencies)[0]))
        self.assertNotEqual(integ, mono)


if __name__ == '__main__':
    unittest.main()
