"""Tests for the 2026-10 filter-integration / absorption team decisions.

Each test encodes one scientific decision, not an implementation detail:

1. The response curve's provenance decides the integration measure:
   photon-counting responses use R dlambda/lambda, energy-counting responses
   (e.g. Bessell 1990, SVO DetectorType=0) use T dlambda/lambda^2, and a
   response of unknown convention is refused rather than guessed.
2. Attenuation is a function of wavelength multiplied into the spectrum
   BEFORE response integration:
       spectrum x dust(lambda) x hydrogen(lambda) -> response integration,
   never integration followed by a scalar attenuation.
3. Hydrogen absorption that covers only part of a band attenuates only that
   part (catches the superseded whole-filter scalar).
4. The Trotter IGM is continuous in wavelength (Eq. 3.41 at each
   wavelength's own z_abs = lambda/1215.67 - 1), and a broad filter across
   the forest gets the response-weighted average of that function.
5. 3.3 um^-1 rule: a band is integrated when its actual response crosses
   x = 3.3 um^-1 at the burst redshift -- including through a faint tail;
   no fractional threshold, no clipped tails.

References are computed independently: the expected attenuation is re-typed
from Trotter (2011) Eq. 3.41 / Table 3.6 and the band integrals are done on a
dense grid with numpy, never through jetfit.core.bandpass quadrature.
"""
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    Bandpass,
    get_bandpass,
    requires_bandpass_integration,
)
from jetfit.mcmc.mcmc import MCMCModels
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation

LYA = 1215.67
LL = 911.8


# --- fixtures ----------------------------------------------------------------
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
    """F_nu ~ nu^slope -- smooth, so integration error is negligible."""

    def __init__(self, slope=-2.0, **kwargs):
        self.slope = float(slope)

    def spectral_flux(self, times, frequencies):
        return np.ones_like(np.asarray(times, float)) * (
            np.asarray(frequencies, float) / 1.0e15
        ) ** self.slope

    def model(self, observation):
        arrays = observation.as_arrays
        return self.spectral_flux(arrays.times, arrays.frequencies)


def _dust(av):
    return {
        'av_source_frame': av, 'c2': 1.0, 'c4': 0.5,
        'delta_c2_c1': 0.0, 'delta_c1': 0.0, 'delta_c2_rv': 0.0,
        'delta_rv': 0.0, 'delta_c2_bh': 0.0, 'delta_bh': 0.0,
        'delta_x0': 0.0, 'delta_gamma': 0.0,
    }


def _synthetic_band(name, blue, red, convention='photon', spacing=1.0, edge=60.0,
                    tail=None):
    """Smooth-edged top hat sampled every ``spacing`` A (point samples).

    ``tail=(blue_tail, level)`` appends a flat faint wing of relative height
    ``level`` from ``blue_tail`` up to the main band.
    """
    start = blue - 3 * edge if tail is None else tail[0]
    wavelength = np.arange(start, red + 3 * edge + spacing, spacing)
    response = 0.5 * (np.tanh((wavelength - blue) / edge * 3)
                      - np.tanh((wavelength - red) / edge * 3))
    if tail is not None:
        wing = (wavelength >= tail[0]) & (wavelength < blue - edge)
        response[wing] = np.maximum(response[wing], tail[1])
    response[response < 1e-12] = 0.0
    return Bandpass(
        canonical_name=name,
        wavelength_angstrom=wavelength,
        effective_area_cm2=response,
        source_file=Path(f'<synthetic {name}>'),
        tabulation='points',
        response_convention=convention,
        convention_basis='synthetic test curve',
    )


def _trapezoid(y, x):
    return float(np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(x)))


def _dense_band_average(band, integrand, measure, substeps=8):
    """Independent band average: response linearly interpolated onto a dense
    grid, trapezoid rule, measure 'photon' (1/lambda) or 'energy'
    (1/lambda^2). Uses only the raw tabulated values."""
    wl = np.asarray(band.wavelength_angstrom, float)
    resp = np.asarray(band.effective_area_cm2, float)
    dense = np.linspace(wl[0], wl[-1], (wl.size - 1) * substeps + 1)
    r = np.interp(dense, wl, resp)
    m = r / dense if measure == 'photon' else r / dense ** 2
    return _trapezoid(integrand(dense) * m, dense) / _trapezoid(m, dense)


def _eq_3_41_continuous(wl, z):
    """Trotter (2011) Eq. 3.41, Table 3.6 peaks, at z_abs = lambda/LyA - 1;
    zero blueward of the source Lyman limit; one redward of source LyA."""
    wl = np.asarray(wl, float)
    t = np.ones_like(wl)
    t[wl < LL * (1 + z)] = 0.0
    forest = (wl >= LL * (1 + z)) & (wl < LYA * (1 + z))
    z_abs = wl[forest] / LYA - 1.0
    b1, t1, z1 = -0.20184, np.radians(41.4538), 4.10
    b2, t2, z2 = 1.18711, np.radians(79.1200), 6.15
    tau = np.exp(b1 + np.tan(t1) * (z_abs - z1)) + np.exp(b2 + np.tan(t2) * (z_abs - z2))
    t[forest] = np.exp(-np.where(z_abs > 0, tau, 0.0))
    return t


def _wrapper(bands, *, igm='none', selective=None, nodes=16):
    names = [b.canonical_name for b in bands]
    lookup = {b.canonical_name: b for b in bands}
    frequencies = [C_ANGSTROM_PER_SECOND / b.pivot_wavelength_angstrom for b in bands]
    obs = _Observation(frequencies, names)
    getter = lambda name: lookup.get(str(name))  # noqa: E731
    with patch('jetfit.mcmc.mcmc.get_bandpass', getter):
        wrapper = MCMCModels(
            obs, _PowerLaw, ext_model=None, bandpass_integration='verified',
            bandpass_nodes=nodes, bandpass_selective=selective,
            source_extinction_model='trotter2011', igm_absorption_model=igm,
        )
    return wrapper, getter


def _band_flux(band, z, *, av=0.0, igm='none', slope=-2.0):
    wrapper, getter = _wrapper([band], igm=igm, selective=False)
    params = {'model': {'z': z, 'slope': slope},
              'extinction': _dust(av) if av else {}, 'absorption': {}}
    with patch('jetfit.mcmc.mcmc.get_bandpass', getter):
        return float(wrapper.integrate_spectral_bandpass(
            _PowerLaw(slope), band.canonical_name, [1.0], params)[0])


def _intrinsic(wl, slope=-2.0):
    return (C_ANGSTROM_PER_SECOND / np.asarray(wl, float) / 1.0e15) ** slope


def _rel(a, b):
    return abs(a / b - 1.0)


# --- 1. response measure follows provenance ------------------------------------
class ResponseMeasureTests(unittest.TestCase):
    # A broad band and a steep spectrum, so the two measures differ by > 1%.
    BLUE, RED = 4000.0, 9000.0

    def _check(self, convention, expected_measure, other_measure):
        band = _synthetic_band(f'syn-{convention}', self.BLUE, self.RED, convention)
        got = _band_flux(band, z=0.0)
        expected = _dense_band_average(band, _intrinsic, expected_measure)
        alternative = _dense_band_average(band, _intrinsic, other_measure)
        self.assertGreater(_rel(alternative, expected), 1e-2,
                           'test is not discriminating between measures')
        self.assertLess(_rel(got, expected), 1e-4)
        self.assertGreater(_rel(got, alternative), 1e-2)

    def test_photon_counting_response_uses_photon_measure(self):
        self._check('photon', 'photon', 'energy')

    def test_energy_counting_response_uses_frequency_uniform_measure(self):
        # Energy measure T dlambda/lambda^2 is Trotter Eq. 3.47's
        # frequency-uniform average -- correct for an energy-counter curve.
        self._check('energy', 'energy', 'photon')

    def test_real_curves_carry_their_documented_conventions(self):
        for name in ('uvw2', 'uvm2', 'uvw1', 'uvot-u', 'uvot-b', 'uvot-v'):
            self.assertEqual(get_bandpass(name).response_convention, 'photon', name)
            self.assertIn('OGIP ARF', get_bandpass(name).convention_basis)
        for name in ('F775W', 'F125W'):
            self.assertEqual(get_bandpass(name).response_convention, 'photon', name)
            self.assertIn('DetectorType', get_bandpass(name).convention_basis)

    def test_unknown_convention_is_refused_not_guessed(self):
        band = _synthetic_band('syn-unknown', self.BLUE, self.RED, 'unknown')
        with self.assertRaisesRegex(ValueError, 'response convention unknown'):
            _wrapper([band])
        with self.assertRaises(ValueError):
            band.quadrature(None)
        # With integration off the band is simply monochromatic: no error.
        obs = _Observation([1e15], ['syn-unknown'])
        with patch('jetfit.mcmc.mcmc.get_bandpass', lambda n: band):
            MCMCModels(obs, _PowerLaw, ext_model=None, bandpass_integration='off')


# --- 2. attenuation ordering -------------------------------------------------------
class AttenuationOrderingTests(unittest.TestCase):
    def test_dust_and_hydrogen_multiply_the_spectrum_before_integration(self):
        # Broad UV band at z = 3 crossing source-frame Ly-alpha, with dust.
        z, av = 3.0, 1.0
        band = _synthetic_band('syn-order', 4000.0, 6000.0, 'photon')
        got = _band_flux(band, z, av=av, igm='trotter2011')

        def dust(wl):
            return trotter_source_attenuation((1 + z) * 1e4 / wl, _dust(av))

        right = _dense_band_average(
            band, lambda wl: _intrinsic(wl) * dust(wl) * _eq_3_41_continuous(wl, z),
            'photon', substeps=16)
        unattenuated = _dense_band_average(band, _intrinsic, 'photon')
        pivot = band.pivot_wavelength_angstrom
        # Wrong orderings: integrate first, then one scalar attenuation --
        # either evaluated at the pivot or as the band-averaged transmission.
        scalar_at_pivot = unattenuated * float(dust(np.array([pivot]))[0]) * float(
            _eq_3_41_continuous(np.array([pivot]), z)[0])
        mean_t = _dense_band_average(
            band, lambda wl: dust(wl) * _eq_3_41_continuous(wl, z), 'photon', 16)
        scalar_mean = unattenuated * mean_t

        self.assertLess(_rel(got, right), 1e-3)
        self.assertGreater(_rel(scalar_at_pivot, right), 1e-2)
        self.assertGreater(_rel(scalar_mean, right), 1e-2)
        self.assertGreater(_rel(got, scalar_mean), 1e-2)


# --- 3. partial-band hydrogen -------------------------------------------------------
class PartialBandHydrogenTests(unittest.TestCase):
    def test_only_the_part_of_the_band_in_the_forest_is_absorbed(self):
        # Band 4000-6000 A at z = 3.4: observed LyA = 5349 A splits it.
        z = 3.4
        band = _synthetic_band('syn-partial', 4000.0, 6000.0, 'photon')
        lya_obs = LYA * (1 + z)
        self.assertTrue(4000.0 < lya_obs < 6000.0)

        got = _band_flux(band, z, igm='trotter2011')
        redward_only = _dense_band_average(
            band, lambda wl: _intrinsic(wl) * (wl >= lya_obs), 'photon', 16)
        full = _dense_band_average(band, _intrinsic, 'photon')
        expected = _dense_band_average(
            band, lambda wl: _intrinsic(wl) * _eq_3_41_continuous(wl, z), 'photon', 16)

        self.assertLess(_rel(got, expected), 1e-3)
        # Redward flux passes untouched: result exceeds the redward-only part
        # and is below the unabsorbed band.
        self.assertGreater(got, redward_only)
        self.assertLess(got, full)
        # Superseded whole-filter scalar (one T at the forest's mean z_abs
        # applied to every wavelength) is measurably wrong.
        forest = lambda wl: (wl >= LL * (1 + z)) & (wl < lya_obs)  # noqa: E731
        z_f = (_dense_band_average(band, lambda wl: forest(wl) * (wl / LYA - 1), 'photon', 16)
               / _dense_band_average(band, lambda wl: forest(wl).astype(float), 'photon', 16))
        t_f = float(_eq_3_41_continuous(np.array([LYA * (1 + z_f)]), z)[0])
        whole_filter_scalar = full * t_f
        self.assertGreater(_rel(whole_filter_scalar, expected), 1e-2)


# --- 4. continuous IGM over a broad real filter --------------------------------------
class ContinuousIgmBroadFilterTests(unittest.TestCase):
    def test_f775w_across_the_forest_gets_response_weighted_continuous_igm(self):
        band = get_bandpass('F775W')
        for z in (5.29, 6.3):
            got = float(_real_band_flux('F775W', z, igm='trotter2011'))
            expected = _dense_band_average(
                band, lambda wl: _intrinsic(wl) * _eq_3_41_continuous(wl, z), 'photon', 16)
            self.assertLess(_rel(got, expected), 1e-3, f'z={z}')
        # At z = 6.3 the band lies inside the forest: transmission varies
        # across it, so one transmission at the mean z_abs is not the answer.
        z = 6.3
        full = _dense_band_average(band, _intrinsic, 'photon')
        z_mean = (_dense_band_average(band, lambda wl: wl / LYA - 1, 'photon', 16))
        t_mean = float(_eq_3_41_continuous(np.array([LYA * (1 + z_mean)]), z)[0])
        self.assertGreater(_rel(full * t_mean, expected), 1e-2)


def _real_band_flux(name, z, *, igm='none', slope=-2.0, selective=False):
    response = get_bandpass(name)
    obs = _Observation([C_ANGSTROM_PER_SECOND / response.pivot_wavelength_angstrom], [name])
    wrapper = MCMCModels(
        obs, _PowerLaw, ext_model=None, bandpass_integration='verified',
        bandpass_nodes=16, bandpass_selective=selective,
        source_extinction_model='trotter2011', igm_absorption_model=igm,
    )
    params = {'model': {'z': z, 'slope': slope}, 'extinction': _dust(0.0), 'absorption': {}}
    return wrapper.model(params)[0]


# --- 5. 3.3 um^-1 crossing -----------------------------------------------------------
class CrossingRuleTests(unittest.TestCase):
    """x_rest = (1+z) * 1e4 / lambda[A]; x >= 3.3 um^-1 <=> lambda <= (1+z)*3030 A."""

    Z = 0.5          # boundary at 4545.5 A observed
    # Not -2: for F_nu ~ nu^-2 the photon-weighted band mean equals the value
    # at the pivot exactly, which would hide the integrated/monochromatic
    # difference these tests look for.
    SLOPE = 1.0

    def _selective_flux(self, band):
        wrapper, getter = _wrapper([band], selective=True)
        params = {'model': {'z': self.Z, 'slope': self.SLOPE},
                  'extinction': _dust(0.0), 'absorption': {}}
        with patch('jetfit.mcmc.mcmc.get_bandpass', getter):
            return float(wrapper.model(params)[0])

    def _monochromatic(self, band):
        return float(_intrinsic(np.array([band.pivot_wavelength_angstrom]), self.SLOPE)[0])

    def _integrated(self, band):
        return _dense_band_average(band, lambda wl: _intrinsic(wl, self.SLOPE), 'photon')

    def _assert_path(self, band, integrate):
        self.assertEqual(requires_bandpass_integration(band, self.Z), integrate)
        got = self._selective_flux(band)
        target = self._integrated(band) if integrate else self._monochromatic(band)
        self.assertLess(_rel(got, target), 1e-4)
        self.assertGreater(_rel(self._integrated(band), self._monochromatic(band)), 1e-5)

    def test_entirely_below_boundary_is_monochromatic(self):
        self._assert_path(_synthetic_band('syn-below', 6000.0, 8000.0, edge=20.0), False)

    def test_entirely_above_boundary_is_integrated(self):
        self._assert_path(_synthetic_band('syn-above', 2500.0, 3800.0, edge=20.0), True)

    def test_cleanly_crossing_is_integrated(self):
        self._assert_path(_synthetic_band('syn-cross', 3800.0, 6000.0, edge=20.0), True)

    def test_crossing_only_through_a_faint_tail_is_integrated(self):
        # Main band redward of the boundary; a 1e-4 wing reaches 4400 A.
        band = _synthetic_band('syn-tail', 5200.0, 7000.0, edge=20.0, tail=(4400.0, 1e-4))
        clipped = _synthetic_band('syn-clip', 5200.0, 7000.0, edge=20.0)
        self.assertFalse(requires_bandpass_integration(clipped, self.Z))
        self._assert_path(band, True)

    def test_real_uvot_v_crosses_through_its_tail_at_090424_redshift(self):
        response = get_bandpass('uvot-v')
        z = 0.544
        self.assertTrue(requires_bandpass_integration(response, z))
        # Most of the response is below the boundary; it still integrates.
        wl, w = response.quadrature(None)
        beyond = np.sum(w[(1 + z) * 1e4 / wl >= 3.3])
        self.assertLess(beyond, 0.05)
        sel = float(_real_band_flux('uvot-v', z, selective=True, slope=self.SLOPE))
        allint = float(_real_band_flux('uvot-v', z, selective=False, slope=self.SLOPE))
        mono = float(_intrinsic(np.array([response.pivot_wavelength_angstrom]), self.SLOPE)[0])
        self.assertNotEqual(sel, mono)
        self.assertEqual(sel, allint)

    def test_no_fractional_threshold_parameter_exists(self):
        band = _synthetic_band('syn-tail2', 5200.0, 7000.0, edge=20.0, tail=(4400.0, 1e-4))
        with self.assertRaises(TypeError):
            requires_bandpass_integration(band, self.Z, min_crossing_weight_fraction=0.05)


if __name__ == '__main__':
    unittest.main()
