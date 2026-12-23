"""Tests for the redshift-dependent selective-integration wiring added to
MCMCModels.model_bandpasses (2026-09-22 filter-integration sync).

This needs the real dev environment (astropy, emcee, dust_extinction) and
cannot be run in the sandbox that produced it -- run it there:

    cd VegasJetFit
    .venv\\Scripts\\python.exe -m pytest test_bandpass_selective_integration.py -v
    # or drop it into test/mcmc/ and run with your usual test runner.

Fixtures (_Arrays/_Observation/_PowerLawAfterglow/_zero_dust) are copied
verbatim from test/core/test_bandpass.py so this file is self-contained and
follows the same conventions.
"""
import os
import unittest
from unittest.mock import patch

import numpy as np

from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    available_bandpasses,
    get_bandpass,
    requires_bandpass_integration,
)
from jetfit.mcmc.mcmc import MCMCModels


class _Arrays:
    def __init__(self, times, frequencies, bands):
        self.times = np.asarray(times, dtype=float)
        self.frequencies = np.asarray(frequencies, dtype=float)
        self.wave_numbers = self.frequencies / (C_ANGSTROM_PER_SECOND / 1.0e4)
        self.bands = np.asarray(bands, dtype='U10')
        self.sflux_loc = np.ones(self.times.size, dtype=bool)


class _Observation:
    def __init__(self, times, frequencies, bands):
        self.as_arrays = _Arrays(times, frequencies, bands)
        self.length = len(times)
        self.extinguishable = np.ones(self.length, dtype=bool)
        self.hosts = None


class _PowerLawAfterglow:
    def __init__(self, slope=-0.7, z=0.0, **kwargs):
        self.slope = float(slope)

    def spectral_flux(self, times, frequencies):
        times = np.asarray(times, dtype=float)
        frequencies = np.asarray(frequencies, dtype=float)
        return (1.0 + times) * (frequencies / 1.0e15) ** self.slope

    def model(self, observation):
        arrays = observation.as_arrays
        return self.spectral_flux(arrays.times, arrays.frequencies)


def _zero_dust():
    return {
        'av_source_frame': 0.0,
        'c2': 1.0, 'c4': 0.5,
        'delta_c2_c1': 0.0, 'delta_c1': 0.0, 'delta_c2_rv': 0.0,
        'delta_rv': 0.0, 'delta_c2_bh': 0.0, 'delta_bh': 0.0,
        'delta_x0': 0.0, 'delta_gamma': 0.0,
    }


class BandpassSelectiveIntegrationDefaultsTests(unittest.TestCase):
    def test_selective_mode_defaults_off_and_is_configurable(self):
        # Jonathan Keohane, 1ee3c215 (2026-10-07): every verified response is
        # integrated by default; the x = 3.3 um^-1 selective shortcut is opt-in
        # (bandpass_selective=True or JETFIT_BANDPASS_SELECTIVE=1).
        obs = _Observation([1.0], [1.0e15], ['uvw2'])
        with patch.dict(os.environ, {}, clear=False):
            os.environ.pop('JETFIT_BANDPASS_SELECTIVE', None)
            wrapper = MCMCModels(obs, _PowerLawAfterglow, ext_model=None)
        self.assertFalse(wrapper.bandpass_selective)

        wrapper_on = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None, bandpass_selective=True,
        )
        self.assertTrue(wrapper_on.bandpass_selective)
        with patch.dict(os.environ, {'JETFIT_BANDPASS_SELECTIVE': '1'}):
            wrapper_env_on = MCMCModels(obs, _PowerLawAfterglow, ext_model=None)
        self.assertTrue(wrapper_env_on.bandpass_selective)

        wrapper_off = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None, bandpass_selective=False,
        )
        self.assertFalse(wrapper_off.bandpass_selective)
        with patch.dict(os.environ, {'JETFIT_BANDPASS_SELECTIVE': '0'}):
            wrapper_env_off = MCMCModels(obs, _PowerLawAfterglow, ext_model=None)
        self.assertFalse(wrapper_env_off.bandpass_selective)

        wrapper_threshold = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None,
            bandpass_selective=True, bandpass_x_threshold=5.0,
        )
        self.assertEqual(wrapper_threshold.bandpass_x_threshold, 5.0)

    def test_selective_off_reproduces_prior_unconditional_integration(self):
        """With bandpass_selective switched off, behavior must be identical
        to the earlier unconditional mode: every band with a verified
        response is integrated regardless of redshift (UVW2 crosses anyway,
        so this also matches the selective default here).
        """
        uvw2 = get_bandpass('uvw2')
        pivot_nu = C_ANGSTROM_PER_SECOND / uvw2.pivot_wavelength_angstrom
        obs = _Observation([1.0, 1.0], [pivot_nu, 4.81e14], ['uvw2', 'r'])
        params = {'model': {'slope': -0.7, 'z': 0.05}, 'extinction': _zero_dust()}
        with patch.dict(os.environ, {'JETFIT_BANDPASS_INTEGRATION': '1',
                                     'JETFIT_BANDPASS_SELECTIVE': '0'}):
            wrapper = MCMCModels(obs, _PowerLawAfterglow, ext_model=None)
        self.assertFalse(wrapper.bandpass_selective)
        modeled = wrapper.model(params)

        wavelength, weight = uvw2.quadrature(None)
        frequencies = C_ANGSTROM_PER_SECOND / wavelength
        expected_uvw2 = np.sum(
            _PowerLawAfterglow(slope=-0.7).spectral_flux(
                np.ones(wavelength.size), frequencies
            ) * weight
        )
        expected_r = _PowerLawAfterglow(slope=-0.7).spectral_flux(1.0, 4.81e14)
        np.testing.assert_allclose(modeled, [expected_uvw2, expected_r], rtol=1e-12)


class BandpassSelectiveIntegrationWiringTests(unittest.TestCase):
    """Isolate the wiring in model_bandpasses from the real shape of any
    particular archived response curve by patching the predicate directly.
    requires_bandpass_integration's own correctness is covered separately
    in test_bandpass_selection.py.
    """

    def test_selective_mode_skips_integration_when_predicate_says_unneeded(self):
        uvw2 = get_bandpass('uvw2')
        pivot_nu = C_ANGSTROM_PER_SECOND / uvw2.pivot_wavelength_angstrom
        obs = _Observation([1.0], [pivot_nu], ['uvw2'])
        params = {'model': {'slope': -0.7, 'z': 0.544}, 'extinction': _zero_dust()}
        # bandpass_integration must ALSO be enabled: bandpass_selective only
        # narrows which bands model_bandpasses touches -- model() only calls
        # model_bandpasses at all when self.bandpass_enabled is set. Missing
        # this would make the test pass for the wrong reason (model_bandpasses
        # never running, rather than running and skipping).
        wrapper = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None,
            bandpass_integration='verified', bandpass_selective=True,
        )
        with patch('jetfit.mcmc.mcmc.requires_bandpass_integration', return_value=False):
            modeled = wrapper.model(params)[0]
        # Falls through to the historical monochromatic path: the afterglow
        # evaluated once at the observation's own frequency, not integrated
        # through the response curve.
        expected = _PowerLawAfterglow(slope=-0.7).spectral_flux(1.0, pivot_nu)
        self.assertAlmostEqual(float(modeled), float(expected), places=12)

    def test_selective_mode_still_integrates_when_predicate_says_needed(self):
        uvw2 = get_bandpass('uvw2')
        pivot_nu = C_ANGSTROM_PER_SECOND / uvw2.pivot_wavelength_angstrom
        obs = _Observation([1.0], [pivot_nu], ['uvw2'])
        params = {'model': {'slope': -0.7, 'z': 0.544}, 'extinction': _zero_dust()}
        wrapper = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None,
            bandpass_integration='verified', bandpass_selective=True,
        )
        with patch('jetfit.mcmc.mcmc.requires_bandpass_integration', return_value=True):
            modeled = wrapper.model(params)[0]

        wavelength, weight = uvw2.photon_quadrature(None)
        frequencies = C_ANGSTROM_PER_SECOND / wavelength
        expected = np.sum(
            _PowerLawAfterglow(slope=-0.7).spectral_flux(
                np.ones(wavelength.size), frequencies
            ) * weight
        )
        self.assertAlmostEqual(float(modeled), float(expected), places=12)

    def test_predicate_is_called_with_this_observations_redshift(self):
        obs = _Observation([1.0], [1.0e15], ['uvw2'])
        params = {'model': {'slope': -0.7, 'z': 3.21}, 'extinction': _zero_dust()}
        wrapper = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None,
            bandpass_integration='verified', bandpass_selective=True,
        )
        with patch(
            'jetfit.mcmc.mcmc.requires_bandpass_integration',
            return_value=False,
        ) as mocked:
            wrapper.model(params)
        self.assertEqual(mocked.call_count, 1)
        _, called_z = mocked.call_args.args[:2]
        self.assertAlmostEqual(called_z, 3.21, places=12)


class BandpassSelectiveIntegrationRealCurveTests(unittest.TestCase):
    """These exercise requires_bandpass_integration against the real
    archived UVOT/HST curves (not mocked), so they need the real from_ogip_arf
    / from_svo_votable loaders and cannot run against the astropy stub used
    in test_bandpass_selection.py.
    """

    def test_every_verified_filter_requires_integration_at_extreme_redshift(self):
        # (1+z)*1e4/3.3 at z=6.318 is ~22178 A -- redder than any plausible
        # UVOT/HST red leak, so every verified filter must cross the
        # boundary here regardless of its exact archived shape.
        for name in available_bandpasses():
            response = get_bandpass(name)
            self.assertTrue(
                requires_bandpass_integration(response, redshift=6.318),
                f"{name} should require integration at z=6.318",
            )

    def test_absurdly_high_threshold_disables_integration_for_every_filter(self):
        for name in available_bandpasses():
            response = get_bandpass(name)
            self.assertFalse(
                requires_bandpass_integration(
                    response, redshift=6.318, x_threshold=1.0e6,
                )
            )

    def test_end_to_end_absurd_threshold_falls_back_to_central_wavelength(self):
        # z=0.544 (not an extreme redshift) deliberately reused from
        # test_bandpass.py's own zero-attenuation baseline
        # (test_supported_filter_is_integrated_and_generic_filter_is_unchanged),
        # which already proves ext_model=None + _zero_dust() + no igm/host
        # kwargs gives an exact, unattenuated match at this redshift. The
        # absurdly high x_threshold, not the redshift, is what this test is
        # exercising.
        uvw2 = get_bandpass('uvw2')
        pivot_nu = C_ANGSTROM_PER_SECOND / uvw2.pivot_wavelength_angstrom
        obs = _Observation([1.0], [pivot_nu], ['uvw2'])
        params = {'model': {'slope': -0.7, 'z': 0.544}, 'extinction': _zero_dust()}
        wrapper = MCMCModels(
            obs, _PowerLawAfterglow, ext_model=None,
            bandpass_integration='verified',
            bandpass_selective=True, bandpass_x_threshold=1.0e6,
        )
        modeled = wrapper.model(params)[0]
        expected = _PowerLawAfterglow(slope=-0.7).spectral_flux(1.0, pivot_nu)
        self.assertAlmostEqual(float(modeled), float(expected), places=12)


if __name__ == '__main__':
    unittest.main()
