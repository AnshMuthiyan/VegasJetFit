"""Provenance of each band's photometric treatment (verification protocol §8).

The response actually used for a band must be visible: an instrument
response, a canonical-system passband, or monochromatic evaluation (and why).
Generic labels must stay monochromatic -- their instrument is not recorded.

Most importantly, ``MCMCModels.bandpass_treatment`` must agree with what
``model_bandpasses`` actually does, row by row, in every mode; otherwise the
recorded provenance could silently disagree with the likelihood.

Needs the real environment (mcmc.py imports emcee/astropy); run with your
usual runner, e.g. ``python -m pytest test/mcmc/test_bandpass_provenance.py``.
"""
import unittest
from unittest.mock import patch

import numpy as np

from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    get_bandpass,
    response_source,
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
        return (1.0 + np.asarray(times, float)) * (np.asarray(frequencies, float) / 1e15) ** self.slope

    def model(self, observation):
        a = observation.as_arrays
        return self.spectral_flux(a.times, a.frequencies)


LABELS = ['uvw2', 'uvot-v', 'F775W', 'r', 'R', 'Ic', 'J', 'sdss-r', 'bessell-v']


def _observation():
    freqs = []
    for label in LABELS:
        response = get_bandpass(label)
        freqs.append(C_ANGSTROM_PER_SECOND / response.pivot_wavelength_angstrom
                     if response is not None else 5e14)
    return _Observation(np.ones(len(LABELS)), freqs, LABELS)


class ResponseSourceTests(unittest.TestCase):
    def test_instrument_labels(self):
        for label in ('uvw2', 'uvw1', 'uvm2', 'uvot-u', 'uvot-b', 'uvot-v', 'F775W', 'F125W'):
            self.assertEqual(response_source(label)['kind'], 'instrument', label)

    def test_generic_labels_stay_monochromatic_with_reason(self):
        for label in ('r', 'R', 'Rc', 'I', 'Ic', 'g', 'i', 'z', 'J', 'H', 'K', 'B', 'V'):
            source = response_source(label)
            self.assertEqual(source['kind'], 'monochromatic', label)
            self.assertIn('instrument not recorded', source['reason'])

    def test_canonical_labels_without_files_are_monochromatic(self):
        for label in ('sdss-r', 'bessell-v', 'uvot-white'):
            source = response_source(label)
            if get_bandpass(label) is None:
                self.assertEqual(source['kind'], 'monochromatic', label)
                self.assertIn('absent', source['reason'])

    def test_agrees_with_get_bandpass(self):
        for label in LABELS + ['uvot-white', 'nonsense']:
            self.assertEqual(response_source(label)['kind'] == 'monochromatic',
                             get_bandpass(label) is None, label)


class TreatmentMatchesLikelihoodTests(unittest.TestCase):
    """bandpass_treatment must match model_bandpasses' integrated mask."""

    def _check(self, **kwargs):
        obs = _observation()
        wrapper = MCMCModels(obs, _PowerLawAfterglow, ext_model=None, **kwargs)
        for z in (0.0, 0.544, 2.2, 6.3):
            params = {'model': {'slope': -0.7, 'z': z}}
            if wrapper.bandpass_enabled:
                _, integrated = wrapper.model_bandpasses(
                    _PowerLawAfterglow(), _PowerLawAfterglow().model(obs), params)
            else:
                integrated = np.zeros(obs.length, dtype=bool)
            report = wrapper.bandpass_treatment(z)
            for label, flag in zip(LABELS, integrated):
                self.assertEqual(report[label]['treatment'] == 'integrated', bool(flag),
                                 f'{label} z={z} {kwargs}')
        return report

    def test_disabled(self):
        report = self._check(bandpass_integration='none')
        self.assertTrue(all(v['treatment'] == 'monochromatic' for v in report.values()))

    def test_verified(self):
        report = self._check(bandpass_integration='verified')
        self.assertEqual(report['uvw2']['treatment'], 'integrated')
        self.assertEqual(report['r']['treatment'], 'monochromatic')
        self.assertEqual(report['r']['response_source'], 'monochromatic')

    def test_verified_selective(self):
        self._check(bandpass_integration='verified', bandpass_selective=True)

    def test_verified_selective_predicate_false(self):
        with patch('jetfit.mcmc.mcmc.requires_bandpass_integration', return_value=False):
            report = self._check(bandpass_integration='verified', bandpass_selective=True)
        self.assertIn('selective mode', report['uvw2']['reason'])


if __name__ == '__main__':
    unittest.main()
