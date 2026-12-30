"""Keep the merged numerical-grid contract consistent across model paths."""

import unittest
from types import SimpleNamespace

import numpy as np

from jetfit.models.powerlawVegas import powerlawVegasModel
from jetfit.models.structuredSpheroidShellVegasDylanSpectrum import (
    StructuredSpheroidShellVegasDylanSpectrumModel,
)


class _NativeGrid:
    def flux_density_grid(self, times_seconds, frequencies):
        days = np.asarray(times_seconds, dtype=float) / 86400.0
        nu = np.asarray(frequencies, dtype=float)
        flux_mjy = days[None, :] * (nu[:, None] / 1e9) ** -0.5
        return SimpleNamespace(total=flux_mjy * 1e-26)


class _ValidPowerlaw(powerlawVegasModel):
    @property
    def is_valid(self):
        return True


class _Observations:
    def __init__(self):
        self.as_arrays = SimpleNamespace(
            times=np.array([3.0, 1.0, 2.0, 1.0]),
            sflux_loc=np.array([False, False, False, False]),
            iflux_loc=np.array([True, True, False, False]),
            sindex_loc=np.array([False, False, True, True]),
        )

    def times(self):
        return self.as_arrays.times

    def int_lowers(self):
        return np.full(4, 1e9)

    def int_uppers(self):
        return np.full(4, 4e9)


class SpectralGridMergeTest(unittest.TestCase):
    def test_grid_is_time_major_and_preserves_unsorted_times(self):
        model = object.__new__(_ValidPowerlaw)
        model.vegas_model = _NativeGrid()
        grid = model.spectral_flux_grid([3.0, 1.0, 2.0], [1e9, 4e9])
        np.testing.assert_allclose(grid, [[3.0, 1.5], [1.0, 0.5], [2.0, 1.0]])

    def test_batched_integrated_flux_and_spectral_index(self):
        model = object.__new__(_ValidPowerlaw)
        model.vegas_model = _NativeGrid()
        result = model.model(_Observations())
        expected_integrals = np.array([3.0, 1.0]) * 2e-17
        np.testing.assert_allclose(result[:2], expected_integrals, rtol=1e-12)
        np.testing.assert_allclose(result[2:], [-0.5, -0.5], rtol=1e-12)

    def test_wall_anchor_keeps_time_major_layout(self):
        model = object.__new__(StructuredSpheroidShellVegasDylanSpectrumModel)
        model.vegas_model = _NativeGrid()
        model.request_anchor_seconds = 1.0
        grid = model.spectral_flux_grid([3.0, 1.0], [1e9, 4e9])
        np.testing.assert_allclose(grid, [[3.0, 1.5], [1.0, 0.5]])


if __name__ == "__main__":
    unittest.main()
