import importlib

import numpy as np
import pytest

from jetfit.models.powerlawJetVegasDylanSpectrum import (
    PowerlawJetVegasDylanSpectrumModel,
)
from jetfit.models.spheroidShellVegas import spheroid_shell_density_cgs
from jetfit.models.structuredSpheroidShellVegasDylanSpectrum import (
    StructuredSpheroidShellVegasDylanSpectrumModel,
)


def test_only_medium_changes_for_same_campaign_jet_inputs(monkeypatch):
    base = importlib.import_module("jetfit.models.powerlawVegas")
    wall = importlib.import_module(
        "jetfit.models.structuredSpheroidShellVegasDylanSpectrum"
    )
    monkeypatch.setattr(base, "PowerLawJet", lambda **kw: kw)
    monkeypatch.setattr(base, "Observer", lambda **kw: kw)
    monkeypatch.setattr(base, "Radiation", lambda **kw: kw)
    monkeypatch.setattr(base, "Model", lambda **kw: kw)
    monkeypatch.setattr(base, "Medium", lambda **kw: kw)
    monkeypatch.setattr(wall, "Medium", lambda **kw: kw)
    monkeypatch.setattr(wall, "spheroid_shell_medium_native", None)

    shared = dict(
        E_j_core_52=0.05, Gamma_0_core_avg=250.0,
        theta_c=0.1, theta_v=0.03, eps_e=0.1, eps_b=0.01,
        p=2.3, z=0.5, dl28=1.0, hmf=0.7,
        k_e=2.0, k_g=2.0, s=4.0,
        vegas_resolution_phi=0.15,
        vegas_resolution_theta=0.5,
        vegas_resolution_t=15.0,
    )
    old = PowerlawJetVegasDylanSpectrumModel(n017=1.0, k=0.0, **shared)
    new = StructuredSpheroidShellVegasDylanSpectrumModel(
        R_bubble=1.0e18, n_bubble=1.0, omega=0.1, q=1.4, **shared
    )

    for key in ("jet", "observer", "fwd_rad", "resolutions"):
        assert old.vegas_model[key] == new.vegas_model[key]
    assert old.vegas_model["medium"] != new.vegas_model["medium"]
    assert old.smooth_fast_to_slow_transition
    assert new.smooth_fast_to_slow_transition
    assert "smooth_fast_to_slow_transition" not in new.vegas_model["fwd_rad"]
    radius = np.array([0.8e18, 1.0e18, 1.2e18])
    expected = spheroid_shell_density_cgs(
        radius, 0.4, 1.0e18, 1.0, 0.1, 1.4,
        0.7 * 1.67262192e-24,
    )
    assert new.mass_density_cgs(radius, theta=0.4) == pytest.approx(expected)
    assert new.is_valid


def test_optional_request_anchor_is_prepended_and_removed(monkeypatch):
    seen = []

    def fake_flux(self, times, frequencies, **kwargs):
        seen.append((np.asarray(times), np.asarray(frequencies)))
        return np.asarray(times) * 100.0

    monkeypatch.setattr(PowerlawJetVegasDylanSpectrumModel, "spectral_flux", fake_flux)
    model = object.__new__(StructuredSpheroidShellVegasDylanSpectrumModel)
    model.request_anchor_seconds = 1.0
    times = np.array([5.0, 2.0, 3.0])
    frequencies = np.array([50.0, 20.0, 30.0])
    result = model.spectral_flux(times, frequencies)
    assert result == pytest.approx(times * 100.0)
    assert seen[0][0] == pytest.approx([1.0 / 86400.0, 2.0, 3.0, 5.0])
    assert seen[0][1] == pytest.approx([20.0, 20.0, 30.0, 50.0])
    with pytest.raises(ValueError, match="precede"):
        model.spectral_flux(np.array([0.0]), np.array([20.0]))
