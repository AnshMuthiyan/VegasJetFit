import importlib

import numpy as np
import pytest

from jetfit.models.powerlawJetVegasDylanSpectrum import (
    PowerlawJetVegasDylanSpectrumModel,
)
from jetfit.models.spheroidShellVegas import (
    SpheroidShellVegasModel,
    spheroid_shell_density_cgs,
    spheroid_shell_local_k,
)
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


def test_structured_wall_shares_spheroid_shell_helpers(monkeypatch):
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

    model = StructuredSpheroidShellVegasDylanSpectrumModel(
        R_bubble=1.0e18,
        n_bubble=2.5,
        omega=0.1,
        q=1.4,
        E_j_core_52=0.05,
        Gamma_0_core_avg=250.0,
        theta_c=0.1,
        theta_v=0.03,
        eps_e=0.1,
        eps_b=0.01,
        p=2.3,
        z=0.5,
        dl28=1.0,
        hmf=0.7,
        k_e=2.0,
        k_g=2.0,
        s=4.0,
    )

    assert model.vegas_model["medium"]["isotropic"] is False
    assert model.ref_radius == pytest.approx(1.0e18)
    assert model.n_inside == pytest.approx(1.0e-4 * model.n_bubble)
    assert model.number_density_cm3(1.0e18, theta=0.0) == pytest.approx(
        0.5 * (1.0 + 1.0e-4) * model.n_bubble
    )

    radii = np.array([0.5e18, 1.0e18, 1.5e18])
    standalone = SpheroidShellVegasModel(
        E52=0.05,
        lf0=250.0,
        theta_c=0.1,
        theta_v=0.03,
        eps_e=0.1,
        eps_b=0.01,
        p=2.3,
        z=0.5,
        R_bubble=1.0e18,
        n_bubble=2.5,
        omega=0.1,
        q=1.4,
        dl28=1.0,
        hmf=0.7,
    )
    assert model.local_k(radii, theta=0.4) == pytest.approx(
        standalone.local_k(radii, theta=0.4)
    )
    assert model.local_k(radii, theta=0.4) == pytest.approx(
        spheroid_shell_local_k(radii, 0.4, 1.0e18, 2.5, 0.1, 1.4)
    )

    monkeypatch.setattr(model, "radii", lambda t: np.full(np.atleast_1d(t).shape, 1.0e18))
    n_eff, k_eff = model.smooth(np.array([0.1, 1.0]))
    assert n_eff == pytest.approx(model.number_density_cm3(np.array([1.0e18, 1.0e18]), theta=model.theta_v))
    assert k_eff == pytest.approx(model.local_k(np.array([1.0e18, 1.0e18]), theta=model.theta_v))
