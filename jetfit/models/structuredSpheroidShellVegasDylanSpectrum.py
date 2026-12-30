"""Ansh's angular wall with the historical structured jet and spectrum."""

import numpy as np

from VegasAfterglow import Medium

from jetfit.models.powerlawJetVegasDylanSpectrum import (
    PowerlawJetVegasDylanSpectrumModel,
)
from jetfit.models.powerlawVegas import powerlawVegasModel
from jetfit.models.spheroidShellVegas import (
    N_INSIDE_RATIO,
    spheroid_shell_density_cgs,
    spheroid_shell_local_k,
    spheroid_shell_medium_native,
    spheroid_shell_medium_native_floor,
    spheroid_shell_number_density_cm3,
)


class StructuredSpheroidShellVegasDylanSpectrumModel(
    PowerlawJetVegasDylanSpectrumModel
):
    """Replace only the CSM of the selected 15-event power-law campaign."""

    def __init__(
        self, *args, R_bubble, n_bubble, omega, q, hmf=0.7,
        n_inside=None, request_anchor_seconds=None, **kwargs,
    ):
        self.R_bubble = float(R_bubble)
        self.n_bubble = float(n_bubble)
        self._custom_n_inside = n_inside is not None
        self.n_inside = self.n_bubble * N_INSIDE_RATIO if n_inside is None else float(n_inside)
        self.omega = float(omega)
        self.q = float(q)
        self.request_anchor_seconds = (
            None if request_anchor_seconds is None
            else float(request_anchor_seconds)
        )
        if self.request_anchor_seconds is not None and not (
            np.isfinite(self.request_anchor_seconds)
            and self.request_anchor_seconds > 0.0
        ):
            raise ValueError("request_anchor_seconds must be finite and positive")
        super().__init__(
            *args,
            n017=self.n_bubble,
            k=0.0,
            n_ism=self.n_bubble,
            hmf=hmf,
            medium_type='spheroid_shell',
            **kwargs,
        )
        self.ref_radius = self.R_bubble

    def spectral_flux(self, t, nu, **kwargs):
        if self.request_anchor_seconds is None:
            return super().spectral_flux(t, nu, **kwargs)

        times = np.atleast_1d(np.asarray(t, dtype=float))
        frequencies = np.atleast_1d(np.asarray(nu, dtype=float))
        if times.size == 0 or not np.all(np.isfinite(times)):
            raise ValueError("observer times must be finite and nonempty")
        if frequencies.size == 1:
            frequencies = np.full(times.size, frequencies[0], dtype=float)
        if frequencies.size != times.size:
            raise ValueError("time and frequency arrays must be paired")

        anchor_days = self.request_anchor_seconds / 86400.0
        if anchor_days >= float(times.min()):
            raise ValueError("request anchor must precede all requested times")
        order = np.argsort(times, kind="stable")
        anchored_times = np.concatenate(([anchor_days], times[order]))
        anchored_frequencies = np.concatenate((
            [frequencies[order[0]]], frequencies[order],
        ))
        flux = np.asarray(
            super().spectral_flux(anchored_times, anchored_frequencies, **kwargs),
            dtype=float,
        )[1:]
        result = np.empty_like(flux)
        result[order] = flux
        return result

    def spectral_flux_grid(self, t, nu, **kwargs):
        if self.request_anchor_seconds is None:
            return super().spectral_flux_grid(t, nu, **kwargs)

        times = np.atleast_1d(np.asarray(t, dtype=float))
        frequencies = np.atleast_1d(np.asarray(nu, dtype=float))
        if times.size == 0 or not np.all(np.isfinite(times)):
            raise ValueError("observer times must be finite and nonempty")
        if frequencies.size == 0 or not np.all(np.isfinite(frequencies)):
            raise ValueError("frequencies must be finite and nonempty")

        anchor_days = self.request_anchor_seconds / 86400.0
        if anchor_days >= float(times.min()):
            raise ValueError("request anchor must precede all requested times")
        order = np.argsort(times, kind="stable")
        anchored_times = np.concatenate(([anchor_days], times[order]))
        flux = np.asarray(
            super().spectral_flux_grid(anchored_times, frequencies, **kwargs),
            dtype=float,
        )[1:, :]
        result = np.empty_like(flux)
        result[order, :] = flux
        return result

    def _custom_medium(self):
        mass_per_nucleus = self._PROTON_MASS_G * self.hmf
        if self._custom_n_inside and spheroid_shell_medium_native_floor is not None:
            rho_cb = spheroid_shell_medium_native_floor(
                R_bubble=self.R_bubble,
                n_bubble=self.n_bubble,
                n_inside=self.n_inside,
                omega=self.omega,
                q=self.q,
                m_mol=mass_per_nucleus,
            )
        elif not self._custom_n_inside and spheroid_shell_medium_native is not None:
            rho_cb = spheroid_shell_medium_native(
                R_bubble=self.R_bubble,
                n_bubble=self.n_bubble,
                omega=self.omega,
                q=self.q,
                m_mol=mass_per_nucleus,
            )
        else:
            def rho_cb(phi, theta, radius):
                return spheroid_shell_density_cgs(
                    radius, theta, self.R_bubble, self.n_bubble,
                    self.omega, self.q, mass_per_nucleus,
                    n_inside=self.n_inside if self._custom_n_inside else None,
                )

        return Medium(rho=rho_cb, isotropic=False)

    @property
    def is_valid(self):
        return (
            super().is_valid
            and self.R_bubble > 0.0
            and self.n_bubble > 0.0
            and 0.0 < self.n_inside <= 0.5 * self.n_bubble
            and self.omega > 0.0
            and self.q > 0.0
        )

    def mass_density_cgs(self, radius_cm, theta=0.0):
        return spheroid_shell_density_cgs(
            radius_cm, theta, self.R_bubble, self.n_bubble,
            self.omega, self.q, self._PROTON_MASS_G * self.hmf,
            n_inside=self.n_inside if self._custom_n_inside else None,
        )

    def number_density_cm3(self, radius_cm, theta=0.0):
        return spheroid_shell_number_density_cm3(
            radius_cm, theta, self.R_bubble, self.n_bubble,
            self.omega, self.q,
            n_inside=self.n_inside if self._custom_n_inside else None,
        )

    def radii(self, t, **kwargs):
        """Fast on-axis shock radius track without EATS frequency weighting."""
        return powerlawVegasModel.radii(self, t, **kwargs)

    def local_k(self, radius_cm, theta=0.0):
        """Return local logarithmic density slope k(r, theta) = -d ln(n) / d ln(r)."""
        return spheroid_shell_local_k(
            radius_cm=radius_cm,
            theta=theta,
            R_bubble=self.R_bubble,
            n_bubble=self.n_bubble,
            omega=self.omega,
            q=self.q,
            n_inside=self.n_inside if self._custom_n_inside else None,
        )

    def smooth(self, t, **kwargs):
        """Return n(r) and local k(r) sampled along the on-axis blast-wave radius history."""
        t_arr = np.atleast_1d(t)
        radii = np.asarray(self.radii(t_arr), dtype=float)
        n_eff = self.number_density_cm3(radii, theta=0.0)
        k_eff = self.local_k(radii, theta=0.0)
        return n_eff, k_eff
