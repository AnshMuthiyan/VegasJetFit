# Spheroidal wind-bubble wall model for VegasJetFit using a power-law structured jet
# and the volume-symmetric (Method B) logistic transition from n_inside = n_bubble * 1e-4 to n_bubble.
import math
import numpy as np

from jetfit.models.powerlawVegas import powerlawVegasModel
from jetfit.models.vegas_resolution import (
    model_kwargs_with_resolution,
    resolve_vegas_resolutions,
)

try:
    from VegasAfterglow import (
        GaussianJet,
        Medium,
        Model,
        Observer,
        PowerLawJet,
        Radiation,
        TophatJet,
    )
    try:
        from VegasAfterglow.native import gil_free
    except ImportError:
        gil_free = None
    _HAS_VEGASAFTERGLOW = True
except ImportError:
    _HAS_VEGASAFTERGLOW = False
    gil_free = None


N_INSIDE_RATIO = 1.0e-4
TWO_LN_9_OVER_3 = 2.0 * math.log(9.0) / 3.0


def spheroid_bubble_radius(theta, R_bubble, q):
    """
    Spheroidal midpoint radius R_theta(theta, q):
        R_theta(theta, q) = R_bubble / sqrt(cos^2(theta) + q^2 * sin^2(theta))
    """
    cos_t = np.cos(theta)
    sin_t = np.sin(theta)
    return R_bubble / np.sqrt(cos_t * cos_t + (q * q) * (sin_t * sin_t))


def spheroid_shell_number_density_cm3(r, theta, R_bubble, n_bubble, omega, q, n_inside=None):
    """
    Vectorized/scalar evaluation of the Method B spheroidal wall number-density profile [cm^-3]:
        n_inside = n_bubble * 10^-4  (unless overridden via n_inside)
        n(r, theta) = n_inside + (n_bubble - n_inside) / (
            1 + exp(-(2 ln 9 / (3 * omega)) * ((r / R_theta(theta, q))^3 - 1))
        )
    """
    r_arr = np.asarray(r, dtype=float)
    r_safe = np.maximum(r_arr, 1.0)
    r_theta = spheroid_bubble_radius(theta, R_bubble, q)
    u3_minus_1 = (r_safe / r_theta) ** 3 - 1.0
    z = -(TWO_LN_9_OVER_3 / omega) * u3_minus_1
    z_clipped = np.clip(z, -500.0, 500.0)
    s = 1.0 / (1.0 + np.exp(z_clipped))
    floor = n_bubble * 1.0e-4 if n_inside is None else float(n_inside)
    n = floor + (n_bubble - floor) * s
    if np.ndim(r) == 0 and np.ndim(theta) == 0:
        return float(np.asarray(n))
    return n


def spheroid_shell_density_cgs(r, theta, R_bubble, n_bubble, omega, q, m_mol=0.7 * 1.67262192e-24, n_inside=None):
    """Return mass density rho(r, theta) = m_mol * n(r, theta) [g cm^-3]."""
    return m_mol * spheroid_shell_number_density_cm3(
        r, theta, R_bubble, n_bubble, omega, q, n_inside=n_inside
    )


def spheroid_shell_local_k(radius_cm, theta, R_bubble, n_bubble, omega, q, n_inside=None):
    """Return local logarithmic density slope k(r, theta) = -d ln(n) / d ln(r)."""
    r_arr = np.asarray(radius_cm, dtype=float)
    r_safe = np.maximum(r_arr, 1.0)
    r_theta = spheroid_bubble_radius(theta, R_bubble, q)
    u3 = (r_safe / r_theta) ** 3
    z = -(TWO_LN_9_OVER_3 / omega) * (u3 - 1.0)
    z_clipped = np.clip(z, -500.0, 500.0)
    s = 1.0 / (1.0 + np.exp(z_clipped))

    # dS / d ln(r) = (2 ln 9 / omega) * u^3 * S * (1 - S)
    ds_dlnr = (3.0 * TWO_LN_9_OVER_3 / omega) * u3 * s * (1.0 - s)
    floor = n_bubble * N_INSIDE_RATIO if n_inside is None else float(n_inside)
    delta_n = n_bubble - floor
    n = floor + delta_n * s
    k_eff = -(delta_n * ds_dlnr) / np.maximum(n, 1.0e-300)
    if np.ndim(radius_cm) == 0 and np.ndim(theta) == 0:
        return float(np.asarray(k_eff))
    return k_eff


if gil_free is not None:
    @gil_free
    def spheroid_shell_medium_native(phi, theta, r, R_bubble, n_bubble, omega, q, m_mol):
        r_safe = r if r > 1.0 else 1.0
        cos_theta = math.cos(theta)
        sin_theta = math.sin(theta)
        denom = math.sqrt(cos_theta * cos_theta + q * q * sin_theta * sin_theta)

        # u = r / R_theta(theta, q) = r * sqrt(cos^2(theta) + q^2 * sin^2(theta)) / R_bubble
        u = r_safe * denom / R_bubble
        u3_minus_1 = u * u * u - 1.0

        # z = -(2 * ln(9) / (3 * omega)) * (u^3 - 1)
        z = -(1.464816384890813 / omega) * u3_minus_1

        if z > 500.0:
            s = 0.0
        elif z < -500.0:
            s = 1.0
        else:
            s = 1.0 / (1.0 + math.exp(z))

        n_inside = n_bubble * 1.0e-4
        n = n_inside + (n_bubble - n_inside) * s
        return m_mol * n

    @gil_free
    def spheroid_shell_medium_native_floor(phi, theta, r, R_bubble, n_bubble, n_inside, omega, q, m_mol):
        r_safe = r if r > 1.0 else 1.0
        cos_theta = math.cos(theta)
        sin_theta = math.sin(theta)
        denom = math.sqrt(cos_theta * cos_theta + q * q * sin_theta * sin_theta)

        u = r_safe * denom / R_bubble
        u3_minus_1 = u * u * u - 1.0

        z = -(1.464816384890813 / omega) * u3_minus_1

        if z > 500.0:
            s = 0.0
        elif z < -500.0:
            s = 1.0
        else:
            s = 1.0 / (1.0 + math.exp(z))

        n = n_inside + (n_bubble - n_inside) * s
        return m_mol * n
else:
    spheroid_shell_medium_native = None
    spheroid_shell_medium_native_floor = None


class SpheroidShellVegasModel(powerlawVegasModel):
    """
    VegasAfterglow adapter for the spheroidal wind-bubble conduction wall (Method B)
    with a power-law structured jet (k_e=2, k_g=2, s=4 by default):

        R_theta(theta, q) = R_bubble / sqrt(cos^2(theta) + q^2 * sin^2(theta))

        n_inside = n_bubble * 10^-4

        n(r, theta) = n_inside + (n_bubble - n_inside) / (
            1 + exp(-2 * ln(9) / (3 * omega) * ((r / R_theta(theta, q))^3 - 1))
        )

        rho(r, theta) = m_mol * n(r, theta)
    """

    N_INSIDE_RATIO = N_INSIDE_RATIO

    def __init__(
        self,
        E52,
        lf0,
        theta_c,
        theta_v,
        eps_e,
        eps_b,
        p,
        z,
        R_bubble=None,
        Radius_bubble=None,
        R_wall=None,
        R_pole=None,
        n_bubble=None,
        rho_bubble=None,
        n_inside=None,
        omega=None,
        w=None,
        q=1.0,
        k_e=2.0,
        k_g=2.0,
        s=4.0,
        jet_type="powerlaw",
        dl28=None,
        dL28=None,
        hmf=0.7,
        **kwargs
    ):
        dl = dl28 if dl28 is not None else dL28
        if dl is None:
            raise ValueError("SpheroidShellVegasModel requires dL28 (or dl28).")

        # Standard physics attributes (already linear from JetFit MCMC)
        self.E_iso52 = float(E52) * 1e52
        self.lf0 = float(lf0)
        self.theta_c = float(theta_c)
        self.theta_v = float(theta_v)
        self.eps_e = float(eps_e)
        self.eps_b = float(eps_b)
        self.p = float(p)
        self.z = float(z)
        self.lumi_dist = float(dl) * 1e28

        # Structured power-law jet parameters (matching Vegas_powerlaw.toml)
        self.k_e = float(k_e) if k_e is not None else 2.0
        self.k_g = float(k_g) if k_g is not None else 2.0
        self.s = float(s) if s is not None else 4.0
        self.jet_type = str(jet_type).lower()

        self.hmf = float(hmf)
        m_p = 1.67262192e-24
        self.m_mol = self.hmf * m_p

        # Resolve polar bubble radius R_bubble [cm]
        r_bub_val = (
            R_bubble
            if R_bubble is not None
            else (
                Radius_bubble
                if Radius_bubble is not None
                else (R_wall if R_wall is not None else R_pole)
            )
        )
        if r_bub_val is None:
            raise ValueError("SpheroidShellVegasModel requires R_bubble.")
        self.R_bubble = float(r_bub_val)
        self.R_wall = self.R_bubble
        self.R_pole = self.R_bubble

        # Resolve transition fractional width omega (accept omega or alias w)
        omega_val = omega if omega is not None else w
        if omega_val is None:
            raise ValueError("SpheroidShellVegasModel requires transition width omega.")
        self.omega = float(omega_val)
        self.w = self.omega

        # Resolve spheroid axis ratio q = c / a
        self.q = float(q)

        # Resolve bubble wall number density n_bubble [cm^-3]
        if n_bubble is not None:
            self.n_bubble = float(n_bubble)
            self.rho_bubble = self.m_mol * self.n_bubble
        elif rho_bubble is not None:
            self.rho_bubble = float(rho_bubble)
            self.n_bubble = self.rho_bubble / self.m_mol
        else:
            raise ValueError("SpheroidShellVegasModel requires n_bubble.")

        # Inner bubble floor density: default n_bubble * 10^-4 unless explicitly supplied.
        self._custom_n_inside = n_inside is not None
        self.n_inside = self.n_bubble * 1.0e-4 if n_inside is None else float(n_inside)
        self.rho_inside = self.m_mol * self.n_inside

        self.medium_type = "spheroid_shell"
        self.ref_radius = self.R_bubble

        self.vegas_resolutions = resolve_vegas_resolutions(
            vegas_resolutions=kwargs.get('vegas_resolutions'),
            vegas_resolution_phi=kwargs.get('vegas_resolution_phi'),
            vegas_resolution_theta=kwargs.get('vegas_resolution_theta'),
            vegas_resolution_t=kwargs.get('vegas_resolution_t')
        )

        self._setup_model()

    def _setup_model(self):
        if not _HAS_VEGASAFTERGLOW:
            raise ImportError("VegasAfterglow is not installed or failed to import.")

        # Power-law structured jet (matching Vegas_powerlaw.toml)
        if self.jet_type == "powerlaw":
            self.vegas_jet = PowerLawJet(
                theta_c=self.theta_c,
                E_iso=self.E_iso52,
                Gamma0=self.lf0,
                k_e=self.k_e,
                k_g=self.k_g,
            )
        elif self.jet_type == "gaussian":
            self.vegas_jet = GaussianJet(
                theta_c=self.theta_c,
                E_iso=self.E_iso52,
                Gamma0=self.lf0,
            )
        elif self.jet_type == "tophat":
            self.vegas_jet = TophatJet(
                theta_c=self.theta_c,
                E_iso=self.E_iso52,
                Gamma0=self.lf0,
            )
        else:
            raise ValueError(f"Unknown jet_type: {self.jet_type}")

        # Medium setup
        if self._custom_n_inside and spheroid_shell_medium_native_floor is not None:
            rho_cb = spheroid_shell_medium_native_floor(
                R_bubble=self.R_bubble,
                n_bubble=self.n_bubble,
                n_inside=self.n_inside,
                omega=self.omega,
                q=self.q,
                m_mol=self.m_mol,
            )
        elif not self._custom_n_inside and spheroid_shell_medium_native is not None:
            rho_cb = spheroid_shell_medium_native(
                R_bubble=self.R_bubble,
                n_bubble=self.n_bubble,
                omega=self.omega,
                q=self.q,
                m_mol=self.m_mol,
            )
        else:
            def rho_cb(phi, theta, r):
                return spheroid_shell_density_cgs(
                    r=r,
                    theta=theta,
                    R_bubble=self.R_bubble,
                    n_bubble=self.n_bubble,
                    omega=self.omega,
                    q=self.q,
                    m_mol=self.m_mol,
                    n_inside=self.n_inside if self._custom_n_inside else None,
                )

        self.vegas_medium = Medium(rho=rho_cb, isotropic=False)

        self.vegas_observer = Observer(
            lumi_dist=self.lumi_dist,
            z=self.z,
            theta_obs=self.theta_v,
        )

        self.vegas_radiation = Radiation(
            eps_e=self.eps_e,
            eps_B=self.eps_b,
            p=self.p,
        )

        self.vegas_model = Model(
            **model_kwargs_with_resolution(
                jet=self.vegas_jet,
                medium=self.vegas_medium,
                observer=self.vegas_observer,
                radiation=self.vegas_radiation,
                resolutions=self.vegas_resolutions,
            )
        )

    @property
    def is_valid(self) -> bool:
        """Check if model parameters are physically valid."""
        return (
            (self.eps_b + self.eps_e) < 1.0
            and self.p >= 2.0
            and self.theta_c > 0.0
            and self.lf0 > 1.0
            and self.R_bubble > 0.0
            and self.n_bubble > 0.0
            and 0.0 < self.n_inside <= 0.5 * self.n_bubble
            and self.omega > 0.0
            and self.q > 0.0
        )

    def number_density_cm3(self, radius_cm, theta=0.0):
        """Return number density n(r, theta) [cm^-3] along polar angle theta (default 0)."""
        return spheroid_shell_number_density_cm3(
            r=radius_cm,
            theta=theta,
            R_bubble=self.R_bubble,
            n_bubble=self.n_bubble,
            omega=self.omega,
            q=self.q,
            n_inside=self.n_inside if self._custom_n_inside else None,
        )

    def mass_density_cgs(self, radius_cm, theta=0.0):
        """Return mass density rho(r, theta) [g cm^-3] (defaults to polar axis theta=0)."""
        return self.m_mol * self.number_density_cm3(radius_cm, theta=theta)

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
        """Return n(r, theta_v) and k(r, theta_v) along the LOS radius history."""
        t_arr = np.atleast_1d(t)
        radii = np.asarray(self.radii(t_arr), dtype=float)
        n_eff = self.number_density_cm3(radii, theta=self.theta_v)
        k_eff = self.local_k(radii, theta=self.theta_v)
        return n_eff, k_eff


