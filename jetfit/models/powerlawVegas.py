import os

import numpy as np

from jetfit.core.runtime import radiation_kwargs as _vegas_radiation_kwargs
from jetfit.core.utils import days_to_sec
from jetfit.models.jet_energy import resolve_e_iso52, resolve_gamma0_axis
from jetfit.models.vegas_resolution import (
    model_kwargs_with_resolution,
    resolve_vegas_resolutions,
)

try:
    from VegasAfterglow import Model, ISM, Wind, Medium, TophatJet, GaussianJet, PowerLawJet, Magnetar
    from VegasAfterglow import Observer, Radiation, __version__ as VEGAS_VERSION
    try:
        from VegasAfterglow.native import gil_free
    except ImportError:
        gil_free = None
    _HAS_VEGASAFTERGLOW = True
except ImportError:
    _HAS_VEGASAFTERGLOW = False
    gil_free = None


if gil_free is not None:
    @gil_free
    def power_law_medium_native(phi, theta, r, n017, k, r0, mass_scale):
        r_safe = r if r > 1.0 else 1.0
        return mass_scale * n017 * (r_safe / r0) ** (-k)
else:
    power_law_medium_native = None


"""
Adapter for integrating VegasAfterglow with JetFit's MCMC infrastructure.

This module wraps the VegasAfterglow numerical simulation package and 
adapts it for use with JetFit's MCMC framework.

Notes
-----
VegasAfterglow is a high-performance numerical afterglow simulator that
computes radiation from relativistic blast waves. It supports various jet
structures (tophat, Gaussian, power-law) and circumburst media (ISM, wind).

The model is computationally intensive compared to analytical models, so
multiprocessing is recommended for MCMC fitting.

References
----------
.. [1] VegasAfterglow: https://github.com/YihanWangAstro/VegasAfterglow
"""


class powerlawVegasModel:
    """
    Adapter for the VegasAfterglow numerical afterglow simulator.

    Parameters
    ----------
    E_iso52 : float
        Isotropic equivalent energy [erg] normalized to e52.

    lf0 : float
        Initial Lorentz factor (dimensionless).

    theta_c : float
        Half-opening angle of the jet core [rad].

    theta_v : float
        Viewing angle [rad].

    n_ism : float, optional
        ISM number density [cm^-3]. Use for constant density medium.

    A_star : float, optional
        Wind density parameter. Use for wind medium (rho = A_star / r^2).

    eps_e : float
        Fraction of shock energy in electrons. Must be in [0, 1].

    eps_b : float
        Fraction of shock energy in magnetic field. Must be in [0, 1].

    p : float
        Electron power-law index (dimensionless). Typically p >= 2.

    z : float
        Redshift.

    lumi_dist : float
        Luminosity distance [cm].

    jet_type : str, optional, default='tophat'
        Type of jet structure: 'tophat', 'gaussian', or 'powerlaw'.

    medium_type : str, optional, default='ism'
        Type of circumburst medium: 'ism' or 'wind'.

    k_e : float, optional
        Energy power-law index for structured jets. Default=None (tophat).

    k_g : float, optional
        Lorentz factor power-law index for structured jets. Default=None.

    smooth_fast_to_slow_transition : bool, optional
        Enable the AMPy / Dutton (2025) smoothing across the full
        fast-cooling to slow-cooling transition. This is the descriptive
        native VegasAfterglow name for the historical ``fts=True`` option.

    lateral_spreading : bool, optional, default=False
        Enable VegasAfterglow's experimental lateral-expansion dynamics.
        This is deliberately disabled by default so historical fits retain
        their original non-spreading physical model.

    xi_e : float, optional, default=1
        Fraction of electrons accelerated into the nonthermal distribution.

    ssc, kn, cmb_cooling : bool, optional, default=False
        Enable synchrotron self-Compton emission/cooling, Klein-Nishina
        corrections, and CMB inverse-Compton cooling, respectively.

    reverse_shock : bool, optional, default=False
        Enable reverse-shock emission. By default it uses the forward-shock
        microphysics; explicit reverse-shock values may be supplied.

    magnetar_L0 : float, optional
        Enable magnetar-like energy injection with luminosity
        ``L0 * (1 + t/t0)**(-q)`` when positive.

    References
    ----------
    .. [1] VegasAfterglow: A Numerical Code for GRB Afterglow
    """

    _REF_RADIUS_CM = 1.0e17
    _PROTON_MASS_G = 1.67262192e-24
    _HYDROGEN_MASS_FRACTION = 0.7
    _WIND_ASTAR_NORM = 5.0e11
    
    def __init__(
        self,
        E52=None,
        lf0=None,
        theta_c=None,
        theta_v=None,
        eps_e=None,
        eps_b=None,
        p=None,
        z=None,
        dl28=None,
        n017=None,  # number density at r = 10^17 cm [cm^-3] (log scale in parameters.toml)
        k=None,
        hmf = 0.7,     # density power-law index: n(r) = n017 * (r/r0)^(-k)
        n_ism=None,
        A_star=None,
        k_e=None,
        k_g=None,
        jet_type='tophat',
        medium_type='powerlaw',
        ref_radius=1.0e17,
        smooth_fast_to_slow_transition=False,
        E_j_52=None,
        E_j_core_52=None,
        Gamma_0_core_avg=None,
        vegas_resolutions=None,
        vegas_resolution_phi=None,
        vegas_resolution_theta=None,
        vegas_resolution_t=None,
        lateral_spreading=False,
        xi_e=1.0,
        ssc=False,
        kn=False,
        cmb_cooling=False,
        jet_duration=1.0,
        reverse_shock=False,
        reverse_eps_e=None,
        reverse_eps_b=None,
        reverse_p=None,
        reverse_xi_e=None,
        reverse_ssc=False,
        reverse_kn=False,
        magnetar_L0=None,
        magnetar_t0=1.0e4,
        magnetar_q=2.0,
        vegas_rtol=None,

    ):
        if not _HAS_VEGASAFTERGLOW:
            raise ImportError(
                "VegasAfterglow is not installed or failed to import. "
                "Install it from: https://github.com/YihanWangAstro/VegasAfterglow"
            )

        # NOTE: JetFit already converts "scale=log" parameters to linear
        # So we receive linear values here, NOT log10 values
        self.E_j_52 = E_j_52
        self.E_j_core_52 = E_j_core_52
        self.Gamma_0_core_avg = Gamma_0_core_avg
        self.E_iso52 = resolve_e_iso52(
            E52=E52,
            E_j_52=E_j_52,
            E_j_core_52=E_j_core_52,
            jet_type=jet_type,
            theta_c=theta_c,
            k_e=k_e,
        ) * 1e52  # internal on-axis isotropic-equivalent energy [erg]
        self.lf0 = resolve_gamma0_axis(
            lf0=lf0,
            Gamma_0_core_avg=Gamma_0_core_avg,
            jet_type=jet_type,
            theta_c=theta_c,
            k_g=k_g,
        )
        self.theta_c = theta_c
        self.theta_v = theta_v
        self.eps_e = eps_e         # Already linear (JetFit converted from log10)
        self.eps_b = eps_b         # Already linear (JetFit converted from log10)
        self.p = p
        self.z = z
        self.hmf = hmf
        self.lumi_dist = dl28 * 1e28  # dl28 is linear multiplier, convert to cm
        self.jet_type = jet_type
        self.medium_type = medium_type
        self.n017 = n017           # Already linear (JetFit converted from log10)
        self.k = k                 # Power-law index (linear scale)
        self.n_ism = n_ism
        self.A_star = A_star
        self.k_e = k_e
        self.k_g = k_g
        self.ref_radius = ref_radius  # Reference radius [cm]
        self.smooth_fast_to_slow_transition = bool(smooth_fast_to_slow_transition)
        self.lateral_spreading = bool(lateral_spreading)
        self.xi_e = float(xi_e)
        self.ssc = bool(ssc)
        self.kn = bool(kn)
        self.cmb_cooling = bool(cmb_cooling)
        self.jet_duration = float(jet_duration)
        self.reverse_shock = bool(reverse_shock)
        self.reverse_eps_e = self.eps_e if reverse_eps_e is None else float(reverse_eps_e)
        self.reverse_eps_b = self.eps_b if reverse_eps_b is None else float(reverse_eps_b)
        self.reverse_p = self.p if reverse_p is None else float(reverse_p)
        self.reverse_xi_e = self.xi_e if reverse_xi_e is None else float(reverse_xi_e)
        self.reverse_ssc = bool(reverse_ssc)
        self.reverse_kn = bool(reverse_kn)
        self.magnetar_L0 = None if magnetar_L0 is None else float(magnetar_L0)
        self.magnetar_t0 = float(magnetar_t0)
        self.magnetar_q = float(magnetar_q)
        if not 0.0 < self.xi_e <= 1.0:
            raise ValueError("xi_e must be in (0, 1].")
        if not 0.0 < self.reverse_xi_e <= 1.0:
            raise ValueError("reverse_xi_e must be in (0, 1].")
        if self.kn and not self.ssc:
            raise ValueError("Klein-Nishina corrections require ssc=True.")
        if self.reverse_kn and not self.reverse_ssc:
            raise ValueError("Reverse-shock Klein-Nishina corrections require reverse_ssc=True.")
        if self.jet_duration <= 0.0:
            raise ValueError("jet_duration must be positive.")
        if self.magnetar_L0 is not None and self.magnetar_L0 > 0.0 and self.magnetar_t0 <= 0.0:
            raise ValueError("magnetar_t0 must be positive when energy injection is enabled.")
        self.vegas_resolutions = resolve_vegas_resolutions(
            vegas_resolutions=vegas_resolutions,
            vegas_resolution_phi=vegas_resolution_phi,
            vegas_resolution_theta=vegas_resolution_theta,
            vegas_resolution_t=vegas_resolution_t,
        )
        if vegas_rtol is None:
            env_rtol = os.environ.get("JETFIT_VEGAS_RTOL", "").strip()
            self.vegas_rtol = float(env_rtol) if env_rtol else 1e-6
        else:
            self.vegas_rtol = float(vegas_rtol)


        # Initialize VegasAfterglow components
        self._setup_model()

    @classmethod
    def _native_powerlaw_astar(cls, n017, ref_radius=None):
        """Map n(r0)=n017 onto VegasAfterglow's native Wind(A_star, k) normalization."""
        r0 = cls._REF_RADIUS_CM if ref_radius is None else float(ref_radius)
        return (
            cls._HYDROGEN_MASS_FRACTION
            * cls._PROTON_MASS_G
            * float(n017)
            * r0 * r0
            / cls._WIND_ASTAR_NORM
        )


    def _convert_log_scales(self, params: dict) -> dict:
        """
        Convert known log10-scaled parameters to linear and print diagnostics.
        Returns a new dict with converted values (others kept unchanged).
        """
        log_keys = {
            "E52", "lf0", "nt", "rt", "eps_e", "eps_b",
            "g_host", "r_host", "dl28"
        }

        converted = {}
        print("[vegasafterglow] _convert_log_scales: received parameter dump")
        for k, v in params.items():
            try:
                val = float(v)
            except Exception:
                converted[k] = v
                print(f"[vegasafterglow]  {k}: non-numeric, kept as-is: {v}")
                continue

            if k in log_keys:
                lin = 10.0 ** val
                converted[k] = lin
                print(f"[vegasafterglow]  {k}: received={val} (log10) -> linear={lin}")
            else:
                converted[k] = val
                print(f"[vegasafterglow]  {k}: received={val} (kept)")

        # store for debugging/inspection
        self._params_raw = dict(params)
        self._params_linear = dict(converted)
        return converted

    def _sanity_check_physical(self, params: dict) -> None:
        """Print warnings for common physical constraint violations."""
        # Hot path during MCMC: keep warning I/O opt-in only.
        if os.environ.get("JETFIT_VERBOSE_PHYSICS_WARNINGS", "0") != "1":
            return

        ee = params.get("eps_e")
        eb = params.get("eps_b")
        if ee is not None and eb is not None:
            try:
                if (ee + eb) >= 1.0:
                    print(f"[vegasafterglow][WARN] eps_e + eps_b >= 1 ({ee + eb}) -> invalid (energy fractions)")
            except Exception:
                pass

        pval = params.get("p")
        if pval is not None:
            try:
                if pval < 2.0:
                    print(f"[vegasafterglow][WARN] p < 2 ({pval}) -> unphysical electron index")
            except Exception:
                pass

        lf0 = params.get("lf0")
        if lf0 is not None:
            try:
                if lf0 <= 1.0:
                    print(f"[vegasafterglow][WARN] lf0 <= 1 ({lf0}) -> Lorentz factor must be > 1")
            except Exception:
                pass

        theta_c = params.get("theta_c")
        if theta_c is not None:
            try:
                if theta_c <= 0.0:
                    print(f"[vegasafterglow][WARN] theta_c <= 0 ({theta_c}) -> must be > 0")
            except Exception:
                pass


    def _setup_model(self):
        """Initialize the VegasAfterglow model with current parameters."""

        # Build params dict from instance attributes (already converted in __init__)
        params = {
            "E52": self.E_iso52 / 1e52,  # Convert back for logging
            "E_j_52": self.E_j_52,
            "lf0": self.lf0,             # Already linear from __init__
            "theta_c": self.theta_c,
            "theta_v": self.theta_v,
            "eps_e": self.eps_e,
            "eps_b": self.eps_b,
            "p": self.p,
            "z": self.z,
            "dl28": self.lumi_dist / 1e28,
            "n017": self.n017,
            "k": self.k,
        }
        
        # Run sanity checks on the linear values
        self._sanity_check_physical(params)

        # Reference radius: 10^17 cm
        r0 = self._REF_RADIUS_CM
        # print("[vegasafterglow] Setting up VegasAfterglow Model with parameters:")
        # print(f"  E_iso52: {self.E_iso52} erg")
        # print(f"  lf0: {self.lf0}")
        # print(f"  theta_c: {self.theta_c} rad")
        # print(f"  theta_v: {self.theta_v} rad")
        # print(f"  eps_e: {self.eps_e}")
        # print(f"  eps_b: {self.eps_b}")
        # print(f"  p: {self.p}")
        # print(f"  z: {self.z}")
        # print(f"  lumi_dist: {self.lumi_dist} cm")
        # print(f"  medium_type: {self.medium_type}")
        # print(f"  jet_type: {self.jet_type}")
        # print(f"  n017: {self.n017} cm^-3 at r0={r0} cm")
        # print(f"  k: {self.k}")
        # # Single power-law density profile: n(r) = n017 * (r/r0)^(-k)
        # Returns mass density rho in g/cm^3 for VegasAfterglow Medium
        def power_law_medium(phi, theta, r):
            """
            Single power-law mass density profile.

            Parameters
            ----------
            phi : float or np.ndarray
                Azimuthal angle (not used in this profile)
            theta : float or np.ndarray
                Polar angle (not used in this profile)
            r : float or np.ndarray
                Radius [cm]

            Returns
            -------
            float or np.ndarray
                Mass density [g/cm^3]
            """
            # n017 is already linear (JetFit converted from log10)
            # n(r) = n017 * (r / r0)^(-k)
            n = self.n017 * (r / r0) ** (-self.k)

            # Convert number density to mass density
            # rho = m_p * n, where m_p = 1.67262192e-24 g
            rho = self._PROTON_MASS_G * n * self._HYDROGEN_MASS_FRACTION

            return rho

        # Create medium
        if self.medium_type.lower() == 'spheroid_shell' and hasattr(self, '_custom_medium'):
            medium = self._custom_medium()
        elif self.medium_type.lower() == 'ism':
            if self.n_ism is None:
                raise ValueError("n_ism must be specified for ISM medium")
            medium = ISM(n_ism=self.n_ism)
        elif self.medium_type.lower() == 'wind':
            if self.A_star is None:
                raise ValueError("A_star must be specified for wind medium")
            medium = Wind(A_star=self.A_star)
        elif self.medium_type.lower() == 'powerlaw':
            if os.environ.get("JETFIT_FORCE_PY_POWERLAW_MEDIUM") == "1":
                medium = Medium(rho=power_law_medium, isotropic=True)
            elif os.environ.get("JETFIT_USE_VEGAS_NATIVE_POWERLAW") == "1":
                native_astar = self._native_powerlaw_astar(self.n017, r0)
                self.A_star = native_astar
                try:
                    medium = Wind(A_star=native_astar, n_ism=0.0, n0=np.inf, k_m=self.k)
                except TypeError:
                    medium = Medium(rho=power_law_medium, isotropic=True)
            elif power_law_medium_native is not None:
                medium = Medium(
                    rho=power_law_medium_native(
                        n017=self.n017,
                        k=self.k,
                        r0=r0,
                        mass_scale=self._PROTON_MASS_G * self._HYDROGEN_MASS_FRACTION,
                    ),
                    isotropic=True,
                )
            else:
                medium = Medium(rho=power_law_medium, isotropic=True)
        else:
            raise ValueError(f"Unknown medium_type: {self.medium_type}")

        magnetar = None
        if self.magnetar_L0 is not None and self.magnetar_L0 > 0.0:
            magnetar = Magnetar(L0=self.magnetar_L0, t0=self.magnetar_t0, q=self.magnetar_q)

        # Create jet
        if self.jet_type.lower() == 'tophat':
            jet = TophatJet(
                theta_c=self.theta_c,
                E_iso=self.E_iso52,
                Gamma0=self.lf0,
                spreading=self.lateral_spreading,
                duration=self.jet_duration,
                magnetar=magnetar,
            )
        elif self.jet_type.lower() == 'gaussian':
            jet = GaussianJet(
                theta_c=self.theta_c,
                E_iso=self.E_iso52,
                Gamma0=self.lf0,
                spreading=self.lateral_spreading,
                duration=self.jet_duration,
                magnetar=magnetar,
            )
        elif self.jet_type.lower() == 'powerlaw':
            if self.k_e is None or self.k_g is None:
                raise ValueError("k_e and k_g must be specified for powerlaw jet")
            jet = PowerLawJet(
                theta_c=self.theta_c,
                E_iso=self.E_iso52,
                Gamma0=self.lf0,
                k_e=self.k_e,
                k_g=self.k_g,
                spreading=self.lateral_spreading,
                duration=self.jet_duration,
                magnetar=magnetar,
            )
        else:
            raise ValueError(f"Unknown jet_type: {self.jet_type}")

        # Create observer and radiation
        observer = Observer(
            lumi_dist=self.lumi_dist,
            z=self.z,
            theta_obs=self.theta_v
        )

        radiation = Radiation(**_vegas_radiation_kwargs(
            dict(
                eps_e=self.eps_e,
                eps_B=self.eps_b,
                p=self.p,
                xi_e=self.xi_e,
                ssc=self.ssc,
                kn=self.kn,
            ),
            {
                'cmb_cooling': self.cmb_cooling,
                'smooth_fast_to_slow_transition': self.smooth_fast_to_slow_transition,
            },
        ))

        reverse_radiation = None
        if self.reverse_shock:
            reverse_radiation = Radiation(**_vegas_radiation_kwargs(
                dict(
                    eps_e=self.reverse_eps_e,
                    eps_B=self.reverse_eps_b,
                    p=self.reverse_p,
                    xi_e=self.reverse_xi_e,
                    ssc=self.reverse_ssc,
                    kn=self.reverse_kn,
                ),
                {
                    'smooth_fast_to_slow_transition': self.smooth_fast_to_slow_transition,
                },
            ))

        # Create the model - Note: Model expects (jet, medium, observer, fwd_rad)
        # print(f"DEBUG: Creating VegasAfterglow Model...")
        try:
            self.vegas_model = Model(
                **model_kwargs_with_resolution(
                    jet=jet,
                    medium=medium,
                    observer=observer,
                    radiation=radiation,
                    resolutions=self.vegas_resolutions,
                    reverse_radiation=reverse_radiation,
                ),
                rtol=self.vegas_rtol,
            )
            # print(f"DEBUG: Model created successfully!")
        except Exception as e:
            print(f"DEBUG: Model creation FAILED: {e}")
            raise

    @property
    def is_valid(self) -> bool:
        """Check if model parameters are physically valid."""
        valid = (
            (self.eps_b + self.eps_e) < 1.0 and
            self.p >= 2.0 and
            self.theta_c > 0 and
            self.lf0 > 1
        )
        if self.reverse_shock:
            valid = (
                valid and
                (self.reverse_eps_b + self.reverse_eps_e) < 1.0 and
                self.reverse_p >= 2.0 and
                self.jet_duration > 0.0
            )
        return valid

    def nu_m(self, t, **kwargs):
        """
        Calculate the minimum synchrotron frequency (cooling break).
        
        This extracts nu_m from VegasAfterglow's details.
        
        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].
            
        Returns
        -------
        np.ndarray of float
            Minimum synchrotron frequency [Hz].
        """
        t_sec = days_to_sec(t)
        t_sec = np.atleast_1d(t_sec)

        try:
            # Get details over the time range - details() is a method call with (t_min, t_max)
            details = self.vegas_model.details(t_sec.min(), t_sec.max())
            
            # Extract nu_m from the model's details
            # Shape is typically [phi, theta, time] - take the on-axis value
            nu_m = np.asarray(details.fwd.nu_m[0,0,:]*details.fwd.Doppler[0,0,:]/(1+self.z))
            
            # Get radius and time arrays for comparison with FireballModel
            r_vegas = np.asarray(details.fwd.r[0, 0, :])
            t_obs_vegas = np.asarray(details.fwd.t_obs[0, 0, :])
            
            # Find index closest to requested time for debug output
            idx_mid = len(t_obs_vegas) // 2
            # print(f"Radius VegasAfterglow {r_vegas[idx_mid]:.3e} cm at t_obs={t_obs_vegas[idx_mid]:.3e} s")
            
            # print("[vegasafterglow] nu_m extraction debug (at t_min, on-axis):")
            # print(f"  nu_m: {nu_m[14:18]} Hz")
            # print(f"  t_obs: {details.fwd.t_obs[0,0,14:18]} s, r: {details.fwd.r[0,0,14:18]} cm")
            # print(f"  t_src: {details.fwd.t_comv[0,0,14:18]*details.fwd.Gamma[0,0,14:18]} s")
            # print(f"  nu_mBAd: {details.fwd.nu_m[0,0,14:18]} Hz, B_comv: {details.fwd.B_comv[0,0,14:18]} G, gamma_m: {details.fwd.gamma_m[0,0,14:18]}")
            # print(f"  Doppler: {details.fwd.Doppler[0,0,14:18]}, z: {self.z}")
            
            # Interpolate to match requested times if needed
            if len(nu_m) != len(t_sec):
                t_details = np.asarray(details.fwd.t_obs[0, 0, :])
                nu_m = np.interp(t_sec, t_details, nu_m)
        except Exception as e:
            raise RuntimeError(f"Failed to extract nu_m from VegasAfterglow: {e}")

        return np.atleast_1d(nu_m)
    
    def nu_c(self, t, **kwargs):
        """
        Calculate the cooling frequency.
        
        This extracts nu_c from VegasAfterglow's details.
        
        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].
            
        Returns
        -------
        np.ndarray of float
            Cooling frequency [Hz].
        """
        t_sec = days_to_sec(t)
        t_sec = np.atleast_1d(t_sec)

        try:
            # Get details over the time range - details() is a method call with (t_min, t_max)
            details = self.vegas_model.details(t_sec.min(), t_sec.max())
            
            # Extract nu_c from the model's details
            nu_c = np.asarray(details.fwd.nu_c[0,0,:]*details.fwd.Doppler[0,0,:]/(1+self.z))
            
            # Interpolate to match requested times if needed
            if len(nu_c) != len(t_sec):
                t_details = np.asarray(details.fwd.t_obs[0, 0, :])
                nu_c = np.interp(t_sec, t_details, nu_c)
        except Exception as e:
            raise RuntimeError(f"Failed to extract nu_c from VegasAfterglow: {e}")

        return np.atleast_1d(nu_c)
    
    def nu_a(self, t, **kwargs):
        """
        Calculate the self-absorption frequency.
        
        This extracts nu_a from VegasAfterglow's details.
        
        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].
            
        Returns
        -------
        np.ndarray of float
            Self-absorption frequency [Hz].
        """
        t_sec = days_to_sec(t)
        t_sec = np.atleast_1d(t_sec)
        # pee = self.pee 

        try:
            # Get details over the time range - details() is a method call with (t_min, t_max)
            details = self.vegas_model.details(t_sec.min(), t_sec.max())
            
            # Extract nu_a from the model's details
            nu_a = np.asarray(details.fwd.nu_a[0,0,:]*details.fwd.Doppler[0,0,:]/(1+self.z))
            
            # Interpolate to match requested times if needed
            if len(nu_a) != len(t_sec):
                t_details = np.asarray(details.fwd.t_obs[0, 0, :])
                nu_a = np.interp(t_sec, t_details, nu_a)
        except Exception as e:
            raise RuntimeError(f"Failed to extract nu_a from VegasAfterglow: {e}")

        return np.atleast_1d(nu_a)
    
    def spectrum(self, t, **kwargs):
        """
        Return a dictionary of spectral characteristics at given times.
        ...
        """
        # Get density parameters
        n_eff, k_eff = self.smooth(t, **kwargs)
        
        # Get break frequencies
        nu_m = self.nu_m(t, **kwargs)
        nu_c = self.nu_c(t, **kwargs)
        nu_a = self.nu_a(t, **kwargs)
        
        # Compute f_peak by evaluating flux at nu_m (the spectral peak)
        # In slow cooling (nu_m < nu_c), peak is at nu_m
        # In fast cooling (nu_c < nu_m), peak is at nu_c
        nu_peak = np.minimum(nu_m, nu_c)  # Peak is at min(nu_m, nu_c)
        f_peak = self.spectral_flux(t, nu_peak)
        
        return {
            'nu_m': nu_m,
            'nu_c': nu_c,
            'nu_a': nu_a,
            'f_peak': f_peak,
            'p': self.p,
            'k': k_eff,
        }

    def smooth(self, t, **kwargs):
        """
        Return effective density normalization and power-law index.
        
        For VegasAfterglow with smooth_broken medium, returns the
        density parameters at the transition radius.
        
        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].
            
        Returns
        -------
        n_eff : np.ndarray
            Effective number density [cm^-3] at transition radius.
        k_eff : np.ndarray
            Effective density power-law index.
        """
        # For smooth_broken profile, return fixed values at rt
        if self.medium_type.lower() == 'smooth_broken':
            n0t = 10**self.nt  # Number density at transition radius
            # At the transition radius, k_eff is approximately the average
            k_avg = (self.k1 + self.k2) / 2.0
            
            # Return arrays of constant values matching input size
            t_arr = np.atleast_1d(t)
            n_eff = np.full_like(t_arr, n0t)
            k_eff = np.full_like(t_arr, k_avg)
            return n_eff, k_eff
        elif self.medium_type.lower() == 'powerlaw':
            t_arr = np.atleast_1d(t)
            return np.full_like(t_arr, self.n017), np.full_like(t_arr, self.k)
        elif self.medium_type.lower() == 'ism':
            t_arr = np.atleast_1d(t)
            return np.full_like(t_arr, self.n_ism), np.zeros_like(t_arr)
        elif self.medium_type.lower() == 'wind':
            t_arr = np.atleast_1d(t)
            # Wind: k=2 always
            return np.full_like(t_arr, self.A_star), np.full_like(t_arr, 2.0)
        else:
            raise ValueError(f"Unknown medium_type '{self.medium_type}' in smooth(). "
                           f"Supported types: 'powerlaw', 'ism', 'wind', 'smooth_broken'")
    
    def _select_finite_theta_track(self, details, t_sec, t_min_s):
        """Interpolate the grid cell nearest the observer's line of sight.

        Cell selection is geometric, independent of ODE success. Failed LOS
        steps must not silently substitute a different physical direction.
        """
        r_raw = np.asarray(details.fwd.r, dtype=float)
        t_raw = np.asarray(details.fwd.t_obs, dtype=float)
        phi_raw = np.asarray(getattr(details, "phi", [0.0]), dtype=float)
        phi_values = phi_raw[:, 0] if phi_raw.ndim == 2 else phi_raw.ravel()
        i_sel = int(np.argmin(np.abs(np.angle(np.exp(1j * phi_values))))) if phi_values.size else 0
        if r_raw.ndim == 3:
            i_sel = min(i_sel, r_raw.shape[0] - 1)
            r_grid = r_raw[i_sel]
            t_grid = t_raw[i_sel]
        elif r_raw.ndim == 2:
            r_grid = r_raw
            t_grid = t_raw
        else:
            r_grid = np.atleast_2d(r_raw)
            t_grid = np.atleast_2d(t_raw)

        n_theta, n_t = r_grid.shape
        theta_raw = getattr(details, "theta", None)
        if theta_raw is not None:
            theta_grid = np.asarray(theta_raw, dtype=float)
            if theta_grid.ndim == 2:
                theta_grid = theta_grid[i_sel]
            elif theta_grid.ndim != 1 or theta_grid.size != n_theta:
                raise ValueError('details.theta does not match the dynamical theta grid')
        else:
            raise ValueError('details.theta is required to select a physical line of sight')

        valid_mask = (
            np.isfinite(r_grid)
            & (r_grid > 0.0)
            & np.isfinite(t_grid)
            & (t_grid > 0.0)
        )
        row_all_valid = np.all(valid_mask, axis=1)

        theta_v = float(getattr(self, "theta_v", 0.0) or 0.0)
        ref_theta = theta_v
        j_sel = int(np.argmin(np.abs(theta_grid - theta_v)))

        fg = valid_mask[j_sel]
        t_sec_arr = np.atleast_1d(np.asarray(t_sec, dtype=float))
        r_interp = np.full(t_sec_arr.shape, np.nan, dtype=float)
        # Interpolate each contiguous valid segment separately; never bridge
        # failed ODE steps or replace them with a healthy off-LOS trajectory.
        segments = np.split(np.flatnonzero(fg), np.flatnonzero(np.diff(np.flatnonzero(fg)) > 1) + 1)
        for segment in segments:
            if segment.size < 2:
                continue
            td = t_grid[j_sel, segment]
            rd = r_grid[j_sel, segment]
            order = np.argsort(td, kind="stable")
            td_s = td[order]
            rd_s = rd[order]
            uniq_t, uniq_idx = np.unique(td_s, return_index=True)
            if uniq_t.size >= 2:
                rd_u = rd_s[uniq_idx]
                vals = np.interp(t_sec_arr, uniq_t, rd_u)
                in_span = (
                    np.isfinite(t_sec_arr)
                    & (t_sec_arr >= 0.98 * uniq_t[0])
                    & (t_sec_arr <= 1.02 * uniq_t[-1])
                )
                r_interp[in_span] = vals[in_span]

        t_req_min = float(np.nanmin(t_sec_arr)) if np.any(np.isfinite(t_sec_arr)) else np.nan
        diag = {
            "anchor_seconds_used": float(t_min_s) if (np.isfinite(t_req_min) and t_min_s < t_req_min) else None,
            "selection_mode": "line_of_sight_nearest_cell",
            "target_theta_rad": theta_v,
            "selected_phi_index": i_sel,
            "theta_offset_rad": float(theta_grid[j_sel] - theta_v),
            "selected_cell_had_invalid_steps": not bool(row_all_valid[j_sel]),
            "angular_fallback_used": False,
            "selected_theta_index": int(j_sel),
            "selected_theta_rad": float(theta_grid[j_sel]),
            "ref_theta_rad": float(ref_theta),
            "theta0_had_nan": not bool(row_all_valid[0]),
            "nan_theta_cells": int(np.sum(~row_all_valid)),
            "total_theta_cells": int(n_theta),
            "selected_cell_valid_steps": int(np.count_nonzero(fg)),
            "selected_cell_total_steps": int(n_t),
            "requested_points": int(t_sec_arr.size),
            "finite_interpolated_points": int(np.count_nonzero(np.isfinite(r_interp) & (r_interp > 0.0))),
        }
        self._last_radii_diagnostics = diag
        return r_interp, diag

    def radii(self, t, return_diagnostics=False, **kwargs):
        """
        Return blast wave radius at given times.

        Extracts the cell nearest ``theta_v`` and observer azimuth zero from
        VegasAfterglow details, honoring ``request_anchor_seconds``. Invalid
        LOS steps remain missing rather than falling back to the jet axis.

        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].
        return_diagnostics : bool, optional
            If True, return ``(radii_cm, diagnostics_dict)``.

        Returns
        -------
        np.ndarray or tuple[np.ndarray, dict]
            Blast wave radius [cm] (and optional diagnostics dictionary).
        """
        t_sec = np.atleast_1d(np.asarray(days_to_sec(t), dtype=float))
        finite_t = t_sec[np.isfinite(t_sec) & (t_sec > 0.0)]
        if finite_t.size == 0:
            raise ValueError("Observer times passed to radii() must contain finite positive values.")

        anchor_sec = kwargs.get("request_anchor_seconds", getattr(self, "request_anchor_seconds", None))
        t_min_s = float(finite_t.min())
        t_max_s = float(finite_t.max())
        if anchor_sec is not None and np.isfinite(anchor_sec) and 0.0 < float(anchor_sec) < t_min_s:
            t_min_s = float(anchor_sec)

        try:
            details = self.vegas_model.details(t_min_s, t_max_s)
            r_interp, diag = powerlawVegasModel._select_finite_theta_track(
                self, details, t_sec, t_min_s
            )
            if return_diagnostics:
                return r_interp, diag
            return r_interp
        except Exception as e:
            raise RuntimeError(f"Failed to extract radius from VegasAfterglow: {e}")

    def spectral_flux(self, t, nu, **kwargs):
        """
        Calculate spectral flux density at given times and frequencies.

        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].

        nu : float or np.ndarray of float
            Frequencies [Hz].

        Returns
        -------
        np.ndarray of float
            Spectral flux density [mJy].
        """
        t_sec = days_to_sec(t)
        
        # Ensure inputs are arrays
        t_sec = np.atleast_1d(t_sec)
        nu = np.atleast_1d(nu)
        
        # VegasAfterglow's flux_density requires equal-length time and freq arrays
        # If they're different sizes, we need to match them up properly
        if t_sec.size == nu.size:
            # Simple case: same size, compute flux_density directly
            flux_dict = self.vegas_model.flux_density(t_sec, nu)
            flux_cgs = np.asarray(flux_dict.total)
        elif nu.size == 1:
            # Single frequency, multiple times
            nu_array = np.full_like(t_sec, nu[0])
            flux_dict = self.vegas_model.flux_density(t_sec, nu_array)
            flux_cgs = np.asarray(flux_dict.total)
        elif t_sec.size == 1:
            # Single time, multiple frequencies
            t_array = np.full_like(nu, t_sec[0])
            flux_dict = self.vegas_model.flux_density(t_array, nu)
            flux_cgs = np.asarray(flux_dict.total)
        else:
            # Different sizes: this means we have paired (t, nu) observations
            # Pad the shorter array or use flux_density_grid
            raise ValueError(
                f"Time array size ({t_sec.size}) and frequency array size ({nu.size}) "
                f"must match or one must be scalar. Use flux_density_grid for grid output."
            )
        
        # Convert to mJy: 1 mJy = 1e-26 erg/cm^2/s/Hz
        return flux_cgs / 1e-26

    def spectral_flux_grid(self, t, nu, **kwargs):
        """
        Calculate spectral flux density on a (nu, t) grid.

        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].

        nu : np.ndarray of float
            Frequencies [Hz].

        Returns
        -------
        np.ndarray of float
            Spectral flux density [mJy] with shape (nu.size, t.size).
        """
        times = np.atleast_1d(np.asarray(t, dtype=float))
        nu_arr = np.atleast_1d(np.asarray(nu, dtype=float))
        if times.size == 0 or not np.all(np.isfinite(times)):
            raise ValueError("observer times must be finite and nonempty")
        if nu_arr.size == 0 or not np.all(np.isfinite(nu_arr)):
            raise ValueError("frequencies must be finite and nonempty")
        t_sec = days_to_sec(times)
        flux_dict = self.vegas_model.flux_density_grid(t_sec, nu_arr)
        return np.asarray(flux_dict.total, dtype=float) / 1e-26

    def integrated_flux(self, t, lower, upper, t_pin=None, **kwargs):
        """
        Calculate integrated flux over a frequency band using 4-point
        Gauss-Legendre quadrature in ln(nu) via a single spectral_flux_grid
        call (WallVegasAMpy (n_nu, n_t) grid convention).

        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].

        lower, upper : float or np.ndarray of float
            Frequency integration bounds [Hz].

        t_pin : tuple of (float, float), optional
            Global ``(t_min, t_max)`` [days] to pin the VegasAfterglow blast-wave
            time mesh when evaluating a subset of observation times.

        Returns
        -------
        np.ndarray of float
            Integrated flux [erg cm^-2 s^-1].
        """
        t_arr = np.atleast_1d(np.asarray(t, dtype=float))
        lo_arr = np.broadcast_to(np.asarray(lower, dtype=float), t_arr.shape)
        hi_arr = np.broadcast_to(np.asarray(upper, dtype=float), t_arr.shape)
        if t_arr.size == 0:
            return np.empty(0, dtype=float)

        gl_x, gl_w = np.polynomial.legendre.leggauss(4)

        pairs = np.unique(np.column_stack((lo_arr, hi_arr)), axis=0)
        pair_nodes = []
        for lo_v, hi_v in pairs:
            ln_lo = np.log(lo_v)
            ln_hi = np.log(hi_v)
            mid = 0.5 * (ln_lo + ln_hi)
            half = 0.5 * (ln_hi - ln_lo)
            nu_q = np.exp(mid + half * gl_x)
            pair_nodes.append((lo_v, hi_v, half, nu_q))

        nu_all = np.unique(np.concatenate([p[3] for p in pair_nodes]))
        t_unique = np.unique(t_arr)
        if t_pin is not None:
            t_call = np.unique(np.concatenate(([float(t_pin[0]), float(t_pin[1])], t_unique)))
        else:
            t_call = t_unique

        # WallVegasAMpy spectral_flux_grid returns shape (n_nu, n_t)
        grid = np.asarray(self.spectral_flux_grid(t_call, nu_all), dtype=float)

        out = np.empty(t_arr.shape, dtype=float)
        for lo_v, hi_v, half, nu_q in pair_nodes:
            sel = (lo_arr == lo_v) & (hi_arr == hi_v)
            ti = np.searchsorted(t_call, t_arr[sel])
            ni = np.searchsorted(nu_all, nu_q)
            f_q = grid[ni][:, ti].T  # (n_sel, 4) in mJy
            out[sel] = 1e-26 * half * ((f_q * nu_q[None, :]) @ gl_w)

        return out

    def spectral_index(self, t, lower, upper, flux_lower=None, **kwargs):
        # print("Hi")
        """
        Calculate spectral index between two frequencies.

        Parameters
        ----------
        t : np.ndarray of float
            Observer times [days].

        lower, upper : float or np.ndarray of float
            Frequency bounds [Hz].

        Returns
        -------
        np.ndarray of float
            Spectral index (dimensionless).
        """
        if flux_lower is None:
            flux_lower = self.spectral_flux(t, lower)
        flux_upper = self.spectral_flux(t, upper)

        with np.errstate(divide='ignore', invalid='ignore'):
            return np.log10(flux_upper / flux_lower) / np.log10(upper / lower)

    def model(self, obs, subset=None):
        """
        Model an Observation object.

        Parameters
        ----------
        obs : Observation
            The observational data.

        subset : np.ndarray of bool, optional
            Subset of data to model.

        Returns
        -------
        np.ndarray of float
            Modeled observational data.
        """
        if not self.is_valid:
            return np.array([np.nan])

        res = np.full(obs.as_arrays.times.size, np.nan)

        t_all = np.asarray(obs.as_arrays.times, dtype=float)
        t_pin = (float(np.min(t_all)), float(np.max(t_all))) if t_all.size > 0 else None

        # Model spectral flux
        sfm = np.asarray(obs.as_arrays.sflux_loc, dtype=bool)
        if subset is not None:
            sfm = np.logical_and(sfm, subset)
        if sfm.any():
            sf_t = np.asarray(obs.times()[sfm], dtype=float)
            sf_nu = np.asarray(obs.freqs()[sfm], dtype=float)
            if t_pin is not None and (sf_t.min() > t_pin[0] or sf_t.max() < t_pin[1]):
                pad_t = np.concatenate(([t_pin[0], t_pin[1]], sf_t))
                pad_nu = np.concatenate(([sf_nu[0], sf_nu[-1]], sf_nu))
                order = np.lexsort((pad_nu, pad_t))
                f_sorted = np.asarray(self.spectral_flux(pad_t[order], pad_nu[order]), dtype=float)
                f_pad = np.empty_like(f_sorted)
                f_pad[order] = f_sorted
                res[sfm] = f_pad[2:]
            else:
                res[sfm] = self.spectral_flux(sf_t, sf_nu)

        # Model integrated flux (4-GL 1-call X-ray, pinned to global [t_min, t_max])
        ifm = np.asarray(obs.as_arrays.iflux_loc, dtype=bool)
        if subset is not None:
            ifm = np.logical_and(ifm, subset)
        if ifm.any():
            res[ifm] = self.integrated_flux(
                obs.times()[ifm],
                obs.int_lowers()[ifm],
                obs.int_uppers()[ifm],
                t_pin=t_pin,
            )

        # Model spectral indices
        sim = np.asarray(obs.as_arrays.sindex_loc, dtype=bool)
        if subset is not None:
            sim = np.logical_and(sim, subset)
        if sim.any():
            res[sim] = self.spectral_index(
                obs.times()[sim],
                obs.int_lowers()[sim],
                obs.int_uppers()[sim]
            )

        return res
