from jetfit.core.utils import days_to_sec
from jetfit.models.powerlawVegas import powerlawVegasModel
import numpy as np


class powerlawVegasDylanSpectrumModel(powerlawVegasModel):
    """
    Native VegasAfterglow model with the AMPy / Dutton (2025) spectral smoother.

    The active VegasAfterglow runtime now applies the translated AMPy smooth
    synchrotron prescription in compiled code, including the local
    medium-slope-dependent smoothing needed for variable-k circumstellar media
    and the historical fast-to-slow transition smoothing that Dylan enabled
    with ``fts=True``.
    This class keeps the historical JetFit model name for backwards
    compatibility while routing the actual flux evaluation through the native
    VegasAfterglow path.

    The legacy ``spectrum()`` helper is retained only for diagnostics that want
    break-frequency summaries.  MCMC model evaluation should use the inherited
    native methods from ``powerlawVegasModel``.
    """

    def __init__(
        self,
        *args,
        smooth_fast_to_slow_transition=True,
        break_frequency_mode="eats_weighted",
        **kwargs,
    ):
        super().__init__(
            *args,
            smooth_fast_to_slow_transition=smooth_fast_to_slow_transition,
            **kwargs,
        )
        # "eats_weighted": approximate Dylan's EATS luminosity-weighted breaks.
        # "local_trace": legacy single-zone break trace used previously.
        self.break_frequency_mode = str(break_frequency_mode)

    def _resolve_transition_smoothing_flag(self, fts):
        """
        Map the historical ``fts`` keyword onto the native descriptive flag.

        The compiled VegasAfterglow path fixes this behavior at model
        construction through ``smooth_fast_to_slow_transition``.  The old
        ``fts`` keyword is accepted only as a compatibility shim.
        """
        if fts is None:
            return self.smooth_fast_to_slow_transition
        if bool(fts) != self.smooth_fast_to_slow_transition and not getattr(
            self, "_fts_override_warned", False
        ):
            # Legacy plotting paths may still pass fts=... at call time.
            # Native VegasAfterglow now owns this setting at construction, so
            # we ignore call-time mismatches to preserve backwards compatibility
            # without silently changing model behavior.
            print(
                "WARN: ignoring legacy call-time fts override; using "
                f"smooth_fast_to_slow_transition={self.smooth_fast_to_slow_transition}."
            )
            self._fts_override_warned = True
        return self.smooth_fast_to_slow_transition

    def _weighted_observed_freq(self, details, name, t_sec):
        """
        Approximate Dylan/JetSimpy EATS luminosity-weighted break frequencies.

        We use a per-cell weight proportional to ``I_nu_max * Doppler^3`` from
        VegasAfterglow details as an observer-frame emissivity proxy, then
        perform a weighted average over angular cells at fixed observer time.
        """
        return self._weighted_observed_freqs(details, (name,), t_sec)[name]

    def _weighted_observed_freqs(self, details, names, t_sec):
        """
        Compute multiple EATS-weighted observer-frame break frequencies at once.

        This keeps the science identical to ``_weighted_observed_freq`` while
        avoiding repeated reshaping and weight interpolation for ``nu_a``,
        ``nu_m``, and ``nu_c`` during posterior frequency plotting.
        """
        t_obs = np.asarray(details.fwd.t_obs, dtype=float)
        doppler = np.asarray(details.fwd.Doppler, dtype=float)
        i_nu_max = np.asarray(details.fwd.I_nu_max, dtype=float)

        weights = np.clip(i_nu_max * np.power(np.clip(doppler, 0.0, None), 3.0), 0.0, None)
        values_obs = {
            name: np.asarray(getattr(details.fwd, name), dtype=float) * doppler / (1.0 + self.z)
            for name in names
        }

        # Collapse every axis except the trailing time axis.
        t_grid = t_obs.reshape(-1, t_obs.shape[-1])
        w_grid = weights.reshape(-1, weights.shape[-1])
        v_grids = {
            name: values.reshape(-1, values.shape[-1])
            for name, values in values_obs.items()
        }

        t_sec_arr = np.atleast_1d(np.asarray(t_sec, dtype=float))
        nums = {name: np.zeros(t_sec_arr.shape, dtype=float) for name in names}
        dens = {name: np.zeros(t_sec_arr.shape, dtype=float) for name in names}

        for row_idx, (tz, wz) in enumerate(zip(t_grid, w_grid)):
            if np.all(np.isfinite(tz)) and np.all(np.isfinite(wz)):
                tz_w, wz_w = tz, wz
            else:
                tw_fin = np.isfinite(tz) & np.isfinite(wz)
                if np.count_nonzero(tw_fin) < 2:
                    continue
                tz_w, wz_w = tz[tw_fin], wz[tw_fin]

            in_range = (t_sec_arr >= tz_w[0]) & (t_sec_arr <= tz_w[-1])
            if not np.any(in_range):
                continue
            idx_range = np.flatnonzero(in_range)
            t_sub = t_sec_arr[idx_range]
            w = np.interp(t_sub, tz_w, wz_w)
            w_ok = np.isfinite(w) & (w > 0.0)
            if not np.any(w_ok):
                continue
            idx_ok = idx_range[w_ok]
            t_pos = t_sub[w_ok]
            w_pos = w[w_ok]

            tz_finite_all = bool(np.all(np.isfinite(tz)))
            for name, v_grid in v_grids.items():
                vz = v_grid[row_idx]
                if tz_finite_all and np.all(np.isfinite(vz)):
                    v = np.interp(t_pos, tz, vz)
                else:
                    v_fin = np.isfinite(tz) & np.isfinite(vz)
                    if np.count_nonzero(v_fin) < 2:
                        continue
                    tz_v, vz_v = tz[v_fin], vz[v_fin]
                    v = np.interp(t_pos, tz_v, vz_v, left=np.nan, right=np.nan)
                v_ok = np.isfinite(v)
                if np.all(v_ok):
                    nums[name][idx_ok] += w_pos * v
                    dens[name][idx_ok] += w_pos
                elif np.any(v_ok):
                    idx_v = idx_ok[v_ok]
                    nums[name][idx_v] += w_pos[v_ok] * v[v_ok]
                    dens[name][idx_v] += w_pos[v_ok]

        out = {}
        for name in names:
            den = dens[name]
            arr = np.full(t_sec_arr.shape, np.nan, dtype=float)
            pos = den > 0.0
            arr[pos] = nums[name][pos] / den[pos]
            out[name] = arr
        return out

    def _interpolated_details(self, t):
        """
        Interpolate VegasAfterglow detail fields to observer times ``t`` [days].
        """
        t_sec = np.atleast_1d(days_to_sec(t)).astype(float)
        finite_t = t_sec[np.isfinite(t_sec) & (t_sec > 0.0)]
        if finite_t.size == 0:
            raise ValueError("Observer times passed to _interpolated_details() must contain finite positive values.")
        t_min_s = float(finite_t.min())
        t_max_s = float(finite_t.max())
        anchor_sec = getattr(self, "request_anchor_seconds", None)
        if anchor_sec is not None and np.isfinite(anchor_sec) and 0.0 < float(anchor_sec) < t_min_s:
            t_min_s = float(anchor_sec)
        details = self.vegas_model.details(t_min_s, t_max_s)

        r_interp, radii_diag = powerlawVegasModel._select_finite_theta_track(
            self, details, t_sec, t_min_s
        )
        j_sel = radii_diag["selected_theta_index"]
        i_sel = radii_diag["selected_phi_index"]
        t_obs = np.asarray(details.fwd.t_obs[i_sel, j_sel, :], dtype=float)
        doppler = np.asarray(details.fwd.Doppler[i_sel, j_sel, :], dtype=float)

        def observed_freq(name):
            raw = np.asarray(getattr(details.fwd, name)[i_sel, j_sel, :], dtype=float)
            values = raw * doppler / (1.0 + self.z)
            fg = np.isfinite(t_obs) & (t_obs > 0.0) & np.isfinite(values)
            if np.count_nonzero(fg) < 2:
                return np.full(t_sec.shape, np.nan, dtype=float)
            order = np.argsort(t_obs[fg], kind="stable")
            td = t_obs[fg][order]
            vd = values[fg][order]
            uniq_t, uniq_idx = np.unique(td, return_index=True)
            if uniq_t.size < 2:
                return np.full(t_sec.shape, np.nan, dtype=float)
            out = np.full(t_sec.shape, np.nan, dtype=float)
            vals = np.interp(t_sec, uniq_t, vd[uniq_idx])
            in_span = (
                np.isfinite(t_sec)
                & (t_sec >= 0.98 * uniq_t[0])
                & (t_sec <= 1.02 * uniq_t[-1])
            )
            out[in_span] = vals[in_span]
            return out

        result = {
            "t_sec": t_sec,
            "t_obs": t_obs,
            "nu_a_local_trace": observed_freq("nu_a"),
            "nu_m_local_trace": observed_freq("nu_m"),
            "nu_c_local_trace": observed_freq("nu_c"),
            "r": r_interp,
            "radii_diagnostics": radii_diag,
            "break_frequency_mode": self.break_frequency_mode,
        }

        if self.break_frequency_mode == "local_trace":
            result["nu_a"] = result["nu_a_local_trace"]
            result["nu_m"] = result["nu_m_local_trace"]
            result["nu_c"] = result["nu_c_local_trace"]
            return result

        result.update(self._weighted_observed_freqs(details, ("nu_a", "nu_m", "nu_c"), t_sec))
        return result

    def nu_m(self, t, **kwargs):
        return self._interpolated_details(t)["nu_m"]

    def nu_c(self, t, **kwargs):
        return self._interpolated_details(t)["nu_c"]

    def nu_a(self, t, **kwargs):
        return self._interpolated_details(t)["nu_a"]

    def radii(self, t, **kwargs):
        return self._interpolated_details(t)["r"]

    def critical_frequencies(self, t, **kwargs):
        """Return EATS-weighted diagnostic breaks without computing peak flux."""
        details = self._interpolated_details(t)
        return {
            "nu_m": details["nu_m"],
            "nu_c": details["nu_c"],
            "nu_a": details["nu_a"],
        }

    def spectrum(self, t, **kwargs):
        """
        Return Vegas characteristic frequencies and local smoothing metadata.

        This is a diagnostic helper only.  The actual spectral evaluation used
        by MCMC now stays inside native VegasAfterglow.
        """
        details = self._interpolated_details(t)
        t_arr = np.atleast_1d(t)

        n_eff, k_eff = self.smooth(t_arr, **kwargs)
        nu_a = details["nu_a"]
        nu_m = details["nu_m"]
        nu_c = details["nu_c"]

        # Keep the peak normalization from the numerical Vegas spectrum while
        # replacing the break-shape prescription with JetFit's analytic one.
        nu_peak = np.minimum(nu_m, nu_c)
        f_peak = powerlawVegasModel.spectral_flux(self, t_arr, nu_peak)

        return {
            "nu_m": nu_m,
            "nu_c": nu_c,
            "nu_a": nu_a,
            "f_peak": f_peak,
            "p": self.p,
            "k": k_eff,
        }

    def spectral_flux(self, t, nu, fts=None, **kwargs):
        # Native VegasAfterglow now handles the smooth synchrotron spectrum in
        # compiled code, so keep the hot path out of the Python wrapper.
        self._resolve_transition_smoothing_flag(fts)
        return super().spectral_flux(t, nu, **kwargs)

    def integrated_flux(self, t, lower, upper, fts=None, **kwargs):
        self._resolve_transition_smoothing_flag(fts)
        return super().integrated_flux(t, lower, upper, **kwargs)

    def spectral_index(self, t, lower, upper, fts=None, **kwargs):
        self._resolve_transition_smoothing_flag(fts)
        return super().spectral_index(t, lower, upper, **kwargs)

    def model(self, obs, subset=None):
        return super().model(obs, subset=subset)
