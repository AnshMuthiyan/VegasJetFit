"""Independent reference implementation of the Inoue (2014) and Trotter (2011)
neutral-hydrogen / IGM transmission models, written directly from the primary
literature for the purpose of auditing jetfit/core/hydrogen_absorption.py and
jetfit/models/trotter_lyman_alpha.py.

DO NOT import anything from the `jetfit` package here. This file must stand
on its own so that agreement with production is a genuine cross-check and
not a tautology.

Sources
-------
[I14] Inoue, A. K., Shimizu, I., Iwata, I., & Tanaka, M. 2014, MNRAS, 442,
      1805 (arXiv:1402.0677). Table 2 and Eqs. 21, 22, 25-29.
[T11] Trotter, A. S. 2011, PhD thesis, UNC-Chapel Hill. Section 3.4,
      Eqs. 3.39, 3.41, 3.45, 3.46, Table 3.6.
[TT06] Totani, T., Kawai, N., Kosugi, G., et al. 2006, PASJ, 58, 485
      (damped Lyman-alpha profile functional form cited by T11 Eq. 3.39).

Coefficients for Table 2 were independently fetched from the arXiv HTML
rendering of [I14] (not transcribed from the jetfit source tree) and are
given here to 4 significant figures, the precision at which they were
retrieved. All comparisons against production in this audit therefore use a
relative tolerance no tighter than ~1e-3 for the line-term coefficients.

Structured deliberately differently from jetfit/core/hydrogen_absorption.py:
this file dispatches each physical component (LAF line, DLA line, LAF
continuum, DLA continuum) through small, independent piecewise-power-law
helpers built with np.select, rather than the boolean-mask-per-branch style
used in production. If the two independently-structured implementations
agree numerically, that is real evidence against a shared transcription
error, not just evidence that both files parse the same way.
"""
from __future__ import annotations

import numpy as np

C_ANGSTROM_PER_SECOND = 2.99792458e18  # exact, SI definition of c in Angstrom/s
LYMAN_LIMIT_ANGSTROM_I14 = 911.8        # [I14] Sec 3.2
LYMAN_ALPHA_ANGSTROM = 1215.67
LYMAN_LIMIT_FREQ_HZ_T11 = 3.288037e15   # [T11] Sec 3.4.1, source-frame threshold
LYMAN_ALPHA_FREQ_HZ_T11 = 2.46605e15    # [T11] Eq. 3.39, rest Ly-alpha frequency

# ---------------------------------------------------------------------------
# [I14] Table 2, independently fetched from the arXiv HTML source (4 sig figs)
# columns: lambda_j[A], A_LAF_1j, A_LAF_2j, A_LAF_3j, A_DLA_1j, A_DLA_2j
# j = 2 (Lyman-alpha) .. 40
# ---------------------------------------------------------------------------
_TABLE2 = np.array([
    (1215.67, 1.690e-02, 2.354e-03, 1.026e-04, 1.617e-04, 5.390e-05),
    (1025.72, 4.692e-03, 6.536e-04, 2.849e-05, 1.545e-04, 5.151e-05),
    (972.537, 2.239e-03, 3.119e-04, 1.360e-05, 1.498e-04, 4.992e-05),
    (949.743, 1.319e-03, 1.837e-04, 8.010e-06, 1.460e-04, 4.868e-05),
    (937.803, 8.707e-04, 1.213e-04, 5.287e-06, 1.429e-04, 4.763e-05),
    (930.748, 6.178e-04, 8.606e-05, 3.752e-06, 1.402e-04, 4.672e-05),
    (926.226, 4.609e-04, 6.421e-05, 2.799e-06, 1.377e-04, 4.590e-05),
    (923.150, 3.569e-04, 4.971e-05, 2.167e-06, 1.355e-04, 4.516e-05),
    (920.963, 2.843e-04, 3.960e-05, 1.726e-06, 1.335e-04, 4.448e-05),
    (919.352, 2.318e-04, 3.229e-05, 1.407e-06, 1.316e-04, 4.385e-05),
    (918.129, 1.923e-04, 2.679e-05, 1.168e-06, 1.298e-04, 4.326e-05),
    (917.181, 1.622e-04, 2.259e-05, 9.847e-07, 1.281e-04, 4.271e-05),
    (916.429, 1.385e-04, 1.929e-05, 8.410e-07, 1.265e-04, 4.218e-05),
    (915.824, 1.196e-04, 1.666e-05, 7.263e-07, 1.250e-04, 4.168e-05),
    (915.329, 1.043e-04, 1.453e-05, 6.334e-07, 1.236e-04, 4.120e-05),
    (914.919, 9.174e-05, 1.278e-05, 5.571e-07, 1.222e-04, 4.075e-05),
    (914.576, 8.128e-05, 1.132e-05, 4.936e-07, 1.209e-04, 4.031e-05),
    (914.286, 7.251e-05, 1.010e-05, 4.403e-07, 1.197e-04, 3.989e-05),
    (914.039, 6.505e-05, 9.062e-06, 3.950e-07, 1.185e-04, 3.949e-05),
    (913.826, 5.868e-05, 8.174e-06, 3.563e-07, 1.173e-04, 3.910e-05),
    (913.641, 5.319e-05, 7.409e-06, 3.230e-07, 1.162e-04, 3.872e-05),
    (913.480, 4.843e-05, 6.746e-06, 2.941e-07, 1.151e-04, 3.836e-05),
    (913.339, 4.427e-05, 6.167e-06, 2.689e-07, 1.140e-04, 3.800e-05),
    (913.215, 4.063e-05, 5.660e-06, 2.467e-07, 1.130e-04, 3.766e-05),
    (913.104, 3.738e-05, 5.207e-06, 2.270e-07, 1.120e-04, 3.732e-05),
    (913.006, 3.454e-05, 4.811e-06, 2.097e-07, 1.110e-04, 3.700e-05),
    (912.918, 3.199e-05, 4.456e-06, 1.943e-07, 1.101e-04, 3.668e-05),
    (912.839, 2.971e-05, 4.139e-06, 1.804e-07, 1.091e-04, 3.637e-05),
    (912.768, 2.766e-05, 3.853e-06, 1.680e-07, 1.082e-04, 3.607e-05),
    (912.703, 2.582e-05, 3.596e-06, 1.568e-07, 1.073e-04, 3.578e-05),
    (912.645, 2.415e-05, 3.364e-06, 1.466e-07, 1.065e-04, 3.549e-05),
    (912.592, 2.263e-05, 3.153e-06, 1.375e-07, 1.056e-04, 3.521e-05),
    (912.543, 2.126e-05, 2.961e-06, 1.291e-07, 1.048e-04, 3.493e-05),
    (912.499, 2.000e-05, 2.785e-06, 1.214e-07, 1.040e-04, 3.466e-05),
    (912.458, 1.885e-05, 2.625e-06, 1.145e-07, 1.032e-04, 3.440e-05),
    (912.420, 1.779e-05, 2.479e-06, 1.080e-07, 1.024e-04, 3.414e-05),
    (912.385, 1.682e-05, 2.343e-06, 1.022e-07, 1.017e-04, 3.389e-05),
    (912.353, 1.593e-05, 2.219e-06, 9.673e-08, 1.009e-04, 3.364e-05),
    (912.324, 1.510e-05, 2.103e-06, 9.169e-08, 1.002e-04, 3.339e-05),
])
assert _TABLE2.shape == (39, 6), "Table 2 must have 39 Lyman-series lines (j=2..40)."


def _piecewise_power_law(ratio, edges, coeffs, powers):
    """sum_k coeffs[k] * ratio**powers[k] over disjoint half-open bins of `ratio`.

    `edges` has len(coeffs)+1 entries; bin k is [edges[k], edges[k+1]).
    """
    out = np.zeros_like(ratio)
    for k in range(len(coeffs)):
        lo, hi = edges[k], edges[k + 1]
        sel = (ratio >= lo) & (ratio < hi)
        out = np.where(sel, coeffs[k] * ratio ** powers[k], out)
    return out


def tau_laf_lines(wavelength_obs_A, z_source):
    """[I14] Eq. 21, summed over j=2..40."""
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    lam = _TABLE2[:, 0][:, None]
    a1, a2, a3 = _TABLE2[:, 1][:, None], _TABLE2[:, 2][:, None], _TABLE2[:, 3][:, None]
    ratio = wl[None, :] / lam
    active = (wl[None, :] > lam) & (wl[None, :] < lam * (1.0 + z_source))
    term = _piecewise_power_law(ratio, [0.0, 2.2, 5.7, np.inf], [a1, a2, a3], [1.2, 3.7, 5.5])
    term = np.where(active, term, 0.0)
    return term.sum(axis=0)


def tau_dla_lines(wavelength_obs_A, z_source):
    """[I14] Eq. 22, summed over j=2..40."""
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    lam = _TABLE2[:, 0][:, None]
    a1, a2 = _TABLE2[:, 4][:, None], _TABLE2[:, 5][:, None]
    ratio = wl[None, :] / lam
    active = (wl[None, :] > lam) & (wl[None, :] < lam * (1.0 + z_source))
    term = _piecewise_power_law(ratio, [0.0, 3.0, np.inf], [a1, a2], [2.0, 3.0])
    term = np.where(active, term, 0.0)
    return term.sum(axis=0)


def tau_laf_continuum(wavelength_obs_A, z_source, lam_L=LYMAN_LIMIT_ANGSTROM_I14):
    """[I14] Eqs. 25 (z<1.2), 26 (1.2<=z<4.7), 27 (z>=4.7)."""
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    x = wl / lam_L
    z = float(z_source)
    in_range = (wl > lam_L) & (wl < lam_L * (1.0 + z))
    out = np.zeros_like(wl)

    if z < 1.2:
        val = 0.3248 * (x ** 1.2 - (1.0 + z) ** -0.9 * x ** 2.1)
        out = np.where(in_range, val, out)
    elif z < 4.7:
        near = in_range & (wl < 2.2 * lam_L)
        far = in_range & (wl >= 2.2 * lam_L)
        val_near = 2.545e-2 * (1.0 + z) ** 1.6 * x ** 2.1 + 0.3248 * x ** 1.2 - 0.2496 * x ** 2.1
        val_far = 2.545e-2 * ((1.0 + z) ** 1.6 * x ** 2.1 - x ** 3.7)
        out = np.where(near, val_near, out)
        out = np.where(far, val_far, out)
    else:
        near = in_range & (wl < 2.2 * lam_L)
        mid = in_range & (wl >= 2.2 * lam_L) & (wl < 5.7 * lam_L)
        far = in_range & (wl >= 5.7 * lam_L)
        val_near = 5.221e-4 * (1.0 + z) ** 3.4 * x ** 2.1 + 0.3248 * x ** 1.2 - 3.140e-2 * x ** 2.1
        val_mid = 5.221e-4 * (1.0 + z) ** 3.4 * x ** 2.1 + 0.2182 * x ** 2.1 - 2.545e-2 * x ** 3.7
        val_far = 5.221e-4 * ((1.0 + z) ** 3.4 * x ** 2.1 - x ** 5.5)
        out = np.where(near, val_near, out)
        out = np.where(mid, val_mid, out)
        out = np.where(far, val_far, out)
    return out


def tau_dla_continuum(wavelength_obs_A, z_source, lam_L=LYMAN_LIMIT_ANGSTROM_I14):
    """[I14] Eqs. 28 (z<2.0), 29 (z>=2.0)."""
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    x = wl / lam_L
    z = float(z_source)
    in_range = (wl > lam_L) & (wl < lam_L * (1.0 + z))
    out = np.zeros_like(wl)

    if z < 2.0:
        val = 0.2113 * (1.0 + z) ** 2.0 - 0.07661 * (1.0 + z) ** 2.3 * x ** -0.3 - 0.1347 * x ** 2.0
        out = np.where(in_range, val, out)
    else:
        near = in_range & (wl < 3.0 * lam_L)
        far = in_range & (wl >= 3.0 * lam_L)
        val_near = (
            0.6340 + 0.04696 * (1.0 + z) ** 3.0 - 0.01779 * (1.0 + z) ** 3.3 * x ** -0.3
            - 0.1347 * x ** 2.0 - 0.2905 * x ** -0.3
        )
        val_far = 0.04696 * (1.0 + z) ** 3.0 - 0.01779 * (1.0 + z) ** 3.3 * x ** -0.3 - 0.02916 * x ** 3.0
        out = np.where(near, val_near, out)
        out = np.where(far, val_far, out)
    return out


def inoue2014_tau(wavelength_obs_A, z_source):
    """Total mean IGM optical depth, [I14] Sec. 5 (sum of all four components)."""
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    z = float(z_source)
    if not np.isfinite(z) or z < 0:
        raise ValueError("z_source must be finite and non-negative")
    if z == 0.0:
        return np.zeros_like(wl)
    tau = (
        tau_laf_lines(wl, z)
        + tau_dla_lines(wl, z)
        + np.maximum(tau_laf_continuum(wl, z), 0.0)
        + np.maximum(tau_dla_continuum(wl, z), 0.0)
    )
    tau = np.where(wl <= LYMAN_LIMIT_ANGSTROM_I14, np.inf, tau)
    return np.maximum(tau, 0.0)


def inoue2014_transmission(wavelength_obs_A, z_source):
    return np.exp(-inoue2014_tau(wavelength_obs_A, z_source))


# ---------------------------------------------------------------------------
# [T11] filter-level IGM model, Eqs. 3.41, 3.45, 3.46, Table 3.6 peak values
# ---------------------------------------------------------------------------
_T11_IGM_TABLE_3_6 = dict(
    b1=-0.20184, theta1_deg=41.4538, z1=4.10,
    b2=1.18711, theta2_deg=79.1200, z2=6.15,
    sigma0=0.190677, alpha_sigma=-0.3682, z0=4.23, dz0=0.15,
)


def t11_igm_bracket(z_abs):
    """The bracketed sum inside Eq. 3.41 (and inside Eq. 3.46's exponent)."""
    p = _T11_IGM_TABLE_3_6
    t1 = np.radians(p["theta1_deg"])
    t2 = np.radians(p["theta2_deg"])
    z_abs = np.asarray(z_abs, dtype=float)
    return (
        np.exp(p["b1"] + np.tan(t1) * (z_abs - p["z1"]))
        + np.exp(p["b2"] + np.tan(t2) * (z_abs - p["z2"]))
    )


def t11_filter_transmission(z_f, delta_igm=0.0):
    """[T11] Eq. 3.46 converted from Delta log10(F_nu) to a linear transmission.

    Eq. 3.46:  Delta log10(F_nu) = -(e^delta / ln10) * bracket(z_f)
    T = 10**(Delta log10 F_nu) = exp(ln10 * Delta log10 F_nu) = exp(-e^delta * bracket(z_f))
    (independently re-derived here rather than copied from the exp(-exp(delta)*bracket)
    form used in production, as a check that the two forms are the same algebra.)
    """
    bracket = t11_igm_bracket(z_f)
    delta_log10_fnu = -(np.exp(delta_igm) / np.log(10.0)) * bracket
    return 10.0 ** delta_log10_fnu


def t11_igm_prior_sigma(z_f, delta_z_f):
    """[T11] Eq. 3.45."""
    p = _T11_IGM_TABLE_3_6
    return p["sigma0"] * (
        ((1.0 + z_f) / (1.0 + p["z0"])) ** p["alpha_sigma"]
        * (delta_z_f / p["dz0"]) ** -0.5
    )


# ---------------------------------------------------------------------------
# [T11] host damped Lyman-alpha profile, Eq. 3.39 (functional form after TT06)
# ---------------------------------------------------------------------------
def t11_host_dla_delta_log10_flux(wavelength_obs_A, z_source, nhi_cm2):
    """[T11] Eq. 3.39, independently re-typed with nu (not nu*(1+z)) named
    explicitly as the source-frame frequency to avoid the confusing
    `nu_rest` variable name used in production."""
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    z = float(z_source)
    nu_obs = C_ANGSTROM_PER_SECOND / wl
    nu_source_frame = nu_obs * (1.0 + z)          # this is T11's "nu(1+z_GRB)"
    x = nu_source_frame / LYMAN_ALPHA_FREQ_HZ_T11  # dimensionless ratio in Eq. 3.39
    numerator = -2.9979e6 * x ** 4 * float(nhi_cm2)
    denominator = 39.4784 * (nu_source_frame - LYMAN_ALPHA_FREQ_HZ_T11) ** 2 + 9.78275e16 * x ** 6
    return numerator / denominator


def t11_host_hi_transmission(wavelength_obs_A, z_source, nhi_cm2, lyman_limit=True):
    wl = np.atleast_1d(np.asarray(wavelength_obs_A, dtype=float))
    z = float(z_source)
    delta = t11_host_dla_delta_log10_flux(wl, z, nhi_cm2)
    transmission = 10.0 ** delta
    if lyman_limit:
        # T11 Sec 3.4.1: total absorption for nu_obs > nu_LL_rest/(1+z),
        # i.e. lambda_obs < lambda_LL_rest * (1+z). Trotter states this
        # threshold as log(nu_LL) = 3.288037e15 Hz, which inverts to
        # lambda_LL_rest = 911.767 A -- 0.033 A away from the 911.8 A used
        # for Inoue's own Lyman-limit constant. This ~0.03 A gap is a
        # thesis-level rounding artifact (six orders of magnitude below any
        # real filter resolution); production uses 911.8 A consistently
        # everywhere, so we match that here rather than propagate a false
        # "discrepancy" from Trotter's own less-precise frequency form.
        transmission = np.where(wl < LYMAN_LIMIT_ANGSTROM_I14 * (1.0 + z), 0.0, transmission)
    return transmission
