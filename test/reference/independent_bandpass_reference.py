"""Independent reference bandpass integrator (2026-09-25 filter-integration
audit, Section 7 / Rule 3).

Deliberately does NOT import anything from ``jetfit.core.bandpass``. It
re-derives the same physics from the detector-counting relation in Section 2
of the filter-integration task using a different numerical method
(``scipy.integrate.simpson`` on a fixed fine grid, rather than production's
own midpoint-rule quadrature-weight scheme) so a shared algebraic or
off-by-one mistake in the production ``Bandpass``/``photon_quadrature``
implementation is unlikely to also appear here undetected.

Only two physical conventions are implemented, matching Section 15's
required distinction:

* Photon-counting (used everywhere in this project -- UVOT/HST/SDSS
  detectors are photon counters):

    <F_nu>_photon = integral F_nu(lambda) R(lambda) / lambda  dlambda
                    ---------------------------------------------------
                    integral R(lambda) / lambda  dlambda

* Energy-integrating (implemented ONLY as a reference contrast case for
  Section 15's photon-vs-energy test -- this project does not use it):

    <F_nu>_energy = integral F_nu(lambda) R(lambda)  dlambda
                    ------------------------------------------
                    integral R(lambda)  dlambda

Callers supply ``f_nu`` as a callable of wavelength in Angstrom (not a
pre-sampled array tied to any particular grid) so this module controls its
own, independent sampling.
"""
from __future__ import annotations

import numpy as np
from scipy import integrate


def photon_weighted_band_average(wavelength_angstrom, response, f_nu, n_samples=20001):
    """Independent photon-counting band average of ``f_nu`` against ``response``.

    Parameters
    ----------
    wavelength_angstrom : (lo, hi) tuple
        Integration bounds, in Angstrom.
    response : callable
        Ordinary response/effective-area curve R(lambda), lambda in Angstrom.
    f_nu : callable
        Spectral flux density F_nu(lambda), lambda in Angstrom (the model is
        evaluated in frequency in production; this module takes a wavelength
        parameterization purely as the independent integration variable and
        never imports any frequency<->wavelength conversion from production).
    n_samples : int
        Fixed fine grid size for Simpson's rule. Independent of and much
        finer than anything production's ``bandpass_nodes`` would use.
    """
    lo, hi = wavelength_angstrom
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        raise ValueError("wavelength_angstrom must be a finite (lo, hi) with hi > lo.")
    grid = np.linspace(lo, hi, int(n_samples))
    r = np.asarray(response(grid), dtype=float)
    f = np.asarray(f_nu(grid), dtype=float)
    numerator = integrate.simpson(f * r / grid, x=grid)
    denominator = integrate.simpson(r / grid, x=grid)
    if denominator == 0.0:
        raise ValueError("Response has zero net photon weight over this interval.")
    return float(numerator / denominator)


def energy_weighted_band_average(wavelength_angstrom, response, f_nu, n_samples=20001):
    """Independent ENERGY-integrating band average (reference/contrast only;
    see module docstring -- production never uses this convention)."""
    lo, hi = wavelength_angstrom
    if not (np.isfinite(lo) and np.isfinite(hi)) or hi <= lo:
        raise ValueError("wavelength_angstrom must be a finite (lo, hi) with hi > lo.")
    grid = np.linspace(lo, hi, int(n_samples))
    r = np.asarray(response(grid), dtype=float)
    f = np.asarray(f_nu(grid), dtype=float)
    numerator = integrate.simpson(f * r, x=grid)
    denominator = integrate.simpson(r, x=grid)
    if denominator == 0.0:
        raise ValueError("Response has zero net energy weight over this interval.")
    return float(numerator / denominator)


def photon_weighted_band_average_tabulated(
    wavelength_angstrom, response_values, f_nu_values
):
    """Same photon-counting average, but for already-tabulated (not
    callable) response/flux arrays on a shared wavelength grid -- used to
    cross-check production's tabulated-curve path (real archived UVOT/HST
    response arrays) rather than only synthetic analytic cases.

    Uses ``numpy.trapezoid`` rather than production's midpoint-delta
    quadrature-weight scheme, and does not renormalize a precomputed weight
    array the way ``Bandpass.photon_quadrature`` does -- a second,
    independent route to the same physical number.
    """
    wavelength = np.asarray(wavelength_angstrom, dtype=float)
    response = np.asarray(response_values, dtype=float)
    f_nu = np.asarray(f_nu_values, dtype=float)
    order = np.argsort(wavelength)
    wavelength, response, f_nu = wavelength[order], response[order], f_nu[order]
    numerator = np.trapezoid(f_nu * response / wavelength, wavelength)
    denominator = np.trapezoid(response / wavelength, wavelength)
    if denominator == 0.0:
        raise ValueError("Response has zero net photon weight over this interval.")
    return float(numerator / denominator)
