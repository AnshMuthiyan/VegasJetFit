"""Bessell (1990) UBVRI passband convention (filter-integration audits of
2026-09-25 and 2026-10).

``jetfit.core.bandpass`` integrates every response curve with the measure
its provenance implies (see that module's docstring): a photon-counting
response R(lambda) with m = R/lambda, an energy-counting response T(lambda)
with m = T/lambda^2. This module records why Bessell's passbands are an
energy-counting (lambda-weighted) curve, and provides the conversion
T -> R = T/lambda, which shows the two descriptions agree:

    integral F_nu T dlambda/lambda^2 = integral F_nu (T/lambda) dlambda/lambda.

The loader no longer rescales Bessell curves (2026-10): it keeps them exactly
as published and integrates them with the energy measure. The conversion
below is kept as the documented equivalence (and is tested against it).

Bessell (1990), "UBVRI Passbands," PASP 102, 1181 -- the standard source
for Johnson-Cousins response curves. What each source actually
establishes (the primary paper was read in full on 2026-09-25):

1. **Bessell (1990) itself does not state the convention.** Table 2
   ("Normalized standard passbands", nm, each normalized to peak 1.0) is
   built as filter transmission x the 1P21 photomultiplier "response" /
   "sensitivity" (Young 1963), times atmosphere for UX and BX (Secs. 4-6).
   The paper never writes its synthetic-photometry integral and never says
   photon- or energy-counting. If that tube curve is a radiant (per-watt)
   sensitivity, the product is proportional to lambda x (transmission x
   quantum efficiency) -- consistent with the conversion below, but the
   paper does not say which it is.
2. **Maiz Apellaniz (2014)**, MNRAS 444, 392 (arXiv:1407.6095), Sec. 2,
   verbatim: "Note that both Bessell (1990b) and Cohen et al. (2003) system
   response functions are photon-counting, i.e., they are already
   multiplied by lambda and renormalized. Thus, T_zeta (not lambda*T_zeta)
   must be used in the equations of synthetic photometry."
3. **Bessell & Murphy (2012)**, PASP 124, 140, App. A, Eq. A9, verbatim:
   "S'(lambda) = R(lambda)eta(lambda)lambda = S(lambda)lambda" -- the
   energy-integrating response S' is the photon response S times lambda;
   their Fig. 9 plots the Bessell (1990a) bands as photonic S_x(lambda).
4. **SVO Filter Profile Service** serves these curves as Generic/Bessell.*
   with DetectorType = 0 ("Energy counter"), i.e. for integral F_lambda T
   dlambda. SVO's Generic/Bessell.U matches Table 2's UX column value for
   value.

Note the terminology clash: Maiz Apellaniz calls these tables
"photon-counting ... already multiplied by lambda"; SVO and Bessell &
Murphy call the same thing an energy-counter response. The math agrees
across all of them: the tabulated value B(lambda) is proportional to
lambda * R_true(lambda), where R_true(lambda) is the ordinary
(transmission x QE) throughput to which the photon measure applies.
Integrating B(lambda) with the PHOTON measure (B/lambda) would drop one
power of lambda and give an incorrect average for these curves; dividing
by lambda AND applying the energy measure would double-count. The loader
therefore sets ``response_convention="energy"`` for Bessell curves and
cross-checks it against SVO's DetectorType tag (it raises on a mismatch).
Overall normalization is irrelevant -- the measure is renormalized.
"""

from __future__ import annotations

import numpy as np


def lambda_weighted_to_ordinary_response(wavelength_angstrom, tabulated_response):
    """Convert a lambda*R(lambda)-convention curve to ordinary R(lambda).

    Parameters
    ----------
    wavelength_angstrom : array_like
        Wavelength grid, in Angstrom, matching ``tabulated_response``.
    tabulated_response : array_like
        The as-published/as-served response values, understood to be
        proportional to ``lambda * R_true(lambda)`` (Bessell 1990's
        convention per Maiz Apellaniz 2014; see module docstring).

    Returns
    -------
    numpy.ndarray
        ``R_true(lambda) = tabulated_response / wavelength_angstrom``, up to
        an arbitrary overall constant: the photon-counting response of the
        same system. Integrating this with the photon measure equals
        integrating ``tabulated_response`` with the energy measure.
    """
    wavelength = np.asarray(wavelength_angstrom, dtype=float)
    tabulated = np.asarray(tabulated_response, dtype=float)
    if wavelength.shape != tabulated.shape:
        raise ValueError(
            "wavelength_angstrom and tabulated_response must have the same shape."
        )
    if np.any(wavelength <= 0.0):
        raise ValueError("wavelength_angstrom must be strictly positive.")
    return tabulated / wavelength
