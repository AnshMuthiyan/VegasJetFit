"""Lamb & Reichart's frequency-space photometric top-hat smoothing.

Section 9 of the 2026-09-25 filter-integration task asks for this exact
prescription, quoting it as "Delta-nu = 0.2*nu" and explicitly warning:
"Do not accidentally implement Delta-lambda = 0.2*lambda as though it were
the same thing."

**Citation note (found during this audit, worth flagging explicitly):**
the paper named in the task ("Lamb, D. Q. & Reichart, D. E. 2000, Gamma-Ray
Bursts as a Probe of the Very High Redshift Universe," arXiv:astro-ph/0002035)
does NOT contain this prescription, an afterglow SED, or an absorption model
-- it is a short paper about GRB detection-rate statistics tied to cosmic
star-formation history. The top-hat smoothing, SED (L_nu ~ nu^a t^b), and
absorption prescription are in the companion paper by the same two authors:
Lamb, D. Q. & Reichart, D. E. 2000, "The Detectability of Gamma-Ray Bursts
and Their Afterglows at Very High Redshifts," arXiv:astro-ph/0002034. The
exact quote from that paper (fetched via ar5iv during this audit):

    "we have convolved the transformed spectra with a top hat smearing
    function of width Delta-nu = 0.2*nu. This models these spectra as they
    would be sampled photometrically, as opposed to spectroscopically."

This is implemented below as-quoted -- literally, this is described as a
smoothing/smearing KERNEL (an unweighted top-hat average of F_nu over a
frequency window), which is a DIFFERENT operation from this project's real
photon-counting filter integration (Bandpass.photon_quadrature, which
weights by an actual detector response curve, not a flat window). The two
are compared/contrasted, not conflated, in
test/core/test_lamb_reichart_tophat.py.

**What this module does NOT attempt:** a literal reproduction of L&R's
published figure would additionally require their specific Lyman-alpha-
forest flux-deficit absorption model (best fit to Zuo & Lu 1993 Sample 4,
via Reichart 2000, astro-ph/9912368) -- a different, narrower absorption
prescription than this project's own Inoue et al. (2014) / Trotter (2011)
models. Implementing that additional, GRB-project-unrelated absorption
model was judged out of scope for a filter-integration task (Rule 10) and
was not attempted; see the audit report for what this means for Section 9.
"""
from __future__ import annotations

import numpy as np


def tophat_smooth_frequency_space(frequency_hz, f_nu, output_frequency_hz=None,
                                   delta_nu_fraction=0.2, n_window_samples=201):
    """Lamb & Reichart (2000)'s Delta-nu = 0.2*nu top-hat smoothing.

    Parameters
    ----------
    frequency_hz : array_like
        Frequency grid (ascending or descending) the input spectrum is
        sampled on, in Hz.
    f_nu : array_like
        Spectral flux density sampled at ``frequency_hz``.
    output_frequency_hz : array_like, optional
        Frequencies at which to evaluate the smoothed spectrum. Defaults to
        ``frequency_hz`` itself.
    delta_nu_fraction : float
        The top-hat's fractional width, 0.2 in Lamb & Reichart (2000).
        Frequency-space, NOT wavelength-space -- do not pass a wavelength
        grid here and call it equivalent.
    n_window_samples : int
        Number of samples used to evaluate the average within each top-hat
        window (interpolated from the input grid).

    Returns
    -------
    numpy.ndarray
        The top-hat-smoothed F_nu at ``output_frequency_hz``.
    """
    frequency_hz = np.asarray(frequency_hz, dtype=float)
    f_nu = np.asarray(f_nu, dtype=float)
    if frequency_hz.shape != f_nu.shape:
        raise ValueError("frequency_hz and f_nu must have the same shape.")
    order = np.argsort(frequency_hz)
    freq_sorted = frequency_hz[order]
    f_nu_sorted = f_nu[order]

    targets = (
        freq_sorted if output_frequency_hz is None
        else np.asarray(output_frequency_hz, dtype=float)
    )
    smoothed = np.empty_like(targets, dtype=float)
    half_width_fraction = 0.5 * delta_nu_fraction
    for i, nu0 in enumerate(targets):
        lo = nu0 * (1.0 - half_width_fraction)
        hi = nu0 * (1.0 + half_width_fraction)
        lo = max(lo, freq_sorted[0])
        hi = min(hi, freq_sorted[-1])
        if hi <= lo:
            smoothed[i] = np.interp(nu0, freq_sorted, f_nu_sorted)
            continue
        window = np.linspace(lo, hi, n_window_samples)
        values = np.interp(window, freq_sorted, f_nu_sorted)
        # Unweighted top-hat average -- a plain smoothing kernel, not a
        # photon-counting response integral (see module docstring).
        smoothed[i] = np.trapezoid(values, window) / (hi - lo)
    return smoothed
