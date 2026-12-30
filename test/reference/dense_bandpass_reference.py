"""Dense, independent reference for photon-counting band averages of REAL
response files (verification protocol §10-§11).

Independent of production in every numerical step. It never imports
``jetfit.core.bandpass`` and does not reuse production's wavelength grid:

* reads the raw response file itself (OGIP ARF columns WAVE_MIN/WAVE_MAX/
  SPECRESP, or an SVO VOTable's Wavelength/Transmission table);
* interprets it as its format defines: an ARF gives the effective area
  averaged over each [WAVE_MIN, WAVE_MAX] bin -> piecewise constant; an SVO
  table gives point samples -> linear interpolation between points;
* builds its own grid: every bin/interval subdivided into ``subdivisions``
  equal steps, plus any caller-supplied ``breakpoints`` (e.g. observed Ly-alpha,
  Lyman limit) inserted exactly, so a step discontinuity never falls inside a
  cell;
* evaluates the caller's integrand f(lambda) (F_nu x transmission) on that grid;
* integrates  <F_nu> = int f A / lambda dlambda / int A / lambda dlambda  with
  the trapezoid rule on the dense grid (piecewise-constant A is handled by
  duplicating each bin edge so no cell straddles two bins).

``converged_band_average`` doubles ``subdivisions`` until successive results
agree to ``rtol`` and reports the achieved agreement, so the reference's own
numerical error is measured rather than assumed.

The physics being integrated (the spectrum, dust and H I transmission) is
supplied by the caller and is intentionally shared with production: this
module tests the INTEGRATION, not the physics.
"""
from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np


def read_response(path):
    """Return ('bins', lo, hi, area) for an ARF or ('points', wl, resp) for SVO."""
    path = Path(path)
    if path.suffix.lower() == ".arf":
        from astropy.io import fits  # real astropy in the user's environment
        with fits.open(path, memmap=False) as hdus:
            data = hdus[1].data
            edge_a = np.asarray(data["WAVE_MIN"], float)
            edge_b = np.asarray(data["WAVE_MAX"], float)
            area = np.asarray(data["SPECRESP"], float)
        # The Swift/UVOT ARFs list bins in ENERGY order, so their WAVE_MIN
        # column holds each bin's LONGER wavelength (e.g. 5375 -> 5365 A).
        # Order each bin's edges explicitly rather than trusting the names.
        lo = np.minimum(edge_a, edge_b)
        hi = np.maximum(edge_a, edge_b)
        order = np.argsort(lo)
        return "bins", lo[order], hi[order], area[order]
    root = ET.parse(str(path)).getroot()
    tag = lambda e: e.tag.rsplit("}", 1)[-1]
    fields = [e.get("name") for e in root.iter() if tag(e) == "FIELD"]
    rows = np.array([[float(td.text) for td in tr if tag(td) == "TD"]
                     for tr in root.iter() if tag(tr) == "TR"], float)
    wl = rows[:, fields.index("Wavelength")]
    resp = rows[:, fields.index("Transmission")]
    order = np.argsort(wl)
    return "points", wl[order], resp[order]


def _dense_grid(response, subdivisions, breakpoints):
    kind = response[0]
    if kind == "bins":
        _, lo, hi, area = response
        keep = area > 0
        lo, hi, area = lo[keep], hi[keep], area[keep]
        pieces_wl, pieces_a = [], []
        for a, b, value in zip(lo, hi, area):
            cuts = [a, b] + [p for p in breakpoints if a < p < b]
            cuts = np.unique(cuts)
            for c0, c1 in zip(cuts[:-1], cuts[1:]):
                wl = np.linspace(c0, c1, subdivisions + 1)
                pieces_wl.append(wl)
                pieces_a.append(np.full(wl.size, value))
        return pieces_wl, pieces_a
    _, wl0, r0 = response
    cuts = np.unique(np.concatenate([wl0, [p for p in breakpoints if wl0[0] < p < wl0[-1]]]))
    pieces_wl, pieces_a = [], []
    for c0, c1 in zip(cuts[:-1], cuts[1:]):
        wl = np.linspace(c0, c1, subdivisions + 1)
        pieces_wl.append(wl)
        pieces_a.append(np.interp(wl, wl0, r0))
    return pieces_wl, pieces_a


def band_average(response, integrand, subdivisions=8, breakpoints=()):
    """Photon-weighted band average of ``integrand(lambda_angstrom)``."""
    pieces_wl, pieces_a = _dense_grid(response, subdivisions, breakpoints)
    wl = np.concatenate(pieces_wl)
    area = np.concatenate(pieces_a)
    # Evaluate each piece's end points as one-sided limits from inside the
    # piece, so a step located exactly at a breakpoint (Lyman limit, observed
    # Ly-alpha) is assigned to the correct side in both neighbouring pieces.
    eval_wl = []
    for piece in pieces_wl:
        inner = piece.copy()
        nudge = 1e-9 * (piece[-1] - piece[0])
        inner[0] += nudge
        inner[-1] -= nudge
        eval_wl.append(inner)
    values = np.asarray(integrand(np.concatenate(eval_wl)), float)
    num = den = 0.0
    start = 0
    for piece in pieces_wl:
        stop = start + piece.size
        w = area[start:stop] / wl[start:stop]
        num += np.trapezoid(values[start:stop] * w, wl[start:stop])
        den += np.trapezoid(w, wl[start:stop])
        start = stop
    return num / den


def converged_band_average(response, integrand, breakpoints=(), rtol=1e-7,
                           start=4, max_subdivisions=512):
    """Refine until two successive results agree to ``rtol``.

    Returns (value, achieved_relative_change, subdivisions_used).
    """
    n = start
    previous = band_average(response, integrand, n, breakpoints)
    while n < max_subdivisions:
        n *= 2
        current = band_average(response, integrand, n, breakpoints)
        change = abs(current - previous) / abs(current)
        if change < rtol:
            return current, change, n
        previous = current
    return current, change, n
