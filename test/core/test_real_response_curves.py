"""Section 13 (response-curve test suite) of the filter-integration audit,
run against the REAL bundled response files (6 Swift/UVOT CALDB ARFs, 2
HST/WFC3 SVO VOTables) -- every label in ``available_bandpasses()``.

For every filter, checks: wavelength range is physically sensible and
consistent with the filter's documented location, grid is strictly
monotonic after loading, all values finite and non-negative, photon
quadrature weights are normalized, the loader applied the ORDINARY
(not Bessell lambda-weighted) convention, and photon weighting is applied
exactly once. Also checks that no bandpass silently extrapolates: a flux
evaluated only inside the curve's own support gives the same answer as
one defined over a wider range.

Needs real astropy (FITS/VOTable parsing). Run:
    python3 test_real_response_curves.py /path/to/repo
"""
import sys

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else ""
if STUBS:
    sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

from jetfit.core.bandpass import available_bandpasses, get_bandpass  # noqa: E402

PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


# Broad, conservative expected pivot windows (Angstrom) -- deliberately wide
# so this catches unit/convention blunders (e.g. microns vs Angstrom, a
# lambda-weighted curve shifting the pivot, the wrong file mapped to a
# label) without pretending to a precision the task did not ask for.
EXPECTED_PIVOT_WINDOW = {
    "uvw2": (1900.0, 2200.0),
    "uvm2": (2150.0, 2350.0),
    "uvw1": (2450.0, 2750.0),
    "uvot-u": (3300.0, 3650.0),
    "uvot-b": (4200.0, 4500.0),
    "uvot-v": (5250.0, 5600.0),
    "F775W": (7400.0, 8000.0),
    "F125W": (12000.0, 13000.0),
}

print("=" * 100)
print("Real bundled response curves: per-filter checks")
print("=" * 100)
for name in available_bandpasses():
    band = get_bandpass(name)
    wl, area = band.wavelength_angstrom, band.effective_area_cm2
    nodes_wl, weights = band.photon_quadrature(None)
    pivot = band.pivot_wavelength_angstrom
    lo, hi = EXPECTED_PIVOT_WINDOW[name]
    print(f"\n  {name}: {wl.size} points, {wl.min():.1f}-{wl.max():.1f} A, "
          f"pivot {pivot:.1f} A, source={band.source_file.name}")
    check(f"{name}: loads (not None)", band is not None)
    check(f"{name}: wavelength grid strictly increasing", bool(np.all(np.diff(wl) > 0)))
    check(f"{name}: all wavelengths/responses finite, response >= 0",
          bool(np.all(np.isfinite(wl)) and np.all(np.isfinite(area)) and np.all(area >= 0)))
    check(f"{name}: pivot {pivot:.1f} A inside expected window [{lo:.0f}, {hi:.0f}] A",
          lo <= pivot <= hi)
    check(f"{name}: photon-quadrature weights sum to 1", np.isclose(weights.sum(), 1.0, rtol=1e-12))
    check(f"{name}: quadrature nodes lie within the curve's own support (no extrapolation)",
          nodes_wl.min() >= wl.min() and nodes_wl.max() <= wl.max())

    # Photon weighting applied exactly once: weights must equal
    # R*delta/lambda (normalized), not R*delta (energy) nor R*delta/lambda^2.
    # delta is taken from the FILE, not from the code under test: an OGIP ARF
    # tabulates bin averages over WAVE_MIN..WAVE_MAX, so every bin (edge bins
    # included) has its full width; an SVO VOTable tabulates point samples,
    # whose trapezoid cells are half-width at the two ends.
    if band.source_file.suffix.lower() == ".arf":
        from astropy.io import fits
        with fits.open(band.source_file) as hdus:
            data = hdus[1].data
            centre = 0.5 * (np.asarray(data["WAVE_MIN"], float) + np.asarray(data["WAVE_MAX"], float))
            width = np.abs(np.asarray(data["WAVE_MAX"], float) - np.asarray(data["WAVE_MIN"], float))
        delta = width[np.argsort(centre)]
        check(f"{name}: ARF edge bins keep their full width "
              f"({delta[0]:.1f} A, {delta[-1]:.1f} A)",
              np.allclose(band._cell_widths(), delta))
    else:
        delta = np.empty_like(wl)
        delta[0] = 0.5 * (wl[1] - wl[0])
        delta[-1] = 0.5 * (wl[-1] - wl[-2])
        delta[1:-1] = 0.5 * (wl[2:] - wl[:-2])
    expected = area * delta / wl
    keep = expected > 0
    expected = expected[keep] / expected[keep].sum()
    check(f"{name}: weights are exactly R*dlambda/lambda (single photon weighting, "
          "ordinary R(lambda) convention -- not Bessell lambda*R)",
          np.allclose(weights, expected, rtol=1e-10, atol=0.0))

    # Constant F_nu must be preserved exactly (AB-equivalent normalization).
    check(f"{name}: constant F_nu integrates to itself",
          np.isclose(np.sum(3.7 * weights), 3.7, rtol=1e-12))

    # No silent extrapolation: a spectrum that differs only OUTSIDE the
    # curve's support must give an identical band average.
    def inside_only(w):
        return (w / 5000.0) ** -1.0

    def differs_outside(w):
        out = (w / 5000.0) ** -1.0
        out = np.where((w < wl.min()) | (w > wl.max()), 1e6, out)
        return out

    check(f"{name}: band average ignores flux outside the curve's support",
          np.isclose(np.sum(inside_only(nodes_wl) * weights),
                     np.sum(differs_outside(nodes_wl) * weights), rtol=1e-14))

print()
print("=" * 100)
print("Independent cross-check: pivot wavelength vs. the value SVO publishes "
      "inside each bundled VOTable (WavelengthPivot PARAM)")
print("=" * 100)
import xml.etree.ElementTree as ET  # noqa: E402


def _svo_param(path, name):
    for el in ET.parse(str(path)).getroot().iter():
        if el.tag.rsplit("}", 1)[-1] == "PARAM" and el.get("name") == name:
            return el.get("value")
    return None


for name in ("F775W", "F125W"):
    band = get_bandpass(name)
    published = float(_svo_param(band.source_file, "WavelengthPivot"))
    ours = band.pivot_wavelength_angstrom
    rel = abs(ours - published) / published
    print(f"  {name}: ours {ours:.3f} A, SVO {published:.3f} A, rel. diff {rel:.2e}")
    check(f"{name}: photon-counting pivot matches SVO's published pivot to 1e-4 "
          "(independent check of the weighting convention on real data)",
          rel < 1e-4)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
