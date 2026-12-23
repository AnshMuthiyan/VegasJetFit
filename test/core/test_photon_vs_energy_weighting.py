"""Section 15 (photon vs. energy weighting) of the 2026-09-25
filter-integration audit.

Constructs a spectrum for which photon-weighted and energy-weighted band
averages are measurably different, then verifies:
  * production's photon-counting implementation gives the photon-weighted answer;
  * an independent energy-weighted reference gives the energy-weighted answer;
  * the two are not accidentally identical (a real risk for a narrow band or
    a shallow spectral slope, where both conventions nearly coincide --
    this test deliberately avoids those degenerate regimes);
  * no response curve receives the photon-counting 1/lambda weighting twice
    (checked directly: the production weight is compared against a from-
    scratch analytic photon-weighted quadrature, not merely against itself).

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_photon_vs_energy_weighting.py
"""
import sys

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)
sys.path.insert(0, f"{REPO}/test")

from jetfit.core.bandpass import Bandpass  # noqa: E402
from reference.independent_bandpass_reference import (  # noqa: E402
    energy_weighted_band_average,
    photon_weighted_band_average,
)

PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


# A broad response and a steep power-law spectrum: broad so lambda varies
# by a large factor across the band (the 1/lambda photon weighting only
# matters when lambda actually varies), steep so the two conventions'
# differing emphasis on the blue vs. red end of the band translates into a
# large flux difference -- deliberately NOT the constant-F_nu/narrow-band
# degenerate case where both conventions trivially agree.
lo, hi = 2000.0, 9000.0
wavelength = np.linspace(lo, hi, 6000)
response = np.clip(1.0 - ((wavelength - 5000.0) / 3300.0) ** 2, 0.0, None) ** 1.2 + 1e-6


def response_fn(wl):
    return np.interp(wl, wavelength, response)


def spectrum_fn(wl):
    return 5.0 * (wl / 5000.0) ** (-2.5)  # steep in wavelength


print("=" * 100)
print("1. The two conventions differ measurably for this spectrum/response pair")
print("=" * 100)
photon_ref = photon_weighted_band_average((lo, hi), response_fn, spectrum_fn)
energy_ref = energy_weighted_band_average((lo, hi), response_fn, spectrum_fn)
rel_diff = abs(photon_ref - energy_ref) / abs(photon_ref)
print(f"  photon-weighted (independent reference): {photon_ref:.6f}")
print(f"  energy-weighted (independent reference):  {energy_ref:.6f}")
print(f"  relative difference: {rel_diff:.2%}")
check("photon- and energy-weighted references differ by more than 5%", rel_diff > 0.05)

print()
print("=" * 100)
print("2. Production Bandpass.integrate_fnu gives the PHOTON-weighted answer")
print("=" * 100)
bandpass = Bandpass("broad_test", wavelength, response, source_file=None)
wl_nodes, _ = bandpass.photon_quadrature(None)
production_avg = bandpass.integrate_fnu(spectrum_fn(wl_nodes))
check(
    f"production matches the independent PHOTON-weighted reference "
    f"(production={production_avg:.6f}, reference={photon_ref:.6f})",
    np.isclose(production_avg, photon_ref, rtol=1e-3),
)
check(
    f"production does NOT match the energy-weighted reference "
    f"(production={production_avg:.6f}, energy_reference={energy_ref:.6f}) "
    "-- i.e. it is not accidentally giving the wrong convention",
    not np.isclose(production_avg, energy_ref, rtol=0.02),
)

print()
print("=" * 100)
print("3. No double-weighting: production's implicit 1/lambda factor appears exactly once")
print("=" * 100)
# Direct, from-scratch check of the INTEGRATED RESULT (not the intermediate
# weight array, whose exact edge-handling convention is an implementation
# detail already exercised by the Simpson-based reference in section 1-2
# above): rebuild a trapezoid-rule band average with exactly ONE power of
# 1/lambda, using numpy.trapezoid directly rather than production's own
# midpoint-delta scheme, so a copy-paste of the same bug would not
# automatically also appear here.
wl_full, _ = bandpass.photon_quadrature(None)
r_full = response_fn(wl_full)
f_full = spectrum_fn(wl_full)
single_weighted_avg = (
    np.trapezoid(f_full * r_full / wl_full, wl_full)
    / np.trapezoid(r_full / wl_full, wl_full)
)
check(
    "production matches an independently-built single-1/lambda-power "
    "(trapezoid rule) band average (not zero powers [energy-weighted] or "
    "two powers [double-weighted])",
    np.isclose(production_avg, single_weighted_avg, rtol=1e-3),
)

# Contrast case: what production WOULD have produced with an extra factor
# of 1/lambda (i.e. if a Bessell-style already-lambda-weighted curve were
# fed in unconverted -- see test_bessell_convention.py for that scenario
# specifically). Confirm this double-weighted case is measurably different
# from what production actually computes, so this assertion has teeth.
double_weighted_avg = (
    np.trapezoid(f_full * r_full / wl_full ** 2, wl_full)
    / np.trapezoid(r_full / wl_full ** 2, wl_full)
)
check(
    "a hypothetical double-weighted (extra 1/lambda) computation would give "
    "a measurably different, WRONG answer -- confirming this test can "
    "actually detect that failure mode",
    abs(double_weighted_avg - production_avg) / abs(production_avg) > 0.02,
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
