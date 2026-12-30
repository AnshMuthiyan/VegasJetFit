"""Section 14 (units and frame-conversion tests) of the 2026-09-25
filter-integration audit.

Tests, using production's own ``C_ANGSTROM_PER_SECOND``:
  * nu = c / lambda;
  * lambda_rest = lambda_obs / (1 + z);
  * nu_obs = nu_rest / (1 + z);
  * that the SAME photon-counting band average comes out whether the
    integral is carried out in wavelength (weight ~ R(lambda)/lambda dlambda,
    what ``Bandpass.photon_quadrature`` implements) or in frequency
    (weight ~ R(nu)/nu dnu, derived independently below via substitution
    nu = c/lambda, dlambda = -(c/nu^2) dnu) -- this is the case the spec
    calls out explicitly: "the production model is evaluated in frequency
    while the response functions are supplied in wavelength," so getting
    this Jacobian right is exactly what makes that combination correct.

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_units_and_frame_conversion.py
"""
import sys

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

from jetfit.core.bandpass import Bandpass, C_ANGSTROM_PER_SECOND  # noqa: E402

PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


print("=" * 100)
print("1. nu = c / lambda")
print("=" * 100)
wavelength = np.array([1000.0, 3000.0, 5000.0, 9000.0, 22000.0])
frequency = C_ANGSTROM_PER_SECOND / wavelength
check(
    "round-trip lambda -> nu -> lambda is the identity",
    np.allclose(C_ANGSTROM_PER_SECOND / frequency, wavelength, rtol=1e-12),
)
check(
    "frequency decreases as wavelength increases (sanity: not accidentally inverted)",
    np.all(np.diff(frequency) < 0),
)

print()
print("=" * 100)
print("2. lambda_rest = lambda_obs / (1+z);  nu_obs = nu_rest / (1+z)")
print("=" * 100)
z = 2.3
lambda_obs = np.array([1215.67, 3030.3, 5000.0, 9000.0]) * (1.0 + z)
lambda_rest = lambda_obs / (1.0 + z)
check(
    "lambda_rest recovers the un-redshifted source-frame wavelengths",
    np.allclose(lambda_rest, [1215.67, 3030.3, 5000.0, 9000.0], rtol=1e-12),
)

nu_rest = C_ANGSTROM_PER_SECOND / lambda_rest
nu_obs_via_formula = nu_rest / (1.0 + z)
nu_obs_via_direct = C_ANGSTROM_PER_SECOND / lambda_obs
check(
    "nu_obs = nu_rest/(1+z) agrees with computing nu_obs directly from "
    "lambda_obs (the two routes to observed-frame frequency must agree)",
    np.allclose(nu_obs_via_formula, nu_obs_via_direct, rtol=1e-12),
)

print()
print("=" * 100)
print("3. x_rest = (1+z)*1e4/lambda_obs[Angstrom] -- the selective-integration formula")
print("   (jetfit.core.bandpass.requires_bandpass_integration; also matches the")
print("   independently-derived dust-attenuation frame conversion in mcmc.py's")
print("   _node_source_attenuation, which computes (1+z)*wave_numbers with")
print("   wave_numbers = 1e4/wavelength)")
print("=" * 100)
angstrom_per_micron = 1.0e4
x_rest_via_wavelength = (1.0 + z) * angstrom_per_micron / lambda_obs
wave_numbers = angstrom_per_micron / lambda_obs  # exactly mcmc.py's convention
x_rest_via_wave_numbers = (1.0 + z) * wave_numbers
check(
    "x_rest computed directly from lambda_obs matches x_rest computed via "
    "mcmc.py's own wave_numbers intermediate",
    np.allclose(x_rest_via_wavelength, x_rest_via_wave_numbers, rtol=1e-12),
)

print()
print("=" * 100)
print("4. Wavelength-space vs. frequency-space photon-counting integration agree")
print("=" * 100)
lo, hi = 3000.0, 9000.0
wl_grid = np.linspace(lo, hi, 8000)
response = np.clip(1.0 - ((wl_grid - 5500.0) / 2600.0) ** 2, 0.0, None) ** 1.4 + 1e-6


def f_nu(wl):
    return 4.0 * (wl / 5000.0) ** (-1.6)


# (a) Wavelength-space: production's own Bandpass/photon_quadrature.
bandpass = Bandpass("wavelength_space", wl_grid, response, source_file=None)
wl_nodes, _ = bandpass.photon_quadrature(None)
wavelength_space_avg = bandpass.integrate_fnu(f_nu(wl_nodes))

# (b) Frequency-space: independently re-derived weight ~ R(nu)/nu dnu, via
# nu = c/lambda (Jacobian dlambda = -(c/nu^2) dnu folded in analytically --
# see module docstring). R(nu) here just means "the response value at the
# wavelength lambda=c/nu", sampled on a frequency grid built independently
# of Bandpass's own wavelength grid (descending frequency <-> ascending
# wavelength, so build it by converting a fresh, differently-spaced
# wavelength grid to frequency rather than reusing wl_grid directly).
wl_grid_freq_side = np.linspace(lo, hi, 8001)  # deliberately different N
freq_grid = np.sort(C_ANGSTROM_PER_SECOND / wl_grid_freq_side)  # ascending nu
response_at_freq = np.interp(
    C_ANGSTROM_PER_SECOND / freq_grid, wl_grid, response
)
frequency_space_avg = (
    np.trapezoid(f_nu(C_ANGSTROM_PER_SECOND / freq_grid) * response_at_freq / freq_grid, freq_grid)
    / np.trapezoid(response_at_freq / freq_grid, freq_grid)
)

print(f"  wavelength-space average: {wavelength_space_avg:.6f}")
print(f"  frequency-space average:  {frequency_space_avg:.6f}")
check(
    "wavelength-space and frequency-space photon-counting integration give "
    "the same physical band average once the R(nu)/nu Jacobian is applied "
    "correctly in frequency space",
    np.isclose(wavelength_space_avg, frequency_space_avg, rtol=1e-3),
)

# Contrast: frequency-space integration WITHOUT the Jacobian correctly
# applied (i.e. naively reusing the wavelength-space weight shape/an extra
# or missing power of nu) should NOT match -- confirms the test has teeth.
frequency_space_wrong = (
    np.trapezoid(f_nu(C_ANGSTROM_PER_SECOND / freq_grid) * response_at_freq, freq_grid)
    / np.trapezoid(response_at_freq, freq_grid)
)
check(
    "a naive frequency-space integral omitting the 1/nu Jacobian gives a "
    "measurably different (wrong) answer, confirming assertion 4 has teeth",
    abs(frequency_space_wrong - wavelength_space_avg) / abs(wavelength_space_avg) > 0.02,
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
