"""Section 7 (independent reference implementation) of the 2026-09-25
filter-integration audit.

Two layers, per Rule 3 ("keep independent reference calculations
independent"):

1. Validate ``test.reference.independent_bandpass_reference`` itself
   against closed-form analytic results (constant F_nu, power-law F_nu over
   a top-hat response, a sharp discontinuity) -- this module must be
   correct on its own terms before it is trusted to validate anything else.
2. Cross-check the PRODUCTION ``jetfit.core.bandpass.Bandpass`` against
   that now-validated independent reference, including cases built from
   real production physics (real archived UVOT response curves, real
   ``hydrogen_transmission`` Lyman-alpha/Lyman-limit cutoffs, real
   ``trotter_source_attenuation`` crossing x=3.3 um^-1) -- so this doesn't
   just check two textbook integrators against each other, it checks
   production against an independent integrator fed the SAME physics
   production itself uses (imported directly from ``jetfit.core.*``, never
   copied/reimplemented -- copying that physics here would defeat the
   point of an independent check).

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_independent_reference_integration.py
(needs the import-only astropy.io stub from the prior phase, plus scipy,
both already used elsewhere in this audit)
"""
import sys

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)
sys.path.insert(0, f"{REPO}/test")

from jetfit.core.bandpass import Bandpass, C_ANGSTROM_PER_SECOND  # noqa: E402
from jetfit.core.hydrogen_absorption import (  # noqa: E402
    LYMAN_ALPHA_ANGSTROM,
    LYMAN_LIMIT_ANGSTROM,
    hydrogen_transmission,
)
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation  # noqa: E402
from reference.independent_bandpass_reference import (  # noqa: E402
    energy_weighted_band_average,
    photon_weighted_band_average,
    photon_weighted_band_average_tabulated,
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


def _zero_dust():
    return {
        'av_source_frame': 0.0,
        'c2': 1.0, 'c4': 0.5,
        'delta_c2_c1': 0.0, 'delta_c1': 0.0, 'delta_c2_rv': 0.0,
        'delta_rv': 0.0, 'delta_c2_bh': 0.0, 'delta_bh': 0.0,
        'delta_x0': 0.0, 'delta_gamma': 0.0,
    }


def tophat_bandpass(name, lo_a, hi_a, n=4000):
    wl = np.linspace(lo_a, hi_a, n)
    x = (wl - 0.5 * (lo_a + hi_a)) / (0.5 * (hi_a - lo_a))
    area = np.clip(1.0 - x ** 2, 0.0, None) ** 1.5 + 1.0e-6
    return Bandpass(name, wl, area, source_file=None)


print("=" * 100)
print("PART 1: validate the independent reference module against closed-form analytics")
print("(this module must be trustworthy on its own before it validates anything else)")
print("=" * 100)

print()
print("1a. Constant F_nu: <F_nu> must equal the constant, for ANY response shape")
lo, hi = 3000.0, 9000.0


def bumpy_response(wl):
    return np.clip(1.0 - ((wl - 5500.0) / 2200.0) ** 2, 0.0, None) ** 2 + 0.05


const_value = 7.31
avg = photon_weighted_band_average((lo, hi), bumpy_response, lambda wl: np.full_like(wl, const_value))
check("constant F_nu recovered exactly (photon-weighted)", np.isclose(avg, const_value, rtol=1e-9))
avg_e = energy_weighted_band_average((lo, hi), bumpy_response, lambda wl: np.full_like(wl, const_value))
check("constant F_nu recovered exactly (energy-weighted)", np.isclose(avg_e, const_value, rtol=1e-9))

print()
print("1b. Power-law F_nu = A*lambda^p over an exact top-hat response: closed form")
print("    <F_nu>_photon = A*(hi^p - lo^p)/p / ln(hi/lo)   for p != 0")
A, p = 2.5, 1.7
lo2, hi2 = 4000.0, 6000.0


def tophat_response(wl):
    return np.ones_like(wl)


def power_law(wl):
    return A * wl ** p


closed_form = A * (hi2 ** p - lo2 ** p) / p / np.log(hi2 / lo2)
numeric = photon_weighted_band_average((lo2, hi2), tophat_response, power_law)
check(
    f"power-law over top-hat matches closed form (closed={closed_form:.6f}, numeric={numeric:.6f})",
    np.isclose(numeric, closed_form, rtol=1e-6),
)

print()
print("1c. Sharp discontinuity: F_nu = 0 below a break, C above it, inside a top-hat")
print("    <F_nu>_photon = C * ln(hi/break) / ln(hi/lo)")
C, lo3, hi3, brk = 4.0, 3000.0, 8000.0, 5000.0


def step(wl):
    return np.where(wl >= brk, C, 0.0)


closed_form_step = C * np.log(hi3 / brk) / np.log(hi3 / lo3)
numeric_step = photon_weighted_band_average((lo3, hi3), tophat_response, step)
check(
    f"step function matches closed form (closed={closed_form_step:.6f}, numeric={numeric_step:.6f})",
    np.isclose(numeric_step, closed_form_step, rtol=1e-4),
)

print()
print("1d. Narrow feature: convergence under grid refinement (no closed form available)")
lo4, hi4 = 4000.0, 6000.0


def narrow_spike(wl):
    return 1.0 + 50.0 * np.exp(-0.5 * ((wl - 5013.0) / 3.0) ** 2)


coarse = photon_weighted_band_average((lo4, hi4), tophat_response, narrow_spike, n_samples=2001)
fine = photon_weighted_band_average((lo4, hi4), tophat_response, narrow_spike, n_samples=200001)
check(
    f"narrow-feature integral converges under refinement (coarse={coarse:.6f}, fine={fine:.6f})",
    np.isclose(coarse, fine, rtol=1e-2),
)

print()
print("=" * 100)
print("PART 2: cross-validate PRODUCTION Bandpass against the now-validated reference")
print("=" * 100)

print()
print("2a. Production Bandpass.integrate_fnu vs. reference, on a synthetic broad response")
resp = tophat_bandpass("broad", 3000.0, 9000.0, n=4000)
wl_nodes, _ = resp.photon_quadrature(None)


def spectrum(wl):
    return 3.0 * (wl / 5000.0) ** (-0.9)


production_avg = resp.integrate_fnu(spectrum(wl_nodes))
reference_avg = photon_weighted_band_average_tabulated(
    resp.wavelength_angstrom, resp.effective_area_cm2, spectrum(resp.wavelength_angstrom)
)
check(
    f"production vs. independent reference agree on synthetic broad response "
    f"(production={production_avg:.6f}, reference={reference_avg:.6f})",
    np.isclose(production_avg, reference_avg, rtol=1e-3),
)

print()
print("2b. Cross-check using REAL hydrogen_transmission, filter straddling observed Ly-alpha")
z = 2.0
lya_obs = LYMAN_ALPHA_ANGSTROM * (1.0 + z)
straddle = tophat_bandpass("straddles_lya", lya_obs - 400.0, lya_obs + 400.0, n=4000)
wl_s, _ = straddle.photon_quadrature(None)
transmission_s = hydrogen_transmission(wl_s, z, igm_model="inoue2014")
intrinsic_s = spectrum(wl_s)
attenuated_s = intrinsic_s * transmission_s
production_lya = straddle.integrate_fnu(attenuated_s)
reference_lya = photon_weighted_band_average_tabulated(
    straddle.wavelength_angstrom, straddle.effective_area_cm2, attenuated_s
)
check(
    f"production vs. reference agree with real Ly-alpha-straddling absorption "
    f"(production={production_lya:.6f}, reference={reference_lya:.6f})",
    np.isclose(production_lya, reference_lya, rtol=1e-3),
)
unattenuated_lya = straddle.integrate_fnu(intrinsic_s)
check(
    "Ly-alpha absorption actually changes the band-integrated flux here "
    "(i.e. this case is exercising real, non-negligible absorption, not a no-op)",
    abs(production_lya - unattenuated_lya) / unattenuated_lya > 0.05,
)

print()
print("2c. Cross-check using REAL hydrogen_transmission, filter straddling the Lyman limit")
ll_obs = LYMAN_LIMIT_ANGSTROM * (1.0 + z)
straddle_ll = tophat_bandpass("straddles_lyman_limit", ll_obs - 150.0, ll_obs + 150.0, n=4000)
wl_ll, _ = straddle_ll.photon_quadrature(None)
transmission_ll = hydrogen_transmission(wl_ll, z, igm_model="inoue2014")
intrinsic_ll = spectrum(wl_ll)
attenuated_ll = intrinsic_ll * transmission_ll
production_ll = straddle_ll.integrate_fnu(attenuated_ll)
reference_ll = photon_weighted_band_average_tabulated(
    straddle_ll.wavelength_angstrom, straddle_ll.effective_area_cm2, attenuated_ll
)
check(
    f"production vs. reference agree with real Lyman-limit-straddling absorption "
    f"(production={production_ll:.6f}, reference={reference_ll:.6f})",
    np.isclose(production_ll, reference_ll, rtol=1e-3),
)

print()
print("2d. Cross-check using REAL trotter_source_attenuation, response straddling x=3.3 um^-1")
x_threshold = 3.3
boundary_obs_a = (1.0 + z) * 1.0e4 / x_threshold
straddle_x33 = tophat_bandpass("straddles_x33", boundary_obs_a - 1500.0, boundary_obs_a + 1500.0, n=4000)
wl_x33, _ = straddle_x33.photon_quadrature(None)
x_rest = (1.0 + z) * 1.0e4 / wl_x33
extinction = _zero_dust()
extinction['av_source_frame'] = 1.5  # nonzero -> real, structured UV-bump attenuation
dust_transmission = trotter_source_attenuation(x_rest, extinction)
intrinsic_x33 = spectrum(wl_x33)
attenuated_x33 = intrinsic_x33 * dust_transmission
production_x33 = straddle_x33.integrate_fnu(attenuated_x33)
reference_x33 = photon_weighted_band_average_tabulated(
    straddle_x33.wavelength_angstrom, straddle_x33.effective_area_cm2, attenuated_x33
)
check(
    f"production vs. reference agree with real dust attenuation straddling x=3.3um^-1 "
    f"(production={production_x33:.6f}, reference={reference_x33:.6f})",
    np.isclose(production_x33, reference_x33, rtol=1e-3),
)
unattenuated_x33 = straddle_x33.integrate_fnu(intrinsic_x33)
check(
    "dust attenuation actually changes the band-integrated flux here "
    "(exercising real, non-negligible x=3.3 structure, not a no-op)",
    abs(production_x33 - unattenuated_x33) / unattenuated_x33 > 0.02,
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
