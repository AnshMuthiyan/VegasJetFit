"""Section 12 (dust x hydrogen interaction) of the 2026-09-25
filter-integration audit.

Verifies attenuation is applied correctly and exactly once, and that
getting the order/frame wrong is DETECTABLE (i.e. these failure modes are
not accidentally invisible). Cannot exercise
``MCMCModels.integrate_spectral_bandpass``/``_node_extinction`` directly in
this sandbox (needs emcee), but those methods are thin, well-understood
glue over exactly the real functions used here (``trotter_source_attenuation``,
``hydrogen_transmission``, ``Bandpass.integrate_fnu``) -- confirmed by
reading mcmc.py lines ~1409-1461 directly: ``integrate_spectral_bandpass``
computes ``_node_extinction`` (dust*MW) at every response wavelength node
via ``1.0e4 / wavelength`` (source-frame conversion happens inside
``_node_source_attenuation`` via ``(1.0 + z) * wave_numbers``) and multiplies
it into the intrinsic flux BEFORE the weighted sum -- exactly the "correct
order" reproduced below. So this test reconstructs mcmc.py's actual
call-order at the physics-function level, which is what actually determines
correctness here; the MCMCModels-level wiring is exercised separately in
test_bandpass_selective_integration.py (delivered for the real venv).

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_dust_hydrogen_ordering.py
"""
import sys

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

from jetfit.core.bandpass import Bandpass  # noqa: E402
from jetfit.core.hydrogen_absorption import (  # noqa: E402
    LYMAN_ALPHA_ANGSTROM,
    hydrogen_transmission,
)
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation  # noqa: E402

PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


def _dust(av):
    return {
        'av_source_frame': av,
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


def intrinsic(wl):
    return 4.0 * (wl / 5000.0) ** (-1.1)


z = 2.0
extinction = _dust(1.6)

# A filter straddling BOTH observed-frame Ly-alpha and real x=3.3um^-1 dust
# structure at this redshift -- attenuation varies strongly across it,
# which is exactly the regime where a wrong operation order produces a
# measurable discrepancy (Section 12's explicit instruction).
lya_obs = LYMAN_ALPHA_ANGSTROM * (1.0 + z)
band = tophat_bandpass("straddles_both", lya_obs - 600.0, lya_obs + 600.0, n=6000)
wl_nodes, weight_nodes = band.photon_quadrature(None)


def dust_transmission_source_frame(wl_obs):
    x_rest = (1.0 + z) * 1.0e4 / wl_obs  # CORRECT: source-frame x, per mcmc.py
    return trotter_source_attenuation(x_rest, extinction)


def hydrogen_transmission_correct(wl_obs):
    return hydrogen_transmission(wl_obs, z, igm_model="inoue2014")


print("=" * 100)
print("1. Correct order: attenuate PER WAVELENGTH NODE, then integrate "
      "(mcmc.py's actual order)")
print("=" * 100)
attenuation_per_node = dust_transmission_source_frame(wl_nodes) * hydrogen_transmission_correct(wl_nodes)
intrinsic_per_node = intrinsic(wl_nodes)
correct_result = np.sum(intrinsic_per_node * attenuation_per_node * weight_nodes)
print(f"  correct (attenuate-then-integrate) result: {correct_result:.6f}")

print()
print("=" * 100)
print("2. Wrong order: integrate the UNATTENUATED spectrum first, then apply "
      "attenuation evaluated at one representative (pivot) wavelength -- "
      "i.e. treat the straddling feature as monochromatic (Rule 7's "
      "forbidden case)")
print("=" * 100)
unattenuated_band_average = np.sum(intrinsic_per_node * weight_nodes)
pivot_wl = band.pivot_wavelength_angstrom
pivot_attenuation = (
    dust_transmission_source_frame(np.array([pivot_wl]))[0]
    * hydrogen_transmission_correct(np.array([pivot_wl]))[0]
)
wrong_result = unattenuated_band_average * pivot_attenuation
print(f"  wrong (integrate-then-attenuate-at-pivot) result: {wrong_result:.6f}")

rel_error = abs(wrong_result - correct_result) / abs(correct_result)
print(f"  relative error from the wrong order: {rel_error:.2%}")
check(
    "wrong order (post-integration monochromatic attenuation) gives a "
    "measurably different, incorrect result for a straddling feature",
    rel_error > 0.05,
)

print()
print("=" * 100)
print("3. Sanity control: for a filter with NEARLY CONSTANT attenuation "
      "across its band, order should barely matter (confirms case 2's "
      "failure isn't a test artifact independent of what's being varied)")
print("=" * 100)
quiet_band = tophat_bandpass("quiet_no_structure", 8000.0, 8600.0, n=4000)
wl_quiet, weight_quiet = quiet_band.photon_quadrature(None)
atten_quiet = dust_transmission_source_frame(wl_quiet) * hydrogen_transmission_correct(wl_quiet)
correct_quiet = np.sum(intrinsic(wl_quiet) * atten_quiet * weight_quiet)
pivot_quiet = quiet_band.pivot_wavelength_angstrom
atten_quiet_pivot = (
    dust_transmission_source_frame(np.array([pivot_quiet]))[0]
    * hydrogen_transmission_correct(np.array([pivot_quiet]))[0]
)
wrong_quiet = np.sum(intrinsic(wl_quiet) * weight_quiet) * atten_quiet_pivot
rel_error_quiet = abs(wrong_quiet - correct_quiet) / abs(correct_quiet)
print(f"  relative error from wrong order, quiet band: {rel_error_quiet:.4%}")
check(
    "for a band with no strong absorption/dust structure, order barely "
    "matters (<0.5% -- confirms case 2's large error is real physics, not "
    "a generic quadrature artifact)",
    rel_error_quiet < 0.005,
)

print()
print("=" * 100)
print("4. Double application: attenuating twice is measurably wrong")
print("=" * 100)
double_applied = np.sum(intrinsic_per_node * attenuation_per_node ** 2 * weight_nodes)
rel_error_double = abs(double_applied - correct_result) / abs(correct_result)
check(
    f"double-applying attenuation changes the result by a large, detectable "
    f"amount ({rel_error_double:.2%})",
    rel_error_double > 0.05,
)

print()
print("=" * 100)
print("5. Missing application: skipping attenuation entirely is measurably wrong")
print("=" * 100)
missing_applied = unattenuated_band_average
rel_error_missing = abs(missing_applied - correct_result) / abs(correct_result)
check(
    f"omitting attenuation changes the result by a large, detectable amount "
    f"({rel_error_missing:.2%})",
    rel_error_missing > 0.05,
)

print()
print("=" * 100)
print("6. Wrong frame: applying dust attenuation at OBSERVER-frame x instead "
      "of source-frame x (dropping the (1+z) factor) is measurably wrong")
print("=" * 100)


def dust_transmission_observer_frame_bug(wl_obs):
    x_obs = 1.0e4 / wl_obs  # BUG: missing the (1+z) source-frame conversion
    return trotter_source_attenuation(x_obs, extinction)


wrong_frame_attenuation = dust_transmission_observer_frame_bug(wl_nodes) * hydrogen_transmission_correct(wl_nodes)
wrong_frame_result = np.sum(intrinsic_per_node * wrong_frame_attenuation * weight_nodes)
rel_error_frame = abs(wrong_frame_result - correct_result) / abs(correct_result)
check(
    f"dropping the (1+z) source-frame conversion for dust changes the "
    f"result by a large, detectable amount ({rel_error_frame:.2%}) -- "
    f"confirms mcmc.py's explicit (1.0+z)*wave_numbers step is load-bearing",
    rel_error_frame > 0.05,
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
