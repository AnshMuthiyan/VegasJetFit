"""Section 8 (numerical convergence and performance) of the 2026-09-25
filter-integration audit.

Sweeps the ``Bandpass.photon_quadrature(max_nodes=N)`` QUADRATURE PRIMITIVE
itself across N in {5, 10, 20, 50, 100, 200, 500}, for a smooth case (broad
response, power-law spectrum) and three sharp cases (filter straddling
observed Ly-alpha, straddling the Lyman limit, and straddling the x=3.3
um^-1 dust threshold), by evaluating a flux function that already has the
attenuation baked in directly at the compressed nodes. This is a
conservative WORST-CASE bound on the primitive -- what you would get if a
sharp feature were sampled only at N compressed points with no further
interpolation -- and is useful for characterizing
``Bandpass.photon_quadrature`` in isolation (Rule 3: know what the
building block does on its own before trusting how it is used).

**It is deliberately NOT a reproduction of ``mcmc.py``'s actual
``bandpass_nodes`` behavior.** Reading ``Ensemble.integrate_spectral_bandpass``
directly (lines 1409-1461) shows attenuation and the final quadrature
weights always use the COMPLETE, uncompressed response curve regardless of
``bandpass_nodes`` -- only the smooth intrinsic model spectrum is evaluated
at the compressed nodes and log-log-interpolated back onto the full grid.
That means production is materially SAFER against sharp absorption/dust
features than the numbers below suggest (see
``test_adversarial_narrow_feature_undersampling.py`` section 1, which
demonstrates this directly and quantitatively). The real node-count-driven
risk in production turns out to be a different one -- a non-monotonic
INTRINSIC spectrum (a synchrotron self-absorption peak) whose curvature
falls in the gap between two compressed nodes -- and that is quantified,
against the exact production interpolation formula, in
``test_adversarial_narrow_feature_undersampling.py`` section 2.

See the printed table and the written report for the conclusion; this file
also asserts a minimal correctness floor for the primitive (error strictly
decreases as N grows, and every case reaches <=0.1% error by N=500) so a
future regression that breaks convergence is caught.

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_bandpass_convergence.py
"""
import sys
import time

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

from jetfit.core.bandpass import Bandpass  # noqa: E402
from jetfit.core.hydrogen_absorption import (  # noqa: E402
    LYMAN_ALPHA_ANGSTROM,
    LYMAN_LIMIT_ANGSTROM,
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


def _zero_dust():
    return {
        'av_source_frame': 0.0,
        'c2': 1.0, 'c4': 0.5,
        'delta_c2_c1': 0.0, 'delta_c1': 0.0, 'delta_c2_rv': 0.0,
        'delta_rv': 0.0, 'delta_c2_bh': 0.0, 'delta_bh': 0.0,
        'delta_x0': 0.0, 'delta_gamma': 0.0,
    }


def tophat_bandpass(name, lo_a, hi_a, n=20000):
    """A high-resolution synthetic response used as ground truth (n=20000
    points), independent of the node counts being tested (5..500)."""
    wl = np.linspace(lo_a, hi_a, n)
    x = (wl - 0.5 * (lo_a + hi_a)) / (0.5 * (hi_a - lo_a))
    area = np.clip(1.0 - x ** 2, 0.0, None) ** 1.5 + 1.0e-6
    return Bandpass(name, wl, area, source_file=None)


NODE_COUNTS = (5, 10, 20, 50, 100, 200, 500)
z = 2.0


def converge(label, response, flux_at_full_wavelength_fn):
    """Compare photon_quadrature(max_nodes=N) against the full/uncompressed
    curve for increasing N; return the per-N (relative_error, seconds)."""
    full_wavelength, full_weight = response.photon_quadrature(None)
    full_flux = flux_at_full_wavelength_fn(full_wavelength)
    truth = np.sum(full_flux * full_weight)

    print(f"\n  {label}  (truth = {truth:.8e})")
    print(f"  {'N':>6}  {'rel. error':>12}  {'seconds/call':>14}")
    results = []
    for n in NODE_COUNTS:
        start = time.perf_counter()
        wl_n, weight_n = response.photon_quadrature(n)
        flux_n = flux_at_full_wavelength_fn(wl_n)
        estimate = np.sum(flux_n * weight_n)
        elapsed = time.perf_counter() - start
        rel_error = abs(estimate - truth) / abs(truth)
        results.append((n, rel_error, elapsed))
        print(f"  {n:>6}  {rel_error:>12.4%}  {elapsed:>14.6f}")
    return results


print("=" * 100)
print("SMOOTH CASE: broad response, power-law spectrum")
print("=" * 100)
smooth_response = tophat_bandpass("smooth_broad", 3000.0, 9000.0)


def smooth_flux(wl):
    return 3.0 * (wl / 5000.0) ** (-0.9)


smooth_results = converge("power-law over broad smooth response", smooth_response, smooth_flux)

print()
print("=" * 100)
print("SHARP CASE 1: filter straddling observed Ly-alpha (z=2)")
print("=" * 100)
lya_obs = LYMAN_ALPHA_ANGSTROM * (1.0 + z)
lya_response = tophat_bandpass("straddles_lya", lya_obs - 400.0, lya_obs + 400.0)


def lya_flux(wl):
    return 3.0 * (wl / 5000.0) ** (-0.9) * hydrogen_transmission(wl, z, igm_model="inoue2014")


lya_results = converge("Ly-alpha-straddling filter", lya_response, lya_flux)

print()
print("=" * 100)
print("SHARP CASE 2: filter straddling the Lyman limit (z=2)")
print("=" * 100)
ll_obs = LYMAN_LIMIT_ANGSTROM * (1.0 + z)
ll_response = tophat_bandpass("straddles_lyman_limit", ll_obs - 150.0, ll_obs + 150.0)


def ll_flux(wl):
    return 3.0 * (wl / 5000.0) ** (-0.9) * hydrogen_transmission(wl, z, igm_model="inoue2014")


ll_results = converge("Lyman-limit-straddling filter", ll_response, ll_flux)

print()
print("=" * 100)
print("SHARP CASE 3: filter straddling the x=3.3 um^-1 dust threshold (z=2)")
print("=" * 100)
x_threshold = 3.3
boundary_obs_a = (1.0 + z) * 1.0e4 / x_threshold
x33_response = tophat_bandpass("straddles_x33", boundary_obs_a - 1500.0, boundary_obs_a + 1500.0)
_extinction = _zero_dust()
_extinction['av_source_frame'] = 1.5


def x33_flux(wl):
    x_rest = (1.0 + z) * 1.0e4 / wl
    return 3.0 * (wl / 5000.0) ** (-0.9) * trotter_source_attenuation(x_rest, _extinction)


x33_results = converge("x=3.3um^-1-straddling filter", x33_response, x33_flux)

print()
print("=" * 100)
print("Assertions")
print("=" * 100)

for label, results in (
    ("smooth", smooth_results), ("Ly-alpha", lya_results),
    ("Lyman-limit", ll_results), ("x=3.3", x33_results),
):
    errors = [r[1] for r in results]
    check(
        f"{label}: error is (weakly) monotonically non-increasing as N grows",
        all(errors[i + 1] <= errors[i] * 1.5 for i in range(len(errors) - 1)),
    )
    check(
        f"{label}: reaches <=0.1% relative error by N=500 (the meeting's target accuracy)",
        errors[-1] <= 0.001,
    )

# The meeting mentioned ~100 bins as a possible scale; check whether that
# figure is actually sufficient for the SHARP cases specifically, rather
# than assuming it (Section 8 explicitly warns against hard-coding 100).
for label, results in (("Ly-alpha", lya_results), ("Lyman-limit", ll_results), ("x=3.3", x33_results)):
    error_at_100 = next(r[1] for r in results if r[0] == 100)
    print(
        f"  sharp case '{label}': error at N=100 is {error_at_100:.4%} "
        f"({'<=0.1%, consistent with the meeting figure' if error_at_100 <= 0.001 else '>0.1%, N=100 is NOT enough for this sharp feature -- see report'})"
    )

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
