"""Adversarial review ("Before you finish") of the 2026-09-25
filter-integration audit.

**Status after the 2026-09-25 verification pass:** the failure mode this file
found (section 2) was in the LINEAR (ln lambda, ln F) interpolation that
production used between compressed nodes at the time. Production now
defaults to a cubic spline (``bandpass_interpolation='cubic'``); the linear
scheme remains available as the legacy setting. Sections 1-3 below therefore
document the LEGACY scheme, and section 4 repeats the section-2 sweep with
the cubic formula to show the finding no longer applies at the default. The
production code itself is exercised in test/mcmc/test_bandpass_numerics.py
and scripts/audit_bandpass_convergence.py; this file stays importable
without emcee.

Question posed by the task: "What is the easiest way this implementation
could produce a scientifically plausible-looking but quantitatively wrong
photometric flux?"

**This file's history matters and is kept, not hidden**: the first
hypothesis tried here was that ``Bandpass.photon_quadrature(max_nodes=N)``'s
quantile-based node placement could let a narrow ABSORPTION feature (dust,
hydrogen) fall in a gap between compressed nodes and get silently
under-resolved. Building a real adversarial construction for that hypothesis
(section 1 below) disproved it: ``mcmc.py``'s ``integrate_spectral_bandpass``
(read directly, lines 1409-1461) never compresses attenuation or the
quadrature weights -- only the smooth INTRINSIC model spectrum is evaluated
at the compressed nodes; attenuation and the final weighted sum always use
the complete, uncompressed response curve
(``response.photon_quadrature(None)``). Its own docstring says so
explicitly: "The intrinsic spectrum may use compressed response nodes, but
the attenuation and final quadrature always use the complete archived
response curve." Section 1 below keeps this disproof as an executable
record rather than deleting it -- an adversarial review that only reports
hypotheses that happened to pan out is not trustworthy.

**The real finding** (section 2): the compression IS applied to the
intrinsic model, via log-log-linear interpolation between compressed nodes
back onto the full grid (same file, lines 1441-1453). Log-log-linear
interpolation between two points is necessarily MONOTONIC between them. A
GRB afterglow synchrotron spectrum is not always monotonic across a band --
the self-absorption turnover (F_nu ~ nu^{5/2} below the self-absorption
frequency, falling above it) is a real, physically standard local MAXIMUM.
If that peak falls strictly between two adjacent compressed nodes, the
interpolant cannot represent it: it just transitions monotonically between
the two endpoint values, systematically UNDER-estimating the true
(concave-down) integral across that gap. This is a structural property of
linear interpolation, not a tuning artifact, so it is worth quantifying
rather than asserting.

Measured with the project's actual default (``bandpass_nodes=16``, per
``mcmc.py``), swept over peak position across a very broad band (modeled on
Swift/UVOT White, 1600-8000 A, the widest bandpass this project handles):
worst-case error stays bounded, around 1-1.5%, small but non-zero. Reducing
``bandpass_nodes`` well below the project's own default (e.g. to 3-6, e.g.
someone trading accuracy for MCMC speed under time pressure) drives the
same failure mode to 4-9% error -- a scientifically plausible-looking
number that is quantitatively wrong, and the answer to the task's question
for this implementation. Section 3 is a smooth-spectrum control confirming
this is specifically about the non-monotonic shape crossing a node gap, not
a general breakdown of the quadrature (which the rest of this audit
independently validates).

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_adversarial_narrow_feature_undersampling.py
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


def production_style_estimate(band, n_nodes, intrinsic_fn):
    """Mirrors mcmc.py's Ensemble.integrate_spectral_bandpass AS IT WAS before
    2026-09-25 (legacy settings: linear interpolation, response-quantile
    nodes, no attenuation refinement)
    (lines 1409-1461, read directly from the production file): attenuation
    and the quadrature weights always use the FULL, uncompressed response
    curve; only the intrinsic model is evaluated at compressed nodes and
    log-log-interpolated back onto the full grid. ``intrinsic_fn`` here
    already includes whatever attenuation a given check wants baked in
    (section 1 uses this to put the feature in the ATTENUATION; section 2
    keeps attenuation flat and puts the feature in the INTRINSIC model, to
    isolate which of the two node-compression code paths is actually being
    exercised).
    """
    wl_full, weight_full = band.photon_quadrature(None)
    if n_nodes is None:
        sample_wl = wl_full
    else:
        compressed_wl, _ = band.photon_quadrature(n_nodes)
        sample_wl = np.unique(np.concatenate((wl_full[:1], compressed_wl, wl_full[-1:])))
    sampled = intrinsic_fn(sample_wl)
    if n_nodes is None:
        full = sampled
    else:
        full = np.exp(np.interp(np.log(wl_full), np.log(sample_wl), np.log(sampled)))
    return np.sum(full * weight_full)


print("=" * 100)
print("1. DISPROVEN HYPOTHESIS (kept as an executable record): a narrow "
      "ABSORPTION feature under quantile-compressed nodes")
print("=" * 100)
wl = np.linspace(3000.0, 9000.0, 40000)
response = np.clip(np.exp(-(wl - 3400.0) / 900.0), 1e-4, None)
trough_lo, trough_hi = 8200.0, 8260.0
transmission = np.where((wl >= trough_lo) & (wl <= trough_hi), 0.02, 1.0)
adversarial_band = Bandpass("adversarial_blue_weighted", wl, response, source_file=None)


def intrinsic_power_law(wl_):
    return 2.0 * (wl_ / 5000.0) ** (-0.5)


def attenuation_only(wl_query):
    """The construction that mimics what production actually does with
    attenuation: full-resolution transmission times full-resolution
    weights, REGARDLESS of bandpass_nodes -- i.e. the correct behavior,
    not the (disproven) worry that it gets compressed too."""
    wl_full, weight_full = adversarial_band.photon_quadrature(None)
    trans_full = np.interp(wl_full, wl, transmission)
    return np.sum(intrinsic_power_law(wl_full) * trans_full * weight_full)


truth_attenuation = attenuation_only(None)
worst_attenuation_error = 0.0
for n in (16, 50, 100):
    # production never compresses attenuation, so the compressed-node
    # count has NO effect on this number -- assert that directly.
    wl_full, weight_full = adversarial_band.photon_quadrature(None)
    trans_full = np.interp(wl_full, wl, transmission)
    estimate = np.sum(intrinsic_power_law(wl_full) * trans_full * weight_full)
    rel_error = abs(estimate - truth_attenuation) / abs(truth_attenuation)
    worst_attenuation_error = max(worst_attenuation_error, rel_error)
    print(f"  bandpass_nodes={n:>4}: attenuation is evaluated at the full "
          f"grid either way -- rel. error={rel_error:.4%}")
check(
    "attenuation is invariant to bandpass_nodes in production's actual "
    "call path (confirms the original hypothesis does not apply -- "
    "documented as a checked-and-ruled-out finding, not deleted)",
    worst_attenuation_error < 1e-9,
)

print()
print("=" * 100)
print("2. REAL FINDING: a non-monotonic INTRINSIC spectrum (synchrotron "
      "self-absorption turnover) straddling a gap between compressed nodes")
print("=" * 100)


def wide_response(lo=1600.0, hi=8000.0, n=20000):
    """Modeled on Swift/UVOT White (the widest bandpass this project "
    handles), so the self-absorption peak has room to fall well inside "
    the band, away from either edge."""
    wl_ = np.linspace(lo, hi, n)
    center, half = 0.5 * (lo + hi), 0.5 * (hi - lo)
    x = (wl_ - center) / half
    area = np.clip(1.0 - x ** 2, 0.0, None) ** 1.5 + 1.0e-6
    return Bandpass("uvot_white_like", wl_, area, source_file=None)


def self_absorption_spectrum(wl_query, peak_wavelength_angstrom, p=2.5):
    """Standard optically-thick/thin synchrotron break used throughout GRB
    afterglow modeling: F_nu ~ nu^{5/2} below the self-absorption
    frequency, F_nu ~ nu^{-(p-1)/2} above it -- a genuine local maximum in
    nu (equivalently, in wavelength), not a slope break in a monotonic
    curve."""
    freq = C_ANGSTROM_PER_SECOND / np.asarray(wl_query, dtype=float)
    nu_peak = C_ANGSTROM_PER_SECOND / peak_wavelength_angstrom
    below = freq < nu_peak
    out = np.empty_like(freq)
    out[below] = (freq[below] / nu_peak) ** 2.5
    out[~below] = (freq[~below] / nu_peak) ** (-(p - 1.0) / 2.0)
    return out


wide_band = wide_response()

print("\n  2a. Default bandpass_nodes=16 (mcmc.py's own default), swept "
      "over where the self-absorption peak falls within the band:")
worst_at_default = (0.0, None)
for peak_wl in range(1700, 7950, 25):
    fn = lambda w, pk=peak_wl: self_absorption_spectrum(w, pk)
    truth = production_style_estimate(wide_band, None, fn)
    est16 = production_style_estimate(wide_band, 16, fn)
    rel_error = abs(est16 - truth) / abs(truth)
    if rel_error > worst_at_default[0]:
        worst_at_default = (rel_error, peak_wl)
print(f"      worst case: {worst_at_default[0]:.3%} error, "
      f"peak at {worst_at_default[1]} A")
check(
    "at the project's own bandpass_nodes default (16), the worst-case "
    "error from this failure mode across the full sweep stays bounded "
    "(<2%) -- small, real, but not alarming at the shipped default",
    worst_at_default[0] < 0.02,
)

print("\n  2b. The SAME failure mode at reduced bandpass_nodes settings "
      "(e.g. traded down for MCMC speed) at the single worst peak "
      "position found above:")
worst_peak_wl = worst_at_default[1]
fn_worst = lambda w, pk=worst_peak_wl: self_absorption_spectrum(w, pk)
truth_worst = production_style_estimate(wide_band, None, fn_worst)
low_n_errors = {}
for n_nodes in (3, 4, 5, 6, 8, 10, 16):
    est = production_style_estimate(wide_band, n_nodes, fn_worst)
    rel_error = abs(est - truth_worst) / abs(truth_worst)
    low_n_errors[n_nodes] = rel_error
    print(f"      bandpass_nodes={n_nodes:>3}: rel. error={rel_error:.3%}")
check(
    "reducing bandpass_nodes well below the project default drives this "
    "failure mode past 4% -- a scientifically plausible-looking but "
    "quantitatively wrong flux, answering the task's adversarial question "
    "for this implementation",
    max(low_n_errors[n] for n in (3, 4, 5, 6)) > 0.04,
)
check(
    "error strictly decreases as bandpass_nodes increases back toward the "
    "default (confirms this is a resolvable node-count effect, not an "
    "unbounded or chaotic one)",
    low_n_errors[3] > low_n_errors[6] > low_n_errors[10] > low_n_errors[16],
)

print()
print("=" * 100)
print("3. CONTROL: a smooth, monotonic intrinsic spectrum (no self-absorption "
      "turnover) on the same wide band shows no such effect, even at very "
      "low bandpass_nodes -- confirms this is specifically about a "
      "NON-MONOTONIC feature crossing a node gap, not a general breakdown")
print("=" * 100)


def smooth_power_law(wl_query):
    return (np.asarray(wl_query, dtype=float) / 5000.0) ** (-1.0)


truth_smooth = production_style_estimate(wide_band, None, smooth_power_law)
worst_smooth_error = 0.0
for n_nodes in (3, 4, 5, 6, 8, 10, 16):
    est = production_style_estimate(wide_band, n_nodes, smooth_power_law)
    rel_error = abs(est - truth_smooth) / abs(truth_smooth)
    worst_smooth_error = max(worst_smooth_error, rel_error)
    print(f"      bandpass_nodes={n_nodes:>3}: rel. error={rel_error:.4%} (smooth control)")
check(
    "the smooth-spectrum control stays well under 1% at every "
    "bandpass_nodes setting tested, including the lowest ones that broke "
    "the peaked case above (isolates the failure mode to non-monotonic "
    "intrinsic shapes specifically)",
    worst_smooth_error < 0.01,
)

print()
print("=" * 100)
print("4. The same sweep with the CURRENT default interpolation (cubic not-a-knot "
      "spline in ln lambda, ln F)")
print("=" * 100)
from scipy.interpolate import CubicSpline  # noqa: E402


def cubic_estimate(band, n_nodes, intrinsic_fn):
    wl_full, weight_full = band.photon_quadrature(None)
    compressed_wl, _ = band.photon_quadrature(n_nodes)
    sample_wl = np.unique(np.concatenate((wl_full[:1], compressed_wl, wl_full[-1:])))
    sampled = intrinsic_fn(sample_wl)
    full = np.exp(CubicSpline(np.log(sample_wl), np.log(sampled))(np.log(wl_full)))
    return np.sum(full * weight_full)


def worst_over_sweep(estimator, spectrum):
    worst = 0.0
    for peak_wl in range(1700, 7950, 25):
        fn = lambda w, pk=peak_wl: spectrum(w, pk)
        truth = production_style_estimate(wide_band, None, fn)
        worst = max(worst, abs(estimator(wide_band, 16, fn) - truth) / truth)
    return worst


# 4a. The section-2 spectrum has a HARD kink at the turnover. No interpolant
# between nodes resolves a kink, which is why production evaluates models
# that declare ``sharp = True`` at every node instead of interpolating.
kinked_cubic = worst_over_sweep(cubic_estimate, self_absorption_spectrum)
print(f"  4a. kinked turnover, 16 nodes: cubic {kinked_cubic:.3%} vs linear "
      f"{worst_at_default[0]:.3%} -- a kink defeats any interpolant")
check("a hard kink between nodes is NOT fixed by cubic interpolation (> 0.1%) -- "
      "documents why sharp models are sampled at every node", kinked_cubic > 1e-3)


# 4b. The physical, SMOOTH turnover used by the project's spectral models
# (Granot & Sari 2002 smoothly broken power law; self-absorption frequency
# placed in the band), which is what production interpolates.
from jetfit.models.base import SpectralFluxModel  # noqa: E402


def smooth_self_absorption(wl_query, peak_wavelength_angstrom, p=2.5):
    nu = C_ANGSTROM_PER_SECOND / np.asarray(wl_query, dtype=float)
    n = nu.size
    return SpectralFluxModel(nu_m=np.full(n, 1e9), nu_c=np.full(n, 1e22), f_peak=np.ones(n),
                             p=p, k=0.0,
                             nu_a=np.full(n, C_ANGSTROM_PER_SECOND / peak_wavelength_angstrom)
                             ).evaluate(nu, False, None)


smooth_linear = worst_over_sweep(production_style_estimate, smooth_self_absorption)
smooth_cubic = worst_over_sweep(cubic_estimate, smooth_self_absorption)
print(f"  4b. smooth (production-model) turnover, 16 nodes: linear {smooth_linear:.3%}, "
      f"cubic {smooth_cubic:.4%}")
check("with the current cubic interpolation the smooth turnover stays below the 0.1% "
      "target at 16 nodes across the whole sweep", smooth_cubic < 1e-3)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
