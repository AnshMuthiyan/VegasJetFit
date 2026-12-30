"""Section 9 (Lamb & Reichart validation) of the 2026-09-25
filter-integration audit.

See test/reference/lamb_reichart_smoothing.py's module docstring for the
citation note (the task's named paper, astro-ph/0002035, does not actually
contain this prescription -- the companion paper astro-ph/0002034 does) and
for what a full figure reproduction would additionally require (their
specific Lyman-alpha-forest absorption model, not implemented here -- out
of scope per Rule 10).

This file verifies the Delta-nu=0.2*nu top-hat itself is implemented
correctly (frequency-space, not wavelength-space; genuine smoothing
behavior; width scales with nu as specified), then contrasts it with this
project's real photon-weighted filter integration on the same synthetic
spectrum, to make concrete Section 22.6's required comparison: "what
differs because modern realistic response curves replace their
20%-frequency top-hat."

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_lamb_reichart_tophat.py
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
    hydrogen_transmission,
)
from reference.lamb_reichart_smoothing import (  # noqa: E402
    tophat_smooth_frequency_space,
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


print("=" * 100)
print("1. Constant F_nu is unaffected by top-hat smoothing")
print("=" * 100)
freq = np.linspace(1e14, 1e16, 5000)
const_f_nu = np.full_like(freq, 3.7)
smoothed_const = tophat_smooth_frequency_space(freq, const_f_nu)
check(
    "smoothing a constant spectrum leaves it unchanged",
    np.allclose(smoothed_const, 3.7, rtol=1e-6),
)

print()
print("=" * 100)
print("2. The window is Delta-nu = 0.2*nu in FREQUENCY space, not "
      "Delta-lambda = 0.2*lambda in wavelength space")
print("=" * 100)
# A power-law in NU with a sharp break exactly at nu0: the top-hat centered
# at nu0 should average over [0.9*nu0, 1.1*nu0] in FREQUENCY.
nu0 = 5.0e14
freq_fine = np.linspace(1.0e14, 2.0e15, 200000)


def step_in_nu(nu):
    return np.where(nu < nu0, 1.0, 5.0)


smoothed_at_nu0 = tophat_smooth_frequency_space(
    freq_fine, step_in_nu(freq_fine), output_frequency_hz=np.array([nu0])
)[0]
# Exact expected value for a symmetric top-hat straddling a step exactly at
# its center: half the window is at value 1.0, half at 5.0 -> mean = 3.0.
check(
    f"top-hat centered exactly on a step in NU gives the frequency-space "
    f"midpoint average (expected~3.0, got={smoothed_at_nu0:.4f})",
    np.isclose(smoothed_at_nu0, 3.0, atol=0.05),
)


def _wrong_tophat_smooth_wavelength_space(frequency_hz, f_nu, output_frequency_hz,
                                           delta_lambda_fraction=0.2, n_window_samples=201):
    """The bug this section guards against: Delta-lambda=0.2*lambda applied
    as though it were the same as Delta-nu=0.2*nu. Deliberately a separate,
    standalone implementation (not a wrapper around the real function) so
    it exercises a genuinely different code path, not just a relabeled call."""
    freq_sorted = np.sort(frequency_hz)
    wl_sorted = C_ANGSTROM_PER_SECOND / freq_sorted  # descending
    f_nu_sorted = np.interp(freq_sorted, frequency_hz, f_nu)
    out = np.empty_like(np.asarray(output_frequency_hz, dtype=float))
    for i, nu0_ in enumerate(np.atleast_1d(output_frequency_hz)):
        lambda0_ = C_ANGSTROM_PER_SECOND / nu0_
        lo_wl = lambda0_ * (1.0 - 0.5 * delta_lambda_fraction)
        hi_wl = lambda0_ * (1.0 + 0.5 * delta_lambda_fraction)
        window_wl = np.linspace(lo_wl, hi_wl, n_window_samples)
        window_nu = C_ANGSTROM_PER_SECOND / window_wl
        values = np.interp(window_nu, freq_sorted, f_nu_sorted)
        out[i] = np.trapezoid(values[::-1], window_wl) / (hi_wl - lo_wl)
    return out


# A clean symmetric step turns out to be a poor discriminator (both
# conventions land near the same 50/50 split for a pure step, by near
# coincidence of this particular window shape) -- use a real, asymmetric,
# sharply-varying feature instead: a redshifted Ly-alpha cutoff, sampled
# with real production hydrogen_transmission.
z_check2 = 4.0
lya_hz = C_ANGSTROM_PER_SECOND / (LYMAN_ALPHA_ANGSTROM * (1.0 + z_check2))
freq_wide = np.linspace(0.3 * lya_hz, 3.0 * lya_hz, 300000)


def lya_cutoff_spectrum(nu):
    wl = C_ANGSTROM_PER_SECOND / nu
    return 2.0 * (nu / 1e15) ** (-1.0) * hydrogen_transmission(
        wl, z_check2, igm_model="inoue2014"
    )


correct_lya = tophat_smooth_frequency_space(
    freq_wide, lya_cutoff_spectrum(freq_wide), output_frequency_hz=np.array([lya_hz])
)[0]
wrong_lya = _wrong_tophat_smooth_wavelength_space(
    freq_wide, lya_cutoff_spectrum(freq_wide), np.array([lya_hz])
)[0]
print(
    "  note: at a 20% fractional width, nu<->lambda nonlinearity is a "
    "genuine but SECOND-ORDER effect, so the two conventions land close "
    "together for this feature -- this check's job is only to confirm "
    "they are not IDENTICAL (i.e. this implementation is not secretly a "
    "relabeled wavelength-space top-hat); section 4 below, contrasting "
    "against a real detector response curve rather than another top-hat, "
    "is where the practically important (1.6%) difference shows up."
)
check(
    f"a Delta-lambda=0.2*lambda ('wrong convention') top-hat gives a "
    f"detectably different (not bit-identical) answer than the correct "
    f"Delta-nu=0.2*nu top-hat on a real Ly-alpha-cutoff spectrum "
    f"(correct={correct_lya:.6f}, wrong-convention={wrong_lya:.6f})",
    not np.isclose(correct_lya, wrong_lya, rtol=1e-4),
)

print()
print("=" * 100)
print("3. Window width scales with nu (Delta-nu = 0.2*nu, not a fixed Hz width)")
print("=" * 100)
# For a pure power-law spectrum F_nu = nu^alpha, the top-hat-smoothed value
# depends only on the FRACTIONAL window width (0.2), not on nu itself --
# use this scale invariance as an independent check that the width truly
# scales with nu rather than being a fixed absolute Hz window (which would
# NOT be scale-invariant).
alpha = -0.7


def power_law_nu(nu):
    return nu ** alpha


targets = np.array([1e14, 1e15, 1e16])
smoothed_power_law = tophat_smooth_frequency_space(
    np.linspace(1e12, 1e18, 400000), power_law_nu(np.linspace(1e12, 1e18, 400000)),
    output_frequency_hz=targets,
)
ratio_to_unsmoothed = smoothed_power_law / power_law_nu(targets)
check(
    "the smoothed/unsmoothed ratio for a pure power law is the SAME at "
    "every decade of nu (scale invariance under a nu proportional to nu "
    "window) -- ratios: "
    + ", ".join(f"{r:.6f}" for r in ratio_to_unsmoothed),
    np.allclose(ratio_to_unsmoothed, ratio_to_unsmoothed[0], rtol=1e-3),
)

print()
print("=" * 100)
print("4. Contrast with this project's REAL photon-weighted filter "
      "integration on the same synthetic spectrum near observed Ly-alpha")
print("=" * 100)
z = 3.0
lya_obs_hz = C_ANGSTROM_PER_SECOND / (LYMAN_ALPHA_ANGSTROM * (1.0 + z))


def intrinsic_nu(nu):
    return 2.0 * (nu / 1e15) ** (-0.8)


def observed_nu(nu):
    wl = C_ANGSTROM_PER_SECOND / nu
    return intrinsic_nu(nu) * hydrogen_transmission(wl, z, igm_model="inoue2014")


freq_grid = np.linspace(0.3e15, 3.0e15, 400000)
lr_smoothed_at_lya = tophat_smooth_frequency_space(
    freq_grid, observed_nu(freq_grid), output_frequency_hz=np.array([lya_obs_hz])
)[0]

# A synthetic broad response straddling the same observed-Ly-alpha point,
# integrated with this project's REAL photon-weighted machinery.
lya_obs_wl = LYMAN_ALPHA_ANGSTROM * (1.0 + z)
wl = np.linspace(lya_obs_wl - 600.0, lya_obs_wl + 600.0, 6000)
xcoord = (wl - lya_obs_wl) / 600.0
response = np.clip(1.0 - xcoord ** 2, 0.0, None) ** 1.5 + 1e-6
bandpass = Bandpass("realistic_uvot_like", wl, response, source_file=None)
wl_nodes, weight_nodes = bandpass.photon_quadrature(None)
nu_nodes = C_ANGSTROM_PER_SECOND / wl_nodes
realistic_avg = np.sum(observed_nu(nu_nodes) * weight_nodes)

rel_diff = abs(lr_smoothed_at_lya - realistic_avg) / abs(realistic_avg)
print(f"  L&R Delta-nu=0.2*nu top-hat at observed Ly-alpha:      {lr_smoothed_at_lya:.6f}")
print(f"  this project's photon-weighted realistic-response avg: {realistic_avg:.6f}")
print(f"  relative difference: {rel_diff:.1%}")
print(
    "  (expected to differ -- an unweighted +/-10%-in-nu box and a real, "
    "differently-shaped, differently-centered detector response curve are "
    "not the same operation; this is the qualitative point Section 22.6 asks "
    "to document, not a bug)"
)
check(
    "the two smoothing conventions give measurably different results near "
    "a sharp absorption feature, as expected -- confirms this test can "
    "actually distinguish them rather than the two conventions coincidentally "
    "agreeing everywhere",
    rel_diff > 0.01,
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
