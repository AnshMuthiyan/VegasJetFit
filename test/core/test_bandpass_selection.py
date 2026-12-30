"""Block tests for requires_bandpass_integration (2026-09-22 filter sync;
2026-10 team decision: integrate wherever the actual response crosses x = 3.3,
faint tails included, no fractional threshold).

Imports the REAL jetfit.core.bandpass module (via an import-only astropy
stub -- see astropy_stub/README in the stub files themselves) and constructs
Bandpass objects directly through the dataclass constructor, bypassing the
astropy-dependent from_ogip_arf/from_svo_votable loaders entirely. Those two
loaders remain untested here and need the real environment (see the
companion test/mcmc test file for the mcmc.py wiring, which also needs the
real environment because mcmc.py imports emcee).

Run:
    STUBS=.../astropy_stub REPO=<path-to-repo>
    PYTHONPATH="$STUBS:$REPO" python3 test_bandpass_selection.py
"""
import sys
import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)

from jetfit.core.bandpass import (  # noqa: E402
    Bandpass,
    X_INTEGRATION_THRESHOLD_INV_MICRON,
    requires_bandpass_integration,
)

ANGSTROM_PER_MICRON = 1.0e4
PASS = FAIL = 0


def check(label, condition):
    global PASS, FAIL
    status = "PASS" if condition else "FAIL"
    if condition:
        PASS += 1
    else:
        FAIL += 1
    print(f"[{status}] {label}")


def tophat_bandpass(name, lo_a, hi_a, n=2000):
    """A synthetic, smooth (not literal top-hat -- avoids a zero-weight
    edge tripping the class's own validation) bell-shaped response over
    [lo_a, hi_a] Angstrom, built the same way the hydrogen-absorption audit's
    synthetic filters were, so it exercises photon_quadrature exactly like a
    real archived curve would."""
    wl = np.linspace(lo_a, hi_a, n)
    x = (wl - 0.5 * (lo_a + hi_a)) / (0.5 * (hi_a - lo_a))
    area = np.clip(1.0 - x**2, 0.0, None) ** 1.5 + 1.0e-6
    return Bandpass(name, wl, area, source_file=None)


print("=" * 100)
print("1. Basic redward / blueward / straddling cases at a fixed redshift")
print("=" * 100)
z = 2.0
# Rest-frame x = 3.3 um^-1 <=> lambda_rest = 1/3.3 um = 3030.3 A
# <=> lambda_obs = (1+z)*3030.3 = 9090.9 A at z=2.
boundary_obs_a = (1.0 + z) * ANGSTROM_PER_MICRON / X_INTEGRATION_THRESHOLD_INV_MICRON
print(f"z={z}  observed-frame x=3.3um^-1 boundary = {boundary_obs_a:.1f} A")

redward = tophat_bandpass("redward", boundary_obs_a + 3000, boundary_obs_a + 6000)
blueward = tophat_bandpass("blueward", boundary_obs_a - 6000, boundary_obs_a - 3000)
straddling = tophat_bandpass("straddling", boundary_obs_a - 2000, boundary_obs_a + 2000)

check(
    "filter entirely redward of the boundary -> integration NOT required",
    requires_bandpass_integration(redward, z) is False,
)
check(
    "filter entirely blueward of the boundary -> integration required",
    requires_bandpass_integration(blueward, z) is True,
)
check(
    "filter straddling the boundary -> integration required",
    requires_bandpass_integration(straddling, z) is True,
)

print()
print("=" * 100)
print("2. Redshift dependence: the SAME filter flips as z changes")
print("=" * 100)
# A fixed observed-frame filter, e.g. UVOT-V-like at ~5000-6000 A.
fixed_filter = tophat_bandpass("fixed", 5000.0, 6000.0)
low_z_result = requires_bandpass_integration(fixed_filter, redshift=0.1)
high_z_result = requires_bandpass_integration(fixed_filter, redshift=6.0)
print(f"  z=0.1 -> requires_integration={low_z_result}")
print(f"  z=6.0 -> requires_integration={high_z_result}")
check(
    "same observed filter: low z does not need integration, high z does",
    (low_z_result is False) and (high_z_result is True),
)

print()
print("=" * 100)
print("3. Consistency with the dust module's own (1+z)*wave_numbers convention")
print("=" * 100)
blue_edge, _ = straddling.support_angstrom()
wave_numbers = ANGSTROM_PER_MICRON / np.array([blue_edge])  # mcmc.py's 1.0e4/wavelength
x_rest_via_mcmc_formula = (1.0 + z) * wave_numbers
any_crossing_mcmc_formula = bool(np.any(x_rest_via_mcmc_formula >= X_INTEGRATION_THRESHOLD_INV_MICRON))
check(
    "requires_bandpass_integration agrees with mcmc.py's own (1+z)*wave_numbers formula",
    requires_bandpass_integration(straddling, z) == any_crossing_mcmc_formula,
)

print()
print("=" * 100)
print("4. Not conflated with Ly-alpha / Lyman limit (Section 4's explicit warning)")
print("=" * 100)
# Pick a redshift where the x=3.3 boundary and the observed Ly-alpha/Lyman
# limit land at very different wavelengths, and confirm the function only
# reasons about the x=3.3 boundary.
LYA_A, LL_A = 1215.67, 911.8
z2 = 6.0
x33_obs_a = (1.0 + z2) * ANGSTROM_PER_MICRON / X_INTEGRATION_THRESHOLD_INV_MICRON
lya_obs_a = (1.0 + z2) * LYA_A
ll_obs_a = (1.0 + z2) * LL_A
print(f"  z={z2}: x=3.3um^-1 boundary at {x33_obs_a:.1f} A obs; "
      f"Ly-alpha at {lya_obs_a:.1f} A obs; Lyman limit at {ll_obs_a:.1f} A obs "
      f"-- three distinct locations")
between_lya_and_x33 = tophat_bandpass(
    "between", min(lya_obs_a, x33_obs_a) + 50, max(lya_obs_a, x33_obs_a) - 50
)
# This filter sits strictly between Ly-alpha and the x=3.3 boundary. Ground
# truth is recomputed directly from the x_rest formula (same as test 3),
# not from the filter's relationship to Ly-alpha -- if the function were
# secretly keying off Ly-alpha instead of x=3.3, this would catch it.
wl_between = np.array([between_lya_and_x33.support_angstrom()[0]])
x_rest_between = (1.0 + z2) * ANGSTROM_PER_MICRON / wl_between
expected = bool(np.any(x_rest_between >= X_INTEGRATION_THRESHOLD_INV_MICRON))
result = requires_bandpass_integration(between_lya_and_x33, z2)
print(f"  filter span [{min(lya_obs_a, x33_obs_a)+50:.1f}, {max(lya_obs_a, x33_obs_a)-50:.1f}] A "
      f"-> expected={expected}, got={result}")
check(
    "classification tracks x=3.3 boundary only, not the Ly-alpha location",
    result == expected,
)

print()
print("=" * 100)
print("5. Tails: a crossing ONLY through a faint tail still requires integration (2026-10 team")
print("   decision: no fractional-response threshold, tails are not clipped)")
print("=" * 100)
z3 = 2.0
b_a = (1.0 + z3) * ANGSTROM_PER_MICRON / X_INTEGRATION_THRESHOLD_INV_MICRON
wl = np.linspace(b_a - 300.0, b_a + 3000.0, 3301)
# Main band entirely redward of the boundary; blueward of it only a tail at
# 1e-6 of the peak (cf. the UVOT b/v blue wings at ~1e-5 of peak).
area = np.where(wl < b_a + 200.0, 1.0e-6, np.exp(-0.5 * ((wl - (b_a + 1600.0)) / 500.0) ** 2) + 1.0e-6)
tail_only = Bandpass("tail_only", wl, area, source_file=None)
w_nodes, w = tail_only.quadrature(None)
tail_fraction = float(w[w_nodes < b_a].sum())
print(f"  photon-weight fraction beyond the boundary: {tail_fraction:.2e}")
check("a filter that crosses only through a faint tail requires integration",
      requires_bandpass_integration(tail_only, z3) is True)
clipped = Bandpass("tail_clipped", wl[wl >= b_a + 1.0], area[wl >= b_a + 1.0], source_file=None)
check("the same filter with its tail removed does not (so the tail is what decides)",
      requires_bandpass_integration(clipped, z3) is False)
try:
    requires_bandpass_integration(tail_only, z3, min_crossing_weight_fraction=0.05)
    knob = True
except TypeError:
    knob = False
check("no fractional-response threshold parameter exists", knob is False)

print()
print("=" * 100)
print("5b. Crossing is judged on the cell actually integrated, not its centre")
print("=" * 100)
# ARF-like bins of 10 A whose bluest nonzero bin straddles the boundary: the
# bin centre is redward but the bin's blue half lies beyond x = 3.3.
centres = np.arange(b_a + 2.0, b_a + 2.0 + 10.0 * 200, 10.0)
binned = Bandpass("binned", centres, np.ones_like(centres), source_file=None, tabulation="bins")
print(f"  bluest bin [{centres[0]-5:.1f}, {centres[0]+5:.1f}] A; boundary {b_a:.1f} A")
check("a bin whose blue edge lies beyond the boundary counts as crossing",
      requires_bandpass_integration(binned, z3) is True)

print()
print("=" * 100)
print("6. Entirely-below-threshold and entirely-above-threshold sanity (no crossing at all)")
print("=" * 100)
z4 = 1.0
b4 = (1.0 + z4) * ANGSTROM_PER_MICRON / X_INTEGRATION_THRESHOLD_INV_MICRON
far_redward = tophat_bandpass("far_redward", b4 + 5000, b4 + 9000)
far_blueward = tophat_bandpass("far_blueward", max(b4 - 9000, 1.0), b4 - 5000)
check("far redward filter never needs integration", requires_bandpass_integration(far_redward, z4) is False)
check("far blueward filter always needs integration", requires_bandpass_integration(far_blueward, z4) is True)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
