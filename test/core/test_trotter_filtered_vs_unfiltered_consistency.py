"""Section 10 (Trotter validation) of the 2026-09-25 filter-integration audit.

This audit does not have the Trotter thesis PDF in hand, so it cannot cite
exact equation/figure numbers for a pixel-level reproduction. Per the task's
own framing, prior work already established that this project's UNFILTERED
implementation (real Inoue et al. 2014 IGM opacity + real Trotter/Reichart
source-frame dust law, both used directly below, not reimplemented) closely
reproduces the Trotter figure; Section 10 asks specifically whether
FILTER-INTEGRATED spectra relate to that unfiltered baseline the way they
should:

  * in SMOOTH spectral regions, filter integration should barely move the
    result away from the unfiltered/monochromatic evaluation (the physics
    hasn't changed, only how it's sampled);
  * across the Ly-alpha forest and the Lyman limit, filter integration
    should measurably differ from a single monochromatic evaluation --
    this is the expected, physically-correct smoothing of sharp structure
    by a finite bandpass, not a regression.

Run standalone:
    PYTHONPATH="$STUBS:$REPO" python3 test_trotter_filtered_vs_unfiltered_consistency.py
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


def _dust(av):
    return {
        'av_source_frame': av, 'c2': 1.0, 'c4': 0.5,
        'delta_c2_c1': 0.0, 'delta_c1': 0.0, 'delta_c2_rv': 0.0,
        'delta_rv': 0.0, 'delta_c2_bh': 0.0, 'delta_bh': 0.0,
        'delta_x0': 0.0, 'delta_gamma': 0.0,
    }


def tophat_bandpass(name, lo_a, hi_a, n=4000):
    wl = np.linspace(lo_a, hi_a, n)
    x = (wl - 0.5 * (lo_a + hi_a)) / (0.5 * (hi_a - lo_a))
    area = np.clip(1.0 - x ** 2, 0.0, None) ** 1.5 + 1.0e-6
    return Bandpass(name, wl, area, source_file=None)


z = 3.0
extinction = _dust(0.4)  # modest dust, as Trotter's fitted events typically show


def full_transmission(wl_obs):
    x_rest = (1.0 + z) * 1.0e4 / wl_obs
    return trotter_source_attenuation(x_rest, extinction) * hydrogen_transmission(
        wl_obs, z, igm_model="inoue2014"
    )


def intrinsic(wl):
    return 5.0 * (wl / 5000.0) ** (-1.0)


def monochromatic(wl_center):
    wl_center = np.atleast_1d(wl_center)
    return intrinsic(wl_center) * full_transmission(wl_center)


def filter_integrated(band):
    wl_nodes, weight_nodes = band.photon_quadrature(None)
    return np.sum(intrinsic(wl_nodes) * full_transmission(wl_nodes) * weight_nodes)


print("=" * 100)
print("1. SMOOTH region (redward of Ly-alpha, no absorption structure, mild "
      "dust slope only): filter-integrated ~ monochromatic")
print("=" * 100)
lya_obs = LYMAN_ALPHA_ANGSTROM * (1.0 + z)
smooth_band = tophat_bandpass("smooth_red", lya_obs + 3000.0, lya_obs + 3600.0)
smooth_mono = monochromatic(smooth_band.pivot_wavelength_angstrom)[0]
smooth_integrated = filter_integrated(smooth_band)
smooth_rel_diff = abs(smooth_integrated - smooth_mono) / abs(smooth_mono)
print(f"  monochromatic: {smooth_mono:.6f}   filter-integrated: {smooth_integrated:.6f}   "
      f"rel. diff: {smooth_rel_diff:.3%}")
check(
    "in a smooth region, filter integration agrees with the monochromatic "
    "evaluation to within 1% (no regression from the established unfiltered "
    "reproduction)",
    smooth_rel_diff < 0.01,
)

print()
print("=" * 100)
print("2. Ly-alpha forest: filter-integrated measurably differs from "
      "monochromatic (expected smoothing of real forest structure)")
print("=" * 100)
lya_band = tophat_bandpass("straddles_lya", lya_obs - 500.0, lya_obs + 500.0)
lya_mono = monochromatic(lya_band.pivot_wavelength_angstrom)[0]
lya_integrated = filter_integrated(lya_band)
lya_rel_diff = abs(lya_integrated - lya_mono) / abs(lya_mono)
print(f"  monochromatic: {lya_mono:.6f}   filter-integrated: {lya_integrated:.6f}   "
      f"rel. diff: {lya_rel_diff:.3%}")
check(
    "across the Ly-alpha forest, filter integration measurably differs "
    "from the monochromatic evaluation (>2%) -- the expected physical "
    "smoothing, not unexpected noise",
    lya_rel_diff > 0.02,
)
check(
    "filter integration gives MORE flux than the monochromatic pivot-point "
    "evaluation here (physically sensible: the pivot sits inside the "
    "forest where transmission is heavily suppressed, while part of the "
    "band's blue tail sees comparatively higher transmission closer to "
    "the forest's blue edge, at less negative optical depth)",
    lya_integrated > lya_mono,
)

print()
print("=" * 100)
print("3. Lyman limit: filter-integrated measurably differs from monochromatic")
print("=" * 100)
ll_obs = LYMAN_LIMIT_ANGSTROM * (1.0 + z)
ll_band = tophat_bandpass("straddles_lyman_limit", ll_obs - 200.0, ll_obs + 200.0)
ll_mono = monochromatic(ll_band.pivot_wavelength_angstrom)[0]
ll_integrated = filter_integrated(ll_band)
ll_rel_diff = abs(ll_integrated - ll_mono) / abs(ll_mono)
print(f"  monochromatic: {ll_mono:.6f}   filter-integrated: {ll_integrated:.6f}   "
      f"rel. diff: {ll_rel_diff:.3%}")
check(
    "across the Lyman limit, filter integration measurably differs from "
    "the monochromatic evaluation (>2%)",
    ll_rel_diff > 0.02,
)

print()
print("=" * 100)
print("4. Redshift dependence: the SAME fixed observed-frame band relates to "
      "the unfiltered baseline differently at different z (the forest/limit "
      "move through the band as z changes) -- consistent with the "
      "redshift-dependent selective-integration criterion elsewhere in "
      "this audit, not an independent coincidence")
print("=" * 100)
fixed_band = tophat_bandpass("fixed_observed_band", 4500.0, 5500.0)
diffs_by_z = []
for z_test in (0.2, 1.0, 2.5, 4.0):
    def _mono(wl, zt=z_test, ext=extinction):
        x_rest = (1.0 + zt) * 1.0e4 / wl
        return intrinsic(wl) * trotter_source_attenuation(x_rest, ext) * hydrogen_transmission(
            wl, zt, igm_model="inoue2014"
        )

    wl_nodes, weight_nodes = fixed_band.photon_quadrature(None)
    integ = np.sum(_mono(wl_nodes) * weight_nodes)
    mono = _mono(np.atleast_1d(fixed_band.pivot_wavelength_angstrom))[0]
    diffs_by_z.append(abs(integ - mono) / abs(mono))
    print(f"  z={z_test}: rel. diff (filter-integrated vs monochromatic) = {diffs_by_z[-1]:.3%}")
check(
    "the filtered-vs-unfiltered discrepancy for this fixed band is NOT "
    "the same at every redshift (varies by more than a factor of 2 across "
    "the tested range) -- confirms the interaction between band integration "
    "and absorption structure genuinely depends on z, as it must physically",
    max(diffs_by_z) > 2.0 * min(diffs_by_z),
)

print()
print(f"{'='*100}\n{PASS} passed, {FAIL} failed\n{'='*100}")
if FAIL:
    sys.exit(1)
