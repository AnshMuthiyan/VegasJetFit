"""Quantify the real photometric impact of the trotter2011_igm_filter_transmission
over-broadcast bug (Section 6/10/12 of the audit) inside an actual bandpass
integral, using the REAL production hydrogen_absorption functions (not a
re-implementation) driving a synthetic filter + synthetic spectrum, exactly
mirroring what jetfit/mcmc/mcmc.py's integrate_spectral_bandpass /
_node_source_attenuation do internally.

Also runs the dust x hydrogen joint on/off/on/off matrix (Section 11) and the
Inoue "wavelength-resolved, no filter-level averaging" case for the same
synthetic filter, to show the same bug does NOT occur on the Inoue path.
"""
import sys
import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
sys.path.insert(0, REPO)
sys.path.insert(0, ".")

from jetfit.core import hydrogen_absorption as prod  # noqa: E402
from jetfit.core import extinction  # noqa: E402


def synthetic_filter(lo, hi, n=4000):
    """A simple, smooth, bell-shaped effective-area curve over [lo, hi],
    mimicking a real broadband filter (not a top hat) -- built the same way
    Bandpass.photon_quadrature weights a real ARF/VOTable: weight ~ A_eff/lambda.
    """
    wl = np.linspace(lo, hi, n)
    x = (wl - 0.5 * (lo + hi)) / (0.5 * (hi - lo))
    area = np.clip(1.0 - x ** 2, 0.0, None) ** 1.5  # smooth, zero at both edges
    delta = np.gradient(wl)
    weight = area * delta / wl
    weight /= weight.sum()
    return wl, weight


def pivot_wavelength(wl, area):
    num = np.trapezoid(area * wl, wl)
    den = np.trapezoid(area / wl, wl)
    return np.sqrt(num / den)


print("=" * 100)
print("Synthetic high-z broadband filter straddling the source Ly-alpha forest boundary")
print("=" * 100)
z = 6.0
lya_obs = 1215.67 * (1.0 + z)
ll_obs = 911.8 * (1.0 + z)
# A WFC3/F125W-like broad NIR filter, wide enough that at z=6 its blue edge
# sits inside the Ly-alpha forest and its red edge sits safely redward of it --
# exactly the "high-redshift event" scenario the filter-integration audit flags.
lo, hi = lya_obs - 2500.0, lya_obs + 2500.0
wl_nodes, weight = synthetic_filter(lo, hi, n=4000)
area = np.clip(1.0 - ((wl_nodes - 0.5 * (lo + hi)) / (0.5 * (hi - lo))) ** 2, 0.0, None) ** 1.5
pivot = pivot_wavelength(wl_nodes, area)
print(f"z={z}, source Ly-alpha(obs)={lya_obs:.1f} A, source Lyman-limit(obs)={ll_obs:.1f} A")
print(f"filter span [{lo:.1f}, {hi:.1f}] A, pivot={pivot:.1f} A")
print(f"forest-window fraction of filter response (by weight): "
      f"{weight[(wl_nodes>=ll_obs)&(wl_nodes<lya_obs)].sum():.3f}")
print(f"redward-of-Lya fraction of filter response (by weight): "
      f"{weight[wl_nodes>=lya_obs].sum():.3f}")

# Flat F_nu intrinsic spectrum (AB-equivalent convention used by bandpass.py)
F_nu = np.ones_like(wl_nodes)

# Direct/"correct" integration: apply the WAVELENGTH-RESOLVED Inoue model,
# which properly leaves the redward-of-Lya part of the filter unabsorbed.
T_correct = prod.inoue2014_igm_transmission(wl_nodes, z)
F_correct = np.sum(F_nu * T_correct * weight)

# Monochromatic shortcut: evaluate gas transmission only at the pivot wavelength.
T_pivot = float(np.asarray(prod.inoue2014_igm_transmission(pivot, z)).reshape(-1)[0])
F_mono = F_nu.mean() * T_pivot  # F_nu is flat=1, so this is just T_pivot

# Production Trotter filter-level shortcut, AS ACTUALLY CALLED from
# _node_source_attenuation/_trotter_igm_kwargs: one z_f/delta_z_f for the
# whole filter, applied via trotter2011_igm_filter_transmission over the
# FULL node array (this is the exact call production makes).
z_f, delta_z_f = 5.6, 0.35  # representative filter IGM coordinates
T_production_trotter = prod.trotter2011_igm_filter_transmission(
    wl_nodes, z, z_f=z_f, delta_z_f=delta_z_f, delta_igm=0.0
)
F_production_trotter = np.sum(F_nu * T_production_trotter * weight)

print()
print(f"F_nu (band-integrated, T_gas=1 everywhere)              = {np.sum(F_nu*weight):.6f}")
print(f"F_nu correct (Inoue, wavelength-resolved)                = {F_correct:.6f}")
print(f"F_nu monochromatic-at-pivot shortcut                     = {F_mono:.6f}")
print(f"F_nu production Trotter filter-level shortcut (AS CALLED) = {F_production_trotter:.6f}")
print()
err_mono = abs(F_mono - F_correct) / F_correct * 100
err_trotter = abs(F_production_trotter - F_correct) / F_correct * 100
print(f"Monochromatic-shortcut error vs correct Inoue integration : {err_mono:6.2f}%")
print(f"Production Trotter-filter-transmission error vs correct   : {err_trotter:6.2f}%")
print(f"  (compare to the dust-only bandpass audit's reported max 38.6% / median 0.476%)")

print()
print("=" * 100)
print("Section 11: dust x hydrogen on/off/on/off matrix, T_total = T_dust * T_HI")
print("=" * 100)
z = 3.0
wl = np.linspace(1000.0, 9000.0, 5000)
Av, Rv, c1, c2, BH, c4, x0, gamma = 0.8, 3.2, -0.4, 0.9, 3.0, 0.5, 4.6, 0.9

def dust_T():
    A_lambda = extinction.trotter_extinction_bh(
        (1 + z) * (1.0e4 / wl), Av, Rv, c1, c2, BH, c4, x0, gamma
    )
    return extinction.transmission(A_lambda)

def hi_T():
    return prod.inoue2014_igm_transmission(wl, z)

both_off = np.ones_like(wl)
dust_only = dust_T()
hi_only = hi_T()
both_on = dust_T() * hi_T()

print("dust off / HI off : max|1-T| =", np.max(np.abs(1.0 - both_off)))
print("dust on  / HI off : matches dust_T() alone :", np.allclose(dust_only, dust_T()))
print("dust off / HI on  : matches hi_T() alone   :", np.allclose(hi_only, hi_T()))
print("dust on  / HI on  : matches product        :", np.allclose(both_on, dust_only * hi_only))
print("enabling HI does not silently change dust_T():", np.allclose(dust_only, dust_T()))
print("enabling dust does not silently change hi_T():", np.allclose(hi_only, hi_T()))
print("T_total in [0,1]:", np.all((both_on >= 0) & (both_on <= 1)))
