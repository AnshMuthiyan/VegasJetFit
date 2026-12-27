"""Numerical comparison: production jetfit.core.hydrogen_absorption vs the
independent reference implementation. Also exercises the critical
wavelength/redshift transformations and boundary locations called out in the
audit brief (Section 6).

Run from the repository root with PYTHONPATH=. :
    python3 numerical_comparison.py <path-to-repo-root>
"""
import sys
import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
sys.path.insert(0, REPO)
sys.path.insert(0, ".")

from jetfit.core import hydrogen_absorption as prod  # noqa: E402
from jetfit.models import trotter_lyman_alpha as prod_t11  # noqa: E402
import independent_reference as ref  # noqa: E402

RESULTS = []


def report(name, max_abs, max_rel, n, extra=""):
    RESULTS.append((name, max_abs, max_rel, n, extra))
    print(f"{name:60s}  n={n:6d}  max|abs|={max_abs:.3e}  max|rel|={max_rel:.3e}  {extra}")


def compare(name, prod_val, ref_val, rel_floor=1e-300):
    prod_val = np.asarray(prod_val, dtype=float)
    ref_val = np.asarray(ref_val, dtype=float)
    both_finite = np.isfinite(prod_val) & np.isfinite(ref_val)
    both_inf = np.isinf(prod_val) & np.isinf(ref_val) & (np.sign(prod_val) == np.sign(ref_val))
    mismatched_inf = (np.isinf(prod_val) | np.isinf(ref_val)) & ~both_inf
    if np.any(mismatched_inf):
        report(name, np.nan, np.nan, prod_val.size, f"** {mismatched_inf.sum()} MISMATCHED INF/FINITE **")
        return
    abs_diff = np.abs(prod_val[both_finite] - ref_val[both_finite])
    denom = np.maximum(np.abs(ref_val[both_finite]), rel_floor)
    rel_diff = abs_diff / denom
    report(name, abs_diff.max() if abs_diff.size else 0.0,
           rel_diff.max() if rel_diff.size else 0.0, prod_val.size)


print("=" * 100)
print("1. IGM optical depth / transmission: production vs independent, dense grids, multiple z")
print("=" * 100)
for z in [0.0, 1.0, 2.0, 4.0, 5.913, 6.0]:
    lam_max = max(3000.0, ref.LYMAN_LIMIT_ANGSTROM_I14 * (1.0 + z) * 1.05)
    wl = np.linspace(200.0, lam_max, 200000)
    tau_prod = prod.inoue2014_igm_optical_depth(wl, z)
    tau_ref = ref.inoue2014_tau(wl, z)
    compare(f"tau_IGM(z={z})", tau_prod, tau_ref)

    T_prod = prod.inoue2014_igm_transmission(wl, z)
    T_ref = ref.inoue2014_transmission(wl, z)
    compare(f"T_IGM(z={z})", T_prod, T_ref)
    assert np.all((T_prod >= 0.0) & (T_prod <= 1.0)), f"production T out of [0,1] at z={z}"
    assert np.all((T_ref >= 0.0) & (T_ref <= 1.0)), f"reference T out of [0,1] at z={z}"
    assert not np.any(np.isnan(T_prod)), f"NaN in production T at z={z}"

print()
print("=" * 100)
print("2. Critical wavelength/redshift transformations: observed-frame break locations")
print("=" * 100)
print("2a. Conservative hard floor: production sets T=0 for lambda_obs <= 911.8 A")
print("    (REST-frame Lyman limit, independent of z -- this is a documented, deliberate")
print("     simplification for a regime the Inoue analytic fit was not formulated for,")
print("     not a redshifted 'source Lyman limit' cutoff.)")
for z in [0.0, 1.0, 2.0, 4.0, 5.913, 6.0]:
    eps = 1e-4
    for name, wl in [("just below 911.8", 911.8 - eps), ("at 911.8", 911.8), ("just above 911.8", 911.8 + eps)]:
        Tp = float(np.asarray(prod.inoue2014_igm_transmission(wl, z)).reshape(-1)[0])
        print(f"  z={z:<6} {name:18s} lambda_obs={wl:10.4f}  T_prod={Tp:.6f}")
        if z > 0:
            if wl <= 911.8:
                assert Tp == 0.0, f"expected hard T=0 at/below 911.8A (z={z}, wl={wl})"
            else:
                assert Tp > 0.0, f"expected nonzero T just above 911.8A (z={z}, wl={wl})"

print()
print("2b. Source-frame Lyman-limit edge lambda_obs = 911.8*(1+z): the IGM continuum term's")
print("    OWN upper domain edge -- must vanish continuously approaching from below")
print("    (absorption fades to nothing as it moves out to the source itself), NOT jump to")
print("    a hard zero. Both production and the independent reference must show this.")
for z in [1.0, 2.0, 4.0, 5.913, 6.0]:
    ll_obs = 911.8 * (1.0 + z)
    eps = 1e-3
    for name, wl in [("just below source-LL", ll_obs - eps), ("at source-LL", ll_obs), ("just above source-LL", ll_obs + eps)]:
        Tp = float(np.asarray(prod.inoue2014_igm_transmission(wl, z)).reshape(-1)[0])
        Tr = float(np.asarray(ref.inoue2014_transmission(wl, z)).reshape(-1)[0])
        print(f"  z={z:<6} {name:22s} lambda_obs={wl:10.3f}  T_prod={Tp:.6f}  T_ref={Tr:.6f}")
        assert abs(Tp - Tr) < 1e-3, "production/reference disagree across the source-LL edge"

print()
print("2c. Observed-frame Ly-alpha lambda_obs = 1215.67*(1+z): upper domain edge of the j=2")
print("    line term (Trotter's forest window also uses this boundary -- see Section 4 below).")
for z in [1.0, 2.0, 4.0, 5.913, 6.0]:
    lya_obs = 1215.67 * (1.0 + z)
    print(f"  z={z:<6}  lambda_Lya_obs = {lya_obs:.4f} A")

print()
print("=" * 100)
print("3. Host DLA (Trotter Eq. 3.39): production vs independent, plus Lyman-limit hard cutoff")
print("=" * 100)
for z in [0.0, 1.0, 2.0, 4.0, 5.913, 6.0]:
    lya_obs = 1215.67 * (1.0 + z)
    wl = np.linspace(max(100.0, 700.0 * (1.0 + z)), lya_obs + 3000.0, 50000)
    for nhi in [1e18, 1e20, 1e21, 1e22]:
        Tp = prod.trotter2011_host_hi_transmission(wl, z, nhi)
        Tr = ref.t11_host_hi_transmission(wl, z, nhi)
        compare(f"host-HI T(z={z}, NHI={nhi:.0e})", Tp, Tr)
        assert np.all((Tp >= 0.0) & (Tp <= 1.0 + 1e-12)), "host HI transmission out of [0,1]"

print()
print("=" * 100)
print("4. Trotter filter-level IGM transmission (single-node call): production vs independent")
print("=" * 100)
for z_f in [3.0, 4.10, 5.0, 5.913, 6.15, 7.0]:
    for delta in [-1.0, 0.0, 1.0]:
        Tp = prod_t11.calculate_igm_transmission(z_f, 0.3, delta)
        Tr = ref.t11_filter_transmission(z_f, delta)
        compare(f"T_filter(z_f={z_f}, delta={delta})", Tp, Tr)

print()
print("=" * 100)
print("5. Trotter IGM prior sigma (Eq. 3.45): production TrotterIGMPrior vs independent")
print("=" * 100)
prior = prod_t11.TrotterIGMPrior()
for z_f in [3.0, 4.23, 5.913, 7.0]:
    for dz in [0.05, 0.15, 0.5]:
        sigma_prod_via_logprior = prior.log_prior(
            {"delta_igm_x": 0.0, "z_f_x": z_f, "delta_z_f_x": dz}
        )
        sigma_ref = ref.t11_igm_prior_sigma(z_f, dz)
        # log N(0; sigma) = -log(sqrt(2 pi) sigma); invert to recover sigma
        sigma_from_prod = 1.0 / (np.sqrt(2 * np.pi) * np.exp(sigma_prod_via_logprior))
        report(f"sigma(z_f={z_f}, dz={dz}) prod-vs-ref", abs(sigma_from_prod - sigma_ref),
               abs(sigma_from_prod - sigma_ref) / sigma_ref, 1)

print()
print("=" * 100)
print("SUMMARY")
print("=" * 100)
worst = max(RESULTS, key=lambda r: (r[2] if np.isfinite(r[2]) else np.inf))
print(f"Worst max|rel| across all comparisons: {worst}")
print(f"Total comparisons: {len(RESULTS)}")
n_nan_or_flag = sum(1 for r in RESULTS if not np.isfinite(r[2]))
print(f"Comparisons with mismatched inf/finite or NaN flags: {n_nan_or_flag}")
