"""Published-result reproduction (Section 13) and a real-GRB integration test
(Section 14, GRB 130606A, z~5.913).

Produces:
  fig_inoue_transmission_vs_wavelength.png  -- Inoue+2014-style IGM transmission
      curves at several redshifts (production vs independent reference).
  fig_trotter_fig3_24_style.png -- reproduction of the *shape* of Trotter's
      Fig. 3.24 (Lya forest/Gunn-Peterson trough imprinted on a Fnu ~ nu^-1
      continuum), using Trotter's OWN central relation (Eq. 3.41, delta=0),
      NOT the buggy filter-averaged path, for zGRB = 0, 1, 3, 5, 7, 9.
  fig_grb130606a_integration_test.png -- GRB 130606A (z=5.913) break-location
      and stability check across its full observed optical/NIR range.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg", force=True)
import matplotlib.pyplot as plt  # noqa: E402

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
OUT = sys.argv[2] if len(sys.argv) > 2 else "."
sys.path.insert(0, REPO)
sys.path.insert(0, ".")

from jetfit.core import hydrogen_absorption as prod  # noqa: E402
from jetfit.models.trotter_lyman_alpha import calculate_igm_transmission  # noqa: E402
import independent_reference as ref  # noqa: E402


# ---------------------------------------------------------------------------
# 1. Inoue+2014-style transmission-vs-wavelength curves (their Fig. 1/6 style)
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 5))
redshifts = [0.5, 1, 2, 3, 4, 5, 6]
colors = plt.cm.viridis(np.linspace(0, 1, len(redshifts)))
for z, c in zip(redshifts, colors):
    wl = np.linspace(700.0, 1300.0 * (1 + z), 3000)
    Tp = prod.inoue2014_igm_transmission(wl, z)
    Tr = ref.inoue2014_transmission(wl, z)
    ax.plot(wl / (1 + z), Tp, color=c, lw=1.6, label=f"z={z} (production)")
    ax.plot(wl / (1 + z), Tr, color=c, lw=0.8, ls="--")
ax.set_xlabel(r"rest-frame wavelength [$\AA$]  (curves aligned by $\lambda_{obs}/(1+z)$)")
ax.set_ylabel(r"mean IGM transmission $\langle T_{IGM}\rangle$")
ax.set_title("Inoue et al. (2014) mean IGM transmission\n(solid = production, dashed = independent reference)")
ax.axvline(1215.67, color="k", ls=":", lw=0.8)
ax.text(1215.67, 1.02, r"Ly$\alpha$", ha="center", fontsize=8)
ax.axvline(911.8, color="gray", ls=":", lw=0.8)
ax.text(911.8, 1.02, "LL", ha="center", fontsize=8)
ax.set_ylim(-0.02, 1.08)
ax.legend(fontsize=7, ncol=2, loc="lower left")
fig.tight_layout()
fig.savefig(f"{OUT}/fig_inoue_transmission_vs_wavelength.png", dpi=140)
plt.close(fig)


# ---------------------------------------------------------------------------
# 2. Trotter Fig. 3.24-style reproduction: Fnu ~ nu^-1 continuum with the
#    Lya forest/GP trough from Trotter's CENTRAL relation (Eq. 3.41, delta=0)
#    -- treating each observed frequency as its own effective absorber
#    redshift z_abs = nu_Lya/nu_obs - 1 (Eq. 3.40 inverted). This uses ONLY
#    calculate_igm_transmission (verified against Table 3.6 above), NOT the
#    buggy trotter2011_igm_filter_transmission array-broadcast path, so it is
#    a clean reproduction of the *published model curve* itself.
# ---------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8, 5))
log_nu = np.linspace(13.0, 16.3, 4000)
nu = 10 ** log_nu
nu_lya_rest = 2.46605e15
nu_ll_rest = 3.288037e15

for zGRB in [0, 1, 3, 5, 7, 9]:
    Fnu = (nu / 1e15) ** -1.0  # arbitrary normalization, matches "Fnu ~ nu^-1" caption
    nu_source = nu * (1.0 + zGRB)
    # Only frequencies whose SOURCE-frame nu is between Lya and the Lyman
    # limit are in the forest; z_abs = nu_Lya/nu - 1 for the OBSERVED nu.
    in_forest = (nu_source > nu_lya_rest) & (nu_source < nu_ll_rest) & (zGRB > 0)
    T = np.ones_like(nu)
    z_abs = np.zeros_like(nu)
    z_abs[in_forest] = nu_lya_rest / nu[in_forest] - 1.0
    valid = in_forest & (z_abs >= 0)
    # calculate_igm_transmission is scalar-only (float(z_f) internally),
    # consistent with Trotter's model being defined per-filter, not
    # per-wavelength -- loop explicitly rather than force it to vectorize.
    T[valid] = [calculate_igm_transmission(zv, 1.0, 0.0) for zv in z_abs[valid]]
    # total absorption blueward of the source-frame Lyman limit
    T[nu_source >= nu_ll_rest] = 0.0
    flux = Fnu * T
    ax.plot(log_nu, np.log10(np.maximum(flux, 1e-6)), lw=1.3, label=f"z={zGRB}")

ax.set_xlabel(r"log$_{10}$ $\nu$ [Hz]")
ax.set_ylabel(r"log$_{10}$ $F_\nu$ [arbitrary]")
ax.set_title("Reproduction of Trotter (2011) Fig. 3.24 shape\n"
              r"(central IGM relation, Eq. 3.41, $\delta^{IGM}=0$; $F_\nu \propto \nu^{-1}$ continuum)")
ax.axvline(np.log10(nu_lya_rest), color="k", ls=":", lw=0.8)
ax.legend(fontsize=8)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_trotter_fig3_24_style.png", dpi=140)
plt.close(fig)


# ---------------------------------------------------------------------------
# 3. GRB 130606A (z=5.913) integration test: break locations, stability,
#    NOT a reproduction of the published spectral analysis (Chornock et al.
#    2013 / Totani et al. 2014 fit damping-wing HI columns from spectroscopy,
#    a different, higher-resolution measurement this audit does not attempt
#    to reproduce). This exercises the production code across the actual
#    observed-frame optical/NIR window relevant to a real high-z GRB.
# ---------------------------------------------------------------------------
z = 5.913
fig, axes = plt.subplots(2, 1, figsize=(8, 7), sharex=True)
wl_obs = np.linspace(3000.0, 16000.0, 20000)  # ~observed optical/NIR, GROND/WFC3-like

T_igm = prod.inoue2014_igm_transmission(wl_obs, z)
axes[0].plot(wl_obs, T_igm, lw=1.2, color="C0", label="Inoue+2014 (production)")
axes[0].axvline(1215.67 * (1 + z), color="k", ls=":", lw=0.8, label=r"source Ly$\alpha$ (obs)")
axes[0].axvline(911.8 * (1 + z), color="gray", ls=":", lw=0.8, label="source Lyman limit (obs)")
axes[0].set_ylabel("IGM transmission")
axes[0].set_title(f"GRB 130606A-like integration test (z={z})")
axes[0].legend(fontsize=8)
axes[0].set_ylim(-0.02, 1.05)

assert np.all(np.isfinite(T_igm)), "NaN/inf in T_igm across the GRB 130606A window"
assert np.all((T_igm >= 0) & (T_igm <= 1)), "T_igm out of [0,1] across the GRB 130606A window"

nhi_host_values = [1e20, 1e21, 1e22]
for nhi in nhi_host_values:
    T_host = prod.trotter2011_host_hi_transmission(wl_obs, z, nhi)
    axes[1].plot(wl_obs, T_host, lw=1.0, label=f"host N_HI={nhi:.0e} cm$^{{-2}}$")
    assert np.all(np.isfinite(T_host))
    assert np.all((T_host >= 0) & (T_host <= 1 + 1e-9))
axes[1].axvline(1215.67 * (1 + z), color="k", ls=":", lw=0.8)
axes[1].axvline(911.8 * (1 + z), color="gray", ls=":", lw=0.8)
axes[1].set_xlabel(r"observed wavelength [$\AA$]")
axes[1].set_ylabel("host H I transmission")
axes[1].legend(fontsize=8)
fig.tight_layout()
fig.savefig(f"{OUT}/fig_grb130606a_integration_test.png", dpi=140)
plt.close(fig)

print("Wrote fig_inoue_transmission_vs_wavelength.png, fig_trotter_fig3_24_style.png, "
      "fig_grb130606a_integration_test.png -- all assertions passed.")
