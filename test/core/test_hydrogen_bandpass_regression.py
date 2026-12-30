"""Band-integrated regression for hydrogen absorption against an INDEPENDENT
reference (2026-09-25 verification protocol, section 12; updated for the
2026-10 team decisions).

2026-10 team decisions encoded here:
  * hydrogen/IGM attenuation is a function of wavelength multiplied into the
    spectrum BEFORE response integration (never a scalar on the band flux);
  * the Trotter IGM is evaluated continuously: Trotter (2011) Eq. 3.41/3.46
    at each wavelength's own absorber redshift z_abs = lambda/1215.67 - 1
    (the form of the thesis's Fig. 3.24 spectra), not one per-filter value
    at a response-weighted z_f.

What is independent of production here:
  * physics -- Eq. 3.41 (Table 3.6 peak values) and Eq. 3.39 (host damped
    Ly-alpha), re-typed below from the thesis text, plus the source
    Lyman-limit cut;
  * integration -- test/reference/dense_bandpass_reference.py reads the raw
    response file itself and integrates on its own dense grid with every
    step placed exactly. It never imports jetfit.core.bandpass.
Inoue et al. (2014) cases share production's physics (the full coefficient
table is not re-typed here); they test the integration only, and say so.

What is compared:
  new        -- production MCMCModels.integrate_spectral_bandpass, defaults
  ref        -- the independent continuous reference
  whole      -- SUPERSEDED uploaded reading: one Eq. 3.46 factor at z_f
                multiplying the WHOLE filter (incl. flux redward of Ly-alpha)
  forest     -- SUPERSEDED September reading: the same factor only inside the
                forest window
For the superseded readings z_f is the response-weighted mean absorber
redshift of the forest part of the filter (Trotter Sec. 3.4.2); the
repository never computed it, so this script does (independently).

Required: new agrees with ref to 0.1% in every case; both superseded readings
differ from ref by > 1% where they can (bands straddling Ly-alpha, wide
forest windows), which quantifies what the decision changed.

Needs the real environment (astropy, emcee) or the sandbox trial stubs.
Run:  python3 test_hydrogen_bandpass_regression.py /path/to/repo [stub_dir]
"""
import sys
from pathlib import Path

import numpy as np

REPO = sys.argv[1] if len(sys.argv) > 1 else "."
STUBS = sys.argv[2] if len(sys.argv) > 2 else ""
if STUBS:
    sys.path.insert(0, STUBS)
sys.path.insert(0, REPO)
sys.path.insert(0, str(Path(REPO) / "test"))

import jetfit.core.hydrogen_absorption as hydro  # noqa: E402
from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass  # noqa: E402
from jetfit.mcmc.mcmc import MCMCModels  # noqa: E402
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation  # noqa: E402
from reference.dense_bandpass_reference import band_average, read_response  # noqa: E402

PASS = FAIL = 0
TOL = 1e-3


def check(label, condition):
    global PASS, FAIL
    PASS += bool(condition)
    FAIL += not condition
    print(f"[{'PASS' if condition else 'FAIL'}] {label}")


# --- independent physics, re-typed from Trotter (2011) ----------------------
LYA_REST_A = 1215.67
LL_REST_A = 911.8            # production's value; Trotter quotes log nu_LL = 15.52
NU_LYA_HZ = 2.46605e15       # Eq. 3.39 text: nu_Lya = 2.46605e15 / (1+z) Hz (obs.)


def eq_3_41_transmission(z_abs, delta_igm=0.0):
    """Table 3.6 peak values; Delta log10 F = -(e^delta/ln10)[...] -> T.

    Vectorized; tau = 0 for z_abs <= 0 (no absorbers in front of us)."""
    z_abs = np.asarray(z_abs, dtype=float)
    b1, t1, z1 = -0.20184, np.radians(41.4538), 4.10
    b2, t2, z2 = 1.18711, np.radians(79.1200), 6.15
    tau = np.exp(b1 + np.tan(t1) * (z_abs - z1)) + np.exp(b2 + np.tan(t2) * (z_abs - z2))
    tau = np.where(z_abs > 0.0, tau, 0.0)
    return np.exp(-np.exp(delta_igm) * tau)


def eq_3_39_transmission(wl_obs_a, z, nhi):
    nu_src = C_ANGSTROM_PER_SECOND / wl_obs_a * (1.0 + z)
    r = nu_src / NU_LYA_HZ
    dlog = -2.9979e6 * r ** 4 * nhi / (39.4784 * (nu_src - NU_LYA_HZ) ** 2 + 9.78275e16 * r ** 6)
    return 10.0 ** dlog


def independent_transmission(wl, z, *, igm=None, nhi=None):
    """igm: None, 'continuous', ('whole', T_f) or ('forest', T_f)."""
    t = np.ones_like(wl)
    if igm is not None or nhi is not None:
        t[wl < LL_REST_A * (1.0 + z)] = 0.0                      # source Lyman limit
    forest = (wl >= LL_REST_A * (1.0 + z)) & (wl < LYA_REST_A * (1.0 + z))
    if igm == "continuous":
        t[forest] *= eq_3_41_transmission(wl[forest] / LYA_REST_A - 1.0)
    elif isinstance(igm, tuple) and igm[0] == "forest":
        t[forest] *= igm[1]
    elif isinstance(igm, tuple) and igm[0] == "whole":
        t *= igm[1]
    if nhi is not None:
        t *= eq_3_39_transmission(wl, z, nhi)
    return t


def response_weighted_z_f(band, z):
    """Superseded readings' z_f: photon-weighted mean z_abs over the forest
    part of the response (Trotter Sec. 3.4.2). Independent of production."""
    response = read_response(get_bandpass(band).source_file)
    lo, hi = LL_REST_A * (1 + z), LYA_REST_A * (1 + z)

    def mask(wl):
        return ((wl >= lo) & (wl < hi)).astype(float)

    weight = band_average(response, mask, 32, [lo, hi])
    if weight <= 0.0:
        return None
    return float(band_average(response, lambda wl: mask(wl) * (wl / LYA_REST_A - 1.0),
                              32, [lo, hi]) / weight)


class PowerLaw:
    def spectral_flux(self, t, nu):
        return (np.asarray(nu, float) / 1e15) ** -0.8


class _Arrays:
    times = np.ones(1)
    frequencies = np.ones(1)
    wave_numbers = np.ones(1)
    bands = np.array(["uvot-u"], dtype="U10")
    sflux_loc = np.ones(1, bool)


class _Obs:
    length = 1
    hosts = None
    extinguishable = np.ones(1, bool)
    as_arrays = _Arrays()


def production(band, z, *, trotter_igm=False, nhi=None, av=None, igm_model=None):
    igm = igm_model or ("trotter2011" if trotter_igm else "none")
    wrapper = MCMCModels(_Obs(), PowerLaw, ext_model=None, bandpass_integration="verified",
                         source_extinction_model="trotter2011", igm_absorption_model=igm,
                         host_hi_absorption_model="trotter2011" if nhi else "none")
    absorption = {}
    if nhi:
        absorption["nhi_host"] = nhi
    extinction = production_dust(av) if av else {}
    params = {"model": {"z": z}, "extinction": extinction, "absorption": absorption}
    return float(wrapper.integrate_spectral_bandpass(PowerLaw(), band, [1.0], params)[0])


def reference(band, z, *, igm=None, nhi=None, av=None, shared_inoue=False):
    response = read_response(get_bandpass(band).source_file)
    breaks = [LL_REST_A * (1 + z), LYA_REST_A * (1 + z)]
    if av:
        breaks += [(1 + z) * 1e4 / 10.97, (1 + z) * 1e4 / 0.3]
    if shared_inoue:
        breaks += list(hydro._LYMAN_SERIES[:, 0] * (1 + z)) + [LL_REST_A]

    def integrand(wl):
        f = PowerLaw().spectral_flux(None, C_ANGSTROM_PER_SECOND / wl)
        if shared_inoue:
            f = f * hydro.inoue2014_igm_transmission(wl, z)     # shared physics
        else:
            f = f * independent_transmission(wl, z, igm=igm, nhi=nhi)
        if av:
            f = f * trotter_source_attenuation((1 + z) * 1e4 / wl, production_dust(av))
        return f

    return band_average(response, integrand, 32, breaks)


def superseded(band, z, reading, **kw):
    z_f = response_weighted_z_f(band, z)
    t_f = 1.0 if z_f is None else float(eq_3_41_transmission(z_f))
    return reference(band, z, igm=(reading, t_f), **kw), z_f, t_f


def production_dust(av):
    return {"av_source_frame": av, "c2": 1.0, "c4": 0.5, "delta_c2_c1": 0.0,
            "delta_c1": 0.0, "delta_c2_rv": 0.0, "delta_rv": 0.0,
            "delta_c2_bh": 0.0, "delta_bh": 0.0, "delta_x0": 0.0, "delta_gamma": 0.0}


def rel(a, b):
    return abs(a - b) / abs(b)


def band_pivot_z(band, rest):
    """Redshift that puts a rest wavelength at the band's pivot."""
    return get_bandpass(band).pivot_wavelength_angstrom / rest - 1.0


print("=" * 96)
print("1. Band straddles observed Ly-alpha (continuous Trotter IGM)")
print("=" * 96)
for band in ("uvot-u", "F775W"):
    z = band_pivot_z(band, LYA_REST_A)
    new = production(band, z, trotter_igm=True)
    ref = reference(band, z, igm="continuous")
    whole, z_f, t_f = superseded(band, z, "whole")
    forest, _, _ = superseded(band, z, "forest")
    print(f"  {band} z={z:.3f} (z_f={z_f:.3f}, T(z_f)={t_f:.3f}): ref={ref:.6e} new={new:.6e} "
          f"(err {rel(new, ref):.2e}); superseded whole {rel(whole, ref):.1%}, forest-only {rel(forest, ref):.1%}")
    check(f"{band}: production agrees with the independent continuous reference to 0.1%",
          rel(new, ref) < TOL)
    check(f"{band}: superseded whole-filter scalar differs by > 1%", rel(whole, ref) > 1e-2)

print()
print("=" * 96)
print("2. Band entirely redward of Ly-alpha: no forest absorption")
print("=" * 96)
z = 4.0                                   # F775W starts at 6728 A > 1215.67 * 5 = 6078 A
new = production("F775W", z, trotter_igm=True)
ref = reference("F775W", z, igm="continuous")
unatt = reference("F775W", z)
print(f"  ref/unattenuated={ref / unatt:.6f} new err {rel(new, ref):.2e}")
check("redward: transmission is exactly 1 (ref equals the unattenuated band flux)",
      abs(ref / unatt - 1) < 1e-12)
check("redward: production matches reference to 0.1%", rel(new, ref) < TOL)

print()
print("=" * 96)
print("3. Band entirely inside the forest window: continuous vs one factor at z_f")
print("=" * 96)
z = 6.3                                   # window 6656-8875 A contains F775W's 6728-8698 A
new = production("F775W", z, trotter_igm=True)
ref = reference("F775W", z, igm="continuous")
forest, z_f, t_f = superseded("F775W", z, "forest")
unatt = reference("F775W", z)
print(f"  z_f={z_f:.3f} T(z_f)={t_f:.4e}; continuous band transmission={ref / unatt:.4e}; "
      f"new err {rel(new, ref):.2e}; one-factor-at-z_f differs by {rel(forest, ref):.1%}")
check("inside forest: production matches continuous reference to 0.1%", rel(new, ref) < TOL)
check("inside forest: transmission at the mean z_f is not the mean transmission (> 1%)",
      rel(forest, ref) > 1e-2)

print()
print("=" * 96)
print("4. Band straddles the source Lyman limit (Trotter IGM): blueward part is dark")
print("=" * 96)
z = band_pivot_z("F775W", LL_REST_A)
new = production("F775W", z, trotter_igm=True)
ref = reference("F775W", z, igm="continuous")
dark = reference("F775W", z, igm=("forest", 0.0))       # only redward of Ly-alpha survives
print(f"  z={z:.3f} ref={ref:.6e} new={new:.6e} err {rel(new, ref):.2e}; "
      f"forest-zero bound={dark:.6e}")
check("Lyman-limit straddle: production matches reference to 0.1% "
      "(or both ~0 when the whole band is dark)",
      rel(new, ref) < TOL if ref > 0 else abs(new) < 1e-300)

print("=" * 96)
print("5. Host damped Ly-alpha (Eq. 3.39) + Lyman limit, band straddling Ly-alpha")
print("=" * 96)
for nhi in (1e20, 1e21, 1e22):
    z = band_pivot_z("F775W", LYA_REST_A)
    new = production("F775W", z, nhi=nhi)
    ref = reference("F775W", z, nhi=nhi)
    print(f"  N_HI={nhi:.0e}: ref={ref:.6e} new={new:.6e} err {rel(new, ref):.2e}")
    check(f"host DLA N_HI={nhi:.0e}: new code matches independent Eq. 3.39 reference to 0.1%",
          rel(new, ref) < TOL)

print()
print("=" * 96)
print("6. Inoue (2014) IGM, bands straddling Ly-alpha and the Lyman limit "
      "(SHARED physics: tests integration only)")
print("=" * 96)
for band, rest in (("uvot-u", LYA_REST_A), ("F775W", LYA_REST_A), ("F775W", LL_REST_A)):
    z = band_pivot_z(band, rest)
    new = production(band, z, igm_model="inoue2014")
    ref = reference(band, z, shared_inoue=True)
    print(f"  {band} z={z:.3f}: err {rel(new, ref):.2e}")
    check(f"Inoue {band} at z={z:.2f}: production integration matches dense reference to 0.1%",
          rel(new, ref) < TOL)

print()
print("=" * 96)
print("7. Combined source dust x Trotter IGM x host DLA, straddling Ly-alpha: "
      "attenuation is a per-wavelength product inside the integral")
print("=" * 96)
z = band_pivot_z("uvot-u", LYA_REST_A)
new = production("uvot-u", z, trotter_igm=True, nhi=1e21, av=1.5)
ref = reference("uvot-u", z, igm="continuous", nhi=1e21, av=1.5)
# the wrong ordering: band-average each factor separately, then multiply
dust_only = reference("uvot-u", z, av=1.5) / reference("uvot-u", z)
gas_only = reference("uvot-u", z, igm="continuous", nhi=1e21) / reference("uvot-u", z)
wrong = dust_only * gas_only * reference("uvot-u", z)
print(f"  ref={ref:.6e} new={new:.6e} err {rel(new, ref):.2e}; "
      f"'average each factor, then multiply' would be off by {rel(wrong, ref):.1%}")
check("combined: new code matches the per-wavelength-product reference to 0.1%", rel(new, ref) < TOL)
check("combined: averaging factors separately is measurably wrong (> 1%) -- the test can "
      "tell the orderings apart", rel(wrong, ref) > 1e-2)

print()
print(f"{'=' * 96}\n{PASS} passed, {FAIL} failed\n{'=' * 96}")
if FAIL:
    sys.exit(1)
