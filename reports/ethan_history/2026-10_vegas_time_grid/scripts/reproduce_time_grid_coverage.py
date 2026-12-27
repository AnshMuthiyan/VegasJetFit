#!/usr/bin/env python3
"""Minimal reproducer: early-time flux deficit from incomplete time-grid coverage in
VegasAfterglow's `structured` grid branch with axisymmetric=True and an off-axis observer.

Requires only numpy and VegasAfterglow (tested: v2.0.1-based build, and master 45f78985).

What it shows
  1. For a call whose earliest requested time is t_min, the time grid of every theta row is
     started so that the cell at the first azimuth node phi(0) (the side nearest the observer)
     reaches the observer at ~t_min. Cells at other azimuths reach the observer later, so at
     early requested times they lie before their first grid node and contribute nothing.
  2. The flux at a fixed (t, nu) therefore depends on the earliest time in the same call.
     Prepending one earlier time fixes it; so do axisymmetric=False, a medium on the
     phi-symmetric branch, or an on-axis observer.

Trigger: Coord::detect_symmetry() selects Symmetry::structured when `jet.spreading` is true or
the medium is not isotropic (e.g. Medium(rho=...) without isotropic=True). Both are shown.

Usage:  python reproduce_time_grid_coverage.py      (exit status 1 if the defect is present)
"""
import sys

import numpy as np
import VegasAfterglow as va

Z = 0.5
THETA_V = 0.03          # rad; theta_c = 0.1, so the observer is inside the jet but off-axis
NU = 5e14               # Hz
RES = (0.15, 0.5, 15.0)  # explicit (phi, theta, t) resolutions so versions are comparable
M_P = 1.67262192e-24    # g; rho = n m_p with n = 1 cm^-3, matching ISM(n_ism=1)
T_REQ = np.geomspace(1e3, 1e7, 12)  # s, observer frame


def custom_medium():
    rho = lambda phi, theta, r: M_P  # noqa: E731  (constant density, identical to ISM(1))
    try:
        return va.Medium(rho=rho, isotropic=False)   # master: isotropy must be declared
    except TypeError:
        return va.Medium(rho=rho)                    # v2.0.1: custom media are non-isotropic


def model(medium, spreading=False, theta_v=THETA_V, axisymmetric=True):
    return va.Model(jet=va.TophatJet(theta_c=0.1, E_iso=1e53, Gamma0=300, spreading=spreading),
                    medium=medium, observer=va.Observer(lumi_dist=1e28, z=Z, theta_obs=theta_v),
                    fwd_rad=va.Radiation(eps_e=0.1, eps_B=1e-3, p=2.3),
                    resolutions=RES, axisymmetric=axisymmetric)


def flux(m, t):
    return np.asarray(m.flux_density(t, np.full(t.size, NU)).total)


def flux_extended(m, t):
    """Same model and times, plus one extra time at 1e-2 t_min (dropped from the output)."""
    return flux(m, np.r_[t[0] * 1e-2, t])[1:]


def main():
    print(f"VegasAfterglow {getattr(va, '__version__', '?')}")
    print(f"TophatJet(theta_c=0.1, E_iso=1e53, Gamma0=300), z={Z}, theta_obs={THETA_V}, "
          f"nu={NU:.1e} Hz, resolutions={RES}")
    print("requested t [s]:", np.array2string(T_REQ, precision=3, max_line_width=120))
    t_min, t_max = T_REQ[0], T_REQ[-1]

    # ---- 1. grid coverage (details() builds its grid from the same t_min, t_max) ----------
    m = model(custom_medium())
    d = m.details(float(t_min), float(t_max))
    phi, theta = np.asarray(d.phi), np.asarray(d.theta)
    t_src, t_obs = np.asarray(d.t_src), np.asarray(d.fwd.t_obs)
    first = t_obs[..., 0]                         # arrival time of each cell's first grid node
    print(f"\n[grid] Medium(rho=const), axisymmetric=True: dynamics grid shape {t_src.shape} "
          f"(phi x theta x t), observer cells {first.shape}")
    print(f"[grid] cells whose first node arrives after t_min={t_min:g} s: "
          f"{int((first > t_min).sum())} of {first.size}; first-node arrival range "
          f"{first.min():.4g} .. {first.max():.4g} s")
    j = int(np.argmin(np.abs(theta - 0.05)))
    b = np.sqrt(1 - 1 / np.asarray(m.jet_Gamma0(0.0, np.asarray([theta[j]])))[0] ** 2)
    print(f"[grid] theta row j={j} (theta={theta[j]:.4f}); this row's first node t_src = "
          f"{t_src[0, j, 0]:.4g} s for every phi")
    print("        phi      first-node arrival [s]   start this phi would need [s] "
          "(0.99 t_min (1-b)/(1-b cos a)/(1+z))")
    for i in np.linspace(0, phi.size - 1, 7).astype(int):
        cos_a = np.cos(theta[j]) * np.cos(THETA_V) + np.sin(theta[j]) * np.sin(THETA_V) * np.cos(phi[i])
        need = 0.99 * t_min * (1 - b) / (1 - b * cos_a) / (1 + Z)
        flag = "  <- not covered at t_min" if first[i, j] > t_min else ""
        print(f"      {phi[i]:6.3f}   {first[i, j]:12.1f}            {need:10.4g}{flag}")

    # ---- 2. flux at the requested times --------------------------------------------------
    f_call = flux(m, T_REQ)
    f_ext = flux_extended(m, T_REQ)
    f_3d = flux(model(custom_medium(), axisymmetric=False), T_REQ)
    f_ism = flux(model(va.ISM(n_ism=1.0)), T_REQ)
    print("\n[flux] ratios to the same model evaluated with one extra earlier time (F_ext):")
    print("     t [s]    F_call/F_ext-1   F(axisymmetric=False)/F_ext-1   F(native ISM(1))/F_ext-1")
    for k_ in range(T_REQ.size):
        print(f"  {T_REQ[k_]:9.3g}   {f_call[k_] / f_ext[k_] - 1:+12.4f}   {f_3d[k_] / f_ext[k_] - 1:+20.4f}"
              f"   {f_ism[k_] / f_ext[k_] - 1:+24.4f}")

    # ---- 3. the same defect through lateral spreading, and the on-axis control ------------
    ms = model(va.ISM(n_ism=1.0), spreading=True)
    dev_spread = flux(ms, T_REQ[:1])[0] / flux_extended(ms, T_REQ)[0] - 1
    m0 = model(custom_medium(), theta_v=0.0)
    dev_onaxis = flux(m0, T_REQ[:1])[0] / flux_extended(m0, T_REQ)[0] - 1
    print(f"\n[other] ISM(1) + TophatJet(spreading=True), theta_obs={THETA_V}: F(t_min) call-alone/extended-1 "
          f"= {dev_spread:+.4f}")
    print(f"[other] Medium(rho=const), on-axis (theta_obs=0):                  F(t_min) call-alone/extended-1 "
          f"= {dev_onaxis:+.4f}")
    single = flux(m, T_REQ[3:4])[0] / f_ext[3] - 1
    print(f"[other] t={T_REQ[3]:.3g} s requested alone (it is then t_min): F/F_ext-1 = {single:+.4f}; "
          f"inside the 12-point call it was {f_call[3] / f_ext[3] - 1:+.4f}")

    worst = np.max(np.abs(f_call / f_ext - 1))
    print(f"\nmax |F_call/F_ext - 1| = {worst:.3f}  ->  {'DEFECT PRESENT' if worst > 0.01 else 'not reproduced'}")
    return 1 if worst > 0.01 else 0


if __name__ == "__main__":
    sys.exit(main())
