"""Diagnose the dependence of VegasAfterglow spectral_flux on the set of requested times
(GRB 090424, walker 0 of the team's seed). Read-only: nothing in jetfit or VegasAfterglow is changed.
Usage: vegas_timegrid_probe.py <config_dir>"""
import sys, copy
import numpy as np
from pathlib import Path
from jetfit.ampy import Ampy
cfg = Path(sys.argv[1])
a = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration="verified", bandpass_nodes=16)
models, params = a.mcmc.models, a.mcmc.params
seed = np.load(cfg / "initial_positions_long.npz")
theta = seed["positions"][0][0]
p = params.samples_to_dict(theta)
arr = models.obs.as_arrays
spec = np.asarray(arr.sflux_loc, bool)
T_all, NU_all = arr.times[spec], arr.frequencies[spec]
o = np.argsort(T_all, kind="stable"); T_all, NU_all = T_all[o], NU_all[o]
iv = np.flatnonzero(spec & (arr.bands == "uvot-v")); tv, nv = arr.times[iv], arr.frequencies[iv]
print("global earliest spectral time [d]:", T_all[0], " earliest V row:", tv.min(), " latest:", T_all[-1])

def afterglow(res=None):
    m = dict(p["model"])
    if res is not None:
        m["vegas_resolution_phi"], m["vegas_resolution_theta"], m["vegas_resolution_t"] = res
    return models.afg_model(**m, **models.afg_kw)

def call(g, t, nu):
    t = np.asarray(t, float); nu = np.asarray(nu, float)
    k = np.argsort(t, kind="stable"); out = np.empty_like(t); out[k] = g.spectral_flux(t[k], nu[k]); return out

def v_with(g, extra_t, extra_nu):
    t = np.concatenate([tv, extra_t]); nu = np.concatenate([nv, extra_nu]); return call(g, t, nu)[: tv.size]

for res in [None, (0.15, 0.5, 60.0), (0.3, 1.0, 60.0)]:
    g = afterglow(res)
    print(f"\n== resolutions {res or 'config (0.15, 0.5, 15)'}")
    ref = v_with(g, [T_all[0] * 1e-2], [nv[0]])            # time grid starts 100x earlier
    alone = call(g, tv, nv)
    allrows = v_with(g, T_all, NU_all)
    pad10 = v_with(g, [T_all[0] * 0.1], [nv[0]])
    late = v_with(g, [T_all[-1] * 100.0], [nv[0]])         # changes only t_max
    for name, f in (("V alone (as band integration calls it)", alone), ("V with all spectral rows (as model() calls it)", allrows),
                    ("V + one time at 0.1 x global t_min", pad10), ("V + one time at 100 x global t_max", late)):
        r = f / ref - 1
        print(f"  {name:48s} first 4 rows rel. diff vs (grid start 1e-2 x t_min): {np.round(r[:4], 4)}  max|.| {np.max(np.abs(r)):.2e}")

print("\n== mechanism: per-cell first observer time of the grid VegasAfterglow builds for a call")
g = afterglow(None)
vm = g.vegas_model
for label, t0d in (("V-alone call (t_min = earliest V row)", tv.min()), ("call starting 0.1 x global t_min", T_all[0] * 0.1)):
    t0 = t0d * 86400.0
    d = vm.details(float(t0), float(T_all[-1] * 86400.0))
    tobs = np.asarray(d.fwd.t_obs)            # [phi, theta, t]
    first = tobs[:, :, 0]
    th = np.asarray(d.theta) if hasattr(d, "theta") else None
    late = first > tv.min() * 86400.0
    print(f"  {label}: cells {first.size}; cells whose FIRST grid observer time is later than the earliest V row "
          f"({tv.min()*86400:.0f} s): {late.sum()}  (min/median/max first t_obs = {first.min():.0f} / {np.median(first):.0f} / {first.max():.0f} s)")
    if th is not None and late.any():
        print("     theta of those cells [rad]:", np.round(np.unique(np.broadcast_to(th, first.shape)[late] if th.ndim else th), 3)[:12])
