"""Cell-level view of the VegasAfterglow grid built for one call starting at 644 s
(GRB 090424, walker 0). Read-only diagnostic. Usage: vegas_timegrid_cells.py <config_dir>"""
import sys
import numpy as np
from pathlib import Path
from jetfit.ampy import Ampy
cfg = Path(sys.argv[1])
a = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration="none")
models, params = a.mcmc.models, a.mcmc.params
seed = np.load(cfg / "initial_positions_long.npz")
p = params.samples_to_dict(seed["positions"][0][0])
g = models.afg_model(**p["model"], **models.afg_kw)
d = g.vegas_model.details(644.0, 2.9e7)
print([k for k in dir(d) if not k.startswith("_")]); print([k for k in dir(d.fwd) if not k.startswith("_")])
tobs = np.asarray(d.fwd.t_obs); print("t_obs shape", tobs.shape)
for name in ("t_src", "t_comv", "Gamma", "r", "theta"):
    if hasattr(d.fwd, name): v = np.asarray(getattr(d.fwd, name)); print(name, v.shape)
th = np.asarray(d.theta) if hasattr(d, "theta") else None
print("theta grid size", None if th is None else th.shape, "first 6:", None if th is None else np.round(np.ravel(th)[:6], 4))
G = np.asarray(d.fwd.Gamma); ts = np.asarray(d.fwd.t_src) if hasattr(d.fwd, "t_src") else None
for j in (0, 1, 5, 20, 60, tobs.shape[1]-1):
    j = min(j, tobs.shape[1]-1)
    print(f"theta[{j}]={np.ravel(th)[j] if th is not None else '?'}: phi-cells first t_obs min/max = {tobs[:, j, 0].min():.0f}/{tobs[:, j, 0].max():.0f} s; Gamma at first point {G[0, j, 0]:.1f}" + (f"; t_src first {ts[0, j, 0]:.3e}" if ts is not None else ""))
print("phi grid:", np.round(np.asarray(d.phi), 3)[:8] if hasattr(d, 'phi') else '?')
print({k: v for k, v in p["model"].items() if any(s in k.lower() for s in ("gamma", "theta", "e_iso", "n_", "z", "k_"))})
tc = np.asarray(d.fwd.t_comv); r = np.asarray(d.fwd.r)
ts0 = np.asarray(d.t_src)
print("t_src shape", ts0.shape, "first t_src (theta 0):", np.ravel(ts0)[:3] if ts0.ndim == 1 else ts0[0, 0, :3])
