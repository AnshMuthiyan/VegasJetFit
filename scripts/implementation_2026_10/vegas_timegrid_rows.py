"""Per-band effect of the call-dependent VegasAfterglow grid start on model(obs) (090424, walker 0).
Read-only diagnostic. Usage: vegas_timegrid_rows.py <config_dir>"""
import sys
import numpy as np
from pathlib import Path
from jetfit.ampy import Ampy
import jetfit.models.powerlawVegas as pv
cfg = Path(sys.argv[1])
a = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration="none")
models, params = a.mcmc.models, a.mcmc.params
seed = np.load(cfg / "initial_positions_long.npz")
p = params.samples_to_dict(seed["positions"][0][0])
arr = models.obs.as_arrays
base = pv.powerlawVegasModel.spectral_flux
tmin_all = float(np.nanmin(arr.times))
def make(factor):
    def anchored(self, t, nu, **kw):
        t = np.atleast_1d(np.asarray(t, float)); nu = np.atleast_1d(np.asarray(nu, float))
        if nu.size == 1 and t.size > 1: nu = np.full_like(t, nu[0])
        if t.size == 1 and nu.size > 1: t = np.full_like(nu, t[0])
        return base(self, np.concatenate([[tmin_all * factor], t]), np.concatenate([[nu[0]], nu]), **kw)[1:]
    return anchored
out = {}
for key, fn in (("as_is", base), ("a1e-2", make(1e-2)), ("a1e-3", make(1e-3))):
    pv.powerlawVegasModel.spectral_flux = fn
    g = models.afg_model(**p["model"], **models.afg_kw)
    out[key] = np.asarray(g.model(models.obs), float)
pv.powerlawVegasModel.spectral_flux = base
print("reference converged (anchor 1e-2 vs 1e-3 x earliest row): max|rel|", np.nanmax(np.abs(out["a1e-2"] / out["a1e-3"] - 1)))
r = out["as_is"] / out["a1e-3"] - 1
t = np.asarray(arr.times, float); bands = np.asarray(arr.bands).astype(str)
kind = np.where(arr.sflux_loc, "F_nu", np.where(arr.iflux_loc, "band flux", "other"))
for b in np.unique(bands):
    m = bands == b
    rr = np.abs(r[m]); w = np.nanargmax(rr)
    print(f"{b:8s} {kind[m][0]:9s} n={m.sum():3d} t=[{t[m].min():.4f},{t[m].max():.1f}] d  max|dF/F| {np.nanmax(rr):.3e} at t={t[m][w]:.4f} d; rows>1%: {(rr>0.01).sum()}")
