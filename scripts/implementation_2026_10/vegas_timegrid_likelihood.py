"""Effect of the VegasAfterglow call-dependent time grid on the 090424 likelihood.
'anchored' = every spectral_flux call gets one extra time at 1e-2 x the earliest spectral
observation prepended (and discarded), so all calls share an early grid start. Diagnostic only.
Usage: vegas_timegrid_likelihood.py <config_dir> <walkers>"""
import sys
import numpy as np
from pathlib import Path
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_likelihood_fn
import jetfit.models.powerlawVegas as pv
cfg, K = Path(sys.argv[1]), int(sys.argv[2])
base = pv.powerlawVegasModel.spectral_flux
seed = np.load(cfg / "initial_positions_long.npz")
results = {}
for integ in ("verified", "none"):
    a = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration=integ, bandpass_nodes=16)
    models, params = a.mcmc.models, a.mcmc.params
    arr = models.obs.as_arrays
    t_anchor = float(arr.times[arr.sflux_loc].min()) * 1e-2
    def anchored(self, t, nu, **kw):
        t = np.atleast_1d(np.asarray(t, float)); nu = np.atleast_1d(np.asarray(nu, float))
        if nu.size == 1 and t.size > 1: nu = np.full_like(t, nu[0])
        if t.size == 1 and nu.size > 1: t = np.full_like(nu, t[0])
        return base(self, np.concatenate([[t_anchor], t]), np.concatenate([[nu[0]], nu]), **kw)[1:]
    for mode in ("as_is", "anchored"):
        pv.powerlawVegasModel.spectral_flux = base if mode == "as_is" else anchored
        ll, fl = [], []
        for theta in seed["positions"][0][:K]:
            p = params.samples_to_dict(theta)
            ll.append(log_likelihood_fn(theta, params, models)); fl.append(models.model(p))
        results[(integ, mode)] = (np.array(ll), np.array(fl))
    pv.powerlawVegasModel.spectral_flux = base
    bands = np.asarray(arr.bands); spec = np.asarray(arr.sflux_loc, bool)
def rep(a, b, label):
    dl = results[a][0] - results[b][0]; r = results[a][1] / results[b][1] - 1
    print(f"{label:70s} max|dlnL| {np.max(np.abs(dl)):8.3f}  median|dlnL| {np.median(np.abs(dl)):8.3f}  max|dF/F| {np.nanmax(np.abs(r)):.3f}")
rep(("verified", "as_is"), ("verified", "anchored"), "integration ON : as-is vs anchored")
rep(("none", "as_is"), ("none", "anchored"), "integration OFF: as-is vs anchored")
rep(("verified", "as_is"), ("none", "as_is"), "as-is   : integrated vs monochromatic")
rep(("verified", "anchored"), ("none", "anchored"), "anchored: integrated vs monochromatic")
# rows affected
r = results[("verified", "as_is")][1] / results[("verified", "anchored")][1] - 1
print("rows with |dF/F| > 1% (integration on, any walker):", int(np.sum(np.any(np.abs(r) > 0.01, axis=0))), "of", r.shape[1])
r = results[("none", "as_is")][1] / results[("none", "anchored")][1] - 1
print("rows with |dF/F| > 1% (integration off, any walker):", int(np.sum(np.any(np.abs(r) > 0.01, axis=0))), "of", r.shape[1])
