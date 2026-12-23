"""090424 likelihood comparison + timing (adapted from scripts/forensic_2026_09_25/fit_level_090424.py).
usage: fit_bench.py <config_dir> <integration: verified|none> <selective: default|0|1> <walkers> <out.npz>"""
import sys, time, os
import numpy as np
cfg, integ, sel, K, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
if sel != "default":
    os.environ["JETFIT_BANDPASS_SELECTIVE"] = sel
from pathlib import Path
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_likelihood_fn
cfg = Path(cfg)
ampy = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration=integ, bandpass_nodes=16)
models, params = ampy.mcmc.models, ampy.mcmc.params
seed = np.load(cfg / "initial_positions_long.npz")
thetas = seed["positions"][0][:K]
fluxes, logl, times = [], [], []
for theta in thetas:
    p = params.samples_to_dict(theta)
    t0 = time.perf_counter(); ll = log_likelihood_fn(theta, params, models); times.append(time.perf_counter() - t0)
    fluxes.append(models.model(p)); logl.append(ll)
# per-band integration cost (one walker)
p = params.samples_to_dict(thetas[0])
per_band = {}
if models.bandpass_enabled:
    afg = models.afg_model(**p.get("model"), **models.afg_kw)
    arr = models.obs.as_arrays
    for b in np.unique(arr.bands[arr.sflux_loc]):
        from jetfit.core.bandpass import get_bandpass
        if get_bandpass(str(b)) is None: continue
        idx = np.flatnonzero(arr.sflux_loc & (arr.bands == b))
        ts = []
        for _ in range(5):
            t0 = time.perf_counter(); models.integrate_spectral_bandpass(afg, str(b), arr.times[idx], p); ts.append(time.perf_counter() - t0)
        per_band[str(b)] = (len(idx), float(np.median(ts)))
    t0 = time.perf_counter()
    for _ in range(5): afg.model(models.obs)
    per_band["_monochromatic_all_rows"] = (models.obs.length, (time.perf_counter() - t0) / 5)
treat = models.bandpass_treatment(p["model"].get("z")) if hasattr(models, "bandpass_treatment") else {}
np.savez(out, fluxes=np.array(fluxes), logl=np.array(logl), times=np.array(times),
         bands=np.asarray(models.obs.as_arrays.bands), per_band=np.array(repr(per_band)), treat=np.array(repr(treat)),
         selective=np.array(str(getattr(models, "bandpass_selective", "n/a"))))
print(out, "median s/lik", np.median(times), "selective", getattr(models, "bandpass_selective", "n/a"))
print(per_band)
print({k: v.get("treatment") for k, v in treat.items()})
