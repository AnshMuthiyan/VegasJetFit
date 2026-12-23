"""Fixed-parameter decomposition of 090424 likelihood changes between VEGAS runtimes.

Run once per runtime (same JetFit filter implementation, same observations, priors,
calibration offsets and numerical settings), writing per-walker lnL and per-row model
fluxes for:  as_is  |  anchored (one extra time at 1e-2 x earliest spectral time, dropped)
and, when the runtime supports it, smooth_fast_to_slow_transition on/off.

    PYTHONPATH=<jetfit checkout>:<vegas build> python -P engine_decomposition_090424.py \
        CONFIG_DIR N_WALKERS OUT.npz [--integration verified|none]

The anchored mode is a DIAGNOSTIC reference that removes request-group dependence; it is
not a production correction and does not certify absolute accuracy.
"""
import argparse
import hashlib
from pathlib import Path

import numpy as np

import VegasAfterglow as va
import VegasAfterglow.VegasAfterglowC as native
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_likelihood_fn
import jetfit.models.powerlawVegas as pv

ap = argparse.ArgumentParser()
ap.add_argument("config")
ap.add_argument("walkers", type=int)
ap.add_argument("out")
ap.add_argument("--integration", default="verified")
ap.add_argument("--smooth-toggle", action="store_true")
args = ap.parse_args()
cfg = Path(args.config)

a = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration=args.integration, bandpass_nodes=16)
models, params = a.mcmc.models, a.mcmc.params
arr = models.obs.as_arrays
t_anchor = float(np.asarray(arr.times)[np.asarray(arr.sflux_loc, bool)].min()) * 1e-2
base = pv.powerlawVegasModel.spectral_flux


def anchored(self, t, nu, **kw):
    t = np.atleast_1d(np.asarray(t, float))
    nu = np.atleast_1d(np.asarray(nu, float))
    if nu.size == 1 and t.size > 1:
        nu = np.full_like(t, nu[0])
    if t.size == 1 and nu.size > 1:
        t = np.full_like(nu, t[0])
    return base(self, np.concatenate([[t_anchor], t]), np.concatenate([[nu[0]], nu]), **kw)[1:]


seeds = np.load(cfg / "initial_positions_long.npz")["positions"][0][: args.walkers]
out = {"vegas_version": va.__version__,
       "native_sha256": hashlib.sha256(Path(native.__file__).read_bytes()).hexdigest(),
       "bands": np.asarray(arr.bands).astype(str), "times": np.asarray(arr.times, float),
       "sflux": np.asarray(arr.sflux_loc, bool), "iflux": np.asarray(arr.iflux_loc, bool)}
modes = ["as_is", "anchored"]
smooth_flag = None
if args.smooth_toggle:
    modes += ["anchored_smooth_off"]
orig_init = models.afg_model.__init__ if hasattr(models.afg_model, "__init__") else None
for mode in modes:
    pv.powerlawVegasModel.spectral_flux = base if mode == "as_is" else anchored
    kw_backup = dict(models.afg_kw)
    if mode == "anchored_smooth_off":
        models.afg_kw["smooth_fast_to_slow_transition"] = False
    ll, fl = [], []
    for theta in seeds:
        p = params.samples_to_dict(theta)
        ll.append(log_likelihood_fn(theta, params, models))
        fl.append(models.model(p))
    models.afg_kw.clear()
    models.afg_kw.update(kw_backup)
    out[f"lnl_{mode}"] = np.array(ll)
    out[f"flux_{mode}"] = np.array(fl)
    print(f"{va.__version__} {mode:22s} lnL median {np.median(ll):.3f}  [{np.min(ll):.3f}, {np.max(ll):.3f}]", flush=True)
pv.powerlawVegasModel.spectral_flux = base
np.savez(args.out, **out)
print("wrote", args.out)
