"""Request-grouping invariance of JetFit model fluxes through the real JetFit model path.

Invariant tested: the modelled flux at a given physical (t, nu) must not depend on which
other times are requested in the same VegasAfterglow call.  Every grouping below builds a
fresh afterglow object (independent model construction) from the same JetFit parameters.

Groupings compared with the single full-array call (G0):
  per_band      one call per filter, as bandpass integration requests it
  individual    every row requested on its own
  early_extra   full array plus one time at 1e-2 x earliest row (dropped)
  late_extra    full array plus one time at 100 x latest row (dropped)
  irrelevant    full array plus 25 unrelated times spread over the range (dropped)
  reversed_band bands concatenated in reverse order, then sorted (VegasAfterglow requires
                ascending times and raises otherwise; checked separately)

Usage:
  python -m scripts.vegas208_verification.grouping_invariance CONFIG_DIR --walkers 5 \
      --res config --res 0.3,1.0,15 --out out.json
"""
import argparse
import json
import platform
import time
from pathlib import Path

import numpy as np

from jetfit.ampy import Ampy


def runtime_info():
    import VegasAfterglow as va
    import VegasAfterglow.VegasAfterglowC as native
    import hashlib
    so = Path(native.__file__)
    return {
        "vegas_version": getattr(va, "__version__", "?"),
        "vegas_python": va.__file__,
        "vegas_native": str(so),
        "vegas_native_sha256": hashlib.sha256(so.read_bytes()).hexdigest(),
        "numpy": np.__version__,
        "python": platform.python_version(),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("config")
    ap.add_argument("--walkers", type=int, default=5)
    ap.add_argument("--temperature", type=int, default=0)
    ap.add_argument("--seed-file", default="initial_positions_long.npz")
    ap.add_argument("--res", action="append", default=None,
                    help="'config' or phi,theta,t; repeatable")
    ap.add_argument("--skip-individual", action="store_true")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    cfg = Path(args.config)
    resolutions = args.res or ["config"]

    a = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration="none")
    models, params = a.mcmc.models, a.mcmc.params
    arr = models.obs.as_arrays
    spec = np.asarray(arr.sflux_loc, bool)
    t_all = np.asarray(arr.times, float)[spec]
    nu_all = np.asarray(arr.frequencies, float)[spec]
    band_all = np.asarray(arr.bands)[spec]
    o = np.lexsort((nu_all, t_all))
    t_all, nu_all, band_all = t_all[o], nu_all[o], band_all[o]
    seeds = np.load(cfg / args.seed_file)["positions"][args.temperature][: args.walkers]
    rng = np.random.default_rng(20261223)
    extra_t = np.geomspace(t_all[0], t_all[-1], 25) * rng.uniform(0.97, 1.03, 25)

    def build(p, res):
        m = dict(p["model"])
        if res != "config":
            m["vegas_resolution_phi"], m["vegas_resolution_theta"], m["vegas_resolution_t"] = res
        return models.afg_model(**m, **models.afg_kw)

    def call(p, res, t, nu):
        t = np.asarray(t, float)
        nu = np.asarray(nu, float)
        k = np.lexsort((nu, t))
        out = np.empty_like(t)
        out[k] = build(p, res).spectral_flux(t[k], nu[k])
        return out

    # VegasAfterglow refuses unsorted times rather than silently mis-evaluating them.
    p0 = params.samples_to_dict(seeds[0])
    try:
        build(p0, "config").spectral_flux(t_all[::-1].copy(), nu_all[::-1].copy())
        unsorted = "accepted (CHECK: output order must then be verified)"
    except ValueError as exc:
        unsorted = f"refused: {exc}"

    results = []
    for res_s in resolutions:
        res = "config" if res_s == "config" else tuple(float(x) for x in res_s.split(","))
        for w, theta in enumerate(seeds):
            p = params.samples_to_dict(theta)
            t0 = time.perf_counter()
            g0 = call(p, res, t_all, nu_all)
            rec = {"resolution": res_s, "walker": w, "n_rows": int(t_all.size)}
            groupings = {}
            per_band = np.empty_like(g0)
            for b in np.unique(band_all):
                s = band_all == b
                per_band[s] = call(p, res, t_all[s], nu_all[s])
            groupings["per_band"] = per_band
            n = t_all.size
            groupings["early_extra"] = call(p, res, np.r_[t_all[0] * 1e-2, t_all], np.r_[nu_all[0], nu_all])[1:]
            groupings["late_extra"] = call(p, res, np.r_[t_all, t_all[-1] * 100], np.r_[nu_all, nu_all[-1]])[:n]
            groupings["irrelevant"] = call(p, res, np.r_[t_all, extra_t], np.r_[nu_all, np.full(25, nu_all[0])])[:n]
            rev = np.concatenate([np.flatnonzero(band_all == b) for b in np.unique(band_all)[::-1]])
            out = np.empty_like(g0)
            out[rev] = call(p, res, t_all[rev], nu_all[rev])
            groupings["reversed_band"] = out
            if not args.skip_individual:
                groupings["individual"] = np.array([call(p, res, t_all[i:i + 1], nu_all[i:i + 1])[0] for i in range(n)])
            for name, f in groupings.items():
                r = f / g0 - 1.0
                k = int(np.argmax(np.abs(r)))
                rec[name] = {"max_abs_rel": float(np.max(np.abs(r))), "rows_gt_1e-3": int(np.sum(np.abs(r) > 1e-3)),
                             "rows_gt_1e-2": int(np.sum(np.abs(r) > 1e-2)), "worst_t_day": float(t_all[k]),
                             "worst_band": str(band_all[k])}
            rec["seconds"] = time.perf_counter() - t0
            results.append(rec)
            print(f"res={res_s} walker={w}: " + "  ".join(f"{k} {v['max_abs_rel']:.1e}" for k, v in rec.items()
                                                         if isinstance(v, dict)), flush=True)

    Path(args.out).write_text(json.dumps({"config": str(cfg), "runtime": runtime_info(),
                                          "unsorted_input": unsorted, "results": results}, indent=1))
    print("unsorted input:", unsorted)
    print("wrote", args.out)


if __name__ == "__main__":
    main()
