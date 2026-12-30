#!/usr/bin/env python3
"""End-to-end attenuation + bandpass validation on the actual GRB sample.

For each representative event (real observations, real configuration, real
model path, repaired VegasAfterglow where the model uses it) evaluate, at one
existing initialization (saved seed / campaign initial positions / prior
initial guess when no saved position exists):

  mono         bandpass integration off, generic labels monochromatic (legacy)
  integ        integrate-all, canonical generic-label policy, hydrogen as configured
  selective    selective x = 3.3 um^-1 shortcut
  igm_inoue    integ + Inoue (2014) IGM
  igm_trotter  integ + Trotter (2011) continuous central-relation IGM
  igm_host     integ + Inoue IGM + Trotter host DLA (log N_HI = 21)
  no_dust      integ with every source-frame dust parameter set to zero
  dense_ref    igm_inoue at full response resolution (no node compression)

Records lnL, the per-band model change relative to ``integ``, the numerical
error of the compressed integral vs the dense reference, runtime, and the
production preflight verdict for the igm_inoue configuration.

  python scripts/production/e2e_validation.py --out reports/production/e2e_validation.json [--events 090424 220101A]
"""
from __future__ import annotations

import argparse
import copy
import json
import sys
import time
import tomllib
import warnings
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from jetfit.ampy import Ampy  # noqa: E402
from jetfit.core.preflight import PreflightError, run_preflight  # noqa: E402
from jetfit.core.runtime import provenance  # noqa: E402
from jetfit.mcmc.mcmc import log_likelihood_fn  # noqa: E402

SY = ROOT / "campaigns/sycamore_3model_vegas208/cases"
GR = ROOT / "jetfit/resources/grbs"
BI = ROOT / "run_configs/bandpass_integration/090424_trotter"
EVENTS = {
    # event: (obs, toml, seed file or None, purpose)
    "090424": (BI / "obs.csv", BI / "model.toml", BI / "initial_positions_long.npz",
               "original time-grid case; VEGAS Dylan model, Trotter dust"),
    "111228A": (SY / "111228A/powerlaw/obs.csv", SY / "111228A/powerlaw/model.toml",
                SY / "111228A/powerlaw/initial_positions.npy", "largest historical time-grid shift; VEGAS 2.0.8"),
    "050922C": (SY / "050922C/powerlaw/obs.csv", SY / "050922C/powerlaw/model.toml",
                SY / "050922C/powerlaw/initial_positions.npy", "z=2.2, Cousins-only optical; VEGAS 2.0.8"),
    "140506A": (SY / "140506A/powerlaw/obs.csv", SY / "140506A/powerlaw/model.toml",
                SY / "140506A/powerlaw/initial_positions.npy", "strong UV attenuation, Lyman limit in UVOT bands"),
    "220101A": (GR / "220101A/220101A.csv", GR / "220101A/parameters.toml", None,
                "z=4.6: optical bands across Ly-alpha; FireballModel"),
    "220101A_hst": (GR / "220101A/220101A_hst_corrected_20261224.csv", GR / "220101A/parameters.toml", None,
                    "z=4.6 with the two HST rows under F775W/F125W instead of generic i/J duplicates"),
    "210905A": (GR / "210905A/210905A.csv", GR / "210905A/parameters.toml", None,
                "z=6.3: optical absorbed, NIR integration; FireballModel"),
    "250129A": (GR / "250129A/250129A.csv", GR / "250129A/parameters_migrated_20261224.toml", None,
                "z=2.15: UVOT across Lyman limit, many generic bands; FireballModel (migrated config)"),
    "160131A": (GR / "160131A/160131A.csv", GR / "160131A/parameters.toml", None,
                "historical time-grid case; FireballModel config (no VEGAS config in repo)"),
}


def load_theta(seed, params):
    if seed is None:
        return np.array([p.prior.initial_guess if getattr(p.prior, "initial_guess", None) is not None
                         else 0.5 * (p.prior.lower + p.prior.upper) for p in params.fitting]), "prior_initial_guess"
    arr = np.load(seed)
    arr = arr["positions"] if hasattr(arr, "files") else arr
    return np.asarray(arr).reshape(-1, len(params.fitting))[0], f"{seed.name}[0,0]"


def config_with(toml_path, igm=None, host=None):
    cfg = tomllib.loads(Path(toml_path).read_text())
    if igm is not None:
        cfg["igm_absorption_model"] = igm
    if host is not None:
        cfg["host_hi_absorption_model"] = host
        cfg.setdefault("absorption", []).append({"name": "nhi_host", "scale": "log", "value": 21.0})
    return cfg


def build(obs, toml, *, bandpass="verified", policy="canonical", nodes=16, igm=None, host=None):
    from jetfit.mcmc.parameters import Parameters
    params = Parameters.from_toml(config_with(toml, igm, host))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = Ampy(obs, params, bandpass_integration=bandpass, bandpass_nodes=nodes,
                 generic_filter_policy=policy)
    return a


def evaluate(a, theta, selective=False, zero_dust=False):
    m, p = a.mcmc.models, a.mcmc.params
    m.bandpass_selective = bool(selective)
    th = np.array(theta, float)
    if zero_dust:
        dust = ("av_source_frame", "ebv_source_frame")
        for q in p.fixed:
            if q.name in dust:
                q.value = 0.0
        for i, q in enumerate(p.fitting):
            if q.name in dust:
                th[i] = -10.0 if str(getattr(q, "scale", "linear")) == "log" else 0.0
    t0 = time.perf_counter()
    flux = np.asarray(m.model(p.samples_to_dict(th)), float)
    dt = time.perf_counter() - t0
    ll = float(log_likelihood_fn(th, p, m))
    return ll, flux, dt


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--events", nargs="*", default=list(EVENTS))
    args = ap.parse_args()
    out = {"provenance": provenance(), "events": {}}
    if args.out.exists():   # add to / refresh an earlier run
        out["events"] = json.loads(args.out.read_text()).get("events", {})
    for event in args.events:
        obs, toml, seed, purpose = EVENTS[event]
        rec = {"purpose": purpose, "obs": str(obs.relative_to(ROOT)), "config": str(toml.relative_to(ROOT))}
        base = build(obs, toml)
        p = base.mcmc.params
        theta, origin = load_theta(seed, p)
        rec["parameter_point"] = origin
        rec["model"] = str(p.model)
        z = next((q.value for q in p.all if q.name == "z"), None)
        rec["z"] = z
        arr = base.mcmc.models.obs.as_arrays
        bands = np.asarray(arr.bands)
        spectral = np.asarray(arr.sflux_loc, bool)
        variants = {
            "mono": dict(bandpass="none", policy="none"),
            "integ": dict(),
            "selective": dict(selective=True),
            "igm_inoue": dict(igm="inoue2014"),
            "igm_trotter": dict(igm="trotter2011"),
            "igm_host": dict(igm="inoue2014", host="trotter2011"),
            "no_dust": dict(zero_dust=True),
            "dense_ref": dict(igm="inoue2014", nodes=0),
        }
        results, fluxes = {}, {}
        for name, v in variants.items():
            v = dict(v)
            sel, zd = v.pop("selective", False), v.pop("zero_dust", False)
            try:
                a = build(obs, toml, **v)
                ll, flux, dt = evaluate(a, theta, selective=sel, zero_dust=zd)
                results[name] = {"lnL": ll, "model_seconds": dt,
                                 "finite": bool(flux.size == spectral.size and np.all(np.isfinite(flux)))}
                if not results[name]["finite"]:
                    try:
                        m = a.mcmc.models
                        m.afg_model(**a.mcmc.params.samples_to_dict(np.asarray(theta, float))["model"], **m.afg_kw)
                    except Exception as exc:  # report why the model is unusable
                        results[name]["model_error"] = f"{type(exc).__name__}: {exc}"
                fluxes[name] = flux
                if name == "igm_inoue":
                    try:
                        rep = run_preflight(a.mcmc.models, a.mcmc.params, mode="production",
                                            reference_theta=theta)
                        results[name]["production_preflight"] = {"verdict": rep["run_class"],
                                                                 "warnings": rep["warnings"]}
                    except PreflightError as exc:
                        results[name]["production_preflight"] = {"verdict": "refused", "errors": str(exc)}
                    results[name]["band_treatment"] = a.mcmc.models.bandpass_treatment(z)
            except Exception as exc:
                results[name] = {"error": f"{type(exc).__name__}: {exc}"}
            print(event, name, {k: (round(x, 3) if isinstance(x, float) else x)
                                for k, x in results[name].items() if k in ("lnL", "model_seconds", "error")},
                  flush=True)
        ref = fluxes.get("integ")
        per_band = {}
        for b in np.unique(bands[spectral]):
            s = spectral & (bands == b)
            row = {}
            for name in ("mono", "selective", "igm_inoue", "igm_trotter", "igm_host", "no_dust"):
                if name in fluxes and ref is not None and fluxes[name].size == ref.size == spectral.size:
                    r = fluxes[name][s] / ref[s]
                    row[f"{name}_over_integ"] = [float(np.min(r)), float(np.median(r)), float(np.max(r))]
            if ("dense_ref" in fluxes and "igm_inoue" in fluxes
                    and fluxes["dense_ref"].size == fluxes["igm_inoue"].size == spectral.size):
                d = fluxes["igm_inoue"][s] - fluxes["dense_ref"][s]
                row["compressed_vs_dense_max_rel"] = float(np.max(np.abs(d / fluxes["dense_ref"][s])))
                row["compressed_vs_dense_max_abs_mJy"] = float(np.max(np.abs(d)))
            per_band[str(b)] = row
        rec["variants"] = results
        rec["per_band"] = per_band
        out["events"][event] = rec
        args.out.parent.mkdir(parents=True, exist_ok=True)
        args.out.write_text(json.dumps(out, indent=1, default=str))
    print("wrote", args.out)


if __name__ == "__main__":
    main()
