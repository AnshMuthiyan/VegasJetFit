#!/usr/bin/env python3
"""Forensic audit, section 18: likelihood-level comparison for GRB 090424
(no sampling; deterministic).

Evaluates, for the first K walkers of the lowest temperature of the seed file
run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz
(samples from the team's completed bandpass-verified Trotter run), with the
same observation file and model TOML as the team's run:
  * the predicted flux of every included row (models.model),
  * the log-likelihood (log_likelihood_fn),
  * the wall time of one likelihood.
Run once per (tree, environment, node count); ``compare`` mode tabulates.

Usage:
  python3 fit_level_090424.py run --config-dir <run_configs/bandpass_integration/090424_trotter> \
      --nodes 16 --walkers 20 --out <file.npz>      (jetfit of the tree on PYTHONPATH)
  python3 fit_level_090424.py compare --reference <npz> --others <npz> [...] --out <file.md>
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np


def run(args):
    from jetfit.ampy import Ampy
    from jetfit.mcmc.mcmc import log_likelihood_fn
    cfg = Path(args.config_dir)
    ampy = Ampy(cfg / "obs.csv", cfg / "model.toml", bandpass_integration="verified",
                bandpass_nodes=args.nodes)
    models, params = ampy.mcmc.models, ampy.mcmc.params
    seed = np.load(cfg / "initial_positions_long.npz")
    names = [str(n) for n in seed["parameter_names"]]
    fitting = [p.name for p in params.fitting]
    assert names == fitting, (names, fitting)
    thetas = seed["positions"][0][: args.walkers]
    fluxes, logl, times = [], [], []
    for theta in thetas:
        p = params.samples_to_dict(theta)
        start = time.perf_counter()
        ll = log_likelihood_fn(theta, params, models)
        times.append(time.perf_counter() - start)
        fluxes.append(models.model(p))
        logl.append(ll)
    integrated = np.zeros(models.obs.length, dtype=bool)
    spectral = np.asarray(models.obs.as_arrays.sflux_loc, bool)
    if models.bandpass_enabled:
        from jetfit.core.bandpass import get_bandpass
        for band in np.unique(models.obs.as_arrays.bands[spectral]):
            if get_bandpass(str(band)) is not None:
                integrated |= spectral & (models.obs.as_arrays.bands == band)
    settings = {k: str(getattr(models, k, "n/a")) for k in (
        "bandpass_mode", "bandpass_nodes", "bandpass_refine", "bandpass_interpolation",
        "bandpass_node_placement", "bandpass_selective")}
    np.savez(args.out, fluxes=np.array(fluxes), logl=np.array(logl), times=np.array(times),
             integrated=integrated, bands=np.asarray(models.obs.as_arrays.bands),
             settings=np.array(repr(settings)))
    print(f"{args.out}: {len(logl)} walkers, median {np.median(times):.3f} s/likelihood, settings {settings}")


def compare(args):
    ref = np.load(args.reference)
    lines = ["# GRB 090424 likelihood-level comparison", "",
             f"Reference: `{Path(args.reference).name}` ({ref['settings']}).",
             f"Walkers: {len(ref['logl'])}; integrated rows: {int(ref['integrated'].sum())} of {ref['integrated'].size}.", "",
             "| variant | settings | median s/lik | max |dF/F| integrated rows | median |dF/F| | max |dlnL| | median |dlnL| |",
             "|---|---|---:|---:|---:|---:|---:|"]
    integ = ref["integrated"]
    lines.append(f"| {Path(args.reference).stem} (reference) | | {np.median(ref['times']):.3f} | 0 | 0 | 0 | 0 |")
    for path in args.others:
        o = np.load(path)
        rel = np.abs(o["fluxes"][:, integ] / ref["fluxes"][:, integ] - 1)
        dl = np.abs(o["logl"] - ref["logl"])
        lines.append(f"| {Path(path).stem} | {o['settings']} | {np.median(o['times']):.3f} | {rel.max():.2e} | "
                     f"{np.median(rel):.2e} | {dl.max():.3e} | {np.median(dl):.3e} |")
    lines += ["", "Per-band maximum |dF/F| against the reference:", ""]
    bands = ref["bands"][integ]
    header = "| variant | " + " | ".join(sorted(set(bands))) + " |"
    lines += [header, "|---|" + "---:|" * len(set(bands))]
    for path in args.others:
        o = np.load(path)
        rel = np.abs(o["fluxes"][:, integ] / ref["fluxes"][:, integ] - 1)
        lines.append(f"| {Path(path).stem} | " + " | ".join(f"{rel[:, bands == b].max():.1e}" for b in sorted(set(bands))) + " |")
    Path(args.out).write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--config-dir", required=True)
    r.add_argument("--nodes", type=int, default=16)
    r.add_argument("--walkers", type=int, default=20)
    r.add_argument("--out", required=True)
    c = sub.add_parser("compare")
    c.add_argument("--reference", required=True)
    c.add_argument("--others", nargs="+", required=True)
    c.add_argument("--out", required=True)
    args = ap.parse_args()
    run(args) if args.cmd == "run" else compare(args)


if __name__ == "__main__":
    main()
