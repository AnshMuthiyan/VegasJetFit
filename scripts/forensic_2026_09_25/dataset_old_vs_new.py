#!/usr/bin/env python3
"""Forensic audit, sections 1 and 3: old vs new production on the ACTUAL
event/band pairs (every observation file with a bundled-response label, plus
the campaign's 220101A HST pairs), against the dense reference.

Spectrum: production SpectralFluxModel power law (p = 2.174, 090424's posterior
median). Attenuation configurations:
  dust     Trotter source dust with 090424's posterior-median parameters, no H I
           (how the repository's run configurations are set: igm/host = none)
  igm+dust the same plus Inoue (2014) IGM
Old = uploaded tree, new = modified tree with a clean environment.

Usage: python3 dataset_old_vs_new.py --old-tree <upload> --new-tree <modified> \
          --pythonpath-extra <stubs or ''> --transmission <dataset_transmission.csv> --out-dir <dir>
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare_worst_cases import run_production  # noqa: E402

P_INDEX = 2.174


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-tree", type=Path, required=True)
    ap.add_argument("--new-tree", type=Path, required=True)
    ap.add_argument("--pythonpath-extra", default="")
    ap.add_argument("--transmission", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for p in (args.pythonpath_extra, str(args.new_tree), str(args.new_tree / "test")):
        if p:
            sys.path.insert(0, p)
    from reference.dense_bandpass_reference import band_average, read_response
    from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass
    from jetfit.core.hydrogen_absorption import (LYMAN_ALPHA_ANGSTROM, LYMAN_LIMIT_ANGSTROM,
                                                 _LYMAN_SERIES, hydrogen_transmission)
    from jetfit.mcmc.trotter_extinction import trotter_source_attenuation
    from jetfit.models.base import SpectralFluxModel

    pos = np.load(args.new_tree / "run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz")
    names = [str(n) for n in pos["parameter_names"]]
    med = np.median(pos["positions"][0], axis=0)
    dust = {k: float(med[names.index(k)]) for k in
            ["av_source_frame", "c2", "c4", "delta_c2_c1", "delta_c1", "delta_c2_rv", "delta_rv",
             "delta_c2_bh", "delta_bh", "delta_x0", "delta_gamma"]}

    pairs = [(r["event"], r["band"], float(r["z"])) for r in csv.DictReader(args.transmission.open())]
    pairs += [("220101A (campaign labels)", "F775W", 4.61), ("220101A (campaign labels)", "F125W", 4.61)]
    cases = []
    for event, band, z in pairs:
        for igm in ("none", "inoue2014"):
            cases.append({"event": event, "band": band, "z": z, "igm": igm, "spectrum": "gs02:powerlaw",
                          "p": P_INDEX, "nodes": 16, "declare": False, "dust_params": dust})
    old = run_production(args.old_tree, cases, "dataset_old", args.out_dir, args.pythonpath_extra)
    new = run_production(args.new_tree, cases, "dataset_new", args.out_dir, args.pythonpath_extra)

    def reference(band, z, igm):
        resp = read_response(get_bandpass(band).source_file)
        breaks = [(1 + z) * 1e4 / 10.97, (1 + z) * 1e4 / 0.3]
        if igm != "none":
            breaks += [LYMAN_LIMIT_ANGSTROM * (1 + z), LYMAN_ALPHA_ANGSTROM * (1 + z)] + list(_LYMAN_SERIES[:, 0] * (1 + z))

        def f(wl):
            nu = C_ANGSTROM_PER_SECOND / wl
            n = nu.size
            v = SpectralFluxModel(nu_m=np.full(n, 1e9), nu_c=np.full(n, 1e22), f_peak=np.ones(n),
                                  p=P_INDEX, k=0.0).evaluate(nu, False, None)
            v = v * trotter_source_attenuation((1 + z) * 1e4 / wl, dust)
            if igm != "none":
                v = v * hydrogen_transmission(wl, z, igm_model=igm, host_model="none")
            return v
        return band_average(resp, f, 16, breaks), band_average(resp, f, 32, breaks)

    rows = []
    for c, o, n in zip(cases, old, new):
        ref, ref32 = reference(c["band"], c["z"], c["igm"])
        rows.append({"event": c["event"], "band": c["band"], "z": c["z"], "igm": c["igm"],
                     "ref": ref, "ref_16_vs_32": ref / ref32 - 1,
                     "err_old": o["value"] / ref - 1, "err_new": n["value"] / ref - 1})
    (args.out_dir / "dataset_old_vs_new.json").write_text(json.dumps(rows, indent=1))
    lines = ["# Old vs new production on the actual event/band pairs", "",
             f"Spectrum: SpectralFluxModel power law, p = {P_INDEX}. Dust: 090424 posterior medians "
             f"(A_V = {dust['av_source_frame']:.3f}). err = production / reference - 1.", "",
             "| event | band | z | IGM | err old | err new | ref 16 vs 32 |", "|---|---|---:|---|---:|---:|---:|"]
    for r in sorted(rows, key=lambda r: -abs(r["err_old"])):
        lines.append(f"| {r['event']} | {r['band']} | {r['z']} | {r['igm']} | {100 * r['err_old']:+.3f}% | "
                     f"{100 * r['err_new']:+.4f}% | {r['ref_16_vs_32']:+.1e} |")
    for igm in ("none", "inoue2014"):
        sub = [r for r in rows if r["igm"] == igm]
        lines.append("")
        lines.append(f"IGM {igm}: {len(sub)} pairs; old max |err| {max(abs(r['err_old']) for r in sub):.3%} "
                     f"({sum(abs(r['err_old']) > 1e-3 for r in sub)} above 0.1%); new max |err| "
                     f"{max(abs(r['err_new']) for r in sub):.4%} ({sum(abs(r['err_new']) > 1e-3 for r in sub)} above 0.1%).")
    (args.out_dir / "dataset_old_vs_new.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[-4:]))


if __name__ == "__main__":
    main()
