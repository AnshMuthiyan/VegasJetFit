#!/usr/bin/env python3
"""Forensic audit, section 1: re-run the EARLIER audit's worst cases under
  (a) the uploaded production code (old tree),
  (b) the modified production code with its documented defaults (clean env),
  (c) the modified code with the four legacy environment variables,
  (d) the modified code with the spectrum declared ``sharp = True``,
and compare each with the dense reference (test/reference/dense_bandpass_reference.py)
and with the earlier audit's own "truth" (the same production code evaluated
at every tabulated wavelength, i.e. NOT an independent reference).

Usage:
  python3 compare_worst_cases.py --old-tree <upload> --new-tree <modified> \
      --pythonpath-extra <stub dir or ''> --out-dir <dir>
Each production evaluation runs in a fresh subprocess with a minimal
environment (PATH, PYTHONPATH only, plus the legacy variables for (c)).
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
C_ANGSTROM = 2.99792458e18
LEGACY = {"JETFIT_BANDPASS_REFINE": "0", "JETFIT_BANDPASS_INTERPOLATION": "linear",
          "JETFIT_BANDPASS_NODE_PLACEMENT": "response", "JETFIT_BANDPASS_ARF_EDGES": "half"}


def run_production(tree, cases, tag, out_dir, extra_path, extra_env=None):
    cases_file = out_dir / f"cases_{tag}.json"
    out_file = out_dir / f"prod_{tag}.json"
    cases_file.write_text(json.dumps(cases))
    env = {"PATH": os.environ.get("PATH", "/usr/bin:/bin"),
           "PYTHONPATH": os.pathsep.join(p for p in (str(tree), extra_path) if p)}
    env.update(extra_env or {})
    subprocess.run([sys.executable, "-W", "ignore", str(HERE / "production_cases.py"),
                    "--repo", str(tree), "--cases", str(cases_file), "--out", str(out_file)],
                   env=env, check=True)
    return json.loads(out_file.read_text())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-tree", type=Path, required=True)
    ap.add_argument("--new-tree", type=Path, required=True)
    ap.add_argument("--pythonpath-extra", default="")
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    sys.path.insert(0, str(args.new_tree / "test"))
    sys.path.insert(0, str(args.new_tree))
    if args.pythonpath_extra:
        sys.path.insert(0, args.pythonpath_extra)
    from reference.dense_bandpass_reference import band_average, read_response
    from jetfit.core.bandpass import get_bandpass
    sys.path.insert(0, str(HERE))
    from production_cases import kinked_sa, white_like

    responses = {"white_like": ("points",) + white_like()}
    for b in ("uvw1", "uvw2", "uvm2", "uvot-u", "uvot-b", "uvot-v"):
        responses[b] = read_response(get_bandpass(b).source_file)

    def reference(band, peak, subdivisions=16):
        return band_average(responses[band], lambda wl: kinked_sa(C_ANGSTROM / wl, peak),
                            subdivisions, [peak])

    # ---- step 1: peak sweep, as in the earlier audit (16 nodes), old code ----
    sweep = []
    for band in responses:
        support = responses[band][1]
        lo, hi = float(np.min(support)), float(np.max(responses[band][2] if band != "white_like" and responses[band][0] == "bins" else support))
        for peak in np.arange(1700.0, 7950.0, 25.0):
            if lo + 50 < peak < hi - 50:
                for nodes in (16, 0):
                    sweep.append({"band": band, "spectrum": "kinked_sa", "brk": float(peak),
                                  "p": 2.5, "nodes": nodes})
    old = run_production(args.old_tree, sweep, "sweep_old", args.out_dir, args.pythonpath_extra)
    table = {}
    for r in old:
        table.setdefault((r["band"], r["brk"]), {})[r["nodes"]] = r["value"]
    rows = []
    for (band, peak), v in table.items():
        ref = reference(band, peak)
        rows.append({"band": band, "peak": peak, "old16": v[16], "oldfull": v[0], "ref": ref,
                     "err_old16_vs_ref": v[16] / ref - 1, "err_old16_vs_oldfull": v[16] / v[0] - 1,
                     "err_oldfull_vs_ref": v[0] / ref - 1})
    (args.out_dir / "sweep_old.json").write_text(json.dumps(rows, indent=1))

    # ---- step 2: worst peak per band (by the earlier metric), all variants ----
    worst = {}
    for r in rows:
        if abs(r["err_old16_vs_oldfull"]) > abs(worst.get(r["band"], {"err_old16_vs_oldfull": 0})["err_old16_vs_oldfull"]):
            worst[r["band"]] = r
    detail = []
    for band, r in worst.items():
        for nodes in (3, 4, 5, 6, 16, 0):
            for declare in (False, True):
                detail.append({"band": band, "spectrum": "kinked_sa", "brk": r["peak"], "p": 2.5,
                               "nodes": nodes, "declare": declare})
    variants = {
        "old": run_production(args.old_tree, [d for d in detail if not d["declare"]], "old",
                              args.out_dir, args.pythonpath_extra),
        "new_default": run_production(args.new_tree, detail, "new", args.out_dir, args.pythonpath_extra),
        "new_legacy_env": run_production(args.new_tree, [d for d in detail if not d["declare"]],
                                         "legacy", args.out_dir, args.pythonpath_extra, LEGACY),
    }
    out = []
    for d in detail:
        key = (d["band"], d["brk"], d["nodes"], d["declare"])
        ref = reference(d["band"], d["brk"])
        ref32 = reference(d["band"], d["brk"], 32)
        row = {"band": d["band"], "peak_A": d["brk"], "nodes": d["nodes"] or "full",
               "declared_sharp": d["declare"], "reference": ref, "reference_16_vs_32": ref / ref32 - 1}
        for name, vals in variants.items():
            match = [v for v in vals if (v["band"], v["brk"], v["nodes"], v.get("declare", False)) == key]
            if match:
                row[name] = match[0]["value"]
                row[f"err_{name}"] = match[0]["value"] / ref - 1
                row[f"settings_{name}"] = match[0]["settings"]
        out.append(row)
    (args.out_dir / "worst_cases.json").write_text(json.dumps(out, indent=1))

    lines = ["# Earlier worst cases re-run: old production, new production, dense reference", "",
             "Spectrum: the earlier audit's kinked self-absorption turnover (nu^2.5 below the "
             "peak, nu^-0.75 above; p = 2.5). Peak position: the worst found by the earlier "
             "audit's metric (16-node vs full-grid production) in a 25 A sweep with the uploaded code.",
             "", "err = production / dense reference - 1.", "",
             "| band | peak A | nodes | declared sharp | reference | ref 16 vs 32 | old (upload) | new default | new + legacy env |",
             "|---|---:|---:|---|---:|---:|---:|---:|---:|"]
    for r in out:
        fmt = lambda k: f"{100 * r[k]:+.3f}%" if k in r else "n/a"
        lines.append(f"| {r['band']} | {r['peak_A']:.0f} | {r['nodes']} | {r['declared_sharp']} | "
                     f"{r['reference']:.6e} | {r['reference_16_vs_32']:+.1e} | {fmt('err_old')} | "
                     f"{fmt('err_new_default')} | {fmt('err_new_legacy_env')} |")
    lines += ["", "## Peak sweep with the uploaded code (16 nodes)", "",
              "| band | peaks | max |old16/ref-1| | max |old16/oldfull-1| (earlier metric) | max |oldfull/ref-1| |",
              "|---|---:|---:|---:|---:|"]
    for band in responses:
        b = [r for r in rows if r["band"] == band]
        if b:
            lines.append(f"| {band} | {len(b)} | {max(abs(r['err_old16_vs_ref']) for r in b):.3%} | "
                         f"{max(abs(r['err_old16_vs_oldfull']) for r in b):.3%} | "
                         f"{max(abs(r['err_oldfull_vs_ref']) for r in b):.3%} |")
    (args.out_dir / "worst_cases.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
