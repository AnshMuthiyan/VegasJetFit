#!/usr/bin/env python3
"""Forensic audit, section 6: independent re-derivation of the x = 3.3 um^-1
decision for every GRB / verified-response pair, under several definitions of
"crosses", WITHOUT choosing one.

Independent of production: reads the raw response files with the dense
reference's reader (test/reference/dense_bandpass_reference.read_response),
not jetfit.core.bandpass; computes x = (1 + z) / lambda[um] itself.
Also re-checks the x_nominal and lambda_at_x3.3 columns of the criterion
tables for EVERY row (generic labels included) from z and the nominal wavelength.

Definitions compared (each is a candidate reading of "crosses"):
  D1 full support      any response > 0 at x >= 3.3
  D2a support >= 1e-3 of peak response at x >= 3.3
  D2b support >= 1e-2 of peak response at x >= 3.3
  D3 weighted          photon-weight fraction at x >= 3.3 (reported; with
                       example thresholds 1e-3 and 1e-2 for the consequences)
Photon weight per ARF bin = A * dlambda / lambda (bin average, full bin width);
per SVO point = R * trapezoid cell / lambda.

Usage: python3 crossing_definitions.py --tables <criterion_table.csv> [...] --out-dir <dir>
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "test"))
from reference.dense_bandpass_reference import read_response  # noqa: E402

FILES = {
    "uvw2": "swuw2_20041120v105.arf", "uvm2": "swum2_20041120v105.arf",
    "uvw1": "swuw1_20041120v106.arf", "uvot-u": "swuuu_20041120v104.arf",
    "uvot-b": "swubb_20041120v104.arf", "uvot-v": "swuvv_20041120v104.arf",
    "F775W": "HST_WFC3_UVIS2_F775W.xml", "F125W": "HST_WFC3_IR_F125W.xml",
}


def find(name):
    hits = list((REPO / "jetfit" / "resources").rglob(name))
    if len(hits) != 1:
        raise FileNotFoundError(f"{name}: {hits}")
    return hits[0]


def curve(label):
    resp = read_response(find(FILES[label]))
    if resp[0] == "bins":
        _, lo, hi, a = resp
        wl = 0.5 * (lo + hi)
        weight = a * (hi - lo) / wl
        return wl, a, weight
    _, wl, r = resp
    cell = np.empty_like(wl)
    cell[1:-1] = 0.5 * (wl[2:] - wl[:-2])
    cell[0] = 0.5 * (wl[1] - wl[0])
    cell[-1] = 0.5 * (wl[-1] - wl[-2])
    return wl, r, r * cell / wl


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", nargs="+", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    curves = {k: curve(k) for k in FILES}
    summary = {}
    for table in args.tables:
        rows = list(csv.DictReader(table.open()))
        bad_x = []
        for r in rows:
            try:
                z, lam = float(r["z"]), float(r["nominal_lambda_um"])
            except ValueError:
                continue
            x = (1 + z) / lam
            l33 = (1 + z) / 3.3
            if abs(x - float(r["x_nominal"])) > 1.5e-3 or abs(l33 - float(r["lambda_at_x3.3_um"])) > 1.5e-4:
                bad_x.append((r["event"], r["filter"], x, r["x_nominal"], l33, r["lambda_at_x3.3_um"]))
        out = []
        for r in rows:
            if r["filter"] not in FILES:
                continue
            z = float(r["z"])
            wl, resp, w = curves[r["filter"]]
            x = (1 + z) * 1e4 / wl
            beyond = x >= 3.3
            peak = resp.max()
            f = float(w[beyond].sum() / w.sum())
            out.append({
                "event": r["event"], "z": z, "filter": r["filter"],
                "lambda_3p3_A": round((1 + z) / 3.3 * 1e4, 1),
                "blue_edge_nonzero_A": float(wl[resp > 0].min()),
                "blue_edge_1e-3peak_A": float(wl[resp >= 1e-3 * peak].min()),
                "blue_edge_1e-2peak_A": float(wl[resp >= 1e-2 * peak].min()),
                "D1_any_support": bool(np.any(beyond & (resp > 0))),
                "D2a_support_1e-3_peak": bool(np.any(beyond & (resp >= 1e-3 * peak))),
                "D2b_support_1e-2_peak": bool(np.any(beyond & (resp >= 1e-2 * peak))),
                "f_beyond_weighted": f, "f_below_weighted": 1 - f,
                "table_f_beyond": float(r["f_beyond"]),
            })
        name = table.parent.name if table.parent.name != "2026_09_25_filter_integration_verification" else "campaign"
        with (args.out_dir / f"crossing_definitions_{name}.csv").open("w", newline="") as h:
            wr = csv.DictWriter(h, fieldnames=list(out[0]), lineterminator="\n")
            wr.writeheader()
            wr.writerows(out)
        n = len(out)
        summary[name] = {
            "rows_checked_for_x_formula": len(rows), "x_formula_mismatches": bad_x,
            "verified_pairs": n,
            "D1": sum(o["D1_any_support"] for o in out),
            "D2a": sum(o["D2a_support_1e-3_peak"] for o in out),
            "D2b": sum(o["D2b_support_1e-2_peak"] for o in out),
            "D3_f>0": sum(o["f_beyond_weighted"] > 0 for o in out),
            "D3_f>=1e-3": sum(o["f_beyond_weighted"] >= 1e-3 for o in out),
            "D3_f>=1e-2": sum(o["f_beyond_weighted"] >= 1e-2 for o in out),
            "D3_f>=0.5": sum(o["f_beyond_weighted"] >= 0.5 for o in out),
            "max_abs_diff_vs_table_f": max(abs(o["f_beyond_weighted"] - o["table_f_beyond"]) for o in out),
            "pairs_that_differ_between_definitions": [
                (o["event"], o["filter"], o["z"], o["f_beyond_weighted"], o["D2a_support_1e-3_peak"], o["D2b_support_1e-2_peak"])
                for o in out
                if len({o["D1_any_support"], o["D2a_support_1e-3_peak"], o["D2b_support_1e-2_peak"],
                        o["f_beyond_weighted"] >= 1e-3, o["f_beyond_weighted"] >= 1e-2}) > 1],
        }
    (args.out_dir / "crossing_definitions_summary.json").write_text(json.dumps(summary, indent=1))
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
