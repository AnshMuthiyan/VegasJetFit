#!/usr/bin/env python3
"""Forensic audit, sections 1 and 5: restore the earlier audit's worst case
(an intrinsic spectrum with a HARD kink that production is NOT told about) to
the convergence harness, on every bundled real curve and the synthetic
UVOT-White-like band, and compare old and new production (16 nodes, clean
environment) with the dense reference.

Spectra (none declares ``sharp``):
  kinked_sa            earlier audit's nu^2.5 / nu^-0.75 turnover
  gs02sharp:<family>   production SpectralFluxModel.evaluate_sharp
                       (self_absorption, cooling_break, num_peak)

Usage:
  python3 restored_kinked_sweep.py --old-tree <upload> --new-tree <modified> \
      --pythonpath-extra <stubs or ''> --out-dir <dir>
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare_worst_cases import run_production  # noqa: E402

C_ANGSTROM = 2.99792458e18
BANDS = ["white_like", "uvw2", "uvm2", "uvw1", "uvot-u", "uvot-b", "uvot-v", "F775W", "F125W"]
SPECTRA = ["kinked_sa", "gs02sharp:self_absorption", "gs02sharp:cooling_break", "gs02sharp:num_peak"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-tree", type=Path, required=True)
    ap.add_argument("--new-tree", type=Path, required=True)
    ap.add_argument("--pythonpath-extra", default="")
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--points", type=int, default=60)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for p in (args.pythonpath_extra, str(args.new_tree), str(args.new_tree / "test")):
        if p:
            sys.path.insert(0, p)
    from reference.dense_bandpass_reference import band_average, read_response
    from jetfit.core.bandpass import get_bandpass
    from jetfit.models.base import SpectralFluxModel
    from production_cases import kinked_sa, white_like

    responses = {"white_like": ("points",) + white_like()}
    ranges = {"white_like": (1700.0, 7900.0)}
    for b in BANDS[1:]:
        responses[b] = read_response(get_bandpass(b).source_file)
        wl, w = get_bandpass(b).photon_quadrature(None)
        c = np.cumsum(w)
        ranges[b] = (wl[np.searchsorted(c, 0.005)], wl[np.searchsorted(c, 0.995)])

    def spectrum(kind, brk_angstrom):
        if kind == "kinked_sa":
            return lambda wl: kinked_sa(C_ANGSTROM / wl, brk_angstrom)
        fam = kind.split(":")[1]
        nu_b = C_ANGSTROM / brk_angstrom

        def f(wl):
            nu = C_ANGSTROM / wl
            n = nu.size
            nm, nc, na = {"cooling_break": (1e9, nu_b, None), "num_peak": (nu_b, 1e22, None),
                          "self_absorption": (1e9, 1e22, nu_b)}[fam]
            kw = dict(nu_m=np.full(n, nm), nu_c=np.full(n, nc), f_peak=np.ones(n), p=2.3, k=0.0)
            if na is not None:
                kw["nu_a"] = np.full(n, na)
            return SpectralFluxModel(**kw).evaluate_sharp(nu)
        return f

    cases = []
    for band in BANDS:
        lo, hi = ranges[band]
        for brk in np.geomspace(lo, hi, args.points):
            for kind in SPECTRA:
                brk_value = float(brk) if kind == "kinked_sa" else float(C_ANGSTROM / brk)
                cases.append({"band": band, "spectrum": kind, "brk": brk_value, "p": 2.5 if kind == "kinked_sa" else 2.3,
                              "nodes": 16, "declare": False, "brk_angstrom": float(brk)})
    old = run_production(args.old_tree, cases, "restored_old", args.out_dir, args.pythonpath_extra)
    new = run_production(args.new_tree, cases, "restored_new", args.out_dir, args.pythonpath_extra)
    rows = []
    for c, o, n in zip(cases, old, new):
        ref = band_average(responses[c["band"]], spectrum(c["spectrum"], c["brk_angstrom"]), 16,
                           [c["brk_angstrom"]])
        rows.append({**c, "ref": ref, "err_old": o["value"] / ref - 1, "err_new": n["value"] / ref - 1})
    (args.out_dir / "restored_kinked_sweep.json").write_text(json.dumps(rows, indent=1))
    lines = ["# Restored worst case: undeclared kinked spectra, 16 nodes, clean environment", "",
             f"{args.points} break positions per band and spectrum, spanning the central 99% of each band's photon weight.",
             "err = production / dense reference - 1. Target 0.1%.", "",
             "| band | spectrum | max |err| old | max |err| new | new cases > 0.1% |", "|---|---|---:|---:|---:|"]
    for band in BANDS:
        for kind in SPECTRA:
            b = [r for r in rows if r["band"] == band and r["spectrum"] == kind]
            eo = max(abs(r["err_old"]) for r in b)
            en = max(abs(r["err_new"]) for r in b)
            lines.append(f"| {band} | {kind} | {eo:.3%} | {en:.3%} | {sum(abs(r['err_new']) > 1e-3 for r in b)}/{len(b)} |")
    real = [r for r in rows if r["band"] != "white_like"]
    lines += ["", f"All real curves: new max |err| {max(abs(r['err_new']) for r in real):.3%}; "
              f"{sum(abs(r['err_new']) > 1e-3 for r in real)}/{len(real)} cases above 0.1% "
              f"(old: {sum(abs(r['err_old']) > 1e-3 for r in real)}/{len(real)})."]
    (args.out_dir / "restored_kinked_sweep.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
