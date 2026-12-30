#!/usr/bin/env python3
"""Forensic audit, section 3: how absorbed are the bands that production
actually integrates, in the actual observation files, and what does a given
relative integration error mean for magnitudes and for the likelihood?

For every observation file jetfit/resources/grbs/<event>/<event>.csv and every
included spectral-flux row whose label has a bundled response, compute the
band-level transmitted fraction
    T = <F_nu x attenuation> / <F_nu>         (photon-weighted, F_nu ~ nu^-1)
with the dense reference integrator and production physics, under:
  igm        Inoue (2014) IGM only (no free parameters; zero for no-IGM configs)
  dust090424 Trotter dust with GRB 090424's posterior-median dust parameters
             (run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz)
  igm+dust   both
and report, per T bucket, the number of data points and their fractional
uncertainty sigma/F (ValueUpper / Value). A relative model error eps shifts
the magnitude by 1.0857 eps and a Gaussian residual by eps / (sigma/F).

Usage: python3 dataset_relevance.py --out-dir <dir>   (run inside a tree with jetfit importable)
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import tomllib
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "test"))
from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass  # noqa: E402
from jetfit.core.hydrogen_absorption import (  # noqa: E402
    LYMAN_ALPHA_ANGSTROM, LYMAN_LIMIT_ANGSTROM, _LYMAN_SERIES, hydrogen_transmission)
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation  # noqa: E402
from reference.dense_bandpass_reference import band_average, read_response  # noqa: E402

VERIFIED = ["uvw2", "uvm2", "uvw1", "uvot-u", "uvot-b", "uvot-v", "F775W", "F125W"]
BUCKETS = [(1e-2, np.inf, "T>=1e-2"), (1e-3, 1e-2, "1e-3<=T<1e-2"),
           (1e-4, 1e-3, "1e-4<=T<1e-3"), (0.0, 1e-4, "T<1e-4")]
# Conservative bound on new16's relative error per bucket = maximum measured
# against the reference in the convergence study (all studies) + the
# reference's own 16->32 self-check maximum in that bucket.
NEW16_MAX = {"T>=1e-2": 2.95e-4 + 1.94e-4, "1e-3<=T<1e-2": 3.27e-4 + 1.09e-4,
             "1e-4<=T<1e-3": 2.93e-4 + 2.34e-4, "T<1e-4": 2.93e-4 + 2.83e-3}


def redshift(event_dir):
    cfg = tomllib.loads((event_dir / "parameters.toml").read_text())
    for p in cfg.get("model", []):
        if p.get("name") == "z":
            return float(p["value"])
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    args.out_dir.mkdir(parents=True, exist_ok=True)

    pos = np.load(REPO / "run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz")
    names = [str(n) for n in pos["parameter_names"]]
    med = np.median(pos["positions"][0], axis=0)
    dust_keys = ["av_source_frame", "c2", "c4", "delta_c2_c1", "delta_c1", "delta_c2_rv", "delta_rv",
                 "delta_c2_bh", "delta_bh", "delta_x0", "delta_gamma"]
    dust = {k: float(med[names.index(k)]) for k in dust_keys}

    responses = {b: read_response(get_bandpass(b).source_file) for b in VERIFIED}
    pairs, points = {}, []
    for event_dir in sorted((REPO / "jetfit/resources/grbs").iterdir()):
        csv_path = event_dir / f"{event_dir.name}.csv"
        if not csv_path.exists() or not (event_dir / "parameters.toml").exists():
            continue
        z = redshift(event_dir)
        for rec in csv.DictReader(csv_path.open()):
            if rec.get("Filter") not in VERIFIED or rec.get("ValueType") != "Spectral Flux":
                continue
            if str(rec.get("Include", "1")).strip() in ("0", "0.0"):
                continue
            try:
                value, upper = float(rec["Value"]), float(rec["ValueUpper"] or "nan")
            except ValueError:
                continue
            points.append({"event": event_dir.name, "z": z, "band": rec["Filter"],
                           "frac_err": upper / value if value > 0 else float("nan")})
            pairs.setdefault((event_dir.name, rec["Filter"]), z)

    def T(band, z, igm, use_dust):
        breaks = [LYMAN_LIMIT_ANGSTROM * (1 + z), LYMAN_ALPHA_ANGSTROM * (1 + z),
                  (1 + z) * 1e4 / 10.97, (1 + z) * 1e4 / 0.3] + list(_LYMAN_SERIES[:, 0] * (1 + z))

        def f(wl, att):
            v = (C_ANGSTROM_PER_SECOND / wl) ** -1.0
            if att:
                if igm:
                    v = v * hydrogen_transmission(wl, z, igm_model="inoue2014", host_model="none")
                if use_dust:
                    v = v * trotter_source_attenuation((1 + z) * 1e4 / wl, dust)
            return v
        num = band_average(responses[band], lambda wl: f(wl, True), 16, breaks)
        den = band_average(responses[band], lambda wl: f(wl, False), 16, breaks)
        return num / den

    table = []
    for (event, band), z in sorted(pairs.items()):
        table.append({"event": event, "band": band, "z": z,
                      "T_igm": T(band, z, True, False), "T_dust090424": T(band, z, False, True),
                      "T_igm_dust": T(band, z, True, True),
                      "n_points": sum(1 for p in points if p["event"] == event and p["band"] == band)})
    with (args.out_dir / "dataset_transmission.csv").open("w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=list(table[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(table)
    lookup = {(t["event"], t["band"]): t for t in table}
    lines = ["# Dataset relevance of the transmission buckets", "",
             f"Dust parameters (090424 posterior medians): { {k: round(v, 3) for k, v in dust.items()} }", "",
             f"{len(points)} included spectral-flux points with a bundled response, {len(table)} event/band pairs.", ""]
    for col, label in (("T_igm", "Inoue IGM only"), ("T_dust090424", "090424 dust only"),
                       ("T_igm_dust", "Inoue IGM + 090424 dust")):
        lines += [f"## {label}", "", "| bucket | pairs | points | median sigma/F | min sigma/F | "
                  "new16 error bound | implied max |dmag| | implied max |residual shift| (sigma units) |",
                  "|---|---:|---:|---:|---:|---:|---:|---:|"]
        for lo, hi, name in BUCKETS:
            ps = [p for p in points if lo <= lookup[(p["event"], p["band"])][col] < hi]
            prs = [t for t in table if lo <= t[col] < hi]
            fe = np.array([p["frac_err"] for p in ps if np.isfinite(p["frac_err"])])
            eps = NEW16_MAX[name]
            if fe.size:
                lines.append(f"| {name} | {len(prs)} | {len(ps)} | {np.median(fe):.3f} | {fe.min():.4f} | "
                             f"{eps:.1e} | {1.0857 * eps:.1e} | {eps / fe.min():.3f} |")
            else:
                lines.append(f"| {name} | {len(prs)} | 0 | - | - | {eps:.1e} | {1.0857 * eps:.1e} | - |")
        lines.append("")
    lines += ["## Pairs with T < 1e-2 under any column", "",
              "| event | band | z | T igm | T dust | T igm+dust | points |", "|---|---|---:|---:|---:|---:|---:|"]
    for t in table:
        if min(t["T_igm"], t["T_dust090424"], t["T_igm_dust"]) < 1e-2:
            lines.append(f"| {t['event']} | {t['band']} | {t['z']} | {t['T_igm']:.2e} | {t['T_dust090424']:.2e} | "
                         f"{t['T_igm_dust']:.2e} | {t['n_points']} |")
    (args.out_dir / "dataset_relevance.md").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
