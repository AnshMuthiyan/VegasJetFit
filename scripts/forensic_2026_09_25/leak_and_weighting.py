#!/usr/bin/env python3
"""Forensic audit, sections 4/D and 13: two configuration-level effects on the
ACTUAL event/band pairs, computed with the dense reference integrator.

1. Far-UV "leak": the Trotter dust law is unity outside 0.3 < x < 10.97 um^-1
   (rest 912 A), and both H I models default to 'none'. For each pair:
     f_LL        photon-weight fraction of the band at rest lambda < 911.8 A
     leak_share  fraction of the band's dust-attenuated flux that comes from
                 rest lambda < 911.8 A, with GRB 090424's posterior-median dust
                 (what a dust-only configuration lets through there)
2. Weighting convention: photon-counting AB mean (repository, w ~ R dlambda/lambda)
   vs Trotter (2011) Eq. 3.47 (sum of F_nu f_n(nu) on an even grid in nu, i.e.
   w ~ R dnu ~ R dlambda/lambda^2), for the same dust-attenuated power law.

Usage: python3 leak_and_weighting.py --transmission <dataset_transmission.csv> --out <file.md>
       (run inside a tree with jetfit importable; spectrum p = 2.174)
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "test"))
from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass  # noqa: E402
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation  # noqa: E402
from reference.dense_bandpass_reference import band_average, read_response  # noqa: E402

LL = 911.8


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--transmission", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    pos = np.load(REPO / "run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz")
    names = [str(n) for n in pos["parameter_names"]]
    med = np.median(pos["positions"][0], axis=0)
    dust = {k: float(med[names.index(k)]) for k in
            ["av_source_frame", "c2", "c4", "delta_c2_c1", "delta_c1", "delta_c2_rv", "delta_rv",
             "delta_c2_bh", "delta_bh", "delta_x0", "delta_gamma"]}
    pairs = [(r["event"], r["band"], float(r["z"])) for r in csv.DictReader(args.transmission.open())]
    pairs += [("220101A (campaign labels)", "F775W", 4.61), ("220101A (campaign labels)", "F125W", 4.61)]
    lines = ["# Far-UV leak and weighting convention on the actual event/band pairs", "",
             f"Dust: 090424 posterior medians (A_V = {dust['av_source_frame']:.3f}); F_nu ~ nu^-0.587 (p = 2.174).", "",
             "| event | band | z | rest 912 A observed at | f_LL (photon weight) | leak share of dust-attenuated flux | "
             "Eq. 3.47 / photon mean - 1 (no dust) | same, with dust |",
             "|---|---|---:|---:|---:|---:|---:|---:|"]
    for event, band, z in pairs:
        resp = read_response(get_bandpass(band).source_file)
        edge = LL * (1 + z)
        brk = [edge, (1 + z) * 1e4 / 0.3]
        base = lambda wl: (C_ANGSTROM_PER_SECOND / wl) ** (-(2.174 - 1) / 2)
        att = lambda wl: trotter_source_attenuation((1 + z) * 1e4 / wl, dust)
        beyond = lambda wl: (wl < edge).astype(float)
        one = lambda wl: np.ones_like(wl)
        f_ll = band_average(resp, beyond, 16, brk)
        dusty = band_average(resp, lambda wl: base(wl) * att(wl), 16, brk)
        leak = band_average(resp, lambda wl: base(wl) * att(wl) * beyond(wl), 16, brk) / dusty
        inv = band_average(resp, lambda wl: 1.0 / wl, 16, brk)
        nu_flat = band_average(resp, lambda wl: base(wl) / wl, 16, brk) / inv
        nu_flat_d = band_average(resp, lambda wl: base(wl) * att(wl) / wl, 16, brk) / inv
        ph = band_average(resp, base, 16, brk)
        lines.append(f"| {event} | {band} | {z} | {edge:.0f} | {f_ll:.2e} | {leak:.2e} | "
                     f"{nu_flat / ph - 1:+.2%} | {nu_flat_d / dusty - 1:+.2%} |")
    args.out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
