#!/usr/bin/env python3
"""Forensic audit, section 10: one Ly-alpha-straddling filter worked through
by hand, independently of production, and compared with the uploaded and the
modified production code.

Case (as in test_hydrogen_bandpass_regression.py case 1): Swift/UVOT u,
z = pivot / 1215.67 - 1 (observed Ly-alpha at the band pivot), Trotter (2011)
filter-level IGM with z_f = z - 0.3, delta_z_f = 0.3, delta_IGM = 0,
spectrum F_nu ~ nu^-0.8 (production SpectralFluxModel power law, p = 2.6).

Independent pieces (no jetfit import except the spectrum function):
  * the ARF is parsed from its FITS bytes (response_file_audit.read_arf);
  * Eq. 3.46 is typed from the thesis text: T = exp(-e^delta [e^(b1 + tan th1 (z_f - z1))
    + e^(b2 + tan th2 (z_f - z2))]), Table 3.6 peak values;
  * the band average is a plain midpoint sum, 400 sub-steps per 10 A bin,
    weight A dlambda / lambda, with the Ly-alpha boundary placed exactly.
Two readings of "flux deficit for filter f" are integrated:
  forest-only  T_f applied to wavelengths in [911.8(1+z), 1215.67(1+z))   (modified code)
  whole-filter T_f applied to every wavelength once the filter overlaps    (uploaded code)

Usage: python3 hydrogen_worked_example.py --old-tree <upload> --new-tree <modified> \
           --pythonpath-extra <stubs> --out <file.md>
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from compare_worst_cases import run_production  # noqa: E402
from response_file_audit import read_arf  # noqa: E402

C = 2.99792458e18
LYA, LL = 1215.67, 911.8


def eq346(z_f, delta=0.0):
    b1, t1, z1 = -0.20184, np.radians(41.4538), 4.10
    b2, t2, z2 = 1.18711, np.radians(79.12), 6.15
    tau1 = np.exp(b1 + np.tan(t1) * (z_f - z1))
    tau2 = np.exp(b2 + np.tan(t2) * (z_f - z2))
    return float(np.exp(-np.exp(delta) * (tau1 + tau2))), tau1, tau2


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old-tree", type=Path, required=True)
    ap.add_argument("--new-tree", type=Path, required=True)
    ap.add_argument("--pythonpath-extra", default="")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    arf = args.new_tree / "jetfit/resources/filters/swift_uvot/swuuu_20041120v104.arf"
    _, _, t, _ = read_arf(arf)
    lo = np.minimum(t["WAVE_MIN"], t["WAVE_MAX"]).astype(float)
    hi = np.maximum(t["WAVE_MIN"], t["WAVE_MAX"]).astype(float)
    area = t["SPECRESP"].astype(float)
    o = np.argsort(lo)
    lo, hi, area = lo[o], hi[o], area[o]
    keep = area > 0
    lo, hi, area = lo[keep], hi[keep], area[keep]

    # photon-weighted pivot from the bins (independent of production)
    mid = 0.5 * (lo + hi)
    w_ph = area * (hi - lo) / mid
    pivot = np.sqrt(np.sum(area * (hi - lo) * mid) / np.sum(area * (hi - lo) / mid))
    z = pivot / LYA - 1.0
    z_f = z - 0.3
    t_f, tau1, tau2 = eq346(z_f)
    lya_obs, ll_obs = LYA * (1 + z), LL * (1 + z)

    for p in (args.pythonpath_extra, str(args.new_tree)):
        if p:
            sys.path.insert(0, p)
    from jetfit.models.base import SpectralFluxModel

    def fnu(wl):
        nu = C / wl
        n = nu.size
        return SpectralFluxModel(nu_m=np.full(n, 1e9), nu_c=np.full(n, 1e22), f_peak=np.ones(n),
                                 p=2.6, k=0.0).evaluate(nu, False, None)

    def band_average(transmission):
        num = den = 0.0
        for a, b, A in zip(lo, hi, area):
            cuts = sorted({a, b} | ({lya_obs} if a < lya_obs < b else set()) | ({ll_obs} if a < ll_obs < b else set()))
            for c0, c1 in zip(cuts[:-1], cuts[1:]):
                k = np.arange(400) + 0.5
                wl = c0 + (c1 - c0) * k / 400
                dl = (c1 - c0) / 400
                num += np.sum(A * fnu(wl) * transmission(wl) * dl / wl)
                den += np.sum(A * dl / wl)
        return num / den

    forest_only = lambda wl: np.where(wl < ll_obs, 0.0, np.where(wl < lya_obs, t_f, 1.0))
    overlaps = np.any((hi > ll_obs) & (lo < lya_obs))
    whole = lambda wl: np.where(wl < ll_obs, 0.0, t_f if overlaps else 1.0)
    unatt = lambda wl: np.ones_like(wl)
    ref_new = band_average(forest_only)
    ref_old = band_average(whole)
    ref_none = band_average(unatt)
    f_forest = np.sum(w_ph[mid < lya_obs]) / np.sum(w_ph)

    case = [{"band": "uvot-u", "spectrum": "gs02:powerlaw", "p": 2.6, "z": z, "igm": "trotter2011",
             "nodes": 16, "declare": False}]
    out_dir = args.out.parent / "hydrogen_tmp"
    out_dir.mkdir(parents=True, exist_ok=True)
    old = run_production(args.old_tree, case, "hyd_old", out_dir, args.pythonpath_extra)[0]["value"]
    new = run_production(args.new_tree, case, "hyd_new", out_dir, args.pythonpath_extra)[0]["value"]
    old_full = run_production(args.old_tree, [{**case[0], "nodes": 0}], "hyd_old_full", out_dir, args.pythonpath_extra)[0]["value"]

    lines = ["# Worked example: Ly-alpha-straddling Swift/UVOT u, Trotter (2011) filter-level IGM", "",
             f"- ARF: `{arf.name}`, {len(lo)} nonzero 10 A bins, {lo.min():.0f}-{hi.max():.0f} A",
             f"- photon pivot (from the bins, independent): {pivot:.2f} A -> z = pivot/1215.67 - 1 = {z:.5f}",
             f"- observed Ly-alpha = 1215.67 (1+z) = {lya_obs:.2f} A; observed source Lyman limit = 911.8 (1+z) = {ll_obs:.2f} A "
             f"(below the band's blue edge {lo.min():.0f} A, so no Lyman-limit cut inside the band)",
             f"- Eq. 3.46 at z_f = z - 0.3 = {z_f:.5f}, delta = 0: tau1 = {tau1:.6f}, tau2 = {tau2:.3e}, "
             f"T_f = exp(-(tau1 + tau2)) = {t_f:.6f}",
             f"- photon-weight fraction of the band blueward of observed Ly-alpha (the forest window): {f_forest:.4f}",
             "", "Bins around the Ly-alpha boundary (transmission applied to each bin under the two readings):", "",
             "| bin A | A_eff cm^2 | photon weight | T forest-only | T whole-filter |", "|---|---:|---:|---:|---:|"]
    j = int(np.searchsorted(lo, lya_obs))
    for i in range(max(j - 4, 0), min(j + 4, len(lo))):
        m = 0.5 * (lo[i] + hi[i])
        tag = " (split at Ly-alpha)" if lo[i] < lya_obs < hi[i] else ""
        lines.append(f"| {lo[i]:.0f}-{hi[i]:.0f}{tag} | {area[i]:.3f} | {w_ph[i] / w_ph.sum():.5f} | "
                     f"{'%.4f' % t_f if hi[i] <= lya_obs else ('1 / %.4f' % t_f if lo[i] < lya_obs else '1')} | {t_f:.4f} |")
    lines += ["", "Band averages (arbitrary units; spectrum not normalized):", "",
              "| quantity | value | relative to independent forest-only |", "|---|---:|---:|",
              f"| independent, no absorption | {ref_none:.6e} | {ref_none / ref_new - 1:+.3%} |",
              f"| independent, forest-only reading | {ref_new:.6e} | 0 |",
              f"| independent, whole-filter reading | {ref_old:.6e} | {ref_old / ref_new - 1:+.3%} |",
              f"| expected whole-filter / no-absorption = T_f | {ref_old / ref_none:.6f} | (T_f = {t_f:.6f}) |",
              f"| UPLOADED production (16 nodes) | {old:.6e} | {old / ref_new - 1:+.3%} |",
              f"| UPLOADED production (full curve) | {old_full:.6e} | {old_full / ref_new - 1:+.3%} |",
              f"| MODIFIED production (defaults, clean env) | {new:.6e} | {new / ref_new - 1:+.5%} |",
              "", f"Uploaded production vs the independent whole-filter reading: {old / ref_old - 1:+.4%}.",
              f"Modified production vs the independent forest-only reading: {new / ref_new - 1:+.5%}."]
    args.out.write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
