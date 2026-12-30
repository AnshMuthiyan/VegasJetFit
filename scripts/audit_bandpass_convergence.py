#!/usr/bin/env python3
"""Numerical convergence of production bandpass integration against a dense,
independent reference on the project's REAL response curves.

Target: the 0.1% (1e-3 relative) accuracy stated in the 2026-09-22 filter
integration sync.

Production path exercised: ``MCMCModels.integrate_spectral_bandpass`` (the
likelihood's own function) in these configurations:

  legacy16     16 nodes, linear interpolation, no attenuation refinement,
               no sharp-model guard, half-width ARF edge bins
               (behaviour before 2026-09-25)
  legacy_full  full tabulated curve, no refinement, half-width ARF edge bins
               (before 2026-09-25)
  lin16_ref        16 nodes, linear, refinement on, response-quantile nodes
  cub16_respnodes  16 nodes, cubic, refinement on, response-quantile nodes
  new8/16/32       8/16/32 nodes, cubic, refinement on, transmitted-weight
                   nodes, full-width ARF edge bins (new default: 16)
  new_full         full tabulated curve, refinement on

Reference: ``test/reference/dense_bandpass_reference.py`` -- reads the raw
response files itself (ARF bins as piecewise-constant bin averages; SVO
points linearly interpolated), builds its own grid with every known step
placed exactly, integrates with the trapezoid rule, and never imports
``jetfit.core.bandpass``. Its own convergence is checked (16 vs 32
subdivisions per tabulation cell) on a random subset.

Spectra: the production ``SpectralFluxModel`` (Granot & Sari 2002 smoothly
broken power laws -- what the models use) and its sharply broken variant
(``evaluate_sharp``, used by the boosted-fireball model). Attenuation: the
production functions (Trotter 2011 source dust, Inoue 2014 IGM, Trotter 2011
IGM and host DLA). Milky-Way CCM89 is not exercised (needs dust_extinction).

Errors are reported by transmitted fraction T = <F attenuated>/<F unattenuated>
of the band, because a relative error on a band that is 99.99% absorbed
measures almost nothing a fit can see; the absolute error in units of the
unattenuated band flux is reported alongside.

Studies:
  A  spectral shape, no attenuation: each break swept across each filter, 3 p
  B  attenuation: z = 0..7 sweep for 8 attenuation configurations, power law
  C  random combinations of filter, z, spectrum, break, dust, IGM model, DLA

Run:
  python3 scripts/audit_bandpass_convergence.py --output-dir <dir> [--quick]
"""
from __future__ import annotations

import argparse
import csv
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "test"))

from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass  # noqa: E402
from jetfit.core.hydrogen_absorption import (  # noqa: E402
    LYMAN_ALPHA_ANGSTROM, LYMAN_LIMIT_ANGSTROM, _LYMAN_SERIES, hydrogen_transmission,
)
import dataclasses  # noqa: E402

import jetfit.mcmc.mcmc as mcmc_module  # noqa: E402
from jetfit.mcmc.mcmc import MCMCModels  # noqa: E402
from jetfit.mcmc.trotter_extinction import trotter_source_attenuation  # noqa: E402
from jetfit.models.base import SpectralFluxModel  # noqa: E402
from reference.dense_bandpass_reference import band_average, read_response  # noqa: E402

FILTERS = ["uvw2", "uvm2", "uvw1", "uvot-u", "uvot-b", "uvot-v", "F775W", "F125W"]
FAMILIES = ["powerlaw", "cooling_break", "num_peak", "fast_nuc_peak", "self_absorption"]
# name: (bandpass_nodes, interpolation, refine, declare_sharp, arf_edges, placement)
# arf_edges: "bins" = ARF edge bins at full width (2026-09-25); "points" = the
# earlier half-width edge treatment. placement: compressed nodes at quantiles of
# the "transmitted" photon weight (2026-09-25) or of the "response" (earlier).
VARIANTS = {
    "legacy16": (16, "linear", False, False, "points", "response"),
    "legacy_full": (0, "linear", False, False, "points", "response"),
    "lin16_ref": (16, "linear", True, True, "bins", "response"),
    "cub16_respnodes": (16, "cubic", True, True, "bins", "response"),
    "new8": (8, "cubic", True, True, "bins", "transmitted"),
    "new16": (16, "cubic", True, True, "bins", "transmitted"),
    "new32": (32, "cubic", True, True, "bins", "transmitted"),
    "new_full": (0, "cubic", True, True, "bins", "transmitted"),
}
T_BUCKETS = [(1e-2, np.inf, "T>=1e-2"), (1e-3, 1e-2, "1e-3<=T<1e-2"),
             (1e-4, 1e-3, "1e-4<=T<1e-3"), (0.0, 1e-4, "T<1e-4")]
TARGET = 1e-3


def dust(av):
    return {"av_source_frame": av, "c2": 1.0, "c4": 0.5,
            "delta_c2_c1": 0.0, "delta_c1": 0.0, "delta_c2_rv": 0.0, "delta_rv": 0.0,
            "delta_c2_bh": 0.0, "delta_bh": 0.0, "delta_x0": 0.0, "delta_gamma": 0.0}


class Spectrum:
    """spectral_flux(t, nu) around the production SpectralFluxModel.

    ``sharp`` both selects evaluate_sharp and is the attribute production
    reads to decide full-resolution sampling (as the boosted model sets it).
    """

    def __init__(self, family, nu_break, sharp=False, p=2.3):
        self.family, self.nu_break, self.sharp, self.p = family, nu_break, sharp, p

    def spectral_flux(self, t, nu):
        nu = np.atleast_1d(np.asarray(nu, float))
        n = nu.size
        lo, hi = 1e9, 1e22
        nm, nc, na = {"powerlaw": (lo, hi, None),
                      "cooling_break": (lo, self.nu_break, None),   # (1-p)/2 -> -p/2
                      "num_peak": (self.nu_break, hi, None),        # 1/3 -> (1-p)/2
                      "fast_nuc_peak": (hi, self.nu_break, None),   # 1/3 -> -1/2
                      "self_absorption": (lo, hi, self.nu_break)}[self.family]
        kw = dict(nu_m=np.full(n, nm), nu_c=np.full(n, nc), f_peak=np.ones(n), p=self.p, k=0.0)
        if na is not None:
            kw["nu_a"] = np.full(n, na)
        model = SpectralFluxModel(**kw)
        return model.evaluate_sharp(nu) if self.sharp else model.evaluate(nu, False, None)

    def kinks_angstrom(self):
        if self.family == "powerlaw" or not self.sharp:
            return []
        return [C_ANGSTROM_PER_SECOND / self.nu_break]


class Undeclared:
    """Same spectrum without the ``sharp`` attribute (the legacy code had no
    sharp-model guard, so legacy variants must not see it)."""

    def __init__(self, spectrum):
        self._spectrum = spectrum

    def spectral_flux(self, t, nu):
        return self._spectrum.spectral_flux(t, nu)


class _Arrays:
    def __init__(self):
        self.times = np.ones(1)
        self.frequencies = np.ones(1)
        self.wave_numbers = np.ones(1)
        self.bands = np.array(["uvw2"], dtype="U10")
        self.sflux_loc = np.ones(1, bool)


class _Obs:
    length = 1
    hosts = None
    extinguishable = np.ones(1, bool)
    as_arrays = _Arrays()


# attenuation configurations: (name, av, igm, nhi)
ATTEN = [("dust1", 1.0, "none", None), ("dust3", 3.0, "none", None),
         ("inoue", 0.0, "inoue2014", None), ("inoue+dust1", 1.0, "inoue2014", None),
         ("inoue+dla21", 0.0, "inoue2014", 1e21), ("inoue+dla22", 0.0, "inoue2014", 1e22),
         ("trotterIGM", 0.0, "trotter2011", None),
         ("trotterIGM+dla21+dust1", 1.0, "trotter2011", 1e21)]


_LEGACY_CACHE = {}


def LEGACY_EDGES(name):
    """get_bandpass as before 2026-09-25: ARF edge bins at half width."""
    if name not in _LEGACY_CACHE:
        bp = get_bandpass(name)
        _LEGACY_CACHE[name] = (dataclasses.replace(bp, tabulation="points")
                               if bp is not None and bp.tabulation == "bins" else bp)
    return _LEGACY_CACHE[name]


def make_wrappers(igm, host):
    out = {}
    for name, (nodes, interp, refine, _, _, placement) in VARIANTS.items():
        wrapper = MCMCModels(_Obs(), Spectrum, ext_model=None, bandpass_integration="verified",
                             bandpass_nodes=nodes, source_extinction_model="trotter2011",
                             igm_absorption_model=igm, host_hi_absorption_model=host)
        wrapper.bandpass_refine = refine
        wrapper.bandpass_interpolation = interp
        wrapper.bandpass_node_placement = placement
        out[name] = wrapper
    return out


def params_for(band, z, av, igm, nhi):
    absorption = {}
    if nhi:
        absorption["nhi_host"] = nhi
    # 2026-10: the trotter2011 IGM is continuous in wavelength and takes no
    # per-filter parameters.
    return {"model": {"z": z}, "extinction": dust(av) if av else {}, "absorption": absorption}


def reference(response_file, band, spectrum, z, av, igm, nhi, subdivisions=16):
    breaks = list(spectrum.kinks_angstrom())
    if av:
        breaks += [(1 + z) * 1e4 / 10.97, (1 + z) * 1e4 / 0.3]
    if igm != "none" or nhi is not None:
        breaks += [LYMAN_LIMIT_ANGSTROM * (1 + z), LYMAN_ALPHA_ANGSTROM * (1 + z),
                   LYMAN_LIMIT_ANGSTROM]
        breaks += list(_LYMAN_SERIES[:, 0] * (1 + z))

    def integrand(wl):
        value = spectrum.spectral_flux(np.ones(wl.size), C_ANGSTROM_PER_SECOND / wl)
        if av:
            value = value * trotter_source_attenuation((1 + z) * 1e4 / wl, dust(av))
        if igm != "none" or nhi is not None:
            value = value * hydrogen_transmission(
                wl, z, igm_model=igm, host_model="trotter2011" if nhi else "none",
                nhi_host_cm2=nhi)
        return value

    return band_average(response_file, integrand, subdivisions, breaks)


def run_case(wrappers, response_file, band, spectrum, z, av, igm, nhi):
    params = params_for(band, z, av, igm, nhi)
    undeclared = Undeclared(spectrum)
    out = {}
    for name, (_, _, _, declare, arf_edges, _) in VARIANTS.items():
        model = spectrum if declare else undeclared
        mcmc_module.get_bandpass = LEGACY_EDGES if arf_edges == "points" else get_bandpass
        try:
            start = time.perf_counter()
            out[name] = float(
                wrappers[name].integrate_spectral_bandpass(model, band, [1.0], params)[0])
            out["t_" + name] = time.perf_counter() - start
        finally:
            mcmc_module.get_bandpass = get_bandpass
    out["ref"] = reference(response_file, band, spectrum, z, av, igm, nhi)
    out["ref_unattenuated"] = (reference(response_file, band, spectrum, z, 0.0, "none", None)
                               if (av or igm != "none" or nhi) else out["ref"])
    return out


def band_range_hz(band):
    wl, w = get_bandpass(band).photon_quadrature(None)
    c = np.cumsum(w)
    lo, hi = wl[np.searchsorted(c, 1e-3)], wl[np.searchsorted(c, 1 - 1e-3)]
    return C_ANGSTROM_PER_SECOND / hi, C_ANGSTROM_PER_SECOND / lo


def summarize(rows, path):
    lines = ["# Bandpass convergence audit: summary", "",
             f"Target: relative error <= {TARGET:g} (0.1%). Errors are "
             "|production - reference| / reference; `abs` is the same "
             "difference in units of the band's UNATTENUATED flux.", ""]
    for study in ("A", "B", "C"):
        sub = [r for r in rows if r["study"] == study]
        if not sub:
            continue
        lines += [f"## Study {study} ({len(sub)} cases)", "",
                  "| variant | T bucket | n | max rel | 99th pct rel | n > 0.1% | max abs |",
                  "|---|---|---:|---:|---:|---:|---:|"]
        for name in VARIANTS:
            for lo, hi, label in T_BUCKETS:
                b = [r for r in sub if lo <= r["transmitted"] < hi]
                if not b:
                    continue
                rel = np.array([r[f"rel_{name}"] for r in b])
                ab = np.array([r[f"abs_{name}"] for r in b])
                lines.append(f"| {name} | {label} | {len(b)} | {rel.max():.2e} | "
                             f"{np.quantile(rel, 0.99):.2e} | {(rel > TARGET).sum()} | {ab.max():.2e} |")
        lines.append("")
    lines += ["## Mean production time per band evaluation (this sandbox; numba shimmed)", "",
              "| variant | mean ms |", "|---|---:|"]
    for name in VARIANTS:
        lines.append(f"| {name} | {1e3 * np.mean([r[f't_{name}'] for r in rows]):.2f} |")
    lines.append("")
    new16_bad = [r for r in rows if r["transmitted"] >= 1e-2 and r["rel_new16"] > TARGET]
    lines += [f"## new16 cases above target with T >= 1e-2: {len(new16_bad)}", ""]
    for r in sorted(new16_bad, key=lambda r: -r["rel_new16"])[:25]:
        lines.append(f"- study {r['study']} {r['band']} {r['family']} sharp={r['sharp']} "
                     f"p={r['p']} z={r['z']} atten={r['atten']} T={r['transmitted']:.3g} "
                     f"rel={r['rel_new16']:.2e}")
    path.write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--quick", action="store_true", help="smaller sweeps")
    parser.add_argument("--random-cases", type=int, default=1500)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20260925)

    files = {b: read_response(get_bandpass(b).source_file) for b in FILTERS}
    wrappers = {}

    def wrappers_for(igm, nhi):
        key = (igm, "trotter2011" if nhi else "none")
        if key not in wrappers:
            wrappers[key] = make_wrappers(*key)
        return wrappers[key]

    rows = []

    def record(study, band, spec, z, atten):
        name, av, igm, nhi = atten
        res = run_case(wrappers_for(igm, nhi), files[band], band, spec, z, av, igm, nhi)
        row = {"study": study, "band": band, "family": spec.family, "sharp": spec.sharp,
               "p": spec.p, "nu_break_hz": spec.nu_break, "z": round(float(z), 4),
               "atten": name, "av": av, "igm": igm, "nhi": nhi or 0.0,
               "ref": res["ref"], "ref_unattenuated": res["ref_unattenuated"],
               "transmitted": res["ref"] / res["ref_unattenuated"]}
        for v in VARIANTS:
            diff = abs(res[v] - res["ref"])
            row[f"rel_{v}"] = diff / abs(res["ref"]) if res["ref"] else (0.0 if diff == 0 else np.inf)
            row[f"abs_{v}"] = diff / abs(res["ref_unattenuated"])
            row[f"t_{v}"] = res["t_" + v]
        rows.append(row)

    none = ("none", 0.0, "none", None)
    positions = 9 if args.quick else 25
    p_values = (2.3,) if args.quick else (2.05, 2.3, 2.8)
    for band in FILTERS:                                            # Study A
        lo, hi = band_range_hz(band)
        for p in p_values:
            record("A", band, Spectrum("powerlaw", 0.0, False, p), 0.0, none)
            for family in FAMILIES[1:]:
                for nu_b in np.geomspace(lo / 1.2, hi * 1.2, positions):
                    for sharp in (False, True):
                        record("A", band, Spectrum(family, nu_b, sharp, p), 0.0, none)

    zs = np.arange(0.0, 7.0001, 0.5 if args.quick else 0.1)        # Study B
    for band in FILTERS:
        for z in zs:
            for atten in ATTEN:
                if atten[2] == "trotter2011" and z == 0.0:
                    continue
                record("B", band, Spectrum("powerlaw", 0.0), float(z), atten)

    for _ in range(150 if args.quick else args.random_cases):       # Study C
        band = FILTERS[rng.integers(len(FILTERS))]
        lo, hi = band_range_hz(band)
        family = FAMILIES[rng.integers(len(FAMILIES))]
        nu_b = float(np.exp(rng.uniform(np.log(lo / 1.5), np.log(hi * 1.5))))
        spec = Spectrum(family, nu_b if family != "powerlaw" else 0.0,
                        bool(rng.random() < 0.3) and family != "powerlaw",
                        float(rng.choice([2.05, 2.3, 2.8])))
        z = float(rng.uniform(0.05, 7.0))
        av = float(rng.choice([0.0, 0.3, 1.0, 3.0]))
        igm = str(rng.choice(["none", "inoue2014", "inoue2014", "trotter2011"]))
        nhi = float(10 ** rng.uniform(20, 22.5)) if igm != "none" and rng.random() < 0.4 else None
        record("C", band, spec, z, ("random", av, igm, nhi))

    checks = []                                                      # reference self-check
    for i in rng.choice(len(rows), size=max(30, len(rows) // 25), replace=False):
        r = rows[i]
        spec = Spectrum(r["family"], float(r["nu_break_hz"]), bool(r["sharp"]), float(r["p"]))
        nhi = r["nhi"] or None
        r32 = reference(files[r["band"]], r["band"], spec, r["z"], r["av"], r["igm"], nhi, 32)
        checks.append((abs(r32 - r["ref"]) / abs(r32) if r32 else 0.0, r["transmitted"]))
    checks = np.array(checks)

    with (args.output_dir / "convergence_cases.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    np.savetxt(args.output_dir / "convergence_reference_selfcheck.txt", checks,
               header="relative change of reference 16 -> 32 subdivisions ; transmitted fraction")
    summarize(rows, args.output_dir / "convergence_summary.md")
    live = checks[checks[:, 1] >= 1e-2, 0]
    print(f"{len(rows)} cases. Reference self-check: max change {checks[:, 0].max():.2e} "
          f"(T>=1e-2: {live.max() if live.size else 0:.2e}).")


if __name__ == "__main__":
    main()
