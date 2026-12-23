"""Compare observer-time request grouping with a pinned, isolated VEGAS import.

Adapted 2026-12-23 from the team's 25-case matrix (27 Oct / 17 Nov 2026). The 25 original
cases, fixture and six request groups are unchanged, so results compare directly with the
archived JSON matrices. Additions, enabled with --extended:
  * per-angle (isotropic=False) variants of the top-hat, Gaussian and viewing-angle cases;
  * far off-axis built-in ISM and wind (upstream noted up to ~25% loss there);
  * laterally spreading jets (also the structured grid branch);
  * 5 frequencies per case (radio to X-ray) evaluated in the same request.

Run this file from outside the VegasJetFit tree with each Python interpreter.
No JetFit code is imported, and output files are exclusive-create only.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
import platform
import sys

import numpy as np
import VegasAfterglow as vegas
import VegasAfterglow.VegasAfterglowC as native
from VegasAfterglow import GaussianJet, ISM, Medium, Model, Observer, PowerLawJet, Radiation, TophatJet, Wind


# Derived from the GRB 090424 Trotter saved walker 0, temperature 0.
# Input hashes are recorded in reports/2026_10_27_vegas_time_grid_audit/README.md.
CORE_ENERGY_52 = 0.14120416678019596
CORE_GAMMA_AVG = 316.0037687834967
THETA_C = 0.09141636923221375
THETA_V = 0.003907056591775569
K_E = 2.0
K_G = 2.0
E_ISO = 4.878339340366815e53
GAMMA_AXIS = 455.4181991555263
N_017 = 0.1339078401668108
K_MEDIUM = 1.3946635268768868
EPS_E = 0.04151157876193423
EPS_B = 0.01457204913099122
P = 2.1839327549602974
REDSHIFT = 0.544
LUMI_DIST_CM = 1e28
BASE_RESOLUTION = (0.15, 0.5, 15.0)


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def axis_gamma_for_core_average(k_g):
    theta = np.linspace(0.0, THETA_C, 1024)
    profile = 1.0 / (1.0 + np.power(theta / THETA_C, k_g))
    average = np.trapezoid(profile * np.sin(theta), theta) / (1.0 - math.cos(THETA_C))
    return 1.0 + (CORE_GAMMA_AVG - 1.0) / average


def saved_density(phi, theta, radius_cm):
    radius_cm = max(radius_cm, 1.0)
    return 1.67262192e-24 * 0.7 * N_017 * (radius_cm / 1e17) ** (-K_MEDIUM)


def angular_density(phi, theta, radius_cm):
    return saved_density(phi, theta, radius_cm) * (1.0 + 0.2 * math.sin(theta))


def make_model(case, adiabatic=False):
    jet_kind = case.get("jet", "powerlaw")
    k_g = case.get("k_g", K_G)
    spread = {"spreading": True} if case.get("spreading") else {}
    if jet_kind == "powerlaw":
        jet = PowerLawJet(
            theta_c=THETA_C, E_iso=E_ISO,
            Gamma0=axis_gamma_for_core_average(k_g), k_e=K_E, k_g=k_g, **spread,
        )
    elif jet_kind == "tophat":
        e_iso = CORE_ENERGY_52 * 1e52 / (1.0 - math.cos(THETA_C))
        jet = TophatJet(theta_c=THETA_C, E_iso=e_iso, Gamma0=CORE_GAMMA_AVG, **spread)
    elif jet_kind == "gaussian":
        jet = GaussianJet(theta_c=THETA_C, E_iso=E_ISO, Gamma0=GAMMA_AXIS, **spread)
    else:
        raise ValueError(jet_kind)

    medium_kind = case.get("medium", "saved_powerlaw")
    if medium_kind == "saved_powerlaw":
        try:
            medium = Medium(rho=saved_density, isotropic=case.get("isotropic", True))
        except TypeError:
            medium = Medium(rho=saved_density)
    elif medium_kind == "angular_powerlaw":
        try:
            medium = Medium(rho=angular_density, isotropic=False)
        except TypeError:
            medium = Medium(rho=angular_density)
    elif medium_kind == "saved_powerlaw_per_angle":
        medium = Medium(rho=saved_density, isotropic=False)
    elif medium_kind == "ism":
        medium = ISM(n_ism=0.1)
    elif medium_kind == "wind":
        medium = Wind(A_star=0.1)
    else:
        raise ValueError(medium_kind)

    observer = Observer(lumi_dist=LUMI_DIST_CM, z=REDSHIFT,
                        theta_obs=case.get("theta_v", THETA_V))
    radiation = Radiation(eps_e=EPS_E, eps_B=EPS_B, p=P)
    resolution = (*BASE_RESOLUTION[:2], case.get("time_resolution", BASE_RESOLUTION[2]))
    model_kwargs = {"resolutions": resolution}
    if adiabatic:
        model_kwargs["radiative_fireball"] = False
    return Model(jet, medium, observer, radiation, **model_kwargs)


def flux_mjy(model, times_s, nu_hz):
    times = np.asarray(times_s, dtype=float)
    frequencies = np.full(times.shape, nu_hz, dtype=float)
    flux = np.asarray(model.flux_density(times, frequencies).total, dtype=float) / 1e-26
    if flux.shape != times.shape or not np.all(np.isfinite(flux)):
        raise ValueError(f"Non-finite or wrong-shape flux: {flux}")
    return flux


def coverage(model, first_s, last_s, target_s):
    first_arrival = np.asarray(model.details(first_s, last_s).fwd.t_obs, dtype=float)[..., 0]
    return {
        "cells": int(first_arrival.size),
        "first_arrivals_after_target": int(np.count_nonzero(first_arrival > target_s)),
        "latest_first_arrival_s": float(np.max(first_arrival)),
    }


def run_case(case, adiabatic=False, independent_models=False, reverse_groups=False):
    model = make_model(case, adiabatic=adiabatic)
    target = case.get("target_s", 644.0)
    last = case.get("last_s", 1600.0 if target == 644.0 else 2.5 * target)
    nu = case.get("frequency_hz", 5e14)
    groups = {
        "single": [target],
        "first_of_pair": [target, last],
        "first_of_triplet": [target, 1.1 * target, last],
        "interior_half_anchor": [0.5 * target, target, last],
        "interior_1pct_anchor": [0.01 * target, target, last],
        "interior_0p1pct_anchor": [0.001 * target, target, last],
    }
    group_items = list(groups.items())
    if reverse_groups:
        group_items.reverse()
    fluxes = {}
    multi = {}
    for label, times in group_items:
        request_model = make_model(case, adiabatic=adiabatic) if independent_models else model
        fluxes[label] = float(flux_mjy(request_model, times, nu)[times.index(target)])
        if case.get("multi_frequency"):
            # every requested time at each of five frequencies, all in one call
            freqs = np.array([1e9, 1e12, 5e14, 2e15, 1e18])
            t_req = np.repeat(np.asarray(times, float), freqs.size)
            nu_req = np.tile(freqs, len(times))
            m2 = make_model(case, adiabatic=adiabatic) if independent_models else model
            f = np.asarray(m2.flux_density(t_req, nu_req).total, float) / 1e-26
            k = times.index(target)
            multi[label] = [float(x) for x in f[k * freqs.size:(k + 1) * freqs.size]]
    reference = fluxes["interior_0p1pct_anchor"]
    drift = {label: abs(value / reference - 1.0) if reference > 0 else None
             for label, value in fluxes.items()}
    result = {
        "case": case,
        "target_s": target,
        "last_s": last,
        "frequency_hz": nu,
        "flux_mjy_by_group": fluxes,
        "fractional_drift_from_0p1pct_anchor": drift,
        "max_fractional_drift": max(v for v in drift.values() if v is not None),
    }
    if multi:
        ref = np.asarray(multi["interior_0p1pct_anchor"])
        md = {lab: float(np.max(np.abs(np.asarray(v) / ref - 1.0))) for lab, v in multi.items()}
        result["multi_frequency_hz"] = [1e9, 1e12, 5e14, 2e15, 1e18]
        result["multi_frequency_flux_mjy_by_group"] = multi
        result["multi_frequency_max_drift"] = max(md.values())
        result["max_fractional_drift"] = max(result["max_fractional_drift"], result["multi_frequency_max_drift"])
    if case.get("coverage", False):
        result["coverage_pair"] = coverage(model, target, last, target)
        result["coverage_1pct_anchor"] = coverage(model, 0.01 * target, last, target)
    return result


def cases():
    baseline = {"name": "saved_powerlaw", "coverage": True}
    yield baseline
    yield {"name": "saved_powerlaw_per_angle", "isotropic": False, "coverage": True}
    yield {"name": "angular_powerlaw", "medium": "angular_powerlaw", "coverage": True}
    yield {"name": "angular_powerlaw_res120", "medium": "angular_powerlaw", "time_resolution": 120.0}
    yield {"name": "angular_powerlaw_tophat", "medium": "angular_powerlaw", "jet": "tophat"}
    yield {"name": "angular_powerlaw_on_axis", "medium": "angular_powerlaw", "theta_v": 0.0}
    for k_g in (0.2, 0.5, 1.0, 4.0):
        yield {"name": f"gamma_index_{k_g}", "k_g": k_g,
               "coverage": k_g == 0.2}
    for theta_v in (0.0, THETA_C, 2.0 * THETA_C):
        yield {"name": f"view_{theta_v:.6f}", "theta_v": theta_v}
    for jet in ("tophat", "gaussian"):
        yield {"name": jet, "jet": jet, "coverage": jet == "tophat"}
    for medium in ("ism", "wind"):
        yield {"name": medium, "medium": medium}
    for t_res in (30.0, 60.0, 120.0):
        yield {"name": f"time_resolution_{t_res}", "time_resolution": t_res}
    for frequency in (1e10, 1e18):
        yield {"name": f"frequency_{frequency:.0e}", "frequency_hz": frequency}
    for target in (100.0, 1e4, 1e5):
        yield {"name": f"epoch_{target:g}", "target_s": target}


def extended_cases():
    for jet in ("tophat", "gaussian"):
        yield {"name": f"{jet}_per_angle", "jet": jet, "medium": "saved_powerlaw_per_angle"}
        yield {"name": f"{jet}_angular", "jet": jet, "medium": "angular_powerlaw"}
    for theta_v in (0.0, THETA_C, 2.0 * THETA_C):
        yield {"name": f"view_{theta_v:.6f}_per_angle", "theta_v": theta_v, "medium": "saved_powerlaw_per_angle"}
    for medium in ("ism", "wind"):
        for theta_v in (THETA_C, 2.0 * THETA_C, 3.0 * THETA_C):
            yield {"name": f"{medium}_view_{theta_v:.4f}", "medium": medium, "theta_v": theta_v,
                   "target_s": 1e4}
    for jet in ("tophat", "powerlaw"):
        yield {"name": f"{jet}_ism_spreading_offaxis", "jet": jet, "medium": "ism", "spreading": True,
               "theta_v": 0.5 * THETA_C}
    for name, extra in (("saved_powerlaw_multi_nu", {}),
                        ("per_angle_multi_nu", {"medium": "saved_powerlaw_per_angle"}),
                        ("angular_multi_nu", {"medium": "angular_powerlaw"}),
                        ("angular_tophat_multi_nu", {"medium": "angular_powerlaw", "jet": "tophat"})):
        yield {"name": name, "multi_frequency": True, **extra}
    for t_res in (5.0, 30.0, 60.0):
        yield {"name": f"angular_time_resolution_{t_res}", "medium": "angular_powerlaw", "time_resolution": t_res}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--adiabatic", action="store_true")
    parser.add_argument("--independent-models", action="store_true")
    parser.add_argument("--reverse-groups", action="store_true")
    parser.add_argument("--extended", action="store_true")
    args = parser.parse_args()
    results = []
    all_cases = list(cases()) + (list(extended_cases()) if args.extended else [])
    for case in all_cases:
        try:
            results.append(run_case(
                case, adiabatic=args.adiabatic,
                independent_models=args.independent_models,
                reverse_groups=args.reverse_groups,
            ))
        except Exception as exc:
            results.append({"case": case, "error": f"{type(exc).__name__}: {exc}"})
    payload = {
        "python": sys.executable,
        "python_version": sys.version,
        "platform": platform.platform(),
        "vegas_version": getattr(vegas, "__version__", "unreported"),
        "vegas_python_path": str(Path(vegas.__file__).resolve()),
        "vegas_native_path": str(Path(native.__file__).resolve()),
        "vegas_native_sha256": sha256(native.__file__),
        "numpy_version": np.__version__,
        "adiabatic": args.adiabatic,
        "independent_models": args.independent_models,
        "reverse_groups": args.reverse_groups,
        "extended": args.extended,
        "saved_fixture": {
            "core_energy_52": CORE_ENERGY_52,
            "core_gamma_average": CORE_GAMMA_AVG,
            "e_iso_erg": E_ISO,
            "gamma_axis": GAMMA_AXIS,
            "theta_c": THETA_C,
            "theta_v": THETA_V,
            "n017_cm_minus3": N_017,
            "medium_k": K_MEDIUM,
            "resolution": BASE_RESOLUTION,
        },
        "results": results,
    }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2)
        stream.write("\n")
    print(json.dumps({
        "version": payload["vegas_version"],
        "cases": len(results),
        "errors": sum("error" in row for row in results),
        "max_drift": max((row.get("max_fractional_drift", 0) for row in results), default=0),
        "output": str(args.output),
    }))


if __name__ == "__main__":
    main()
