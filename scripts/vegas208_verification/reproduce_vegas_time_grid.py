"""Standalone VEGASAfterglow request-grid reproducer; no JetFit import.

Adapted (2026-12-23) from the team's reproduce_vegas207_time_grid.py (19 Nov 2026 packet).
Physical fixture and request groups are unchanged. The original hard version guard
(`== "2.0.7"`) is replaced by --expected-version, so a repaired release is not mistaken
for a failure; the script now also reports PASS/FAIL against --tolerance-percent.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native
from VegasAfterglow import Medium, Model, Observer, PowerLawJet, Radiation


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def flux_at_644(request_times, *, angular, isotropic):
    def density(phi, theta, radius):
        base = (
            1.67262192e-24 * 0.7 * 0.1339078401668108
            * (max(radius, 1.0) / 1e17) ** (-1.3946635268768868)
        )
        return base * (1.0 + 0.2 * np.sin(theta) if angular else 1.0)

    jet = PowerLawJet(
        theta_c=0.09141636923221375,
        E_iso=4.878339340366815e53,
        Gamma0=455.4181991555263,
        k_e=2.0,
        k_g=2.0,
    )
    medium = Medium(rho=density, isotropic=isotropic)
    observer = Observer(lumi_dist=1e28, z=0.544, theta_obs=0.003907056591775569)
    radiation = Radiation(
        eps_e=0.04151157876193423,
        eps_B=0.01457204913099122,
        p=2.1839327549602974,
    )
    model = Model(jet, medium, observer, radiation, resolutions=(0.15, 0.5, 15.0))
    times = np.asarray(request_times, dtype=float)
    flux = np.asarray(model.flux_density(times, np.full(times.shape, 5e14)).total)
    return float(flux[np.where(times == 644.0)[0][0]] / 1e-26)


def main(output, expected_version, tolerance_percent):
    if expected_version and VegasAfterglow.__version__ != expected_version:
        raise RuntimeError(f"Expected {expected_version}, got {VegasAfterglow.__version__}")
    cases = [
        ("angular_per_angle", True, False),
        ("same_density_per_angle", False, False),
        ("same_density_isotropic", False, True),
    ]
    rows = []
    for name, angular, isotropic in cases:
        pair = flux_at_644([644.0, 1600.0], angular=angular, isotropic=isotropic)
        anchor_1pct = flux_at_644([6.44, 644.0, 1600.0], angular=angular, isotropic=isotropic)
        anchor_0p1pct = flux_at_644([0.644, 644.0, 1600.0], angular=angular, isotropic=isotropic)
        rows.append({
            "case": name,
            "flux_mjy_pair_at_644s": pair,
            "flux_mjy_anchor_1pct_at_644s": anchor_1pct,
            "flux_mjy_anchor_0p1pct_at_644s": anchor_0p1pct,
            "pair_deficit_percent_vs_0p1pct": 100.0 * (1.0 - pair / anchor_0p1pct),
        })
    result = {
        "vegas_version": VegasAfterglow.__version__,
        "package_path": str(Path(VegasAfterglow.__file__).resolve()),
        "native_path": str(Path(native.__file__).resolve()),
        "native_sha256": sha256(native.__file__),
        "numpy_version": np.__version__,
        "frequency_hz": 5e14,
        "time_s": 644.0,
        "new_model_per_request": True,
        "rows": rows,
        "tolerance_percent": tolerance_percent,
        "verdict": "PASS" if all(abs(r["pair_deficit_percent_vs_0p1pct"]) <= tolerance_percent
                                 for r in rows) else "FAIL",
    }
    if output is not None:
        with output.open("x", encoding="utf-8") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
    print(json.dumps(result, indent=2))
    return 0 if result["verdict"] == "PASS" else 1


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path)
    parser.add_argument("--expected-version", default="",
                        help="refuse to run unless VegasAfterglow.__version__ equals this (e.g. 2.0.8)")
    parser.add_argument("--tolerance-percent", type=float, default=0.1)
    a = parser.parse_args()
    raise SystemExit(main(a.output, a.expected_version, a.tolerance_percent))
