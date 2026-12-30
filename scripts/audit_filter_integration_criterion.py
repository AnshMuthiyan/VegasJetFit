#!/usr/bin/env python3
"""Evaluate the x = 3.3 um^-1 filter-integration criterion for every campaign
event/filter pair, from ACTUAL response curves where the repository has them.

Inputs (all repository-relative, nothing machine-specific):
  --inventory   filter inventory CSV (event, filter, included_points,
                nominal_frequency_hz, ...), e.g.
                reports/2026_09_10_trotter_extinction_review/filter_integration_inventory.csv
  --grb-root    directory holding <event>/parameters.toml (redshift source),
                e.g. jetfit/resources/grbs
  --output-dir  where to write criterion_table.csv and criterion_table.md

Definitions (rest-frame inverse wavelength x = (1+z) / lambda_obs[um]):
  * photon weight  w_i  = normalized A(lambda) dlambda / lambda, exactly as
    Bandpass.photon_quadrature(None) (the production weights);
  * nonzero support = wavelengths with w_i > 0 (production's own support);
  * f_beyond        = sum of w_i with x_i >= 3.3;
  * class:
      below          f_beyond == 0          (all response on the low-x side)
      tail           0 < f_beyond < 1e-3    (crosses only through a wing whose
                                             complete suppression would move
                                             the band average by <~0.1% times
                                             the local/mean flux ratio)
      material       1e-3 <= f_beyond <= 1 - 1e-3
      beyond         f_beyond > 1 - 1e-3    (essentially all on the high-x side)
  * production decision = requires_bandpass_integration(response, z): any
    nonzero support at x >= 3.3 (no fractional threshold; 2026-10 decision).

Labels without a repository response curve cannot be classified from a
curve. For them the only curve-free deduction is used: a filter's response
contains its own nominal wavelength, so if x(nominal) >= 3.3 the filter
certainly has support beyond the boundary ("crosses: certain"); otherwise the
answer is "undetermined without response curve". The nominal frequency is
the catalogue value in the observation file, not a response property.
"""
from __future__ import annotations

import argparse
import csv
import tomllib
from pathlib import Path

import numpy as np

from jetfit.core.bandpass import (
    C_ANGSTROM_PER_SECOND,
    X_INTEGRATION_THRESHOLD_INV_MICRON as X_TH,
    get_bandpass,
    requires_bandpass_integration,
)

TAIL = 1e-3


def event_redshift(grb_root: Path, event: str) -> float | None:
    path = grb_root / event / "parameters.toml"
    if not path.exists():
        return None
    data = tomllib.loads(path.read_text())
    for entry in data.get("model", []):
        if entry.get("name") == "z":
            return float(entry["value"])
    return None


def instrument_for(label: str, response) -> str:
    if response is None:
        return "not recorded in repository"
    name = response.canonical_name
    if name.startswith("uvot") or name in ("uvw1", "uvm2", "uvw2"):
        return "Swift/UVOT (label encodes instrument)"
    if name.startswith("hst-"):
        return "HST/WFC3 (Zhu et al. 2023, per resources/filters/hst_wfc3/README.md)"
    return name


def classify(f_beyond: float) -> str:
    if f_beyond == 0.0:
        return "below"
    if f_beyond < TAIL:
        return "tail"
    if f_beyond <= 1.0 - TAIL:
        return "material"
    return "beyond"


def analyse(event, label, z, nominal_hz, points):
    lam_nom_um = C_ANGSTROM_PER_SECOND / nominal_hz / 1e4
    x_nom = (1.0 + z) / lam_nom_um
    lam_th_um = (1.0 + z) / X_TH
    row = {
        "event": event, "z": f"{z:.4f}", "filter": label, "points": points,
        "nominal_lambda_um": f"{lam_nom_um:.4f}", "x_nominal": f"{x_nom:.3f}",
        "lambda_at_x3.3_um": f"{lam_th_um:.4f}",
    }
    if nominal_hz < 1e12:
        row.update(instrument="radio/mm channel", response_source="n/a (not broadband optical)",
                   support_um="", x_range="", f_beyond="", crosses="not applicable",
                   integration_required="no (not an optical filter)",
                   production_decision="monochromatic (no response)",
                   evidence="nominal frequency < 1e12 Hz")
        return row
    response = get_bandpass(label)
    row["instrument"] = instrument_for(label, response)
    if response is None:
        certain = x_nom >= X_TH
        row.update(
            response_source="none in repository (generic label)",
            support_um="unknown", x_range="unknown", f_beyond="unknown",
            crosses="yes (certain: nominal wavelength itself beyond)" if certain
            else "undetermined without response curve",
            integration_required="yes, but no verified response -> production stays monochromatic"
            if certain else "undetermined",
            production_decision="monochromatic (get_bandpass returns None)",
            evidence=(f"x(nominal)={x_nom:.3f} >= 3.3" if certain else
                      f"would need response blueward of {lam_th_um:.4f} um; "
                      f"nominal {lam_nom_um:.4f} um"),
        )
        return row
    wl, w = response.photon_quadrature(None)
    x = (1.0 + z) * 1e4 / wl
    f_beyond = float(w[x >= X_TH].sum())
    cls = classify(f_beyond)
    cum = np.cumsum(w)
    lo99, hi99 = wl[np.searchsorted(cum, 1e-3)], wl[np.searchsorted(cum, 1 - 1e-3)]
    row.update(
        response_source=str(Path(response.source_file).name),
        support_um=f"{wl.min()/1e4:.4f}-{wl.max()/1e4:.4f} (99.8% weight: {lo99/1e4:.4f}-{hi99/1e4:.4f})",
        x_range=f"{x.min():.3f}-{x.max():.3f}",
        f_beyond=f"{f_beyond:.3e}",
        crosses={"below": "no", "tail": "tail only", "material": "yes",
                 "beyond": "entirely beyond"}[cls],
        integration_required={"below": "no", "tail": "not needed at 0.1% (tail only)",
                              "material": "yes", "beyond": "yes"}[cls],
        production_decision=("integrate" if requires_bandpass_integration(response, z)
                             else "monochromatic") + " (selective mode, default rule)",
        evidence=f"actual curve; class={cls}",
    )
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--inventory", type=Path, required=True)
    parser.add_argument("--grb-root", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    with args.inventory.open(newline="") as handle:
        for rec in csv.DictReader(handle):
            z = event_redshift(args.grb_root, rec["event"])
            if z is None:
                continue
            rows.append(analyse(rec["event"], rec["filter"], z,
                                float(rec["nominal_frequency_hz"]), rec["included_points"]))

    args.output_dir.mkdir(parents=True, exist_ok=True)
    fields = list(rows[0])
    with (args.output_dir / "criterion_table.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    md = ["| " + " | ".join(fields) + " |", "|" + "---|" * len(fields)]
    md += ["| " + " | ".join(str(r[f]) for f in fields) + " |" for r in rows]
    (args.output_dir / "criterion_table.md").write_text("\n".join(md) + "\n")
    print(f"wrote {len(rows)} rows to {args.output_dir}")


if __name__ == "__main__":
    main()
