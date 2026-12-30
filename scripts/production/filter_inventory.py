#!/usr/bin/env python3
"""Machine-readable response-curve completeness table for every included observation.

For each event in ``jetfit/resources/grbs/<event>/<event>.csv`` (redshift from
``parameters.toml``) and each label with included Spectral-Flux rows, report:
row count, catalogue frequency, assignment under generic_filter_policy 'none'
and 'canonical' (instrument / canonical approximation / monochromatic), the
response convention, its support, the source-frame wavenumber range x_rest,
whether the 3.3 um^-1 boundary, observed Ly-alpha or the Lyman limit fall inside
the response, whether the band lies wholly blueward of Ly-alpha, and any
assignment problem (catalogue frequency far from the response pivot).

Run:  python scripts/production/filter_inventory.py --out reports/production/filter_inventory.csv
"""
from __future__ import annotations

import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

import tomllib  # noqa: E402

from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, resolve_response  # noqa: E402

LYA, LYLIM = 1215.67, 911.75


def redshift(event_dir: Path):
    toml = event_dir / "parameters.toml"
    if not toml.exists():
        return None
    data = tomllib.loads(toml.read_text())
    for entry in data.get("model", []):
        if entry.get("name") == "z":
            return float(entry.get("value", entry.get("prior", {}).get("initial_guess", "nan")))
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--grb-root", type=Path, default=ROOT / "jetfit/resources/grbs")
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = []
    for event_dir in sorted(p for p in args.grb_root.iterdir() if p.is_dir()):
        path = event_dir / f"{event_dir.name}.csv"
        if not path.exists():
            continue
        z = redshift(event_dir)
        counts, waves = Counter(), {}
        with path.open(newline="") as handle:
            for rec in csv.DictReader(handle):
                if (rec.get("ValueType") or "").strip() != "Spectral Flux":
                    continue
                inc = (rec.get("Include") or "").strip()
                if inc and float(inc) == 0.0:
                    continue
                label = (rec.get("Filter") or "").strip()
                if not label or label.lower() == "xray":
                    continue
                counts[label] += 1
                waves.setdefault(label, Counter())[float(rec["Wave"])] += 1
        for label, n in sorted(counts.items()):
            nu = waves[label].most_common(1)[0][0]
            rec = {"event": event_dir.name, "z": "" if z is None else z, "label": label,
                   "included_rows": n, "catalogue_frequency_hz": f"{nu:.4e}",
                   "catalogue_wavelength_angstrom": f"{C_ANGSTROM_PER_SECOND / nu:.1f}",
                   "distinct_frequencies": len(waves[label])}
            for policy in ("none", "canonical"):
                band, info = resolve_response(label, nu, policy)
                rec[f"{policy}_assignment"] = info["kind"]
                rec[f"{policy}_response"] = info.get("response") or ""
            band, info = resolve_response(label, nu, "canonical")
            rec["response_convention"] = info.get("response_convention") or ""
            rec["instrument_specific"] = info["kind"] in ("instrument", "override")
            rec["assignment_problem"] = info.get("problem", "")
            rec["radio"] = nu < 1e13
            if band is not None and z is not None:
                blue, red = band.support_angstrom()
                rec["support_angstrom"] = f"{blue:.0f}-{red:.0f}"
                rec["x_rest_range_inv_um"] = f"{(1 + z) * 1e4 / red:.2f}-{(1 + z) * 1e4 / blue:.2f}"
                rec["crosses_or_above_3p3"] = (1 + z) * 1e4 / blue >= 3.3
                lya, lyl = LYA * (1 + z), LYLIM * (1 + z)
                rec["lya_in_band"] = blue <= lya <= red
                rec["lyman_limit_in_band"] = blue <= lyl <= red
                rec["wholly_blueward_of_lya"] = red < lya
            else:
                lam = C_ANGSTROM_PER_SECOND / nu
                rec["support_angstrom"] = ""
                rec["x_rest_range_inv_um"] = "" if z is None else f"{(1 + z) * 1e4 / lam:.2f} (catalogue)"
                rec["crosses_or_above_3p3"] = "" if z is None else (1 + z) * 1e4 / lam >= 3.3
                rec["lya_in_band"] = rec["lyman_limit_in_band"] = rec["wholly_blueward_of_lya"] = ""
            needs = (not rec["radio"]) and rec["canonical_assignment"] == "monochromatic"
            rec["production_status"] = (
                "radio_monochromatic" if rec["radio"] else
                "blocked_no_response" if needs else
                "instrument_response" if rec["instrument_specific"] else
                "canonical_approximation" + (" (CHECK: " + rec["assignment_problem"] + ")"
                                             if rec["assignment_problem"] else ""))
            rows.append(rec)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    status = Counter(r["production_status"].split(" ")[0] for r in rows)
    print(f"wrote {len(rows)} event/label pairs to {args.out}: {dict(status)}")
    for r in rows:
        if r["production_status"].startswith(("blocked", "canonical_approximation (CHECK")):
            print("  ", r["event"], r["label"], r["production_status"])


if __name__ == "__main__":
    main()
