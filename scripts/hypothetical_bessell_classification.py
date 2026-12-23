#!/usr/bin/env python3
"""DECISION SUPPORT ONLY: how would the generic B/V/R/I (and Rc/Ic) rows
whose x = 3.3 um^-1 crossing is 'undetermined without response curve' be
classified IF the team adopted Bessell (1990) as their canonical passband?

Nothing in production uses this. Generic labels stay monochromatic until
their instrument is recorded (team decision of 2026-09-13; verification
protocol section 8) or the team explicitly adopts a canonical system.

Curves: Bessell (1990) Table 2 (test/reference/bessell1990_table2.py,
verified against the paper). Table values are lambda x R(lambda) (see
jetfit/core/bessell_convention.py), so the photon weight of a tabulated
point is (T/lambda) * dlambda / lambda. B uses the B column (not BX, which
includes atmosphere and is reserved for U-B). Classes as in
scripts/audit_filter_integration_criterion.py (tail threshold 1e-3).

Run:
  python3 scripts/hypothetical_bessell_classification.py \
      --criterion-table reports/<dir>/criterion_table.csv --output reports/<dir>/hypothetical_bessell_candidates.csv
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "test"))
from reference.bessell1990_table2 import TABLE2_NM  # noqa: E402

TAIL = 1e-3
COLUMN = {"B": "B", "V": "V", "R": "R", "Rc": "R", "I": "I", "Ic": "I"}


def classify(f):
    if f == 0.0:
        return "below"
    if f < TAIL:
        return "tail"
    if f > 1.0 - TAIL:
        return "beyond"
    return "material"


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--criterion-table", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    out = []
    with args.criterion_table.open(newline="") as handle:
        for row in csv.DictReader(handle):
            label = row["filter"]
            if label not in COLUMN or not row["crosses"].startswith("undetermined"):
                continue
            col = COLUMN[label]
            wl_nm = np.array([p[0] for p in TABLE2_NM[col]], float)
            t = np.array([p[1] for p in TABLE2_NM[col]], float)
            delta = np.empty_like(wl_nm)
            delta[1:-1] = 0.5 * (wl_nm[2:] - wl_nm[:-2])
            delta[0] = 0.5 * (wl_nm[1] - wl_nm[0])
            delta[-1] = 0.5 * (wl_nm[-1] - wl_nm[-2])
            weight = (t / wl_nm) * delta / wl_nm
            weight /= weight.sum()
            x = (1.0 + float(row["z"])) * 1.0e3 / wl_nm            # um^-1
            f_beyond = float(weight[x >= 3.3].sum())
            nonzero = wl_nm[t > 0]
            out.append({"event": row["event"], "z": row["z"], "filter": label,
                        "hypothetical curve": f"Bessell {col}",
                        "nonzero nm": f"{nonzero.min():.0f}-{nonzero.max():.0f}",
                        "f_beyond": f"{f_beyond:.3e}", "class": classify(f_beyond)})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(out[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    print(f"wrote {len(out)} rows to {args.output}")


if __name__ == "__main__":
    main()
