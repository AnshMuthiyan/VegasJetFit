#!/usr/bin/env python3
"""Build a filter inventory (same columns as
reports/2026_09_10_trotter_extinction_review/filter_integration_inventory.csv)
directly from the observation files in the repository,
``<grb-root>/<event>/<event>.csv``, so the x = 3.3 um^-1 criterion audit can be
run on the data actually shipped with the code as well as on the July-16
campaign inventory.

Counts only rows that a fit would use: ``ValueType == 'Spectral Flux'`` and,
when the file has an ``Include`` column, ``Include != 0``. X-ray rows and rows
without a filter label are skipped. The nominal frequency is the most common
``Wave`` value for the label (the catalogue value, in Hz; the files record Hz).

Run:
  python3 scripts/inventory_from_observation_files.py --grb-root jetfit/resources/grbs \
      --output reports/<dir>/inventory_from_observation_files.csv
"""
from __future__ import annotations

import argparse
import csv
from collections import Counter
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--grb-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()

    rows = []
    for event_dir in sorted(p for p in args.grb_root.iterdir() if p.is_dir()):
        path = event_dir / f"{event_dir.name}.csv"
        if not path.exists():
            continue
        counts, waves = Counter(), {}
        with path.open(newline="") as handle:
            for rec in csv.DictReader(handle):
                label = (rec.get("Filter") or "").strip()
                if not label or label.lower() == "xray":
                    continue
                if (rec.get("ValueType") or "").strip() != "Spectral Flux":
                    continue
                include = (rec.get("Include") or "").strip()
                if include and float(include) == 0.0:
                    continue
                if (rec.get("WaveUnits") or "Hz").strip() != "Hz":
                    raise ValueError(f"{path}: unexpected WaveUnits {rec.get('WaveUnits')!r}")
                counts[label] += 1
                waves.setdefault(label, Counter())[float(rec["Wave"])] += 1
        for label, n in sorted(counts.items()):
            rows.append({"event": event_dir.name, "filter": label, "included_points": n,
                         "nominal_frequency_hz": f"{waves[label].most_common(1)[0][0]:.4e}",
                         "status": "", "canonical_response": "",
                         "pivot_wavelength_angstrom": "", "response_source": f"{path.name}"})
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {len(rows)} event/filter pairs to {args.output}")


if __name__ == "__main__":
    main()
