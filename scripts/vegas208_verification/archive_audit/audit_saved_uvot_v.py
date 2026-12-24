# Adapted 2026-12-23 from the team's November 2026 archive: repository paths now
# resolve to THIS checkout (env JETFIT_REPO overrides). Inputs not in the repo
# (jetfit/results/<tag>/...) come from scripts/production/package_lyra_fits.py
# unpacked at the repository root. Not executed here: those inputs are absent.
"""Read-only request-group check at an included GRB 090424 observation."""

import os
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(os.environ.get("JETFIT_REPO", Path(__file__).resolve().parents[3]))
sys.path.insert(0, str(ROOT / "scripts"))
from audit_structured_jet_time_grid import walker_parameters  # noqa: E402
from jetfit.models.powerlawJetVegasDylanSpectrum import (  # noqa: E402
    PowerlawJetVegasDylanSpectrumModel,
)
import VegasAfterglow.VegasAfterglowC as native  # noqa: E402


OBS = (
    ROOT / "run_configs"
    / "bandpass_integration" / "090424_trotter" / "obs.csv"
)


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    with OBS.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    uvot_v = sorted(
        (float(row["Time"]), float(row["Wave"]))
        for row in rows
        if row["Include"] == "1"
        and row["Filter"] == "uvot-v"
        and row["ValueType"] == "Spectral Flux"
    )
    if len(uvot_v) != 12 or uvot_v[0][0] != 644.4:
        raise AssertionError("Saved included uvot-v observation set changed")
    times_s = np.array([time for time, _ in uvot_v])
    frequencies_hz = np.array([frequency for _, frequency in uvot_v])
    if not np.all(frequencies_hz == 5.48e14):
        raise AssertionError("Saved uvot-v frequencies changed")

    model = PowerlawJetVegasDylanSpectrumModel(**walker_parameters())
    grouped = np.asarray(
        model.spectral_flux(times_s / 86400.0, frequencies_hz), dtype=float
    )
    earlier_time_s = 0.01 * times_s[0]
    anchored = np.asarray(
        model.spectral_flux(
            np.r_[earlier_time_s, times_s] / 86400.0,
            np.r_[frequencies_hz[0], frequencies_hz],
        ),
        dtype=float,
    )
    if not np.all(np.isfinite(grouped)) or not np.all(np.isfinite(anchored)):
        raise AssertionError("Non-finite model flux")
    result = {
        "observation_csv": str(OBS),
        "observation_csv_sha256": sha256(OBS),
        "included_filter": "uvot-v",
        "included_filter_points": len(uvot_v),
        "first_observation_time_s": float(times_s[0]),
        "frequency_hz": float(frequencies_hz[0]),
        "extra_unused_time_s": float(earlier_time_s),
        "first_grouped_mjy": float(grouped[0]),
        "first_anchored_mjy": float(anchored[1]),
        "first_group_deficit": float(1.0 - grouped[0] / anchored[1]),
        "native_extension": str(Path(native.__file__).resolve()),
        "native_extension_sha256": sha256(native.__file__),
        "note": "Intrinsic spectral flux only; attenuation and full likelihood not evaluated",
    }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
