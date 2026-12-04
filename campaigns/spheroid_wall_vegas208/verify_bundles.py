"""Verify the ten immutable event input bundles before staging a run."""

import hashlib
import json
from pathlib import Path
import sys
import tomllib


EVENTS = {
    "050525A", "050922C", "080319B", "080413B", "090618",
    "111228A", "130612A", "131030A", "140506A", "221009A",
}
FILES = {"obs.csv", "model.toml", "mcmc_settings.toml", "initial_positions.npy"}


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def verify(root):
    actual = {path.name for path in root.iterdir() if path.is_dir()}
    if actual != EVENTS:
        raise ValueError(f"Event set differs: missing={EVENTS - actual}, extra={actual - EVENTS}")
    for event in sorted(EVENTS):
        bundle = root / event
        pins = json.loads((bundle / "pins.json").read_text())
        if pins["event"] != event or not FILES.issubset(pins["sha256"]):
            raise ValueError(f"Incorrect pins for {event}")
        for name, expected in pins["sha256"].items():
            if sha256(bundle / name) != expected:
                raise ValueError(f"Checksum mismatch: {event}/{name}")
        model = tomllib.loads((bundle / "model.toml").read_text())
        q = [item for item in model["model"] if item["name"] == "q"]
        density = [item for item in model["model"] if item["name"] == "n_bubble"]
        if len(q) != 1 or q[0].get("value") != 0.0 or "prior" in q[0]:
            raise ValueError(f"q is not fixed to one for {event}")
        if len(density) != 1 or any(
            density[0]["prior"].get(key) != value
            for key, value in {"type": "uniform", "lower": -6.0, "upper": 10.0}.items()
        ):
            raise ValueError(f"Density prior differs for {event}")
        sampler = tomllib.loads((bundle / "mcmc_settings.toml").read_text())["sampler"]
        if (sampler["name"], sampler["num_walkers"], sampler["ntemps"]) != (
            "parallel_tempered", 100, 5,
        ):
            raise ValueError(f"Sampler differs for {event}")
        if pins.get("seed_provenance", {}).get("old_vegas_version") != "2.0.7":
            raise ValueError(f"Seed provenance differs for {event}")
        print(f"OK {event}")


if __name__ == "__main__":
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("bundles"))
