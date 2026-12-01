"""Build a new, likelihood-tested 2.0.8 seed from a displaced old ensemble."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tomllib

import numpy as np
import VegasAfterglow
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_posterior_fn
from jetfit.mcmc.parameters import Parameters


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--min-good", type=int, default=50)
    args = parser.parse_args()
    if VegasAfterglow.__version__ != "2.0.8" or args.output.exists():
        raise ValueError("Expected a new 2.0.8 seed output")
    if not 20 <= args.min_good <= 100:
        raise ValueError("Expected 20-100 retained walkers per temperature")
    pins = json.loads((args.source / "pins.json").read_text())
    for name, expected in pins["sha256"].items():
        if sha256(args.source / name) != expected:
            raise ValueError(f"Source pin mismatch: {name}")
    params = Parameters.from_toml(tomllib.loads((args.source / "model.toml").read_text()))
    original = np.load(args.source / "initial_positions.npy", allow_pickle=False)
    if original.shape[:2] != (5, 100) or not np.isfinite(original).all():
        raise ValueError("Unexpected source ensemble")
    ampy = Ampy(args.source / "obs.csv", params,
                model_kw={"request_anchor_seconds": pins["anchor_seconds"]},
                bandpass_integration="none")

    def score(point):
        return float(log_posterior_fn(point, params, ampy.mcmc.models))

    rng = np.random.default_rng(20261126)
    repaired = original.copy()
    old_scores = np.array([[score(point) for point in row] for row in original])
    new_scores = old_scores.copy()
    retained = []
    trials = []
    for temp, row in enumerate(original):
        best = float(np.max(old_scores[temp]))
        good = np.flatnonzero(np.isfinite(old_scores[temp]) & (old_scores[temp] >= best - 100.0))
        if len(good) < args.min_good:
            raise ValueError(f"Too few viable posterior positions at temperature {temp}")
        span = np.quantile(row[good], 0.9, axis=0) - np.quantile(row[good], 0.1, axis=0)
        scale = 1e-3 * np.maximum(span, 1e-6)
        attempts = 0
        for target in np.flatnonzero(old_scores[temp] < best - 100.0):
            for _ in range(100):
                attempts += 1
                base = row[rng.choice(good)]
                candidate = base + rng.normal(size=base.shape) * scale
                value = score(candidate)
                if np.isfinite(value) and value >= best - 100.0:
                    repaired[temp, target] = candidate
                    new_scores[temp, target] = value
                    break
            else:
                raise ValueError(f"Could not repair temperature {temp}, walker {target}")
        retained.append(int(len(good)))
        trials.append(attempts)
    if not np.isfinite(new_scores).all() or not np.isfinite(repaired).all():
        raise ValueError("Nonfinite repaired seed")
    if any(len(np.unique(row, axis=0)) != 100 for row in repaired):
        raise ValueError("Repaired ensemble has duplicate walkers")

    args.output.mkdir(parents=True)
    for name in ("obs.csv", "model.toml", "mcmc_settings.toml"):
        shutil.copy2(args.source / name, args.output / name)
    np.save(args.output / "initial_positions.npy", repaired)
    np.save(args.output / "old_positions_scores_208.npy", old_scores)
    np.save(args.output / "initial_scores_208.npy", new_scores)
    new_pins = dict(pins)
    new_pins["sha256"] = {name: sha256(args.output / name) for name in
                          ("obs.csv", "model.toml", "mcmc_settings.toml",
                           "initial_positions.npy", "old_positions_scores_208.npy",
                           "initial_scores_208.npy")}
    new_pins["seed_method"] = "validated 2.0.7 last_pos, 2.0.8 score filter and local jitter; fresh burn required"
    new_pins["seed_repair"] = {
        "scoring_version": "2.0.8", "source_bundle_pins_sha256": sha256(args.source / "pins.json"),
        "source_positions_sha256": sha256(args.source / "initial_positions.npy"),
        "script_sha256": sha256(Path(__file__)), "rng_seed": 20261126,
        "criterion": "within 100 untempered log-posterior units of each temperature's best saved walker",
        "minimum_good_by_temperature": args.min_good,
        "retained_by_temperature": retained, "replacement_trials_by_temperature": trials,
        "new_min_scores_by_temperature": new_scores.min(axis=1).tolist(),
        "new_max_scores_by_temperature": new_scores.max(axis=1).tolist(),
    }
    (args.output / "pins.json").write_text(json.dumps(new_pins, indent=2) + "\n")
    print(json.dumps({"event": pins["event"], "retained": retained, "trials": trials,
                      "min_scores": new_scores.min(axis=1).tolist(),
                      "pins_sha256": sha256(args.output / "pins.json")}, indent=2))


if __name__ == "__main__":
    main()
