"""Seed a distinct 2.0.8 run from a verified in-flight 2.0.7 checkpoint copy."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil
import tomllib

import numpy as np


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("snapshot", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    pins = json.loads((args.bundle / "pins.json").read_text())
    for name, digest in pins["sha256"].items():
        if sha256(args.bundle / name) != digest:
            raise ValueError(f"Old bundle SHA mismatch: {name}")
    dispatch = json.loads((args.snapshot / "dispatch.json").read_text())
    preflight = json.loads((args.snapshot / "preflight.json").read_text())
    queue = json.loads((args.snapshot / "queue.json").read_text())
    if (dispatch["status"] != "running" or dispatch["event"] != pins["event"]
            or preflight["event"] != pins["event"] or queue["status"] != "running"):
        raise ValueError("Snapshot is not a matching in-flight old event")
    if dispatch["bundle_pins_sha256"] != sha256(args.bundle / "pins.json"):
        raise ValueError("Old event bundle pin mismatch")
    settings = tomllib.loads((args.bundle / "mcmc_settings.toml").read_text())["sampler"]
    with np.load(args.snapshot / "pt_resume_state.npz", allow_pickle=False) as state:
        phase = str(state["phase"])
        completed = int(state["completed_iterations"])
        target = int(state["target_iterations"])
        chain = np.asarray(state["chain"])
        lnprob = np.asarray(state["lnprob"])
        positions = np.array(state["last_pos"], copy=True)
    dimension = len(pins["fitting_parameters"])
    if (phase != "production" or completed < 100 or target != settings["run_length"]
            or completed >= target or chain.shape != (completed, 100, dimension)
            or lnprob.shape != (completed, 100) or positions.shape != (5, 100, dimension)
            or not np.isfinite(chain).all() or not np.isfinite(lnprob).all()
            or not np.isfinite(positions).all()):
        raise ValueError("Incomplete, inconsistent or nonfinite checkpoint snapshot")
    args.output.mkdir(parents=True)
    for name in ("obs.csv", "model.toml", "mcmc_settings.toml"):
        shutil.copy2(args.bundle / name, args.output / name)
    np.save(args.output / "initial_positions.npy", positions)
    new_pins = dict(pins)
    new_pins["sha256"] = {name: sha256(args.output / name) for name in
                          ("obs.csv", "model.toml", "mcmc_settings.toml", "initial_positions.npy")}
    new_pins["seed_method"] = "in-flight 2.0.7 production last_pos snapshot; separate 2.0.8 burn and run"
    new_pins["seed_provenance"] = {
        "old_vegas_version": "2.0.7", "old_host": queue["host"],
        "old_bundle_pins_sha256": sha256(args.bundle / "pins.json"),
        "old_snapshot_checkpoint_sha256": sha256(args.snapshot / "pt_resume_state.npz"),
        "old_snapshot_dispatch_sha256": sha256(args.snapshot / "dispatch.json"),
        "old_snapshot_preflight_sha256": sha256(args.snapshot / "preflight.json"),
        "old_completed_production_iterations": completed,
        "old_target_production_iterations": target,
        "old_native_sha256": preflight["native_sha256"],
    }
    (args.output / "pins.json").write_text(json.dumps(new_pins, indent=2) + "\n")
    print(json.dumps({"event": pins["event"], "old_completed": completed,
                      "seed_shape": positions.shape,
                      "new_pins_sha256": sha256(args.output / "pins.json")}, indent=2))


if __name__ == "__main__":
    main()
