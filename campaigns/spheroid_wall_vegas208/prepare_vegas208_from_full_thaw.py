"""Validate a completed 2.0.7 full-thaw chain and seed a distinct 2.0.8 bundle."""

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


def validate(bundle, farm):
    pins = json.loads((bundle / "pins.json").read_text())
    dispatch = json.loads((farm / "dispatch.json").read_text())
    result = farm / "result"
    complete = json.loads((result / "completed.json").read_text())
    preflight = json.loads((result / "preflight.json").read_text())
    assert dispatch["status"] == "finished" and dispatch["exit_code"] == 0
    assert dispatch["event"] == complete["event"] == preflight["event"] == pins["event"]
    assert dispatch["bundle_pins_sha256"] == sha256(bundle / "pins.json")
    assert preflight["native_sha256"] == dispatch["command"][dispatch["command"].index("--native-sha") + 1]
    assert complete["anchor_seconds"] == preflight["anchor_seconds"] == pins["anchor_seconds"]
    assert (farm / "stdout.log").read_text().count("CHAIN_FINISHED ") == 1
    stderr = (farm / "stderr.log").read_text()
    assert not any(word in stderr for word in ("Traceback", "RuntimeWarning", "Error"))
    for name, digest in pins["sha256"].items():
        assert sha256(bundle / name) == digest, name
    model = tomllib.loads((bundle / "model.toml").read_text())
    names = [(p["category"], p["name"]) for p in pins["fitting_parameters"]]
    assert len(names) == len(set(names))
    assert len(names) == len([p for category in ("model", "extinction", "offsets", "host", "slop")
                              for p in model.get(category, []) if "prior" in p])
    settings = tomllib.loads((bundle / "mcmc_settings.toml").read_text())["sampler"]
    assert settings["num_walkers"] == complete["walkers"] == 100
    assert settings["ntemps"] == complete["temperatures"] == 5
    assert settings["run_length"] == complete["run_length"]
    assert settings["burn_length"] == complete["burn_length"]
    with np.load(result / "chain.npz", allow_pickle=False) as saved:
        chain = np.array(saved["chain"], copy=True)
        lnprob = np.array(saved["lnprob"], copy=True)
        betas = np.array(saved["betas"], copy=True)
    assert chain.shape == (complete["run_length"], 100, len(names))
    assert lnprob.shape == chain.shape[:2] and betas.shape == (5,)
    assert np.isfinite(chain).all() and np.isfinite(lnprob).all()
    with np.load(result / "pt_resume_state.npz", allow_pickle=False) as state:
        assert str(state["phase"]) == "production"
        assert int(state["completed_iterations"]) == int(state["target_iterations"]) == complete["run_length"]
        assert np.array_equal(state["chain"], chain)
        assert np.array_equal(state["lnprob"], lnprob)
        positions = np.array(state["last_pos"], copy=True)
    assert positions.shape == (5, 100, len(names)) and np.isfinite(positions).all()
    return pins, dispatch, complete, positions, len(stderr.encode())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("farm", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    pins, dispatch, complete, positions, stderr_bytes = validate(args.bundle, args.farm)
    args.output.mkdir(parents=True)
    for name in ("obs.csv", "model.toml", "mcmc_settings.toml"):
        shutil.copy2(args.bundle / name, args.output / name)
    np.save(args.output / "initial_positions.npy", positions)
    new_pins = dict(pins)
    new_pins["sha256"] = {name: sha256(args.output / name) for name in
                          ("obs.csv", "model.toml", "mcmc_settings.toml", "initial_positions.npy")}
    new_pins["seed_method"] = "completed 2.0.7 posterior last_pos; new 2.0.8 burn and production required"
    new_pins["seed_provenance"] = {
        "old_vegas_version": "2.0.7",
        "old_host": json.loads((args.farm.parent / "queue.json").read_text())["host"],
        "old_dispatch_sha256": sha256(args.farm / "dispatch.json"),
        "old_chain_sha256": sha256(args.farm / "result" / "chain.npz"),
        "old_checkpoint_sha256": sha256(args.farm / "result" / "pt_resume_state.npz"),
        "old_native_sha256": dispatch["command"][dispatch["command"].index("--native-sha") + 1],
        "old_run_length": complete["run_length"],
    }
    (args.output / "pins.json").write_text(json.dumps(new_pins, indent=2) + "\n")
    print(json.dumps({"event": pins["event"], "status": "validated old chain; new 2.0.8 seed bundle only",
                      "old_stderr_bytes": stderr_bytes, "seed_shape": positions.shape,
                      "new_pins_sha256": sha256(args.output / "pins.json")}, indent=2))


if __name__ == "__main__":
    main()
