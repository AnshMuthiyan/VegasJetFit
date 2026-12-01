"""Validate the completed, version-matched 2.0.8 power-law control files."""

import argparse
import hashlib
import json
from pathlib import Path
import tomllib

import numpy as np


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path):
    return json.loads(path.read_text())


def validate(root, event):
    farm = root / "lyra_farm"
    case = farm / "queue_v2" / event
    bundle = root / "bundles" / event
    result = case / "result"
    queue = read_json(farm / "queue_v2/queue.json")
    dispatch = read_json(case / "dispatch.json")
    preflight = read_json(result / "preflight.json")
    complete = read_json(result / "completed.json")
    pins = read_json(bundle / "pins.json")
    assert queue["status"] == dispatch["status"] == "finished"
    assert queue["vegas_version"] == preflight["vegas_version"] == complete["vegas_version"] == "2.0.8"
    assert queue["events"] == [event]
    assert dispatch["event"] == preflight["event"] == complete["event"] == pins["event"] == event
    assert dispatch["exit_code"] == 0 and 0 < dispatch["elapsed_s"] <= queue["guard_seconds_per_event"]
    assert dispatch["bundle_pins_sha256"] == preflight["bundle_pins_sha256"] == sha256(bundle / "pins.json")
    assert Path(dispatch["command"][4]) == bundle
    assert Path(dispatch["command"][5]) == result
    assert queue["native_sha256"] == preflight["native_sha256"]
    assert dispatch["command"][dispatch["command"].index("--native-sha") + 1] == queue["native_sha256"]
    sources = {
        "runner": root / "run_powerlaw_control_208.py",
        "adapter": farm / "adapter/jetfit/models/powerlawJetVegasDylanSpectrum.py",
        "base": farm / "adapter/jetfit/models/powerlawVegas.py",
        "ampy": farm / "adapter/jetfit/ampy.py",
        "mcmc": farm / "adapter/jetfit/mcmc/mcmc.py",
    }
    assert queue["source_sha256"].keys() == sources.keys()
    for label, path in sources.items():
        assert sha256(path) == queue["source_sha256"][label], label
    for name, expected in pins["sha256"].items():
        assert sha256(bundle / name) == expected, name
    assert pins["seed_provenance"]["old_vegas_version"] == "2.0.7"
    assert queue["workers"] == preflight["workers"] == complete["workers"]
    assert pins["medium"] == preflight["medium"] == complete["medium"] == "powerlaw_n017_k"
    assert pins["anchor_seconds"] == preflight["anchor_seconds"] == complete["anchor_seconds"] == 0.01
    assert preflight["pilot"] is False
    assert len(preflight["first_walker_log_posterior_by_temperature"]) == 5
    assert np.isfinite(preflight["first_walker_log_posterior_by_temperature"]).all()
    settings = tomllib.loads((bundle / "mcmc_settings.toml").read_text())["sampler"]
    assert settings["name"] == "parallel_tempered"
    assert settings["num_walkers"] == complete["walkers"] == 100
    assert settings["ntemps"] == complete["temperatures"] == 5
    assert settings["run_length"] == complete["run_length"]
    assert settings["burn_length"] == complete["burn_length"]
    ndim = len(pins["fitting_parameters"])
    with np.load(result / "chain.npz", allow_pickle=False) as data:
        chain = data["chain"]
        lnprob = data["lnprob"]
        betas = data["betas"]
    assert chain.shape == (settings["run_length"], 100, ndim)
    assert lnprob.shape == chain.shape[:2] and betas.shape == (5,)
    assert np.isfinite(chain).all() and np.isfinite(lnprob).all() and np.isfinite(betas).all()
    with np.load(result / "pt_resume_state.npz", allow_pickle=False) as data:
        assert str(data["phase"].item()) == "production"
        assert int(data["completed_iterations"]) == int(data["target_iterations"]) == settings["run_length"]
        assert np.array_equal(data["chain"], chain)
        assert np.array_equal(data["lnprob"], lnprob)
        last_pos = data["last_pos"]
    assert last_pos.shape == (5, 100, ndim) and np.isfinite(last_pos).all()
    stdout = (case / "stdout.log").read_text()
    stderr = (case / "stderr.log").read_text()
    assert stdout.count(f"CHAIN_FINISHED_208_CONTROL {event}") == 1
    assert not any(text in stderr for text in ("Traceback", "RuntimeWarning", "Error:"))
    assert (farm / "guard_v2.stderr").stat().st_size == 0
    return {
        "event": event,
        "vegas_version": "2.0.8",
        "medium": "powerlaw_n017_k",
        "status": "chain-file validated; convergence and model comparison pending",
        "host": queue["host"],
        "dispatch_elapsed_s": dispatch["elapsed_s"],
        "iterations": settings["run_length"],
        "burn_iterations": settings["burn_length"],
        "walkers": 100,
        "temperatures": 5,
        "dimension": ndim,
        "native_sha256": queue["native_sha256"],
        "bundle_pins_sha256": sha256(bundle / "pins.json"),
        "chain_sha256": sha256(result / "chain.npz"),
        "checkpoint_sha256": sha256(result / "pt_resume_state.npz"),
        "stderr_bytes": len(stderr.encode()),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("event")
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    report = validate(args.root.resolve(), args.event)
    if args.report:
        with args.report.open("x") as stream:
            stream.write(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
