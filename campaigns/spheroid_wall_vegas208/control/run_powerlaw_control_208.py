"""Fresh VEGAS 2.0.8 power-law-medium control seeded from the 2.0.7 posterior."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import tomllib

import numpy as np
import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_posterior_fn
from jetfit.mcmc.parameters import Parameters


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--native-sha", required=True)
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--pilot", action="store_true")
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    pins = json.loads((args.bundle / "pins.json").read_text())
    if pins.get("seed_provenance", {}).get("old_vegas_version") != "2.0.7":
        raise ValueError("Missing distinct 2.0.7 control seed provenance")
    for name, expected in pins["sha256"].items():
        if sha256(args.bundle / name) != expected:
            raise ValueError(f"Bundle SHA mismatch: {name}")
    if VegasAfterglow.__version__ != "2.0.8" or sha256(native.__file__) != args.native_sha:
        raise ValueError("VEGAS version or host-native binary differs from pin")
    config = tomllib.loads((args.bundle / "model.toml").read_text())
    if config["name"] != "PowerlawJetVegasDylanSpectrumModel":
        raise ValueError("Control requires the historical power-law medium")
    medium_names = {p["name"] for p in config["model"]}
    if not {"n017", "k"} <= medium_names or {"R_bubble", "q", "n_bubble", "omega"} & medium_names:
        raise ValueError("Control medium parameters drifted")
    params = Parameters.from_toml(config)
    names = [{"category": p.category, "name": p.name} for p in params.fitting]
    if names != pins["fitting_parameters"]:
        raise ValueError("Fitting dimension or order drift")
    sampler = tomllib.loads((args.bundle / "mcmc_settings.toml").read_text())["sampler"]
    if sampler["name"] != "parallel_tempered" or sampler["num_walkers"] != 100 or sampler["ntemps"] != 5:
        raise ValueError("Historical PT settings drift")
    if args.workers < 1:
        raise ValueError("workers must be positive")
    positions = np.load(args.bundle / "initial_positions.npy", allow_pickle=False)
    expected_shape = (sampler["ntemps"], sampler["num_walkers"], len(names))
    if positions.shape != expected_shape or not np.isfinite(positions).all():
        raise ValueError(f"Initial-position shape/finite gate failed: {positions.shape}")
    ampy = Ampy(args.bundle / "obs.csv", params,
                model_kw={"request_anchor_seconds": pins["anchor_seconds"]},
                bandpass_integration="none")
    # A pilot evaluates one seeded point per temperature; the production
    # sampler independently checks every walker before burn-in.
    scores = [float(log_posterior_fn(positions[t, 0], params, ampy.mcmc.models))
              for t in range(sampler["ntemps"])]
    if not np.isfinite(scores).all():
        raise ValueError(f"Seed posterior nonfinite: {scores}")
    args.output.mkdir(parents=True, exist_ok=False)
    (args.output / "preflight.json").write_text(json.dumps({
        "event": pins["event"], "host": os.uname().nodename,
        "native_sha256": args.native_sha, "vegas_version": "2.0.8",
        "bundle_pins_sha256": sha256(args.bundle / "pins.json"),
        "seed_provenance": pins["seed_provenance"],
        "anchor_seconds": pins["anchor_seconds"], "medium": "powerlaw_n017_k",
        "dimension": len(names),
        "pilot": args.pilot, "first_walker_log_posterior_by_temperature": scores,
        "workers": args.workers, "sampler": sampler,
    }, indent=2) + "\n")
    print(f"PREFLIGHT_OK {pins['event']} dim={len(names)} scores={scores}", flush=True)
    if args.pilot:
        return
    ampy.run_mcmc(
        nwalkers=sampler["num_walkers"], iterations=sampler["run_length"],
        burn=sampler["burn_length"], sampler="parallel_tempered", workers=args.workers,
        ntemps=sampler["ntemps"], checkpoint_path=args.output / "pt_resume_state.npz",
        checkpoint_interval=sampler["checkpoint_interval"], initial_positions=positions,
    )
    ampy.mcmc.sampler.save(args.output / "chain.npz")
    (args.output / "completed.json").write_text(json.dumps({
        "event": pins["event"], "vegas_version": "2.0.8", "run_length": sampler["run_length"],
        "burn_length": sampler["burn_length"], "walkers": sampler["num_walkers"],
        "temperatures": sampler["ntemps"], "workers": args.workers,
        "medium": "powerlaw_n017_k", "anchor_seconds": pins["anchor_seconds"],
        "status": "chain-file complete, scientific interpretation pending",
    }, indent=2) + "\n")
    print(f"CHAIN_FINISHED_208_CONTROL {pins['event']}", flush=True)


if __name__ == "__main__":
    main()
