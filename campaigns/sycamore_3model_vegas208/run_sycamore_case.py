#!/usr/bin/env python3
"""Run one Sycamore 25-core VegasAfterglow 2.0.8 MCMC case (powerlaw, wall, or wall_trotter_dust)."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import socket
import sys
import time
import tomllib

import numpy as np

os.environ.setdefault("MPLBACKEND", "Agg")

_REPO_ROOT = str(Path(__file__).resolve().parents[2])
if not sys.path or sys.path[0] != _REPO_ROOT:
    sys.path.insert(0, _REPO_ROOT)

import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native
from jetfit.ampy import Ampy
from jetfit.core.preflight import run_preflight
from jetfit.core.runtime import provenance as runtime_provenance
from jetfit.mcmc.mcmc import log_posterior_fn
from jetfit.mcmc.parameters import Parameters


_WORKER_STATE = {}


def _resolve_model_kw(model_name: str, anchor_seconds: float | None) -> dict:
    if model_name == "StructuredSpheroidShellVegasDylanSpectrumModel" and anchor_seconds is not None:
        return {"request_anchor_seconds": float(anchor_seconds)}
    return {}


def _init_preflight_worker(
    obs_path_str,
    model_toml_text,
    model_name,
    anchor_seconds,
    bandpass_integration,
    bandpass_nodes=16,
    bandpass_selective=None,
    generic_filter_policy=None,
):
    params = Parameters.from_toml(tomllib.loads(model_toml_text))
    ampy = Ampy(
        Path(obs_path_str),
        params,
        model_kw=_resolve_model_kw(model_name, anchor_seconds),
        bandpass_integration=bandpass_integration,
        bandpass_nodes=bandpass_nodes,
        bandpass_selective=bandpass_selective,
        generic_filter_policy=generic_filter_policy,
    )
    _WORKER_STATE["params"] = params
    _WORKER_STATE["models"] = ampy.mcmc.models


def _eval_preflight_walker(theta):
    lp = float(log_posterior_fn(theta, _WORKER_STATE["params"], _WORKER_STATE["models"]))
    return lp if np.isfinite(lp) else -np.inf


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _configure_start_method(requested: str) -> str:
    methods = mp.get_all_start_methods()
    if requested != "auto":
        method = requested if requested in methods else methods[0]
    elif os.name == "nt":
        method = "spawn"
    elif "spawn" in methods:
        method = "spawn"
    else:
        method = methods[0]

    current = mp.get_start_method(allow_none=True)
    if current is None:
        mp.set_start_method(method)
        return method
    return current


def _repair_initial_positions(
    positions: np.ndarray,
    obs_path: Path,
    model_toml_text: str,
    model_name: str,
    anchor_seconds: float | None,
    bandpass_integration: str,
    workers: int,
    params: Parameters,
    ampy: Ampy,
    seed: int,
    bandpass_nodes: int | None = 16,
    bandpass_selective: bool | None = None,
    generic_filter_policy: str | None = None,
) -> tuple[np.ndarray, int, list[float]]:
    """Verify every seed walker has a finite log-posterior; repair rare invalid walkers."""
    ntemps, nwalkers, ndim = positions.shape
    flat_thetas = [positions[t, w] for t in range(ntemps) for w in range(nwalkers)]

    if workers > 1:
        with ProcessPoolExecutor(
            max_workers=workers,
            initializer=_init_preflight_worker,
            initargs=(
                str(obs_path),
                model_toml_text,
                model_name,
                anchor_seconds,
                bandpass_integration,
                bandpass_nodes,
                bandpass_selective,
                generic_filter_policy,
            ),
        ) as executor:
            flat_scores = list(executor.map(_eval_preflight_walker, flat_thetas))
    else:
        flat_scores = [
            float(log_posterior_fn(theta, params, ampy.mcmc.models))
            for theta in flat_thetas
        ]

    scores = np.asarray(flat_scores, dtype=float).reshape(ntemps, nwalkers)
    repaired = 0
    out = positions.copy()
    rng = np.random.default_rng(seed)

    for t in range(ntemps):
        valid_mask = np.isfinite(scores[t])
        if not valid_mask.any():
            raise ValueError(f"All {nwalkers} initial walkers had non-finite log_posterior at temperature {t}")
        valid_indices = np.flatnonzero(valid_mask)
        best_idx = int(valid_indices[np.argmax(scores[t, valid_indices])])
        for w in np.flatnonzero(~valid_mask):
            # Try tiny perturbation around valid walkers; fall back to exact valid walker.
            donor = out[t, int(rng.choice(valid_indices))]
            chosen = out[t, best_idx]
            for _ in range(10):
                cand = donor + rng.normal(0.0, 1.0e-5, size=ndim)
                lp = float(log_posterior_fn(cand, params, ampy.mcmc.models))
                if np.isfinite(lp):
                    chosen = cand
                    scores[t, w] = lp
                    break
            else:
                scores[t, w] = scores[t, best_idx]
            out[t, w] = chosen
            repaired += 1

    first_scores = [float(scores[t, 0]) for t in range(ntemps)]
    return out, repaired, first_scores


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case_dir", type=Path, help="Path to case directory containing case.json, model.toml, obs.csv, mcmc_settings.toml, initial_positions.npy.")
    parser.add_argument("output_dir", type=Path, help="Output directory for chains, checkpoints, diagnostics, and plots.")
    parser.add_argument("--workers", type=int, default=25, help="Parallel worker processes (default: 25).")
    parser.add_argument(
        "--start-method",
        default="auto",
        choices=("auto", "fork", "spawn", "forkserver"),
        help="Multiprocessing start method.",
    )
    parser.add_argument(
        "--bandpass-integration",
        default=None,
        choices=("none", "verified", "swift_uvot"),
        help="Bandpass integration mode (default: read from case.json, else 'none').",
    )
    parser.add_argument(
        "--bandpass-nodes",
        type=int,
        default=None,
        help="Bandpass quadrature nodes (default: read from case.json, else 16).",
    )
    parser.add_argument(
        "--bandpass-selective",
        action="store_true",
        default=None,
        help="Only bandpass-integrate filters reaching x_rest >= 3.3 um^-1 (default: read from case.json).",
    )
    parser.add_argument(
        "--generic-filter-policy",
        default=None,
        choices=("none", "canonical"),
        help="Generic filter response policy (default: read from case.json / model.toml).",
    )
    parser.add_argument("--pilot", action="store_true", help="Run preflight check on one walker per temperature and exit.")
    parser.add_argument(
        "--resume",
        action="store_true",
        help="Resume if pt_resume_state.npz exists; start fresh if not.",
    )
    parser.add_argument("--skip-plots", action="store_true", help="Skip generating post-fit plots inside run_sycamore_case.py.")
    args = parser.parse_args()

    case_dir = args.case_dir.resolve()
    output_dir = args.output_dir.resolve()

    if VegasAfterglow.__version__ != "2.0.8":
        raise RuntimeError(f"Expected VegasAfterglow==2.0.8, found {VegasAfterglow.__version__}")
    if args.workers < 1:
        raise ValueError("workers must be >= 1")

    case_meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
    for fname, expected_sha in case_meta["sha256"].items():
        actual_sha = sha256(case_dir / fname)
        if actual_sha != expected_sha:
            raise ValueError(f"Case SHA mismatch for {fname}: {actual_sha} != {expected_sha}")

    chain_file = output_dir / "chain.npz"
    completed_file = output_dir / "completed.json"
    checkpoint_file = output_dir / "pt_resume_state.npz"

    if not args.pilot and completed_file.exists() and chain_file.exists():
        print(f"ALREADY_COMPLETE {case_meta['event']}/{case_meta['variant']} -> {output_dir}", flush=True)
        return

    resuming = bool(args.resume and not args.pilot and checkpoint_file.exists())
    if not args.pilot and not args.resume and output_dir.exists() and any(output_dir.iterdir()):
        raise FileExistsError(f"Refusing to overwrite non-empty output directory without --resume: {output_dir}")

    mp_method = _configure_start_method(args.start_method)

    model_toml_text = (case_dir / "model.toml").read_text(encoding="utf-8")
    config = tomllib.loads(model_toml_text)
    params = Parameters.from_toml(config)
    names = [{"category": p.category, "name": p.name, "scale": str(p.scale.value)} for p in params.fitting]
    if names != case_meta["fitting_parameters"]:
        raise ValueError("Fitting parameter order or count drifted from case.json")

    sampler_cfg = tomllib.loads((case_dir / "mcmc_settings.toml").read_text(encoding="utf-8"))["sampler"]
    positions = np.load(case_dir / "initial_positions.npy", allow_pickle=False)
    expected_shape = (sampler_cfg["ntemps"], sampler_cfg["num_walkers"], len(names))
    if positions.shape != expected_shape or not np.isfinite(positions).all():
        raise ValueError(f"Initial-position shape/finiteness mismatch: {positions.shape} vs {expected_shape}")

    obs_path = case_dir / "obs.csv"
    model_kw = _resolve_model_kw(case_meta["model_name"], case_meta["anchor_seconds"])
    bp_integration = (
        args.bandpass_integration
        if args.bandpass_integration is not None
        else case_meta.get("bandpass_integration", "none")
    )
    bp_nodes = (
        args.bandpass_nodes
        if args.bandpass_nodes is not None
        else case_meta.get("bandpass_nodes", 16)
    )
    bp_selective = (
        args.bandpass_selective
        if args.bandpass_selective is not None
        else case_meta.get("bandpass_selective", None)
    )
    bp_generic_policy = (
        args.generic_filter_policy
        if args.generic_filter_policy is not None
        else case_meta.get("generic_filter_policy", None)
    )
    ampy = Ampy(
        obs_path,
        params,
        model_kw=model_kw,
        bandpass_integration=bp_integration,
        bandpass_nodes=bp_nodes,
        bandpass_selective=bp_selective,
        generic_filter_policy=bp_generic_policy,
    )

    output_dir.mkdir(parents=True, exist_ok=True)
    native_sha = sha256(Path(native.__file__))
    t0 = time.perf_counter()

    if args.pilot:
        scores = [
            float(log_posterior_fn(positions[t, 0], params, ampy.mcmc.models))
            for t in range(sampler_cfg["ntemps"])
        ]
        if not np.isfinite(scores).all():
            raise ValueError(f"Non-finite seed log_posterior in pilot: {scores}")
        elapsed = time.perf_counter() - t0
        preflight = {
            "event": case_meta["event"],
            "variant": case_meta["variant"],
            "array_id": case_meta["array_id"],
            "host": socket.gethostname(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "slurm_array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID"),
            "vegas_version": VegasAfterglow.__version__,
            "native_sha256": native_sha,
            "mp_start_method": mp_method,
            "workers": args.workers,
            "dimension": len(names),
            "pilot": True,
            "pilot_eval_seconds": elapsed,
            "first_walker_log_posterior_by_temperature": scores,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        }
        with (output_dir / "preflight_pilot.json").open("w", encoding="utf-8", newline="\n") as handle:
            json.dump(preflight, handle, indent=2)
            handle.write("\n")
        print(
            f"PREFLIGHT_OK {case_meta['event']}/{case_meta['variant']} "
            f"dim={len(names)} eval_s={elapsed:.3f} scores={scores}",
            flush=True,
        )
        return

    repaired_count = 0
    if not resuming:
        positions, repaired_count, first_scores = _repair_initial_positions(
            positions,
            obs_path=obs_path,
            model_toml_text=model_toml_text,
            model_name=case_meta["model_name"],
            anchor_seconds=case_meta["anchor_seconds"],
            bandpass_integration=bp_integration,
            workers=args.workers,
            params=params,
            ampy=ampy,
            seed=20261203 + int(case_meta["array_id"]),
            bandpass_nodes=bp_nodes,
            bandpass_selective=bp_selective,
            generic_filter_policy=bp_generic_policy,
        )
        preflight = {
            "event": case_meta["event"],
            "variant": case_meta["variant"],
            "array_id": case_meta["array_id"],
            "host": socket.gethostname(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "slurm_array_task_id": os.environ.get("SLURM_ARRAY_TASK_ID"),
            "vegas_version": VegasAfterglow.__version__,
            "native_sha256": native_sha,
            "mp_start_method": mp_method,
            "workers": args.workers,
            "dimension": len(names),
            "pilot": False,
            "bandpass_integration": bp_integration,
            "bandpass_nodes": bp_nodes,
            "bandpass_selective": bp_selective,
            "generic_filter_policy": bp_generic_policy,
            "repaired_initial_walkers": repaired_count,
            "first_walker_log_posterior_by_temperature": first_scores,
            "sampler": sampler_cfg,
            "omp_num_threads": os.environ.get("OMP_NUM_THREADS"),
        }
        with (output_dir / "preflight.json").open("w", encoding="utf-8", newline="\n") as handle:
            json.dump(preflight, handle, indent=2)
            handle.write("\n")
        try:
            pf_report = run_preflight(
                ampy.mcmc.models,
                params,
                mode="legacy",
                reference_theta=positions[0, 0],
            )
            with (output_dir / "run_provenance.json").open("w", encoding="utf-8", newline="\n") as handle:
                json.dump(
                    {
                        "provenance": runtime_provenance(ampy.mcmc.models.afg_model),
                        "preflight": pf_report,
                    },
                    handle,
                    indent=2,
                    default=str,
                )
                handle.write("\n")
        except Exception as exc:
            print(f"WARNING: run_provenance.json write failed ({type(exc).__name__}: {exc})", file=sys.stderr, flush=True)
        print(
            f"START {case_meta['event']}/{case_meta['variant']} "
            f"dim={len(names)} workers={args.workers} repaired={repaired_count}",
            flush=True,
        )
    else:
        print(
            f"RESUME {case_meta['event']}/{case_meta['variant']} "
            f"from {checkpoint_file} workers={args.workers}",
            flush=True,
        )

    ampy.run_mcmc(
        nwalkers=sampler_cfg["num_walkers"],
        iterations=sampler_cfg["run_length"],
        burn=sampler_cfg["burn_length"],
        sampler="parallel_tempered",
        workers=args.workers,
        ntemps=sampler_cfg["ntemps"],
        resume=resuming,
        checkpoint_path=checkpoint_file,
        checkpoint_interval=sampler_cfg["checkpoint_interval"],
        initial_positions=None if resuming else positions,
    )

    ampy.mcmc.sampler.save(chain_file)
    total_wall_seconds = time.perf_counter() - t0

    with np.load(chain_file, allow_pickle=False) as ch:
        lnprob = np.asarray(ch["lnprob"], dtype=float)
        nmap = float(-2.0 * np.nanmax(lnprob))
    best_params = ampy.get_best_params()
    best_payload = {"nmap": nmap, **best_params}
    with (output_dir / "best_fit.json").open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(best_payload, handle, indent=2)
        handle.write("\n")

    completed = {
        "event": case_meta["event"],
        "variant": case_meta["variant"],
        "array_id": case_meta["array_id"],
        "model_name": case_meta["model_name"],
        "source_extinction_model": case_meta["source_extinction_model"],
        "vegas_version": VegasAfterglow.__version__,
        "native_sha256": native_sha,
        "host": socket.gethostname(),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "workers": args.workers,
        "resumed": resuming,
        "repaired_initial_walkers": repaired_count,
        "run_length": sampler_cfg["run_length"],
        "burn_length": sampler_cfg["burn_length"],
        "walkers": sampler_cfg["num_walkers"],
        "temperatures": sampler_cfg["ntemps"],
        "anchor_seconds": case_meta["anchor_seconds"],
        "wall_seconds_this_invocation": total_wall_seconds,
        "nmap": nmap,
        "status": "complete",
    }
    with completed_file.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(completed, handle, indent=2)
        handle.write("\n")
    print(f"CHAIN_FINISHED {case_meta['event']}/{case_meta['variant']} nmap={nmap:.4f}", flush=True)

    if not args.skip_plots:
        try:
            from campaigns.sycamore_3model_vegas208.plot_sycamore_case import plot_case

            plot_dir = output_dir / "plots"
            plot_case(case_dir, output_dir, plot_dir, walker_profiles=0)
            print(f"PLOTS_FINISHED {case_meta['event']}/{case_meta['variant']} -> {plot_dir}", flush=True)
        except Exception as exc:
            print(f"WARNING: Post-fit plotting failed ({type(exc).__name__}: {exc})", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main()
