#!/usr/bin/env python3
"""Launch one VegasJetFit MCMC task selected from a campaign tasks*.tsv file."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shlex
import shutil
import socket
import subprocess
import sys
import threading

_REPO_ROOT = Path(__file__).resolve().parents[2]
_RUNNER = _REPO_ROOT / "campaigns/sycamore_3model_vegas208/run_sycamore_case.py"
_FILTER_PREFIX = "Warning: reverse shock ODE"


def _load_task(tsv_path: Path, task_id: str) -> dict[str, str]:
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if str(row.get("array_id", "")).strip() == task_id:
                return row
    raise SystemExit(f"ERROR: No task entry for array_id={task_id!r} in {tsv_path}")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _prepare_seeded_case_dir(case_dir: Path, out_dir: Path, seed_ckpt_path: Path) -> Path:
    """Stage a runtime case dir seeded with `last_pos` from `seed_ckpt_path` when starting fresh."""
    runtime_dir = out_dir / "_runtime_case"
    if (out_dir / "pt_resume_state.npz").exists():
        if (runtime_dir / "case.json").exists():
            return runtime_dir
        return case_dir

    if not seed_ckpt_path.is_file():
        print(f"WARNING: seed_ckpt not found ({seed_ckpt_path}); using bundled initial_positions.npy", flush=True)
        return case_dir

    import numpy as np

    runtime_dir.mkdir(parents=True, exist_ok=True)
    for fname in ("case.json", "model.toml", "mcmc_settings.toml", "obs.csv", "initial_positions.npy"):
        shutil.copy2(case_dir / fname, runtime_dir / fname)

    orig_pos = np.load(runtime_dir / "initial_positions.npy")
    with np.load(seed_ckpt_path, allow_pickle=False) as ckpt:
        if "last_pos" not in ckpt.files:
            raise ValueError(f"seed_ckpt {seed_ckpt_path} is missing 'last_pos' (keys: {ckpt.files})")
        last_pos = np.asarray(ckpt["last_pos"], dtype=float)
        if last_pos.shape != orig_pos.shape:
            raise ValueError(
                f"seed_ckpt {seed_ckpt_path} last_pos shape {last_pos.shape} != expected {orig_pos.shape}"
            )
        if not np.all(np.isfinite(last_pos)):
            raise ValueError(f"seed_ckpt {seed_ckpt_path} contains non-finite values in last_pos")
        phase = str(np.asarray(ckpt["phase"]).item()) if "phase" in ckpt.files else "unknown"
        done_it = int(ckpt["completed_iterations"]) if "completed_iterations" in ckpt.files else None

    np.save(runtime_dir / "initial_positions.npy", last_pos)

    cj_path = runtime_dir / "case.json"
    cj = json.loads(cj_path.read_text(encoding="utf-8"))
    cj.setdefault("sha256", {})
    cj["sha256"]["initial_positions.npy"] = _sha256(runtime_dir / "initial_positions.npy")
    cj["runtime_seed_ckpt"] = str(seed_ckpt_path)
    cj["runtime_seed_phase"] = phase
    cj["runtime_seed_completed_iterations"] = done_it
    cj_path.write_text(json.dumps(cj, indent=2) + "\n", encoding="utf-8", newline="\n")

    print(
        f"SEEDED_FROM_CHECKPOINT {seed_ckpt_path} phase={phase} completed_iterations={done_it} shape={last_pos.shape}",
        flush=True,
    )
    return runtime_dir


def _pump_filtered(stream, target) -> None:
    try:
        for line in stream:
            if not line.startswith(_FILTER_PREFIX):
                target.write(line)
                target.flush()
    finally:
        stream.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tasks_tsv", type=Path, help="Path to campaign tasks*.tsv (relative to repo root or absolute).")
    parser.add_argument("--workers", type=int, required=True, help="Parallel worker processes.")
    parser.add_argument("--task", default=None, help="Array task ID (default: $SLURM_ARRAY_TASK_ID).")
    parser.add_argument("--start-method", default="spawn", choices=("auto", "fork", "spawn", "forkserver"))
    parser.add_argument("--no-resume", action="store_true", help="Do not pass --resume to run_sycamore_case.py.")
    parser.add_argument("--dry-run", action="store_true", help="Print the resolved runner command without launching.")
    args = parser.parse_args(argv)

    task_id = args.task if args.task is not None else os.environ.get("SLURM_ARRAY_TASK_ID")
    if task_id is None:
        raise SystemExit("ERROR: Provide --task or set SLURM_ARRAY_TASK_ID.")

    tsv_path = args.tasks_tsv if args.tasks_tsv.is_absolute() else (_REPO_ROOT / args.tasks_tsv)
    if not tsv_path.is_file():
        raise SystemExit(f"ERROR: tasks TSV not found: {tsv_path}")

    row = _load_task(tsv_path, str(task_id).strip())
    event = (row.get("event") or "").strip()
    variant = (row.get("variant") or "").strip()
    rel_case = (row.get("case_dir") or "").replace("\\", "/").strip()
    rel_out = (row.get("out_dir") or row.get("output_dir") or "").replace("\\", "/").strip()
    prio = (row.get("priority") or "").strip()
    rel_seed_ckpt = (row.get("seed_ckpt") or "").replace("\\", "/").strip()

    case_dir = _REPO_ROOT / rel_case
    out_dir = _REPO_ROOT / rel_out

    if args.dry_run:
        extra = f" seed_ckpt={rel_seed_ckpt}" if rel_seed_ckpt else ""
        print(f"[DRY-RUN] array={task_id} P={prio} {event}/{variant} -> {rel_out}{extra}")
        cmd = [
            sys.executable,
            "-u",
            str(_RUNNER),
            str(case_dir),
            str(out_dir),
            "--workers",
            str(args.workers),
            "--start-method",
            args.start_method,
        ]
        if not args.no_resume:
            cmd.append("--resume")
        print(shlex.join(cmd))
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
    effective_case_dir = case_dir
    if rel_seed_ckpt:
        seed_path = Path(rel_seed_ckpt) if Path(rel_seed_ckpt).is_absolute() else (_REPO_ROOT / rel_seed_ckpt)
        effective_case_dir = _prepare_seeded_case_dir(case_dir, out_dir, seed_path)

    cmd = [
        sys.executable,
        "-u",
        str(_RUNNER),
        str(effective_case_dir),
        str(out_dir),
        "--workers",
        str(args.workers),
        "--start-method",
        args.start_method,
    ]
    if not args.no_resume:
        cmd.append("--resume")

    env = dict(os.environ)
    env.update(
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
        NUMEXPR_NUM_THREADS="1",
        MPLBACKEND="Agg",
        PYTHONUNBUFFERED="1",
    )

    print(
        f"TASK array={task_id} P={prio} event={event} variant={variant} "
        f"host={socket.gethostname()} cpus={args.workers}",
        flush=True,
    )
    proc = subprocess.Popen(
        cmd,
        cwd=_REPO_ROOT,
        env=env,
        stderr=subprocess.PIPE,
        text=True,
        bufsize=1,
    )
    pump = threading.Thread(target=_pump_filtered, args=(proc.stderr, sys.stderr), daemon=True)
    pump.start()
    rc = proc.wait()
    pump.join(timeout=5)
    return rc


if __name__ == "__main__":
    raise SystemExit(main())
