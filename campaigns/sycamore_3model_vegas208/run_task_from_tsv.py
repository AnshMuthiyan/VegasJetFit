#!/usr/bin/env python3
"""Launch one VegasJetFit MCMC task selected from a campaign tasks*.tsv file."""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
import shlex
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

    case_dir = _REPO_ROOT / rel_case
    out_dir = _REPO_ROOT / rel_out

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

    if args.dry_run:
        print(f"[DRY-RUN] array={task_id} P={prio} {event}/{variant} -> {rel_out}")
        print(shlex.join(cmd))
        return 0

    out_dir.mkdir(parents=True, exist_ok=True)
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
