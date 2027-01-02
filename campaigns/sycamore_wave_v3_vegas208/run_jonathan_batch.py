#!/usr/bin/env python3
"""Standalone non-Slurm batch runner for Wave v3 tasks (for workstations/servers).

Examples
--------
# Run all 18 tasks in tasks_jonathan.tsv sequentially with 25 worker processes:
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25

# Split across 3 machines (tasks 0-5 on box 1, 6-11 on box 2, 12-17 on box 3):
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --start 0 --end 5
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --start 6 --end 11
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --start 12 --end 17

# Run specific burst/variant pairs only:
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 25 --only 130612A/wall 131030A/wall

# Quick 1-walker pilot check across all selected tasks (takes ~1-2 min total):
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --workers 4 --pilot

# Run the 2 local-server tasks (160131A/wall and 160131A/powerlaw):
python campaigns/sycamore_wave_v3_vegas208/run_jonathan_batch.py --tsv campaigns/sycamore_wave_v3_vegas208/tasks_local_2.tsv --workers 25
"""

from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

_CAMPAIGN_DIR = Path(__file__).resolve().parent
_REPO_ROOT = _CAMPAIGN_DIR.parents[1]
_RUNNER = _REPO_ROOT / "campaigns" / "sycamore_3model_vegas208" / "run_sycamore_case.py"
_DEFAULT_TSV = _CAMPAIGN_DIR / "tasks_jonathan.tsv"


def _load_rows(tsv_path: Path) -> list[dict[str, str]]:
    with tsv_path.open("r", encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tsv", type=Path, default=_DEFAULT_TSV, help="Task TSV file (default: tasks_jonathan.tsv).")
    parser.add_argument("--workers", type=int, default=25, help="Parallel worker processes per run (default: 25).")
    parser.add_argument("--start", type=int, default=None, help="First array_id (inclusive) to run.")
    parser.add_argument("--end", type=int, default=None, help="Last array_id (inclusive) to run.")
    parser.add_argument("--only", nargs="+", default=None, help="Specific EVENT/VARIANT names to run (e.g. 130612A/wall).")
    parser.add_argument("--pilot", action="store_true", help="Run fast 1-walker pilot preflight on each task and exit.")
    parser.add_argument("--skip-plots", action="store_true", help="Skip post-fit plot generation.")
    parser.add_argument("--no-resume", action="store_true", help="Do not pass --resume.")
    parser.add_argument("--dry-run", action="store_true", help="Print commands without executing.")
    args = parser.parse_args(argv)

    tsv_path = args.tsv if args.tsv.is_absolute() else (_REPO_ROOT / args.tsv)
    if not tsv_path.is_file():
        raise SystemExit(f"ERROR: TSV not found: {tsv_path}")

    rows = _load_rows(tsv_path)
    selected = []
    only_set = set(args.only) if args.only else None
    for r in rows:
        aid = int(r["array_id"])
        label = f"{r['event'].strip()}/{r['variant'].strip()}"
        if args.start is not None and aid < args.start:
            continue
        if args.end is not None and aid > args.end:
            continue
        if only_set is not None and label not in only_set:
            continue
        selected.append(r)

    if not selected:
        raise SystemExit("ERROR: No tasks matched your filter.")

    print(f"Selected {len(selected)} task(s) from {tsv_path.name} (workers={args.workers}):", flush=True)
    for r in selected:
        print(f"  [{int(r['array_id']):2d}] {r['event']}/{r['variant']} -> {r['out_dir']}", flush=True)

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

    failures = []
    for idx, r in enumerate(selected, 1):
        label = f"{r['event'].strip()}/{r['variant'].strip()}"
        case_dir = _REPO_ROOT / r["case_dir"].replace("\\", "/").strip()
        out_dir = _REPO_ROOT / r["out_dir"].replace("\\", "/").strip()

        if not args.pilot and (out_dir / "completed.json").exists() and (out_dir / "chain.npz").exists():
            print(f"\n[{idx}/{len(selected)}] SKIP {label} (already complete at {out_dir})", flush=True)
            continue

        cmd = [
            sys.executable,
            "-u",
            str(_RUNNER),
            str(case_dir),
            str(out_dir),
            "--workers",
            str(args.workers),
            "--start-method",
            "spawn",
        ]
        if args.pilot:
            cmd.append("--pilot")
        elif not args.no_resume:
            cmd.append("--resume")
        if args.skip_plots:
            cmd.append("--skip-plots")

        print(f"\n[{idx}/{len(selected)}] RUN {label}", flush=True)
        print("  CMD:", shlex.join(cmd), flush=True)
        if args.dry_run:
            continue

        t0 = time.perf_counter()
        rc = subprocess.call(cmd, cwd=_REPO_ROOT, env=env)
        dt_min = (time.perf_counter() - t0) / 60.0
        if rc != 0:
            print(f"  FAILED {label} (exit={rc}, {dt_min:.1f} min)", flush=True)
            failures.append((label, rc))
        else:
            print(f"  DONE {label} ({dt_min:.1f} min)", flush=True)

    if failures:
        print("\nFAILURES:", failures, flush=True)
        return 1
    print("\nALL SELECTED TASKS FINISHED CLEANLY.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
