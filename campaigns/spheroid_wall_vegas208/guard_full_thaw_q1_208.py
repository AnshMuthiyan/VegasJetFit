"""Finite, non-overwriting 2.0.8 queue; stop on the first failed event."""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import time


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("queue", type=Path)
    parser.add_argument("bundles", type=Path)
    parser.add_argument("--events", nargs="+", required=True)
    parser.add_argument("--python", required=True)
    parser.add_argument("--native-sha", required=True)
    parser.add_argument("--adapter", type=Path, required=True)
    parser.add_argument("--adapter-sha", required=True)
    parser.add_argument("--base-sha", required=True)
    parser.add_argument("--ampy-sha", required=True)
    parser.add_argument("--mcmc-sha", required=True)
    parser.add_argument("--runner-sha", required=True)
    parser.add_argument("--site", action="append", default=[])
    parser.add_argument("--workers", type=int, required=True)
    parser.add_argument("--guard-seconds", type=int, default=604800)
    args = parser.parse_args()
    runner = Path(__file__).with_name("run_full_thaw_q1_208.py")
    sources = {
        "runner": (runner, args.runner_sha),
        "adapter": (args.adapter / "jetfit/models/structuredSpheroidShellVegasDylanSpectrum.py", args.adapter_sha),
        "base": (args.adapter / "jetfit/models/powerlawVegas.py", args.base_sha),
        "ampy": (args.adapter / "jetfit/ampy.py", args.ampy_sha),
        "mcmc": (args.adapter / "jetfit/mcmc/mcmc.py", args.mcmc_sha),
    }
    for label, (path, expected) in sources.items():
        if sha256(path) != expected:
            raise ValueError(f"{label} source SHA mismatch")
    if args.workers < 1 or args.guard_seconds < 3600:
        raise ValueError("Invalid workers or guard")
    if not args.site:
        raise ValueError("An explicit 2.0.8 package path is required")
    if "vegasafterglow-2.0.8" not in args.site[0]:
        raise ValueError("2.0.8 package path must be first on PYTHONPATH")
    for event in args.events:
        if not event.isalnum() or not (args.bundles / event / "pins.json").is_file():
            raise ValueError(f"Missing event bundle {event}")
    if args.queue.exists():
        raise FileExistsError(args.queue)
    args.queue.mkdir(parents=True)
    environment = dict(os.environ)
    environment["PYTHONPATH"] = os.pathsep.join([args.site[0], str(args.adapter)] + args.site[1:])
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
        environment[key] = "1"
    record = {
        "host": os.uname().nodename, "pid": os.getpid(),
        "started_utc": datetime.now(timezone.utc).isoformat(),
        "events": args.events, "workers": args.workers,
        "guard_seconds_per_event": args.guard_seconds,
        "vegas_version": "2.0.8", "source_sha256": {name: expected for name, (_, expected) in sources.items()},
        "native_sha256": args.native_sha, "site_paths": args.site, "status": "running",
    }
    write_json(args.queue / "queue.json", record)
    for event in args.events:
        farm = args.queue / event
        farm.mkdir(exist_ok=False)
        command = [args.python, "-B", str(runner), str(args.bundles / event),
                   str(farm / "result"), "--native-sha", args.native_sha,
                   "--workers", str(args.workers)]
        dispatch = {
            "event": event, "status": "running", "command": command,
            "started_utc": datetime.now(timezone.utc).isoformat(),
            "bundle_pins_sha256": sha256(args.bundles / event / "pins.json"),
        }
        write_json(farm / "dispatch.json", dispatch)
        began = time.monotonic()
        with (farm / "stdout.log").open("x") as stdout, (farm / "stderr.log").open("x") as stderr:
            process = subprocess.Popen(command, env=environment, stdout=stdout,
                                       stderr=stderr, start_new_session=True)
            try:
                dispatch["exit_code"] = process.wait(timeout=args.guard_seconds)
                dispatch["status"] = "finished" if dispatch["exit_code"] == 0 else "failed"
            except subprocess.TimeoutExpired:
                os.killpg(process.pid, signal.SIGTERM)
                try:
                    process.wait(timeout=30)
                except subprocess.TimeoutExpired:
                    os.killpg(process.pid, signal.SIGKILL)
                    process.wait()
                dispatch["exit_code"] = 124
                dispatch["status"] = "timeout"
        dispatch["elapsed_s"] = time.monotonic() - began
        dispatch["ended_utc"] = datetime.now(timezone.utc).isoformat()
        write_json(farm / "dispatch.json", dispatch)
        if dispatch["exit_code"] != 0:
            record["status"] = "failed"
            record["failed_event"] = event
            write_json(args.queue / "queue.json", record)
            return dispatch["exit_code"]
    record["status"] = "finished"
    record["ended_utc"] = datetime.now(timezone.utc).isoformat()
    write_json(args.queue / "queue.json", record)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
