"""On a compute node: the job wrapper (`cluster _run`), and helpers for a workload's own code."""
import json
import os
import shutil
import signal
import socket
import subprocess
import tempfile
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path

from . import Error, env, registry
from .jobs import checkout
from .site import seconds


def job_id():
    """'ARRAYJOB_TASK' for an array task, the job id otherwise, or 'local<pid>' outside Slurm."""
    e = os.environ
    if "SLURM_ARRAY_JOB_ID" in e:
        return f"{e['SLURM_ARRAY_JOB_ID']}_{e['SLURM_ARRAY_TASK_ID']}"
    return e.get("SLURM_JOB_ID", f"local{os.getpid()}")


def time_left_s():
    """Seconds to this task's time limit (squeue), or None outside Slurm or without a limit."""
    job = job_id()
    if job.startswith("local"):
        return None
    try:
        out = subprocess.run(["squeue", "-h", "-j", job, "-o", "%L"], capture_output=True, text=True, timeout=60).stdout
        return seconds(out.split()[0])
    except (OSError, subprocess.SubprocessError, IndexError, Error) as e:
        print(f"warning: no time limit ({e}); not draining", flush=True)
        return None


_DRAIN_SIGNALS = tuple(s for s in (getattr(signal, "SIGUSR1", None), signal.SIGTERM) if s is not None)


class Drain:
    """True once the job should stop taking new work: after USR1 (jobs.toml signal) or TERM."""

    def __init__(self, signals=_DRAIN_SIGNALS):
        self.asked = False
        for s in signals:
            signal.signal(s, self._ask)

    def _ask(self, *_):
        self.asked = True

    def __bool__(self):
        return self.asked


@contextmanager
def scratch(dest, keep=("*",)):
    """A folder on the node's own disk ($TMPDIR, wiped at job end). On leaving, also after an exception, matching top-level
    files are copied to dest atomically."""
    dest = Path(dest)
    with tempfile.TemporaryDirectory(prefix="slurmkit-") as tmp:
        tmp = Path(tmp)
        try:
            yield tmp
        finally:
            dest.mkdir(parents=True, exist_ok=True)
            for f in sorted({f for pattern in keep for f in tmp.glob(pattern) if f.is_file()}):
                part = dest / f".{f.name}.{job_id()}.part"
                shutil.copy2(f, part)
                part.replace(dest / f.name)


def _task_outputs(project, job, task):
    if task and job.tasks_tsv:
        row = project.resolve_task(job, task)
        if row["out_dir"]:
            return [row["out_dir"]]
    return project.outputs(job)


def run(project, job, keep_record=True):
    """Run the job's command in the project's cwd and venv; returns its exit code. The record goes to work/done/."""
    now = lambda: datetime.now().isoformat(sep=" ", timespec="seconds")  # noqa: E731
    cpus = os.environ.get("SLURM_CPUS_PER_TASK", str(job.cpus))
    task = os.environ.get("SLURM_ARRAY_TASK_ID", "")
    code = checkout(project)
    print(f"{project.slurm_name(job)} job {job_id()}: commit {code['commit'][:7]}{' with uncommitted changes' if code['dirty'] else ''}, "
          f"{socket.gethostname()}, {cpus} CPUs, {now()}", flush=True)
    log = project.work_dir / "logs" / f"{project.slurm_name(job)}-{job_id()}.log"
    outputs = _task_outputs(project, job, task)
    log_rel = log.resolve().relative_to(project.repo).as_posix()
    record = {
        "id": job_id(),
        "job": job.name,
        **code,
        "cpus": int(cpus),
        "host": socket.gethostname(),
        "started": now(),
        "finished": None,
        "exit": None,
        "outputs": outputs,
        "log": log_rel,
    }
    file = registry.record_file(project, job, task)
    files = registry.files_file(project, job, task)
    if keep_record:
        registry.write(file, json.dumps(record, indent=1) + "\n")
        files.unlink(missing_ok=True)   # the outputs are being rewritten
    child = subprocess.Popen(
        ["bash", "-euo", "pipefail", "-c", job.run.replace("{cpus}", cpus)],
        cwd=project.folder / project.cwd,
        env=env.activated(project),
    )
    if job.signal:   # Slurm signals the batch process only, which is this one
        for s in _DRAIN_SIGNALS:
            signal.signal(s, lambda number, _: child.send_signal(number))
    record.update(exit=child.wait(), finished=now())
    if keep_record:
        registry.write(file, json.dumps(record, indent=1) + "\n")
        if record["exit"] == 0 and outputs and (not task or job.tasks_tsv):
            listed = [file.resolve().relative_to(project.repo).as_posix(), *outputs, log_rel]
            registry.write(files, "\n".join(listed) + "\n")
    print(f"{'DONE' if record['exit'] == 0 else 'FAILED (exit ' + str(record['exit']) + ')'} {project.slurm_name(job)} {now()}", flush=True)
    return record["exit"]
