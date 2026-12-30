"""What was submitted and how it ended, in a project's work folder.

  work/jobs.json              every submitted job, oldest first (written on the login node, under a lock)
  work/done/JOB.json          the job's last run (JOB.TASK.json for an array task), written on the node: exit is null
                              until it ends, so a run killed by Slurm stays null
  work/done/JOB.files         its record, outputs and log, for fetch; only after exit 0
  work/done/JOB.TASK.files    same for an array task when tasks_tsv is set
"""
import json
import os
from pathlib import Path

try:
    import fcntl
except ImportError:  # Windows: stdlib has no fcntl; atomic temp-file replace still protects writes.
    fcntl = None


def write(path, text):
    """Replace a file in one step."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.{os.getpid()}.tmp")
    tmp.write_text(text, encoding="utf-8", newline="\n")
    tmp.replace(path)


def read(file):
    """The entries of a file of submitted jobs, oldest first; none if there is no file."""
    file = Path(file)
    return json.loads(file.read_text(encoding="utf-8"))["jobs"] if file.exists() else []


def append(file, entry):
    """Add one entry, under a lock beside the file (jobs.json: jobs.lock) when POSIX flock is available."""
    file = Path(file)
    file.parent.mkdir(parents=True, exist_ok=True)
    if fcntl is not None:
        with open(file.with_suffix(".lock"), "w", encoding="utf-8") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX)
            write(file, json.dumps({"jobs": [*read(file), entry]}, indent=1) + "\n")
    else:
        write(file, json.dumps({"jobs": [*read(file), entry]}, indent=1) + "\n")


def jobs_file(project):
    return project.work_dir / "jobs.json"


def entries(project):
    return read(jobs_file(project))


def latest(project, job):
    return next((e for e in reversed(entries(project)) if e["job"] == job.name), None)


def record_file(project, job, task=""):
    return project.work_dir / "done" / (f"{job.name}.{task}.json" if task else f"{job.name}.json")


def files_file(project, job, task=""):
    return project.work_dir / "done" / (f"{job.name}.{task}.files" if task else f"{job.name}.files")


def record(project, job, task=""):
    file = record_file(project, job, task)
    return json.loads(file.read_text(encoding="utf-8")) if file.exists() else None
