"""A campaign's jobs.toml: what to run, with which resources, and which folders it writes (../README.md)."""
import csv
import subprocess
import tomllib
from dataclasses import dataclass, field, fields
from pathlib import Path

from . import Error


@dataclass(frozen=True)
class Job:
    name: str
    run: str                     # bash; {cpus} is the job's CPU count
    cpus: int
    time: str
    mem: str = ""                # per job, or
    mem_per_cpu: str = ""        # per CPU
    partition: str = ""          # default: site.toml's
    array: str = ""              # sbatch --array, e.g. "0-15" or "0-99%20"
    after: str = ""              # "JOB" (afterok) or "afterany:JOB"
    signal: str = ""             # sbatch --signal, e.g. "B:USR1@300"; passed on to the command
    outputs: tuple = ()          # folders the job replaces, relative to jobs.toml
    tasks_tsv: str = ""          # optional TSV mapping array_id -> event, variant, case_dir, out_dir
    about: str = ""

    def __post_init__(self):
        if bool(self.mem) == bool(self.mem_per_cpu):
            raise Error(f"job {self.name}: give mem or mem_per_cpu")

    @property
    def dependency(self):
        """(afterok or afterany, job name), or None."""
        if not self.after:
            return None
        kind, _, name = self.after.rpartition(":")
        if kind not in ("", "afterok", "afterany"):
            raise Error(f"job {self.name}: after = {self.after!r}; use \"JOB\" or \"afterany:JOB\"")
        return kind or "afterok", name


@dataclass(frozen=True)
class Project:
    file: Path
    repo: Path
    name: str                    # prefix of the Slurm job names
    jobs: dict = field(repr=False)
    work: str = "work"           # logs, venv, registry; gitignored
    cwd: str = "."               # where the commands run, relative to jobs.toml
    venv: str = ""               # optional shared venv path, relative to jobs.toml (default: work/venv)
    requirements: str = ""       # of the venv, relative to jobs.toml
    python: str = ""             # a version: build the venv with uv; empty: the cluster's Python module
    check: str = ""              # Python statement that must work in the venv
    code: tuple = (".",)         # from the repo root: what the results depend on (dirty flag, commit comparison)

    @property
    def folder(self):
        return self.file.parent

    @property
    def work_dir(self):
        return self.folder / self.work

    @property
    def venv_dir(self):
        if self.venv:
            return (self.folder / self.venv).resolve()
        return self.work_dir / "venv"

    def slurm_name(self, job):
        return f"{self.name}-{job.name}"

    def job(self, name):
        if name not in self.jobs:
            raise Error(f"no job {name!r} in {self.file} (jobs: {', '.join(self.jobs)})")
        return self.jobs[name]

    def _rel_posix(self, path):
        return Path(path).resolve().relative_to(self.repo).as_posix()

    def outputs(self, job):
        """The job's output folders, relative to the repo root (POSIX slashes)."""
        return [self._rel_posix(self.folder / o) for o in job.outputs]

    def task_rows(self, job):
        """Read tasks_tsv for an array job and normalize case_dir/out_dir to repo-relative POSIX paths."""
        if not job.tasks_tsv:
            return []
        tsv = (self.folder / job.tasks_tsv).resolve()
        if not tsv.is_file():
            raise Error(f"job {job.name}: tasks_tsv not found: {tsv}")
        with tsv.open("r", encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        out = []
        for idx, row in enumerate(rows):
            tid = str(row.get("array_id", idx)).strip()
            event = (row.get("event") or "").strip()
            variant = (row.get("variant") or "").strip()
            raw_case = (row.get("case_dir") or "").replace("\\", "/").strip().rstrip("/")
            raw_out = (row.get("out_dir") or row.get("output_dir") or "").replace("\\", "/").strip().rstrip("/")
            out.append({
                **row,
                "array_id": tid,
                "event": event,
                "variant": variant,
                "case_dir": raw_case,
                "out_dir": raw_out,
                "label": f"{event}/{variant}" if event and variant else tid,
            })
        return out

    def resolve_task(self, job, selector):
        """Resolve an array task selector by array_id (e.g. '3') or EVENT/VARIANT (e.g. '160131A/wall')."""
        sel = str(selector).strip()
        rows = self.task_rows(job)
        for row in rows:
            if row["array_id"] == sel or row["label"].lower() == sel.lower():
                return row
        valid = ", ".join(f"{r['array_id']} ({r['label']})" for r in rows)
        raise Error(f"job {job.name}: unknown task {selector!r} (available: {valid})")

    def code_spec(self):
        """git pathspec of the code: without the jobs' outputs and the documentation."""
        written = sorted({o for job in self.jobs.values() for o in self.outputs(job)})
        return [*self.code, ":!*.md", *(f":!{o}" for o in written)]


def _known(cls, table, where, *reserved):
    allowed = {f.name for f in fields(cls)} - set(reserved)
    if unknown := set(table) - allowed:
        raise Error(f"{where}: unknown {', '.join(sorted(unknown))} (known: {', '.join(sorted(allowed))})")
    return {k: tuple(v) if isinstance(v, list) else v for k, v in table.items()}


def load(path="."):
    """The project of a jobs.toml, or of the folder it is in."""
    file = Path(path).resolve()
    file = file / "jobs.toml" if file.is_dir() else file
    if not file.is_file():
        raise Error(f"no {file}; run it from a folder with a jobs.toml, or pass -C FOLDER")
    try:
        data = tomllib.loads(file.read_text(encoding="utf-8"))
        project = _known(Project, data["project"], "[project]", "file", "repo", "jobs")
        jobs = {}
        for name, table in data["job"].items():
            jobs[name] = Job(name=name, **_known(Job, table, f"[job.{name}]", "name"))
            if (dep := jobs[name].dependency) and dep[1] not in data["job"]:
                raise Error(f"job {name}: after names an unknown job {dep[1]!r}")
        return Project(file=file, repo=Path(git(file.parent, "rev-parse", "--show-toplevel")).resolve(), jobs=jobs, **project)
    except (tomllib.TOMLDecodeError, KeyError, TypeError) as e:
        raise Error(f"{file}: {type(e).__name__}: {e}") from e


def git(folder, *args):
    out = subprocess.run(["git", "-C", str(folder), *args], capture_output=True, text=True)
    if out.returncode:
        raise Error(f"git {args[0]}: {out.stderr.strip()}")
    return out.stdout.strip()


def code_state(repo, pathspec=(".",)):
    """The commit, and whether tracked files of the git pathspec have uncommitted changes."""
    changes = git(repo, "status", "--porcelain", "--untracked-files=no", "--", *pathspec)
    return {"commit": git(repo, "rev-parse", "HEAD"), "dirty": bool(changes)}


def checkout(project):
    return code_state(project.repo, project.code_spec())
