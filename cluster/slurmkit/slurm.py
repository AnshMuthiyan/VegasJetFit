"""Slurm submissions that need no jobs.toml: describe one as a Request, then submit() it."""
import shlex
import subprocess
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path

from . import Error, registry


@dataclass(frozen=True)
class Request:
    name: str                    # Slurm job name
    command: tuple               # argv, run on the node
    partition: str
    cpus: int
    time: str
    mem: str = ""                # per job, or
    mem_per_cpu: str = ""        # per CPU
    log: str = ""                # sbatch -o: %j is the job ID; %A_%a in an array
    array: str = ""              # sbatch --array, e.g. "0-99%20"
    signal: str = ""             # sbatch --signal, e.g. "B:USR1@300"
    after: tuple = ()            # dependencies that must all hold, e.g. ("afterok:12", "afterany:13:14")

    def __post_init__(self):
        if bool(self.mem) == bool(self.mem_per_cpu):
            raise Error(f"job {self.name}: give mem or mem_per_cpu")
        for field in ("command", "after"):
            if isinstance(getattr(self, field), str):   # a string would be taken apart into its characters
                raise Error(f"job {self.name}: {field} is a list, not a string")

    def options(self, site):
        """What sbatch and srun share."""
        args = ["-J", self.name, "-p", self.partition, "-c", str(self.cpus), "-t", self.time]
        args += [f"--mem={self.mem}"] if self.mem else [f"--mem-per-cpu={self.mem_per_cpu}"]
        return args + ([f"--account={site.account}"] if site.account else [])


def sbatch_argv(request, site):
    argv = ["sbatch", "--parsable", *request.options(site)]
    argv += [f"--array={request.array}"] if request.array else []
    argv += [f"--signal={request.signal}"] if request.signal else []
    argv += [f"--dependency={','.join(request.after)}"] if request.after else []
    argv += ["-o", str(request.log)] if request.log else []
    return [*argv, f"--wrap=exec {shlex.join(map(str, request.command))}"]


def srun_argv(request, site):
    return ["srun", *request.options(site), *map(str, request.command)]


def submit(request, site, record=None, **extra):
    """Submit and return the job ID. Refuses what the partition's limits would reject. With `record`, a JSON file of
    submitted jobs, append this one: its ID, name and resources, and `extra` (which wins)."""
    site.check(request.partition, request.cpus, request.time)
    if request.log:
        Path(request.log).parent.mkdir(parents=True, exist_ok=True)
    try:
        out = subprocess.run(sbatch_argv(request, site), capture_output=True, text=True)
    except OSError as e:
        raise Error(f"sbatch: {e} (this step runs on Sycamore)") from e
    if out.returncode:
        raise Error(f"sbatch: {out.stderr.strip()}")
    job = out.stdout.strip().split(";")[0]
    if record:
        try:
            registry.append(record, {"id": job, "name": request.name, "partition": request.partition, "cpus": request.cpus,
                                     "array": request.array, "submitted": datetime.now().isoformat(timespec="seconds"), **extra})
        except (OSError, ValueError, KeyError) as e:
            raise Error(f"job {job} ({request.name}) is submitted but could not be recorded in {record}: {e}") from e
    return job
