"""The jobs of a jobs.toml as Slurm requests: sbatch for submitted jobs, srun for one run in the foreground."""
import shlex
from dataclasses import replace

from . import Error, queue, registry, slurm
from .jobs import checkout
from .site import CLUSTER, env_override


def resolve(job, site, environ, **overrides):
    """The job with its partition filled in and limits checked.
    Order: CLI option, SYCAMORE_PARTITION, SORT_PARTITION, jobs.toml, site.toml."""
    given = {k: v for k, v in overrides.items() if v}
    if "mem" in given:
        given["mem_per_cpu"] = ""
    given.setdefault("partition", env_override("partition", environ) or job.partition or site.partition)
    job = replace(job, **given)
    site.check(job.partition, job.cpus, job.time)
    return job


def request(project, job, *options, dependency="", extra_after=()):
    """The job as `cluster _run` on a node, with the options given to _run."""
    log = project.work_dir / "logs" / f"{project.slurm_name(job)}-{'%A_%a' if job.array else '%j'}.log"
    after = tuple(dict.fromkeys(d for d in (dependency, *extra_after) if d))
    return slurm.Request(
        name=project.slurm_name(job),
        command=(str(CLUSTER), "-C", str(project.file), "_run", *options, job.name),
        partition=job.partition,
        cpus=job.cpus,
        time=job.time,
        mem=job.mem,
        mem_per_cpu=job.mem_per_cpu,
        log=str(log),
        array=job.array,
        signal=job.signal,
        after=after,
    )


def srun_argv(project, job, site):
    return slurm.srun_argv(request(project, job, "--no-record"), site)


def _dependency(project, job, submitted, in_queue):
    """--dependency for `after`: on the job submitted in this call, else on its last submission if still queued."""
    if not job.dependency:
        return ""
    kind, name = job.dependency
    if name in submitted:
        return f"{kind}:{submitted[name]}"
    first = project.job(name)
    if rows := queue.of(project, first, in_queue):
        return f"{kind}:{rows[-1].array_id}"
    last = registry.latest(project, first)
    if last and (kind == "afterany" or (not last.get("array") and (r := registry.record(project, first))
                                        and r["id"] == last["id"] and r["exit"] == 0)):
        return ""
    raise Error(f"{job.name} runs after {name}, which has not succeeded; submit both: submit {name} {job.name}")


def submit(project, jobs, site, dry_run=False, extra_after=(), say=print):
    """Submit the jobs in the order given, recording each one. Refused while one of them is queued or running."""
    in_queue = [] if dry_run else queue.queue()
    for job in jobs:
        if queue.of(project, job, in_queue):
            raise Error(f"{project.slurm_name(job)} is already queued or running")
    code = {} if dry_run else checkout(project)
    if code.get("dirty"):
        say("note: the code has uncommitted changes; recorded with the job")
    clean_extra = tuple(tok.strip() for raw in extra_after for tok in str(raw).split(",") if tok.strip())
    submitted = {}
    for job in jobs:
        ask = request(project, job, dependency=_dependency(project, job, submitted, in_queue), extra_after=clean_extra)
        if dry_run:
            submitted[job.name] = f"<{job.name}>"
            say(shlex.join(slurm.sbatch_argv(ask, site)))
            continue
        submitted[job.name] = slurm.submit(ask, site, registry.jobs_file(project), job=job.name, **code, outputs=project.outputs(job))
        say(f"submitted {ask.name} as job {submitted[job.name]}")
    return submitted
