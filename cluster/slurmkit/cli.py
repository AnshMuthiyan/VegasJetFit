"""cluster [-C FOLDER] COMMAND: jobs of a campaign's jobs.toml on Sycamore."""
import argparse
import os
import shlex
import subprocess
import sys

from . import Error, env, jobs, node, queue, registry, remote, site, submit


def parser():
    p = argparse.ArgumentParser(prog="cluster", description="Jobs of a campaign's jobs.toml on Sycamore (cluster/README.md).")
    p.add_argument("-C", dest="folder", default=".", metavar="FOLDER", help="folder of the jobs.toml, or the file (default: here)")
    sub = p.add_subparsers(dest="command", required=True, metavar="COMMAND")

    def add(name, text, *names):
        s = sub.add_parser(name, help=text, description=text)
        for n in names:
            s.add_argument("job", metavar="JOB", **({"nargs": n} if n else {}))
        return s

    add("jobs", "list the campaign's jobs")
    add("setup", "login node: build or update the venv")
    for s in (add("submit", "submit jobs in this order, each one's `after` as a Slurm dependency", "+"),
              add("run", "run one job in the foreground (srun); not recorded", None)):
        s.add_argument("--cpus", type=int)
        s.add_argument("--mem")
        s.add_argument("--time")
        s.add_argument("--partition")
        s.add_argument("--array")
        s.add_argument("--dry-run", action="store_true", help="print the Slurm command only")
        if s.prog.endswith("submit"):
            s.add_argument("--after", action="append", default=[], metavar="DEP",
                           help="extra Slurm dependency, e.g. afterany:12345 (repeatable)")
    s = add("status", "the campaign's jobs, checkpoint progress, and the end of the newest log")
    s.add_argument("-f", "--follow", nargs="?", type=int, const=60, metavar="S",
                   help=f"repeat every S seconds (60; at least {queue.MIN_REFRESH}) until no job is left")
    add("log", "print the latest log of a job", None)
    add("cancel", "cancel a job's queued and running submissions", None)
    s = add("fetch", "laptop: replace a job's or array task's output folders from Sycamore", None)
    s.add_argument("--task", metavar="ID_OR_LABEL", help="array task ID (e.g. 3) or EVENT/VARIANT (e.g. 160131A/wall)")
    s.add_argument("--light", action="store_true", help="skip large chain.npz and pt_resume_state.npz files")
    s.add_argument("--force", action="store_true", help="replace even if local output folder has uncommitted git changes")
    s.add_argument(
        "--allow-missing-plots",
        action="store_true",
        help="allow fetching completed tasks even if plots/ is missing or incomplete on Sycamore",
    )
    s = add("_run", "used inside a job", None)
    s.add_argument("--no-record", action="store_true")
    return p


def command(a):
    project, facts = jobs.load(a.folder), site.load()
    if a.command == "jobs":
        for j in project.jobs.values():
            arr = f"  [{j.array}]" if j.array else ""
            print(f"{j.name:14}{j.cpus:>4} CPUs  {j.mem or j.mem_per_cpu + '/CPU':>8}  {j.time:>10}{arr:12}  {j.about}")
    elif a.command == "setup":
        env.build(project)
        print(f"venv ready: {project.venv_dir}")
    elif a.command in ("submit", "run"):
        names = a.job if a.command == "submit" else [a.job]
        chosen = [
            submit.resolve(
                project.job(n),
                facts,
                os.environ,
                cpus=a.cpus,
                mem=a.mem,
                time=a.time,
                partition=a.partition,
                array=a.array,
            )
            for n in names
        ]
        if not a.dry_run:
            env.verify(project, project.check)
        if a.command == "submit":
            extra_after = tuple(tok.strip() for raw in a.after for tok in raw.split(",") if tok.strip())
            submit.submit(project, chosen, facts, a.dry_run, extra_after=extra_after)
        else:
            argv = submit.srun_argv(project, chosen[0], facts)
            if not a.dry_run:
                return subprocess.run(argv).returncode
            print(shlex.join(argv))
    elif a.command == "status":
        queue.follow(lambda: queue.status(project), a.follow) if a.follow is not None else print(queue.status(project)[0])
    elif a.command == "log":
        entry = registry.latest(project, project.job(a.job))
        files = queue.log_files(project, entry) if entry else []
        if not files:
            raise Error(f"no log of {a.job} yet")
        print(f"== {files[-1]}\n{files[-1].read_text(errors='replace')}")
    elif a.command == "cancel":
        ids = sorted({q.array_id for q in queue.of(project, project.job(a.job), queue.queue())})
        queue.scancel(ids)
        print(f"cancelled {', '.join(ids)}" if ids else f"no {a.job} job queued or running")
    elif a.command == "fetch":
        remote.fetch(
            project,
            project.job(a.job),
            facts,
            task=a.task,
            light=a.light,
            force=a.force,
            require_plots=not a.allow_missing_plots,
        )
    elif a.command == "_run":
        return node.run(project, project.job(a.job), keep_record=not a.no_record)
    return 0


def main(argv=None):
    try:
        return command(parser().parse_args(argv))
    except Error as e:
        print(f"cluster: {e}", file=sys.stderr)
        return 1
    except KeyboardInterrupt:
        return 130
