"""Laptop side: copy finished job or array-task outputs from Sycamore in one ssh connection (Windows & POSIX safe)."""
import json
import shlex
import shutil
import subprocess
import tarfile
import tempfile
from datetime import datetime
from pathlib import Path

from . import Error, registry
from .jobs import git

LIGHT_EXCLUDES = ("*/chain.npz", "*/pt_resume_state.npz")
REQUIRED_PLOT_FILES = (
    "plots/fit_diagnostics.json",
    "plots/light_curve.pdf",
    "plots/corner_core.pdf",
)


def onyen(host):
    """The login ssh would use for the host (from its configuration; no connection)."""
    if "@" in host and not host.startswith("-"):
        user = host.split("@", 1)[0]
        if len(user) >= 2:
            return user
    out = subprocess.run(["ssh", "-G", host], capture_output=True, text=True).stdout
    user = next((line.split()[1] for line in out.splitlines() if line.startswith("user ")), "")
    if len(user) < 2:
        raise Error(f"ssh has no user for {host}: set SYCAMORE_HOST=<onyen>@sycamore.unc.edu")
    return user


def _tar_excludes(light):
    if not light:
        return ""
    return " ".join(f"--exclude={shlex.quote(pat)}" for pat in LIGHT_EXCLUDES) + " "


def _stream_tar(host, remote_script, into):
    """Run remote_script over one ssh connection and extract its gzipped tar stream into `into`."""
    with subprocess.Popen(["ssh", host, remote_script], stdout=subprocess.PIPE) as ssh:
        problem = None
        try:
            with tarfile.open(fileobj=ssh.stdout, mode="r|gz") as tar:
                tar.extractall(into, filter="data")
        except tarfile.TarError as e:
            problem = e
            if ssh.stdout is not None:
                ssh.stdout.read()
    if ssh.returncode == 4:
        raise Error(
            f"nothing fetched from {host}: completed run(s) are missing plots/ on Sycamore "
            "(pass --allow-missing-plots to override)"
        )
    if ssh.returncode == 3:
        raise Error(f"nothing fetched from {host}: no completed tasks ready on Sycamore")
    if ssh.returncode or problem:
        raise Error(f"nothing fetched from {host} ({problem or f'ssh exit code {ssh.returncode}'})")


def _download_single(project, job, site, into, light=False):
    listed = shlex.quote(registry.files_file(project, job).resolve().relative_to(project.repo).as_posix())
    clone = shlex.quote(site.clone_of(onyen(site.host)))
    script = (
        f"cd {clone} && if [ -f {listed} ]; then tar {_tar_excludes(light)}-czf - -T {listed}; "
        f"else echo 'the last run of {job.name} has not finished successfully' >&2; exit 3; fi"
    )
    _stream_tar(site.host, script, into)


def _download_tasks(project, job, rows, site, into, light=False, require_all=False, require_plots=True):
    """Fetch completed array tasks in one ssh connection.
    Checks work/done/JOB.<id>.files first, falling back to <out_dir>/completed.json so legacy .sbatch runs also work."""
    clone = shlex.quote(site.clone_of(onyen(site.host)))
    checks = []
    for r in rows:
        tid = r["array_id"]
        out_dir = r["out_dir"]
        label = r["label"]
        files_rel = registry.files_file(project, job, tid).resolve().relative_to(project.repo).as_posix()
        comp_rel = f"{out_dir}/completed.json"
        q_files = shlex.quote(files_rel)
        q_comp = shlex.quote(comp_rel)
        q_out = shlex.quote(out_dir)
        if require_plots:
            plot_test = " && ".join(f"[ -f {shlex.quote(f'{out_dir}/{rel}')} ]" for rel in REQUIRED_PLOT_FILES)
            q_warn = shlex.quote(
                f"WARNING: skipping {label}: completed on Sycamore, but plots/ is missing or incomplete "
                "(still plotting or plot_case failed; pass --allow-missing-plots to fetch without plots)"
            )
            checks.append(
                f"if [ -f {q_files} ] || [ -f {q_comp} ]; then "
                f"if {plot_test}; then "
                f"if [ -f {q_files} ]; then cat {q_files} >> \"$list\"; else echo {q_out} >> \"$list\"; fi; found=1; "
                f"else echo {q_warn} >&2; missing_plots=1; fi; fi"
            )
        else:
            checks.append(
                f"if [ -f {q_files} ]; then cat {q_files} >> \"$list\"; found=1; "
                f"elif [ -f {q_comp} ]; then echo {q_out} >> \"$list\"; found=1; fi"
            )
    if require_all:
        fail_msg = f"task {rows[0]['label']} has not finished successfully on Sycamore"
        fail_msg_plots = f"task {rows[0]['label']} is missing required plots/ on Sycamore"
    else:
        fail_msg = f"no completed tasks found for {job.name} on Sycamore"
        fail_msg_plots = f"completed tasks for {job.name} are missing required plots/ on Sycamore"
    script = (
        f"cd {clone} && list=$(mktemp) && trap 'rm -f \"$list\"' EXIT && found=0 && missing_plots=0 && "
        + " && ".join(checks)
        + f" && if [ \"$found\" -eq 0 ]; then "
        + f"if [ \"$missing_plots\" -eq 1 ]; then echo {shlex.quote(fail_msg_plots)} >&2; exit 4; "
        + f"else echo {shlex.quote(fail_msg)} >&2; exit 3; fi; fi"
        + f" && tar {_tar_excludes(light)}-czf - -T \"$list\""
    )
    _stream_tar(site.host, script, into)


def _check_dirty_outputs(repo, outputs, force):
    if force or not outputs:
        return
    if changes := git(repo, "status", "--porcelain", "--", *outputs):
        raise Error(f"uncommitted changes in the output folder; commit/discard them or pass --force:\n{changes}")


def _replace_dir(src, dest, kept_root, rel_out):
    if dest.exists():
        backup = kept_root / rel_out
        backup.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(dest), str(backup))
    dest.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(src), str(dest))


def _warn_code_diff(project, record, say):
    if record.get("dirty"):
        say("WARNING: the run's code had uncommitted changes")
    commit = record.get("commit")
    if commit:
        same = subprocess.run(
            ["git", "-C", str(project.repo), "diff", "--quiet", commit, "HEAD", "--", *project.code_spec()],
            stderr=subprocess.DEVNULL,
        ).returncode == 0
        if not same:
            say(f"WARNING: the code differs between the run's commit {commit[:7]} and this checkout")


def fetch(project, job, site, task=None, light=False, force=False, require_plots=True, say=print):
    """Replace output folders with the last successful run on Sycamore; old folders move to work/replaced/."""
    if job.array and not job.tasks_tsv:
        raise Error(f"{job.name} is an array without tasks_tsv: fetch the job that gathers it")

    if job.tasks_tsv:
        rows = [project.resolve_task(job, task)] if task is not None else project.task_rows(job)
        target_outs = [r["out_dir"] for r in rows if r["out_dir"]]
        _check_dirty_outputs(project.repo, target_outs, force)
        project.work_dir.mkdir(parents=True, exist_ok=True)
        kept = project.work_dir / "replaced" / f"{job.name}-{datetime.now():%Y%m%d-%H%M%S}"
        fetched = []
        with tempfile.TemporaryDirectory(prefix="incoming-", dir=project.work_dir) as tmp:
            tmp = Path(tmp)
            _download_tasks(
                project, job, rows, site, tmp,
                light=light, require_all=(task is not None), require_plots=require_plots,
            )
            if require_plots:
                for r in rows:
                    src = tmp / r["out_dir"]
                    if not src.exists():
                        continue
                    missing_local = [p for p in REQUIRED_PLOT_FILES if not (src / p).is_file()]
                    if missing_local:
                        raise Error(
                            f"{r['label']} downloaded without required plot files ({', '.join(missing_local)}); "
                            "pass --allow-missing-plots to accept outputs without plots"
                        )
            for r in rows:
                rel_out = r["out_dir"]
                src = tmp / rel_out
                if not src.exists():
                    continue
                dest = project.repo / rel_out
                _replace_dir(src, dest, kept, rel_out)
                rec_rel = registry.record_file(project, job, r["array_id"]).resolve().relative_to(project.repo)
                rec_src = tmp / rec_rel
                if rec_src.exists():
                    rec_dst = project.repo / rec_rel
                    registry.write(rec_dst, rec_src.read_text(encoding="utf-8"))
                    rec = json.loads(rec_dst.read_text(encoding="utf-8"))
                    _warn_code_diff(project, rec, say)
                    log_src = tmp / rec["log"]
                    if log_src.exists():
                        log_dst = project.repo / rec["log"]
                        log_dst.parent.mkdir(parents=True, exist_ok=True)
                        shutil.move(str(log_src), str(log_dst))
                plots_dir = dest / "plots"
                n_plots = sum(1 for p in plots_dir.iterdir() if p.is_file()) if plots_dir.is_dir() else 0
                tags = (["light"] if light else []) + ([f"{n_plots} plot files"] if n_plots else ["WARNING: 0 plot files"])
                say(f"replaced {rel_out} ({', '.join(tags)})")
                fetched.append(r["label"])
        if not fetched:
            raise Error(f"no completed outputs downloaded for {job.name}")
        kept_msg = f"; old folders in {kept.relative_to(project.repo).as_posix()}" if kept.exists() else ""
        say(f"fetched {len(fetched)}/{len(rows)} task(s): {', '.join(fetched)}{kept_msg}")
        return

    outputs = project.outputs(job)
    if not outputs:
        raise Error(f"{job.name} has no outputs in {project.file}")
    _check_dirty_outputs(project.repo, outputs, force)
    project.work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="incoming-", dir=project.work_dir) as tmp:
        tmp = Path(tmp)
        _download_single(project, job, site, tmp, light=light)
        file = registry.record_file(project, job).resolve().relative_to(project.repo)
        registry.write(project.repo / file, (tmp / file).read_text(encoding="utf-8"))
        record = registry.record(project, job)
        if record["outputs"] != outputs:
            raise Error(f"the run wrote {record['outputs']}, but {project.file} says {outputs}")
        if missing := [o for o in outputs if not (tmp / o).exists()]:
            raise Error(f"the run left no {', '.join(missing)}")
        _warn_code_diff(project, record, say)
        kept = project.work_dir / "replaced" / f"{job.name}-{datetime.now():%Y%m%d-%H%M%S}"
        for o in outputs:
            _replace_dir(tmp / o, project.repo / o, kept, o)
            say(f"replaced {o}")
        log = project.repo / record["log"]
        log.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(tmp / record["log"]), str(log))
    say(f"run {record['id']} at commit {record['commit'][:7]}, finished {record['finished']}; log {record['log']}; "
        f"the old folder is in {kept.relative_to(project.repo).as_posix()}")
