"""This user's Slurm queue, joined with the registry and optional VegasJetFit MCMC checkpoint progress."""
import ast
import datetime
import getpass
import io
import json
import struct
import subprocess
import time
import zipfile
from dataclasses import dataclass
from pathlib import Path

from . import Error, registry
from .remote import REQUIRED_PLOT_FILES

FMT = "%F|%i|%P|%T|%j|%M|%R"
MIN_REFRESH = 30   # seconds; Slurm's controller is shared


@dataclass
class QJob:
    array_id: str     # the array job ID for array tasks, else the job ID (squeue %F): what the registry records
    job_id: str       # 123_4 for an array task
    partition: str
    state: str        # RUNNING, PENDING, SUSPENDED, ...
    name: str
    elapsed: str
    reason: str

    @property
    def short_state(self):
        return {"RUNNING": "R", "PENDING": "PD", "SUSPENDED": "S", "COMPLETING": "CG"}.get(self.state, self.state)


def queue():
    """This user's jobs, one per array task or pending array range. A failing squeue is an error, not an empty queue."""
    try:
        out = subprocess.run(["squeue", "-u", getpass.getuser(), "-h", "-o", FMT], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError) as e:
        raise Error(f"squeue: {e} (this step runs on Sycamore)") from e
    if out.returncode:
        raise Error(f"squeue: {out.stderr.strip()}")
    rows = (line.split("|", 6) for line in out.stdout.splitlines())
    return [QJob(*(x.strip() for x in row)) for row in rows if len(row) == 7]


def with_ids(ids, jobs):
    """The queue's rows of these job IDs (for an array, the array's)."""
    ids = {str(i) for i in ids}
    return [q for q in jobs if q.array_id in ids]


def of(project, job, jobs):
    """The queue's rows of one of the project's jobs."""
    return with_ids([e["id"] for e in registry.entries(project) if e["job"] == job.name], jobs)


def scancel(ids):
    if ids:
        subprocess.run(["scancel", *ids], check=True)


def _read_npy_scalar(raw):
    """Pure-stdlib reader for a scalar .npy array (v1/v2/v3) — avoids importing numpy."""
    if raw[:6] != b"\x93NUMPY":
        raise ValueError("not an npy stream")
    major, _minor = raw[6], raw[7]
    if major == 1:
        hlen = struct.unpack("<H", raw[8:10])[0]
        offset = 10
    elif major in (2, 3):
        hlen = struct.unpack("<I", raw[8:12])[0]
        offset = 12
    else:
        raise ValueError(f"unsupported npy version {major}")
    header_bytes = raw[offset:offset + hlen]
    header = ast.literal_eval(header_bytes.decode("latin1" if major < 3 else "utf-8").strip())
    descr = header["descr"]
    data = raw[offset + hlen:]
    endian = "<" if descr[0] in ("<", "|", "=") else ">"
    kind = descr[1]
    size = int(descr[2:])
    if kind in ("i", "u"):
        fmt_map = {1: "b", 2: "h", 4: "i", 8: "q"}
        ch = fmt_map[size]
        if kind == "u":
            ch = ch.upper()
        return struct.unpack(endian + ch, data[:size])[0]
    if kind == "f":
        fmt_map = {4: "f", 8: "d"}
        return struct.unpack(endian + fmt_map[size], data[:size])[0]
    if kind == "S":
        return data[:size].split(b"\x00", 1)[0].decode("utf-8", errors="replace")
    if kind == "U":
        enc = "utf-32-le" if endian == "<" else "utf-32-be"
        return data[:size * 4].decode(enc, errors="replace").split("\x00", 1)[0]
    raise ValueError(f"unsupported npy dtype {descr!r}")


def _fmt_mtime(path):
    return datetime.datetime.fromtimestamp(path.stat().st_mtime).strftime("%m-%d %H:%M")


def checkpoint_progress(out_dir):
    """Return (status_label, mtime_str) for a VegasJetFit output dir using stdlib only."""
    d = Path(out_dir)
    comp = d / "completed.json"
    if comp.exists():
        nmap_txt = ""
        try:
            nmap = json.loads(comp.read_text(encoding="utf-8")).get("nmap")
            if isinstance(nmap, (int, float)):
                nmap_txt = f" (nmap={nmap:.1f})"
        except (OSError, ValueError):
            pass
        plots_ok = all((d / rel).is_file() for rel in REQUIRED_PLOT_FILES)
        label = f"DONE{nmap_txt}" if plots_ok else f"NO_PLOTS{nmap_txt}"
        return label, _fmt_mtime(comp)

    ck = d / "pt_resume_state.npz"
    if ck.exists():
        mt = _fmt_mtime(ck)
        try:
            with zipfile.ZipFile(io.BytesIO(ck.read_bytes()), "r") as zf:
                names = set(zf.namelist())

                def get(key, default=None):
                    fname = f"{key}.npy"
                    if fname not in names:
                        return default
                    return _read_npy_scalar(zf.read(fname))

                phase = str(get("phase", "prod"))
                if phase == "burn":
                    b = int(get("burn_completed_iterations", 0))
                    bt = int(get("burn_target_iterations", 1000))
                    return f"BURN {b:4d}/{bt:<4d}", mt
                it = int(get("completed_iterations", 0))
                tgt = int(get("target_iterations", 5000))
                return f"PROD {it:4d}/{tgt:<4d}", mt
        except (OSError, zipfile.BadZipFile, ValueError, KeyError, struct.error):
            return "CKPT_BUSY/ERR", mt

    pre = d / "preflight.json"
    if pre.exists():
        return "PREFLIGHT", _fmt_mtime(pre)
    return "NOT STARTED", ""


def ended(project, job, entry):
    """How the job's last submission ended, for one that has left the queue."""
    if entry.get("array"):
        done_dir = project.work_dir / "done"
        done = [
            r
            for f in (done_dir.glob(f"{job.name}.*.json") if done_dir.exists() else ())
            if (r := registry.record(project, job, f.name[len(job.name) + 1:-5])) and r["id"].startswith(entry["id"] + "_")
        ]
        return f"left the queue: {sum(r['exit'] == 0 for r in done)} tasks done, {sum(r['exit'] != 0 for r in done)} not"
    r = registry.record(project, job)
    if not r or r["id"] != entry["id"]:
        return "left the queue without starting"
    if r["exit"] is None:
        return "stopped before it finished (time limit, memory or cancelled)"
    return f"done {r['finished']}" if r["exit"] == 0 else f"FAILED with exit code {r['exit']}"


def status(project, lines=15):
    """Text of the project's jobs, optional per-task MCMC checkpoint progress, and end of the newest log."""
    jobs, out, active, logs = queue(), [], False, []
    task_sections = []
    for job in project.jobs.values():
        entry = registry.latest(project, job)
        if entry:
            mine = of(project, job, jobs)
            active |= bool(mine)
            for q in mine:
                out.append(f"{job.name:14}{q.job_id:>14}  {q.partition:8}{q.state:11}{q.elapsed:>11}  {q.reason}")
            if not mine:
                out.append(f"{job.name:14}{entry['id']:>14}  {ended(project, job, entry)}")
            logs += log_files(project, entry)
        if job.tasks_tsv:
            rows = project.task_rows(job)
            lines_sec = [f"== {job.name} checkpoints ({job.tasks_tsv})"]
            done_n = 0
            for r in rows:
                prog, mt = checkpoint_progress(project.repo / r["out_dir"])
                if prog.startswith("DONE"):
                    done_n += 1
                mt_txt = f"  ({mt})" if mt else ""
                lines_sec.append(f"  [{r['array_id']:>2}] {r['label']:28s} {prog:24s}{mt_txt}")
            lines_sec[0] += f" — {done_n}/{len(rows)} DONE"
            task_sections.extend(lines_sec)
    if not out and not task_sections:
        out = ["nothing submitted yet"]
    elif not out:
        out = ["no jobs submitted via cluster registry yet"]
    if task_sections:
        out += ["", *task_sections]
    if logs:
        newest = max(logs, key=lambda f: f.stat().st_mtime)
        out += ["", f"== {newest}", *newest.read_text(errors="replace").splitlines()[-lines:]]
    return "\n".join(out), active


def follow(render, every, title=""):
    """Reprint render() -> (text, whether jobs are left) every `every` seconds, at least MIN_REFRESH,
    until no job is left twice in a row. An Error is shown and counts as jobs left."""
    every, idle = max(every, MIN_REFRESH), 0
    while idle < 2:
        try:
            text, active = render()
        except Error as e:
            text, active = str(e), True
        print(f"\033[H\033[2J{time.strftime('%F %T')}  {title + '  ' if title else ''}(every {every} s; Ctrl-C to stop)\n\n{text}", flush=True)
        idle = 0 if active else idle + 1
        if idle < 2:
            time.sleep(every)


def log_files(project, entry):
    return sorted((project.work_dir / "logs").glob(f"{entry['name']}-{entry['id']}*.log"))
