"""Jobs that run (in the fake sbatch), what status says of them, and fetch."""
import json
import os
import signal
import subprocess
import time

import pytest
from conftest import git

from slurmkit import node, site


@pytest.fixture
def ran(cluster, monkeypatch):
    monkeypatch.setenv("FAKE_RUN", "1")
    assert cluster("submit", "make")[0] == 0


def test_a_finished_run(ran, cluster, repo):
    assert (repo / "proj/out/value.txt").read_text(encoding="utf-8") == "new\n"
    r = json.loads((repo / "proj/work/done/make.json").read_text(encoding="utf-8"))
    assert (r["id"], r["exit"], r["dirty"], r["cpus"]) == ("1001", 0, False, 4)
    _, out = cluster("status")
    assert "done 20" in out and "cpus 4" in out and "DONE toy-make" in out
    assert "DONE toy-make" in cluster("log", "make")[1]


def test_a_failed_run(ran, cluster, repo, monkeypatch):
    monkeypatch.setenv("CODE", "7")
    cluster("submit", "make")
    assert "FAILED with exit code 7" in cluster("status")[1]
    assert not (repo / "proj/work/done/make.files").exists()


def test_a_killed_run_is_not_done(ran, cluster, repo):
    file = repo / "proj/work/done/make.json"
    file.write_text(json.dumps(json.loads(file.read_text(encoding="utf-8")) | {"exit": None}), encoding="utf-8")
    assert "stopped before it finished" in cluster("status")[1]


def test_status_and_cancel_in_the_queue(cluster, calls):
    assert "nothing submitted yet" in cluster("status")[1]
    cluster("submit", "make")
    assert "PENDING" in cluster("status")[1]
    assert "cancelled 1001" in cluster("cancel", "make")[1] and calls()[-1] == "scancel 1001"
    assert "no plan job" in cluster("cancel", "plan")[1]


def test_status_ignores_other_projects_jobs(cluster, fake):
    (fake / "queue").write_text("77|77|small|RUNNING|toy-make|1:00|node\n", encoding="utf-8")
    assert "nothing submitted yet" in cluster("status")[1]


def test_array_tasks_have_their_own_records(cluster, repo, monkeypatch):
    monkeypatch.setenv("FAKE_RUN", "1")
    cluster("submit", "plan", "library")
    assert json.loads((repo / "proj/work/done/library.0.json").read_text(encoding="utf-8"))["id"] == "1002_0"
    assert "1 tasks done, 0 not" in cluster("status")[1]


def test_follow_refreshes_at_most_every_30_s(cluster, monkeypatch):
    waits = []
    monkeypatch.setattr("time.sleep", waits.append)
    cluster("status", "-f", "1")
    assert waits == [30]


def test_run_in_the_foreground_keeps_no_record(cluster, calls, repo, monkeypatch):
    assert cluster("run", "make")[0] == 0
    assert calls()[0].startswith("srun -J toy-make -p small -c 4") and not (repo / "proj/work").exists()
    monkeypatch.setenv("CODE", "3")
    assert cluster("run", "make")[0] == 3


@pytest.fixture
def laptop(ran, repo, tmp_path, monkeypatch):
    """A second clone, whose 'Sycamore' is the first one."""
    subprocess.run(["git", "clone", "-q", str(repo), str(tmp_path / "laptop")], check=True)
    monkeypatch.setenv("FAKE_CLONE", str(repo))
    return tmp_path / "laptop"


def test_fetch_replaces_the_folder(laptop, repo, cluster, calls):
    (repo / "proj/out/stale.txt").unlink()
    code, out = cluster("fetch", "make", root=laptop)
    assert code == 0 and "WARNING" not in out
    assert sorted(f.name for f in (laptop / "proj/out").iterdir()) == ["value.txt"]
    kept, = (laptop / "proj/work/replaced").iterdir()
    assert (kept / "proj/out/stale.txt").exists()
    assert (laptop / "proj/work/logs/toy-make-1001.log").exists()
    assert sum(c.startswith("ssh") for c in calls()) == 1
    assert not list((laptop / "proj/work").glob("incoming-*"))
    code, out = cluster("fetch", "make", root=laptop)
    assert code == 1 and "uncommitted changes" in out


def test_fetch_compares_the_code(laptop, cluster):
    (laptop / "proj/notes.md").write_text("documentation\n", encoding="utf-8")
    git(laptop, "add", "-A")
    git(laptop, "commit", "-qm", "docs")
    assert "WARNING" not in cluster("fetch", "make", root=laptop)[1]
    git(laptop, "checkout", "-q", "--", "proj/out")
    git(laptop, "clean", "-qfd", "proj/out")
    (laptop / "proj/code.py").write_text("x = 3\n", encoding="utf-8")
    git(laptop, "commit", "-qam", "code")
    assert "the code differs" in cluster("fetch", "make", root=laptop)[1]


def test_fetch_refuses_a_failed_run(laptop, cluster, monkeypatch):
    monkeypatch.setenv("CODE", "1")
    cluster("submit", "make")
    before = (laptop / "proj/out/value.txt").read_text(encoding="utf-8")
    code, out = cluster("fetch", "make", root=laptop)
    assert code == 1 and "has not finished successfully" in out
    assert (laptop / "proj/out/value.txt").read_text(encoding="utf-8") == before


def test_the_wrapper_script(repo, fake):
    out = subprocess.run([site.CLUSTER, "-C", repo / "proj", "jobs"], capture_output=True, text=True)
    assert out.returncode == 0 and "library" in out.stdout


def test_job_id_and_time_left(fake, monkeypatch):
    for name in ("SLURM_JOB_ID", "SLURM_ARRAY_JOB_ID", "SLURM_ARRAY_TASK_ID"):
        monkeypatch.delenv(name, raising=False)
    assert node.job_id().startswith("local") and node.time_left_s() is None
    monkeypatch.setenv("SLURM_JOB_ID", "5")
    assert node.job_id() == "5" and node.time_left_s() == 93784
    monkeypatch.setenv("SLURM_ARRAY_JOB_ID", "4")
    monkeypatch.setenv("SLURM_ARRAY_TASK_ID", "2")
    assert node.job_id() == "4_2"
    monkeypatch.setenv("FAKE_LEFT", "UNLIMITED")
    assert node.time_left_s() is None


def test_scratch_copies_back_also_after_an_error(tmp_path):
    with pytest.raises(RuntimeError), node.scratch(tmp_path / "dest", keep=("*.zip",)) as tmp:
        (tmp / "a.zip").write_text("kept", encoding="utf-8")
        (tmp / "b.tmp").write_text("not kept", encoding="utf-8")
        raise RuntimeError
    assert [f.name for f in (tmp_path / "dest").iterdir()] == ["a.zip"] and not tmp.exists()


def test_the_signal_reaches_the_command(repo, fake):
    file = repo / "proj/jobs.toml"
    drain = (
        "from slurmkit.node import Drain; import time; d = Drain(); print('ready', flush=True)\\n"
        "while not d: time.sleep(0.05)\\nprint('drained')"
    )
    file.write_text(
        file.read_text(encoding="utf-8").replace(
            'run = "echo task $SLURM_ARRAY_TASK_ID"',
            f'run = """exec python3 -c "{drain}" """',
        ),
        encoding="utf-8",
    )
    job = subprocess.Popen(
        [site.CLUSTER, "-C", repo / "proj", "_run", "--no-record", "library"],
        stdout=subprocess.PIPE,
        text=True,
        env=os.environ,
    )
    while "ready" not in (line := job.stdout.readline()):
        assert line
    time.sleep(0.2)
    job.send_signal(signal.SIGUSR1)
    out, _ = job.communicate(timeout=20)
    assert "drained" in out and "DONE" in out and job.returncode == 0
