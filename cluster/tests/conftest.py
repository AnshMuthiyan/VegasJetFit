"""A small git project with a jobs.toml, and fake sbatch, srun, squeue, scancel and ssh first on PATH."""
import os
import subprocess
from pathlib import Path

import pytest

from slurmkit import cli

JOBS = """
[project]
name = "toy"
cwd = ".."
code = ["proj"]

[job.make]
cpus = 4
mem = "8G"
time = "00:10:00"
run = "echo cpus {cpus} && mkdir -p proj/out && echo $VALUE > proj/out/value.txt && exit ${CODE:-0}"
outputs = ["out"]

[job.plan]
cpus = 2
mem = "16G"
time = "00:30:00"
run = "true"

[job.library]
cpus = 48
mem_per_cpu = "4G"
time = "02:00:00"
partition = "lowpri"
array = "0-9%5"
after = "plan"
signal = "B:USR1@300"
run = "echo task $SLURM_ARRAY_TASK_ID"

[job.gather]
cpus = 2
mem = "16G"
time = "02:00:00"
after = "afterany:library"
run = "true"
"""


def git(folder, *args):
    return subprocess.run(
        ["git", "-c", "user.name=t", "-c", "user.email=t@t", "-C", str(folder), *args],
        check=True,
        capture_output=True,
        text=True,
    ).stdout


@pytest.fixture
def fake(tmp_path, monkeypatch):
    folder = tmp_path / "fake"
    folder.mkdir()
    monkeypatch.setenv("FAKE", str(folder))
    monkeypatch.setenv("PATH", f"{Path(__file__).parent / 'fake'}{os.pathsep}{os.environ['PATH']}")
    for name in (
        "SYCAMORE_HOST", "SYCAMORE_PARTITION", "SYCAMORE_ACCOUNT", "SYCAMORE_PYTHON_MODULE", "SYCAMORE_CLONE",
        "SORT_HOST", "SORT_PARTITION", "SORT_ACCOUNT", "SORT_PYTHON_MODULE",
    ):
        monkeypatch.delenv(name, raising=False)
    monkeypatch.setenv("VALUE", "new")
    return folder


@pytest.fixture
def repo(tmp_path, fake):
    root = tmp_path / "clone"
    (root / "proj/out").mkdir(parents=True)
    (root / "proj/jobs.toml").write_text(JOBS, encoding="utf-8")
    (root / "proj/out/value.txt").write_text("old\n", encoding="utf-8")
    (root / "proj/out/stale.txt").write_text("from an older run\n", encoding="utf-8")
    (root / "proj/code.py").write_text("x = 1\n", encoding="utf-8")
    (root / ".gitignore").write_text("proj/work/\n", encoding="utf-8")
    git(root, "init", "-q")
    git(root, "add", "-A")
    git(root, "commit", "-qm", "start")
    return root


@pytest.fixture
def cluster(repo, capfd):
    """Run the command line on the project; returns (exit code, output)."""
    def call(*args, root=repo):
        capfd.readouterr()
        code = cli.main(["-C", str(root / "proj"), *args])
        out = capfd.readouterr()
        return code, out.out + out.err
    return call


@pytest.fixture
def calls(fake):
    return lambda: (fake / "calls").read_text(encoding="utf-8").splitlines() if (fake / "calls").exists() else []
