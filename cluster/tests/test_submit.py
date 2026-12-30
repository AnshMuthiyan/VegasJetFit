import json
import shlex

import pytest
from conftest import git

from slurmkit import Error, jobs


def options(line):
    return shlex.split(line)[1:]


def test_submit_records_the_job_and_its_code(cluster, calls, repo):
    code, out = cluster("submit", "make")
    assert code == 0 and "submitted toy-make as job 1001" in out
    argv = options(calls()[0])
    assert argv[:10] == ["--parsable", "-J", "toy-make", "-p", "small", "-c", "4", "-t", "00:10:00", "--mem=8G"]
    entry, = json.loads((repo / "proj/work/jobs.json").read_text(encoding="utf-8"))["jobs"]
    assert entry["id"] == "1001" and entry["outputs"] == ["proj/out"] and entry["dirty"] is False
    assert entry["commit"] == git(repo, "rev-parse", "HEAD").strip()


def test_dirty_means_tracked_code_only(cluster, repo):
    project = jobs.load(repo / "proj")
    (repo / "proj/out/value.txt").write_text("results are not code\n", encoding="utf-8")
    (repo / "proj/untracked.py").write_text("", encoding="utf-8")
    assert jobs.checkout(project)["dirty"] is False
    (repo / "proj/code.py").write_text("x = 2\n", encoding="utf-8")
    assert jobs.checkout(project)["dirty"] is True


def test_refused_while_queued(cluster, calls):
    cluster("submit", "make")
    code, out = cluster("submit", "make")
    assert code == 1 and "already queued or running" in out and len(calls()) == 1


def test_a_failing_squeue_stops_the_submit(cluster, calls, monkeypatch):
    monkeypatch.setenv("FAKE_SQUEUE_FAILS", "1")
    code, out = cluster("submit", "make")
    assert code == 1 and "Unable to contact" in out and not calls()


def test_a_failing_sbatch_is_reported_and_not_recorded(cluster, repo, monkeypatch):
    monkeypatch.setenv("FAKE_SBATCH_FAILS", "1")
    code, out = cluster("submit", "make")
    assert code == 1 and "Invalid qos" in out and not (repo / "proj/work/jobs.json").exists()


def test_chain_with_array_signal_and_dependencies(cluster, calls):
    assert cluster("submit", "plan", "library", "gather")[0] == 0
    plan, library, gather = map(options, calls())
    assert not any(a.startswith("--dependency") for a in plan)
    assert {"--array=0-9%5", "--signal=B:USR1@300", "--dependency=afterok:1001", "--mem-per-cpu=4G", "lowpri"} <= set(library)
    assert library[library.index("-o") + 1].endswith("work/logs/toy-library-%A_%a.log")
    assert "--dependency=afterany:1002" in gather


def test_dependency_on_an_earlier_submission(cluster, calls, fake, monkeypatch):
    code, out = cluster("submit", "library")
    assert code == 1 and "submit both: submit plan library" in out
    cluster("submit", "plan")
    cluster("submit", "library")
    assert "--dependency=afterok:1001" in calls()[-1]
    (fake / "queue").unlink()
    assert cluster("submit", "library")[0] == 1
    monkeypatch.setenv("FAKE_RUN", "1")
    cluster("submit", "plan")
    assert cluster("submit", "library")[0] == 0 and "--dependency" not in calls()[-1]


def test_options_and_environment_override_the_file(cluster, calls, monkeypatch):
    monkeypatch.setenv("SYCAMORE_ACCOUNT", "acc")
    monkeypatch.setenv("SYCAMORE_PARTITION", "batch")
    code, out = cluster("submit", "make")
    assert code == 1 and "batch takes 48-5000 CPUs" in out
    cluster("submit", "make", "--cpus", "96", "--mem", "1G", "--time", "01:00:00", "--array", "0-1%1")
    assert {"batch", "96", "--mem=1G", "01:00:00", "--account=acc", "--array=0-1%1"} <= set(options(calls()[-1]))
    cluster("submit", "plan", "--partition", "small")
    assert "small" in options(calls()[-1])


def test_dry_run_submits_nothing(cluster, calls, repo):
    code, out = cluster("submit", "plan", "library", "gather", "--dry-run")
    assert code == 0 and "afterany:<library>" in out and not calls() and not (repo / "proj/work").exists()


def test_extra_after_dependencies(cluster, calls):
    code, out = cluster(
        "submit", "plan", "library", "gather",
        "--after", "afterany:5671310",
        "--after", "afterany:5677475,afterany:5677476",
        "--dry-run",
    )
    assert code == 0
    assert "--dependency=afterany:5671310,afterany:5677475,afterany:5677476" in out
    assert "--dependency=afterok:<plan>,afterany:5671310,afterany:5677475,afterany:5677476" in out
    assert "--dependency=afterany:<library>,afterany:5671310,afterany:5677475,afterany:5677476" in out
    assert not calls()


@pytest.mark.parametrize("old, new, message", [
    ('mem = "8G"', "", "mem or mem_per_cpu"),
    ("cpus = 4", "cpu = 4", "unknown cpu"),
    ('after = "plan"', 'after = "nope"', "unknown job"),
    ('after = "plan"', 'after = "before:plan"', "afterany"),
    ("cpus = 4", "", "TypeError"),
])
def test_job_file_mistakes(repo, old, new, message):
    file = repo / "proj/jobs.toml"
    file.write_text(file.read_text(encoding="utf-8").replace(old, new, 1), encoding="utf-8")
    with pytest.raises(Error, match=message):
        jobs.load(repo / "proj")
