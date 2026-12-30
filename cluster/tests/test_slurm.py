"""slurmkit as a library: submitting, recording and following without a jobs.toml."""
import json
import shlex
from dataclasses import replace

import pytest

from slurmkit import Error, queue, registry, site, slurm

ASK = slurm.Request(
    name="deep-toy",
    command=("python", "/w/task.py", "--deep", "/w/a run"),
    partition="lowpri",
    cpus=48,
    mem="288G",
    time="1-00:00:00",
    array="0-3%2",
    signal="B:USR1@300",
    after=("afterok:7", "afterany:8:9"),
)


@pytest.fixture
def facts(fake):
    return site.load({"SYCAMORE_ACCOUNT": "acc"})


def test_the_whole_sbatch_line(facts):
    assert slurm.sbatch_argv(replace(ASK, log="/w/logs/%A_%a.out"), facts) == [
        "sbatch", "--parsable", "-J", "deep-toy", "-p", "lowpri", "-c", "48", "-t", "1-00:00:00",
        "--mem=288G", "--account=acc", "--array=0-3%2", "--signal=B:USR1@300",
        "--dependency=afterok:7,afterany:8:9", "-o", "/w/logs/%A_%a.out",
        "--wrap=exec python /w/task.py --deep '/w/a run'",
    ]


def test_srun_leaves_out_what_only_sbatch_takes(facts):
    assert slurm.srun_argv(ASK, facts) == [
        "srun", "-J", "deep-toy", "-p", "lowpri", "-c", "48", "-t", "1-00:00:00", "--mem=288G",
        "--account=acc", "python", "/w/task.py", "--deep", "/w/a run",
    ]


def test_the_command_survives_the_shell(facts):
    wrap = slurm.sbatch_argv(ASK, facts)[-1].removeprefix("--wrap=exec ")
    assert tuple(shlex.split(wrap)) == ASK.command


def test_submit_adds_to_any_record_file(facts, tmp_path):
    file = tmp_path / "deep/toy/jobs.json"
    file.parent.mkdir(parents=True)
    old = {"id": "5", "kind": "array", "submitted": "2026-12-06 10:00:00", "jobs": 12}
    file.write_text(json.dumps({"jobs": [old]}), encoding="utf-8")
    ask = replace(ASK, log=str(tmp_path / "logs/%A_%a.out"))
    assert slurm.submit(ask, facts, file, kind="array", time=ask.time) == "1001"
    first, new = registry.read(file)
    assert first == old and (tmp_path / "logs").is_dir()
    assert (new["id"], new["name"], new["cpus"], new["kind"], new["time"]) == ("1001", "deep-toy", 48, "array", "1-00:00:00")
    rows = queue.queue()
    assert [q.job_id for q in queue.with_ids([1001], rows)] == ["1001"] and not queue.with_ids(["5"], rows)


def test_submit_without_a_record(facts, tmp_path):
    assert slurm.submit(ASK, facts) == "1001" and not list(tmp_path.glob("**/jobs.json"))


def test_limits_are_checked_before_sbatch(facts, calls):
    with pytest.raises(Error, match="48-5000 CPUs"):
        slurm.submit(replace(ASK, cpus=16), facts)
    assert not calls()


def test_a_job_that_cannot_be_recorded_is_named(facts, tmp_path):
    (tmp_path / "jobs.json").write_text("not json", encoding="utf-8")
    with pytest.raises(Error, match="job 1001 .* is submitted but could not be recorded"):
        slurm.submit(ASK, facts, tmp_path / "jobs.json")


@pytest.mark.parametrize("change", [{"mem": ""}, {"mem_per_cpu": "4G"}, {"command": "true"}, {"after": "afterok:7"}])
def test_requests_that_make_no_sense(change):
    with pytest.raises(Error):
        replace(ASK, **change)


def test_follow_goes_on_through_errors(monkeypatch, capsys):
    monkeypatch.setattr("time.sleep", lambda s: None)
    answers = iter([("one", True), Error("squeue is down"), ("two", False), ("three", True), ("four", False), ("five", False)])

    def render():
        if isinstance(a := next(answers), Error):
            raise a
        return a
    queue.follow(render, 60)
    out = capsys.readouterr().out
    assert "squeue is down" in out and "five" in out and next(answers, None) is None
