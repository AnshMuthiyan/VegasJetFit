import subprocess
import tomllib

import pytest

from slurmkit import Error, site


def test_environment_overrides():
    s = site.load({
        "SYCAMORE_HOST": "me@host",
        "SYCAMORE_PARTITION": "batch",
        "SYCAMORE_ACCOUNT": "acc",
        "SYCAMORE_PYTHON_MODULE": "python/3.12",
        "SYCAMORE_CLONE": "/custom/{onyen}/repo",
    })
    assert (s.host, s.partition, s.account, s.python_module, s.clone) == (
        "me@host", "batch", "acc", "python/3.12", "/custom/{onyen}/repo",
    )
    # SYCAMORE_* beats SORT_* legacy fallback
    s2 = site.load({"SORT_PARTITION": "lowpri", "SYCAMORE_PARTITION": "batch"})
    assert s2.partition == "batch"
    assert site.load({"SORT_PARTITION": "lowpri"}).partition == "lowpri"
    assert site.load({"SYCAMORE_PARTITION": ""}).partition == "small"


def test_limits():
    s = site.load({})
    s.check("small", 2, "5-00:00:00")
    s.check("batch", 48, "02:00:00")
    for bad in (
        ("small", 1, "01:00:00"), ("small", 193, "01:00:00"), ("batch", 47, "01:00:00"),
        ("lowpri", 16, "01:00:00"), ("small", 2, "5-00:00:01"), ("debug", 2, "04:00:01"),
        ("nope", 2, "01:00:00"), ("small", 2, "soon"),
    ):
        with pytest.raises(Error):
            s.check(*bad)


def test_seconds():
    assert [site.seconds(t) for t in ("1-02:03:04", "02:03:04", "03:04")] == [93784, 7384, 184]
    assert [site.seconds(t) for t in ("30", "1-04:00", "1-04")] == [1800, 100800, 100800]
    for bad in ("", "UNLIMITED", "1:2:3:4", "1-", "-5"):
        with pytest.raises(Error):
            site.seconds(bad)


def test_clone_path():
    assert site.load({}).clone_of("muthiyan") == "/nas/sycamore/home/muthiyan/VegasJetFit/VegasJetFit"


def test_the_shell_layer_names_the_same_python_module():
    out = subprocess.run(
        ["bash", "-c", f"unset SYCAMORE_PYTHON_MODULE SORT_PYTHON_MODULE; source '{site.ROOT}/lib/common.sh'; echo $SYCAMORE_PYTHON_MODULE"],
        capture_output=True, text=True, check=True,
    ).stdout.strip()
    assert out == tomllib.loads((site.ROOT / "site.toml").read_text(encoding="utf-8"))["python_module"]
