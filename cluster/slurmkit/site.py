"""The cluster's facts: site.toml plus environment overrides."""
import os
import re
import tomllib
from dataclasses import dataclass
from pathlib import Path

from . import Error

ROOT = Path(__file__).resolve().parents[1]
CLUSTER = ROOT / "bin/cluster"
OVERRIDES = {
    "host": ("SYCAMORE_HOST", "SORT_HOST"),
    "partition": ("SYCAMORE_PARTITION", "SORT_PARTITION"),
    "account": ("SYCAMORE_ACCOUNT", "SORT_ACCOUNT"),
    "python_module": ("SYCAMORE_PYTHON_MODULE", "SORT_PYTHON_MODULE"),
    "clone": ("SYCAMORE_CLONE",),
}


@dataclass(frozen=True)
class Site:
    host: str
    partition: str
    account: str
    python_module: str
    clone: str
    partitions: dict

    def clone_of(self, onyen):
        return self.clone.format(o1=onyen[0], o2=onyen[1], onyen=onyen)

    def check(self, partition, cpus, time):
        """Refuse what the partition's limits would reject."""
        limits = self.partitions.get(partition)
        if limits is None:
            raise Error(f"unknown partition {partition!r} (site.toml: {', '.join(self.partitions)})")
        low, high = limits.get("min_cpus", 1), limits.get("max_cpus", float("inf"))
        if not low <= cpus <= high:
            raise Error(f"{partition} takes {low}-{high} CPUs per job, not {cpus}")
        if seconds(time) > seconds(limits["max_time"]):
            raise Error(f"{partition} allows at most {limits['max_time']}, not {time}")


def env_override(key, environ=os.environ):
    """Return the first non-empty env override for `key`, or empty string."""
    for name in OVERRIDES.get(key, ()):
        if val := environ.get(name):
            return val
    return ""


def load(environ=os.environ):
    facts = tomllib.loads((ROOT / "site.toml").read_text(encoding="utf-8"))
    for key in OVERRIDES:
        if val := env_override(key, environ):
            facts[key] = val
    return Site(**facts)


def seconds(time):
    """Seconds in a Slurm time: M, M:S, H:M:S, D-H, D-H:M or D-H:M:S (two fields are minutes and seconds,
    but hours and minutes after a day count)."""
    match = re.fullmatch(r"(?:(\d+)-)?(\d+)(?::(\d+))?(?::(\d+))?", time)
    if not match:
        raise Error(f"not a time in [D-]HH:MM:SS: {time!r}")
    days, *fields = match.groups()
    fields = [int(x) for x in fields if x is not None]
    if days is None and len(fields) < 3:
        fields.insert(0, 0)
    h, m, s = fields + [0] * (3 - len(fields))
    return ((int(days or 0) * 24 + h) * 60 + m) * 60 + s
