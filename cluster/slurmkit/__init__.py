"""Slurm jobs on Sycamore, described in a campaign's jobs.toml (../README.md). Standard library only."""


class Error(Exception):
    """A problem to report to the user in one line."""
