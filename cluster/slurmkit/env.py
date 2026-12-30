"""A project's venv (shared or in work/venv). Building needs internet: run on the login node."""
import os
import shutil
import subprocess
from pathlib import Path

from . import Error


def has_venv(project):
    return bool(project.requirements or project.venv)


def _bin_dir(project):
    return project.venv_dir / ("Scripts" if os.name == "nt" else "bin")


def python(project):
    return _bin_dir(project) / ("python.exe" if os.name == "nt" else "python")


def _run(*argv):
    if subprocess.run([str(a) for a in argv]).returncode:
        raise Error(f"failed: {' '.join(map(str, argv))}")


def _uv():
    """uv, installed for this user if missing."""
    local = Path.home() / ".local/bin/uv"
    if found := shutil.which("uv") or (str(local) if local.exists() else None):
        return found
    _run("python3", "-m", "pip", "install", "--user", "--quiet", "uv")
    return str(local)


def build(project):
    """Create the venv if missing and install the requirements: with pip and the running Python (the cluster's module),
    or with uv when jobs.toml asks for a Python version."""
    if not project.requirements:
        raise Error(f"{project.file} has no requirements")
    requirements = (project.folder / project.requirements).resolve()
    if not requirements.is_file():
        raise Error(f"requirements file not found: {requirements}")
    if project.python:
        uv = _uv()
        if not python(project).exists():
            _run(uv, "venv", "--python", project.python, project.venv_dir)
        _run(uv, "pip", "install", "--python", python(project), "-r", requirements)
    else:
        if not python(project).exists():
            _run("python3", "-m", "venv", project.venv_dir)
        _run(python(project), "-m", "pip", "install", "-q", "--disable-pip-version-check", "-r", requirements)
    verify(project, project.check)


def verify(project, statement=""):
    """The venv's Python starts (and the statement works)."""
    if has_venv(project):
        py = python(project)
        if not py.exists():
            raise Error(f"no working venv in {project.venv_dir}: run setup")
        cmd = [str(py), "-c", statement] if statement else [str(py), "-c", "pass"]
        if subprocess.run(cmd).returncode:
            raise Error(f"venv check failed in {project.venv_dir}: run setup")


def activated(project, environ=os.environ):
    """The environment with the venv first on PATH."""
    env = dict(environ)
    if has_venv(project):
        env.update(VIRTUAL_ENV=str(project.venv_dir), PATH=f"{_bin_dir(project)}{os.pathsep}{env.get('PATH', '')}")
    return env
