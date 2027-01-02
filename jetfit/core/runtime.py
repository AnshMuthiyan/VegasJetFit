"""VegasAfterglow runtime identification and unsupported-option disclosure.

Two jobs (2026-12-23 production mandate):

1. ``vegas_runtime()`` identifies exactly which VegasAfterglow JetFit imported:
   version, Python package path, compiled-extension path and its SHA-256, so a
   run can be tied to one native binary (the historical Lyra environment
   imported the Python layer and the extension from different places and
   reported version 0.0.0).

2. ``radiation_kwargs(requested)`` builds keyword arguments for
   ``VegasAfterglow.Radiation`` from the physical options JetFit models ask
   for. Options the installed engine does not implement are NOT passed and NOT
   silently reinterpreted: the first time a non-default value is requested a
   ``VegasOptionWarning`` is issued, and every request is recorded (requested
   value and effective behaviour) for run metadata via ``unsupported_options()``.

   Official VegasAfterglow 2.0.7/2.0.8 have no ``smooth_fast_to_slow_transition``
   (a feature of the AnshVegas v2.0.1 fork) and no ``cmb_cooling``. Support is
   detected from the binding's signature, not from a version string, so a later
   release that adds either option is used automatically.
"""
from __future__ import annotations

import hashlib
import platform
import subprocess
import sys
import warnings
from functools import lru_cache
from pathlib import Path

# Physical meaning of each optional Radiation keyword when the engine lacks it.
# "default" is the value that requests no extra physics.
_OPTIONAL_RADIATION_OPTIONS = {
    "smooth_fast_to_slow_transition": {
        "default": False,
        "effect_if_missing": ("engine's native spectral shape: fast/slow-cooling forms switch "
                              "by break order, no fork smoothing of the transition"),
    },
    "cmb_cooling": {
        "default": False,
        "effect_if_missing": "no inverse-Compton cooling on the CMB",
    },
}

_RECORD: dict[str, dict] = {}


class VegasOptionWarning(UserWarning):
    """A requested VegasAfterglow physics option is not available in this engine."""


@lru_cache(maxsize=None)
def _radiation_signature() -> str:
    try:
        from VegasAfterglow import Radiation
    except ImportError:
        return ""
    return str(getattr(Radiation.__init__, "__doc__", "") or "")


def engine_supports(option: str) -> bool:
    """True when the installed ``Radiation`` binding accepts ``option``."""
    return f"{option}:" in _radiation_signature() or f"{option} :" in _radiation_signature()


def radiation_kwargs(base: dict, requested: dict) -> dict:
    """Return ``base`` plus every requested optional keyword the engine supports.

    ``requested`` maps option name -> requested value for the options in
    ``_OPTIONAL_RADIATION_OPTIONS``. Unsupported options are dropped, recorded
    and, when non-default, warned about once per process.
    """
    kwargs = dict(base)
    for option, value in requested.items():
        spec = _OPTIONAL_RADIATION_OPTIONS[option]
        value = bool(value)
        supported = engine_supports(option)
        entry = _RECORD.setdefault(option, {
            "requested_values": [], "engine_supports": supported,
            "effective_behaviour": (f"passed to the engine ({option}=<requested>)" if supported
                                    else spec["effect_if_missing"]),
        })
        if value not in entry["requested_values"]:
            entry["requested_values"].append(value)
        if supported:
            kwargs[option] = value
            continue
        if value != spec["default"] and not entry.get("warned"):
            entry["warned"] = True
            warnings.warn(
                f"VegasAfterglow {vegas_runtime().get('version')} does not implement "
                f"{option}={value!r}; it is NOT applied. Effective behaviour: "
                f"{spec['effect_if_missing']}. Recorded in run metadata.",
                VegasOptionWarning, stacklevel=3,
            )
    return kwargs


def unsupported_options() -> dict:
    """Requested optional Radiation settings and what the engine actually did."""
    out = {}
    for option, entry in _RECORD.items():
        out[option] = {
            "requested_values": list(entry["requested_values"]),
            "engine_supports": entry["engine_supports"],
            "applied": entry["engine_supports"],
            "effective_behaviour": entry["effective_behaviour"],
            "nondefault_requested_but_not_applied": (
                not entry["engine_supports"]
                and any(v != _OPTIONAL_RADIATION_OPTIONS[option]["default"]
                        for v in entry["requested_values"])
            ),
        }
    return out


def _sha256(path: Path) -> str | None:
    try:
        return hashlib.sha256(Path(path).read_bytes()).hexdigest()
    except OSError:
        return None


def vegas_runtime() -> dict:
    """Identify the imported VegasAfterglow (version, paths, native SHA-256)."""
    try:
        import VegasAfterglow as va
    except ImportError as exc:  # pragma: no cover - environment dependent
        return {"available": False, "error": str(exc)}
    info = {"available": True, "version": getattr(va, "__version__", "unknown"),
            "python_package": str(Path(va.__file__).resolve())}
    try:
        import VegasAfterglow.VegasAfterglowC as native
        native_path = Path(native.__file__).resolve()
        info["native_extension"] = str(native_path)
        info["native_sha256"] = _sha256(native_path)
        info["package_and_native_same_directory"] = (
            native_path.parent == Path(va.__file__).resolve().parent)
    except ImportError as exc:
        info["native_extension"] = None
        info["native_error"] = str(exc)
    info["radiation_options_supported"] = {
        opt: engine_supports(opt) for opt in _OPTIONAL_RADIATION_OPTIONS}
    return info


def jetfit_source() -> dict:
    """JetFit git commit and whether the working tree has uncommitted changes."""
    root = Path(__file__).resolve().parents[2]

    def git(*args):
        try:
            return subprocess.run(["git", "-C", str(root), *args], capture_output=True,
                                  text=True, timeout=10, check=True).stdout.strip()
        except (OSError, subprocess.SubprocessError):
            return None

    commit = git("rev-parse", "HEAD")
    status = git("status", "--porcelain", "--untracked-files=no")
    return {"root": str(root), "commit": commit, "branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "tracked_changes": None if status is None else bool(status)}


def environment() -> dict:
    """Interpreter and numerical-library versions."""
    import numpy as np
    out = {"python": sys.version.split()[0], "executable": sys.executable,
           "platform": platform.platform(), "numpy": np.__version__}
    for name in ("scipy", "astropy", "emcee"):
        try:
            out[name] = __import__(name).__version__
        except Exception:  # pragma: no cover
            out[name] = None
    return out


def model_identity(model_class) -> dict:
    """What a configured afterglow model actually evaluates with this engine.

    The "DylanSpectrum" classes were written for the AnshVegas v2.0.1 fork, whose
    compiled spectrum (AMPy/Dutton GS02 smoothing and normalisation) and
    ``smooth_fast_to_slow_transition`` option official VegasAfterglow does not
    have. On an engine without that option the name no longer describes the
    spectrum, so the effective prescription is stated explicitly.
    """
    name = getattr(model_class, "__name__", str(model_class))
    module = getattr(model_class, "__module__", "")
    uses_vegas = "vegas" in module.lower() or "vegas" in name.lower()
    out = {"configured_model": name, "module": module, "uses_vegasafterglow": uses_vegas}
    if not uses_vegas:
        out["effective_spectrum"] = f"{name} (JetFit analytic model; VegasAfterglow not used)"
        return out
    version = vegas_runtime().get("version")
    fork_spectrum = engine_supports("smooth_fast_to_slow_transition")
    if "dylan" in name.lower() and not fork_spectrum:
        out["effective_spectrum"] = (
            f"official VegasAfterglow {version} synchrotron spectrum (uniform smoothing s=1, "
            "smoothed-peak normalisation); the Dylan/AMPy fork spectrum named by the class is "
            "NOT available in this engine")
        out["name_matches_spectrum"] = False
    else:
        out["effective_spectrum"] = (f"VegasAfterglow {version} spectrum"
                                     + (" with fork smoothing options" if fork_spectrum else ""))
        out["name_matches_spectrum"] = True
    return out


def provenance(model_class=None) -> dict:
    """Everything needed to tie a run to its code and native engine."""
    out = {"jetfit": jetfit_source(), "vegas": vegas_runtime(), "environment": environment(),
           "vegas_radiation_options": unsupported_options()}
    if model_class is not None:
        out["model_identity"] = model_identity(model_class)
    return out
