#!/usr/bin/env python3
"""Build the 20 new wave-v2 Sycamore VegasAfterglow 2.0.8 cases and unified 24-job Slurm arrays (with 160131A).

Standing rules applied to every new case:
  - s = 4.0 fixed (linear)
  - source_extinction_model = 'ccm89'
  - R_bubble: log10 in [16.0, 20.0] (all wall*)
  - n_bubble: log10 in [-6.0, 15.0] (all wall*)
  - omega: linear in [0.02, 0.5] for fixed-q=1 (wall, wall_rs); [0.01, 0.5] for wall_free_q_log
  - n017: log10 in [-6.0, 15.0] (powerlaw_rs)
  - n_inside (when enabled): log10 in [-10.0, 10.0], hard constraint n_inside <= 0.5 * n_bubble
  - lateral_spreading = true fixed where requested
  - anchor_seconds = 0.01 on all wall*, None on powerlaw_rs
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
from pathlib import Path
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_sycamore_campaign import (
    dump_model_toml,
    fix_s_at_value,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters

CAMPAIGN_DIR = Path(__file__).resolve().parent
CASES_DIR = CAMPAIGN_DIR / "cases"
RESULTS_ROOT = "results/sycamore_wave_v2_vegas208"
C160131A_DIR = _REPO_ROOT / "campaigns" / "sycamore_160131A_vegas208"
C160131A_RESULTS = "results/sycamore_160131A_vegas208"

NTEMPS = 5
NWALKERS = 100
BURN_LENGTH = 1000
RUN_LENGTH = 5000
CHECKPOINT_INTERVAL = 100

WALL_MODEL_NAME = "StructuredSpheroidShellVegasDylanSpectrumModel"
PL_MODEL_NAME = "PowerlawJetVegasDylanSpectrumModel"

# Default initial assignment before pilot timing overrides (can be updated via --batch-keys).
DEFAULT_BATCH_KEYS = (
    "111228A/wall",
    "221009A/wall",
    "111228A/wall_rs",
    "221009A/wall_rs",
)

NEW_SPECS = [
    # --- 050525A ---
    {
        "event": "050525A",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/050525A/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/050525A/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/050525A/wall_hires",
        "grid": (0.3, 2.0, 30.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122301,
    },
    {
        "event": "050525A",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/050525A/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/050525A/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/050525A/wall_free_q_log",
        "grid": (0.3, 2.0, 30.0),
        "spreading": True,
        "free_q_log": True,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122302,
    },
    # --- 050922C ---
    {
        "event": "050922C",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/050922C/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/050922C/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/050922C/wall_hires",
        "grid": (0.15, 1.0, 15.0),
        "spreading": False,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122303,
    },
    {
        "event": "050922C",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/050922C/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/050922C/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/050922C/wall_free_q_log",
        "grid": (0.15, 1.0, 15.0),
        "spreading": False,
        "free_q_log": True,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122304,
    },
    # --- 080319B ---
    {
        "event": "080319B",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_3model_vegas208/cases/080319B/wall",
        "src_ckpt": "results/sycamore_3model_vegas208/080319B/wall/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_3model_vegas208/cases/080319B/wall",
        "grid": (0.15, 0.5, 15.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122305,
    },
    {
        "event": "080319B",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/080319B/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/080319B/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/080319B/wall_free_q_log",
        "grid": (0.15, 0.5, 15.0),
        "spreading": True,
        "free_q_log": True,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122306,
    },
    # --- 080413B ---
    {
        "event": "080413B",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/080413B/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/080413B/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/080413B/wall_hires",
        "grid": (0.2, 2.0, 20.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": True,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122307,
    },
    {
        "event": "080413B",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/080413B/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/080413B/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/080413B/wall_free_q_log",
        "grid": (0.2, 2.0, 20.0),
        "spreading": True,
        "free_q_log": True,
        "free_n_inside": True,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122308,
    },
    # --- 090618 (NO powerlaw rerun) ---
    {
        "event": "090618",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/090618/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/090618/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/090618/wall_hires",
        "grid": (0.15, 1.0, 15.0),
        "spreading": False,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122309,
    },
    {
        "event": "090618",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/090618/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/090618/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/090618/wall_free_q_log",
        "grid": (0.15, 1.0, 15.0),
        "spreading": False,
        "free_q_log": True,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122310,
    },
    # --- 111228A ---
    {
        "event": "111228A",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/111228A/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/111228A/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/111228A/wall_hires",
        "grid": (0.3, 3.0, 30.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": True,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122311,
    },
    {
        "event": "111228A",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/111228A/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/111228A/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/111228A/wall_free_q_log",
        "grid": (0.3, 3.0, 30.0),
        "spreading": True,
        "free_q_log": True,
        "free_n_inside": True,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122312,
    },
    {
        "event": "111228A",
        "variant": "wall_rs",
        "wave": 2,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_reverse_shock_vegas208/cases/111228A/wall_rs",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/111228A/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/111228A/wall_hires",
        "grid": (0.3, 3.0, 30.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": True,
        "is_rs": True,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122313,
    },
    {
        "event": "111228A",
        "variant": "powerlaw_rs",
        "wave": 2,
        "model_name": PL_MODEL_NAME,
        "src_case": "campaigns/sycamore_reverse_shock_vegas208/cases/111228A/powerlaw_rs",
        "src_ckpt": "campaigns/sycamore_reverse_shock_vegas208/cases/111228A/powerlaw_rs/initial_positions.npy",
        "src_ckpt_case": "campaigns/sycamore_reverse_shock_vegas208/cases/111228A/powerlaw_rs",
        "grid": (0.3, 1.0, 30.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": True,
        "anchor_seconds": None,
        "rng_seed": 2026122314,
    },
    # --- 130612A ---
    {
        "event": "130612A",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/130612A/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/130612A/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/130612A/wall_hires",
        "grid": (0.2, 2.0, 20.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": True,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122315,
    },
    {
        "event": "130612A",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/130612A/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/130612A/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/130612A/wall_free_q_log",
        "grid": (0.2, 2.0, 20.0),
        "spreading": True,
        "free_q_log": True,
        "free_n_inside": True,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122316,
    },
    # --- 221009A ---
    {
        "event": "221009A",
        "variant": "wall",
        "wave": 1,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_wall_hires_vegas208/cases/221009A/wall_hires",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/221009A/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/221009A/wall_hires",
        "grid": (0.2, 3.0, 20.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122317,
    },
    {
        "event": "221009A",
        "variant": "wall_free_q_log",
        "wave": 3,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_free_q_log_vegas208/cases/221009A/wall_free_q_log",
        "src_ckpt": "results/sycamore_3model_vegas208/221009A/wall_free_q_log/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_free_q_log_vegas208/cases/221009A/wall_free_q_log",
        "grid": (0.2, 3.0, 20.0),
        "spreading": True,
        "free_q_log": True,
        "free_n_inside": False,
        "is_rs": False,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122318,
    },
    {
        "event": "221009A",
        "variant": "wall_rs",
        "wave": 2,
        "model_name": WALL_MODEL_NAME,
        "src_case": "campaigns/sycamore_reverse_shock_vegas208/cases/221009A/wall_rs",
        "src_ckpt": "results/sycamore_wall_hires_vegas208/221009A/wall_hires/pt_resume_state.npz",
        "src_ckpt_case": "campaigns/sycamore_wall_hires_vegas208/cases/221009A/wall_hires",
        "grid": (0.2, 3.0, 20.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": True,
        "anchor_seconds": 0.01,
        "rng_seed": 2026122319,
    },
    {
        "event": "221009A",
        "variant": "powerlaw_rs",
        "wave": 2,
        "model_name": PL_MODEL_NAME,
        "src_case": "campaigns/sycamore_reverse_shock_vegas208/cases/221009A/powerlaw_rs",
        "src_ckpt": "campaigns/sycamore_reverse_shock_vegas208/cases/221009A/powerlaw_rs/initial_positions.npy",
        "src_ckpt_case": "campaigns/sycamore_reverse_shock_vegas208/cases/221009A/powerlaw_rs",
        "grid": (0.2, 0.75, 20.0),
        "spreading": True,
        "free_q_log": False,
        "free_n_inside": False,
        "is_rs": True,
        "anchor_seconds": None,
        "rng_seed": 2026122320,
    },
]

# Wave ordering for the 4 existing 160131A jobs (all Wave 1, highest priority).
C160131A_VARIANTS = ("wall", "wall_free_q_log", "wall_rs", "powerlaw_rs")


def _dump_mcmc_settings_toml(workers: int) -> str:
    return "\n".join([
        "[sampler]",
        'name = "parallel_tempered"',
        f"num_walkers = {NWALKERS}",
        f"burn_length = {BURN_LENGTH}",
        f"run_length = {RUN_LENGTH}",
        f"ntemps = {NTEMPS}",
        f"workers = {int(workers)}",
        f"checkpoint_interval = {CHECKPOINT_INTERVAL}",
    ]) + "\n"


def _set_fixed_entry(entries: list[dict], name: str, value) -> None:
    for entry in entries:
        if entry.get("name") == name:
            entry.pop("prior", None)
            entry["scale"] = "linear"
            entry["value"] = value
            return
    entries.append({"name": name, "scale": "linear", "value": value})


def _upsert_prior_entry(entries: list[dict], entry_obj: dict, after_name: str | None = None) -> None:
    nm = entry_obj["name"]
    for i, entry in enumerate(entries):
        if entry.get("name") == nm:
            entries[i] = copy.deepcopy(entry_obj)
            return
    if after_name is not None:
        for i, entry in enumerate(entries):
            if entry.get("name") == after_name:
                entries.insert(i + 1, copy.deepcopy(entry_obj))
                return
    entries.append(copy.deepcopy(entry_obj))


def _update_bounds(entries: list[dict], name: str, lower: float, upper: float, scale: str | None = None) -> None:
    for entry in entries:
        if entry.get("name") == name:
            if scale is not None:
                entry["scale"] = scale
            if "prior" not in entry:
                raise ValueError(f"Expected prior on {name}")
            entry["prior"]["lower"] = float(lower)
            entry["prior"]["upper"] = float(upper)
            return
    raise ValueError(f"Parameter {name} not found in model entries")


def _build_model_cfg(spec: dict) -> dict:
    src_case = _REPO_ROOT / spec["src_case"]
    src_cfg = tomllib.loads((src_case / "model.toml").read_text(encoding="utf-8"))
    tgt_cfg = copy.deepcopy(src_cfg)
    tgt_cfg["name"] = spec["model_name"]
    tgt_cfg["source_extinction_model"] = "ccm89"
    fix_s_at_value(tgt_cfg, 4.0)

    entries = tgt_cfg["model"]
    r_phi, r_theta, r_t = spec["grid"]
    _set_fixed_entry(entries, "vegas_resolution_phi", float(r_phi))
    _set_fixed_entry(entries, "vegas_resolution_theta", float(r_theta))
    _set_fixed_entry(entries, "vegas_resolution_t", float(r_t))

    if spec["spreading"]:
        _set_fixed_entry(entries, "lateral_spreading", True)
    else:
        tgt_cfg["model"] = [e for e in entries if e.get("name") != "lateral_spreading"]
        entries = tgt_cfg["model"]

    if spec["model_name"] == WALL_MODEL_NAME:
        _update_bounds(entries, "R_bubble", 16.0, 20.0, scale="log")
        _update_bounds(entries, "n_bubble", -6.0, 15.0, scale="log")
        omega_lo = 0.01 if spec["free_q_log"] else 0.02
        _update_bounds(entries, "omega", omega_lo, 0.5, scale="linear")
        if spec["free_n_inside"]:
            _upsert_prior_entry(
                entries,
                {
                    "name": "n_inside",
                    "scale": "log",
                    "prior": {
                        "type": "uniform",
                        "lower": -10.0,
                        "upper": 10.0,
                        "initial_guess": -3.0,
                        "initial_sigma": 1.0,
                    },
                },
                after_name="n_bubble",
            )
    else:
        _update_bounds(entries, "n017", -6.0, 15.0, scale="log")

    return tgt_cfg


def _load_src_positions(ckpt_path: Path, expected_dim: int) -> np.ndarray:
    if not ckpt_path.exists():
        raise FileNotFoundError(f"Missing seed source: {ckpt_path}")
    if ckpt_path.suffix == ".npz":
        with np.load(ckpt_path, allow_pickle=False) as archive:
            pos = np.asarray(archive["last_pos"], dtype=float)
    else:
        pos = np.asarray(np.load(ckpt_path, allow_pickle=False), dtype=float)
    expected_shape = (NTEMPS, NWALKERS, expected_dim)
    if pos.shape != expected_shape or not np.isfinite(pos).all():
        raise ValueError(f"Invalid seed shape {pos.shape} (expected {expected_shape}) in {ckpt_path}")
    return pos


def _build_initial_positions(spec: dict, tgt_params: Parameters) -> np.ndarray:
    src_ckpt_case = _REPO_ROOT / spec["src_ckpt_case"]
    src_cfg = tomllib.loads((src_ckpt_case / "model.toml").read_text(encoding="utf-8"))
    src_params = Parameters.from_toml(src_cfg)
    src_names = [(p.category, p.name) for p in src_params.fitting]
    src_pos = _load_src_positions(_REPO_ROOT / spec["src_ckpt"], len(src_names))
    src_idx = {key: i for i, key in enumerate(src_names)}

    rng = np.random.default_rng(spec["rng_seed"])
    pos = np.empty((NTEMPS, NWALKERS, len(tgt_params.fitting)), dtype=float)

    # First pass for everything except n_inside (which depends on n_bubble).
    n_bubble_col = None
    for j, param in enumerate(tgt_params.fitting):
        key = (param.category, param.name)
        nm = param.name
        if nm == "n_inside":
            continue
        if key in src_idx:
            col = src_pos[:, :, src_idx[key]].copy()
        elif nm == "jet_duration":
            col = rng.normal(0.5, 0.6, size=(NTEMPS, NWALKERS))
        elif nm == "reverse_eps_e":
            col = rng.normal(-2.0, 0.6, size=(NTEMPS, NWALKERS))
        elif nm == "reverse_eps_b":
            col = rng.normal(-3.0, 0.8, size=(NTEMPS, NWALKERS))
        elif nm == "reverse_p":
            col = rng.normal(2.2, 0.15, size=(NTEMPS, NWALKERS))
        else:
            raise ValueError(f"{spec['event']}/{spec['variant']}: unseeded parameter {key}")

        prior = param.prior
        if hasattr(prior, "lower") and hasattr(prior, "upper"):
            lo, hi = float(prior.lower), float(prior.upper)
            eps = 1e-4
            if nm == "omega":
                low_mask = col <= (lo + eps)
                if np.any(low_mask):
                    j_lo, j_hi = (0.015, 0.04) if spec["free_q_log"] else (0.025, 0.05)
                    col[low_mask] = rng.uniform(j_lo, j_hi, size=int(np.count_nonzero(low_mask)))
            col = np.clip(col, lo + eps, hi - eps)
        pos[:, :, j] = col
        if nm == "n_bubble":
            n_bubble_col = col

    # Second pass: n_inside strictly below 0.5 * n_bubble (margin 0.05 dex below log10(0.5)).
    for j, param in enumerate(tgt_params.fitting):
        if param.name != "n_inside":
            continue
        if n_bubble_col is None:
            raise ValueError(f"{spec['event']}/{spec['variant']}: n_inside without fitting n_bubble")
        hi_cap = np.minimum(9.9, n_bubble_col - 0.35)
        col = n_bubble_col - 4.0 + rng.normal(0.0, 0.35, size=(NTEMPS, NWALKERS))
        col = np.clip(col, -9.9, hi_cap)
        if not np.all(col < (n_bubble_col - math.log10(2.0))):
            raise ValueError(f"{spec['event']}/{spec['variant']}: n_inside constraint violated during seeding")
        pos[:, :, j] = col

    if not np.isfinite(pos).all():
        raise ValueError(f"{spec['event']}/{spec['variant']}: non-finite values in initial_positions.npy")
    return pos


def _copy_obs_lf(src_csv: Path, dst_csv: Path) -> int:
    raw = src_csv.read_text(encoding="utf-8").replace("\r\n", "\n").replace("\r", "\n")
    write_text_lf(dst_csv, raw)
    return max(0, len([ln for ln in raw.splitlines() if ln.strip()]) - 1)


def _refresh_case_metadata(case_dir: Path, workers: int, array_id: int) -> None:
    mcmc_text = _dump_mcmc_settings_toml(workers)
    write_text_lf(case_dir / "mcmc_settings.toml", mcmc_text)
    meta_path = case_dir / "case.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    meta["array_id"] = int(array_id)
    meta["sha256"]["mcmc_settings.toml"] = sha256(case_dir / "mcmc_settings.toml")
    write_text_lf(meta_path, json.dumps(meta, indent=2) + "\n")


def _write_task_tables(all_records: list[dict], batch_keys: set[str]) -> None:
    # Enforce Wave 1 -> Wave 2 -> Wave 3 ordering, with 160131A first inside Wave 1.
    def sort_key(rec: dict) -> tuple[int, int, str, str]:
        return (rec["wave"], 0 if rec["event"] == "160131A" else 1, rec["event"], rec["variant"])

    batch_recs = sorted([r for r in all_records if f"{r['event']}/{r['variant']}" in batch_keys], key=sort_key)
    small_recs = sorted([r for r in all_records if f"{r['event']}/{r['variant']}" not in batch_keys], key=sort_key)

    if len(batch_recs) != 4 or len(small_recs) != 20:
        raise ValueError(
            f"Expected 4 batch + 20 small jobs, got {len(batch_recs)} batch + {len(small_recs)} small"
        )

    batch_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\twave"]
    for idx, rec in enumerate(batch_recs):
        _refresh_case_metadata(_REPO_ROOT / rec["case_dir"], 50, idx)
        rec["partition"] = "batch"
        rec["cpus"] = 50
        rec["array_id"] = idx
        batch_lines.append(
            f"{idx}\t{rec['event']}\t{rec['variant']}\t{rec['case_dir']}\t{rec['out_dir']}\t{rec['wave']}"
        )

    small_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\twave"]
    for idx, rec in enumerate(small_recs):
        _refresh_case_metadata(_REPO_ROOT / rec["case_dir"], 25, idx)
        rec["partition"] = "small"
        rec["cpus"] = 25
        rec["array_id"] = idx
        small_lines.append(
            f"{idx}\t{rec['event']}\t{rec['variant']}\t{rec['case_dir']}\t{rec['out_dir']}\t{rec['wave']}"
        )

    write_text_lf(CAMPAIGN_DIR / "tasks_batch_50c.tsv", "\n".join(batch_lines) + "\n")
    write_text_lf(CAMPAIGN_DIR / "tasks_small_25c.tsv", "\n".join(small_lines) + "\n")

    manifest = {
        "campaign": "sycamore_wave_v2_vegas208",
        "vegas_version": "2.0.8",
        "total_jobs": len(all_records),
        "max_cpus_peak": 250,
        "batch_50c_jobs": batch_recs,
        "small_25c_jobs": small_recs,
    }
    write_text_lf(CAMPAIGN_DIR / "manifest.json", json.dumps(manifest, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--batch-keys",
        nargs="+",
        default=list(DEFAULT_BATCH_KEYS),
        help="Exactly 4 EVENT/VARIANT keys assigned to the 50-core batch array.",
    )
    parser.add_argument(
        "--rewrite-tables-only",
        action="store_true",
        help="Only rewrite tasks_batch_50c.tsv, tasks_small_25c.tsv, manifest.json, and worker counts.",
    )
    args = parser.parse_args()
    batch_keys = set(args.batch_keys)

    CASES_DIR.mkdir(parents=True, exist_ok=True)
    all_records: list[dict] = []

    # 1. Include the 4 existing 160131A jobs (Wave 1 priority).
    for variant in C160131A_VARIANTS:
        case_dir = C160131A_DIR / "cases" / "160131A" / variant
        meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
        all_records.append({
            "event": "160131A",
            "variant": variant,
            "wave": 1,
            "model_name": meta["model_name"],
            "dimension": meta["dimension"],
            "total_rows": meta["total_rows"],
            "anchor_seconds": meta["anchor_seconds"],
            "case_dir": os.path.relpath(case_dir, _REPO_ROOT).replace("\\", "/"),
            "out_dir": f"{C160131A_RESULTS}/160131A/{variant}",
        })

    # 2. Build (or index) the 20 new wave-v2 cases.
    for spec in NEW_SPECS:
        ev, var = spec["event"], spec["variant"]
        case_dir = CASES_DIR / ev / var
        rel_case = os.path.relpath(case_dir, _REPO_ROOT).replace("\\", "/")
        rel_out = f"{RESULTS_ROOT}/{ev}/{var}"

        if args.rewrite_tables_only:
            meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
            all_records.append({
                "event": ev,
                "variant": var,
                "wave": spec["wave"],
                "model_name": meta["model_name"],
                "dimension": meta["dimension"],
                "total_rows": meta["total_rows"],
                "anchor_seconds": meta["anchor_seconds"],
                "case_dir": rel_case,
                "out_dir": rel_out,
            })
            continue

        case_dir.mkdir(parents=True, exist_ok=True)
        tgt_cfg = _build_model_cfg(spec)
        model_text = dump_model_toml(tgt_cfg)
        write_text_lf(case_dir / "model.toml", model_text)

        workers = 50 if f"{ev}/{var}" in batch_keys else 25
        write_text_lf(case_dir / "mcmc_settings.toml", _dump_mcmc_settings_toml(workers))

        total_rows = _copy_obs_lf(_REPO_ROOT / spec["src_case"] / "obs.csv", case_dir / "obs.csv")
        tgt_params = Parameters.from_toml(tomllib.loads(model_text))
        init_pos = _build_initial_positions(spec, tgt_params)
        np.save(case_dir / "initial_positions.npy", init_pos)

        fitting_meta = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in tgt_params.fitting
        ]
        sha_map = {
            fname: sha256(case_dir / fname)
            for fname in ("obs.csv", "model.toml", "mcmc_settings.toml", "initial_positions.npy")
        }
        case_meta = {
            "array_id": 0,
            "event": ev,
            "variant": var,
            "wave": spec["wave"],
            "model_name": spec["model_name"],
            "source_extinction_model": "ccm89",
            "igm_absorption_model": "none",
            "host_hi_absorption_model": "none",
            "anchor_seconds": spec["anchor_seconds"],
            "bandpass_integration": "none",
            "lateral_spreading": bool(spec["spreading"]),
            "free_n_inside": bool(spec["free_n_inside"]),
            "grid": list(spec["grid"]),
            "dimension": len(fitting_meta),
            "total_rows": total_rows,
            "seed_source": spec["src_ckpt"],
            "fitting_parameters": fitting_meta,
            "sha256": sha_map,
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_meta, indent=2) + "\n")
        all_records.append({
            "event": ev,
            "variant": var,
            "wave": spec["wave"],
            "model_name": spec["model_name"],
            "dimension": len(fitting_meta),
            "total_rows": total_rows,
            "anchor_seconds": spec["anchor_seconds"],
            "case_dir": rel_case,
            "out_dir": rel_out,
        })
        print(
            f"BUILT W{spec['wave']} {ev:7s}/{var:15s} dim={len(fitting_meta):2d} "
            f"rows={total_rows:4d} grid={spec['grid']} spread={spec['spreading']} "
            f"n_in={spec['free_n_inside']}"
        )

    _write_task_tables(all_records, batch_keys)
    print(f"DONE -> {CAMPAIGN_DIR} (4 batch + 20 small = 24 jobs, max 250 CPUs)")


if __name__ == "__main__":
    main()
