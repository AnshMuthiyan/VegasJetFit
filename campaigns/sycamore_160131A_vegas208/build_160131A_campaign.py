#!/usr/bin/env python3
"""Build the 4-job Sycamore VegasAfterglow 2.0.8 campaign for GRB 160131A.

Tasks (50 cores each on lowpri, s = 4.0 fixed, CCM89, Meeting Book grid (0.15, 0.5, 15.0)):
  0: 160131A / wall             (q = 1 fixed, 537 included rows, seeded from powerlaw_mb)
  1: 160131A / wall_free_q_log  (log10 q in [-1, 1], 537 included rows, seeded from powerlaw_mb)
  2: 160131A / wall_rs          (q = 1 fixed + reverse shock, 832 included rows, seeded from powerlaw_rs)
  3: 160131A / powerlaw_rs      (n017 in [-6, 15] + reverse shock, 832 included rows, seeded from powerlaw_rs)
"""

from __future__ import annotations

import copy
import json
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
RESULTS_ROOT = "results/sycamore_160131A_vegas208"
EVENT = "160131A"

PL_MB_CASE = _REPO_ROOT / "campaigns" / "sycamore_powerlaw_mb_vegas208" / "cases" / EVENT / "powerlaw_mb"
PL_MB_CKPT = _REPO_ROOT / "results" / "sycamore_powerlaw_mb_vegas208" / EVENT / "powerlaw_mb" / "pt_resume_state.npz"
PL_RS_CASE = _REPO_ROOT / "campaigns" / "sycamore_reverse_shock_vegas208" / "cases" / EVENT / "powerlaw_rs"
PL_RS_CKPT = _REPO_ROOT / "results" / "sycamore_reverse_shock_vegas208" / EVENT / "powerlaw_rs" / "pt_resume_state.npz"

SYCAMORE_SAMPLER = {
    "name": "parallel_tempered",
    "num_walkers": 100,
    "burn_length": 1000,
    "run_length": 5000,
    "ntemps": 5,
    "workers": 50,
    "checkpoint_interval": 100,
}

WALL_MODEL_NAME = "StructuredSpheroidShellVegasDylanSpectrumModel"
PL_MODEL_NAME = "PowerlawJetVegasDylanSpectrumModel"

WALL_SPECS = [
    {
        "array_id": 0,
        "variant": "wall",
        "model_name": WALL_MODEL_NAME,
        "src_case": PL_MB_CASE,
        "src_ckpt": PL_MB_CKPT,
        "anchor_seconds": 0.01,
        "is_wall": True,
        "free_q_log": False,
        "is_rs": False,
        "r_bubble_seed": (17.5, 0.35),
        "n_bubble_seed": (4.0, 0.6),
        "omega_seed": (0.12, 0.06),
        "rng_seed": 2026122200,
    },
    {
        "array_id": 1,
        "variant": "wall_free_q_log",
        "model_name": WALL_MODEL_NAME,
        "src_case": PL_MB_CASE,
        "src_ckpt": PL_MB_CKPT,
        "anchor_seconds": 0.01,
        "is_wall": True,
        "free_q_log": True,
        "is_rs": False,
        "r_bubble_seed": (17.5, 0.35),
        "n_bubble_seed": (4.0, 0.6),
        "omega_seed": (0.12, 0.06),
        "q_log_seed": (0.0, 0.25),
        "rng_seed": 2026122201,
    },
    {
        "array_id": 2,
        "variant": "wall_rs",
        "model_name": WALL_MODEL_NAME,
        "src_case": PL_RS_CASE,
        "src_ckpt": PL_RS_CKPT,
        "anchor_seconds": 0.01,
        "is_wall": True,
        "free_q_log": False,
        "is_rs": True,
        "r_bubble_seed": (18.0, 0.35),
        "n_bubble_seed": (2.3, 0.6),
        "omega_seed": (0.12, 0.06),
        "rng_seed": 2026122202,
    },
    {
        "array_id": 3,
        "variant": "powerlaw_rs",
        "model_name": PL_MODEL_NAME,
        "src_case": PL_RS_CASE,
        "src_ckpt": PL_RS_CKPT,
        "anchor_seconds": None,
        "is_wall": False,
        "free_q_log": False,
        "is_rs": True,
        "rng_seed": 2026122203,
    },
]


def _dump_mcmc_settings_toml(sampler_cfg: dict) -> str:
    lines = ["[sampler]"]
    for key in (
        "name",
        "num_walkers",
        "burn_length",
        "run_length",
        "ntemps",
        "workers",
        "checkpoint_interval",
    ):
        val = sampler_cfg[key]
        lines.append(f'{key} = "{val}"' if isinstance(val, str) else f"{key} = {val}")
    return "\n".join(lines) + "\n"


def _load_src_param_names(src_case: Path) -> list[str]:
    cfg = tomllib.loads((src_case / "model.toml").read_text(encoding="utf-8"))
    params = Parameters.from_toml(cfg)
    return [p.name for p in params.fitting]


def _load_last_pos(ckpt_path: Path, expected_shape: tuple[int, int, int]) -> np.ndarray:
    if not ckpt_path.exists():
        raise FileNotFoundError(f"Missing checkpoint: {ckpt_path}")
    with np.load(ckpt_path, allow_pickle=False) as archive:
        if "last_pos" not in archive:
            raise KeyError(f"Missing last_pos in {ckpt_path}: {list(archive.keys())}")
        pos = np.asarray(archive["last_pos"], dtype=float)
    if pos.shape != expected_shape or not np.isfinite(pos).all():
        raise ValueError(f"Invalid last_pos {pos.shape} (expected {expected_shape}) in {ckpt_path}")
    return pos


def _wall_entries(free_q_log: bool) -> list[dict]:
    if free_q_log:
        q_entry = {
            "name": "q",
            "scale": "log",
            "prior": {
                "type": "uniform",
                "lower": -1.0,
                "upper": 1.0,
                "initial_guess": 0.0,
                "initial_sigma": 0.25,
            },
        }
    else:
        q_entry = {
            "name": "q",
            "scale": "log",
            "value": 0.0,
        }
    omega_lower = 0.001 if free_q_log else 0.02
    return [
        {
            "name": "R_bubble",
            "scale": "log",
            "prior": {
                "type": "uniform",
                "lower": 16.0,
                "upper": 20.0,
                "initial_guess": 17.8,
                "initial_sigma": 0.5,
            },
        },
        q_entry,
        {
            "name": "n_bubble",
            "scale": "log",
            "prior": {
                "type": "uniform",
                "lower": -6.0,
                "upper": 15.0,
                "initial_guess": 3.0,
                "initial_sigma": 1.0,
            },
        },
        {
            "name": "omega",
            "scale": "linear",
            "prior": {
                "type": "uniform",
                "lower": omega_lower,
                "upper": 0.5,
                "initial_guess": 0.12,
                "initial_sigma": 0.05,
            },
        },
    ]


def _build_model_cfg(spec: dict) -> dict:
    src_cfg = tomllib.loads((spec["src_case"] / "model.toml").read_text(encoding="utf-8"))
    tgt_cfg = copy.deepcopy(src_cfg)
    tgt_cfg["name"] = spec["model_name"]
    fix_s_at_value(tgt_cfg, 4.0)

    if spec["is_wall"]:
        rs_names = {"reverse_shock", "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p"}
        kept = []
        rs_entries = []
        for entry in tgt_cfg["model"]:
            nm = entry.get("name")
            if nm in ("n017", "k"):
                continue
            if nm in rs_names:
                rs_entries.append(entry)
            else:
                kept.append(entry)
        tgt_cfg["model"] = kept + _wall_entries(spec["free_q_log"]) + rs_entries
    else:
        # Enforce updated n017 upper bound = 15.0 for all future power-law runs.
        found_n017 = False
        for entry in tgt_cfg["model"]:
            if entry.get("name") == "n017":
                entry["prior"]["upper"] = 15.0
                found_n017 = True
        if not found_n017:
            raise ValueError(f"{spec['variant']}: n017 entry not found in source model.toml")
    return tgt_cfg


def _build_initial_positions(spec: dict, tgt_params: Parameters) -> np.ndarray:
    ntemps = SYCAMORE_SAMPLER["ntemps"]
    nwalkers = SYCAMORE_SAMPLER["num_walkers"]
    src_names = _load_src_param_names(spec["src_case"])
    src_pos = _load_last_pos(spec["src_ckpt"], (ntemps, nwalkers, len(src_names)))
    src_index = {nm: idx for idx, nm in enumerate(src_names)}

    rng = np.random.default_rng(spec["rng_seed"])
    tgt_names = [p.name for p in tgt_params.fitting]
    pos = np.empty((ntemps, nwalkers, len(tgt_names)), dtype=float)

    for j, param in enumerate(tgt_params.fitting):
        nm = param.name
        if nm in src_index:
            col = src_pos[:, :, src_index[nm]].copy()
        elif nm == "R_bubble":
            mu, sig = spec["r_bubble_seed"]
            col = rng.normal(mu, sig, size=(ntemps, nwalkers))
        elif nm == "n_bubble":
            mu, sig = spec["n_bubble_seed"]
            col = rng.normal(mu, sig, size=(ntemps, nwalkers))
        elif nm == "omega":
            mu, sig = spec["omega_seed"]
            col = rng.normal(mu, sig, size=(ntemps, nwalkers))
        elif nm == "q":
            mu, sig = spec["q_log_seed"]
            col = np.clip(rng.normal(mu, sig, size=(ntemps, nwalkers)), -0.95, 0.95)
        else:
            raise ValueError(f"{spec['variant']}: unexpected unseeded parameter {nm}")

        prior = param.prior
        if hasattr(prior, "lower") and hasattr(prior, "upper"):
            eps = 1e-4
            col = np.clip(col, float(prior.lower) + eps, float(prior.upper) - eps)
        pos[:, :, j] = col

    if not np.isfinite(pos).all():
        raise ValueError(f"{spec['variant']}: non-finite values in generated initial_positions.npy")
    return pos


def _copy_obs_lf(src_csv: Path, dst_csv: Path) -> int:
    raw = src_csv.read_text(encoding="utf-8").replace("\r\n", "\n").replace("\r", "\n")
    write_text_lf(dst_csv, raw)
    return max(0, len([ln for ln in raw.splitlines() if ln.strip()]) - 1)


def main() -> None:
    CASES_DIR.mkdir(parents=True, exist_ok=True)
    tasks_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir"]
    manifest_cases = []

    for spec in WALL_SPECS:
        variant = spec["variant"]
        case_dir = CASES_DIR / EVENT / variant
        case_dir.mkdir(parents=True, exist_ok=True)

        tgt_cfg = _build_model_cfg(spec)
        model_text = dump_model_toml(tgt_cfg)
        write_text_lf(case_dir / "model.toml", model_text)

        mcmc_text = _dump_mcmc_settings_toml(SYCAMORE_SAMPLER)
        write_text_lf(case_dir / "mcmc_settings.toml", mcmc_text)

        total_rows = _copy_obs_lf(spec["src_case"] / "obs.csv", case_dir / "obs.csv")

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
            "array_id": spec["array_id"],
            "event": EVENT,
            "variant": variant,
            "model_name": spec["model_name"],
            "source_extinction_model": tgt_cfg.get("source_extinction_model", "ccm89"),
            "igm_absorption_model": "none",
            "host_hi_absorption_model": "none",
            "anchor_seconds": spec["anchor_seconds"],
            "bandpass_integration": "none",
            "dimension": len(fitting_meta),
            "total_rows": total_rows,
            "seed_source": os.path.relpath(spec["src_ckpt"], _REPO_ROOT).replace("\\", "/"),
            "fitting_parameters": fitting_meta,
            "sha256": sha_map,
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_meta, indent=2) + "\n")

        rel_case = os.path.relpath(case_dir, _REPO_ROOT).replace("\\", "/")
        rel_out = f"{RESULTS_ROOT}/{EVENT}/{variant}"
        tasks_lines.append(f"{spec['array_id']}\t{EVENT}\t{variant}\t{rel_case}\t{rel_out}")
        manifest_cases.append({
            "array_id": spec["array_id"],
            "event": EVENT,
            "variant": variant,
            "model_name": spec["model_name"],
            "dimension": len(fitting_meta),
            "total_rows": total_rows,
            "anchor_seconds": spec["anchor_seconds"],
            "case_dir": rel_case,
            "out_dir": rel_out,
        })
        print(
            f"BUILT array={spec['array_id']} {EVENT}/{variant} dim={len(fitting_meta)} "
            f"rows={total_rows} anchor={spec['anchor_seconds']} seed={case_meta['seed_source']}"
        )

    write_text_lf(CAMPAIGN_DIR / "tasks.tsv", "\n".join(tasks_lines) + "\n")
    manifest = {
        "campaign": "sycamore_160131A_vegas208",
        "event": EVENT,
        "vegas_version": "2.0.8",
        "sampler": SYCAMORE_SAMPLER,
        "cases": manifest_cases,
    }
    write_text_lf(CAMPAIGN_DIR / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    print(f"DONE -> {CAMPAIGN_DIR}")


if __name__ == "__main__":
    main()
