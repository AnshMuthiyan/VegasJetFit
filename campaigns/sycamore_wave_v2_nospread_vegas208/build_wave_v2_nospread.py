#!/usr/bin/env python3
"""Build the 14-job non-spreading Wave v2 VegasAfterglow 2.0.8 campaign.

Includes:
  - Fixed-q=1 wall runs first (050525A, 080319B, 111228A [free n_in], 160131A [free n_in])
  - Reverse-shock runs next (111228A/wall_rs [batch], 111228A/powerlaw_rs, 221009A/*rs [batch])
  - Free-q runs last (050525A, 080319B, 160131A [free n_in], 090618 [2nd-lowest], 130612A [lowest, free n_in],
    plus 080413B [batch, free n_in]; 111228A/wall_free_q_log is explicitly excluded)

Writes to results/sycamore_wave_v2_nospread_vegas208/<EVENT>/<VARIANT> so existing
results are preserved untouched.
"""

from __future__ import annotations

import argparse
import copy
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_sycamore_campaign import (
    dump_model_toml,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters

CAMPAIGN_DIR = Path(__file__).resolve().parent
WAVE_V2_CASES_DIR = _REPO_ROOT / "campaigns" / "sycamore_wave_v2_vegas208" / "cases"
C160131A_CASES_DIR = _REPO_ROOT / "campaigns" / "sycamore_160131A_vegas208" / "cases"
C160131A_RESULTS_DIR = _REPO_ROOT / "results" / "sycamore_160131A_vegas208"
CASES_DIR = CAMPAIGN_DIR / "cases"
RESULTS_ROOT = "results/sycamore_wave_v2_nospread_vegas208"

NTEMPS = 5
NWALKERS = 100
BURN_LENGTH = 1000
RUN_LENGTH = 5000
CHECKPOINT_INTERVAL = 100

# Explicit ordering: (event, variant, priority, order_rank, source_kind, add_n_inside, rng_seed)
JOB_SPECS = [
    # --- Fixed-q=1 wall (always BEFORE free-q) ---
    ("050525A", "wall", 1, 10, "wave_v2", False, 0),
    ("080319B", "wall", 1, 11, "wave_v2", False, 0),
    ("111228A", "wall", 1, 12, "wave_v2", True, 0),
    ("160131A", "wall", 1, 13, "160131A", True, 2026122801),
    # --- Reverse shock ---
    ("111228A", "wall_rs", 1, 20, "wave_v2", True, 0),
    ("111228A", "powerlaw_rs", 1, 21, "wave_v2", False, 0),
    ("221009A", "powerlaw_rs", 2, 22, "wave_v2", False, 0),
    ("221009A", "wall_rs", 2, 23, "wave_v2", False, 0),
    # --- Free-q (090618 is second-lowest priority; 111228A/wall_free_q_log excluded) ---
    ("050525A", "wall_free_q_log", 1, 30, "wave_v2", False, 0),
    ("080319B", "wall_free_q_log", 1, 31, "wave_v2", False, 0),
    ("160131A", "wall_free_q_log", 1, 32, "160131A", True, 2026122802),
    ("080413B", "wall_free_q_log", 2, 33, "wave_v2", True, 0),
    ("090618",  "wall_free_q_log", 2, 34, "wave_v2", False, 0),
    ("130612A", "wall_free_q_log", 2, 35, "wave_v2", True, 0),
]

DEFAULT_BATCH_KEYS = (
    "111228A/wall_rs",
    "221009A/powerlaw_rs",
    "221009A/wall_rs",
    "080413B/wall_free_q_log",
)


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


def _insert_n_inside_after_n_bubble(entries: list[dict]) -> None:
    if any(e.get("name") == "n_inside" for e in entries):
        return
    entry_obj = {
        "name": "n_inside",
        "scale": "log",
        "prior": {
            "type": "uniform",
            "lower": -10.0,
            "upper": 10.0,
            "initial_guess": -3.0,
            "initial_sigma": 1.0,
        },
    }
    for i, e in enumerate(entries):
        if e.get("name") == "n_bubble":
            entries.insert(i + 1, entry_obj)
            return
    entries.append(entry_obj)


def _build_160131A_positions(src_dir: Path, ckpt_path: Path, tgt_params: Parameters, rng_seed: int) -> np.ndarray:
    src_cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    src_params = Parameters.from_toml(src_cfg)
    src_names = [(p.category, p.name) for p in src_params.fitting]
    src_idx = {key: i for i, key in enumerate(src_names)}

    if not ckpt_path.exists():
        raise FileNotFoundError(f"Missing 160131A checkpoint: {ckpt_path}")
    with np.load(ckpt_path, allow_pickle=False) as archive:
        src_pos = np.asarray(archive["last_pos"], dtype=float)
    expected_src = (NTEMPS, NWALKERS, len(src_names))
    if src_pos.shape != expected_src or not np.isfinite(src_pos).all():
        raise ValueError(f"Invalid last_pos {src_pos.shape} (expected {expected_src}) in {ckpt_path}")

    rng = np.random.default_rng(rng_seed)
    pos = np.empty((NTEMPS, NWALKERS, len(tgt_params.fitting)), dtype=float)
    n_bubble_col = None

    for j, param in enumerate(tgt_params.fitting):
        if param.name == "n_inside":
            continue
        key = (param.category, param.name)
        if key not in src_idx:
            raise ValueError(f"160131A unseeded parameter: {key}")
        col = src_pos[:, :, src_idx[key]].copy()
        prior = param.prior
        if hasattr(prior, "lower") and hasattr(prior, "upper"):
            eps = 1e-4
            col = np.clip(col, float(prior.lower) + eps, float(prior.upper) - eps)
        pos[:, :, j] = col
        if param.name == "n_bubble":
            n_bubble_col = col

    for j, param in enumerate(tgt_params.fitting):
        if param.name != "n_inside":
            continue
        assert n_bubble_col is not None
        hi_cap = np.minimum(9.9, n_bubble_col - 0.35)
        col = n_bubble_col - 4.0 + rng.normal(0.0, 0.35, size=(NTEMPS, NWALKERS))
        col = np.clip(col, -9.9, hi_cap)
        if not np.all(col < (n_bubble_col - math.log10(2.0))):
            raise ValueError("160131A n_inside constraint violated during seeding")
        pos[:, :, j] = col

    if not np.isfinite(pos).all():
        raise ValueError("Non-finite initial positions for 160131A")
    return pos


def _refresh_case_metadata(case_dir: Path, workers: int, array_id: int) -> None:
    mcmc_text = _dump_mcmc_settings_toml(workers)
    write_text_lf(case_dir / "mcmc_settings.toml", mcmc_text)
    meta_path = case_dir / "case.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    meta["array_id"] = int(array_id)
    meta["sha256"]["mcmc_settings.toml"] = sha256(case_dir / "mcmc_settings.toml")
    write_text_lf(meta_path, json.dumps(meta, indent=2) + "\n")


def _write_task_tables(all_records: list[dict], batch_keys: set[str]) -> None:
    def sort_key(rec: dict) -> tuple[int, str, str]:
        return (rec["order_rank"], rec["event"], rec["variant"])

    batch_recs = sorted([r for r in all_records if f"{r['event']}/{r['variant']}" in batch_keys], key=sort_key)
    small_recs = sorted([r for r in all_records if f"{r['event']}/{r['variant']}" not in batch_keys], key=sort_key)

    if len(batch_recs) != 4 or len(small_recs) != 10:
        raise ValueError(f"Expected 4 batch + 10 small jobs, got {len(batch_recs)} batch + {len(small_recs)} small")

    batch_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\tpriority"]
    for idx, rec in enumerate(batch_recs):
        _refresh_case_metadata(_REPO_ROOT / rec["case_dir"], 50, idx)
        rec["partition"] = "batch"
        rec["cpus"] = 50
        rec["array_id"] = idx
        batch_lines.append(
            f"{idx}\t{rec['event']}\t{rec['variant']}\t{rec['case_dir']}\t{rec['out_dir']}\t{rec['priority']}"
        )

    small_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\tpriority"]
    for idx, rec in enumerate(small_recs):
        _refresh_case_metadata(_REPO_ROOT / rec["case_dir"], 25, idx)
        rec["partition"] = "small"
        rec["cpus"] = 25
        rec["array_id"] = idx
        small_lines.append(
            f"{idx}\t{rec['event']}\t{rec['variant']}\t{rec['case_dir']}\t{rec['out_dir']}\t{rec['priority']}"
        )

    write_text_lf(CAMPAIGN_DIR / "tasks_batch_50c.tsv", "\n".join(batch_lines) + "\n")
    write_text_lf(CAMPAIGN_DIR / "tasks_small_25c.tsv", "\n".join(small_lines) + "\n")

    manifest = {
        "campaign": "sycamore_wave_v2_nospread_vegas208",
        "vegas_version": "2.0.8",
        "lateral_spreading": False,
        "total_jobs": len(all_records),
        "max_cpus_peak": 200,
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

    for ev, var, prio, order_rank, src_kind, free_nin, rng_seed in JOB_SPECS:
        src_dir = (WAVE_V2_CASES_DIR if src_kind == "wave_v2" else C160131A_CASES_DIR) / ev / var
        case_dir = CASES_DIR / ev / var
        rel_case = os.path.relpath(case_dir, _REPO_ROOT).replace("\\", "/")
        rel_out = f"{RESULTS_ROOT}/{ev}/{var}"

        if args.rewrite_tables_only:
            meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
            all_records.append({
                "event": ev,
                "variant": var,
                "priority": prio,
                "order_rank": order_rank,
                "model_name": meta["model_name"],
                "dimension": meta["dimension"],
                "total_rows": meta["total_rows"],
                "anchor_seconds": meta["anchor_seconds"],
                "free_n_inside": meta["free_n_inside"],
                "grid": meta["grid"],
                "case_dir": rel_case,
                "out_dir": rel_out,
            })
            continue

        if not src_dir.exists():
            raise FileNotFoundError(f"Missing source case: {src_dir}")
        case_dir.mkdir(parents=True, exist_ok=True)

        # Clone model.toml with lateral_spreading strictly removed (OFF).
        src_cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
        tgt_cfg = copy.deepcopy(src_cfg)
        tgt_cfg["model"] = [e for e in tgt_cfg["model"] if e.get("name") != "lateral_spreading"]
        if free_nin:
            _insert_n_inside_after_n_bubble(tgt_cfg["model"])
        model_text = dump_model_toml(tgt_cfg)
        assert "lateral_spreading" not in model_text, f"lateral_spreading remained in {ev}/{var}"
        write_text_lf(case_dir / "model.toml", model_text)

        # Copy obs.csv (pure LF).
        obs_raw = (src_dir / "obs.csv").read_text(encoding="utf-8").replace("\r\n", "\n").replace("\r", "\n")
        write_text_lf(case_dir / "obs.csv", obs_raw)

        workers = 50 if f"{ev}/{var}" in batch_keys else 25
        write_text_lf(case_dir / "mcmc_settings.toml", _dump_mcmc_settings_toml(workers))

        tgt_params = Parameters.from_toml(tomllib.loads(model_text))
        if src_kind == "160131A":
            ckpt_path = C160131A_RESULTS_DIR / ev / var / "pt_resume_state.npz"
            init_pos = _build_160131A_positions(src_dir, ckpt_path, tgt_params, rng_seed)
            np.save(case_dir / "initial_positions.npy", init_pos)
            seed_source = os.path.relpath(ckpt_path, _REPO_ROOT).replace("\\", "/")
        else:
            shutil.copy2(src_dir / "initial_positions.npy", case_dir / "initial_positions.npy")
            init_pos = np.load(case_dir / "initial_positions.npy", allow_pickle=False)
            seed_source = os.path.relpath(src_dir / "initial_positions.npy", _REPO_ROOT).replace("\\", "/")

        expected_shape = (NTEMPS, NWALKERS, len(tgt_params.fitting))
        if init_pos.shape != expected_shape or not np.isfinite(init_pos).all():
            raise ValueError(f"Invalid initial_positions shape {init_pos.shape} vs {expected_shape} for {ev}/{var}")

        src_meta = json.loads((src_dir / "case.json").read_text(encoding="utf-8"))
        grid = src_meta.get("grid")
        if grid is None:
            g_map = {e["name"]: float(e["value"]) for e in tgt_cfg["model"] if e.get("name", "").startswith("vegas_resolution_")}
            grid = [g_map["vegas_resolution_phi"], g_map["vegas_resolution_theta"], g_map["vegas_resolution_t"]]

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
            "priority": prio,
            "order_rank": order_rank,
            "model_name": src_meta["model_name"],
            "source_extinction_model": src_meta["source_extinction_model"],
            "igm_absorption_model": src_meta["igm_absorption_model"],
            "host_hi_absorption_model": src_meta["host_hi_absorption_model"],
            "anchor_seconds": src_meta["anchor_seconds"],
            "bandpass_integration": src_meta["bandpass_integration"],
            "lateral_spreading": False,
            "free_n_inside": bool(free_nin),
            "grid": grid,
            "dimension": len(fitting_meta),
            "total_rows": src_meta["total_rows"],
            "seed_source": seed_source,
            "fitting_parameters": fitting_meta,
            "sha256": sha_map,
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_meta, indent=2) + "\n")

        all_records.append({
            "event": ev,
            "variant": var,
            "priority": prio,
            "order_rank": order_rank,
            "model_name": case_meta["model_name"],
            "dimension": len(fitting_meta),
            "total_rows": case_meta["total_rows"],
            "anchor_seconds": case_meta["anchor_seconds"],
            "free_n_inside": case_meta["free_n_inside"],
            "grid": case_meta["grid"],
            "case_dir": rel_case,
            "out_dir": rel_out,
        })
        print(
            f"BUILT #{order_rank} P{prio} {ev:7s}/{var:15s} dim={len(fitting_meta):2d} "
            f"rows={case_meta['total_rows']:4d} grid={tuple(case_meta['grid'])} "
            f"spread=False n_in={case_meta['free_n_inside']}"
        )

    _write_task_tables(all_records, batch_keys)
    print(f"DONE -> {CAMPAIGN_DIR} (4 batch + 10 small = 14 jobs, max 200 new CPUs)")


if __name__ == "__main__":
    main()
