#!/usr/bin/env python3
"""Build the 17-job non-spreading Wave v2 VegasAfterglow 2.0.8 campaign.

Strict priority order (all lateral_spreading = OFF):
  1. Fixed-q=1 wall (small[0..6]):
       050525A, 080319B, 111228A [free n_in], 160131A [free n_in],
       080413B [free n_in], 140506A [free n_in], 221009A
  2. Reverse shock + free-q (higher priority than fixed-q RS):
       160131A/wall_free_q_log_rs [free n_in, RS ON, replaces 160131A/wall_free_q_log]
  3. Reverse shock with fixed-q=1 & PL RS (111228A/powerlaw_rs DROPPED):
       111228A/wall_rs [batch 0, free n_in], 160131A/wall_rs [free n_in],
       221009A/wall_rs [batch 1], 221009A/powerlaw_rs [batch 2]
  4. Non-RS free-q (lowest priority; 090618 is 2nd-lowest in small):
       050525A, 080319B, 090618 [2nd-lowest], 130612A [lowest, free n_in],
       plus 080413B [batch 3, free n_in]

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
    fix_s_at_value,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters

CAMPAIGN_DIR = Path(__file__).resolve().parent
WAVE_V2_CASES_DIR = _REPO_ROOT / "campaigns" / "sycamore_wave_v2_vegas208" / "cases"
C160131A_CASES_DIR = _REPO_ROOT / "campaigns" / "sycamore_160131A_vegas208" / "cases"
C160131A_RESULTS_DIR = _REPO_ROOT / "results" / "sycamore_160131A_vegas208"
C3MODEL_CASES_DIR = _REPO_ROOT / "campaigns" / "sycamore_3model_vegas208" / "cases"
C3MODEL_RESULTS_DIR = _REPO_ROOT / "results" / "sycamore_3model_vegas208"
CASES_DIR = CAMPAIGN_DIR / "cases"
RESULTS_ROOT = "results/sycamore_wave_v2_nospread_vegas208"

NTEMPS = 5
NWALKERS = 100
BURN_LENGTH = 1000
RUN_LENGTH = 5000
CHECKPOINT_INTERVAL = 100

# (event, variant, priority, order_rank, source_kind, add_n_inside, rng_seed)
JOB_SPECS = [
    # --- 1. Fixed-q=1 wall (ALL go first) ---
    ("050525A", "wall", 1, 10, "wave_v2", False, 0),
    ("080319B", "wall", 1, 11, "wave_v2", False, 0),
    ("111228A", "wall", 1, 12, "wave_v2", True, 0),
    ("160131A", "wall", 1, 13, "160131A", True, 2026122801),
    ("080413B", "wall", 1, 14, "wave_v2", True, 0),
    ("140506A", "wall", 1, 15, "140506A_3model", True, 2026122803),
    ("221009A", "wall", 1, 16, "wave_v2", False, 0),
    # --- 2. Reverse shock + free-q (higher priority than fixed-q RS) ---
    ("160131A", "wall_free_q_log_rs", 1, 20, "160131A_rs_fq", True, 2026122804),
    # --- 3. Reverse shock with fixed-q=1 & PL RS (111228A/powerlaw_rs dropped) ---
    ("111228A", "wall_rs", 1, 30, "wave_v2", True, 0),
    ("160131A", "wall_rs", 1, 31, "160131A", True, 2026122805),
    ("221009A", "wall_rs", 2, 32, "wave_v2", False, 0),
    ("221009A", "powerlaw_rs", 2, 33, "wave_v2", False, 0),
    # --- 4. Non-RS free-q (lowest priority; 090618 is 2nd-lowest in small) ---
    ("050525A", "wall_free_q_log", 2, 40, "wave_v2", False, 0),
    ("080319B", "wall_free_q_log", 2, 41, "wave_v2", False, 0),
    ("080413B", "wall_free_q_log", 2, 42, "wave_v2", True, 0),
    ("090618",  "wall_free_q_log", 2, 43, "wave_v2", False, 0),
    ("130612A", "wall_free_q_log", 2, 44, "wave_v2", True, 0),
]

DEFAULT_BATCH_KEYS = (
    "111228A/wall_rs",
    "221009A/wall_rs",
    "221009A/powerlaw_rs",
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


def _set_bounds(entries: list[dict], name: str, lower: float, upper: float, scale: str = "log") -> None:
    for e in entries:
        if e.get("name") == name:
            e["scale"] = scale
            if "prior" not in e:
                raise ValueError(f"Expected prior on {name}")
            e["prior"]["lower"] = float(lower)
            e["prior"]["upper"] = float(upper)
            return
    raise ValueError(f"Parameter {name} not found")


def _set_q_free_log(entries: list[dict]) -> None:
    for i, e in enumerate(entries):
        if e.get("name") == "q":
            entries[i] = {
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
            return
    raise ValueError("Parameter q not found")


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


def _seed_from_ckpt(
    src_dir: Path,
    ckpt_path: Path,
    tgt_params: Parameters,
    rng_seed: int,
    *,
    is_free_q_log: bool = False,
) -> np.ndarray:
    src_cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    src_params = Parameters.from_toml(src_cfg)
    src_names = [(p.category, p.name) for p in src_params.fitting]
    src_idx = {key: i for i, key in enumerate(src_names)}

    if not ckpt_path.exists():
        raise FileNotFoundError(f"Missing checkpoint: {ckpt_path}")
    with np.load(ckpt_path, allow_pickle=False) as archive:
        src_pos = np.asarray(archive["last_pos"], dtype=float)
    expected_src = (NTEMPS, NWALKERS, len(src_names))
    if src_pos.shape != expected_src or not np.isfinite(src_pos).all():
        raise ValueError(f"Invalid last_pos {src_pos.shape} (expected {expected_src}) in {ckpt_path}")

    rng = np.random.default_rng(rng_seed)
    pos = np.empty((NTEMPS, NWALKERS, len(tgt_params.fitting)), dtype=float)
    n_bubble_col = None

    for j, param in enumerate(tgt_params.fitting):
        nm = param.name
        if nm == "n_inside":
            continue
        key = (param.category, nm)
        if key in src_idx:
            col = src_pos[:, :, src_idx[key]].copy()
        elif nm == "q" and is_free_q_log:
            col = np.clip(rng.normal(0.0, 0.25, size=(NTEMPS, NWALKERS)), -0.95, 0.95)
        else:
            raise ValueError(f"Unseeded parameter: {key}")

        prior = param.prior
        if hasattr(prior, "lower") and hasattr(prior, "upper"):
            lo, hi = float(prior.lower), float(prior.upper)
            eps = 1e-4
            if nm == "omega":
                low_mask = col <= (lo + eps)
                if np.any(low_mask):
                    j_lo, j_hi = (0.015, 0.04) if is_free_q_log else (0.025, 0.05)
                    col[low_mask] = rng.uniform(j_lo, j_hi, size=int(np.count_nonzero(low_mask)))
            col = np.clip(col, lo + eps, hi - eps)
        pos[:, :, j] = col
        if nm == "n_bubble":
            n_bubble_col = col

    for j, param in enumerate(tgt_params.fitting):
        if param.name != "n_inside":
            continue
        assert n_bubble_col is not None
        hi_cap = np.minimum(9.9, n_bubble_col - 0.35)
        col = n_bubble_col - 4.0 + rng.normal(0.0, 0.35, size=(NTEMPS, NWALKERS))
        col = np.clip(col, -9.9, hi_cap)
        if not np.all(col < (n_bubble_col - math.log10(2.0))):
            raise ValueError("n_inside constraint violated during seeding")
        pos[:, :, j] = col

    if not np.isfinite(pos).all():
        raise ValueError("Non-finite initial positions generated")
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

    if len(batch_recs) != 4 or len(small_recs) != 13:
        raise ValueError(f"Expected 4 batch + 13 small jobs, got {len(batch_recs)} batch + {len(small_recs)} small")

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

    for ev, var, prio, order_rank, src_kind, free_nin, rng_seed in JOB_SPECS:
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

        if src_kind == "wave_v2":
            src_dir = WAVE_V2_CASES_DIR / ev / var
            ckpt_path = None
            is_fq_log = var == "wall_free_q_log"
        elif src_kind == "160131A":
            src_dir = C160131A_CASES_DIR / ev / var
            ckpt_path = C160131A_RESULTS_DIR / ev / var / "pt_resume_state.npz"
            is_fq_log = var == "wall_free_q_log"
        elif src_kind == "160131A_rs_fq":
            src_dir = C160131A_CASES_DIR / ev / "wall_rs"
            ckpt_path = C160131A_RESULTS_DIR / ev / "wall_rs" / "pt_resume_state.npz"
            is_fq_log = True
        elif src_kind == "140506A_3model":
            src_dir = C3MODEL_CASES_DIR / ev / "wall"
            ckpt_path = C3MODEL_RESULTS_DIR / ev / "wall" / "pt_resume_state.npz"
            is_fq_log = False
        else:
            raise ValueError(f"Unknown src_kind: {src_kind}")

        if not src_dir.exists():
            raise FileNotFoundError(f"Missing source case: {src_dir}")
        case_dir.mkdir(parents=True, exist_ok=True)

        src_cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
        tgt_cfg = copy.deepcopy(src_cfg)
        tgt_cfg["source_extinction_model"] = "ccm89"
        tgt_cfg["model"] = [e for e in tgt_cfg["model"] if e.get("name") != "lateral_spreading"]
        if src_kind in ("140506A_3model", "160131A_rs_fq"):
            fix_s_at_value(tgt_cfg, 4.0)
            _set_bounds(tgt_cfg["model"], "R_bubble", 16.0, 20.0, scale="log")
            _set_bounds(tgt_cfg["model"], "n_bubble", -6.0, 15.0, scale="log")
            _set_bounds(tgt_cfg["model"], "omega", 0.01 if is_fq_log else 0.02, 0.5, scale="linear")
        if src_kind == "160131A_rs_fq":
            _set_q_free_log(tgt_cfg["model"])
        if free_nin:
            _insert_n_inside_after_n_bubble(tgt_cfg["model"])

        model_text = dump_model_toml(tgt_cfg)
        assert "lateral_spreading" not in model_text, f"lateral_spreading remained in {ev}/{var}"
        write_text_lf(case_dir / "model.toml", model_text)

        obs_raw = (src_dir / "obs.csv").read_text(encoding="utf-8").replace("\r\n", "\n").replace("\r", "\n")
        write_text_lf(case_dir / "obs.csv", obs_raw)

        workers = 50 if f"{ev}/{var}" in batch_keys else 25
        write_text_lf(case_dir / "mcmc_settings.toml", _dump_mcmc_settings_toml(workers))

        tgt_params = Parameters.from_toml(tomllib.loads(model_text))
        if ckpt_path is not None:
            init_pos = _seed_from_ckpt(src_dir, ckpt_path, tgt_params, rng_seed, is_free_q_log=is_fq_log)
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
            g_map = {
                e["name"]: float(e["value"])
                for e in tgt_cfg["model"]
                if e.get("name", "").startswith("vegas_resolution_")
            }
            if len(g_map) == 3:
                grid = [g_map["vegas_resolution_phi"], g_map["vegas_resolution_theta"], g_map["vegas_resolution_t"]]
            else:
                grid = [0.15, 0.5, 15.0]

        fitting_meta = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in tgt_params.fitting
        ]
        sha_map = {
            fname: sha256(case_dir / fname)
            for fname in ("obs.csv", "model.toml", "mcmc_settings.toml", "initial_positions.npy")
        }
        total_rows = int(src_meta.get("total_rows") or max(0, len([ln for ln in obs_raw.splitlines() if ln.strip()]) - 1))
        case_meta = {
            "array_id": 0,
            "event": ev,
            "variant": var,
            "priority": prio,
            "order_rank": order_rank,
            "model_name": src_meta["model_name"],
            "source_extinction_model": "ccm89",
            "igm_absorption_model": src_meta["igm_absorption_model"],
            "host_hi_absorption_model": src_meta["host_hi_absorption_model"],
            "anchor_seconds": src_meta["anchor_seconds"],
            "bandpass_integration": src_meta["bandpass_integration"],
            "lateral_spreading": False,
            "free_n_inside": bool(free_nin),
            "grid": grid,
            "dimension": len(fitting_meta),
            "total_rows": total_rows,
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
            f"BUILT #{order_rank} P{prio} {ev:7s}/{var:19s} dim={len(fitting_meta):2d} "
            f"rows={case_meta['total_rows']:4d} grid={tuple(case_meta['grid'])} "
            f"spread=False n_in={case_meta['free_n_inside']}"
        )

    _write_task_tables(all_records, batch_keys)
    print(f"DONE -> {CAMPAIGN_DIR} (4 batch + 13 small = 17 jobs, max 250 CPUs)")


if __name__ == "__main__":
    main()
