#!/usr/bin/env python3
"""Build the 10 Sycamore lowpri free-q wall bundles seeded from Phase 1 VegasAfterglow 2.0.8 wall chains."""

from __future__ import annotations

import copy
import hashlib
import json
from pathlib import Path
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_sycamore_campaign import (
    ANCHOR_SECONDS,
    EVENTS,
    dump_model_toml,
    fix_s_at_value,
    write_text_lf,
)
from jetfit.mcmc.mcmc import log_prior_fn
from jetfit.mcmc.parameters import Parameters


VARIANT = "wall_free_q"

MCMC_SETTINGS_TEXT = """# Sycamore lowpri 100-core parallel-tempered MCMC settings for free-q wall (VegasAfterglow 2.0.8)

[sampler]
name = 'parallel_tempered'
num_walkers = 100
burn_length = 1000
run_length = 5000
ntemps = 5
workers = 100
checkpoint_interval = 50
"""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def make_free_q_config(wall_cfg: dict) -> dict:
    """Thaw q on a linear uniform prior [0.1, 10.0] and fix s=4.0 while keeping other wall settings identical."""
    cfg = copy.deepcopy(wall_cfg)
    cfg["name"] = "StructuredSpheroidShellVegasDylanSpectrumModel"
    cfg["source_extinction_model"] = "ccm89"
    fix_s_at_value(cfg, 4.0)

    found_q = False
    for entry in cfg["model"]:
        if entry.get("name") == "q":
            entry.pop("value", None)
            entry["scale"] = "linear"
            entry["prior"] = {
                "type": "uniform",
                "lower": 0.1,
                "upper": 10.0,
                "initial_guess": 1.0,
                "initial_sigma": 0.5,
            }
            found_q = True
            break
    if not found_q:
        raise KeyError("Missing 'q' entry in source wall model.toml")
    return cfg


def draw_q_temperature_row(temp_idx: int, nwalkers: int, rng: np.random.Generator) -> np.ndarray:
    """Draw initial linear q values near 1 for cold walkers and spanning prolate/oblate on hotter chains."""
    if temp_idx == 0:
        vals = np.clip(1.0 + rng.normal(0.0, 0.25, size=nwalkers), 0.15, 9.8)
    elif temp_idx == 1:
        vals = np.clip(1.0 + rng.normal(0.0, 0.80, size=nwalkers), 0.15, 9.8)
    else:
        half = nwalkers // 2
        prolate = rng.uniform(0.15, 1.0, size=half)
        oblate = rng.uniform(1.0, 9.5, size=nwalkers - half)
        vals = np.concatenate((prolate, oblate))
        rng.shuffle(vals)
    return vals.astype(float)


def seed_free_q_positions(
    source_positions: np.ndarray,
    source_params: Parameters,
    target_params: Parameters,
    rng: np.random.Generator,
) -> np.ndarray:
    """Transfer all shared dimensions from Phase 1 wall last_pos and insert drawn linear q."""
    ntemps, nwalkers, _ = source_positions.shape
    src_map = {(p.category, p.name): idx for idx, p in enumerate(source_params.fitting)}
    tgt_list = list(target_params.fitting)
    positions = np.empty((ntemps, nwalkers, len(tgt_list)), dtype=float)

    for t in range(ntemps):
        q_draws = draw_q_temperature_row(t, nwalkers, rng)
        for w in range(nwalkers):
            row = source_positions[t, w]
            for j, p in enumerate(tgt_list):
                key = (p.category, p.name)
                if key == ("model", "q"):
                    positions[t, w, j] = float(q_draws[w])
                elif key in src_map:
                    positions[t, w, j] = float(row[src_map[key]])
                else:
                    raise KeyError(f"Unmapped fitting parameter in free-q config: {key}")

            if not np.isfinite(log_prior_fn(positions[t, w], target_params)):
                raise ValueError(f"Non-finite log_prior_fn at t={t}, w={w}")

    return positions


def main() -> None:
    phase1_cases_root = _REPO_ROOT / "campaigns" / "sycamore_3model_vegas208" / "cases"
    phase1_results_root = _REPO_ROOT / "results" / "sycamore_3model_vegas208"
    out_campaign = Path(__file__).resolve().parent
    cases_root = out_campaign / "cases"
    cases_root.mkdir(parents=True, exist_ok=True)

    tasks_rows = []
    manifest_cases = []

    for array_id, event in enumerate(EVENTS):
        src_case = phase1_cases_root / event / "wall"
        src_res = phase1_results_root / event / "wall"
        ckpt_path = src_res / "pt_resume_state.npz"
        if not ckpt_path.exists():
            raise FileNotFoundError(f"Missing Phase 1 wall checkpoint for {event}: {ckpt_path}")

        wall_raw = tomllib.loads((src_case / "model.toml").read_text(encoding="utf-8"))
        wall_params_src = Parameters.from_toml(wall_raw)
        with np.load(ckpt_path, allow_pickle=False) as ckpt:
            if "last_pos" not in ckpt:
                raise KeyError(f"Missing 'last_pos' in {ckpt_path}")
            wall_last_pos = np.asarray(ckpt["last_pos"], dtype=float)

        target_cfg = make_free_q_config(wall_raw)
        target_params = Parameters.from_toml(target_cfg)
        rng = np.random.default_rng(20261213 + 100 * array_id)
        target_seed = seed_free_q_positions(wall_last_pos, wall_params_src, target_params, rng)

        if target_seed.shape != (5, 100, len(target_params.fitting)) or not np.isfinite(target_seed).all():
            raise ValueError(f"Invalid seed shape/finiteness for {event}/{VARIANT}: {target_seed.shape}")

        case_dir = cases_root / event / VARIANT
        case_dir.mkdir(parents=True, exist_ok=True)

        obs_text = (src_case / "obs.csv").read_text(encoding="utf-8")
        write_text_lf(case_dir / "obs.csv", obs_text)
        write_text_lf(case_dir / "model.toml", dump_model_toml(target_cfg))
        write_text_lf(case_dir / "mcmc_settings.toml", MCMC_SETTINGS_TEXT)
        np.save(case_dir / "initial_positions.npy", target_seed, allow_pickle=False)

        fitting_list = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in target_params.fitting
        ]
        case_meta = {
            "array_id": array_id,
            "event": event,
            "variant": VARIANT,
            "model_name": target_cfg["name"],
            "source_extinction_model": target_params.source_extinction_model,
            "igm_absorption_model": target_params.igm_absorption_model,
            "host_hi_absorption_model": target_params.host_hi_absorption_model,
            "anchor_seconds": ANCHOR_SECONDS,
            "bandpass_integration": "none",
            "dimension": len(fitting_list),
            "q_prior": {"scale": "linear", "lower": 0.1, "upper": 10.0},
            "seed_source": f"results/sycamore_3model_vegas208/{event}/wall/pt_resume_state.npz (last_pos) + linear q draws",
            "fitting_parameters": fitting_list,
            "sha256": {
                "obs.csv": sha256(case_dir / "obs.csv"),
                "model.toml": sha256(case_dir / "model.toml"),
                "mcmc_settings.toml": sha256(case_dir / "mcmc_settings.toml"),
                "initial_positions.npy": sha256(case_dir / "initial_positions.npy"),
            },
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_meta, indent=2) + "\n")

        rel_case = f"campaigns/sycamore_free_q_vegas208/cases/{event}/{VARIANT}"
        tasks_rows.append(
            f"{array_id}\t{event}\t{VARIANT}\t{rel_case}\t{target_cfg['name']}\t{target_params.source_extinction_model}\t{len(fitting_list)}"
        )
        manifest_cases.append(case_meta)

    header = "array_id\tevent\tvariant\tcase_dir\tmodel_name\tsource_extinction_model\tdim"
    write_text_lf(out_campaign / "tasks.tsv", header + "\n" + "\n".join(tasks_rows) + "\n")

    manifest = {
        "campaign": "sycamore_free_q_vegas208",
        "vegas_version": "2.0.8",
        "partition": "lowpri",
        "workers_per_job": 100,
        "total_jobs": len(manifest_cases),
        "events": list(EVENTS),
        "variant": VARIANT,
        "q_prior": {"scale": "linear", "lower": 0.1, "upper": 10.0},
        "cases": manifest_cases,
    }
    write_text_lf(out_campaign / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    print(f"BUILT {len(manifest_cases)} free-q wall bundles in {out_campaign}")


if __name__ == "__main__":
    main()
