#!/usr/bin/env python3
"""Build the 8-burst high-resolution spherical wall (`q = 1`, `s = 4.0`) Sycamore campaign (`wall_hires`).

Uses each burst's existing `sycamore_3model_vegas208/cases/<EVENT>/wall` observations
and parameter bounds verbatim, fixes `s = 4.0` (linear), keeps `q` fixed at `log 0.0`
(`q = 1`), upgrades `(vegas_resolution_phi, vegas_resolution_theta, vegas_resolution_t)`
based on the 9-burst wall resolution ladder and theta-only benchmark, and seeds all
5 temperatures x 100 walkers from `results/sycamore_3model_vegas208/<EVENT>/wall/pt_resume_state.npz`.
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
    seed_matching_positions,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters
from jetfit.mcmc.priors import UniformPrior

CAMPAIGN_DIR = Path(__file__).resolve().parent
CASES_DIR = CAMPAIGN_DIR / "cases"
SRC_CASES_ROOT = _REPO_ROOT / "campaigns" / "sycamore_3model_vegas208" / "cases"
SRC_RESULTS_ROOT = _REPO_ROOT / "results" / "sycamore_3model_vegas208"
VARIANT = "wall_hires"
RESULTS_ROOT = "results/sycamore_wall_hires_vegas208"

# Ordered array_id 0..7 with upgraded (phi_ppd, theta_ppd, time_per_log10_decade) grids.
BURST_GRIDS: list[tuple[str, tuple[float, float, float]]] = [
    ("050525A", (0.30, 2.00, 30.0)),
    ("050922C", (0.15, 1.00, 15.0)),
    ("080413B", (0.20, 2.00, 20.0)),
    ("090618",  (0.15, 1.00, 15.0)),
    ("111228A", (0.30, 3.00, 30.0)),
    ("130612A", (0.20, 2.00, 20.0)),
    ("131030A", (0.15, 1.50, 15.0)),
    ("221009A", (0.20, 3.00, 20.0)),
]

SYCAMORE_SAMPLER = {
    "name": "parallel_tempered",
    "num_walkers": 100,
    "burn_length": 1000,
    "run_length": 5000,
    "ntemps": 5,
    "workers": 100,
    "checkpoint_interval": 100,
}

RES_KEYS = ("vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t")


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


def _set_resolution(cfg: dict, grid: tuple[float, float, float]) -> dict:
    updated = copy.deepcopy(cfg)
    target = dict(zip(RES_KEYS, (float(grid[0]), float(grid[1]), float(grid[2]))))
    found = set()
    for item in updated["model"]:
        if item.get("name") in target:
            item["scale"] = "linear"
            item["value"] = target[item["name"]]
            item.pop("prior", None)
            found.add(item["name"])
    for key in RES_KEYS:
        if key not in found:
            updated["model"].append({"name": key, "scale": "linear", "value": target[key]})
    return updated


def _normalize_entry(entry: dict) -> dict:
    out = {"name": entry.get("name"), "scale": entry.get("scale")}
    if "value" in entry:
        out["value"] = entry["value"]
    if "prior" in entry:
        pr = dict(entry["prior"])
        pr.pop("initial_guess", None)
        pr.pop("initial_sigma", None)
        out["prior"] = pr
    return out


def _assert_expected_config(
    src_cfg: dict,
    tgt_cfg: dict,
    grid: tuple[float, float, float],
    event: str,
) -> None:
    if tgt_cfg.get("name") != src_cfg.get("name"):
        raise AssertionError(f"{event}: model name changed: {tgt_cfg.get('name')} != {src_cfg.get('name')}")

    expected_res = dict(zip(RES_KEYS, (float(grid[0]), float(grid[1]), float(grid[2]))))
    for section in ("model", "extinction", "offsets", "host", "slop"):
        src_entries = src_cfg.get(section, [])
        tgt_entries = tgt_cfg.get(section, [])
        if len(src_entries) != len(tgt_entries):
            raise AssertionError(f"{event}/{section}: entry count changed ({len(tgt_entries)} != {len(src_entries)})")
        for s_item, t_item in zip(src_entries, tgt_entries):
            name = s_item.get("name")
            if name != t_item.get("name"):
                raise AssertionError(f"{event}/{section}: name/order drift {t_item} vs {s_item}")
            if section == "model" and name == "s":
                if t_item.get("scale") != "linear" or float(t_item.get("value")) != 4.0 or "prior" in t_item:
                    raise AssertionError(f"{event}: s must be fixed linear 4.0, got {t_item}")
                continue
            if section == "model" and name == "q":
                if t_item.get("scale") != "log" or float(t_item.get("value")) != 0.0 or "prior" in t_item:
                    raise AssertionError(f"{event}: q must stay fixed log 0.0 (q=1), got {t_item}")
                continue
            if section == "model" and name in expected_res:
                if float(t_item.get("value")) != expected_res[name] or "prior" in t_item:
                    raise AssertionError(f"{event}: {name} mismatch {t_item} vs {expected_res[name]}")
                continue
            if _normalize_entry(s_item) != _normalize_entry(t_item):
                raise AssertionError(
                    f"{event}/{section}/{name}: parameter drifted from source wall/model.toml:\n"
                    f"  expected={_normalize_entry(s_item)}\n"
                    f"  actual={_normalize_entry(t_item)}"
                )


def _load_seed_positions(
    ckpt_path: Path,
    src_params: Parameters,
    tgt_params: Parameters,
) -> np.ndarray:
    expected_src = (SYCAMORE_SAMPLER["ntemps"], SYCAMORE_SAMPLER["num_walkers"], len(src_params.fitting))
    with np.load(ckpt_path, allow_pickle=False) as archive:
        if "last_pos" not in archive:
            raise KeyError(f"Missing last_pos in {ckpt_path}: keys={list(archive.keys())}")
        raw_pos = np.asarray(archive["last_pos"], dtype=float)
    if raw_pos.shape != expected_src:
        raise ValueError(f"Source last_pos shape {raw_pos.shape} != {expected_src} in {ckpt_path}")

    seeded = seed_matching_positions(raw_pos, src_params, tgt_params)
    expected_tgt = (SYCAMORE_SAMPLER["ntemps"], SYCAMORE_SAMPLER["num_walkers"], len(tgt_params.fitting))
    if seeded.shape != expected_tgt or not np.isfinite(seeded).all():
        raise ValueError(f"Invalid seeded positions {seeded.shape} for {ckpt_path}")

    for idx, param in enumerate(tgt_params.fitting):
        if isinstance(param.prior, UniformPrior):
            vals = seeded[..., idx]
            lo, hi = float(param.prior.lower), float(param.prior.upper)
            if np.any((vals < lo) | (vals > hi)):
                raise ValueError(
                    f"Seed out of UniformPrior bounds for {param.name}: "
                    f"[{vals.min()}, {vals.max()}] not in [{lo}, {hi}]"
                )
    return seeded


def main() -> None:
    CASES_DIR.mkdir(parents=True, exist_ok=True)
    task_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\n"]
    manifest_entries = []

    for array_id, (event, grid) in enumerate(BURST_GRIDS):
        src_case = SRC_CASES_ROOT / event / "wall"
        src_res = SRC_RESULTS_ROOT / event / "wall"
        src_meta = json.loads((src_case / "case.json").read_text(encoding="utf-8"))
        src_toml_path = src_case / "model.toml"
        src_obs_path = src_case / "obs.csv"
        src_ckpt_path = src_res / "pt_resume_state.npz"

        src_cfg = tomllib.loads(src_toml_path.read_text(encoding="utf-8"))
        src_params = Parameters.from_toml(copy.deepcopy(src_cfg))
        src_grid = {
            item["name"]: float(item["value"])
            for item in src_cfg["model"]
            if item.get("name") in RES_KEYS
        }

        tgt_cfg = fix_s_at_value(copy.deepcopy(src_cfg), 4.0)
        tgt_cfg = _set_resolution(tgt_cfg, grid)
        tgt_cfg.setdefault("source_extinction_model", str(src_meta.get("source_extinction_model", "ccm89")))
        _assert_expected_config(src_cfg, tgt_cfg, grid, event)

        dumped_toml = dump_model_toml(tgt_cfg)
        parsed_tgt = tomllib.loads(dumped_toml)
        _assert_expected_config(src_cfg, parsed_tgt, grid, event)
        tgt_params = Parameters.from_toml(parsed_tgt)

        seeded = _load_seed_positions(src_ckpt_path, src_params, tgt_params)

        case_dir = CASES_DIR / event / VARIANT
        case_dir.mkdir(parents=True, exist_ok=True)

        obs_dest = case_dir / "obs.csv"
        obs_dest.write_bytes(src_obs_path.read_bytes())

        model_dest = case_dir / "model.toml"
        write_text_lf(model_dest, dumped_toml)

        mcmc_dest = case_dir / "mcmc_settings.toml"
        write_text_lf(mcmc_dest, _dump_mcmc_settings_toml(SYCAMORE_SAMPLER))

        init_dest = case_dir / "initial_positions.npy"
        np.save(init_dest, seeded, allow_pickle=False)

        fitting_params = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in tgt_params.fitting
        ]
        case_json = {
            "array_id": array_id,
            "event": event,
            "variant": VARIANT,
            "model_name": str(parsed_tgt["name"]),
            "source_extinction_model": str(tgt_params.source_extinction_model or "ccm89"),
            "igm_absorption_model": str(tgt_params.igm_absorption_model or "none"),
            "host_hi_absorption_model": str(tgt_params.host_hi_absorption_model or "none"),
            "anchor_seconds": float(src_meta.get("anchor_seconds", 0.01)),
            "bandpass_integration": str(src_meta.get("bandpass_integration", "none")),
            "dimension": len(fitting_params),
            "seed_source": f"results/sycamore_3model_vegas208/{event}/wall/pt_resume_state.npz[last_pos]",
            "fitting_parameters": fitting_params,
            "sha256": {
                "obs.csv": sha256(obs_dest),
                "model.toml": sha256(model_dest),
                "mcmc_settings.toml": sha256(mcmc_dest),
                "initial_positions.npy": sha256(init_dest),
            },
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_json, indent=2) + "\n")

        rel_case = os.path.relpath(case_dir, _REPO_ROOT).replace("\\", "/")
        rel_out = f"{RESULTS_ROOT}/{event}/{VARIANT}"
        task_lines.append(f"{array_id}\t{event}\t{VARIANT}\t{rel_case}\t{rel_out}\n")

        manifest_entries.append(
            {
                "array_id": array_id,
                "event": event,
                "variant": VARIANT,
                "case_dir": rel_case,
                "out_dir": rel_out,
                "dimension": len(fitting_params),
                "source_grid": [src_grid[k] for k in RES_KEYS],
                "target_grid": list(grid),
                "q_fixed": 1.0,
                "s_fixed": 4.0,
                "source_sha256": {
                    "model.toml": sha256(src_toml_path),
                    "obs.csv": sha256(src_obs_path),
                    "pt_resume_state.npz": sha256(src_ckpt_path),
                },
            }
        )
        print(
            f"[{array_id}] {event:8s} dim={len(fitting_params):2d} "
            f"grid=({src_grid['vegas_resolution_phi']:.2f},{src_grid['vegas_resolution_theta']:.3f},{src_grid['vegas_resolution_t']:.0f}) "
            f"-> ({grid[0]:.2f},{grid[1]:.2f},{grid[2]:.0f}) q=1 s=4.0",
            flush=True,
        )

    write_text_lf(CAMPAIGN_DIR / "tasks.tsv", "".join(task_lines))
    write_text_lf(
        CAMPAIGN_DIR / "manifest.json",
        json.dumps(
            {
                "campaign": "sycamore_wall_hires_vegas208",
                "variant": VARIANT,
                "vegas_version": "2.0.8",
                "q_fixed": 1.0,
                "s_fixed": 4.0,
                "sampler": SYCAMORE_SAMPLER,
                "events": manifest_entries,
            },
            indent=2,
        )
        + "\n",
    )
    print(f"\nBuilt {len(manifest_entries)} wall_hires cases in {CAMPAIGN_DIR}", flush=True)


if __name__ == "__main__":
    main()
