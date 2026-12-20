#!/usr/bin/env python3
"""Build the 4-burst high-resolution spherical wall + reverse-shock campaign (`wall_rs_hires`).

Sources each burst verbatim from `campaigns/sycamore_reverse_shock_vegas208/cases/<EVENT>/wall_rs/`
(all `Include = 0` rows already re-enabled, `q = 1`, `s = 4.0` fixed, reverse-shock microphysics
matching forward bounds, `jet_duration` log10 `[-1, 3]`) and upgrades ONLY the VegasAfterglow
integration grid `(vegas_resolution_phi, vegas_resolution_theta, vegas_resolution_t)` to match
the corrected `wall_hires` / ultra-fine grids.
"""

from __future__ import annotations

import copy
import csv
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
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters

CAMPAIGN_DIR = Path(__file__).resolve().parent
CASES_DIR = CAMPAIGN_DIR / "cases"
SRC_CASES_ROOT = _REPO_ROOT / "campaigns" / "sycamore_reverse_shock_vegas208" / "cases"
VARIANT = "wall_rs_hires"
RESULTS_ROOT = "results/sycamore_wall_rs_hires_vegas208"

RES_KEYS = ("vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t")

BURST_GRIDS: list[tuple[str, tuple[float, float, float]]] = [
    ("111228A", (0.30, 3.00, 30.0)),
    ("131030A", (0.15, 1.50, 15.0)),
    ("140506A", (0.15, 1.333333, 15.0)),
    ("221009A", (0.20, 3.00, 20.0)),
]

SYCAMORE_SAMPLER = {
    "name": "parallel_tempered",
    "num_walkers": 100,
    "burn_length": 1000,
    "run_length": 5000,
    "ntemps": 5,
    "workers": 50,
    "checkpoint_interval": 100,
}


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


def _assert_only_resolution_changed(
    src_cfg: dict,
    tgt_cfg: dict,
    grid: tuple[float, float, float],
    event: str,
) -> None:
    if tgt_cfg.get("name") != src_cfg.get("name"):
        raise AssertionError(f"{event}: model name changed")
    expected_res = dict(zip(RES_KEYS, (float(grid[0]), float(grid[1]), float(grid[2]))))
    for section in ("model", "extinction", "offsets", "host", "slop"):
        src_entries = src_cfg.get(section, [])
        tgt_entries = tgt_cfg.get(section, [])
        if len(src_entries) != len(tgt_entries):
            raise AssertionError(f"{event}/{section}: entry count changed")
        for s_item, t_item in zip(src_entries, tgt_entries):
            name = s_item.get("name")
            if section == "model" and name in expected_res:
                if float(t_item.get("value")) != expected_res[name] or "prior" in t_item:
                    raise AssertionError(f"{event}: {name} mismatch {t_item} vs {expected_res[name]}")
                continue
            if s_item != t_item:
                raise AssertionError(f"{event}/{section}/{name}: drifted from wall_rs ({t_item} != {s_item})")

    by_name = {item["name"]: item for item in tgt_cfg["model"]}
    assert by_name["q"]["scale"] == "log" and float(by_name["q"]["value"]) == 0.0 and "prior" not in by_name["q"]
    assert by_name["s"]["scale"] == "linear" and float(by_name["s"]["value"]) == 4.0 and "prior" not in by_name["s"]
    assert by_name["reverse_shock"]["value"] is True and "prior" not in by_name["reverse_shock"]
    assert (by_name["jet_duration"]["scale"], by_name["jet_duration"]["prior"]["lower"], by_name["jet_duration"]["prior"]["upper"]) == ("log", -1.0, 3.0)
    assert (by_name["reverse_eps_e"]["scale"], by_name["reverse_eps_e"]["prior"]["lower"], by_name["reverse_eps_e"]["prior"]["upper"]) == ("log", -6.0, 0.0)
    assert (by_name["reverse_eps_b"]["scale"], by_name["reverse_eps_b"]["prior"]["lower"], by_name["reverse_eps_b"]["prior"]["upper"]) == ("log", -10.0, 0.0)
    assert (by_name["reverse_p"]["scale"], by_name["reverse_p"]["prior"]["lower"], by_name["reverse_p"]["prior"]["upper"]) == ("linear", 2.0, 3.5)


def main() -> None:
    CASES_DIR.mkdir(parents=True, exist_ok=True)
    task_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\n"]
    manifest_entries = []

    for array_id, (event, grid) in enumerate(BURST_GRIDS):
        src_case = SRC_CASES_ROOT / event / "wall_rs"
        src_meta = json.loads((src_case / "case.json").read_text(encoding="utf-8"))
        src_cfg = tomllib.loads((src_case / "model.toml").read_text(encoding="utf-8"))
        src_grid = {item["name"]: float(item["value"]) for item in src_cfg["model"] if item.get("name") in RES_KEYS}

        tgt_cfg = _set_resolution(src_cfg, grid)
        dumped_toml = dump_model_toml(tgt_cfg)
        parsed_tgt = tomllib.loads(dumped_toml)
        _assert_only_resolution_changed(src_cfg, parsed_tgt, grid, event)
        tgt_params = Parameters.from_toml(parsed_tgt)

        case_dir = CASES_DIR / event / VARIANT
        case_dir.mkdir(parents=True, exist_ok=True)

        obs_bytes = (src_case / "obs.csv").read_bytes().replace(b"\r\n", b"\n")
        obs_dest = case_dir / "obs.csv"
        obs_dest.write_bytes(obs_bytes)
        with obs_dest.open(encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        rem_excl = sum(1 for r in rows if str(r.get("Include", "1")).strip() != "1")
        if rem_excl != 0:
            raise AssertionError(f"{event}: expected 0 excluded rows, found {rem_excl}")

        model_dest = case_dir / "model.toml"
        write_text_lf(model_dest, dumped_toml)

        mcmc_dest = case_dir / "mcmc_settings.toml"
        write_text_lf(mcmc_dest, _dump_mcmc_settings_toml(SYCAMORE_SAMPLER))

        init_dest = case_dir / "initial_positions.npy"
        init_dest.write_bytes((src_case / "initial_positions.npy").read_bytes())
        pos = np.load(init_dest, allow_pickle=False)
        expected_shape = (SYCAMORE_SAMPLER["ntemps"], SYCAMORE_SAMPLER["num_walkers"], len(tgt_params.fitting))
        if pos.shape != expected_shape or not np.isfinite(pos).all():
            raise ValueError(f"{event}: invalid initial_positions shape/values {pos.shape} vs {expected_shape}")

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
            "bandpass_integration": "none",
            "dimension": len(fitting_params),
            "total_rows": len(rows),
            "excluded_rows_re_enabled": int(src_meta.get("excluded_rows_re_enabled", 0)),
            "seed_source": os.path.relpath(src_case / "initial_positions.npy", _REPO_ROOT).replace("\\", "/"),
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
                "total_rows": len(rows),
                "source_grid": [src_grid[k] for k in RES_KEYS],
                "target_grid": list(grid),
                "q_fixed": 1.0,
                "s_fixed": 4.0,
                "reverse_shock": True,
                "source_case_dir": os.path.relpath(src_case, _REPO_ROOT).replace("\\", "/"),
            }
        )
        print(
            f"[{array_id}] {event:8s} dim={len(fitting_params):2d} rows={len(rows):4d} "
            f"grid=({src_grid['vegas_resolution_phi']:.2f},{src_grid['vegas_resolution_theta']:.2f},{src_grid['vegas_resolution_t']:.0f}) "
            f"-> ({grid[0]:.2f},{grid[1]:.3f},{grid[2]:.0f})",
            flush=True,
        )

    write_text_lf(CAMPAIGN_DIR / "tasks.tsv", "".join(task_lines))
    write_text_lf(
        CAMPAIGN_DIR / "manifest.json",
        json.dumps(
            {
                "campaign": "sycamore_wall_rs_hires_vegas208",
                "variant": VARIANT,
                "vegas_version": "2.0.8",
                "q_fixed": 1.0,
                "s_fixed": 4.0,
                "reverse_shock": True,
                "sampler": SYCAMORE_SAMPLER,
                "cases": manifest_entries,
            },
            indent=2,
        )
        + "\n",
    )
    print(f"\nBuilt {len(manifest_entries)} wall_rs_hires cases in {CAMPAIGN_DIR}", flush=True)


if __name__ == "__main__":
    main()
