#!/usr/bin/env python3
"""Build the 12-job reverse-shock Sycamore campaign (`sycamore_reverse_shock_vegas208`).

Covers the 8 bursts with previously excluded (`Include = 0`) rows, flipping every row
back to `Include = 1`:
  - Original-10 bursts (`111228A`, `131030A`, `140506A`, `221009A`): both `powerlaw_rs`
    and `wall_rs` (`q = 1`, `s = 4.0` fixed).
  - Non-10 Meeting Book bursts (`090424`, `160131A`, `210905A`, `220101A`): `powerlaw_rs`
    only (`s = 4.0` fixed).

Reverse-shock priors match forward-shock `eps_e`, `eps_b`, and `p` bounds verbatim,
with `jet_duration` in log10 space over `[-1.0, 3.0]` (0.1 to 1000 s).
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
    fix_s_at_value,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters
from jetfit.mcmc.priors import UniformPrior

CAMPAIGN_DIR = Path(__file__).resolve().parent
CASES_DIR = CAMPAIGN_DIR / "cases"
RESULTS_ROOT = "results/sycamore_reverse_shock_vegas208"

S3_CASES = _REPO_ROOT / "campaigns" / "sycamore_3model_vegas208" / "cases"
S3_RESULTS = _REPO_ROOT / "results" / "sycamore_3model_vegas208"
MB_CASES = _REPO_ROOT / "campaigns" / "sycamore_powerlaw_mb_vegas208" / "cases"

SYCAMORE_SAMPLER = {
    "name": "parallel_tempered",
    "num_walkers": 100,
    "burn_length": 1000,
    "run_length": 5000,
    "ntemps": 5,
    "workers": 50,
    "checkpoint_interval": 100,
}

# (event, variant, source_case_dir, seed_path, seed_kind)
CASE_SPECS: list[tuple[str, str, Path, Path, str]] = [
    ("111228A", "powerlaw_rs", S3_CASES / "111228A" / "powerlaw",    S3_RESULTS / "111228A" / "powerlaw" / "pt_resume_state.npz", "ckpt"),
    ("111228A", "wall_rs",     S3_CASES / "111228A" / "wall",        S3_RESULTS / "111228A" / "wall" / "pt_resume_state.npz",     "ckpt"),
    ("131030A", "powerlaw_rs", S3_CASES / "131030A" / "powerlaw",    S3_RESULTS / "131030A" / "powerlaw" / "pt_resume_state.npz", "ckpt"),
    ("131030A", "wall_rs",     S3_CASES / "131030A" / "wall",        S3_RESULTS / "131030A" / "wall" / "pt_resume_state.npz",     "ckpt"),
    ("140506A", "powerlaw_rs", S3_CASES / "140506A" / "powerlaw",    S3_RESULTS / "140506A" / "powerlaw" / "pt_resume_state.npz", "ckpt"),
    ("140506A", "wall_rs",     S3_CASES / "140506A" / "wall",        S3_RESULTS / "140506A" / "wall" / "pt_resume_state.npz",     "ckpt"),
    ("221009A", "powerlaw_rs", S3_CASES / "221009A" / "powerlaw",    S3_RESULTS / "221009A" / "powerlaw" / "pt_resume_state.npz", "ckpt"),
    ("221009A", "wall_rs",     S3_CASES / "221009A" / "wall",        S3_RESULTS / "221009A" / "wall" / "pt_resume_state.npz",     "ckpt"),
    ("090424",  "powerlaw_rs", MB_CASES / "090424" / "powerlaw_mb",  MB_CASES / "090424" / "powerlaw_mb" / "initial_positions.npy",  "npy"),
    ("160131A", "powerlaw_rs", MB_CASES / "160131A" / "powerlaw_mb", MB_CASES / "160131A" / "powerlaw_mb" / "initial_positions.npy", "npy"),
    ("210905A", "powerlaw_rs", MB_CASES / "210905A" / "powerlaw_mb", MB_CASES / "210905A" / "powerlaw_mb" / "initial_positions.npy", "npy"),
    ("220101A", "powerlaw_rs", MB_CASES / "220101A" / "powerlaw_mb", MB_CASES / "220101A" / "powerlaw_mb" / "initial_positions.npy", "npy"),
]

# Power-law bursts whose forward-only chains sit at k ~ -9.8 where RS ODE stalls to 0 flux.
CLAMP_EXTREME_K_CASES = {("111228A", "powerlaw_rs"), ("221009A", "powerlaw_rs")}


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


def _enable_all_obs_rows(src_csv: Path, dst_csv: Path) -> tuple[int, int]:
    """Copy obs.csv with every Include=0 row turned back on (Include=1) and LF endings."""
    with src_csv.open(encoding="utf-8", newline="") as fin:
        reader = csv.DictReader(fin)
        fieldnames = reader.fieldnames
        if not fieldnames or "Include" not in fieldnames:
            raise ValueError(f"{src_csv} has no Include column")
        rows = list(reader)

    re_enabled = 0
    for row in rows:
        raw = str(row.get("Include", "1")).strip()
        if raw in ("0", "0.0", "False", "false", "no", "NO", ""):
            re_enabled += 1
        row["Include"] = "1"

    if re_enabled <= 0:
        raise ValueError(f"Expected excluded rows in {src_csv}, found 0")

    with dst_csv.open("w", encoding="utf-8", newline="\n") as fout:
        writer = csv.DictWriter(fout, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    return len(rows), re_enabled


def _load_source_positions(seed_path: Path, seed_kind: str, expected_shape: tuple[int, int, int]) -> np.ndarray:
    if seed_kind == "ckpt":
        with np.load(seed_path, allow_pickle=False) as archive:
            if "last_pos" not in archive:
                raise KeyError(f"Missing last_pos in {seed_path}: keys={list(archive.keys())}")
            pos = np.asarray(archive["last_pos"], dtype=float)
    elif seed_kind == "npy":
        pos = np.asarray(np.load(seed_path, allow_pickle=False), dtype=float)
    else:
        raise ValueError(f"Unknown seed_kind: {seed_kind}")

    if pos.shape != expected_shape or not np.isfinite(pos).all():
        raise ValueError(f"Invalid source seed {pos.shape} (expected {expected_shape}) in {seed_path}")
    return pos


def _append_reverse_shock_entries(tgt_cfg: dict, event: str) -> dict[str, tuple[float, float]]:
    by_name = {item["name"]: item for item in tgt_cfg["model"]}
    eps_e_pr = by_name["eps_e"]["prior"]
    eps_b_pr = by_name["eps_b"]["prior"]
    p_pr = by_name["p"]["prior"]
    bounds = {
        "eps_e": (float(eps_e_pr["lower"]), float(eps_e_pr["upper"])),
        "eps_b": (float(eps_b_pr["lower"]), float(eps_b_pr["upper"])),
        "p": (float(p_pr["lower"]), float(p_pr["upper"])),
        "jet_duration": (-1.0, 3.0),
    }
    if bounds["eps_e"] != (-6.0, 0.0) or bounds["eps_b"] != (-10.0, 0.0) or bounds["p"] != (2.0, 3.5):
        raise AssertionError(f"{event}: unexpected forward microphysics bounds: {bounds}")

    tgt_cfg["model"].extend(
        [
            {"name": "reverse_shock", "scale": "linear", "value": True},
            {
                "name": "jet_duration",
                "scale": "log",
                "prior": {"type": "uniform", "lower": -1.0, "upper": 3.0},
            },
            {
                "name": "reverse_eps_e",
                "scale": "log",
                "prior": {"type": "uniform", "lower": bounds["eps_e"][0], "upper": bounds["eps_e"][1]},
            },
            {
                "name": "reverse_eps_b",
                "scale": "log",
                "prior": {"type": "uniform", "lower": bounds["eps_b"][0], "upper": bounds["eps_b"][1]},
            },
            {
                "name": "reverse_p",
                "scale": "linear",
                "prior": {"type": "uniform", "lower": bounds["p"][0], "upper": bounds["p"][1]},
            },
        ]
    )
    return bounds


def _build_rs_seed_positions(
    src_pos: np.ndarray,
    src_params: Parameters,
    tgt_params: Parameters,
    event: str,
    variant: str,
    array_id: int,
) -> tuple[np.ndarray, int]:
    src_index = {(p.category, p.name): i for i, p in enumerate(src_params.fitting)}
    rs_new_keys = {
        ("model", "jet_duration"),
        ("model", "reverse_eps_e"),
        ("model", "reverse_eps_b"),
        ("model", "reverse_p"),
    }
    seeded = np.empty((src_pos.shape[0], src_pos.shape[1], len(tgt_params.fitting)), dtype=float)
    for tgt_i, param in enumerate(tgt_params.fitting):
        key = (param.category, param.name)
        if key in rs_new_keys:
            continue
        if key not in src_index:
            raise KeyError(f"{event}/{variant}: unmapped non-RS parameter {key}")
        seeded[..., tgt_i] = src_pos[..., src_index[key]]

    rng = np.random.default_rng(20261219 + array_id)
    idx_by_name = {p.name: i for i, p in enumerate(tgt_params.fitting)}

    clamped_k = 0
    if (event, variant) in CLAMP_EXTREME_K_CASES and "k" in idx_by_name:
        k_idx = idx_by_name["k"]
        bad = seeded[..., k_idx] < -2.5
        clamped_k = int(np.sum(bad))
        if clamped_k > 0:
            seeded[..., k_idx][bad] = rng.uniform(-2.5, 0.5, size=clamped_k)

    shape = seeded.shape[:2]
    fwd_ee = seeded[..., idx_by_name["eps_e"]]
    fwd_eb = seeded[..., idx_by_name["eps_b"]]
    fwd_p = seeded[..., idx_by_name["p"]]

    dur_log = rng.uniform(0.0, 2.0, size=shape)
    rev_ee = np.clip(fwd_ee + rng.normal(0.0, 0.25, size=shape), -5.5, -0.35)
    rev_eb = np.clip(fwd_eb + rng.normal(0.0, 0.35, size=shape), -9.5, -0.5)
    # Keep reverse microphysical sum strictly below 0.9 for valid VegasAfterglow states.
    too_high = (10.0 ** rev_ee + 10.0 ** rev_eb) >= 0.9
    if np.any(too_high):
        rev_ee[too_high] = np.minimum(rev_ee[too_high], np.log10(0.45))
        rev_eb[too_high] = np.minimum(rev_eb[too_high], np.log10(0.40))
    rev_p = np.clip(fwd_p + rng.normal(0.0, 0.05, size=shape), 2.02, 3.45)

    seeded[..., idx_by_name["jet_duration"]] = dur_log
    seeded[..., idx_by_name["reverse_eps_e"]] = rev_ee
    seeded[..., idx_by_name["reverse_eps_b"]] = rev_eb
    seeded[..., idx_by_name["reverse_p"]] = rev_p

    if not np.isfinite(seeded).all():
        raise ValueError(f"Non-finite values in RS seed positions for {event}/{variant}")
    for idx, param in enumerate(tgt_params.fitting):
        if isinstance(param.prior, UniformPrior):
            vals = seeded[..., idx]
            lo, hi = float(param.prior.lower), float(param.prior.upper)
            if np.any((vals < lo) | (vals > hi)):
                raise ValueError(
                    f"{event}/{variant}: seed out of UniformPrior for {param.name}: "
                    f"[{vals.min()}, {vals.max()}] not in [{lo}, {hi}]"
                )
    return seeded, clamped_k


def main() -> None:
    CASES_DIR.mkdir(parents=True, exist_ok=True)
    task_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\n"]
    manifest_entries = []

    for array_id, (event, variant, src_case, seed_path, seed_kind) in enumerate(CASE_SPECS):
        src_meta = json.loads((src_case / "case.json").read_text(encoding="utf-8"))
        src_toml_path = src_case / "model.toml"
        src_obs_path = src_case / "obs.csv"
        src_cfg = tomllib.loads(src_toml_path.read_text(encoding="utf-8"))
        src_params = Parameters.from_toml(copy.deepcopy(src_cfg))

        tgt_cfg = fix_s_at_value(copy.deepcopy(src_cfg), 4.0)
        tgt_cfg.setdefault("source_extinction_model", str(src_meta.get("source_extinction_model", "ccm89")))
        rs_bounds = _append_reverse_shock_entries(tgt_cfg, event)

        if variant == "wall_rs":
            q_item = next(m for m in tgt_cfg["model"] if m["name"] == "q")
            if q_item.get("scale") != "log" or float(q_item.get("value")) != 0.0 or "prior" in q_item:
                raise AssertionError(f"{event}/wall_rs: q must stay fixed log 0.0 (q=1), got {q_item}")

        dumped_toml = dump_model_toml(tgt_cfg)
        parsed_tgt = tomllib.loads(dumped_toml)
        tgt_params = Parameters.from_toml(parsed_tgt)

        expected_src_shape = (
            SYCAMORE_SAMPLER["ntemps"],
            SYCAMORE_SAMPLER["num_walkers"],
            len(src_params.fitting),
        )
        src_pos = _load_source_positions(seed_path, seed_kind, expected_src_shape)
        seeded, clamped_k = _build_rs_seed_positions(src_pos, src_params, tgt_params, event, variant, array_id)

        case_dir = CASES_DIR / event / variant
        case_dir.mkdir(parents=True, exist_ok=True)

        obs_dest = case_dir / "obs.csv"
        total_rows, re_enabled = _enable_all_obs_rows(src_obs_path, obs_dest)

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
        anchor_s = float(src_meta.get("anchor_seconds", 0.01)) if variant == "wall_rs" else None
        case_json = {
            "array_id": array_id,
            "event": event,
            "variant": variant,
            "model_name": str(parsed_tgt["name"]),
            "source_extinction_model": str(tgt_params.source_extinction_model or "ccm89"),
            "igm_absorption_model": str(tgt_params.igm_absorption_model or "none"),
            "host_hi_absorption_model": str(tgt_params.host_hi_absorption_model or "none"),
            "anchor_seconds": anchor_s,
            "bandpass_integration": "none",
            "dimension": len(fitting_params),
            "total_rows": total_rows,
            "excluded_rows_re_enabled": re_enabled,
            "seed_clamped_k_walkers": clamped_k,
            "seed_source": os.path.relpath(seed_path, _REPO_ROOT).replace("\\", "/"),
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
        rel_out = f"{RESULTS_ROOT}/{event}/{variant}"
        task_lines.append(f"{array_id}\t{event}\t{variant}\t{rel_case}\t{rel_out}\n")

        manifest_entries.append(
            {
                "array_id": array_id,
                "event": event,
                "variant": variant,
                "case_dir": rel_case,
                "out_dir": rel_out,
                "dimension": len(fitting_params),
                "total_rows": total_rows,
                "excluded_rows_re_enabled": re_enabled,
                "s_fixed": 4.0,
                "q_fixed": 1.0 if variant == "wall_rs" else None,
                "reverse_shock_bounds": rs_bounds,
                "seed_clamped_k_walkers": clamped_k,
                "source_case_dir": os.path.relpath(src_case, _REPO_ROOT).replace("\\", "/"),
                "source_sha256": {
                    "model.toml": sha256(src_toml_path),
                    "obs.csv": sha256(src_obs_path),
                    "seed": sha256(seed_path),
                },
            }
        )
        print(
            f"[{array_id:2d}] {event:8s} {variant:11s} dim={len(fitting_params):2d} "
            f"rows={total_rows:4d} (+{re_enabled:3d} turned on) clamped_k={clamped_k:3d}",
            flush=True,
        )

    write_text_lf(CAMPAIGN_DIR / "tasks.tsv", "".join(task_lines))
    write_text_lf(
        CAMPAIGN_DIR / "manifest.json",
        json.dumps(
            {
                "campaign": "sycamore_reverse_shock_vegas208",
                "vegas_version": "2.0.8",
                "s_fixed": 4.0,
                "reverse_shock": True,
                "jet_duration_log_bounds": [-1.0, 3.0],
                "sampler": SYCAMORE_SAMPLER,
                "cases": manifest_entries,
            },
            indent=2,
        )
        + "\n",
    )
    print(f"\nBuilt {len(manifest_entries)} reverse-shock cases in {CAMPAIGN_DIR}", flush=True)


if __name__ == "__main__":
    main()
