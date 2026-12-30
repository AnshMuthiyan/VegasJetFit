#!/usr/bin/env python3
"""Build the 9-job Wave v2b non-spreading campaign (omega <= 1.0, flare RS cancelled).

Replaces the unstarted/cancelled Wave v2 jobs while leaving the 7 currently running
fixed-q=1 wall jobs in sycamore_wave_v2_nospread_vegas208 completely untouched:

  batch (50c, --array=0-3%1):
    [0] 080319B/wall_rs          (P1, combined mystery+sycamore CSV 2549 pts, omega in [0.02, 1.0])
    [1] 221009A/wall_rs          (P1, 3 Spectral Index pts excluded -> 1653 inc, omega in [0.02, 1.0])
    [2] 221009A/powerlaw_rs      (P1, 3 Spectral Index pts excluded -> 1653 inc)
    [3] 080413B/wall_free_q_log  (P2, free n_inside, omega in [0.01, 1.0])

  small (25c, --array=0-4%7):
    [0] 080319B/powerlaw_rs      (P1, combined mystery+sycamore CSV 2549 pts)
    [1] 050525A/wall_free_q_log  (P2, omega in [0.01, 1.0])
    [2] 080319B/wall_free_q_log  (P2, omega in [0.01, 1.0])
    [3] 090618/wall_free_q_log   (P2, 2nd-lowest, omega in [0.01, 1.0])
    [4] 130612A/wall_free_q_log  (P2, lowest, free n_inside, omega in [0.01, 1.0])
"""

from __future__ import annotations

import csv
import json
import math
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
CASES_DIR = CAMPAIGN_DIR / "cases"
NS_CASES = _REPO_ROOT / "campaigns" / "sycamore_wave_v2_nospread_vegas208" / "cases"
PLMB_CASES = _REPO_ROOT / "campaigns" / "sycamore_powerlaw_mb_vegas208" / "cases"
PLMB_RESULTS = _REPO_ROOT / "results" / "sycamore_powerlaw_mb_vegas208"
COMBINED_080319B = _REPO_ROOT / "jetfit" / "resources" / "grbs" / "080319B" / "080319B_combined_mystery_sycamore.csv"
OBS_221009A_EXCL3 = NS_CASES / "221009A" / "wall" / "obs.csv"
RESULTS_ROOT = "results/sycamore_wave_v2_nospread_vegas208"

NTEMPS = 5
NWALKERS = 100
BURN_LENGTH = 1000
RUN_LENGTH = 5000
CHECKPOINT_INTERVAL = 100

NEW_080319B_OFFSETS = ("I_offset", "R_offset", "V_offset", "r_offset")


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


def _set_model_entry(entries: list[dict], obj: dict) -> None:
    name = obj["name"]
    for i, e in enumerate(entries):
        if e.get("name") == name:
            entries[i] = obj
            return
    entries.append(obj)


def _set_bounds(entries: list[dict], name: str, lower: float, upper: float, scale: str | None = None) -> None:
    for e in entries:
        if e.get("name") == name:
            if scale is not None:
                e["scale"] = scale
            e["prior"]["lower"] = float(lower)
            e["prior"]["upper"] = float(upper)
            return
    raise ValueError(f"Parameter {name!r} not found")


def _add_reverse_shock_entries(entries: list[dict]) -> None:
    _set_model_entry(entries, {"name": "reverse_shock", "scale": "linear", "value": True})
    _set_model_entry(entries, {
        "name": "jet_duration",
        "scale": "log",
        "prior": {"type": "uniform", "lower": -1.0, "upper": 3.0},
    })
    _set_model_entry(entries, {
        "name": "reverse_eps_e",
        "scale": "log",
        "prior": {"type": "uniform", "lower": -6.0, "upper": 0.0},
    })
    _set_model_entry(entries, {
        "name": "reverse_eps_b",
        "scale": "log",
        "prior": {"type": "uniform", "lower": -10.0, "upper": 0.0},
    })
    _set_model_entry(entries, {
        "name": "reverse_p",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": 2.0, "upper": 3.5},
    })


def _add_080319b_offsets(cfg: dict) -> None:
    offsets = cfg.setdefault("offsets", [])
    existing = {e.get("name") for e in offsets}
    for name in NEW_080319B_OFFSETS:
        if name not in existing:
            offsets.append({
                "name": name,
                "scale": "linear",
                "prior": {"type": "gaussian", "mu": 0.0, "sigma": 0.03},
            })


def _obs_row_counts(obs_path: Path) -> tuple[int, int]:
    with obs_path.open("r", encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    total = len(rows)
    inc = sum(
        1 for r in rows
        if (r.get("Include") or "").strip().lower() not in ("0", "0.0", "false", "")
    )
    return total, inc


def _seed_rs_positions(
    src_cfg: dict,
    src_pos: np.ndarray,
    tgt_params: Parameters,
    rng_seed: int,
    *,
    clip_k: tuple[float, float] | None = None,
) -> np.ndarray:
    src_params = Parameters.from_toml(src_cfg)
    src_idx = {(p.category, p.name): i for i, p in enumerate(src_params.fitting)}
    expected_src = (NTEMPS, NWALKERS, len(src_params.fitting))
    if src_pos.shape != expected_src or not np.isfinite(src_pos).all():
        raise ValueError(f"Invalid source positions {src_pos.shape} (expected {expected_src})")

    rng = np.random.default_rng(rng_seed)
    pos = np.empty((NTEMPS, NWALKERS, len(tgt_params.fitting)), dtype=float)

    fs_ee = src_pos[:, :, src_idx[("model", "eps_e")]]
    fs_eb = src_pos[:, :, src_idx[("model", "eps_b")]]
    fs_p = src_pos[:, :, src_idx[("model", "p")]]

    # Pre-generate paired reverse_eps_e / reverse_eps_b respecting 10**ee + 10**eb < 0.9
    r_ee = np.clip(fs_ee + rng.normal(0.0, 0.2, size=(NTEMPS, NWALKERS)), -5.9, -0.1)
    r_eb = np.clip(fs_eb + rng.normal(0.0, 0.2, size=(NTEMPS, NWALKERS)), -9.9, -0.1)
    bad = (10.0 ** r_ee + 10.0 ** r_eb) >= 0.9
    if np.any(bad):
        # Push the larger component down so sum stays safely below 0.9
        r_ee[bad] = np.minimum(r_ee[bad], math.log10(0.4))
        r_eb[bad] = np.minimum(r_eb[bad], math.log10(0.4))

    for j, param in enumerate(tgt_params.fitting):
        key = (param.category, param.name)
        nm = param.name
        if key in src_idx:
            col = src_pos[:, :, src_idx[key]].copy()
            if nm == "k" and clip_k is not None:
                col = np.clip(col, clip_k[0], clip_k[1])
        elif nm == "jet_duration":
            col = np.clip(rng.normal(1.3, 0.5, size=(NTEMPS, NWALKERS)), -0.9, 2.9)
        elif nm == "reverse_eps_e":
            col = r_ee
        elif nm == "reverse_eps_b":
            col = r_eb
        elif nm == "reverse_p":
            col = np.clip(fs_p + rng.normal(0.0, 0.03, size=(NTEMPS, NWALKERS)), 2.01, 3.45)
        elif param.category == "offsets" and nm in NEW_080319B_OFFSETS:
            col = rng.normal(0.0, 0.01, size=(NTEMPS, NWALKERS))
        else:
            raise ValueError(f"Unseeded parameter: {key}")

        pr = param.prior
        if hasattr(pr, "lower") and hasattr(pr, "upper"):
            eps = 1e-4
            col = np.clip(col, float(pr.lower) + eps, float(pr.upper) - eps)
        pos[:, :, j] = col

    if not np.isfinite(pos).all():
        raise ValueError("Non-finite initial positions generated")
    return pos


def _write_case(
    event: str,
    variant: str,
    partition: str,
    workers: int,
    array_id: int,
    priority: int,
    cfg: dict,
    obs_src: Path,
    positions: np.ndarray,
    anchor_seconds: float | None,
    seed_source: str,
) -> dict:
    case_dir = CASES_DIR / event / variant
    case_dir.mkdir(parents=True, exist_ok=True)

    # Enforce standing rules
    m_entries = cfg["model"]
    _set_model_entry(m_entries, {"name": "lateral_spreading", "scale": "linear", "value": False})
    _set_model_entry(m_entries, {"name": "s", "scale": "linear", "value": 4.0})
    cfg["source_extinction_model"] = "ccm89"

    model_text = dump_model_toml(cfg)
    write_text_lf(case_dir / "model.toml", model_text)
    mcmc_text = _dump_mcmc_settings_toml(workers)
    write_text_lf(case_dir / "mcmc_settings.toml", mcmc_text)
    shutil.copy2(obs_src, case_dir / "obs.csv")
    np.save(case_dir / "initial_positions.npy", np.asarray(positions, dtype=float), allow_pickle=False)

    params = Parameters.from_toml(tomllib.loads(model_text))
    names = [{"category": p.category, "name": p.name, "scale": str(p.scale.value)} for p in params.fitting]
    if positions.shape != (NTEMPS, NWALKERS, len(names)):
        raise ValueError(f"{event}/{variant}: position shape {positions.shape} != {(NTEMPS, NWALKERS, len(names))}")

    fixed = {e["name"]: e["value"] for e in m_entries if "value" in e}
    grid = [
        float(fixed["vegas_resolution_phi"]),
        float(fixed["vegas_resolution_theta"]),
        float(fixed["vegas_resolution_t"]),
    ]
    total_rows, inc_rows = _obs_row_counts(case_dir / "obs.csv")
    free_nin = any(e.get("name") == "n_inside" and "prior" in e for e in m_entries)

    meta = {
        "array_id": int(array_id),
        "event": event,
        "variant": variant,
        "priority": int(priority),
        "model_name": cfg["name"],
        "source_extinction_model": cfg.get("source_extinction_model", "ccm89"),
        "igm_absorption_model": cfg.get("igm_absorption_model", "none"),
        "host_hi_absorption_model": cfg.get("host_hi_absorption_model", "none"),
        "anchor_seconds": anchor_seconds,
        "bandpass_integration": "none",
        "lateral_spreading": False,
        "free_n_inside": free_nin,
        "grid": grid,
        "dimension": len(names),
        "total_rows": total_rows,
        "included_rows": inc_rows,
        "seed_source": seed_source,
        "fitting_parameters": names,
        "sha256": {
            "model.toml": sha256(case_dir / "model.toml"),
            "obs.csv": sha256(case_dir / "obs.csv"),
            "mcmc_settings.toml": sha256(case_dir / "mcmc_settings.toml"),
            "initial_positions.npy": sha256(case_dir / "initial_positions.npy"),
        },
    }
    write_text_lf(case_dir / "case.json", json.dumps(meta, indent=2) + "\n")

    rel_case = f"campaigns/{CAMPAIGN_DIR.name}/cases/{event}/{variant}"
    rel_out = f"{RESULTS_ROOT}/{event}/{variant}"
    return {
        "array_id": array_id,
        "partition": partition,
        "cpus": workers,
        "event": event,
        "variant": variant,
        "case_dir": rel_case,
        "out_dir": rel_out,
        "priority": priority,
        "dim": len(names),
        "total_rows": total_rows,
        "inc_rows": inc_rows,
        "free_n_inside": free_nin,
    }


def main() -> None:
    if CASES_DIR.exists():
        shutil.rmtree(CASES_DIR)
    CASES_DIR.mkdir(parents=True, exist_ok=True)

    batch_rows: list[dict] = []
    small_rows: list[dict] = []

    # --- BATCH 50c [0]: 080319B/wall_rs (combined CSV, omega in [0.02, 1.0]) ---
    src_dir = NS_CASES / "080319B" / "wall"
    src_cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    _set_bounds(cfg["model"], "omega", 0.02, 1.0, scale="linear")
    _add_reverse_shock_entries(cfg["model"])
    _add_080319b_offsets(cfg)
    src_pos = np.load(src_dir / "initial_positions.npy", allow_pickle=False)
    tgt_params = Parameters.from_toml(tomllib.loads(dump_model_toml(cfg)))
    pos = _seed_rs_positions(src_cfg, src_pos, tgt_params, rng_seed=2026122901)
    batch_rows.append(_write_case(
        "080319B", "wall_rs", "batch", 50, 0, 1, cfg, COMBINED_080319B, pos, 0.01,
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/080319B/wall/initial_positions.npy + combined CSV",
    ))

    # --- BATCH 50c [1]: 221009A/wall_rs (3 Spectral Index pts excluded, omega in [0.02, 1.0]) ---
    src_dir = NS_CASES / "221009A" / "wall_rs"
    cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    _set_bounds(cfg["model"], "omega", 0.02, 1.0, scale="linear")
    pos = np.load(src_dir / "initial_positions.npy", allow_pickle=False)
    batch_rows.append(_write_case(
        "221009A", "wall_rs", "batch", 50, 1, 1, cfg, OBS_221009A_EXCL3, pos, 0.01,
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/221009A/wall_rs/initial_positions.npy",
    ))

    # --- BATCH 50c [2]: 221009A/powerlaw_rs (3 Spectral Index pts excluded) ---
    src_dir = NS_CASES / "221009A" / "powerlaw_rs"
    cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    pos = np.load(src_dir / "initial_positions.npy", allow_pickle=False)
    batch_rows.append(_write_case(
        "221009A", "powerlaw_rs", "batch", 50, 2, 1, cfg, OBS_221009A_EXCL3, pos, None,
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/221009A/powerlaw_rs/initial_positions.npy",
    ))

    # --- BATCH 50c [3]: 080413B/wall_free_q_log (free n_inside, omega in [0.01, 1.0]) ---
    src_dir = NS_CASES / "080413B" / "wall_free_q_log"
    cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    _set_bounds(cfg["model"], "omega", 0.01, 1.0, scale="linear")
    pos = np.load(src_dir / "initial_positions.npy", allow_pickle=False)
    batch_rows.append(_write_case(
        "080413B", "wall_free_q_log", "batch", 50, 3, 2, cfg, src_dir / "obs.csv", pos, 0.01,
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/080413B/wall_free_q_log/initial_positions.npy",
    ))

    # --- SMALL 25c [0]: 080319B/powerlaw_rs (combined CSV, warm-seeded from powerlaw_mb) ---
    src_dir = PLMB_CASES / "080319B" / "powerlaw_mb"
    src_cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
    _add_reverse_shock_entries(cfg["model"])
    _add_080319b_offsets(cfg)
    ckpt_path = PLMB_RESULTS / "080319B" / "powerlaw_mb" / "pt_resume_state.npz"
    with np.load(ckpt_path, allow_pickle=False) as z:
        src_pos = np.asarray(z["last_pos"], dtype=float)
    tgt_params = Parameters.from_toml(tomllib.loads(dump_model_toml(cfg)))
    pos = _seed_rs_positions(src_cfg, src_pos, tgt_params, rng_seed=2026122902, clip_k=(-1.5, 2.5))
    small_rows.append(_write_case(
        "080319B", "powerlaw_rs", "small", 25, 0, 1, cfg, COMBINED_080319B, pos, None,
        "results/sycamore_powerlaw_mb_vegas208/080319B/powerlaw_mb/pt_resume_state.npz (k clipped [-1.5, 2.5]) + combined CSV",
    ))

    # --- SMALL 25c [1..4]: 4 free-q log jobs with omega upper bound -> 1.0 ---
    for idx, ev in enumerate(["050525A", "080319B", "090618", "130612A"], start=1):
        src_dir = NS_CASES / ev / "wall_free_q_log"
        cfg = tomllib.loads((src_dir / "model.toml").read_text(encoding="utf-8"))
        _set_bounds(cfg["model"], "omega", 0.01, 1.0, scale="linear")
        pos = np.load(src_dir / "initial_positions.npy", allow_pickle=False)
        small_rows.append(_write_case(
            ev, "wall_free_q_log", "small", 25, idx, 2, cfg, src_dir / "obs.csv", pos, 0.01,
            f"campaigns/sycamore_wave_v2_nospread_vegas208/cases/{ev}/wall_free_q_log/initial_positions.npy",
        ))

    def write_tsv(path: Path, recs: list[dict]) -> None:
        lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\tpriority"]
        for r in recs:
            lines.append("\t".join([
                str(r["array_id"]), r["event"], r["variant"], r["case_dir"], r["out_dir"], str(r["priority"]),
            ]))
        write_text_lf(path, "\n".join(lines) + "\n")

    write_tsv(CAMPAIGN_DIR / "tasks_batch_50c.tsv", batch_rows)
    write_tsv(CAMPAIGN_DIR / "tasks_small_25c.tsv", small_rows)
    write_text_lf(CAMPAIGN_DIR / "manifest.json", json.dumps({
        "campaign": CAMPAIGN_DIR.name,
        "results_root": RESULTS_ROOT,
        "omega_upper_bound": 1.0,
        "lateral_spreading": False,
        "batch_50c": batch_rows,
        "small_25c": small_rows,
    }, indent=2) + "\n")

    print(f"Built {len(batch_rows)} batch + {len(small_rows)} small = {len(batch_rows) + len(small_rows)} cases:")
    for r in batch_rows + small_rows:
        print(f"  {r['partition']:5s}[{r['array_id']}] P{r['priority']} {r['event']:8s} {r['variant']:18s} dim={r['dim']:2d} rows={r['inc_rows']}/{r['total_rows']} free_nin={r['free_n_inside']}")


if __name__ == "__main__":
    main()
