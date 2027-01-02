#!/usr/bin/env python3
"""Build the 26-run Sycamore Wave v3 production campaign (VegasAfterglow 2.0.8).

Includes:
  - All 11 bursts: fixed wall (q=1) + powerlaw (22 runs)
  - 080319B & 221009A: reverse shock wall + reverse shock powerlaw (4 runs)
  - Trotter 2011 dust extinction + Trotter 2011 IGM + Trotter 2011 host H I
  - Verified bandpass integration, canonical generic filter policy, selective
    (x_rest >= 3.3 um^-1), 16 nodes, 0.20 dex shared IR-to-UV Fast BP
  - 1-call 4-GL X-ray quadrature
  - Deduplicated CSVs, lateral_spreading = False
  - 111228A/wall and 130612A/wall: omega in [0.01, 1.0] and vegas_rtol = 1e-8
  - All 26 tasks on partition `small`, 25 CPUs/task, up to 300 CPUs concurrent (%12)
"""

from __future__ import annotations

import csv
import hashlib
import json
from pathlib import Path
import sys
import tomllib

import numpy as np
import pandas as pd

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from jetfit.mcmc.parameters import Parameters

CAMPAIGN_DIR = Path(__file__).resolve().parent
CASES_DIR = CAMPAIGN_DIR / "cases"
RESULTS_ROOT = "results/sycamore_wave_v3_vegas208"

V2B_CASES = _REPO_ROOT / "campaigns" / "sycamore_wave_v2b_nospread_vegas208" / "cases"
M3_CASES = _REPO_ROOT / "campaigns" / "sycamore_3model_vegas208" / "cases"
PLMB_CASES = _REPO_ROOT / "campaigns" / "sycamore_powerlaw_mb_vegas208" / "cases"
GRBS_DIR = _REPO_ROOT / "jetfit" / "resources" / "grbs"

EVENTS = [
    "050525A",
    "050922C",
    "080319B",
    "080413B",
    "090618",
    "111228A",
    "130612A",
    "131030A",
    "140506A",
    "160131A",
    "221009A",
]

RS_EVENTS = ["080319B", "221009A"]
TIGHT_WALL_EVENTS = {"111228A", "130612A"}

NTEMPS = 5
NWALKERS = 100
BURN_LENGTH = 1000
RUN_LENGTH = 5000
CHECKPOINT_INTERVAL = 100
WORKERS = 25

# Standard Trotter (2011) source-frame dust prior block (identical to sycamore_3model_vegas208)
TROTTER_DUST_TEMPLATE = [
    {
        "name": "av_source_frame",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": 0.0, "upper": 10.0, "initial_guess": 0.1, "initial_sigma": 0.05},
    },
    {
        "name": "c2",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -1.0, "upper": 3.5, "initial_guess": 1.0, "initial_sigma": 0.2},
    },
    {
        "name": "c4",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": 0.0, "upper": 2.0, "initial_guess": 0.5, "initial_sigma": 0.25},
    },
    {
        "name": "delta_c2_c1",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -0.436, "upper": 0.436, "initial_guess": 0.0, "initial_sigma": 0.0872},
    },
    {
        "name": "delta_c1",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -1.4656500000000001, "upper": 1.4656500000000001, "initial_guess": 0.0, "initial_sigma": 0.29313},
    },
    {
        "name": "delta_c2_rv",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -0.77475, "upper": 0.77475, "initial_guess": 0.0, "initial_sigma": 0.15495},
    },
    {
        "name": "delta_rv",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -1.8123, "upper": 1.8123, "initial_guess": 0.0, "initial_sigma": 0.36246},
    },
    {
        "name": "delta_c2_bh",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -0.7123, "upper": 0.7123, "initial_guess": 0.0, "initial_sigma": 0.14246},
    },
    {
        "name": "delta_bh",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -2.41575, "upper": 2.41575, "initial_guess": 0.0, "initial_sigma": 0.48315},
    },
    {
        "name": "delta_x0",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -0.19195, "upper": 0.0606, "initial_guess": 0.0, "initial_sigma": 0.01212},
    },
    {
        "name": "delta_gamma",
        "scale": "linear",
        "prior": {"type": "uniform", "lower": -0.53025, "upper": 0.84745, "initial_guess": 0.0, "initial_sigma": 0.10605},
    },
]

HOST_HI_BLOCK = [
    {
        "name": "nhi_host",
        "scale": "log",
        "prior": {"type": "uniform", "lower": 17.0, "upper": 23.0, "initial_guess": 21.0, "initial_sigma": 0.5},
    }
]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _write_lf(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def _toml_val(val) -> str:
    if isinstance(val, bool):
        return "true" if val else "false"
    if isinstance(val, str):
        return json.dumps(val)
    if isinstance(val, int):
        return str(val)
    if isinstance(val, float):
        return repr(val)
    raise TypeError(f"Unsupported TOML value: {val!r}")


def _dump_model_toml(cfg: dict) -> str:
    lines = [
        f'name = {_toml_val(cfg["name"])}',
        f'source_extinction_model = {_toml_val(cfg["source_extinction_model"])}',
        f'igm_absorption_model = {_toml_val(cfg["igm_absorption_model"])}',
        f'host_hi_absorption_model = {_toml_val(cfg["host_hi_absorption_model"])}',
        f'generic_filter_policy = {_toml_val(cfg["generic_filter_policy"])}',
        "",
    ]
    for section in ("model", "extinction", "absorption", "host", "offsets", "slop"):
        entries = cfg.get(section) or []
        for entry in entries:
            lines.append(f"[[{section}]]")
            lines.append(f'name = {_toml_val(entry["name"])}')
            lines.append(f'scale = {_toml_val(entry.get("scale", "linear"))}')
            if "value" in entry:
                lines.append(f'value = {_toml_val(entry["value"])}')
            if "prior" in entry:
                lines.append("")
                lines.append(f"[{section}.prior]")
                for k, v in entry["prior"].items():
                    lines.append(f"{k} = {_toml_val(v)}")
            lines.append("")
    return "\n".join(lines).rstrip() + "\n"


def _dump_mcmc_settings(workers: int) -> str:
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


def _set_bounds(entries: list[dict], name: str, lower: float, upper: float) -> None:
    for e in entries:
        if e.get("name") == name:
            e["prior"]["lower"] = float(lower)
            e["prior"]["upper"] = float(upper)
            if "initial_guess" in e["prior"]:
                ig = float(e["prior"]["initial_guess"])
                if not (lower < ig < upper):
                    e["prior"]["initial_guess"] = 0.5 * (lower + upper)
            return
    raise ValueError(f"Parameter {name!r} not found")


def _convert_extinction_to_trotter(cfg: dict) -> None:
    old_ext = cfg.get("extinction") or []
    mw_entries = [e for e in old_ext if e.get("name") in ("ebv_milky_way", "rv_milky_way")]
    if not mw_entries:
        raise ValueError("Missing ebv_milky_way in source extinction block")
    new_ext = []
    # Put av_source_frame, c2, c4, then MW entries, then delta_*
    for item in TROTTER_DUST_TEMPLATE[:3]:
        new_ext.append(json.loads(json.dumps(item)))
    for mw in mw_entries:
        new_ext.append(json.loads(json.dumps(mw)))
    for item in TROTTER_DUST_TEMPLATE[3:]:
        new_ext.append(json.loads(json.dumps(item)))
    cfg["extinction"] = new_ext
    cfg["source_extinction_model"] = "trotter2011"
    cfg["igm_absorption_model"] = "trotter2011"
    cfg["host_hi_absorption_model"] = "trotter2011"
    cfg["generic_filter_policy"] = "canonical"
    cfg["absorption"] = json.loads(json.dumps(HOST_HI_BLOCK))


def _deduplicate_obs_csv(src_csv: Path, dst_csv: Path) -> tuple[int, int, int]:
    df = pd.read_csv(src_csv)
    real_cols = [c for c in df.columns if not str(c).startswith("Unnamed:")]
    before = len(df)
    if real_cols and before > 0:
        df = df.drop_duplicates(subset=real_cols, keep="first").reset_index(drop=True)
    after = len(df)
    dst_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(dst_csv, index=False, lineterminator="\n")
    inc = int(
        sum(
            1 for v in df["Include"]
            if str(v).strip().lower() not in ("0", "0.0", "false", "", "nan")
        )
    ) if "Include" in df.columns else after
    return before, after, inc


def _build_initial_positions(params: Parameters, seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    ndim = len(params.fitting)
    pos = np.empty((NTEMPS, NWALKERS, ndim), dtype=float)
    for j, p in enumerate(params.fitting):
        pr = p.prior
        if hasattr(pr, "lower") and hasattr(pr, "upper"):
            lo, hi = float(pr.lower), float(pr.upper)
            span = hi - lo
            ig = getattr(pr, "initial_guess", None)
            sig = getattr(pr, "initial_sigma", None)
            center = float(ig) if (ig is not None and lo < float(ig) < hi) else 0.5 * (lo + hi)
            width = float(sig) if (sig is not None and float(sig) > 0) else 0.08 * span
            width = min(width, 0.2 * span)
            eps = 1e-4 * span
            for t in range(NTEMPS):
                # Hotter temperatures get slightly wider spread inside prior
                t_width = min(width * (1.0 + 0.35 * t), 0.35 * span)
                samples = rng.normal(center, t_width, size=NWALKERS)
                pos[t, :, j] = np.clip(samples, lo + eps, hi - eps)
        elif hasattr(pr, "mu") and hasattr(pr, "sigma"):
            mu, sig = float(pr.mu), float(pr.sigma)
            for t in range(NTEMPS):
                pos[t, :, j] = rng.normal(mu, sig * (1.0 + 0.2 * t), size=NWALKERS)
        else:
            pos[:, :, j] = 0.0

    # Ensure physical microphysics constraint eps_e + eps_b < 0.95 on every initial walker
    name_to_idx = {(p.category, p.name): i for i, p in enumerate(params.fitting)}
    for ee_name, eb_name in (("eps_e", "eps_b"), ("reverse_eps_e", "reverse_eps_b")):
        if ("model", ee_name) in name_to_idx and ("model", eb_name) in name_to_idx:
            ie = name_to_idx[("model", ee_name)]
            ib = name_to_idx[("model", eb_name)]
            tot = 10.0 ** pos[:, :, ie] + 10.0 ** pos[:, :, ib]
            bad = tot >= 0.95
            if np.any(bad):
                scale_down = np.log10(0.85 / tot[bad])
                pos[:, :, ie][bad] += scale_down
                pos[:, :, ib][bad] += scale_down
    return pos


def _source_toml_and_obs(event: str, variant: str) -> tuple[Path, Path]:
    if variant == "wall":
        src_toml = V2B_CASES / event / "wall" / "model.toml"
        if event == "221009A":
            src_obs = V2B_CASES / "221009A" / "wall" / "obs.csv"
        elif event == "080319B":
            src_obs = GRBS_DIR / "080319B" / "080319B.csv"
        else:
            src_obs = GRBS_DIR / event / f"{event}.csv"
        return src_toml, src_obs

    if variant == "powerlaw":
        plmb = PLMB_CASES / event / "powerlaw_mb" / "model.toml"
        src_toml = plmb if plmb.exists() else (M3_CASES / event / "powerlaw" / "model.toml")
        if event == "221009A":
            src_obs = V2B_CASES / "221009A" / "wall" / "obs.csv"
        elif event == "080319B":
            src_obs = GRBS_DIR / "080319B" / "080319B.csv"
        else:
            src_obs = GRBS_DIR / event / f"{event}.csv"
        return src_toml, src_obs

    if variant in ("wall_rs", "powerlaw_rs"):
        src_toml = V2B_CASES / event / variant / "model.toml"
        src_obs = V2B_CASES / event / variant / "obs.csv"
        return src_toml, src_obs

    raise ValueError(f"Unknown variant: {variant}")


def build_campaign() -> None:
    specs: list[tuple[int, int, str, str]] = []
    idx = 0
    # Priority 1: all 11 fixed walls
    for ev in EVENTS:
        specs.append((idx, 1, ev, "wall"))
        idx += 1
    # Priority 2: all 11 powerlaws
    for ev in EVENTS:
        specs.append((idx, 2, ev, "powerlaw"))
        idx += 1
    # Priority 3: 4 reverse-shock runs (080319B & 221009A)
    for ev in RS_EVENTS:
        specs.append((idx, 3, ev, "wall_rs"))
        idx += 1
        specs.append((idx, 3, ev, "powerlaw_rs"))
        idx += 1

    tsv_rows = []
    manifest_cases = []

    for array_id, prio, event, variant in specs:
        src_toml, src_obs = _source_toml_and_obs(event, variant)
        cfg = tomllib.loads(src_toml.read_text(encoding="utf-8"))

        # Enforce lateral_spreading = False everywhere
        _set_model_entry(cfg["model"], {"name": "lateral_spreading", "scale": "linear", "value": False})

        # Enforce Trotter 2011 for dust, IGM, and host H I + canonical generic filter policy
        _convert_extinction_to_trotter(cfg)

        # Restore standard zero-mean UVOT/optical Gaussian offset priors on 160131A
        # (uvm2/uvw1 had uniform [-1, 1] Ly-alpha hack in OG JetFit, and other offsets
        # inherited non-zero mu from an earlier v2b seed).
        if event == "160131A":
            for entry in cfg.get("offsets") or []:
                nm = entry.get("name")
                if nm == "uvm2_offset":
                    entry["prior"] = {"type": "gaussian", "mu": 0.0, "sigma": 0.03}
                elif nm == "uvw1_offset":
                    entry["prior"] = {"type": "gaussian", "mu": 0.0, "sigma": 0.04}
                elif isinstance(entry.get("prior"), dict) and entry["prior"].get("type") == "gaussian":
                    entry["prior"]["mu"] = 0.0

        # Powerlaw k bounds consistent [-10, 3]
        if variant in ("powerlaw", "powerlaw_rs"):
            _set_bounds(cfg["model"], "k", -10.0, 3.0)

        # Wall omega bounds & rtol rules
        is_wall = variant in ("wall", "wall_rs")
        if is_wall:
            _set_model_entry(cfg["model"], {"name": "q", "scale": "linear", "value": 1.0})
            if event in TIGHT_WALL_EVENTS and variant == "wall":
                _set_bounds(cfg["model"], "omega", 0.01, 1.0)
                _set_model_entry(cfg["model"], {"name": "vegas_rtol", "scale": "linear", "value": 1e-8})
            else:
                _set_bounds(cfg["model"], "omega", 0.02, 1.0)
                # Remove any stray vegas_rtol so default 1e-6 + >50% burn-in NaN gate applies
                cfg["model"] = [e for e in cfg["model"] if e.get("name") != "vegas_rtol"]
        else:
            cfg["model"] = [e for e in cfg["model"] if e.get("name") != "vegas_rtol"]

        case_dir = CASES_DIR / event / variant
        case_dir.mkdir(parents=True, exist_ok=True)

        # Deduplicate and write obs.csv
        before_n, after_n, inc_n = _deduplicate_obs_csv(src_obs, case_dir / "obs.csv")

        # Write model.toml and validate via Parameters.from_toml
        model_text = _dump_model_toml(cfg)
        _write_lf(case_dir / "model.toml", model_text)
        params = Parameters.from_toml(tomllib.loads(model_text))

        # Write mcmc_settings.toml
        _write_lf(case_dir / "mcmc_settings.toml", _dump_mcmc_settings(WORKERS))

        # Build fresh initial_positions.npy
        init_pos = _build_initial_positions(params, seed=20270101 + array_id)
        np.save(case_dir / "initial_positions.npy", init_pos)

        anchor_sec = 0.01 if is_wall else None
        fitting_meta = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in params.fitting
        ]
        case_json = {
            "event": event,
            "variant": variant,
            "array_id": array_id,
            "priority": prio,
            "model_name": cfg["name"],
            "source_extinction_model": "trotter2011",
            "igm_absorption_model": "trotter2011",
            "host_hi_absorption_model": "trotter2011",
            "bandpass_integration": "verified",
            "bandpass_nodes": 16,
            "bandpass_selective": True,
            "generic_filter_policy": "canonical",
            "lateral_spreading": False,
            "vegas_rtol": 1e-8 if (event in TIGHT_WALL_EVENTS and variant == "wall") else 1e-6,
            "anchor_seconds": anchor_sec,
            "obs_rows_before_dedup": before_n,
            "obs_rows": after_n,
            "obs_included_rows": inc_n,
            "fitting_parameters": fitting_meta,
            "sha256": {
                "model.toml": _sha256(case_dir / "model.toml"),
                "mcmc_settings.toml": _sha256(case_dir / "mcmc_settings.toml"),
                "obs.csv": _sha256(case_dir / "obs.csv"),
                "initial_positions.npy": _sha256(case_dir / "initial_positions.npy"),
            },
        }
        _write_lf(case_dir / "case.json", json.dumps(case_json, indent=2) + "\n")

        rel_case = f"campaigns/{CAMPAIGN_DIR.name}/cases/{event}/{variant}"
        rel_out = f"{RESULTS_ROOT}/{event}/{variant}"
        tsv_rows.append({
            "array_id": str(array_id),
            "priority": str(prio),
            "event": event,
            "variant": variant,
            "case_dir": rel_case,
            "out_dir": rel_out,
        })
        manifest_cases.append({
            "array_id": array_id,
            "event": event,
            "variant": variant,
            "ndim": len(params.fitting),
            "obs_included": inc_n,
            "dups_stripped": before_n - after_n,
            "vegas_rtol": case_json["vegas_rtol"],
        })
        print(
            f"[{array_id:2d}] {event:8s} {variant:12s} dim={len(params.fitting):2d} "
            f"inc={inc_n:4d} (dups_stripped={before_n - after_n:2d}) "
            f"rtol={case_json['vegas_rtol']:.0e}"
        )

    # Write tasks_small_25c.tsv
    tsv_path = CAMPAIGN_DIR / "tasks_small_25c.tsv"
    with tsv_path.open("w", encoding="utf-8", newline="\n") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["array_id", "priority", "event", "variant", "case_dir", "out_dir"],
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(tsv_rows)

    # Write jobs.toml for `cluster`
    jobs_toml = f"""[project]
name = "wv3"
cwd = "../.."
venv = "../../.venv_sycamore_vegas208"
requirements = "../sycamore_3model_vegas208/requirements_sycamore_vegas208.txt"
check = "import VegasAfterglow; assert VegasAfterglow.__version__ == '2.0.8'"
code = ["jetfit", "campaigns/sycamore_3model_vegas208", "campaigns/{CAMPAIGN_DIR.name}"]

[job.small_25c]
cpus = 25
mem = "80G"
time = "5-00:00:00"
partition = "small"
array = "0-25%12"
tasks_tsv = "tasks_small_25c.tsv"
run = "python -u campaigns/sycamore_3model_vegas208/run_task_from_tsv.py campaigns/{CAMPAIGN_DIR.name}/tasks_small_25c.tsv --workers {{cpus}}"
about = "Wave v3 production: 11 wall + 11 powerlaw + 4 RS (Trotter dust/IGM/HI, Fast BP 0.20 dex selective canonical, 4-GL X-ray, 25c small, up to 300 cores)"
"""
    _write_lf(CAMPAIGN_DIR / "jobs.toml", jobs_toml)

    # Write manifest.json
    manifest = {
        "campaign": CAMPAIGN_DIR.name,
        "total_tasks": len(manifest_cases),
        "partition": "small",
        "cpus_per_task": WORKERS,
        "max_concurrent_tasks": 12,
        "max_concurrent_cpus": 300,
        "settings": {
            "source_extinction_model": "trotter2011",
            "igm_absorption_model": "trotter2011",
            "host_hi_absorption_model": "trotter2011",
            "bandpass_integration": "verified",
            "bandpass_nodes": 16,
            "bandpass_selective": True,
            "generic_filter_policy": "canonical",
            "lateral_spreading": False,
        },
        "cases": manifest_cases,
    }
    _write_lf(CAMPAIGN_DIR / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    print(f"\nBuilt {len(manifest_cases)} cases in {CAMPAIGN_DIR}")


if __name__ == "__main__":
    build_campaign()
