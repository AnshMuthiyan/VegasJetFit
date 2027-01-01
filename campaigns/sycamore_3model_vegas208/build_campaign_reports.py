#!/usr/bin/env python3
"""Build publication-style LaTeX/PDF reports for Sycamore VegasAfterglow 2.0.8 campaigns.

Layout matches build_sycamore_pdf_reports.py:
  1. Campaign set-up, prior bounds, run index (plus pending status table if incomplete)
  2. Overall trends & cross-model comparison plots + correlation heatmaps
  3. Per-burst sections (diagnostics, ALL plots incl. frequencies.pdf, fitted/fixed tables)
  4. Paginated 2x2 cross-event correlation plots (dual cm/pc & days/s axes)

Output PDFs are written to results/reports/<campaign_name>_report.pdf.
Explicitly excludes sycamore_050525A_conv_vegas208.
"""

from __future__ import annotations

import argparse
import csv
from datetime import UTC, datetime
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.analyze_sycamore_campaign import (
    PC_CM,
    SEC_PER_DAY,
    add_radius_dual_axis,
    add_time_dual_axis,
    compute_pair_stats,
)
from campaigns.sycamore_3model_vegas208.build_sycamore_pdf_reports import (
    PARAMETER_META as _BASE_PARAMETER_META,
    compact_table,
    fmt_num,
    sort_corr_pages,
    tex,
    tex_path,
)


PARAMETER_META = dict(_BASE_PARAMETER_META)
PARAMETER_META.update({
    "jet_duration": (r"$\log_{10} t_j$", "Jet engine duration [s]"),
    "reverse_eps_e": (r"$\log_{10} \epsilon_{e,\rm RS}$", "Reverse-shock electron energy fraction"),
    "reverse_eps_b": (r"$\log_{10} \epsilon_{B,\rm RS}$", "Reverse-shock magnetic energy fraction"),
    "reverse_p": (r"$p_{\rm RS}$", "Reverse-shock electron power-law index"),
    "reverse_shock": (r"Reverse shock", "Reverse shock enabled"),
})

QTY_SPECS: dict[str, dict] = {
    "R_bubble": {
        "label_cm": r"$R_{\rm bubble}$ [cm]",
        "label_pc": r"$R_{\rm bubble}$ [pc]",
        "short": r"$R_{\rm bubble}$",
        "kind": "radius",
        "stat_scale": "log10",
    },
    "R_eq": {
        "label_cm": r"$R_{\rm eq} = R_{\rm bubble}/q$ [cm]",
        "label_pc": r"$R_{\rm eq}$ [pc]",
        "short": r"$R_{\rm eq}$",
        "kind": "radius",
        "stat_scale": "log10",
    },
    "R_lc_min": {
        "label_cm": r"$R_{\rm lc,min}$ [cm]",
        "label_pc": r"$R_{\rm lc,min}$ [pc]",
        "short": r"$R_{\rm lc,min}$",
        "kind": "radius",
        "stat_scale": "log10",
    },
    "R_lc_max": {
        "label_cm": r"$R_{\rm lc,max}$ [cm]",
        "label_pc": r"$R_{\rm lc,max}$ [pc]",
        "short": r"$R_{\rm lc,max}$",
        "kind": "radius",
        "stat_scale": "log10",
    },
    "t_obs_min": {
        "label_day": r"$t_{\rm obs,min}$ [days]",
        "label_sec": r"$t_{\rm obs,min}$ [s]",
        "short": r"$t_{\rm obs,min}$",
        "kind": "time",
        "stat_scale": "log10",
    },
    "t_obs_max": {
        "label_day": r"$t_{\rm obs,max}$ [days]",
        "label_sec": r"$t_{\rm obs,max}$ [s]",
        "short": r"$t_{\rm obs,max}$",
        "kind": "time",
        "stat_scale": "log10",
    },
    "jet_duration": {
        "label_day": r"$t_j$ [days]",
        "label_sec": r"$t_j$ [s]",
        "short": r"$t_j$",
        "kind": "time",
        "stat_scale": "log10",
    },
    "q": {
        "label": r"$q = R_{\rm polar}/R_{\rm eq}$",
        "short": r"$q$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "q_log": {
        "label": r"$\log_{10}(q)$",
        "short": r"$\log q$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "n_bubble": {
        "label": r"$\log_{10}(n_{\rm bubble}/{\rm cm}^{-3})$",
        "short": r"$\log n_{\rm bubble}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "omega": {
        "label": r"$\omega$ (wall width param)",
        "short": r"$\omega$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "k_eff": {
        "label": r"$k_{\rm eff}$ (over light curve)",
        "short": r"$k_{\rm eff}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "n017": {
        "label": r"$\log_{10}(n_{0,17}/{\rm cm}^{-3})$",
        "short": r"$\log n_{0,17}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "k": {
        "label": r"$k$ (power-law index)",
        "short": r"$k$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "reverse_eps_e": {
        "label": r"$\log_{10}(\epsilon_{e,\rm RS})$",
        "short": r"$\log \epsilon_{e,\rm RS}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "reverse_eps_b": {
        "label": r"$\log_{10}(\epsilon_{B,\rm RS})$",
        "short": r"$\log \epsilon_{B,\rm RS}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "reverse_p": {
        "label": r"$p_{\rm RS}$",
        "short": r"$p_{\rm RS}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "E_j_core_52": {
        "label": r"$\log_{10}(E_{j,{\rm core},52})$",
        "short": r"$\log E_{j,52}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "Gamma_0_core_avg": {
        "label": r"$\log_{10}(\Gamma_{0,{\rm core}})$",
        "short": r"$\log \Gamma_0$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "eps_e": {
        "label": r"$\log_{10}(\epsilon_e)$",
        "short": r"$\log \epsilon_e$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "eps_b": {
        "label": r"$\log_{10}(\epsilon_B)$",
        "short": r"$\log \epsilon_B$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "p": {
        "label": r"$p$",
        "short": r"$p$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "theta_c": {
        "label": r"$\log_{10}(\theta_c/{\rm rad})$",
        "short": r"$\log \theta_c$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "theta_v": {
        "label": r"$\log_{10}(\theta_v/{\rm rad})$",
        "short": r"$\log \theta_v$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "s": {
        "label": r"$s$",
        "short": r"$s$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "ebv_source_frame": {
        "label": r"$E(B-V)_{\rm host}$",
        "short": r"$E(B-V)_{\rm host}$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "z": {
        "label": r"Redshift $z$",
        "short": r"$z$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
    "nmap_per_pt": {
        "label": r"$\mathrm{nmap} / N_{\rm pts}$",
        "short": r"$\mathrm{nmap}/N$",
        "kind": "scalar",
        "stat_scale": "linear",
    },
}

VARIANT_TITLES = {
    "powerlaw": "Power-Law CSM (baseline, CCM89)",
    "wall": "Spherical Wall (q = 1 baseline, CCM89)",
    "wall_free_q": "Spheroidal Wall (linear free q, CCM89)",
    "wall_free_q_log": "Spheroidal Wall (log10 q in [-1, 1], s = 4)",
    "powerlaw_mb": "Power-Law CSM (Meeting Book bounds, s = 4)",
    "wall_hires": "Spherical Wall Hi-Res (q = 1, s = 4)",
    "powerlaw_rs": "Power-Law CSM + Reverse Shock (s = 4)",
    "wall_rs": "Spherical Wall + Reverse Shock (q = 1, s = 4)",
    "wall_rs_hires": "Spherical Wall Hi-Res + Reverse Shock (q = 1, s = 4)",
}

VARIANT_COLORS = {
    "powerlaw": "#6c7a89",
    "wall": "#7a9e9f",
    "wall_free_q": "#d48a5b",
    "wall_free_q_log": "#c4512d",
    "powerlaw_mb": "#2d5f8b",
    "wall_hires": "#137d83",
    "powerlaw_rs": "#3d4c7a",
    "wall_rs": "#0f7a5f",
    "wall_rs_hires": "#8e3b46",
}

OTHER_Y_CANDIDATES = [
    "E_j_core_52",
    "Gamma_0_core_avg",
    "eps_e",
    "eps_b",
    "p",
    "theta_c",
    "theta_v",
    "s",
    "ebv_source_frame",
    "R_lc_min",
    "R_lc_max",
    "t_obs_min",
    "t_obs_max",
    "z",
    "nmap_per_pt",
]

CAMPAIGN_SPECS: dict[str, dict] = {
    "sycamore_powerlaw_mb_vegas208": {
        "title": "Sycamore Campaign Report: Power-Law CSM (Expanded Meeting Book Bounds)",
        "short_label": "powerlaw_mb",
        "purpose": (
            "VegasAfterglow 2.0.8 power-law circumstellar medium fits across 8 GRBs using "
            "Meeting Book prior bounds (including expanded n017 upper bounds up to log10 = 15 "
            "for 080319B and 130612A, with s = 4 fixed and CCM89 host dust)."
        ),
        "variants": ["powerlaw_mb"],
        "x_params": {
            "powerlaw_mb": ["n017", "k"],
        },
        "rs_points_changed": False,
        "results_subpath": "sycamore_powerlaw_mb_vegas208",
        "alt_results_subpaths": [],
        "baseline_label": "Baseline powerlaw",
    },
    "sycamore_wall_hires_vegas208": {
        "title": "Sycamore Campaign Report: Spherical Wall Hi-Res (q = 1, s = 4)",
        "short_label": "wall_hires",
        "purpose": (
            "High-resolution polar angular grid (boosted N_theta) spherical wall fits (q = 1, s = 4 fixed, "
            "CCM89 host dust) across the 8 GRBs identified by the VegasAfterglow resolution ladder."
        ),
        "variants": ["wall_hires"],
        "x_params": {
            "wall_hires": ["R_bubble", "n_bubble", "omega", "k_eff"],
        },
        "rs_points_changed": False,
        "results_subpath": "sycamore_wall_hires_vegas208",
        "alt_results_subpaths": [],
        "baseline_label": "Baseline wall (q = 1)",
    },
    "sycamore_reverse_shock_vegas208": {
        "title": "Sycamore Campaign Report: Reverse Shock (Power-Law & Wall, s = 4)",
        "short_label": "reverse_shock",
        "purpose": (
            "VegasAfterglow 2.0.8 forward + reverse shock fits across 8 GRBs with previously excluded "
            "early-time data points turned back on (Include = 1). Reverse-shock microphysics priors match "
            "the forward shock, with log10(jet_duration / s) in [-1, 3] and s = 4 fixed."
        ),
        "variants": ["powerlaw_rs", "wall_rs"],
        "x_params": {
            "powerlaw_rs": ["n017", "k", "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p"],
            "wall_rs": ["R_bubble", "n_bubble", "omega", "k_eff", "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p"],
        },
        "rs_points_changed": True,
        "results_subpath": "sycamore_reverse_shock_vegas208",
        "alt_results_subpaths": [],
        "baseline_label": "Forward-only baseline",
    },
    "sycamore_free_q_log_vegas208": {
        "title": "Sycamore Campaign Report: Spheroidal Wall (Log-Space Free q, s = 4)",
        "short_label": "wall_free_q_log",
        "purpose": (
            "Anisotropic spheroidal wind-bubble wall fits with q = R_polar/R_eq sampled in log space "
            "(log10(q) in [-1, 1], i.e. q in [0.1, 10]), s = 4 fixed, and CCM89 host dust across 10 GRBs."
        ),
        "variants": ["wall_free_q_log"],
        "x_params": {
            "wall_free_q_log": ["R_bubble", "q", "R_eq", "n_bubble", "omega", "k_eff"],
        },
        "rs_points_changed": False,
        "results_subpath": "sycamore_3model_vegas208",
        "alt_results_subpaths": ["sycamore_free_q_log_vegas208"],
        "baseline_label": "Baseline wall / linear free-q",
    },
    "sycamore_wall_rs_hires_vegas208": {
        "title": "Sycamore Campaign Report: Spherical Wall Hi-Res + Reverse Shock",
        "short_label": "wall_rs_hires",
        "purpose": (
            "High-resolution angular grid spherical wall + reverse shock fits (q = 1, s = 4 fixed, "
            "early-time data enabled, 140506A at theta-only (0.15, 1.333, 15)) across 4 GRBs."
        ),
        "variants": ["wall_rs_hires"],
        "x_params": {
            "wall_rs_hires": ["R_bubble", "n_bubble", "omega", "k_eff", "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p"],
        },
        "rs_points_changed": True,
        "results_subpath": "sycamore_wall_rs_hires_vegas208",
        "alt_results_subpaths": [],
        "baseline_label": "Baseline wall_rs / wall_hires",
    },
}

DEFAULT_CAMPAIGNS = [
    "sycamore_powerlaw_mb_vegas208",
    "sycamore_wall_hires_vegas208",
    "sycamore_reverse_shock_vegas208",
    "sycamore_free_q_log_vegas208",
    "sycamore_wall_rs_hires_vegas208",
]


def rel_posix(target: Path, base: Path) -> str:
    return os.path.relpath(target, base).replace("\\", "/")


def param_display(name: str, scale: str = "") -> tuple[str, str]:
    if name == "q_log":
        return r"$\log_{10} q$", r"Log10 wall axis ratio $R_{\rm polar}/R_{\rm eq}$"
    if name in PARAMETER_META:
        sym, desc = PARAMETER_META[name]
        if name == "q" and "LOG" in scale.upper():
            sym = r"$\log_{10} q$"
        return sym, desc
    if name.endswith("_offset"):
        band = name[: -len("_offset")]
        return tex(name), f"Calibration offset for {tex(band)} [mag]"
    if name.endswith("_host"):
        band = name[: -len("_host")]
        return tex(name), f"Host-galaxy flux contribution in {tex(band)} [mJy]"
    if name.startswith("slop"):
        return tex(name), "Additional fractional scatter parameter"
    return tex(name), tex(name.replace("_", " "))


def extract_priors_and_fixed(model_cfg: dict) -> tuple[list[tuple[str, str, str]], list[tuple[str, str, str]]]:
    fitted, fixed = [], []
    for section in ("model", "extinction", "absorption", "host", "offsets", "slop"):
        for entry in model_cfg.get(section, []):
            if not isinstance(entry, dict) or "name" not in entry:
                continue
            name = str(entry["name"])
            scale = str(entry.get("scale", "linear"))
            prior = entry.get("prior")
            if isinstance(prior, dict):
                ptype = prior.get("type")
                if ptype == "uniform":
                    bounds = f"{float(prior['lower']):g} to {float(prior['upper']):g}"
                elif ptype == "gaussian":
                    bounds = f"Gaussian: $\\mu={float(prior['mu']):g},\\ \\sigma={float(prior['sigma']):g}$"
                else:
                    bounds = tex(ptype or "prior")
                fitted.append((name, scale, bounds))
            elif "value" in entry:
                val = entry["value"]
                if isinstance(val, bool):
                    val_str = "True" if val else "False"
                elif isinstance(val, (int, float)):
                    val_str = fmt_num(float(val), 4)
                else:
                    val_str = tex(val)
                fixed.append((name, scale, val_str))
    return fitted, fixed


def resolve_qty_spec(qty_name: str, q_is_log: bool = False) -> dict:
    if qty_name == "q" and q_is_log:
        return QTY_SPECS["q_log"]
    return QTY_SPECS[qty_name]


def configure_axis_generic(ax, qty_name: str, axis: str = "x", labelsize: float = 8.5, q_is_log: bool = False):
    spec = resolve_qty_spec(qty_name, q_is_log=q_is_log)
    kind = spec["kind"]
    if kind == "radius":
        if axis == "x":
            ax.set_xscale("log")
            ax.set_xlabel(spec["label_cm"], fontsize=labelsize)
            add_radius_dual_axis(ax, "x", spec["label_pc"], labelsize=labelsize - 0.5)
        else:
            ax.set_yscale("log")
            ax.set_ylabel(spec["label_cm"], fontsize=labelsize)
            add_radius_dual_axis(ax, "y", spec["label_pc"], labelsize=labelsize - 0.5)
    elif kind == "time":
        if axis == "x":
            ax.set_xscale("log")
            ax.set_xlabel(spec["label_day"], fontsize=labelsize)
            add_time_dual_axis(ax, "x", spec["label_sec"], labelsize=labelsize - 0.5)
        else:
            ax.set_yscale("log")
            ax.set_ylabel(spec["label_day"], fontsize=labelsize)
            add_time_dual_axis(ax, "y", spec["label_sec"], labelsize=labelsize - 0.5)
    else:
        if axis == "x":
            ax.set_xlabel(spec["label"], fontsize=labelsize)
        else:
            ax.set_ylabel(spec["label"], fontsize=labelsize)
    ax.tick_params(axis=axis, labelsize=max(7.0, labelsize - 1.0))


def _qty_arrays_generic(records: list[dict], qty_name: str, q_is_log: bool = False):
    spec = resolve_qty_spec(qty_name, q_is_log=q_is_log)
    vals, lo_err, hi_err, stat_vals, sel_vals = [], [], [], [], []
    for rec in records:
        q = rec["qty"].get(qty_name)
        if q is None or not np.isfinite(q["val"]):
            vals.append(np.nan)
            lo_err.append(np.nan)
            hi_err.append(np.nan)
            stat_vals.append(np.nan)
            sel_vals.append(np.nan)
            continue
        v = float(q["val"])
        lo = q.get("lo")
        hi = q.get("hi")
        sel = float(q.get("selected", v))
        if spec["stat_scale"] == "log10":
            sv = math.log10(v) if v > 0 else np.nan
        else:
            sv = v
        vals.append(v)
        lo_err.append(max(0.0, v - float(lo)) if lo is not None and np.isfinite(lo) else 0.0)
        hi_err.append(max(0.0, float(hi) - v) if hi is not None and np.isfinite(hi) else 0.0)
        stat_vals.append(sv)
        sel_vals.append(sel)
    return (
        np.asarray(vals, dtype=float),
        np.asarray(lo_err, dtype=float),
        np.asarray(hi_err, dtype=float),
        np.asarray(stat_vals, dtype=float),
        np.asarray(sel_vals, dtype=float),
    )


def _read_checkpoint_status(run_dir: Path) -> str:
    ckpt = run_dir / "pt_resume_state.npz"
    if not ckpt.exists():
        return "not started / no local checkpoint"
    try:
        z = np.load(ckpt, allow_pickle=False)
        ph = str(np.asarray(z["phase"]).item()) if "phase" in z else "production"
        if ph == "burn":
            b = int(z["burn_completed_iterations"]) if "burn_completed_iterations" in z else 0
            bt = int(z["burn_target_iterations"]) if "burn_target_iterations" in z else 1000
            return f"burn-in {b}/{bt}"
        it = int(z["completed_iterations"]) if "completed_iterations" in z else 0
        tgt = int(z["target_iterations"]) if "target_iterations" in z else 5000
        return f"production {it}/{tgt}"
    except Exception:
        return "incomplete checkpoint"


def load_campaign_tasks(repo_root: Path, campaign_name: str, spec: dict) -> tuple[list[dict], list[dict]]:
    """Return (completed_records, pending_tasks) from campaigns/<campaign_name>/tasks.tsv."""
    tasks_path = repo_root / "campaigns" / campaign_name / "tasks.tsv"
    if not tasks_path.exists():
        return [], []
    completed: list[dict] = []
    pending: list[dict] = []
    with tasks_path.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            event = row["event"].strip()
            variant = row["variant"].strip()
            case_dir = repo_root / row["case_dir"].strip()

            candidates: list[Path] = []
            if row.get("out_dir") and row["out_dir"].strip():
                candidates.append(repo_root / row["out_dir"].strip())
            candidates.append(repo_root / "results" / spec["results_subpath"] / event / variant)
            for alt in spec.get("alt_results_subpaths", []):
                candidates.append(repo_root / "results" / alt / event / variant)

            # Deduplicate while preserving order
            seen: set[Path] = set()
            unique_cands: list[Path] = []
            for c in candidates:
                rc = c.resolve()
                if rc not in seen:
                    seen.add(rc)
                    unique_cands.append(c)

            run_dir = unique_cands[0]
            rec = None
            for cand in unique_cands:
                rec = load_generic_record(repo_root, cand, event, variant, case_dir)
                if rec is not None:
                    run_dir = cand
                    break
                if cand.exists():
                    run_dir = cand

            if rec is not None:
                completed.append(rec)
            else:
                pending.append({
                    "event": event,
                    "variant": variant,
                    "case_dir": case_dir,
                    "run_dir": run_dir,
                    "status": _read_checkpoint_status(run_dir),
                })
    return completed, pending


def load_generic_record(
    repo_root: Path,
    run_dir: Path,
    event: str,
    variant: str,
    case_dir: Path | None = None,
) -> dict | None:
    """Load completed run summary, diagnostics, posterior parameters, and case metadata."""
    comp_path = run_dir / "completed.json"
    diag_path = run_dir / "plots" / "fit_diagnostics.json"
    post_path = run_dir / "plots" / "posterior_parameters.csv"
    if not (comp_path.exists() and diag_path.exists() and post_path.exists()):
        return None

    comp = json.loads(comp_path.read_text(encoding="utf-8"))
    diag = json.loads(diag_path.read_text(encoding="utf-8"))

    # Resolve case_dir if omitted (used for baselines)
    if case_dir is None:
        fallback_map = {
            "powerlaw": repo_root / "campaigns" / "sycamore_3model_vegas208" / "cases" / event / "powerlaw",
            "wall": repo_root / "campaigns" / "sycamore_3model_vegas208" / "cases" / event / "wall",
            "wall_free_q": repo_root / "campaigns" / "sycamore_free_q_vegas208" / "cases" / event / "wall_free_q",
            "powerlaw_mb": repo_root / "campaigns" / "sycamore_powerlaw_mb_vegas208" / "cases" / event / "powerlaw_mb",
            "wall_hires": repo_root / "campaigns" / "sycamore_wall_hires_vegas208" / "cases" / event / "wall_hires",
            "powerlaw_rs": repo_root / "campaigns" / "sycamore_reverse_shock_vegas208" / "cases" / event / "powerlaw_rs",
            "wall_rs": repo_root / "campaigns" / "sycamore_reverse_shock_vegas208" / "cases" / event / "wall_rs",
        }
        case_dir = fallback_map.get(variant)

    z_val = float("nan")
    grid = {}
    if case_dir is not None and (case_dir / "model.toml").exists():
        cfg = tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8"))
        for entry in cfg.get("model", []):
            if not isinstance(entry, dict):
                continue
            nm = entry.get("name")
            if nm == "z" and "value" in entry:
                z_val = float(entry["value"])
            elif nm in ("vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t") and "value" in entry:
                grid[nm] = float(entry["value"])

    post: dict[str, dict] = {}
    with post_path.open("r", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            post[row["name"]] = {
                "category": row["category"],
                "scale": row["scale"],
                "q16": float(row["q16"]),
                "median": float(row["median"]),
                "q84": float(row["q84"]),
                "mean": float(row["mean"]),
                "std": float(row["std"]),
                "selected": float(row["selected_sample"]),
            }

    qty: dict[str, dict] = {}
    for name in (
        "E_j_core_52", "Gamma_0_core_avg", "eps_e", "eps_b", "p", "theta_c", "theta_v", "s",
        "n_bubble", "omega", "n017", "k", "q", "ebv_source_frame",
        "reverse_eps_e", "reverse_eps_b", "reverse_p",
    ):
        if name not in post:
            continue
        p = post[name]
        qty[name] = {
            "val": p["median"],
            "lo": p["q16"],
            "hi": p["q84"],
            "std": p["std"],
            "selected": p["selected"],
        }

    q_is_log = False
    if "q" in post:
        q_is_log = "LOG" in post["q"]["scale"].upper()

    if "R_bubble" in post:
        rb = post["R_bubble"]
        qty["R_bubble"] = {
            "val": 10.0 ** rb["median"],
            "lo": 10.0 ** rb["q16"],
            "hi": 10.0 ** rb["q84"],
            "std_log10": rb["std"],
            "selected": 10.0 ** rb["selected"],
        }

    if "R_bubble" in post and "q" in post:
        qp = post["q"]
        if q_is_log:
            q_med = 10.0 ** qp["median"]
            q_sel = 10.0 ** qp["selected"]
            q_lo = 10.0 ** qp["q16"]
            q_hi = 10.0 ** qp["q84"]
        else:
            q_med = max(1e-6, qp["median"])
            q_sel = max(1e-6, qp["selected"])
            q_lo = max(1e-6, qp["q16"])
            q_hi = max(1e-6, qp["q84"])
        r_med = (10.0 ** post["R_bubble"]["median"]) / q_med
        r_sel = (10.0 ** post["R_bubble"]["selected"]) / q_sel
        r_lo = (10.0 ** post["R_bubble"]["q16"]) / q_hi
        r_hi = (10.0 ** post["R_bubble"]["q84"]) / q_lo
        qty["R_eq"] = {"val": r_med, "lo": r_lo, "hi": r_hi, "selected": r_sel}

    if "jet_duration" in post:
        jd = post["jet_duration"]
        if "LOG" in jd["scale"].upper():
            sec_med = 10.0 ** jd["median"]
            sec_lo = 10.0 ** jd["q16"]
            sec_hi = 10.0 ** jd["q84"]
            sec_sel = 10.0 ** jd["selected"]
        else:
            sec_med = max(1e-6, jd["median"])
            sec_lo = max(1e-6, jd["q16"])
            sec_hi = max(1e-6, jd["q84"])
            sec_sel = max(1e-6, jd["selected"])
        qty["jet_duration"] = {
            "val": sec_med / SEC_PER_DAY,
            "lo": sec_lo / SEC_PER_DAY,
            "hi": sec_hi / SEC_PER_DAY,
            "selected": sec_sel / SEC_PER_DAY,
            "selected_sec": sec_sel,
            "median_sec": sec_med,
        }

    ek = diag.get("effective_k_over_light_curve", {}) or {}
    ek_sel = ek.get("selected") or {}
    ek_walk = ek.get("walkers") or {}
    if variant.startswith("powerlaw") and "k" in post:
        qty["k_eff"] = {
            "val": post["k"]["median"],
            "lo": post["k"]["q16"],
            "hi": post["k"]["q84"],
            "std": post["k"]["std"],
            "selected": post["k"]["selected"],
        }
    elif ek_sel:
        w_q = ek_walk.get("k_eff_loglog_fit_q16_50_84")
        qty["k_eff"] = {
            "val": float(ek_sel["k_eff_loglog_fit"]),
            "lo": float(w_q[0]) if w_q else float(ek_sel["k_eff_loglog_fit"]),
            "hi": float(w_q[2]) if w_q else float(ek_sel["k_eff_loglog_fit"]),
            "std": float(ek_walk.get("k_eff_loglog_fit_std") or 0.0),
            "selected": float(ek_sel["k_eff_loglog_fit"]),
            "endpoint": float(ek_sel["k_eff_endpoint"]),
            "walker_med": float(w_q[1]) if w_q else None,
        }
    elif ek_walk.get("k_eff_loglog_fit_q16_50_84"):
        w_q = ek_walk["k_eff_loglog_fit_q16_50_84"]
        qty["k_eff"] = {
            "val": float(w_q[1]),
            "lo": float(w_q[0]),
            "hi": float(w_q[2]),
            "std": float(ek_walk.get("k_eff_loglog_fit_std") or 0.0),
            "selected": float(w_q[1]),
            "walker_med": float(w_q[1]),
        }

    if ek_sel and ek_sel.get("r_min_cm") is not None:
        r_min_cm = float(ek_sel["r_min_cm"])
    elif diag.get("model_mapped_radius_min_pc") is not None:
        r_min_cm = float(diag["model_mapped_radius_min_pc"]) * PC_CM
    else:
        r_min_cm = float("nan")
    if ek_sel and ek_sel.get("r_max_cm") is not None:
        r_max_cm = float(ek_sel["r_max_cm"])
    elif diag.get("model_mapped_radius_max_pc") is not None:
        r_max_cm = float(diag["model_mapped_radius_max_pc"]) * PC_CM
    else:
        r_max_cm = float("nan")
    qty["R_lc_min"] = {"val": r_min_cm, "selected": r_min_cm}
    qty["R_lc_max"] = {"val": r_max_cm, "selected": r_max_cm}

    t_min_d = float(diag["observer_time_min_days"])
    t_max_d = float(diag["observer_time_max_days"])
    qty["t_obs_min"] = {"val": t_min_d, "selected": t_min_d}
    qty["t_obs_max"] = {"val": t_max_d, "selected": t_max_d}

    n_pts = int(diag["included_points"])
    nmap = float(comp["nmap"])
    qty["z"] = {"val": z_val, "selected": z_val}
    qty["nmap_per_pt"] = {"val": nmap / max(1, n_pts), "selected": nmap / max(1, n_pts)}
    plot_issues = load_plot_issues(run_dir, diag)

    return {
        "event": event,
        "variant": variant,
        "run_dir": run_dir,
        "case_dir": case_dir,
        "q_is_log": q_is_log,
        "grid": grid,
        "nmap": nmap,
        "dimension": int(comp.get("dimension") or len(post)),
        "included_points": n_pts,
        "workers": int(comp.get("workers") or 0),
        "host": str(comp.get("host", "---")),
        "wall_hours": float(comp.get("wall_seconds_this_invocation") or 0.0) / 3600.0,
        "median_abs_resid": float(diag["median_abs_residual_in_quoted_sigma"]),
        "p90_abs_resid": float(diag["p90_abs_residual_in_quoted_sigma"]),
        "comp": comp,
        "qty": qty,
        "post": post,
        "diag": diag,
        "plot_issues": plot_issues,
    }


def load_plot_issues(run_dir: Path, diag: dict | None = None) -> dict:
    """Load plots/plot_issues.json for a completed run, falling back to fit_diagnostics summary."""
    issue_path = run_dir / "plots" / "plot_issues.json"
    if issue_path.is_file():
        try:
            data = json.loads(issue_path.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return {
                    "status": str(data.get("status", "ok")),
                    "error_count": int(data.get("error_count", 0)),
                    "warning_count": int(data.get("warning_count", 0)),
                    "total_occurrences": int(data.get("total_occurrences", 0)),
                    "radii_diagnostics": data.get("radii_diagnostics"),
                    "issues": list(data.get("issues") or []),
                }
        except (OSError, ValueError):
            pass
    summ = (diag or {}).get("plot_issues_summary") or {}
    return {
        "status": str(summ.get("status", "ok")),
        "error_count": int(summ.get("error_count", 0)),
        "warning_count": int(summ.get("warning_count", 0)),
        "total_occurrences": int(summ.get("total_occurrences", 0)),
        "radii_diagnostics": (diag or {}).get("radii_diagnostics"),
        "issues": [],
    }


def _tex_cell(text: object, max_len: int = 220) -> str:
    flat = " ".join(str(text or "").split())
    if len(flat) > max_len:
        flat = flat[: max_len - 3].rstrip() + "..."
    return tex(flat)


def render_report_issues_section(records: list[dict], link_fn) -> list[str]:
    """Render a report-wide Plotting and Solver Errors & Warnings table."""
    total = len(records)
    n_err_runs = sum(1 for r in records if int((r.get("plot_issues") or {}).get("error_count", 0)) > 0)
    n_warn_runs = sum(
        1
        for r in records
        if int((r.get("plot_issues") or {}).get("error_count", 0)) == 0
        and int((r.get("plot_issues") or {}).get("warning_count", 0)) > 0
    )
    n_clean = total - n_err_runs - n_warn_runs
    total_err = sum(int((r.get("plot_issues") or {}).get("error_count", 0)) for r in records)
    total_warn = sum(int((r.get("plot_issues") or {}).get("warning_count", 0)) for r in records)

    lines = [
        r"\subsection{Plotting and Solver Errors \& Warnings}",
        r"\label{sec:issues}",
        (
            rf"Captured from \texttt{{plots/plot\_issues.json}} across {total} run(s): "
            rf"\textbf{{{n_clean} clean}}, \textbf{{{n_warn_runs} with warnings}}, "
            rf"\textbf{{{n_err_runs} with errors}} ({total_err} error entry/entries, {total_warn} warning entry/entries)."
        ),
    ]
    rows: list[tuple[str, str, str, str, str]] = []
    for r in records:
        pi = r.get("plot_issues") or {}
        label = link_fn(r)
        for item in pi.get("issues") or []:
            sev = str(item.get("severity", "WARNING")).upper()
            sev_tex = r"\textbf{ERROR}" if sev == "ERROR" else "WARNING"
            stage = _tex_cell(item.get("stage", "---"), max_len=40)
            cnt = str(int(item.get("count", 1)))
            msg = _tex_cell(f"{item.get('code', '')}: {item.get('message', '')}".strip(": "), max_len=200)
            rows.append((label, sev_tex, stage, cnt, msg))
    if not rows:
        lines.append(
            r"\par\vspace{0.1cm}\noindent\emph{No plotting or solver errors or warnings were recorded for any run in this report.}"
        )
        return lines

    lines.extend([
        r"\begin{center}\scriptsize",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{longtable}{p{0.16\textwidth}l p{0.14\textwidth}r p{0.47\textwidth}}",
        r"\toprule",
        r"GRB / Variant & Sev. & Stage & Count & Message \\ \midrule",
        r"\endfirsthead",
        r"\toprule",
        r"GRB / Variant & Sev. & Stage & Count & Message \\ \midrule",
        r"\endhead",
    ])
    for label, sev_tex, stage, cnt, msg in rows:
        lines.append(f"{label} & {sev_tex} & {stage} & {cnt} & {msg} \\\\")
    lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])
    return lines


def render_burst_issues_block(rec: dict) -> list[str]:
    """Render a compact per-burst Errors & Warnings block underneath Quick Diagnostics."""
    pi = rec.get("plot_issues") or {}
    items = list(pi.get("issues") or [])
    if not items:
        return []
    lines = [
        r"\subsubsection{Recorded Plotting / Solver Errors \& Warnings}",
        r"\begin{center}\scriptsize",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{longtable}{l p{0.18\textwidth}r p{0.61\textwidth}}",
        r"\toprule",
        r"Sev. & Stage & Count & Description \\ \midrule",
        r"\endfirsthead",
        r"\toprule",
        r"Sev. & Stage & Count & Description \\ \midrule",
        r"\endhead",
    ]
    for item in items:
        sev = str(item.get("severity", "WARNING")).upper()
        sev_tex = r"\textbf{ERROR}" if sev == "ERROR" else "WARNING"
        stage = _tex_cell(item.get("stage", "---"), max_len=45)
        cnt = str(int(item.get("count", 1)))
        desc = _tex_cell(f"{item.get('code', '')}: {item.get('message', '')}".strip(": "), max_len=240)
        lines.append(f"{sev_tex} & {stage} & {cnt} & {desc} \\\\")
    lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])
    return lines


def load_baseline_map(repo_root: Path) -> dict[str, dict[str, dict]]:
    """Load available baseline runs across existing result folders keyed by [variant][event]."""
    out: dict[str, dict[str, dict]] = {}
    search_roots = [
        ("powerlaw", repo_root / "results" / "sycamore_3model_vegas208"),
        ("wall", repo_root / "results" / "sycamore_3model_vegas208"),
        ("wall_free_q", repo_root / "results" / "sycamore_3model_vegas208"),
        ("powerlaw_mb", repo_root / "results" / "sycamore_powerlaw_mb_vegas208"),
        ("wall_hires", repo_root / "results" / "sycamore_wall_hires_vegas208"),
        ("wall_rs", repo_root / "results" / "sycamore_reverse_shock_vegas208"),
    ]
    for var, root in search_roots:
        if not root.exists():
            continue
        out.setdefault(var, {})
        for ev_dir in sorted(root.iterdir()):
            if not ev_dir.is_dir():
                continue
            rdir = ev_dir / var
            if not rdir.is_dir():
                continue
            rec = load_generic_record(repo_root, rdir, ev_dir.name, var)
            if rec is not None:
                out[var][ev_dir.name] = rec
    return out


def match_baseline(campaign_name: str, variant: str, event: str, baselines: dict[str, dict[str, dict]]) -> dict | None:
    prefs_map = {
        "sycamore_powerlaw_mb_vegas208": ["powerlaw"],
        "sycamore_wall_hires_vegas208": ["wall"],
        "sycamore_free_q_log_vegas208": ["wall_free_q", "wall"],
        "sycamore_reverse_shock_vegas208": ["powerlaw_mb", "powerlaw"] if variant == "powerlaw_rs" else ["wall_hires", "wall"],
        "sycamore_wall_rs_hires_vegas208": ["wall_rs", "wall_hires", "wall"],
    }
    for bvar in prefs_map.get(campaign_name, []):
        rec = baselines.get(bvar, {}).get(event)
        if rec is not None:
            return rec
    return None


def _draw_corr_panel_generic(
    ax,
    records: list[dict],
    variant: str,
    x_name: str,
    y_name: str,
    x_val: np.ndarray,
    x_lo: np.ndarray,
    x_hi: np.ndarray,
    x_stat: np.ndarray,
    valid_x: np.ndarray,
    q_is_log: bool,
    *,
    labelsize: float = 9.0,
    annot_size: float = 7.5,
    stat_size: float = 7.8,
) -> dict | None:
    color = VARIANT_COLORS.get(variant, "#2d5f8b")
    y_val, y_lo, y_hi, y_stat, _ = _qty_arrays_generic(records, y_name, q_is_log=q_is_log)
    mask = valid_x & np.isfinite(y_val)
    stats = compute_pair_stats(x_stat, y_stat)

    x_spec = resolve_qty_spec(x_name, q_is_log=q_is_log)
    y_spec = resolve_qty_spec(y_name, q_is_log=q_is_log)
    configure_axis_generic(ax, x_name, "x", labelsize=labelsize, q_is_log=q_is_log)
    configure_axis_generic(ax, y_name, "y", labelsize=labelsize, q_is_log=q_is_log)

    if mask.any():
        xv = x_val[mask]
        yv = y_val[mask]
        xerr_lo = x_lo[mask]
        xerr_hi = x_hi[mask]
        yerr_lo = y_lo[mask]
        yerr_hi = y_hi[mask]
        ax.errorbar(
            xv, yv,
            xerr=[xerr_lo, xerr_hi],
            yerr=[yerr_lo, yerr_hi],
            fmt="o", color=color, ecolor=color, elinewidth=0.95, capsize=2.4,
            markersize=6.0, alpha=0.88, zorder=4,
        )
        if x_spec["kind"] != "scalar":
            pos_x_lo = np.where((xv - xerr_lo) > 0.1 * xv, xv - xerr_lo, 0.35 * xv)
            ax.set_xlim(float(pos_x_lo.min()) * 0.50, float((xv + xerr_hi).max()) * 2.4)
        if y_spec["kind"] != "scalar":
            pos_y_lo = np.where((yv - yerr_lo) > 0.1 * yv, yv - yerr_lo, 0.35 * yv)
            ax.set_ylim(float(pos_y_lo.min()) * 0.45, float((yv + yerr_hi).max()) * 3.0)
        else:
            ymin = float((yv - yerr_lo).min())
            ymax = float((yv + yerr_hi).max())
            yspan = max(1e-6, ymax - ymin)
            ax.set_ylim(ymin - 0.12 * yspan, ymax + 0.38 * yspan)

        for rec, xp, yp in zip([r for r, m in zip(records, mask) if m], xv, yv):
            ax.annotate(
                rec["event"],
                (xp, yp),
                xytext=(4, 3),
                textcoords="offset points",
                fontsize=annot_size,
                color="#222222",
                alpha=0.90,
            )

        if stats is not None and (abs(stats["pearson_r"]) >= 0.45 or abs(stats["spearman_rho"]) >= 0.50 or stats["spearman_p"] < 0.15):
            xs_grid = np.linspace(float(x_stat[mask].min()), float(x_stat[mask].max()), 50)
            ys_grid = stats["slope"] * xs_grid + stats["intercept"]
            xp_line = (10.0 ** xs_grid) if x_spec["stat_scale"] == "log10" else xs_grid
            yp_line = (10.0 ** ys_grid) if y_spec["stat_scale"] == "log10" else ys_grid
            ax.plot(xp_line, yp_line, color="#1f2b3a", ls="--", lw=1.35, alpha=0.82, zorder=3)

    if stats is not None:
        sig = "**" if stats["spearman_p"] < 0.01 else ("*" if stats["spearman_p"] < 0.05 else "")
        box_bg = "#fff5eb" if stats["spearman_p"] < 0.05 else "white"
        box_ec = "#c4512d" if stats["spearman_p"] < 0.05 else "0.75"
        ax.text(
            0.03, 0.96,
            f"r={stats['pearson_r']:+.2f} (p={stats['pearson_p']:.2g})\n"
            f"ρ={stats['spearman_rho']:+.2f} (p={stats['spearman_p']:.2g}){sig}",
            transform=ax.transAxes,
            va="top", ha="left", fontsize=stat_size,
            bbox={"boxstyle": "round,pad=0.25", "facecolor": box_bg, "alpha": 0.88, "edgecolor": box_ec},
            zorder=10,
        )
    ax.grid(alpha=0.22, which="both" if (x_spec["kind"] != "scalar" or y_spec["kind"] != "scalar") else "major")
    return stats


def _filter_varying_params(records: list[dict], candidates: list[str], q_is_log: bool = False) -> list[str]:
    keep = []
    for p in candidates:
        _, _, _, st, _ = _qty_arrays_generic(records, p, q_is_log=q_is_log)
        finite = st[np.isfinite(st)]
        if finite.size >= 3 and float(np.std(finite)) > 1e-12:
            keep.append(p)
    return keep


def make_variant_correlations(records: list[dict], variant: str, x_candidates: list[str], out_dir: Path) -> list[dict]:
    """Generate 2x2 paginated cross-event correlation plots, heatmaps, and correlations.csv."""
    if len(records) < 3:
        return []
    out_dir.mkdir(parents=True, exist_ok=True)
    pages_dir = out_dir / "corr_pages"
    pages_dir.mkdir(parents=True, exist_ok=True)
    for old_p in pages_dir.glob("corr_*.pdf"):
        old_p.unlink()
    for old_p in pages_dir.glob("corr_*.png"):
        old_p.unlink()

    q_is_log = any(r.get("q_is_log", False) for r in records)
    x_params = _filter_varying_params(records, x_candidates, q_is_log=q_is_log)
    other_params = _filter_varying_params(records, [p for p in OTHER_Y_CANDIDATES if p not in x_params], q_is_log=q_is_log)

    corr_rows: list[dict] = []
    for x_name in x_params:
        x_val, x_lo, x_hi, x_stat, _ = _qty_arrays_generic(records, x_name, q_is_log=q_is_log)
        valid_x = np.isfinite(x_val)
        if int(valid_x.sum()) < 3:
            continue
        y_names = [p for p in x_params if p != x_name] + other_params
        x_disp = resolve_qty_spec(x_name, q_is_log=q_is_log)["short"]
        n_valid = int(valid_x.sum())

        page_size = 4
        total_pages = math.ceil(len(y_names) / page_size)
        for page_idx in range(total_pages):
            chunk = y_names[page_idx * page_size : (page_idx + 1) * page_size]
            fig_p, axes_p = plt.subplots(2, 2, figsize=(12.4, 9.4))
            axes_flat = np.atleast_1d(axes_p).ravel()
            for k, y_name in enumerate(chunk):
                st = _draw_corr_panel_generic(
                    axes_flat[k], records, variant, x_name, y_name,
                    x_val, x_lo, x_hi, x_stat, valid_x, q_is_log,
                )
                if st is not None:
                    corr_rows.append({"variant": variant, "x_param": x_name, "y_param": y_name, **st})
            for k in range(len(chunk), 4):
                axes_flat[k].axis("off")
            fig_p.suptitle(
                f"{VARIANT_TITLES.get(variant, variant)} — {x_disp} Correlations (N = {n_valid}, Page {page_idx + 1}/{total_pages})",
                fontsize=12.5, y=0.99,
            )
            fig_p.subplots_adjust(left=0.08, right=0.92, top=0.90, bottom=0.07, hspace=0.48, wspace=0.44)
            stem = pages_dir / f"corr_{x_name}_p{page_idx + 1}"
            fig_p.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
            plt.close(fig_p)

    corr_rows.sort(key=lambda r: (r["spearman_p"], -abs(r["spearman_rho"])))
    if corr_rows:
        with (out_dir / "correlations.csv").open("w", encoding="utf-8", newline="\n") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(corr_rows[0].keys()))
            writer.writeheader()
            writer.writerows(corr_rows)

    heatmap_params = x_params + other_params
    if len(heatmap_params) >= 2:
        n = len(heatmap_params)
        mat_r = np.full((n, n), np.nan)
        mat_pr = np.full((n, n), np.nan)
        mat_rho = np.full((n, n), np.nan)
        mat_ps = np.full((n, n), np.nan)
        stat_cols = {p: _qty_arrays_generic(records, p, q_is_log=q_is_log)[3] for p in heatmap_params}
        for i, pi in enumerate(heatmap_params):
            for j, pj in enumerate(heatmap_params):
                if i == j:
                    mat_r[i, j] = 1.0
                    mat_rho[i, j] = 1.0
                    mat_pr[i, j] = 0.0
                    mat_ps[i, j] = 0.0
                    continue
                st = compute_pair_stats(stat_cols[pi], stat_cols[pj])
                if st is not None:
                    mat_r[i, j] = st["pearson_r"]
                    mat_pr[i, j] = st["pearson_p"]
                    mat_rho[i, j] = st["spearman_rho"]
                    mat_ps[i, j] = st["spearman_p"]
        labels = [resolve_qty_spec(p, q_is_log=q_is_log)["short"] for p in heatmap_params]
        for metric_name, val_mat, p_mat, fname in [
            ("Spearman rank correlation ρ", mat_rho, mat_ps, "correlation_heatmap_spearman"),
            ("Pearson linear correlation r", mat_r, mat_pr, "correlation_heatmap_pearson"),
        ]:
            fig, ax = plt.subplots(figsize=(max(10.0, 0.62 * n + 2.5), max(8.6, 0.54 * n + 2.0)))
            im = ax.imshow(val_mat, cmap="RdBu_r", vmin=-1.0, vmax=1.0, aspect="auto")
            ax.set_xticks(range(n))
            ax.set_yticks(range(n))
            ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8.5)
            ax.set_yticklabels(labels, fontsize=8.5)
            for i in range(n):
                for j in range(n):
                    val = val_mat[i, j]
                    pv = p_mat[i, j]
                    if not np.isfinite(val):
                        continue
                    star = "**" if (i != j and pv < 0.01) else ("*" if (i != j and pv < 0.05) else "")
                    txt_col = "white" if abs(val) >= 0.62 else "#111111"
                    ax.text(j, i, f"{val:.2f}{star}", ha="center", va="center", fontsize=6.4, color=txt_col)
            cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
            cbar.set_label(metric_name, fontsize=10)
            ax.set_title(
                f"{VARIANT_TITLES.get(variant, variant)}: {metric_name} across N={len(records)} events (* p<0.05, ** p<0.01)",
                fontsize=11.5, pad=12,
            )
            fig.tight_layout()
            fig.savefig((out_dir / fname).with_suffix(".pdf"), bbox_inches="tight")
            plt.close(fig)

    return corr_rows


def make_overview_plots(
    campaign_name: str,
    spec: dict,
    records: list[dict],
    baselines: dict[str, dict[str, dict]],
    overview_dir: Path,
) -> list[dict]:
    """Generate campaign-wide overview & baseline comparison plots with dual cm/pc and days/s axes."""
    overview_dir.mkdir(parents=True, exist_ok=True)
    delta_rows: list[dict] = []
    labels: list[str] = []
    for rec in records:
        base = match_baseline(campaign_name, rec["variant"], rec["event"], baselines)
        row = {
            "event": rec["event"],
            "variant": rec["variant"],
            "label": f"{rec['event']} ({rec['variant']})" if len(spec["variants"]) > 1 else rec["event"],
            "nmap": rec["nmap"],
            "included_points": rec["included_points"],
            "nmap_per_pt": rec["nmap"] / max(1, rec["included_points"]),
            "median_abs_resid": rec["median_abs_resid"],
            "k_eff": rec["qty"]["k_eff"]["val"] if "k_eff" in rec["qty"] else np.nan,
            "k_eff_lo": rec["qty"]["k_eff"]["lo"] if "k_eff" in rec["qty"] else np.nan,
            "k_eff_hi": rec["qty"]["k_eff"]["hi"] if "k_eff" in rec["qty"] else np.nan,
            "r_lc_min_cm": rec["qty"]["R_lc_min"]["val"],
            "r_lc_max_cm": rec["qty"]["R_lc_max"]["val"],
            "t_obs_min_days": rec["qty"]["t_obs_min"]["val"],
            "t_obs_max_days": rec["qty"]["t_obs_max"]["val"],
            "r_bubble_cm": rec["qty"]["R_bubble"]["selected"] if "R_bubble" in rec["qty"] else np.nan,
            "r_eq_cm": rec["qty"]["R_eq"]["selected"] if "R_eq" in rec["qty"] else np.nan,
            "baseline_variant": base["variant"] if base else "",
            "baseline_nmap": base["nmap"] if base else np.nan,
            "baseline_points": base["included_points"] if base else np.nan,
            "baseline_nmap_per_pt": (base["nmap"] / max(1, base["included_points"])) if base else np.nan,
            "baseline_median_abs_resid": base["median_abs_resid"] if base else np.nan,
            "baseline_k_eff": base["qty"]["k_eff"]["val"] if (base and "k_eff" in base["qty"]) else np.nan,
            "baseline_r_lc_min_cm": base["qty"]["R_lc_min"]["val"] if base else np.nan,
            "baseline_r_lc_max_cm": base["qty"]["R_lc_max"]["val"] if base else np.nan,
            "baseline_r_bubble_cm": base["qty"]["R_bubble"]["selected"] if (base and "R_bubble" in base["qty"]) else np.nan,
            "dnmap_vs_baseline": (rec["nmap"] - base["nmap"]) if base else np.nan,
            "dpoints_vs_baseline": (rec["included_points"] - base["included_points"]) if base else np.nan,
        }
        delta_rows.append(row)
        labels.append(row["label"])

    if delta_rows:
        with (overview_dir / "comparison_deltas.csv").open("w", encoding="utf-8", newline="\n") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(delta_rows[0].keys()))
            writer.writeheader()
            writer.writerows(delta_rows)

    x = np.arange(len(delta_rows))
    bar_colors = [VARIANT_COLORS.get(r["variant"], "#2d5f8b") for r in delta_rows]

    # 1. nmap_comparison.pdf
    fig, axes = plt.subplots(1, 2, figsize=(15.8, 5.8))
    w = 0.38
    has_base = any(np.isfinite(r["baseline_nmap_per_pt"]) for r in delta_rows)
    if has_base:
        axes[0].bar(x - w / 2, [r["baseline_nmap_per_pt"] for r in delta_rows], width=w, color="#95a5a6", alpha=0.88, label=spec["baseline_label"])
        axes[0].bar(x + w / 2, [r["nmap_per_pt"] for r in delta_rows], width=w, color=bar_colors, alpha=0.90, label=spec["short_label"])
    else:
        axes[0].bar(x, [r["nmap_per_pt"] for r in delta_rows], width=0.58, color=bar_colors, alpha=0.90, label=spec["short_label"])
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, rotation=32, ha="right", fontsize=8.5)
    axes[0].set_ylabel(r"$\mathrm{nmap} / N_{\rm pts}$")
    axes[0].set_title(r"Normalized Fit Statistic ($\mathrm{nmap}/N_{\rm pts}$)")
    axes[0].grid(axis="y", alpha=0.22)
    axes[0].legend(loc="best", fontsize=8)

    if spec.get("rs_points_changed", False):
        # For reverse shock, raw Δnmap is not comparable across unequal N_pts; show ΔN_pts and median |resid|/σ
        if has_base:
            axes[1].bar(x - w / 2, [r["baseline_median_abs_resid"] for r in delta_rows], width=w, color="#95a5a6", alpha=0.88, label=spec["baseline_label"])
            b2 = axes[1].bar(x + w / 2, [r["median_abs_resid"] for r in delta_rows], width=w, color=bar_colors, alpha=0.90, label=spec["short_label"])
        else:
            b2 = axes[1].bar(x, [r["median_abs_resid"] for r in delta_rows], width=0.58, color=bar_colors, alpha=0.90, label=spec["short_label"])
        for bar, r in zip(b2, delta_rows):
            dp = r["dpoints_vs_baseline"]
            lbl = f"+{int(dp)} pts" if np.isfinite(dp) and dp > 0 else (f"{int(r['included_points'])} pts")
            axes[1].annotate(lbl, (bar.get_x() + bar.get_width() / 2, bar.get_height()), xytext=(0, 3), textcoords="offset points", ha="center", fontsize=6.8)
        axes[1].set_ylabel(r"Median $|{\rm obs} - {\rm model}| / \sigma$")
        axes[1].set_title(r"Median Normalized Residual & Data Points Added")
    else:
        ov_rows = [r for r in delta_rows if np.isfinite(r["dnmap_vs_baseline"])]
        if ov_rows:
            xov = np.arange(len(ov_rows))
            dvals = [r["dnmap_vs_baseline"] for r in ov_rows]
            cols2 = ["#137d83" if v < 0 else "#c4512d" for v in dvals]
            b2 = axes[1].bar(xov, dvals, color=cols2, alpha=0.88, edgecolor="white")
            axes[1].axhline(0.0, color="#222222", lw=1.0)
            axes[1].axhline(-2.0, color="#137d83", ls=":", lw=1.0, label=r"$\Delta\mathrm{nmap} = -2$ ($\Delta\mathrm{AIC} = 0$ for +1 dim)")
            for bar, v in zip(b2, dvals):
                axes[1].annotate(f"{v:+.1f}", (bar.get_x() + bar.get_width() / 2, v), xytext=(0, 4 if v >= 0 else -12), textcoords="offset points", ha="center", fontsize=7.5)
            axes[1].set_xticks(xov)
            axes[1].set_xticklabels([r["label"] for r in ov_rows], rotation=32, ha="right", fontsize=8.5)
            axes[1].set_ylabel(r"$\Delta \mathrm{nmap} = \mathrm{nmap}_{\rm new} - \mathrm{nmap}_{\rm base}$ (negative = better)")
            axes[1].set_title(f"Direct Δnmap vs {spec['baseline_label']} (N = {len(ov_rows)} overlaps)")
            axes[1].legend(loc="best", fontsize=7.5)
        else:
            b2 = axes[1].bar(x, [r["median_abs_resid"] for r in delta_rows], width=0.58, color=bar_colors, alpha=0.90)
            axes[1].set_ylabel(r"Median $|{\rm obs} - {\rm model}| / \sigma$")
            axes[1].set_title(r"Median Normalized Residual")
            axes[1].set_xticks(x)
            axes[1].set_xticklabels(labels, rotation=32, ha="right", fontsize=8.5)
    if spec.get("rs_points_changed", False):
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(labels, rotation=32, ha="right", fontsize=8.5)
        axes[1].legend(loc="best", fontsize=8)
    axes[1].grid(axis="y", alpha=0.22)
    fig.suptitle(f"{campaign_name} — Fit Quality Overview (N = {len(delta_rows)} completed runs)", fontsize=13, y=1.01)
    fig.tight_layout()
    fig.savefig(overview_dir / "nmap_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 2. effective_k_comparison.pdf
    fig, axes = plt.subplots(1, 2, figsize=(15.8, 5.8))
    ks = np.asarray([r["k_eff"] for r in delta_rows], dtype=float)
    klo = np.maximum(0.0, ks - np.asarray([r["k_eff_lo"] for r in delta_rows], dtype=float))
    khi = np.maximum(0.0, np.asarray([r["k_eff_hi"] for r in delta_rows], dtype=float) - ks)
    bks = np.asarray([r["baseline_k_eff"] for r in delta_rows], dtype=float)
    if np.any(np.isfinite(bks)):
        axes[0].bar(x - w / 2, bks, width=w, color="#95a5a6", alpha=0.88, label=spec["baseline_label"])
        axes[0].bar(x + w / 2, ks, width=w, color=bar_colors, alpha=0.90, label=spec["short_label"])
        axes[0].errorbar(x + w / 2, ks, yerr=[klo, khi], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.2)
    else:
        axes[0].bar(x, ks, width=0.58, color=bar_colors, alpha=0.90, label=spec["short_label"])
        axes[0].errorbar(x, ks, yerr=[klo, khi], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2.2)
    axes[0].axhline(0.0, color="0.4", ls=":", lw=1.0, label="ISM (k = 0)")
    axes[0].axhline(2.0, color="0.2", ls="--", lw=1.0, label="Wind (k = 2)")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, rotation=32, ha="right", fontsize=8.5)
    axes[0].set_ylabel(r"Effective slope $k_{\rm eff}$ ($n \propto r^{-k_{\rm eff}}$)")
    axes[0].set_title(r"Effective Density Slope $k_{\rm eff}$ per Run (q16--q84 bars)")
    axes[0].grid(axis="y", alpha=0.22)
    axes[0].legend(loc="best", fontsize=7.5)

    ov_k = [r for r in delta_rows if np.isfinite(r["baseline_k_eff"]) and np.isfinite(r["k_eff"])]
    if len(ov_k) >= 2:
        xk = [r["baseline_k_eff"] for r in ov_k]
        yk = [r["k_eff"] for r in ov_k]
        ck = [VARIANT_COLORS.get(r["variant"], "#2d5f8b") for r in ov_k]
        axes[1].scatter(xk, yk, c=ck, s=65, edgecolor="#222222", linewidth=0.5, zorder=4)
        for r, xv, yv in zip(ov_k, xk, yk):
            axes[1].annotate(r["label"], (xv, yv), xytext=(4, 3), textcoords="offset points", fontsize=7.2)
        lo_k = min(min(xk), min(yk), -1.0) - 0.8
        hi_k = max(max(xk), max(yk), 2.2) + 0.8
        axes[1].plot([lo_k, hi_k], [lo_k, hi_k], "k:", lw=1.1, label="1:1")
        axes[1].axhline(0.0, color="0.5", ls=":", lw=0.8)
        axes[1].axvline(0.0, color="0.5", ls=":", lw=0.8)
        axes[1].set_xlabel(rf"$k_{{\rm eff}}$ ({spec['baseline_label']})")
        axes[1].set_ylabel(rf"$k_{{\rm eff}}$ ({spec['short_label']})")
        axes[1].set_title(r"Campaign vs Baseline $k_{\rm eff}$")
        axes[1].legend(loc="best", fontsize=8)
    else:
        axes[1].axhline(0.0, color="0.4", ls=":", lw=1.0, label="ISM (k = 0)")
        axes[1].axhline(2.0, color="0.2", ls="--", lw=1.0, label="Wind (k = 2)")
        axes[1].scatter(x, ks, c=bar_colors, s=65, zorder=4)
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(labels, rotation=32, ha="right", fontsize=8.5)
        axes[1].set_ylabel(r"$k_{\rm eff}$")
        axes[1].set_title(r"$k_{\rm eff}$ Distribution Across Campaign")
        axes[1].legend(loc="best", fontsize=8)
    axes[1].grid(alpha=0.22)
    fig.suptitle(f"{campaign_name} — Effective Density Slope Comparison", fontsize=13, y=1.01)
    fig.tight_layout()
    fig.savefig(overview_dir / "effective_k_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 3. radius_comparison.pdf (cm bottom / pc top on BOTH panels!)
    fig, axes = plt.subplots(1, 2, figsize=(16.5, max(5.8, 0.52 * len(delta_rows) + 3.2)))
    y_pos = np.arange(len(delta_rows))[::-1]
    for i, r in enumerate(delta_rows):
        y0 = y_pos[i]
        c = bar_colors[i]
        if np.isfinite(r["baseline_r_lc_min_cm"]) and np.isfinite(r["baseline_r_lc_max_cm"]):
            axes[0].plot(
                [r["baseline_r_lc_min_cm"], r["baseline_r_lc_max_cm"]],
                [y0 - 0.16, y0 - 0.16], color="#95a5a6", lw=3.8, solid_capstyle="butt",
                label=f"{spec['baseline_label']} range" if i == 0 else None,
            )
            if np.isfinite(r["baseline_r_bubble_cm"]):
                axes[0].scatter([r["baseline_r_bubble_cm"]], [y0 - 0.16], marker="D", s=28, color="white", edgecolor="#6c7a89", linewidth=1.3, zorder=5)
        if np.isfinite(r["r_lc_min_cm"]) and np.isfinite(r["r_lc_max_cm"]):
            axes[0].plot(
                [r["r_lc_min_cm"], r["r_lc_max_cm"]],
                [y0 + 0.12 if np.isfinite(r["baseline_r_lc_min_cm"]) else y0, y0 + 0.12 if np.isfinite(r["baseline_r_lc_min_cm"]) else y0],
                color=c, lw=4.2, solid_capstyle="butt",
                label=f"{spec['short_label']} range" if i == 0 else None,
            )
        yy = y0 + 0.12 if np.isfinite(r["baseline_r_lc_min_cm"]) else y0
        if np.isfinite(r["r_bubble_cm"]):
            axes[0].scatter([r["r_bubble_cm"]], [yy], marker="D", s=36, color="white", edgecolor=c, linewidth=1.6, zorder=6,
                            label=r"Selected $R_{\rm bubble}$" if i == 0 else None)
        if np.isfinite(r["r_eq_cm"]):
            axes[0].scatter([r["r_eq_cm"]], [yy], marker="^", s=38, color="#f2a900", edgecolor="#222222", linewidth=0.8, zorder=7,
                            label=r"Selected $R_{\rm eq}$" if i == 0 else None)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.8)
    axes[0].set_xlabel(r"Radius [cm]", fontsize=10)
    add_radius_dual_axis(axes[0], "x", r"Radius [pc]", labelsize=9.5)
    axes[0].set_title(r"Traversed Light-Curve Shock Radius Span", pad=22)
    axes[0].grid(axis="x", alpha=0.22, which="both")
    axes[0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.8, framealpha=0.95)

    ov_r = [r for r in delta_rows if np.isfinite(r["baseline_r_lc_max_cm"]) and np.isfinite(r["r_lc_max_cm"])]
    if len(ov_r) >= 2:
        xr = [r["baseline_r_lc_max_cm"] for r in ov_r]
        yr = [r["r_lc_max_cm"] for r in ov_r]
        cr = [VARIANT_COLORS.get(r["variant"], "#2d5f8b") for r in ov_r]
        axes[1].scatter(xr, yr, c=cr, s=62, edgecolor="#222222", linewidth=0.5, zorder=5)
        for r, xv, yv in zip(ov_r, xr, yr):
            axes[1].annotate(r["label"], (xv, yv), xytext=(4, 3), textcoords="offset points", fontsize=7.2)
        rlo = min(min(xr), min(yr)) * 0.55
        rhi = max(max(xr), max(yr)) * 1.8
        axes[1].plot([rlo, rhi], [rlo, rhi], "k:", lw=1.1, label="1:1")
        axes[1].set_xlim(rlo, rhi)
        axes[1].set_ylim(rlo, rhi)
        axes[1].set_xlabel(rf"Baseline $R_{{\rm lc,max}}$ [cm]", fontsize=10)
        axes[1].set_ylabel(rf"Campaign $R_{{\rm lc,max}}$ [cm]", fontsize=10)
        add_radius_dual_axis(axes[1], "x", r"Baseline $R_{\rm lc,max}$ [pc]", labelsize=9.5)
        add_radius_dual_axis(axes[1], "y", r"Campaign $R_{\rm lc,max}$ [pc]", labelsize=9.5)
        axes[1].set_title(r"Maximum Shock Radius vs Baseline", pad=22)
        axes[1].legend(loc="upper left", fontsize=8)
    else:
        xr = [r["r_lc_min_cm"] for r in delta_rows]
        yr = [r["r_lc_max_cm"] for r in delta_rows]
        axes[1].scatter(xr, yr, c=bar_colors, s=62, edgecolor="#222222", linewidth=0.5, zorder=5)
        for r, xv, yv in zip(delta_rows, xr, yr):
            axes[1].annotate(r["label"], (xv, yv), xytext=(4, 3), textcoords="offset points", fontsize=7.2)
        axes[1].set_xlabel(r"$R_{\rm lc,min}$ [cm]", fontsize=10)
        axes[1].set_ylabel(r"$R_{\rm lc,max}$ [cm]", fontsize=10)
        add_radius_dual_axis(axes[1], "x", r"$R_{\rm lc,min}$ [pc]", labelsize=9.5)
        add_radius_dual_axis(axes[1], "y", r"$R_{\rm lc,max}$ [pc]", labelsize=9.5)
        axes[1].set_title(r"Minimum vs Maximum Shock Radius", pad=22)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].grid(alpha=0.22, which="both")
    fig.suptitle(f"{campaign_name} — Blast-Wave Radius Comparison", fontsize=13.5, y=1.08)
    fig.subplots_adjust(wspace=0.38, top=0.84)
    fig.savefig(overview_dir / "radius_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 4. time_vs_radius_comparison.pdf (days/s on x, cm/pc on y)
    fig, axes = plt.subplots(1, 2, figsize=(16.5, max(5.6, 0.50 * len(delta_rows) + 3.0)))
    for i, r in enumerate(delta_rows):
        axes[0].plot([r["t_obs_min_days"], r["t_obs_max_days"]], [y_pos[i], y_pos[i]], color=bar_colors[i], lw=4.2, solid_capstyle="butt")
        axes[0].scatter([r["t_obs_min_days"], r["t_obs_max_days"]], [y_pos[i], y_pos[i]], color=bar_colors[i], s=26)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.8)
    axes[0].set_xlabel("Observer time [days]", fontsize=10)
    add_time_dual_axis(axes[0], "x", "Observer time [s]", labelsize=9.5)
    axes[0].set_title("Observed Light-Curve Time Span", pad=22)
    axes[0].grid(axis="x", alpha=0.22, which="both")

    for r, c in zip(delta_rows, bar_colors):
        if np.isfinite(r["baseline_r_lc_max_cm"]):
            axes[1].scatter([r["t_obs_max_days"]], [r["baseline_r_lc_max_cm"]], color="#95a5a6", marker="s", s=42, alpha=0.75, zorder=3)
        if np.isfinite(r["r_lc_max_cm"]):
            axes[1].scatter([r["t_obs_max_days"]], [r["r_lc_max_cm"]], color=c, marker="o", s=62, edgecolor="#222222", linewidth=0.45, zorder=5)
            axes[1].annotate(r["label"], (r["t_obs_max_days"], r["r_lc_max_cm"]), xytext=(4, 3), textcoords="offset points", fontsize=7.0)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"$t_{\rm obs,max}$ [days]", fontsize=10)
    axes[1].set_ylabel(r"$R_{\rm lc,max}$ [cm]", fontsize=10)
    add_time_dual_axis(axes[1], "x", r"$t_{\rm obs,max}$ [s]", labelsize=9.5)
    add_radius_dual_axis(axes[1], "y", r"$R_{\rm lc,max}$ [pc]", labelsize=9.5)
    axes[1].set_title("End Observer Time vs Maximum Shock Radius", pad=22)
    axes[1].grid(alpha=0.22, which="both")
    fig.suptitle(f"{campaign_name} — Observer Time vs Shock Radius", fontsize=13.5, y=1.08)
    fig.subplots_adjust(wspace=0.35, top=0.84)
    fig.savefig(overview_dir / "time_vs_radius_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    return delta_rows


def write_summary_csv(records: list[dict], out_path: Path) -> None:
    cols = [
        "event", "variant", "dimension", "included_points", "nmap", "nmap_per_pt",
        "median_abs_resid", "p90_abs_resid", "wall_hours", "z",
        "t_obs_min_days", "t_obs_max_days", "r_lc_min_cm", "r_lc_min_pc", "r_lc_max_cm", "r_lc_max_pc",
        "k_eff_selected", "k_eff_walker_med", "k_eff_walker_std",
        "R_bubble_cm_med", "R_bubble_pc_med", "q_med", "q_scale", "R_eq_cm_med", "R_eq_pc_med",
        "n_bubble_log10_med", "omega_med", "n017_log10_med", "k_med",
        "jet_duration_log10_s_med", "reverse_eps_e_log10_med", "reverse_eps_b_log10_med", "reverse_p_med",
    ]
    rows = []
    for rec in records:
        q = rec["qty"]
        p = rec["post"]
        rows.append({
            "event": rec["event"],
            "variant": rec["variant"],
            "dimension": rec["dimension"],
            "included_points": rec["included_points"],
            "nmap": rec["nmap"],
            "nmap_per_pt": q["nmap_per_pt"]["val"],
            "median_abs_resid": rec["median_abs_resid"],
            "p90_abs_resid": rec["p90_abs_resid"],
            "wall_hours": rec["wall_hours"],
            "z": q["z"]["val"],
            "t_obs_min_days": q["t_obs_min"]["val"],
            "t_obs_max_days": q["t_obs_max"]["val"],
            "r_lc_min_cm": q["R_lc_min"]["val"],
            "r_lc_min_pc": q["R_lc_min"]["val"] / PC_CM,
            "r_lc_max_cm": q["R_lc_max"]["val"],
            "r_lc_max_pc": q["R_lc_max"]["val"] / PC_CM,
            "k_eff_selected": q["k_eff"]["selected"] if "k_eff" in q else None,
            "k_eff_walker_med": q["k_eff"].get("walker_med") if "k_eff" in q else None,
            "k_eff_walker_std": q["k_eff"].get("std") if "k_eff" in q else None,
            "R_bubble_cm_med": q["R_bubble"]["val"] if "R_bubble" in q else None,
            "R_bubble_pc_med": q["R_bubble"]["val"] / PC_CM if "R_bubble" in q else None,
            "q_med": p["q"]["median"] if "q" in p else None,
            "q_scale": p["q"]["scale"].replace("ScaleType.", "").lower() if "q" in p else None,
            "R_eq_cm_med": q["R_eq"]["val"] if "R_eq" in q else None,
            "R_eq_pc_med": q["R_eq"]["val"] / PC_CM if "R_eq" in q else None,
            "n_bubble_log10_med": p["n_bubble"]["median"] if "n_bubble" in p else None,
            "omega_med": p["omega"]["median"] if "omega" in p else None,
            "n017_log10_med": p["n017"]["median"] if "n017" in p else None,
            "k_med": p["k"]["median"] if "k" in p else None,
            "jet_duration_log10_s_med": p["jet_duration"]["median"] if "jet_duration" in p else None,
            "reverse_eps_e_log10_med": p["reverse_eps_e"]["median"] if "reverse_eps_e" in p else None,
            "reverse_eps_b_log10_med": p["reverse_eps_b"]["median"] if "reverse_eps_b" in p else None,
            "reverse_p_med": p["reverse_p"]["median"] if "reverse_p" in p else None,
        })
    with out_path.open("w", encoding="utf-8", newline="\n") as stream:
        writer = csv.DictWriter(stream, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)


def common_prior_rows_generic(records: list[dict]) -> list[tuple[str, str, str, str]]:
    sigs: dict[str, set[tuple[str, str, str]]] = {}
    for rec in records:
        case_dir = rec["case_dir"]
        if case_dir is None or not (case_dir / "model.toml").exists():
            continue
        cfg = tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8"))
        fitted, _ = extract_priors_and_fixed(cfg)
        for name, scale, bounds in fitted:
            sigs.setdefault(name, set()).add((scale, bounds, rec["event"]))
    rows = []
    seen = len(records)
    for name, entries in sigs.items():
        vals = {(sc, b) for sc, b, _ in entries}
        if len(vals) == 1 and len(entries) == seen:
            sc, b = vals.pop()
            sym, _ = param_display(name, sc)
            rows.append((sym, sc, b, "common"))
    return rows


def build_campaign_tex(
    campaign_name: str,
    spec: dict,
    records: list[dict],
    pending: list[dict],
    delta_rows: list[dict],
    corr_by_variant: dict[str, list[dict]],
    analysis_root: Path,
    reports_dir: Path,
) -> str:
    generated_date = datetime.now(UTC).strftime("%Y-%m-%d")
    total_tasks = len(records) + len(pending)
    coverage_note = f"{len(records)}/{total_tasks} tasks complete"
    if pending:
        coverage_note += f" ({len(pending)} still pending/in-progress)"

    by_variant: dict[str, list[dict]] = {}
    for r in records:
        by_variant.setdefault(r["variant"], []).append(r)

    first_rec = records[0]
    mcmc_cfg = {}
    if first_rec["case_dir"] is not None and (first_rec["case_dir"] / "mcmc_settings.toml").exists():
        mcmc_cfg = tomllib.loads((first_rec["case_dir"] / "mcmc_settings.toml").read_text(encoding="utf-8"))["sampler"]

    header_title = rf"\shortstack[l]{{\tiny\texttt{{{tex(campaign_name)}}}\\[-1pt]\scriptsize {generated_date} UTC}}"
    lines = [
        r"\documentclass[10pt,letterpaper]{article}",
        r"\usepackage[margin=0.62in]{geometry}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs}",
        r"\usepackage{longtable}",
        r"\usepackage{array}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{fancyhdr}",
        r"\usepackage[colorlinks=true,linkcolor=blue,urlcolor=blue,citecolor=blue]{hyperref}",
        r"\setlength{\headheight}{27pt}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        rf"\lhead{{{header_title}}}",
        r"\rhead{\nouppercase{\rightmark}}",
        r"\cfoot{\thepage}",
        r"\begin{document}",
        rf"\title{{{tex(spec['title'])}}}",
        rf"\date{{Generated {generated_date} UTC}}",
        r"\maketitle",
        rf"\noindent\textbf{{Campaign:}} \texttt{{{tex(campaign_name)}}} \quad\textbf{{Solver:}} VegasAfterglow 2.0.8 \quad\textbf{{Coverage:}} {tex(coverage_note)}\\",
        r"\begin{abstract}",
        tex(spec["purpose"])
        + " This report presents campaign-wide trends and baseline comparisons first, followed by complete per-burst diagnostics "
          "(including spectral break frequency plots) and parameter tables, and concludes with paginated 2x2 cross-event correlation plots.",
        r"\end{abstract}",
        r"\noindent\textbf{Sections:} "
        r"\hyperref[sec:setup]{1. Campaign Set-up} \quad "
        r"\hyperref[sec:issues]{Errors \& Warnings} \quad "
        r"\hyperref[sec:trends]{2. Overall Trends \& Comparison} \quad "
        r"\hyperref[sec:bursts]{3. Gamma-ray Bursts} \quad "
        r"\hyperref[sec:corr]{4. Cross-Event Correlation Plots}\\",
        r"\vspace{0.2cm}",
        r"\noindent\textbf{Completed runs in this report:} "
        + r"\quad\allowbreak{} ".join(
            rf"\hyperref[grb:{r['variant']}:{r['event']}]{{GRB {tex(r['event'])} ({tex(r['variant'])})}}"
            if len(spec["variants"]) > 1
            else rf"\hyperref[grb:{r['variant']}:{r['event']}]{{GRB {tex(r['event'])}}}"
            for r in records
        ),
        r"\clearpage",
    ]

    # SECTION 1: Setup & Run Index
    lines.extend([r"\section{Campaign Set-up and Purpose}", r"\label{sec:setup}"])
    setup_rows = [
        ("Campaign", campaign_name),
        ("Variants included", ", ".join(by_variant.keys())),
        ("Afterglow class(es)", ", ".join(sorted({r["comp"]["model_name"] for r in records}))),
        ("Solver", "VegasAfterglow 2.0.8"),
        ("Source extinction law", ", ".join(sorted({r["comp"]["source_extinction_model"] for r in records}))),
        ("Completed tasks", coverage_note),
        ("Sampler", str(mcmc_cfg.get("name", "---"))),
        ("Walkers / Temps", f"{mcmc_cfg.get('num_walkers', '---')} / {mcmc_cfg.get('ntemps', '---')}"),
        ("Burn-in / Production", f"{mcmc_cfg.get('burn_length', '---')} / {mcmc_cfg.get('run_length', '---')}"),
        ("Workers per job", str(first_rec["workers"] or mcmc_cfg.get("workers", "---"))),
        ("Distance / Time axis rule", "All radius axes show cm & pc on opposite axes; all time axes show days & s on opposite axes."),
    ]
    lines.append(compact_table(("Item", "Value"), setup_rows, r"p{0.28\textwidth}p{0.66\textwidth}"))

    for var, vrecs in by_variant.items():
        lines.append(rf"\subsection{{Common Fitted-Prior Bounds — \texttt{{{tex(var)}}}}}")
        priors_tbl = common_prior_rows_generic(vrecs)
        lines.append(
            compact_table(
                ("Parameter", "Scale", "Bounds / prior", "Coverage"),
                priors_tbl,
                r"p{0.25\textwidth}p{0.12\textwidth}p{0.40\textwidth}p{0.14\textwidth}",
                math_cols={0, 2},
            )
        )

    lines.append(r"\subsection{Run Index (Completed Runs)}")
    run_rows = []
    total_hrs = 0.0
    for rec in records:
        ev = rec["event"]
        var = rec["variant"]
        hrs = rec["wall_hours"]
        total_hrs += hrs
        keff_str = fmt_num(rec["qty"]["k_eff"]["selected"], 2) if "k_eff" in rec["qty"] else "---"
        g = rec["grid"]
        grid_str = (
            f"({g['vegas_resolution_phi']:g},{g['vegas_resolution_theta']:g},{g['vegas_resolution_t']:g})"
            if {"vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t"} <= g.keys()
            else "---"
        )
        summary_bits = []
        if "R_bubble" in rec["qty"]:
            summary_bits.append(f"R={rec['qty']['R_bubble']['selected'] / PC_CM:.3f} pc")
        if "q" in rec["qty"]:
            q_val = rec["qty"]["q"]["selected"]
            if rec.get("q_is_log"):
                summary_bits.append(f"log q={q_val:+.2f}")
            else:
                summary_bits.append(f"q={q_val:.2f}")
        if "n017" in rec["qty"]:
            summary_bits.append(f"log n017={rec['qty']['n017']['val']:.2f}")
        if "jet_duration" in rec["qty"]:
            summary_bits.append(f"tj={rec['qty']['jet_duration']['selected_sec']:.1f} s")
        run_rows.append((
            rf"\hyperref[grb:{var}:{ev}]{{GRB {tex(ev)}}}",
            var,
            grid_str,
            f"{hrs:.2f} h",
            f"{rec['nmap']:.1f}",
            keff_str,
            ", ".join(summary_bits),
        ))
    lines.append(
        compact_table(
            ("GRB", "Variant", r"Grid $(\phi,\theta,t)$", "Wall", "nmap", r"$k_{\rm eff}$", "Key summary"),
            run_rows,
            r"p{0.12\textwidth}p{0.13\textwidth}p{0.14\textwidth}r r r p{0.25\textwidth}",
            math_cols={0, 5},
            footer=(r"\textbf{Total wall-clock time}", "", "", rf"\textbf{{{total_hrs:.1f} h}}", "", "", ""),
            footer_math_cols={0, 3},
        )
    )

    if pending:
        lines.append(r"\subsection{Pending / In-Progress Tasks (Not Yet Completed Locally)}")
        p_rows = [(p["event"], p["variant"], p["status"]) for p in pending]
        lines.append(
            compact_table(
                ("GRB", "Variant", "Local status"),
                p_rows,
                r"p{0.18\textwidth}p{0.22\textwidth}p{0.50\textwidth}",
            )
        )
    lines.extend(
        render_report_issues_section(
            records,
            lambda r: rf"\hyperref[grb:{r['variant']}:{r['event']}]{{GRB {tex(r['event'])} ({tex(r['variant'])})}}",
        )
    )
    lines.append(r"\clearpage")

    # SECTION 2: Overall Trends & Comparison
    lines.extend([r"\section{Overall Trends and Cross-Model Comparison}", r"\label{sec:trends}"])
    lines.append(
        r"This section summarizes campaign-wide fit quality (\texttt{nmap}, \texttt{nmap}/$N_{\rm pts}$, median normalized residual), "
        r"effective density slope $k_{\rm eff}$, traversed forward-shock radius (cm and pc on opposite axes), "
        r"and observer time span (days and s on opposite axes), followed by global correlation heatmaps where $N \ge 3$."
    )

    delta_tbl = []
    for r in delta_rows:
        n_b = f"{r['baseline_nmap']:.1f}" if np.isfinite(r["baseline_nmap"]) else "---"
        n_p = f"{r['nmap']:.1f}"
        if spec.get("rs_points_changed"):
            delta_col = f"{int(r['dpoints_vs_baseline']):+d} pts" if np.isfinite(r["dpoints_vs_baseline"]) else "---"
        else:
            delta_col = f"{r['dnmap_vs_baseline']:+.1f}" if np.isfinite(r["dnmap_vs_baseline"]) else "---"
        k_new = f"{r['k_eff']:.2f}" if np.isfinite(r["k_eff"]) else "---"
        k_b = f"{r['baseline_k_eff']:.2f}" if np.isfinite(r["baseline_k_eff"]) else "---"
        delta_tbl.append((
            rf"\hyperref[grb:{r['variant']}:{r['event']}]{{{tex(r['event'])}}}",
            r["variant"],
            f"{int(r['included_points'])}",
            n_p,
            f"{r['nmap_per_pt']:.2f}",
            f"{r['median_abs_resid']:.2f}",
            r["baseline_variant"] or "---",
            n_b,
            delta_col,
            k_new,
            k_b,
        ))
    delta_header = r"$\Delta N_{\rm pts}$" if spec.get("rs_points_changed") else r"$\Delta$nmap"
    lines.append(r"\subsection{Comparison Against Matched Baseline}")
    lines.append(
        compact_table(
            ("Event", "Variant", r"$N_{\rm pts}$", "nmap", r"nmap/$N$", r"med$|r|/\sigma$", "Baseline", "nmap(B)", delta_header, r"$k_{\rm eff}$", r"$k_B$"),
            delta_tbl,
            r"l l r r r r l r r r r",
            math_cols={0},
        )
    )

    for var, crows in corr_by_variant.items():
        if not crows:
            continue
        lines.append(rf"\subsection{{Strongest Cross-Event Correlations in \texttt{{{tex(var)}}} (N = {len(by_variant[var])})}}")
        top_corr = []
        seen_pairs: set[tuple[str, str]] = set()
        q_is_log = any(r.get("q_is_log", False) for r in by_variant[var])
        for cr in crows:
            pair = tuple(sorted((cr["x_param"], cr["y_param"])))
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            ps = float(cr["spearman_p"])
            sig = "**" if ps < 0.01 else ("*" if ps < 0.05 else "")
            sx = param_display("q_log" if (cr["x_param"] == "q" and q_is_log) else cr["x_param"])[0]
            sy = param_display("q_log" if (cr["y_param"] == "q" and q_is_log) else cr["y_param"])[0]
            top_corr.append((
                sx, sy, str(cr["n"]),
                f"{float(cr['pearson_r']):+.3f} ({float(cr['pearson_p']):.2g})",
                f"{float(cr['spearman_rho']):+.3f} ({ps:.2g}){sig}",
            ))
            if len(top_corr) >= 14:
                break
        lines.append(
            compact_table(
                ("Param X", "Param Y", "N", "Pearson r (p)", r"Spearman $\rho$ (p)"),
                top_corr,
                r"llrrr",
                math_cols={0, 1},
            )
        )
    lines.append(r"\clearpage")

    overview_figs = [
        (analysis_root / "overview" / "nmap_comparison.pdf", r"Campaign fit quality overview versus matched baseline runs."),
        (analysis_root / "overview" / "effective_k_comparison.pdf", r"Effective CSM density slope $k_{\rm eff}$ ($n \propto r^{-k_{\rm eff}}$) across campaign runs."),
        (analysis_root / "overview" / "radius_comparison.pdf", r"Traversed blast-wave radius spans $[R_{\rm lc,min}, R_{\rm lc,max}]$ (and $R_{\rm bubble}$/$R_{\rm eq}$ where applicable) shown in cm and pc on opposite axes."),
        (analysis_root / "overview" / "time_vs_radius_comparison.pdf", r"Observed light-curve time span (days and s on opposite axes) versus maximum shock radius (cm and pc on opposite axes)."),
    ]
    for var in by_variant:
        overview_figs.append((
            analysis_root / var / "correlation_heatmap_spearman.pdf",
            rf"\texttt{{{tex(var)}}}: Spearman rank correlation matrix across $N = {len(by_variant[var])}$ events ($*p < 0.05$, $**p < 0.01$).",
        ))
        overview_figs.append((
            analysis_root / var / "correlation_heatmap_pearson.pdf",
            rf"\texttt{{{tex(var)}}}: Pearson linear correlation matrix across $N = {len(by_variant[var])}$ events ($*p < 0.05$, $**p < 0.01$).",
        ))
    for fig_path, caption in overview_figs:
        if not fig_path.exists():
            continue
        rpath = rel_posix(fig_path, reports_dir)
        lines.extend([
            r"\begin{center}",
            rf"\includegraphics[width=0.96\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rpath)}}}",
            rf"\par\vspace{{0.25cm}}\small\textit{{{caption}}}",
            r"\end{center}",
            r"\clearpage",
        ])

    # SECTION 3: Per-Burst Sections
    lines.extend([r"\section{Gamma-ray Bursts}", r"\label{sec:bursts}"])
    burst_figure_specs = [
        ("light_curve.pdf", "Observed photometry overlaid with the highest saved cold-chain posterior light curve."),
        ("residuals.pdf", "Normalized fit residuals (observed minus model divided by quoted error)."),
        ("frequencies.pdf", r"VegasAfterglow EATS-weighted characteristic break frequencies ($\nu_a$, $\nu_m$, $\nu_c$) and spectral index versus observer time (days bottom / s top)."),
        ("radius_vs_observer_time.pdf", "Selected line-of-sight blast-wave radius versus observer time over the data span."),
        ("walker_density_profiles.pdf", "Terminal cold-walker density profiles over the traversed light-curve radius range (cm bottom / pc top)."),
        ("walker_effective_k.pdf", r"Local density slope $k(r)$ and terminal-walker effective $k_{\rm eff}$ distribution."),
        ("anisotropy_density_profiles.pdf", "Anisotropic spheroidal wall density profiles along the pole, jet core edge, and equator (cm bottom / pc top)."),
        ("corner_medium.pdf", "Posterior corner plot for the CSM / wall medium parameters (title shows best +/- std)."),
        ("corner_core.pdf", "Posterior corner plot for the core jet and medium parameters (title shows best +/- std)."),
    ]

    for rec in records:
        ev = rec["event"]
        var = rec["variant"]
        label_suffix = f" ({var})" if len(spec["variants"]) > 1 else ""
        lines.extend([
            rf"\subsection{{GRB {tex(ev)}{tex(label_suffix)}}}",
            rf"\label{{grb:{var}:{ev}}}",
            rf"\markright{{GRB {tex(ev)}{tex(label_suffix)}}}",
        ])
        diag = rec["diag"]
        ek_sel = (diag.get("effective_k_over_light_curve") or {}).get("selected") or {}
        g = rec["grid"]
        grid_str = (
            f"phi={g['vegas_resolution_phi']:g}, theta={g['vegas_resolution_theta']:g}, t={g['vegas_resolution_t']:g}"
            if {"vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t"} <= g.keys()
            else "---"
        )
        quick_rows = [
            ("Event / Variant", f"{ev} / {var}"),
            ("Redshift z", f"{rec['qty']['z']['val']:.4f}" if np.isfinite(rec["qty"]["z"]["val"]) else "---"),
            ("Grid resolution", grid_str),
            ("Included data points", f"{rec['included_points']} ({diag.get('finite_error_points', rec['included_points'])} finite-error)"),
            ("Observer time range", f"{diag['observer_time_min_days']:.4g} to {diag['observer_time_max_days']:.4g} days ({diag['observer_time_min_days']*SEC_PER_DAY:.3g} to {diag['observer_time_max_days']*SEC_PER_DAY:.3g} s)"),
            ("Shock radius range", (
                f"{rec['qty']['R_lc_min']['val']:.3e} to {rec['qty']['R_lc_max']['val']:.3e} cm "
                f"({rec['qty']['R_lc_min']['val']/PC_CM:.4f} to {rec['qty']['R_lc_max']['val']/PC_CM:.4f} pc)"
                if (np.isfinite(rec["qty"]["R_lc_min"]["val"]) and np.isfinite(rec["qty"]["R_lc_max"]["val"]))
                else "unavailable (selected radius track empty)"
            )),
            ("nmap / Runtime / Host", f"{rec['nmap']:.2f} / {rec['wall_hours']:.2f} h / {rec['host']}"),
        ]
        if ek_sel:
            quick_rows.append((r"Selected $k_{\rm eff}$", f"{ek_sel['k_eff_loglog_fit']:+.3f} (OLS), {ek_sel['k_eff_endpoint']:+.3f} (endpoint)"))
        if "R_bubble" in rec["qty"]:
            rb_cm = rec["qty"]["R_bubble"]["selected"]
            quick_rows.append((r"Selected $R_{\rm bubble}$", f"{rb_cm:.3e} cm ({rb_cm/PC_CM:.4f} pc)"))
        if "q" in rec["qty"]:
            q_sel = rec["qty"]["q"]["selected"]
            if rec.get("q_is_log"):
                q_phys = 10.0 ** q_sel
                req_cm = rec["qty"]["R_bubble"]["selected"] / q_phys
                quick_rows.append((r"Selected $\log_{10} q$ and $R_{\rm eq}$", f"log10(q) = {q_sel:+.3f} (q={q_phys:.3f}), R_eq = {req_cm:.3e} cm ({req_cm/PC_CM:.4f} pc)"))
            else:
                req_cm = rec["qty"]["R_bubble"]["selected"] / max(1e-6, q_sel)
                quick_rows.append((r"Selected $q$ and $R_{\rm eq}$", f"q = {q_sel:.3f}, R_eq = {req_cm:.3e} cm ({req_cm/PC_CM:.4f} pc)"))
        if "jet_duration" in rec["qty"]:
            jd_sec = rec["qty"]["jet_duration"]["selected_sec"]
            quick_rows.append((r"Selected $t_j$ (RS duration)", f"{jd_sec:.3g} s ({jd_sec / SEC_PER_DAY:.3e} days)"))
        pi = rec.get("plot_issues") or {}
        quick_rows.append((
            "Errors / Warnings",
            f"{int(pi.get('error_count', 0))} error(s), {int(pi.get('warning_count', 0))} warning(s)",
        ))
        lines.append(compact_table(("Diagnostic item", "Value"), quick_rows, r"p{0.30\textwidth}p{0.64\textwidth}", math_cols={0}))
        lines.extend(render_burst_issues_block(rec))
        lines.append(r"\clearpage")

        for fname, caption in burst_figure_specs:
            fig_path = rec["run_dir"] / "plots" / fname
            if not fig_path.exists():
                continue
            rpath = rel_posix(fig_path, reports_dir)
            lines.extend([
                r"\begin{center}",
                rf"\includegraphics[width=0.96\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rpath)}}}",
                rf"\par\vspace{{0.25cm}}\small\textit{{GRB {tex(ev)}{tex(label_suffix)}: {caption}}}",
                r"\end{center}",
                r"\clearpage",
            ])

        lines.append(rf"\subsubsection{{Fitted Parameters (GRB {tex(ev)}{tex(label_suffix)})}}")
        lines.extend([
            r"\begin{center}",
            r"\begin{longtable}{p{0.18\textwidth}p{0.28\textwidth}lrrrrr}",
            r"\toprule",
            r"Symbol & Physical quantity & Scale & Best & Median & $+68\%$ & $-68\%$ & STD \\ \midrule",
            r"\endfirsthead",
            r"\toprule",
            r"Symbol & Physical quantity & Scale & Best & Median & $+68\%$ & $-68\%$ & STD \\ \midrule",
            r"\endhead",
        ])
        with (rec["run_dir"] / "plots" / "posterior_parameters.csv").open("r", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                name = row["name"]
                scale = row["scale"].replace("ScaleType.", "").lower()
                sym, desc = param_display(name, row["scale"])
                best_v = float(row["selected_sample"])
                med_v = float(row["median"])
                q16_v = float(row["q16"])
                q84_v = float(row["q84"])
                std_v = float(row["std"])
                lines.append(
                    f"{sym} & {desc} & {tex(scale)} & {fmt_num(best_v)} & {fmt_num(med_v)} & "
                    f"+{fmt_num(q84_v - med_v)} & -{fmt_num(med_v - q16_v)} & {fmt_num(std_v)} \\\\"
                )
        lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])

        if rec["case_dir"] is not None and (rec["case_dir"] / "model.toml").exists():
            cfg = tomllib.loads((rec["case_dir"] / "model.toml").read_text(encoding="utf-8"))
            _, fixed_list = extract_priors_and_fixed(cfg)
            lines.append(rf"\subsubsection{{Fixed Parameters (GRB {tex(ev)}{tex(label_suffix)})}}")
            fixed_rows = [
                (param_display(name, sc)[0], param_display(name, sc)[1], sc, val)
                for name, sc, val in fixed_list
            ]
            lines.append(
                compact_table(
                    ("Symbol", "Physical quantity", "Scale", "Fixed value"),
                    fixed_rows,
                    r"p{0.18\textwidth}p{0.44\textwidth}p{0.14\textwidth}r",
                    math_cols={0, 1, 3},
                )
            )
        lines.append(r"\clearpage")

    # SECTION 4: Cross-Event Correlation Plots
    lines.extend([r"\section{Cross-Event Parameter Correlation Plots}", r"\label{sec:corr}"])
    for var, vrecs in by_variant.items():
        if len(vrecs) < 3:
            lines.append(
                rf"\subsection{{\texttt{{{tex(var)}}}}}"
                "\n"
                rf"\emph{{Only {len(vrecs)} completed run(s) available locally; cross-event correlation plots require at least $N = 3$ completed bursts.}}"
                "\n"
            )
            continue
        q_is_log = any(r.get("q_is_log", False) for r in vrecs)
        lines.append(
            rf"Cross-event correlations for \texttt{{{tex(var)}}} across {len(vrecs)} completed bursts (4 panels per page). "
            r"Distance/radius axes display \textbf{cm} and \textbf{pc} on opposite axes; "
            r"time axes display \textbf{days} and \textbf{seconds} on opposite axes."
        )
        pages_dir = analysis_root / var / "corr_pages"
        for xp in spec["x_params"][var]:
            pages = sort_corr_pages(pages_dir, xp)
            if not pages:
                continue
            sym, desc = param_display("q_log" if (xp == "q" and q_is_log) else xp)
            lines.append(rf"\subsection{{\texttt{{{tex(var)}}}: Correlations for {sym} ({desc})}}")
            for pidx, page_path in enumerate(pages, 1):
                rpath = rel_posix(page_path, reports_dir)
                lines.extend([
                    r"\begin{center}",
                    rf"\includegraphics[width=0.98\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rpath)}}}",
                    rf"\par\vspace{{0.2cm}}\small\textit{{\texttt{{{tex(var)}}}: cross-event correlations for {sym} (page {pidx}/{len(pages)}).}}",
                    r"\end{center}",
                    r"\clearpage",
                ])

    lines.append(r"\end{document}")
    return "\n".join(lines) + "\n"


def compile_pdflatex_checked(tex_path_in: Path, pdflatex_exe: str) -> tuple[Path, list[str]]:
    """Compile LaTeX twice, inspect log for undefined refs/errors, then remove temp aux files."""
    cwd = tex_path_in.parent
    for pass_idx in range(2):
        proc = subprocess.run(
            [pdflatex_exe, "-interaction=nonstopmode", "-halt-on-error", tex_path_in.name],
            cwd=cwd,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            log_path = tex_path_in.with_suffix(".log")
            tail = log_path.read_text(encoding="utf-8", errors="ignore")[-2500:] if log_path.exists() else proc.stdout[-2500:]
            raise RuntimeError(f"pdflatex pass {pass_idx + 1} failed for {tex_path_in.name}:\n{tail}")

    log_path = tex_path_in.with_suffix(".log")
    warnings: list[str] = []
    if log_path.exists():
        log_txt = log_path.read_text(encoding="utf-8", errors="ignore")
        for line in log_txt.splitlines():
            if any(k in line for k in ("Undefined reference", "multiply defined", "File `", "No file ")):
                if "File `" in line and "not found" not in line:
                    continue
                if "No file " in line and ".aux" in line:
                    continue
                warnings.append(line.strip())
    for ext in (".aux", ".log", ".out"):
        aux = tex_path_in.with_suffix(ext)
        if aux.exists():
            aux.unlink()

    pdf_path = tex_path_in.with_suffix(".pdf")
    if not pdf_path.exists() or pdf_path.stat().st_size == 0:
        raise RuntimeError(f"Expected PDF missing or empty: {pdf_path}")
    return pdf_path, warnings


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--campaigns",
        nargs="+",
        default=DEFAULT_CAMPAIGNS,
        help="Campaign directory names to report on.",
    )
    parser.add_argument("--no-compile", action="store_true", help="Write .tex and plots without running pdflatex.")
    args = parser.parse_args()

    pdflatex_exe = shutil.which("pdflatex")
    if not args.no_compile and pdflatex_exe is None:
        raise RuntimeError("pdflatex not found on PATH.")

    reports_dir = _REPO_ROOT / "results" / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)
    baselines = load_baseline_map(_REPO_ROOT)

    for cname in args.campaigns:
        if cname == "sycamore_050525A_conv_vegas208":
            print(f"SKIP {cname} (explicitly excluded)")
            continue
        if cname not in CAMPAIGN_SPECS:
            raise ValueError(f"Unknown campaign: {cname}")
        spec = CAMPAIGN_SPECS[cname]
        completed, pending = load_campaign_tasks(_REPO_ROOT, cname, spec)
        if not completed:
            print(f"SKIP {cname}: 0/{len(pending)} completed runs found locally.")
            continue

        analysis_root = _REPO_ROOT / "results" / cname / "analysis"
        analysis_root.mkdir(parents=True, exist_ok=True)
        write_summary_csv(completed, analysis_root / "summary.csv")
        delta_rows = make_overview_plots(cname, spec, completed, baselines, analysis_root / "overview")

        by_variant: dict[str, list[dict]] = {}
        for r in completed:
            by_variant.setdefault(r["variant"], []).append(r)

        corr_by_variant: dict[str, list[dict]] = {}
        for var, vrecs in by_variant.items():
            if len(vrecs) >= 3:
                corr_by_variant[var] = make_variant_correlations(
                    vrecs, var, spec["x_params"][var], analysis_root / var
                )

        tex_path_out = reports_dir / f"{cname}_report.tex"
        tex_source = build_campaign_tex(
            cname, spec, completed, pending, delta_rows, corr_by_variant, analysis_root, reports_dir
        )
        with tex_path_out.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(tex_source)
        print(f"WROTE {tex_path_out} ({len(completed)}/{len(completed) + len(pending)} completed)", flush=True)

        if not args.no_compile:
            pdf_out, warns = compile_pdflatex_checked(tex_path_out, pdflatex_exe)
            print(f"COMPILED {pdf_out} ({pdf_out.stat().st_size / (1024 * 1024):.2f} MB, warnings={len(warns)})", flush=True)
            for w in warns[:10]:
                print(f"  WARN: {w}", flush=True)


if __name__ == "__main__":
    main()
