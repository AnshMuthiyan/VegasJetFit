#!/usr/bin/env python3
"""Build four curated best-of-category PDF reports across all completed Sycamore VegasAfterglow 2.0.8 runs.

Reports (written to results/reports/):
    best_powerlaw_report.pdf       Power-Law CSM (most advanced completed run per burst)
    best_wall_fixed_q_report.pdf   Spherical Wall, fixed q = 1 (includes both non-spreading & spreading if complete)
    best_wall_free_q_report.pdf    Spheroidal Wall, free q (prefers wave_v2 > 160131A > free_q_log > free_q)
    best_reverse_shock_report.pdf  Reverse Shocks (most advanced wall_rs and powerlaw_rs per burst/spreading)

Omits residuals.pdf and walker_effective_k.pdf from every per-burst section per user request.
"""

from __future__ import annotations

import argparse
import copy
import csv
from datetime import UTC, datetime
import math
from pathlib import Path
import shutil
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_burst_inventory_html import (
    MAIN_11_GRBS,
    _collect_runs,
)
from campaigns.sycamore_3model_vegas208 import build_campaign_reports as bcr
from campaigns.sycamore_3model_vegas208.analyze_sycamore_campaign import (
    PC_CM,
    SEC_PER_DAY,
    add_radius_dual_axis,
    add_time_dual_axis,
)
from campaigns.sycamore_3model_vegas208.build_sycamore_pdf_reports import (
    compact_table,
    fmt_num,
    sort_corr_pages,
    tex,
    tex_path,
)

# Extend parameter metadata with wave-v2 parameters.
bcr.PARAMETER_META["n_inside"] = (r"$\log_{10} n_{\rm inside}$", r"Inner bubble floor density [cm$^{-3}$]")
bcr.PARAMETER_META["lateral_spreading"] = ("Lateral spreading", "VegasAfterglow lateral jet expansion")
bcr.VARIANT_TITLES.update({
    "best_pl": "Best Power-Law CSM",
    "best_wall_q1": "Best Spherical Wall (q = 1)",
    "best_wall_fq": "Best Spheroidal Wall (free q)",
    "best_rs_wall": "Best Wall + Reverse Shock (q = 1)",
    "best_rs_pl": "Best Power-Law + Reverse Shock",
})

# Strictly omitted plots in every per-burst section.
EXCLUDED_PLOTS = {"residuals.pdf", "walker_effective_k.pdf"}

BURST_FIGURE_SPECS = [
    ("light_curve.pdf", "Observed photometry overlaid with the highest saved cold-chain posterior light curve."),
    ("frequencies.pdf", r"VegasAfterglow EATS-weighted characteristic break frequencies ($\nu_a$, $\nu_m$, $\nu_c$) and spectral index versus observer time (days bottom / s top)."),
    ("radius_vs_observer_time.pdf", "Selected line-of-sight blast-wave radius versus observer time over the data span."),
    ("walker_density_profiles.pdf", "Terminal cold-walker density profiles over the traversed light-curve radius range (cm bottom / pc top)."),
    ("anisotropy_density_profiles.pdf", "Anisotropic spheroidal wall density profiles along the pole, jet core edge, and equator (cm bottom / pc top)."),
    ("corner_medium.pdf", "Posterior corner plot for the CSM / wall medium parameters (title shows best +/- std)."),
    ("corner_core.pdf", "Posterior corner plot for the core jet and medium parameters (title shows best +/- std)."),
]

# Advancement rank (higher = more advanced).
CAMP_RANK_PL = {
    "sycamore_3model_vegas208": 1,
    "sycamore_powerlaw_mb_vegas208": 2,
}
CAMP_RANK_WALL_Q1 = {
    "sycamore_3model_vegas208": 1,
    "sycamore_wall_hires_vegas208": 2,
    "sycamore_160131A_vegas208": 3,
    "sycamore_wave_v2_vegas208": 4,
    "sycamore_wave_v2_nospread_vegas208": 5,
    "sycamore_wave_v2b_nospread_vegas208": 6,
}
CAMP_RANK_FREE_Q = {
    "sycamore_free_q_vegas208": 1,
    "sycamore_free_q_log_vegas208": 2,
    "sycamore_160131A_vegas208": 3,
    "sycamore_wave_v2_vegas208": 4,
    "sycamore_wave_v2_nospread_vegas208": 5,
    "sycamore_wave_v2b_nospread_vegas208": 6,
}
CAMP_RANK_RS = {
    "sycamore_reverse_shock_vegas208": 1,
    "sycamore_wall_rs_hires_vegas208": 2,
    "sycamore_160131A_vegas208": 3,
    "sycamore_wave_v2_vegas208": 4,
    "sycamore_wave_v2_nospread_vegas208": 5,
    "sycamore_wave_v2b_nospread_vegas208": 6,
}

REPORT_SPECS = [
    {
        "key": "best_powerlaw",
        "title": "Best-of-Category Report: Power-Law CSM",
        "purpose": (
            "Consolidated VegasAfterglow 2.0.8 power-law CSM report containing the most advanced "
            "completed run for each of the 15 GRBs (preferring powerlaw_mb with expanded Meeting Book "
            "bounds/grids over baseline 3model/powerlaw; both non-spreading and spreading versions "
            "included whenever both are complete). Residuals and effective-k radius-range pages are "
            "omitted per report specification."
        ),
        "x_params": {"best_pl": ["n017", "k"]},
        "corr_groups": [("best_pl", "Power-Law CSM")],
    },
    {
        "key": "best_wall_fixed_q",
        "title": "Best-of-Category Report: Spherical Wall (Fixed q = 1)",
        "purpose": (
            "Consolidated VegasAfterglow 2.0.8 spherical wind-bubble wall report (q = 1 fixed, CCM89) "
            "keeping the most advanced completed run per (burst, spreading) pair across wave_v2, "
            "160131A, wall_hires, and baseline 3model/wall (excluding 050525A convergence checks and "
            "wall_trotter_dust). Bursts with both non-spreading and spreading completions (050525A, "
            "080319B, 130612A) include both runs. Residuals and effective-k radius-range pages are omitted."
        ),
        "x_params": {"best_wall_q1": ["R_bubble", "n_bubble", "omega", "k_eff"]},
        "corr_groups": [("best_wall_q1", "Spherical Wall (q = 1)")],
    },
    {
        "key": "best_wall_free_q",
        "title": "Best-of-Category Report: Spheroidal Wall (Free q)",
        "purpose": (
            "Consolidated VegasAfterglow 2.0.8 anisotropic spheroidal wall report (free axis ratio q, CCM89) "
            "keeping the most advanced completed run per (burst, spreading) pair (preferring wave_v2 > "
            "160131A > free_q_log > free_q). GRB 131030A currently only has a completed linear-q run "
            "(converted onto log10 q for cross-event correlations; native linear scale shown in its table). "
            "Residuals and effective-k radius-range pages are omitted."
        ),
        "x_params": {"best_wall_fq": ["R_bubble", "q", "n_bubble", "omega", "k_eff"]},
        "corr_groups": [("best_wall_fq", "Spheroidal Wall (free q)")],
    },
    {
        "key": "best_reverse_shock",
        "title": "Best-of-Category Report: Reverse Shocks (Wall & Power-Law)",
        "purpose": (
            "Consolidated VegasAfterglow 2.0.8 reverse-shock report (all previously excluded early data "
            "points turned ON) keeping the most advanced completed wall_rs and powerlaw_rs runs per "
            "(burst, spreading) pair (preferring wave_v2 > 160131A > wall_rs_hires > reverse_shock). "
            "Residuals and effective-k radius-range pages are omitted."
        ),
        "x_params": {
            "best_rs_wall": ["R_bubble", "n_bubble", "omega", "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p"],
            "best_rs_pl": ["n017", "k", "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p"],
        },
        "corr_groups": [
            ("best_rs_wall", "Wall + Reverse Shock (q = 1)"),
            ("best_rs_pl", "Power-Law + Reverse Shock"),
        ],
    },
]


def _event_sort_key(event: str) -> tuple[int, int, str]:
    if event in MAIN_11_GRBS:
        return (0, MAIN_11_GRBS.index(event), event)
    return (1, 999, event)


def _short_camp(camp: str) -> str:
    return camp.replace("sycamore_", "").replace("_vegas208", "")


def _select_best_by_category(all_recs: list[dict]) -> dict[str, list[dict]]:
    comp = [r for r in all_recs if r["status"] == "COMPLETE"]

    def pick_best(cands: list[dict], rank_map: dict[str, int], key_fn) -> list[dict]:
        best: dict[tuple, dict] = {}
        for r in cands:
            rk = rank_map.get(r["campaign"], 0)
            if rk == 0:
                continue
            k = key_fn(r)
            prev = best.get(k)
            score = (rk, r["nmap"] if r["nmap"] is not None else -1e30)
            if prev is None or score > (rank_map.get(prev["campaign"], 0), prev["nmap"] if prev["nmap"] is not None else -1e30):
                best[k] = r
        return list(best.values())

    pl_cands = [r for r in comp if not r["has_rs"] and not r["is_wall"]]
    wq1_cands = [
        r for r in comp
        if not r["has_rs"] and r["is_wall"] and "fixed" in r["q_mode"]
        and r["campaign"] != "sycamore_050525A_conv_vegas208"
        and r["variant"] != "wall_trotter_dust"
    ]
    fq_cands = [r for r in comp if not r["has_rs"] and r["is_wall"] and "free" in r["q_mode"]]
    rs_cands = [r for r in comp if r["has_rs"]]

    pl_sel = pick_best(pl_cands, CAMP_RANK_PL, lambda r: (r["event"], r["spreading"]))
    wq1_sel = pick_best(wq1_cands, CAMP_RANK_WALL_Q1, lambda r: (r["event"], r["spreading"]))
    fq_sel = pick_best(fq_cands, CAMP_RANK_FREE_Q, lambda r: (r["event"], r["spreading"]))
    rs_sel = pick_best(rs_cands, CAMP_RANK_RS, lambda r: (r["event"], r["is_wall"], r["spreading"]))

    pl_sel.sort(key=lambda r: (*_event_sort_key(r["event"]), int(r["spreading"])))
    wq1_sel.sort(key=lambda r: (*_event_sort_key(r["event"]), int(r["spreading"])))
    fq_sel.sort(key=lambda r: (*_event_sort_key(r["event"]), int(r["spreading"])))
    # In RS report: group main 11 first, wall_rs before powerlaw_rs within each burst, non-spread before spread
    rs_sel.sort(key=lambda r: (*_event_sort_key(r["event"]), 0 if r["is_wall"] else 1, int(r["spreading"])))

    return {
        "best_powerlaw": pl_sel,
        "best_wall_fixed_q": wq1_sel,
        "best_wall_free_q": fq_sel,
        "best_reverse_shock": rs_sel,
    }


def _enrich_record(inv_rec: dict) -> dict:
    run_dir = _REPO_ROOT / inv_rec["out_dir"]
    case_dir = _REPO_ROOT / inv_rec["case_dir"]
    rec = bcr.load_generic_record(_REPO_ROOT, run_dir, inv_rec["event"], inv_rec["variant"], case_dir)
    if rec is None:
        raise RuntimeError(f"Missing completed diagnostics for {inv_rec['out_dir']}")
    camp_s = _short_camp(inv_rec["campaign"])
    rec["campaign"] = inv_rec["campaign"]
    rec["camp_short"] = camp_s
    rec["is_wall"] = inv_rec["is_wall"]
    rec["spreading"] = inv_rec["spreading"]
    rec["free_nin"] = inv_rec["free_nin"]
    rec["has_rs"] = inv_rec["has_rs"]
    rec["q_mode"] = inv_rec["q_mode"]
    rec["run_id"] = f"{inv_rec['event']}-{camp_s}-{inv_rec['variant']}".replace("_", "-")
    rec["spread_tag"] = "Spreading ON" if inv_rec["spreading"] else "Non-Spreading"
    # Human-readable short display label for overview plots
    suffix_bits = []
    if inv_rec["has_rs"]:
        suffix_bits.append("W+RS" if inv_rec["is_wall"] else "PL+RS")
    if inv_rec["spreading"]:
        suffix_bits.append("S")
    if inv_rec["free_nin"]:
        suffix_bits.append("F")
    rec["plot_label"] = f"{inv_rec['event']}" + (f" [{','.join(suffix_bits)}]" if suffix_bits else "")
    return rec


def _dedup_for_correlations(records: list[dict], rank_map: dict[str, int]) -> list[dict]:
    """Keep at most one run per burst for correlation p-values (prefer non-spreading, then highest rank)."""
    by_ev: dict[str, dict] = {}
    for r in records:
        ev = r["event"]
        score = (int(not r["spreading"]), rank_map.get(r["campaign"], 0))
        prev = by_ev.get(ev)
        if prev is None or score > (int(not prev["spreading"]), rank_map.get(prev["campaign"], 0)):
            by_ev[ev] = r
    return list(by_ev.values())


def _clone_to_log_q(records: list[dict]) -> list[dict]:
    """Ensure every record in a free-q correlation set expresses q on log10 scale."""
    out = []
    for r in records:
        rc = copy.deepcopy(r)
        if "q" in rc["qty"] and not rc.get("q_is_log", False):
            q = rc["qty"]["q"]
            rc["qty"]["q"] = {
                "val": math.log10(max(1e-12, float(q["val"]))),
                "lo": math.log10(max(1e-12, float(q["lo"]))) if q.get("lo") is not None else float("nan"),
                "hi": math.log10(max(1e-12, float(q["hi"]))) if q.get("hi") is not None else float("nan"),
                "std": float("nan"),
                "selected": math.log10(max(1e-12, float(q["selected"]))),
            }
            rc["q_is_log"] = True
        out.append(rc)
    return out


def _bar_style(rec: dict) -> tuple[str, str]:
    """Return (color, marker) encoding spreading / wall vs PL RS."""
    if rec["has_rs"]:
        if rec["is_wall"]:
            return ("#0f766e", "o") if not rec["spreading"] else ("#115e59", "D")
        return ("#2563eb", "s") if not rec["spreading"] else ("#1d4ed8", "^")
    if rec["spreading"]:
        return "#c2410c", "D"
    if rec["free_nin"]:
        return "#7c3aed", "^"
    return "#0f766e" if rec["is_wall"] else "#2563eb", "o"


def make_category_overview_plots(report_key: str, report_title: str, records: list[dict], overview_dir: Path) -> None:
    overview_dir.mkdir(parents=True, exist_ok=True)
    n = len(records)
    labels = [r["plot_label"] for r in records]
    colors = [_bar_style(r)[0] for r in records]
    markers = [_bar_style(r)[1] for r in records]
    y_pos = np.arange(n)[::-1]
    fig_h = max(4.8, 0.44 * n + 2.2)

    # 1. nmap_comparison.pdf (nmap/N_pts and median |resid|/sigma)
    fig, axes = plt.subplots(1, 2, figsize=(15.0, fig_h), sharey=True)
    nmap_pt = np.array([r["qty"]["nmap_per_pt"]["val"] for r in records], dtype=float)
    med_r = np.array([r["median_abs_resid"] for r in records], dtype=float)
    axes[0].barh(y_pos, nmap_pt, color=colors, height=0.68, alpha=0.9)
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.5)
    axes[0].set_xlabel(r"$\mathrm{nmap} / N_{\rm pts}$", fontsize=10)
    axes[0].set_title(r"Normalized Peak Log-Posterior ($\mathrm{nmap} / N_{\rm pts}$)")
    axes[0].grid(axis="x", alpha=0.25)

    axes[1].barh(y_pos, med_r, color=colors, height=0.68, alpha=0.9)
    axes[1].axvline(0.674, color="#334155", ls="--", lw=1.1, label="Ideal Gaussian (0.674σ)")
    axes[1].set_xlabel(r"Median $|r| / \sigma$", fontsize=10)
    axes[1].set_title(r"Median Normalized Residual ($|r|/\sigma$)")
    axes[1].grid(axis="x", alpha=0.25)
    axes[1].legend(loc="best", fontsize=8)
    fig.suptitle(f"{report_title} — Fit Quality Overview (N = {n} runs)", fontsize=12.5, y=0.99)
    fig.subplots_adjust(top=0.88, wspace=0.14)
    fig.savefig(overview_dir / "nmap_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 2. effective_k_comparison.pdf (uniform log10(r) k_eff)
    fig, ax = plt.subplots(figsize=(11.5, fig_h))
    k_sel = np.array([r["qty"]["k_eff"]["selected"] if "k_eff" in r["qty"] else np.nan for r in records], dtype=float)
    k_lo = np.array([r["qty"]["k_eff"]["lo"] if "k_eff" in r["qty"] else np.nan for r in records], dtype=float)
    k_hi = np.array([r["qty"]["k_eff"]["hi"] if "k_eff" in r["qty"] else np.nan for r in records], dtype=float)
    for i, r in enumerate(records):
        if np.isfinite(k_sel[i]):
            ax.scatter([k_sel[i]], [y_pos[i]], color=colors[i], marker=markers[i], s=68, edgecolor="#111", lw=0.45, zorder=5)
        if np.isfinite(k_lo[i]) and np.isfinite(k_hi[i]):
            ax.plot([k_lo[i], k_hi[i]], [y_pos[i], y_pos[i]], color=colors[i], lw=2.8, alpha=0.55, zorder=3)
    ax.axvline(0.0, color="#64748b", ls=":", lw=1.0, label="ISM (k=0)")
    ax.axvline(2.0, color="#64748b", ls="--", lw=1.0, label="Wind (k=2)")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(labels, fontsize=8.5)
    ax.set_xlabel(r"Effective density slope $k_{\rm eff}$ ($n \propto r^{-k_{\rm eff}}$, uniform $\log_{10} r$)", fontsize=10)
    ax.set_title(f"{report_title} — Effective Density Slope $k_{{\\rm eff}}$", fontsize=12)
    ax.grid(axis="x", alpha=0.25)
    ax.legend(loc="best", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(overview_dir / "effective_k_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 3. radius_comparison.pdf (cm bottom / pc top)
    fig, axes = plt.subplots(1, 2, figsize=(16.0, fig_h))
    for i, r in enumerate(records):
        rmin = r["qty"]["R_lc_min"]["val"]
        rmax = r["qty"]["R_lc_max"]["val"]
        if np.isfinite(rmin) and np.isfinite(rmax) and rmin > 0 and rmax > 0:
            axes[0].plot([rmin, rmax], [y_pos[i], y_pos[i]], color=colors[i], lw=4.0, solid_capstyle="butt", alpha=0.85)
            axes[0].scatter([rmin, rmax], [y_pos[i], y_pos[i]], color=colors[i], s=22)
        if "R_bubble" in r["qty"] and np.isfinite(r["qty"]["R_bubble"]["selected"]):
            axes[0].scatter([r["qty"]["R_bubble"]["selected"]], [y_pos[i]], color="#b91c1c", marker="|", s=140, lw=2.0, zorder=6)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.3)
    axes[0].set_xlabel("Radius [cm]", fontsize=10)
    add_radius_dual_axis(axes[0], "x", "Radius [pc]", labelsize=9.0)
    axes[0].set_title(r"Traversed On-Axis Radius Spans (red $|$ = $R_{\rm bubble}$)", pad=22)
    axes[0].grid(axis="x", alpha=0.22, which="both")

    for i, r in enumerate(records):
        rmin = r["qty"]["R_lc_min"]["val"]
        rmax = r["qty"]["R_lc_max"]["val"]
        if np.isfinite(rmin) and np.isfinite(rmax) and rmin > 0 and rmax > 0:
            axes[1].scatter([rmin], [rmax], color=colors[i], marker=markers[i], s=60, edgecolor="#111", lw=0.45, zorder=5)
            axes[1].annotate(r["plot_label"], (rmin, rmax), xytext=(4, 3), textcoords="offset points", fontsize=6.9)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"$R_{\rm lc,min}$ [cm]", fontsize=10)
    axes[1].set_ylabel(r"$R_{\rm lc,max}$ [cm]", fontsize=10)
    add_radius_dual_axis(axes[1], "x", r"$R_{\rm lc,min}$ [pc]", labelsize=9.0)
    add_radius_dual_axis(axes[1], "y", r"$R_{\rm lc,max}$ [pc]", labelsize=9.0)
    axes[1].set_title(r"Minimum vs Maximum Shock Radius", pad=22)
    axes[1].grid(alpha=0.22, which="both")
    fig.suptitle(f"{report_title} — Blast-Wave Radius Comparison", fontsize=12.8, y=1.06)
    fig.subplots_adjust(wspace=0.36, top=0.84)
    fig.savefig(overview_dir / "radius_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 4. time_vs_radius_comparison.pdf (days/s vs cm/pc)
    fig, axes = plt.subplots(1, 2, figsize=(16.0, fig_h))
    for i, r in enumerate(records):
        tmin = r["qty"]["t_obs_min"]["val"]
        tmax = r["qty"]["t_obs_max"]["val"]
        axes[0].plot([tmin, tmax], [y_pos[i], y_pos[i]], color=colors[i], lw=4.0, solid_capstyle="butt", alpha=0.85)
        axes[0].scatter([tmin, tmax], [y_pos[i], y_pos[i]], color=colors[i], s=22)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y_pos)
    axes[0].set_yticklabels(labels, fontsize=8.3)
    axes[0].set_xlabel("Observer time [days]", fontsize=10)
    add_time_dual_axis(axes[0], "x", "Observer time [s]", labelsize=9.0)
    axes[0].set_title("Observed Light-Curve Time Span", pad=22)
    axes[0].grid(axis="x", alpha=0.22, which="both")

    for i, r in enumerate(records):
        tmax = r["qty"]["t_obs_max"]["val"]
        rmax = r["qty"]["R_lc_max"]["val"]
        if np.isfinite(tmax) and np.isfinite(rmax) and tmax > 0 and rmax > 0:
            axes[1].scatter([tmax], [rmax], color=colors[i], marker=markers[i], s=60, edgecolor="#111", lw=0.45, zorder=5)
            axes[1].annotate(r["plot_label"], (tmax, rmax), xytext=(4, 3), textcoords="offset points", fontsize=6.9)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"$t_{\rm obs,max}$ [days]", fontsize=10)
    axes[1].set_ylabel(r"$R_{\rm lc,max}$ [cm]", fontsize=10)
    add_time_dual_axis(axes[1], "x", r"$t_{\rm obs,max}$ [s]", labelsize=9.0)
    add_radius_dual_axis(axes[1], "y", r"$R_{\rm lc,max}$ [pc]", labelsize=9.0)
    axes[1].set_title("End Observer Time vs Maximum Shock Radius", pad=22)
    axes[1].grid(alpha=0.22, which="both")
    fig.suptitle(f"{report_title} — Observer Time vs Shock Radius", fontsize=12.8, y=1.06)
    fig.subplots_adjust(wspace=0.35, top=0.84)
    fig.savefig(overview_dir / "time_vs_radius_comparison.pdf", bbox_inches="tight")
    plt.close(fig)


def build_tex(
    spec: dict,
    records: list[dict],
    corr_by_group: dict[str, tuple[list[dict], int]],
    analysis_root: Path,
    reports_dir: Path,
) -> str:
    generated_date = datetime.now(UTC).strftime("%Y-%m-%d")
    n_bursts = len({r["event"] for r in records})
    n_runs = len(records)
    header_left = rf"\shortstack[l]{{\tiny\texttt{{{tex(spec['key'])}}}\\[-1pt]\scriptsize {generated_date} UTC}}"

    # Quick navigation links
    nav_links = []
    for r in records:
        tag = f"GRB {tex(r['event'])}"
        extras = []
        if r["has_rs"]:
            extras.append("W+RS" if r["is_wall"] else "PL+RS")
        if r["spreading"]:
            extras.append("spread")
        elif any(x["event"] == r["event"] and x["is_wall"] == r["is_wall"] and x["spreading"] for x in records):
            extras.append("non-spread")
        if extras:
            tag += f" ({', '.join(extras)})"
        nav_links.append(rf"\hyperref[grb:{tex(r['run_id'])}]{{{tag}}}")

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
        rf"\lhead{{{header_left}}}",
        r"\rhead{\nouppercase{\rightmark}}",
        r"\cfoot{\thepage}",
        r"\begin{document}",
        rf"\title{{{tex(spec['title'])}}}",
        rf"\date{{Generated {generated_date} UTC}}",
        r"\maketitle",
        rf"\noindent\textbf{{Report:}} \texttt{{{tex(spec['key'])}}} \quad\textbf{{Solver:}} VegasAfterglow 2.0.8 \quad\textbf{{Coverage:}} {n_bursts} GRBs, {n_runs} runs\\",
        r"\begin{abstract}",
        tex(spec["purpose"]),
        r"\end{abstract}",
        r"\noindent\textbf{Sections:} "
        r"\hyperref[sec:index]{1. Selection \& Run Index} \quad "
        r"\hyperref[sec:issues]{Errors \& Warnings} \quad "
        r"\hyperref[sec:trends]{2. Overall Trends} \quad "
        r"\hyperref[sec:bursts]{3. Gamma-ray Bursts} \quad "
        r"\hyperref[sec:corr]{4. Cross-Event Correlations}\\",
        r"\vspace{0.2cm}",
        r"\noindent\textbf{Included runs:} " + r"\quad\allowbreak{} ".join(nav_links),
        r"\clearpage",
    ]

    # SECTION 1: Run Index
    lines.extend([r"\section{Selection Summary and Run Index}", r"\label{sec:index}"])
    lines.append(
        r"Main 11 bursts (\texttt{050525A}--\texttt{221009A}, including \texttt{160131A}) appear first, "
        r"followed by the additional 4 bursts where completed. Only the most advanced completed run is "
        r"selected per burst; whenever both a non-spreading and a lateral-spreading run are complete, "
        r"\textbf{both} are included. \texttt{residuals.pdf} and \texttt{walker\_effective\_k.pdf} are intentionally omitted."
    )

    idx_rows = []
    for r in records:
        g = r["grid"]
        grid_str = (
            f"({g['vegas_resolution_phi']:g},{g['vegas_resolution_theta']:g},{g['vegas_resolution_t']:g})"
            if {"vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t"} <= g.keys()
            else "---"
        )
        flags = []
        if r["spreading"]:
            flags.append("Spread")
        if r["free_nin"]:
            flags.append("Free n_in")
        if r["has_rs"]:
            flags.append("RS")
        flag_str = ", ".join(flags) if flags else "base"
        keff_str = fmt_num(r["qty"]["k_eff"]["selected"], 2) if "k_eff" in r["qty"] else "---"
        summary_bits = []
        if "R_bubble" in r["qty"]:
            summary_bits.append(f"R={r['qty']['R_bubble']['selected']/PC_CM:.3f} pc")
        if "q" in r["qty"]:
            q_sel = r["qty"]["q"]["selected"]
            summary_bits.append(f"log q={q_sel:+.2f}" if r.get("q_is_log") else f"q={q_sel:.2f}")
        if "n_inside" in r["post"]:
            summary_bits.append(f"log nin={r['post']['n_inside']['selected']:.2f}")
        if "n017" in r["qty"] and "R_bubble" not in r["qty"]:
            summary_bits.append(f"log n017={r['qty']['n017']['val']:.2f}")
        if "k" in r["qty"] and "R_bubble" not in r["qty"]:
            summary_bits.append(f"k={r['qty']['k']['val']:.2f}")
        if "jet_duration" in r["qty"]:
            summary_bits.append(f"tj={r['qty']['jet_duration']['selected_sec']:.1f} s")
        idx_rows.append((
            rf"\hyperref[grb:{tex(r['run_id'])}]{{GRB {tex(r['event'])}}}",
            f"{r['camp_short']}/{r['variant']}",
            flag_str,
            grid_str,
            f"{r['included_points']}",
            f"{r['nmap']:.1f}",
            keff_str,
            ", ".join(summary_bits),
        ))
    lines.append(
        compact_table(
            ("GRB", "Source Campaign / Variant", "Flags", r"Grid $(\phi,\theta,t)$", r"$N_{\rm pts}$", "nmap", r"$k_{\rm eff}$", "Best-fit CSM"),
            idx_rows,
            r"p{0.11\textwidth}p{0.21\textwidth}p{0.10\textwidth}p{0.12\textwidth}r r r p{0.21\textwidth}",
            math_cols={0, 4, 6},
        )
    )
    lines.extend(
        bcr.render_report_issues_section(
            records,
            lambda r: rf"\hyperref[grb:{tex(r['run_id'])}]{{GRB {tex(r['event'])} ({tex(r['variant'])})}}",
        )
    )
    lines.append(r"\clearpage")

    # SECTION 2: Overall Trends
    lines.extend([r"\section{Overall Trends}", r"\label{sec:trends}"])
    overview_figs = [
        (analysis_root / "overview" / "nmap_comparison.pdf", r"Normalized peak log-posterior ($\mathrm{nmap}/N_{\rm pts}$) and median absolute normalized residual ($|r|/\sigma$). Orange/dark-teal markers indicate lateral spreading ON; purple indicates free $n_{\rm inside}$."),
        (analysis_root / "overview" / "effective_k_comparison.pdf", r"Effective CSM density slope $k_{\rm eff}$ ($n \propto r^{-k_{\rm eff}}$) sampled uniformly in $\log_{10} r$ across the light-curve radius range."),
        (analysis_root / "overview" / "radius_comparison.pdf", r"Traversed line-of-sight blast-wave radius spans $[R_{\rm lc,min}, R_{\rm lc,max}]$ in cm (bottom) and pc (top)."),
        (analysis_root / "overview" / "time_vs_radius_comparison.pdf", r"Observed light-curve time span (days/s) versus maximum forward-shock radius (cm/pc)."),
    ]
    for grp_key, grp_label in spec["corr_groups"]:
        crows, n_ev = corr_by_group.get(grp_key, ([], 0))
        if n_ev >= 3:
            overview_figs.append((
                analysis_root / grp_key / "correlation_heatmap_spearman.pdf",
                rf"{tex(grp_label)}: Spearman rank correlation matrix across $N = {n_ev}$ unique bursts (one most-advanced run per burst, non-spreading preferred; $*p < 0.05$, $**p < 0.01$).",
            ))
            overview_figs.append((
                analysis_root / grp_key / "correlation_heatmap_pearson.pdf",
                rf"{tex(grp_label)}: Pearson linear correlation matrix across $N = {n_ev}$ unique bursts ($*p < 0.05$, $**p < 0.01$).",
            ))
    for fig_path, caption in overview_figs:
        if not fig_path.exists():
            continue
        rpath = bcr.rel_posix(fig_path, reports_dir)
        lines.extend([
            r"\begin{center}",
            rf"\includegraphics[width=0.96\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rpath)}}}",
            rf"\par\vspace{{0.25cm}}\small\textit{{{caption}}}",
            r"\end{center}",
            r"\clearpage",
        ])

    # SECTION 3: Per-Burst Sections (STRICTLY omitting residuals.pdf and walker_effective_k.pdf)
    lines.extend([r"\section{Gamma-ray Bursts}", r"\label{sec:bursts}"])
    for r in records:
        ev = r["event"]
        run_id = r["run_id"]
        sub_tag = f" ({r['camp_short']}/{r['variant']}"
        if r["spreading"]:
            sub_tag += ", Spreading ON"
        elif any(x["event"] == ev and x["is_wall"] == r["is_wall"] and x["spreading"] for x in records):
            sub_tag += ", Non-Spreading"
        if r["free_nin"]:
            sub_tag += ", Free n_inside"
        sub_tag += ")"

        lines.extend([
            rf"\subsection{{GRB {tex(ev)}{tex(sub_tag)}}}",
            rf"\label{{grb:{tex(run_id)}}}",
            rf"\markright{{GRB {tex(ev)} ({tex(r['variant'])})}}",
        ])

        diag = r["diag"]
        ek_sel = (diag.get("effective_k_over_light_curve") or {}).get("selected") or {}
        g = r["grid"]
        grid_str = (
            f"phi={g['vegas_resolution_phi']:g}, theta={g['vegas_resolution_theta']:g}, t={g['vegas_resolution_t']:g}"
            if {"vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t"} <= g.keys()
            else "---"
        )
        quick_rows = [
            ("Source campaign / variant", f"{r['campaign']} / {r['variant']}"),
            ("Redshift z", f"{r['qty']['z']['val']:.4f}" if np.isfinite(r["qty"]["z"]["val"]) else "---"),
            ("Physics flags", f"spreading={'ON' if r['spreading'] else 'OFF'}, free n_inside={'ON' if r['free_nin'] else 'OFF'}, RS={'ON' if r['has_rs'] else 'OFF'}"),
            ("Grid resolution", grid_str),
            ("Included data points", f"{r['included_points']} ({diag.get('finite_error_points', r['included_points'])} finite-error)"),
            ("Observer time range", f"{diag['observer_time_min_days']:.4g} to {diag['observer_time_max_days']:.4g} days ({diag['observer_time_min_days']*SEC_PER_DAY:.3g} to {diag['observer_time_max_days']*SEC_PER_DAY:.3g} s)"),
            ("Shock radius range", (
                f"{r['qty']['R_lc_min']['val']:.3e} to {r['qty']['R_lc_max']['val']:.3e} cm "
                f"({r['qty']['R_lc_min']['val']/PC_CM:.4f} to {r['qty']['R_lc_max']['val']/PC_CM:.4f} pc)"
                if (np.isfinite(r["qty"]["R_lc_min"]["val"]) and np.isfinite(r["qty"]["R_lc_max"]["val"]))
                else "unavailable"
            )),
            ("nmap / Runtime / Host", f"{r['nmap']:.2f} / {r['wall_hours']:.2f} h / {r['host']}"),
        ]
        if ek_sel:
            quick_rows.append((r"Selected $k_{\rm eff}$ (uniform $\log_{10} r$)", f"{ek_sel['k_eff_loglog_fit']:+.3f} (OLS), {ek_sel['k_eff_endpoint']:+.3f} (endpoint)"))
        if "R_bubble" in r["qty"]:
            rb_cm = r["qty"]["R_bubble"]["selected"]
            quick_rows.append((r"Selected $R_{\rm bubble}$", f"{rb_cm:.3e} cm ({rb_cm/PC_CM:.4f} pc)"))
        if "n_inside" in r["post"]:
            nin_val = r["post"]["n_inside"]["selected"]
            quick_rows.append((r"Selected $\log_{10} n_{\rm inside}$", f"{nin_val:+.3f} ({10.0**nin_val:.3e} cm^-3)"))
        if "q" in r["qty"]:
            q_sel = r["qty"]["q"]["selected"]
            if r.get("q_is_log"):
                q_phys = 10.0 ** q_sel
                req_cm = r["qty"]["R_bubble"]["selected"] / q_phys
                quick_rows.append((r"Selected $\log_{10} q$ and $R_{\rm eq}$", f"log10(q)={q_sel:+.3f} (q={q_phys:.3f}), R_eq={req_cm:.3e} cm ({req_cm/PC_CM:.4f} pc)"))
            else:
                req_cm = r["qty"]["R_bubble"]["selected"] / max(1e-6, q_sel)
                quick_rows.append((r"Selected $q$ and $R_{\rm eq}$", f"q={q_sel:.3f} (linear prior), R_eq={req_cm:.3e} cm ({req_cm/PC_CM:.4f} pc)"))
        if "jet_duration" in r["qty"]:
            jd_sec = r["qty"]["jet_duration"]["selected_sec"]
            quick_rows.append((r"Selected $t_j$ (RS duration)", f"{jd_sec:.3g} s ({jd_sec / SEC_PER_DAY:.3e} days)"))
        pi = r.get("plot_issues") or {}
        quick_rows.append((
            "Errors / Warnings",
            f"{int(pi.get('error_count', 0))} error(s), {int(pi.get('warning_count', 0))} warning(s)",
        ))
        lines.append(compact_table(("Diagnostic item", "Value"), quick_rows, r"p{0.34\textwidth}p{0.60\textwidth}", math_cols={0}))
        lines.extend(bcr.render_burst_issues_block(r))
        lines.append(r"\clearpage")

        for fname, caption in BURST_FIGURE_SPECS:
            assert fname not in EXCLUDED_PLOTS
            fig_path = r["run_dir"] / "plots" / fname
            if not fig_path.exists():
                continue
            rpath = bcr.rel_posix(fig_path, reports_dir)
            lines.extend([
                r"\begin{center}",
                rf"\includegraphics[width=0.96\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rpath)}}}",
                rf"\par\vspace{{0.25cm}}\small\textit{{GRB {tex(ev)}{tex(sub_tag)}: {caption}}}",
                r"\end{center}",
                r"\clearpage",
            ])

        lines.append(rf"\subsubsection{{Fitted Parameters — GRB {tex(ev)}{tex(sub_tag)}}}")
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
        with (r["run_dir"] / "plots" / "posterior_parameters.csv").open("r", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                name = row["name"]
                scale = row["scale"].replace("ScaleType.", "").lower()
                sym, desc = bcr.param_display(name, row["scale"])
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

        if r["case_dir"] is not None and (r["case_dir"] / "model.toml").exists():
            cfg = tomllib.loads((r["case_dir"] / "model.toml").read_text(encoding="utf-8"))
            _, fixed_list = bcr.extract_priors_and_fixed(cfg)
            lines.append(rf"\subsubsection{{Fixed Parameters — GRB {tex(ev)}{tex(sub_tag)}}}")
            fixed_rows = [
                (bcr.param_display(name, sc)[0], bcr.param_display(name, sc)[1], sc, val)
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
    for grp_key, grp_label in spec["corr_groups"]:
        crows, n_ev = corr_by_group.get(grp_key, ([], 0))
        if n_ev < 3:
            lines.append(
                rf"\subsection{{{tex(grp_label)}}}" "\n"
                rf"\emph{{Only {n_ev} unique burst(s) completed; cross-event correlation plots require at least $N = 3$.}}" "\n"
            )
            continue
        q_is_log = grp_key == "best_wall_fq"
        lines.append(
            rf"Cross-event correlations for \textbf{{{tex(grp_label)}}} across {n_ev} unique completed bursts "
            r"(one most-advanced run per burst, non-spreading preferred, to avoid double-counting in $p$-values). "
            r"Radius axes show \textbf{cm} and \textbf{pc}; time axes show \textbf{days} and \textbf{s}."
        )
        pages_dir = analysis_root / grp_key / "corr_pages"
        for xp in spec["x_params"][grp_key]:
            pages = sort_corr_pages(pages_dir, xp)
            if not pages:
                continue
            sym, desc = bcr.param_display("q_log" if (xp == "q" and q_is_log) else xp)
            lines.append(rf"\subsection{{{tex(grp_label)}: Correlations for {sym} ({desc})}}")
            for pidx, page_path in enumerate(pages, 1):
                rpath = bcr.rel_posix(page_path, reports_dir)
                lines.extend([
                    r"\begin{center}",
                    rf"\includegraphics[width=0.98\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rpath)}}}",
                    rf"\par\vspace{{0.2cm}}\small\textit{{{tex(grp_label)}: cross-event correlations for {sym} (page {pidx}/{len(pages)}).}}",
                    r"\end{center}",
                    r"\clearpage",
                ])

    lines.append(r"\end{document}")
    return "\n".join(lines) + "\n"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-compile", action="store_true", help="Write plots and .tex without running pdflatex.")
    parser.add_argument('--categories', nargs='+', choices=[spec['key'] for spec in REPORT_SPECS], help='Refresh only selected report categories.')
    args = parser.parse_args()

    pdflatex_exe = shutil.which("pdflatex")
    if not args.no_compile and pdflatex_exe is None:
        raise RuntimeError("pdflatex not found on PATH.")

    all_inv = _collect_runs()
    selected_inv = _select_best_by_category(all_inv)

    reports_dir = _REPO_ROOT / "results" / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)
    analysis_base = _REPO_ROOT / "results" / "best_category_analysis"

    rank_maps = {
        "best_powerlaw": CAMP_RANK_PL,
        "best_wall_fixed_q": CAMP_RANK_WALL_Q1,
        "best_wall_free_q": CAMP_RANK_FREE_Q,
        "best_reverse_shock": CAMP_RANK_RS,
    }

    for spec in REPORT_SPECS:
        key = spec["key"]
        if args.categories and key not in args.categories:
            continue
        inv_list = selected_inv[key]
        recs = [_enrich_record(ir) for ir in inv_list]
        print(f"\n=== {key} ({len({r['event'] for r in recs})} GRBs, {len(recs)} runs) ===")
        for r in recs:
            print(f"  {r['event']:8s} {r['camp_short']:14s}/{r['variant']:15s} spread={str(r['spreading']):5s} nin={str(r['free_nin']):5s} nmap={r['nmap']:.2f}")

        analysis_root = analysis_base / key
        make_category_overview_plots(key, spec["title"], recs, analysis_root / "overview")

        corr_by_group: dict[str, tuple[list[dict], int]] = {}
        for grp_key, _ in spec["corr_groups"]:
            if grp_key == "best_rs_wall":
                grp_recs = [r for r in recs if r["is_wall"]]
            elif grp_key == "best_rs_pl":
                grp_recs = [r for r in recs if not r["is_wall"]]
            else:
                grp_recs = list(recs)
            dedup = _dedup_for_correlations(grp_recs, rank_maps[key])
            if grp_key == "best_wall_fq":
                dedup = _clone_to_log_q(dedup)
            crows = bcr.make_variant_correlations(dedup, grp_key, spec["x_params"][grp_key], analysis_root / grp_key)
            corr_by_group[grp_key] = (crows, len(dedup))

        tex_str = build_tex(spec, recs, corr_by_group, analysis_root, reports_dir)
        inc_lines = [ln for ln in tex_str.splitlines() if "\\includegraphics" in ln]
        assert not any("residuals.pdf" in ln for ln in inc_lines), f"residuals.pdf leaked into {key}!"
        assert not any("walker_effective_k.pdf" in ln for ln in inc_lines), f"walker_effective_k.pdf leaked into {key}!"

        tex_out = reports_dir / f"{key}_report.tex"
        tex_out.write_text(tex_str, encoding="utf-8", newline="\n")
        print(f"WROTE {tex_out}")

        if not args.no_compile:
            pdf_out, warns = bcr.compile_pdflatex_checked(tex_out, pdflatex_exe)
            print(f"COMPILED {pdf_out} ({pdf_out.stat().st_size / 1048576:.2f} MB, warnings={len(warns)})")
            for w in warns[:5]:
                print("  WARN:", w)


if __name__ == "__main__":
    main()
