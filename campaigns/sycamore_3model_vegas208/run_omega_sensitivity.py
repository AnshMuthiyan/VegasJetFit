#!/usr/bin/env python3
"""Omega sensitivity sweep (0.001, 0.01, 0.05, 0.1, 0.2) across all 10 fixed q=1 wall bursts.

Uses `wall_hires` best-fit parameters when available (8 bursts) and falls back to baseline
`wall` (080319B, 140506A). Holds every parameter fixed at the highest saved cold-chain
posterior sample (`selected_sample`) and varies ONLY `omega`.

Outputs:
  results/omega_sensitivity_wall_q1/<EVENT>/lc_omega_<tag>.pdf
  results/omega_sensitivity_wall_q1/<EVENT>/breaks_omega_<tag>.pdf
  results/omega_sensitivity_wall_q1/<EVENT>/overlay.pdf
  results/omega_sensitivity_wall_q1/omega_sensitivity_summary.csv
  results/omega_sensitivity_wall_q1/overview_omega_sensitivity.pdf
  results/reports/omega_sensitivity_wall_q1_report.tex (and .pdf unless --no-compile)
"""

from __future__ import annotations

import argparse
import csv
from datetime import UTC, datetime
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

# Ensure astropy/synphot cache stays inside the workspace on Windows sandboxes.
_CACHE_HOME = _REPO_ROOT / ".cache" / "home"
if not _CACHE_HOME.exists():
    _CACHE_HOME.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("HOME", str(_CACHE_HOME))
os.environ.setdefault("XDG_CACHE_HOME", str(_CACHE_HOME / ".cache"))

import VegasAfterglow
from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import (
    _uniform_radius_grid,
    compute_effective_k,
)
from campaigns.sycamore_3model_vegas208.analyze_sycamore_campaign import (
    PC_CM,
    SEC_PER_DAY,
    add_radius_dual_axis,
    add_time_dual_axis,
)
from campaigns.sycamore_3model_vegas208.build_sycamore_pdf_reports import (
    compact_table,
    tex,
    tex_path,
)
from campaigns.sycamore_3model_vegas208.plot_sycamore_case import PlotIssueCollector
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_posterior_fn
from jetfit.mcmc.parameters import Parameters
from jetfit.models.powerlawVegas import powerlawVegasModel
from scripts.plot.base import OPTION_MAP
from scripts.plot.visualize import LightCurvePlot
from scripts.plot_spread_light_curves import fast_model_fluxes


DEFAULT_OMEGA_GRID = [0.001, 0.01, 0.05, 0.1, 0.2]
COLOR_PALETTE = ["#b2182b", "#ef8a62", "#2ca02c", "#2166ac", "#6a3d9a", "#8c564b", "#e377c2", "#17becf"]


def omega_color_map(omega_grid: list[float]) -> dict[float, str]:
    return {om: COLOR_PALETTE[i % len(COLOR_PALETTE)] for i, om in enumerate(omega_grid)}
BURST_SPECS = [
    ("050525A", "wall_hires", "sycamore_wall_hires_vegas208"),
    ("050922C", "wall_hires", "sycamore_wall_hires_vegas208"),
    ("080319B", "wall",       "sycamore_3model_vegas208"),
    ("080413B", "wall_hires", "sycamore_wall_hires_vegas208"),
    ("090618",  "wall_hires", "sycamore_wall_hires_vegas208"),
    ("111228A", "wall_hires", "sycamore_wall_hires_vegas208"),
    ("130612A", "wall_hires", "sycamore_wall_hires_vegas208"),
    ("131030A", "wall_hires", "sycamore_wall_hires_vegas208"),
    ("140506A", "wall",       "sycamore_3model_vegas208"),
    ("221009A", "wall_hires", "sycamore_wall_hires_vegas208"),
]


def omega_tag(val: float) -> str:
    return f"{val:g}".replace(".", "p")


def rel_posix(target: Path, base: Path) -> str:
    return os.path.relpath(target, base).replace("\\", "/")


def _break_time_grid(ampy, ag_model, ntimes: int = 120) -> np.ndarray:
    arr = ampy.obs.as_arrays
    flux_mask = np.asarray(arr.flux_loc, dtype=bool)
    flux_times = np.asarray(arr.times[flux_mask], dtype=float)
    flux_times = flux_times[np.isfinite(flux_times) & (flux_times > 0.0)]
    if flux_times.size == 0:
        all_times = np.asarray(arr.times, dtype=float)
        flux_times = all_times[np.isfinite(all_times) & (all_times > 0.0)]
    t_lo = float(flux_times.min()) / 1.5
    t_hi = float(flux_times.max()) * 1.5
    anchor_sec = getattr(ag_model, "request_anchor_seconds", None)
    if anchor_sec is not None and float(anchor_sec) > 0.0:
        t_lo = max(t_lo, (float(anchor_sec) * 2.0) / SEC_PER_DAY)
    return np.geomspace(t_lo, t_hi, int(ntimes))


def _save_light_curve_plot(
    out_path: Path,
    event: str,
    variant: str,
    omega_val: float,
    nmap: float,
    dnmap: float,
    ampy,
    param_dict: dict,
    pred_ok: bool,
) -> None:
    if not pred_ok:
        fig, ax = plt.subplots(figsize=(8.6, 4.4))
        ax.text(
            0.5, 0.5,
            f"GRB {event} ({variant}) omega={omega_val:g}\nNon-finite model evaluation / failed light curve",
            ha="center", va="center", transform=ax.transAxes, fontsize=11, color="#b2182b",
        )
        ax.set_axis_off()
        fig.savefig(out_path, bbox_inches="tight")
        plt.close(fig)
        return

    lcg = LightCurvePlot(
        ampy.mcmc.models.afg_model, param_dict, ampy.obs,
        meta=ampy.mcmc.models.afg_kw, title=None, dual=False,
    )
    times = lcg.default_times(150)
    extinction = ampy.extinction_model(Rv=3.1) if ampy.extinction_model is not None else None
    try:
        fluxes = fast_model_fluxes(lcg, param_dict, times, extinction)
        for band, flux in fluxes.items():
            if band not in OPTION_MAP:
                continue
            fl = np.asarray(flux, dtype=float)
            fl = np.where(np.isfinite(fl) & (fl > 0.0), fl, np.nan)
            lcg.ax.loglog(times, fl, color=OPTION_MAP[band]["color"], lw=1.45, ls="--", zorder=8)
    except Exception as exc:
        lcg.ax.text(
            0.5, 0.5, f"Model curve error: {exc}",
            ha="center", va="center", transform=lcg.ax.transAxes, fontsize=9, color="#b2182b",
        )
    lcg.plot_observation(param_dict, excluded=True)
    lcg.ax.set_xlim(times.min(), times.max())
    lcg.ax.figure.set_size_inches(9.2, 4.8)
    nmap_txt = f"{nmap:.2f}" if math.isfinite(nmap) else "non-finite"
    dn_txt = f"{dnmap:+.2f}" if math.isfinite(dnmap) else "N/A"
    lcg.ax.set_title(
        f"GRB {event} ({variant}) | omega = {omega_val:g} | nmap = {nmap_txt} (Δnmap = {dn_txt})",
        fontsize=10.5, fontweight="bold",
        pad=26,
    )
    lcg.ax.figure.savefig(out_path, bbox_inches="tight", pad_inches=0.06)
    plt.close(lcg.ax.figure)


def _save_break_plot(
    out_path: Path,
    event: str,
    variant: str,
    omega_val: float,
    nmap: float,
    dnmap: float,
    ampy,
    ag_model,
    times: np.ndarray,
    cf: dict | None,
    sidx_model: np.ndarray | None,
    err_msg: str | None = None,
) -> None:
    if cf is None:
        fig, ax = plt.subplots(figsize=(9.2, 4.4))
        ax.text(
            0.5, 0.5,
            f"GRB {event} ({variant}) omega={omega_val:g}\nSpectral breaks unavailable ({err_msg or 'non-finite'})",
            ha="center", va="center", transform=ax.transAxes, fontsize=10.5, color="#b2182b",
        )
        ax.set_axis_off()
        fig.savefig(out_path, bbox_inches="tight")
        plt.close(fig)
        return

    obs = ampy.obs
    arr = obs.as_arrays
    flux_mask = np.asarray(arr.flux_loc, dtype=bool)
    obs_sidx = obs.data[obs.sindex_loc] if hasattr(obs, "sindex_loc") else []
    has_sidx = len(obs_sidx) > 0

    if has_sidx:
        fig, (ax_top, ax_bot) = plt.subplots(
            2, 1, figsize=(9.2, 5.2), sharex=True, gridspec_kw={"height_ratios": [3.5, 1.15]}
        )
        fig.subplots_adjust(hspace=0.07, top=0.84, bottom=0.11, left=0.10, right=0.96)
    else:
        fig, ax_top = plt.subplots(1, 1, figsize=(9.2, 4.4))
        ax_bot = None
        fig.subplots_adjust(top=0.82, bottom=0.13, left=0.10, right=0.96)

    va = np.asarray(cf.get("nu_a"), dtype=float) if cf.get("nu_a") is not None else np.full_like(times, np.nan)
    vm = np.asarray(cf.get("nu_m"), dtype=float)
    vc = np.asarray(cf.get("nu_c"), dtype=float)
    if np.isfinite(va).any():
        ax_top.loglog(times, np.where(va > 0, va, np.nan), color="tab:green", lw=2.0, label=r"self-abs. ($\nu_a$)", zorder=5)
    ax_top.loglog(times, np.where(vm > 0, vm, np.nan), color="tab:blue", lw=2.0, label=r"injection ($\nu_m$)", zorder=5)
    ax_top.loglog(times, np.where(vc > 0, vc, np.nan), color="tab:orange", lw=2.0, label=r"cooling ($\nu_c$)", zorder=5)

    obs_freqs = np.where(
        np.isfinite(arr.frequencies) & (arr.frequencies > 0.0),
        arr.frequencies,
        np.sqrt(np.maximum(arr.int_lower, 0.0) * np.maximum(arr.int_upper, 0.0)),
    )
    obs_t_all = np.asarray(arr.times, dtype=float)
    obs_b_all = np.asarray(arr.bands)
    for band in sorted({str(b) for b in obs_b_all[flux_mask]}):
        bmask = (
            flux_mask
            & (obs_b_all.astype(str) == band)
            & np.isfinite(obs_t_all) & (obs_t_all > 0.0)
            & np.isfinite(obs_freqs) & (obs_freqs > 0.0)
        )
        if not bmask.any():
            continue
        col = OPTION_MAP.get(band, {}).get("color", "#555555")
        ax_top.scatter(obs_t_all[bmask], obs_freqs[bmask], s=12, alpha=0.62, color=col, edgecolors="none", zorder=4)

    ax_top.set_xscale("log")
    ax_top.set_yscale("log")
    ax_top.set_xlim(times.min(), times.max())
    ax_top.set_ylabel("Frequency [Hz]", fontsize=9.5)
    ax_top.grid(alpha=0.22, which="both")
    add_time_dual_axis(ax_top, "x", "Time Since Trigger [seconds]", labelsize=9.0)
    ax_top.legend(loc="upper right", fontsize=8.0, framealpha=0.92, edgecolor="0.75")

    nmap_txt = f"{nmap:.2f}" if math.isfinite(nmap) else "non-finite"
    dn_txt = f"{dnmap:+.2f}" if math.isfinite(dnmap) else "N/A"
    fig.suptitle(
        f"GRB {event} ({variant}) | omega = {omega_val:g} | EATS-weighted breaks | nmap = {nmap_txt} (Δnmap = {dn_txt})",
        fontsize=10.3, fontweight="bold", y=0.97,
    )

    if ax_bot is not None:
        ax_top.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        if sidx_model is not None and np.isfinite(sidx_model).any():
            ax_bot.plot(times, sidx_model, color="black", ls="--", lw=1.6, zorder=5)
        for item in obs_sidx:
            ax_bot.errorbar(
                float(item.time.to_value("d")),
                float(item.value.value),
                yerr=float(item.uncertainty.lower.value),
                fmt="o", markersize=4.0, capsize=2.5, color="black", zorder=6,
            )
        ax_bot.set_xscale("log")
        ax_bot.set_xlim(times.min(), times.max())
        ax_bot.set_xlabel("Time Since Trigger [days]", fontsize=9.5)
        ax_bot.set_ylabel("Spectral Index", fontsize=9.5)
        ax_bot.grid(alpha=0.22)
    else:
        ax_top.set_xlabel("Time Since Trigger [days]", fontsize=9.5)

    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def _save_burst_overlay(
    out_path: Path,
    event: str,
    variant: str,
    omega_best: float,
    r_bubble_cm: float,
    r_grid_cm: np.ndarray,
    density_curves: dict[float, np.ndarray],
    times: np.ndarray,
    cf_map: dict[float, dict | None],
    rows: list[dict],
    omega_grid: list[float],
    color_map: dict[float, str],
    coverage_note: str | None = None,
) -> None:
    fig, axes = plt.subplots(1, 3, figsize=(16.5, 4.9))

    # Panel A: n(r) profiles across omegas (cm bottom / pc top)
    ax_n = axes[0]
    if coverage_note:
        ax_n.text(0.02, 0.03, coverage_note, transform=ax_n.transAxes, fontsize=7,
                  bbox=dict(facecolor='white', alpha=0.85, edgecolor='none'))
    if r_grid_cm.size >= 2:
        for om in omega_grid:
            if om in density_curves and np.isfinite(density_curves[om]).any():
                ax_n.loglog(r_grid_cm, density_curves[om], color=color_map[om], lw=1.8, label=f"ω={om:g}")
        if "best" in density_curves and np.isfinite(density_curves["best"]).any():
            ax_n.loglog(r_grid_cm, density_curves["best"], color="black", ls=":", lw=1.9, label=f"best (ω={omega_best:.3g})")
        ax_n.axvline(r_bubble_cm, color="#444444", ls="--", lw=1.1, label=r"$R_{\rm bubble}$")
        ax_n.set_xlabel("Radius [cm]", fontsize=9.5)
        ax_n.set_ylabel(r"$n(r)$ [cm$^{-3}$]", fontsize=9.5)
        add_radius_dual_axis(ax_n, "x", "Radius [pc]", labelsize=8.8)
        ax_n.set_title("Density Profile Across Light Curve", pad=18, fontsize=10.2)
        ax_n.legend(loc="best", fontsize=7.2, framealpha=0.92)
    else:
        ax_n.text(0.5, 0.5, "Radius track unavailable", ha="center", va="center", transform=ax_n.transAxes)
    ax_n.grid(alpha=0.22, which="both")

    # Panel B: Overlaid break frequencies (days bottom / s top)
    ax_b = axes[1]
    any_cf = False
    for om in omega_grid:
        cf = cf_map.get(om)
        if cf is None:
            continue
        any_cf = True
        col = color_map[om]
        va = np.asarray(cf.get("nu_a"), dtype=float) if cf.get("nu_a") is not None else np.full_like(times, np.nan)
        vm = np.asarray(cf.get("nu_m"), dtype=float)
        vc = np.asarray(cf.get("nu_c"), dtype=float)
        ax_b.loglog(times, np.where(vc > 0, vc, np.nan), color=col, lw=1.35, ls="-", alpha=0.88, label=f"ω={om:g}")
        ax_b.loglog(times, np.where(vm > 0, vm, np.nan), color=col, lw=1.20, ls="--", alpha=0.82)
        if np.isfinite(va).any():
            ax_b.loglog(times, np.where(va > 0, va, np.nan), color=col, lw=1.10, ls=":", alpha=0.82)
    if any_cf:
        ax_b.set_xlim(times.min(), times.max())
        ax_b.set_xlabel("Observer time [days]", fontsize=9.5)
        ax_b.set_ylabel("Frequency [Hz]", fontsize=9.5)
        add_time_dual_axis(ax_b, "x", "Observer time [s]", labelsize=8.8)
        ax_b.set_title(r"Breaks: $\nu_c$ (solid), $\nu_m$ (dash), $\nu_a$ (dot)", pad=18, fontsize=10.2)
        ax_b.legend(loc="best", fontsize=7.2, framealpha=0.92)
    else:
        ax_b.text(0.5, 0.5, "No finite break curves", ha="center", va="center", transform=ax_b.transAxes)
    ax_b.grid(alpha=0.22, which="both")

    # Panel C: Δnmap vs omega
    ax_d = axes[2]
    sw_rows = [r for r in rows if not r["is_best"] and math.isfinite(r["dnmap"])]
    if sw_rows:
        xs = [r["omega"] for r in sw_rows]
        ys = [r["dnmap"] for r in sw_rows]
        ax_d.plot(xs, ys, color="#1f4e79", lw=1.8, marker="o", markersize=6.5, zorder=4)
        for x, y in zip(xs, ys):
            ax_d.annotate(f"{y:+.1f}", (x, y), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=7.3)
        ax_d.axhline(0.0, color="0.4", ls=":", lw=1.0)
        ax_d.axvline(omega_best, color="#b2182b", ls="--", lw=1.2, label=f"best ω={omega_best:.3g}")
        ax_d.set_xscale("log")
        ax_d.set_xticks(omega_grid)
        ax_d.set_xticklabels([f"{g:g}" for g in omega_grid])
        if max(abs(y) for y in ys) > 50:
            ax_d.set_yscale("symlog", linthresh=5.0)
        ax_d.set_xlabel(r"Wall width $\omega$", fontsize=9.5)
        ax_d.set_ylabel(r"$\Delta\mathrm{nmap} = \mathrm{nmap}(\omega) - \mathrm{nmap}_{\rm best}$", fontsize=9.5)
        ax_d.set_title(r"$\Delta\mathrm{nmap}$ Sensitivity (+ = worse fit)", pad=18, fontsize=10.2)
        ax_d.legend(loc="best", fontsize=7.6)
    ax_d.grid(alpha=0.22, which="both")

    fig.suptitle(f"GRB {event} ({variant}) — Omega Sensitivity Overlay (q = 1 fixed)", fontsize=12.5, y=1.04)
    fig.subplots_adjust(wspace=0.30, top=0.82)
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)


def _save_overview_plot(out_path: Path, all_rows: list[dict], burst_meta: list[dict], omega_grid: list[float]) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.8))
    cmap = plt.get_cmap("tab10")

    for i, bm in enumerate(burst_meta):
        ev = bm["event"]
        col = cmap(i % 10)
        ls = ':' if bm['wall_in_range'] is None else '-' if bm['wall_in_range'] else '--'
        marker = 'x' if bm['wall_in_range'] is None else 'o' if bm['wall_in_range'] else 's'
        wall_status = 'unknown: partial LOS' if bm['wall_in_range'] is None else 'in' if bm['wall_in_range'] else 'out'
        lbl = f"{ev} ({wall_status}, ω*={bm['omega_best']:.3g})"
        brows = [r for r in all_rows if r["event"] == ev and not r["is_best"]]
        xs = [r["omega"] for r in brows if math.isfinite(r["dnmap"])]
        ys = [r["dnmap"] for r in brows if math.isfinite(r["dnmap"])]
        if xs:
            axes[0].plot(xs, ys, color=col, ls=ls, marker=marker, markersize=5.2, lw=1.6, alpha=0.9, label=lbl)

        x2 = [r["omega"] for r in brows if math.isfinite(r["max_rel_flux_diff"]) and r["max_rel_flux_diff"] >= 0]
        y2 = [max(r["max_rel_flux_diff"], 1e-6) for r in brows if math.isfinite(r["max_rel_flux_diff"]) and r["max_rel_flux_diff"] >= 0]
        if x2:
            axes[1].plot(x2, y2, color=col, ls=ls, marker=marker, markersize=5.2, lw=1.6, alpha=0.9, label=lbl)

    axes[0].axhline(0.0, color="0.3", ls=":", lw=1.0)
    axes[0].set_xscale("log")
    axes[0].set_yscale("symlog", linthresh=2.0)
    axes[0].set_xticks(omega_grid)
    axes[0].set_xticklabels([f"{g:g}" for g in omega_grid])
    axes[0].set_xlabel(r"Wall width $\omega$", fontsize=10)
    axes[0].set_ylabel(r"$\Delta\mathrm{nmap} = \mathrm{nmap}(\omega) - \mathrm{nmap}_{\rm best}$", fontsize=10)
    axes[0].set_title(rf"$\Delta\mathrm{{nmap}}$ Across {len(burst_meta)} Wall ($q=1$) Bursts (symlog y)", fontsize=11)
    axes[0].grid(alpha=0.22, which="both")
    axes[0].legend(loc="best", fontsize=7.2, ncol=2 if len(burst_meta) > 5 else 1, framealpha=0.92)

    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xticks(omega_grid)
    axes[1].set_xticklabels([f"{g:g}" for g in omega_grid])
    axes[1].set_xlabel(r"Wall width $\omega$", fontsize=10)
    axes[1].set_ylabel(r"$\max |F(\omega) - F_{\rm best}| / |F_{\rm best}|$", fontsize=10)
    axes[1].set_title("Maximum Relative Flux Shift vs Best-Fit Model", fontsize=11)
    axes[1].grid(alpha=0.22, which="both")

    fig.suptitle(
        r"Omega Sensitivity Overview — Solid/● = $R_{\rm bubble}$ inside $[R_{\rm lc,min}, R_{\rm lc,max}]$, Dash/■ = outside",
        fontsize=12.2, y=1.01,
    )
    fig.tight_layout()
    fig.savefig(out_path, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)


def _write_latex_report(
    tex_path_out: Path,
    out_root: Path,
    reports_dir: Path,
    burst_meta: list[dict],
    all_rows: list[dict],
    omega_grid: list[float],
    out_name: str,
) -> None:
    generated_date = datetime.now(UTC).strftime("%Y-%m-%d")
    header_title = rf"\shortstack[l]{{\tiny\texttt{{{tex(out_name)}}}\\[-1pt]\scriptsize {generated_date} UTC}}"
    omega_list_str = r",\ ".join(f"{om:g}" for om in omega_grid)
    n_bursts = len(burst_meta)
    lines = [
        r"\documentclass[10pt,letterpaper]{article}",
        r"\usepackage[margin=0.58in]{geometry}",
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
        rf"\title{{Wall Width ($\omega$) Sensitivity Sweep: {n_bursts} Fixed $q = 1$ Wall Burst{'s' if n_bursts != 1 else ''}}}",
        rf"\date{{Generated {generated_date} UTC}}",
        r"\maketitle",
        r"\begin{abstract}",
        rf"Fixed-parameter sensitivity sweep across {n_bursts} completed spherical-wall ($q = 1$) GRB{'s' if n_bursts != 1 else ''} in VegasAfterglow 2.0.8 "
        r"(using \texttt{wall\_hires} best-fit parameters when available, otherwise baseline \texttt{wall}). "
        r"Every parameter is held fixed at the highest saved cold-chain posterior sample (\texttt{selected\_sample}) while "
        rf"only $\omega$ is varied across $\{{{omega_list_str}\}}$. Each burst section shows the density/break/$\Delta\mathrm{{nmap}}$ "
        r"overlay followed by paired light-curve and spectral-break plots for every tested $\omega$.",
        r"\end{abstract}",
        r"\noindent\textbf{GRBs:} "
        + r"\quad\allowbreak{} ".join(rf"\hyperref[grb:{bm['event']}]{{GRB {tex(bm['event'])}}}" for bm in burst_meta),
        r"\vspace{0.3cm}",
        r"\section{Overview and Master \texttt{nmap} Table}",
    ]

    master_rows = []
    for bm in burst_meta:
        ev = bm["event"]
        by_om = {r["omega"]: r for r in all_rows if r["event"] == ev and not r["is_best"]}
        r_span = (
            f"{bm['r_min_pc']:.3g}--{bm['r_max_pc']:.3g}"
            if (math.isfinite(bm["r_min_pc"]) and math.isfinite(bm["r_max_pc"]))
            else "N/A"
        )
        cells = [
            rf"\hyperref[grb:{ev}]{{{tex(ev)}}}",
            bm["variant"],
            f"{bm['omega_best']:.3g}",
            f"{bm['r_bubble_pc']:.3g}",
            r_span,
            'Unknown' if bm['wall_in_range'] is None else "Yes" if bm["wall_in_range"] else "No",
            f"{bm['nmap_best']:.1f}",
        ]
        for om in omega_grid:
            rr = by_om.get(om)
            if rr and math.isfinite(rr["dnmap"]):
                cells.append(f"{rr['dnmap']:+.1f}")
            else:
                cells.append("fail")
        master_rows.append(tuple(cells))

    delta_headers = tuple(rf"$\Delta$({om:g})" for om in omega_grid)
    col_spec = "l l r r c c r " + " ".join("r" for _ in omega_grid)
    lines.append(
        compact_table(
            ("GRB", "Variant", r"$\omega^*$", r"$R_b$ [pc]", r"$R_{\rm lc}$ [pc]", "In?", r"nmap$^*$", *delta_headers),
            master_rows,
            col_spec,
            math_cols={0},
        )
    )
    lines.append(
        r"\noindent\small\textit{Note:} $\Delta(\omega) = \mathrm{nmap}(\omega) - \mathrm{nmap}^*$ (positive = worse fit than best-fit $\omega^*$). "
        r"``In?'' indicates whether $R_{\rm bubble}$ lies inside the traversed light-curve shock radius range $[R_{\rm lc,min}, R_{\rm lc,max}]$."
    )

    ov_rel = rel_posix(out_root / "overview_omega_sensitivity.pdf", reports_dir)
    lines.extend([
        r"\begin{center}",
        rf"\includegraphics[width=0.98\textwidth,height=0.52\textheight,keepaspectratio]{{{tex_path(ov_rel)}}}",
        rf"\par\vspace{{0.15cm}}\small\textit{{Overview of $\Delta\mathrm{{nmap}}$ and maximum relative flux shift across {n_bursts} fixed $q = 1$ wall burst{'s' if n_bursts != 1 else ''}.}}",
        r"\end{center}",
    ])

    # Plotting and Solver Errors & Warnings section
    n_err_bursts = sum(1 for bm in burst_meta if int((bm.get("plot_issues") or {}).get("error_count", 0)) > 0)
    n_warn_bursts = sum(
        1
        for bm in burst_meta
        if int((bm.get("plot_issues") or {}).get("error_count", 0)) == 0
        and int((bm.get("plot_issues") or {}).get("warning_count", 0)) > 0
    )
    n_clean_bursts = n_bursts - n_err_bursts - n_warn_bursts
    tot_errs = sum(int((bm.get("plot_issues") or {}).get("error_count", 0)) for bm in burst_meta)
    tot_warns = sum(int((bm.get("plot_issues") or {}).get("warning_count", 0)) for bm in burst_meta)
    lines.extend([
        r"\subsection{Plotting and Solver Errors \& Warnings}",
        r"\label{sec:issues}",
        (
            rf"Captured across {n_bursts} burst(s): \textbf{{{n_clean_bursts} clean}}, "
            rf"\textbf{{{n_warn_bursts} with warnings}}, \textbf{{{n_err_bursts} with errors}} "
            rf"({tot_errs} error entry/entries, {tot_warns} warning entry/entries)."
        ),
    ])
    issue_rows = []
    for bm in burst_meta:
        pi = bm.get("plot_issues") or {}
        ev = bm["event"]
        lbl = rf"\hyperref[grb:{ev}]{{GRB {tex(ev)}}}"
        for item in pi.get("issues") or []:
            sev = str(item.get("severity", "WARNING")).upper()
            sev_tex = r"\textbf{ERROR}" if sev == "ERROR" else "WARNING"
            stage = " ".join(str(item.get("stage", "---")).split())[:40]
            cnt = str(int(item.get("count", 1)))
            msg = " ".join(f"{item.get('code', '')}: {item.get('message', '')}".strip(": ").split())
            if len(msg) > 200:
                msg = msg[:197].rstrip() + "..."
            issue_rows.append((lbl, sev_tex, tex(stage), cnt, tex(msg)))
    if not issue_rows:
        lines.append(
            r"\par\vspace{0.1cm}\noindent\emph{No plotting or solver errors or warnings were recorded for any burst in this sweep.}"
        )
    else:
        lines.extend([
            r"\begin{center}\scriptsize",
            r"\setlength{\tabcolsep}{3.5pt}",
            r"\begin{longtable}{p{0.14\textwidth}l p{0.14\textwidth}r p{0.50\textwidth}}",
            r"\toprule",
            r"GRB & Sev. & Stage & Count & Message \\ \midrule",
            r"\endfirsthead",
            r"\toprule",
            r"GRB & Sev. & Stage & Count & Message \\ \midrule",
            r"\endhead",
        ])
        for lbl, sev_tex, stage, cnt, msg in issue_rows:
            lines.append(f"{lbl} & {sev_tex} & {stage} & {cnt} & {msg} \\\\")
        lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])

    lines.append(r"\clearpage")

    lines.append(r"\section{Per-Burst Omega Sweeps}")
    for bm in burst_meta:
        ev = bm["event"]
        var = bm["variant"]
        bdir = out_root / ev
        brows = [r for r in all_rows if r["event"] == ev]
        pi = bm.get("plot_issues") or {}
        lines.extend([
            rf"\subsection{{GRB {tex(ev)} (\texttt{{{tex(var)}}})}}",
            rf"\label{{grb:{ev}}}",
            rf"\markright{{GRB {tex(ev)} ({tex(var)})}}",
            rf"\noindent Best-fit $\omega^* = {bm['omega_best']:.4g}$, $R_{{\rm bubble}} = {bm['r_bubble_cm']:.3e}\,\mathrm{{cm}}$ ({bm['r_bubble_pc']:.4f} pc), "
            rf"$\log_{{10}} n_{{\rm bubble}} = {math.log10(bm['n_bubble']):.2f}$, grid $({bm['grid_str']})$, wall in LOS light-curve range: \textbf{{{'Unknown' if bm['wall_in_range'] is None else 'Yes' if bm['wall_in_range'] else 'No'}}}. "
            rf"Baseline \texttt{{nmap}} check: recomputed $= {bm['nmap_best']:.2f}$ vs saved $= {bm['nmap_saved']:.2f}$ ($\Delta = {bm['nmap_best'] - bm['nmap_saved']:+.3f}$). "
            rf"Errors / warnings: {int(pi.get('error_count', 0))} error(s), {int(pi.get('warning_count', 0))} warning(s).",
        ])
        tbl_rows = []
        for r in brows:
            tag = f"{r['omega']:.4g} (best)" if r["is_best"] else f"{r['omega']:g}"
            tbl_rows.append((
                tag,
                f"{r['nmap']:.2f}" if math.isfinite(r["nmap"]) else "non-finite",
                f"{r['dnmap']:+.2f}" if math.isfinite(r["dnmap"]) else "N/A",
                f"{r['median_abs_resid']:.3f}" if math.isfinite(r["median_abs_resid"]) else "N/A",
                f"{r['k_eff']:+.3f}" if math.isfinite(r["k_eff"]) else "N/A",
                f"{r['max_rel_flux_diff']:.3e}" if math.isfinite(r["max_rel_flux_diff"]) else "N/A",
                f"{r['eval_s']:.2f}",
            ))
        lines.append(
            compact_table(
                (r"$\omega$", "nmap", r"$\Delta$nmap", r"med $|r|/\sigma$", r"$k_{\rm eff}$", r"$\max|\Delta F/F|$", "eval [s]"),
                tbl_rows,
                r"l r r r r r r",
            )
        )
        ov_p = rel_posix(bdir / "overlay.pdf", reports_dir)
        lines.extend([
            r"\begin{center}",
            rf"\includegraphics[width=0.98\textwidth,height=0.52\textheight,keepaspectratio]{{{tex_path(ov_p)}}}",
            rf"\par\vspace{{0.15cm}}\small\textit{{GRB {tex(ev)}: density profiles, overlaid EATS-weighted breaks, and $\Delta\mathrm{{nmap}}$ vs $\omega$.}}",
            r"\end{center}",
            r"\clearpage",
        ])

        for om in omega_grid:
            tag = omega_tag(om)
            lc_rel = rel_posix(bdir / f"lc_omega_{tag}.pdf", reports_dir)
            br_rel = rel_posix(bdir / f"breaks_omega_{tag}.pdf", reports_dir)
            rr = next(r for r in brows if (not r["is_best"]) and r["omega"] == om)
            cap_nmap = f"{rr['nmap']:.2f}" if math.isfinite(rr["nmap"]) else "non-finite"
            cap_dn = f"{rr['dnmap']:+.2f}" if math.isfinite(rr["dnmap"]) else "N/A"
            lines.extend([
                rf"\subsubsection*{{GRB {tex(ev)} — $\omega = {om:g}$ \hfill (\texttt{{nmap}} = {cap_nmap}, $\Delta$\texttt{{nmap}} = {cap_dn})}}",
                r"\begin{center}",
                rf"\includegraphics[width=0.96\textwidth,height=0.41\textheight,keepaspectratio]{{{tex_path(lc_rel)}}}",
                r"\par\vspace{0.20cm}",
                rf"\includegraphics[width=0.96\textwidth,height=0.43\textheight,keepaspectratio]{{{tex_path(br_rel)}}}",
                r"\end{center}",
                r"\clearpage",
            ])

    lines.append(r"\end{document}")
    with tex_path_out.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--events", nargs="+", default=None, help="Optional subset of event names to run.")
    parser.add_argument("--omegas", nargs="+", type=float, default=DEFAULT_OMEGA_GRID, help="List of omega values to sweep.")
    parser.add_argument("--out-name", default="omega_sensitivity_wall_q1", help="Output folder & report stem name.")
    parser.add_argument("--no-compile", action="store_true", help="Skip pdflatex compilation.")
    args = parser.parse_args()

    if VegasAfterglow.__version__ != "2.0.8":
        raise RuntimeError(f"Expected VegasAfterglow==2.0.8, found {VegasAfterglow.__version__}")

    omega_grid = [float(x) for x in args.omegas]
    color_map = omega_color_map(omega_grid)
    selected_specs = BURST_SPECS
    if args.events:
        wanted = set(args.events)
        spec_by_ev = {s[0]: s for s in BURST_SPECS}
        missing = [e for e in args.events if e not in spec_by_ev]
        if missing:
            raise ValueError(f"Unknown event(s): {missing}")
        selected_specs = [spec_by_ev[e] for e in args.events if e in wanted]

    out_root = _REPO_ROOT / "results" / args.out_name
    reports_dir = _REPO_ROOT / "results" / "reports"
    out_root.mkdir(parents=True, exist_ok=True)
    reports_dir.mkdir(parents=True, exist_ok=True)

    all_rows: list[dict] = []
    burst_meta: list[dict] = []

    for event, variant, campaign in selected_specs:
        t_burst = time.perf_counter()
        case_dir = _REPO_ROOT / "campaigns" / campaign / "cases" / event / variant
        res_dir = _REPO_ROOT / "results" / campaign / event / variant
        bdir = out_root / event
        bdir.mkdir(parents=True, exist_ok=True)

        case_meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
        comp = json.loads((res_dir / "completed.json").read_text(encoding="utf-8"))
        model_cfg = tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8"))
        params = Parameters.from_toml(model_cfg)
        names = [p.name for p in params.fitting]

        # Read exact selected_sample vector aligned with params.fitting
        post_map: dict[str, float] = {}
        with (res_dir / "plots" / "posterior_parameters.csv").open("r", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                post_map[row["name"]] = float(row["selected_sample"])
        best_theta = np.asarray([post_map[nm] for nm in names], dtype=float)
        omega_idx = names.index("omega")
        omega_best = float(best_theta[omega_idx])

        anchor = case_meta.get("anchor_seconds")
        model_kw = {"request_anchor_seconds": float(anchor)} if anchor is not None else {}
        ampy = Ampy(
            case_dir / "obs.csv",
            params,
            model_kw=model_kw,
            bandpass_integration=case_meta.get("bandpass_integration", "none"),
        )
        obs = ampy.obs.as_arrays
        good = np.isfinite(obs.values) & np.isfinite(obs.errors) & (obs.errors > 0)
        obs_sidx = ampy.obs.data[ampy.obs.sindex_loc] if hasattr(ampy.obs, "sindex_loc") else []
        has_sidx = len(obs_sidx) > 0
        sidx_lo = float(obs_sidx[0].int_range.lower.to_value("Hz")) if has_sidx else None
        sidx_hi = float(obs_sidx[0].int_range.upper.to_value("Hz")) if has_sidx else None

        issues = PlotIssueCollector(event, variant)
        radii_diag = None
        # Reference evaluation at best_theta
        with issues.stage("reference_eval"):
            t0 = time.perf_counter()
            best_dict = params.samples_to_dict(best_theta)
            lp_best = float(log_posterior_fn(best_theta, params, ampy.mcmc.models))
            eval_s_best = time.perf_counter() - t0
            nmap_best = -2.0 * lp_best if math.isfinite(lp_best) else float("nan")
            nmap_saved = float(comp["nmap"])
            pred_best = np.asarray(ampy.mcmc.models.model(best_dict), dtype=float)
            resid_best = (obs.values[good] - pred_best[good]) / obs.errors[good]

            ag_best = ampy.mcmc.models.afg_model(**best_dict["model"], **ampy.mcmc.models.afg_kw)
            obs_t = obs.times[np.isfinite(obs.times) & (obs.times > 0)]
            mapped_t = np.geomspace(float(obs_t.min()), float(obs_t.max()), 160)
            mapped_r_raw, radii_diag = powerlawVegasModel.radii(ag_best, mapped_t, return_diagnostics=True)
            mapped_r_cm = np.asarray(mapped_r_raw, dtype=float)
            if radii_diag is not None:
                n_fin = int(radii_diag.get("finite_interpolated_points", 0))
                n_req = int(radii_diag.get("requested_points", 0))
                if n_fin == 0:
                    issues.add(
                        "ERROR",
                        "reference_eval",
                        "radii_track_empty",
                        f"Selected radius track produced 0/{n_req} finite points.",
                    )
                elif radii_diag.get("selected_cell_had_invalid_steps") or int(radii_diag.get("nan_theta_cells", 0)) > 0:
                    issues.add(
                        "WARNING",
                        "reference_eval",
                        "radii_track_invalid_cells",
                        (
                            f"radii() used LOS theta cell={radii_diag.get('selected_theta_index')} "
                            f"(theta={radii_diag.get('selected_theta_rad')}); no angular fallback; "
                            f"nan_theta_cells={radii_diag.get('nan_theta_cells')}, "
                            f"finite={n_fin}/{n_req}."
                        ),
                    )
            r_grid_cm = _uniform_radius_grid(mapped_r_cm)
            r_bubble_cm = float(best_dict["model"]["R_bubble"])
            n_bubble = float(best_dict["model"]["n_bubble"])
            r_min_pc = float(r_grid_cm.min() / PC_CM) if r_grid_cm.size else float("nan")
            r_max_pc = float(r_grid_cm.max() / PC_CM) if r_grid_cm.size else float("nan")
            wall_in_range = bool(r_grid_cm.size and r_grid_cm.min() <= r_bubble_cm <= r_grid_cm.max())

            k_eff_best = float("nan")
            density_curves: dict = {}
            if r_grid_cm.size >= 2:
                n_best_curve = np.asarray(ag_best.number_density_cm3(r_grid_cm, theta=best_dict['model'].get('theta_v', 0.0)), dtype=float)
                density_curves["best"] = n_best_curve
                ek_b = compute_effective_k(r_grid_cm, n_best_curve)
                if ek_b:
                    k_eff_best = float(ek_b["k_eff_loglog_fit"])

            break_times = _break_time_grid(ampy, ag_best, ntimes=120)
        grid_vals = {
            e["name"]: e["value"]
            for e in model_cfg.get("model", [])
            if e.get("name") in ("vegas_resolution_phi", "vegas_resolution_theta", "vegas_resolution_t")
        }
        grid_str = (
            f"{grid_vals.get('vegas_resolution_phi', 0):g},"
            f"{grid_vals.get('vegas_resolution_theta', 0):g},"
            f"{grid_vals.get('vegas_resolution_t', 0):g}"
        )

        print(
            f"\n=== {event} ({variant}) omega*={omega_best:.4g} R_b={r_bubble_cm/PC_CM:.4f}pc "
            f"R_lc=[{r_min_pc:.3g},{r_max_pc:.3g}]pc in={wall_in_range} "
            f"nmap={nmap_best:.2f} (saved={nmap_saved:.2f}, diff={nmap_best-nmap_saved:+.3f}) ===",
            flush=True,
        )

        bm = {
            "event": event,
            "variant": variant,
            "campaign": campaign,
            "omega_best": omega_best,
            "r_bubble_cm": r_bubble_cm,
            "r_bubble_pc": r_bubble_cm / PC_CM,
            "n_bubble": n_bubble,
            "r_min_pc": r_min_pc,
            "r_max_pc": r_max_pc,
            "wall_in_range": wall_in_range,
            "nmap_best": nmap_best,
            "nmap_saved": nmap_saved,
            "included_points": int(good.sum()),
            "grid_str": grid_str,
        }
        burst_meta.append(bm)

        burst_rows: list[dict] = [{
            "event": event,
            "variant": variant,
            "is_best": True,
            "omega": omega_best,
            "nmap": nmap_best,
            "dnmap": 0.0,
            "dnmap_per_pt": 0.0,
            "median_abs_resid": float(np.median(np.abs(resid_best))),
            "p90_abs_resid": float(np.quantile(np.abs(resid_best), 0.9)),
            "max_rel_flux_diff": 0.0,
            "k_eff": k_eff_best,
            "eval_s": eval_s_best,
            "status": "ok",
        }]

        cf_map: dict[float, dict | None] = {}
        for om in omega_grid:
            theta_om = best_theta.copy()
            theta_om[omega_idx] = float(om)
            pdict = params.samples_to_dict(theta_om)
            t0 = time.perf_counter()
            status = "ok"
            err_msg = None
            pred_ok = False
            nmap = float("nan")
            dnmap = float("nan")
            med_r = float("nan")
            p90_r = float("nan")
            max_rel = float("nan")
            k_eff_om = float("nan")
            cf = None
            sidx_m = None
            ag_om = None

            tag = omega_tag(om)
            with issues.stage(f"omega_{tag}"):
                try:
                    lp = float(log_posterior_fn(theta_om, params, ampy.mcmc.models))
                    eval_s = time.perf_counter() - t0
                    if math.isfinite(lp):
                        nmap = -2.0 * lp
                        dnmap = nmap - nmap_best
                    pred = np.asarray(ampy.mcmc.models.model(pdict), dtype=float)
                    if pred.shape == obs.values.shape and np.isfinite(pred).all():
                        pred_ok = True
                        resid = (obs.values[good] - pred[good]) / obs.errors[good]
                        med_r = float(np.median(np.abs(resid)))
                        p90_r = float(np.quantile(np.abs(resid), 0.9))
                        fmask = np.isfinite(pred) & np.isfinite(pred_best) & (np.abs(pred_best) > 0.0)
                        if fmask.any():
                            max_rel = float(np.max(np.abs(pred[fmask] - pred_best[fmask]) / np.abs(pred_best[fmask])))
                    else:
                        status = "non_finite_flux"

                    ag_om = ampy.mcmc.models.afg_model(**pdict["model"], **ampy.mcmc.models.afg_kw)
                    if r_grid_cm.size >= 2:
                        n_om_curve = np.asarray(ag_om.number_density_cm3(r_grid_cm, theta=pdict['model'].get('theta_v', 0.0)), dtype=float)
                        density_curves[om] = n_om_curve
                        ek_o = compute_effective_k(r_grid_cm, n_om_curve)
                        if ek_o:
                            k_eff_om = float(ek_o["k_eff_loglog_fit"])
                    cf_raw = ag_om.critical_frequencies(break_times)
                    if np.isfinite(np.asarray(cf_raw.get("nu_m"), dtype=float)).any() and np.isfinite(np.asarray(cf_raw.get("nu_c"), dtype=float)).any():
                        cf = cf_raw
                    else:
                        err_msg = "non-finite nu_m/nu_c"
                    if has_sidx and cf is not None:
                        try:
                            sidx_m = np.asarray(ag_om.spectral_index(break_times, sidx_lo, sidx_hi), dtype=float)
                        except Exception:
                            sidx_m = None
                except Exception as exc:
                    eval_s = time.perf_counter() - t0
                    status = f"error:{type(exc).__name__}"
                    err_msg = str(exc)

                if status != "ok" or err_msg:
                    issues.add(
                        "WARNING",
                        f"omega_{tag}",
                        "omega_sweep_issue",
                        f"omega={om:g}: status={status}" + (f", detail={err_msg}" if err_msg else ""),
                    )

                cf_map[om] = cf
                _save_light_curve_plot(bdir / f"lc_omega_{tag}.pdf", event, variant, om, nmap, dnmap, ampy, pdict, pred_ok)
                _save_break_plot(bdir / f"breaks_omega_{tag}.pdf", event, variant, om, nmap, dnmap, ampy, ag_om, break_times, cf, sidx_m, err_msg)

            row = {
                "event": event,
                "variant": variant,
                "is_best": False,
                "omega": om,
                "nmap": nmap,
                "dnmap": dnmap,
                "dnmap_per_pt": dnmap / max(1, int(good.sum())) if math.isfinite(dnmap) else float("nan"),
                "median_abs_resid": med_r,
                "p90_abs_resid": p90_r,
                "max_rel_flux_diff": max_rel,
                "k_eff": k_eff_om,
                "eval_s": eval_s,
                "status": status,
            }
            burst_rows.append(row)
            print(
                f"  omega={om:<5g} nmap={nmap:10.2f} dnmap={dnmap:+9.2f} med|r|={med_r:5.3f} "
                f"k_eff={k_eff_om:+6.2f} max|dF/F|={max_rel:.2e} eval={eval_s:.2f}s [{status}]",
                flush=True,
            )

        with issues.stage("overlay"):
            _save_burst_overlay(
                bdir / "overlay.pdf", event, variant, omega_best, r_bubble_cm,
                r_grid_cm, density_curves, break_times, cf_map, burst_rows,
                omega_grid, color_map,
            )
        issue_payload = issues.save(bdir, radii_diagnostics=radii_diag)
        bm["plot_issues"] = issue_payload
        all_rows.extend(burst_rows)
        print(
            f"  done {event} in {time.perf_counter() - t_burst:.1f}s "
            f"(errors={issue_payload['error_count']}, warnings={issue_payload['warning_count']})",
            flush=True,
        )

    # Save summary CSV
    csv_path = out_root / "omega_sensitivity_summary.csv"
    with csv_path.open("w", encoding="utf-8", newline="\n") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(all_rows[0].keys()))
        writer.writeheader()
        writer.writerows(all_rows)
    print(f"\nWROTE {csv_path}", flush=True)

    _save_overview_plot(out_root / "overview_omega_sensitivity.pdf", all_rows, burst_meta, omega_grid)
    tex_out = reports_dir / f"{args.out_name}_report.tex"
    _write_latex_report(tex_out, out_root, reports_dir, burst_meta, all_rows, omega_grid, args.out_name)
    print(f"WROTE {tex_out}", flush=True)

    if not args.no_compile:
        pdflatex = shutil.which("pdflatex")
        if pdflatex is None:
            raise RuntimeError("pdflatex not found on PATH")
        for _ in range(2):
            subprocess.run(
                [pdflatex, "-interaction=nonstopmode", "-halt-on-error", tex_out.name],
                cwd=reports_dir, check=True,
            )
        for ext in (".aux", ".log", ".out"):
            p = tex_out.with_suffix(ext)
            if p.exists():
                p.unlink()
        print(f"COMPILED {tex_out.with_suffix('.pdf')}", flush=True)


if __name__ == "__main__":
    main()
