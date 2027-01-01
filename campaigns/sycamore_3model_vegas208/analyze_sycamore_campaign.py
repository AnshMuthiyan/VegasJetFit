#!/usr/bin/env python3
"""Cross-event parameter correlations and cross-model comparison plots/reports for Sycamore VegasAfterglow 2.0.8 runs."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import pearsonr, spearmanr


PC_CM = 3.085677581491367e18
SEC_PER_DAY = 86400.0
EVENTS = (
    "050525A",
    "050922C",
    "080319B",
    "080413B",
    "090618",
    "111228A",
    "130612A",
    "131030A",
    "140506A",
    "221009A",
)
VARIANTS = ("powerlaw", "wall", "wall_free_q")
VARIANT_TITLES = {
    "powerlaw": "Power-Law CSM (CCM89)",
    "wall": "Spherical Wall (q = 1, CCM89)",
    "wall_free_q": "Spheroidal Wall (free q, CCM89)",
}
VARIANT_COLORS = {
    "powerlaw": "#2d5f8b",
    "wall": "#137d83",
    "wall_free_q": "#c4512d",
}
SHORT_EVENT = {
    "050525A": "050525A",
    "050922C": "050922C",
    "080319B": "080319B",
    "080413B": "080413B",
    "090618": "090618",
    "111228A": "111228A",
    "130612A": "130612A",
    "131030A": "131030A",
    "140506A": "140506A",
    "221009A": "221009A",
}

# Quantity definitions:
#   kind: "radius" (plotted in cm with opposite pc axis),
#         "time"   (plotted in days with opposite sec axis),
#         "scalar" (plotted in linear or log10 scale as stored).
#   stat_scale: "log10" if stored physical value should be log10-transformed for r/rho & trendline.
QTY_SPECS = {
    "R_bubble": {"label_cm": r"$R_{\rm bubble}$ [cm]", "label_pc": r"$R_{\rm bubble}$ [pc]", "short": r"$R_{\rm bubble}$", "kind": "radius", "stat_scale": "log10"},
    "R_eq": {"label_cm": r"$R_{\rm eq} = R_{\rm bubble}/q$ [cm]", "label_pc": r"$R_{\rm eq}$ [pc]", "short": r"$R_{\rm eq}$", "kind": "radius", "stat_scale": "log10"},
    "R_lc_min": {"label_cm": r"$R_{\rm lc,min}$ [cm]", "label_pc": r"$R_{\rm lc,min}$ [pc]", "short": r"$R_{\rm lc,min}$", "kind": "radius", "stat_scale": "log10"},
    "R_lc_max": {"label_cm": r"$R_{\rm lc,max}$ [cm]", "label_pc": r"$R_{\rm lc,max}$ [pc]", "short": r"$R_{\rm lc,max}$", "kind": "radius", "stat_scale": "log10"},
    "t_obs_min": {"label_day": r"$t_{\rm obs,min}$ [days]", "label_sec": r"$t_{\rm obs,min}$ [s]", "short": r"$t_{\rm obs,min}$", "kind": "time", "stat_scale": "log10"},
    "t_obs_max": {"label_day": r"$t_{\rm obs,max}$ [days]", "label_sec": r"$t_{\rm obs,max}$ [s]", "short": r"$t_{\rm obs,max}$", "kind": "time", "stat_scale": "log10"},
    "q": {"label": r"$q = R_{\rm polar}/R_{\rm eq}$", "short": r"$q$", "kind": "scalar", "stat_scale": "linear"},
    "n_bubble": {"label": r"$\log_{10}(n_{\rm bubble}/{\rm cm}^{-3})$", "short": r"$\log n_{\rm bubble}$", "kind": "scalar", "stat_scale": "linear"},
    "omega": {"label": r"$\omega$ (wall width param)", "short": r"$\omega$", "kind": "scalar", "stat_scale": "linear"},
    "k_eff": {"label": r"$k_{\rm eff}$ (over light curve)", "short": r"$k_{\rm eff}$", "kind": "scalar", "stat_scale": "linear"},
    "n017": {"label": r"$\log_{10}(n_{0,17}/{\rm cm}^{-3})$", "short": r"$\log n_{0,17}$", "kind": "scalar", "stat_scale": "linear"},
    "k": {"label": r"$k$ (power-law index)", "short": r"$k$", "kind": "scalar", "stat_scale": "linear"},
    "E_j_core_52": {"label": r"$\log_{10}(E_{j,{\rm core},52})$", "short": r"$\log E_{j,52}$", "kind": "scalar", "stat_scale": "linear"},
    "Gamma_0_core_avg": {"label": r"$\log_{10}(\Gamma_{0,{\rm core}})$", "short": r"$\log \Gamma_0$", "kind": "scalar", "stat_scale": "linear"},
    "eps_e": {"label": r"$\log_{10}(\epsilon_e)$", "short": r"$\log \epsilon_e$", "kind": "scalar", "stat_scale": "linear"},
    "eps_b": {"label": r"$\log_{10}(\epsilon_B)$", "short": r"$\log \epsilon_B$", "kind": "scalar", "stat_scale": "linear"},
    "p": {"label": r"$p$", "short": r"$p$", "kind": "scalar", "stat_scale": "linear"},
    "theta_c": {"label": r"$\log_{10}(\theta_c/{\rm rad})$", "short": r"$\log \theta_c$", "kind": "scalar", "stat_scale": "linear"},
    "theta_v": {"label": r"$\log_{10}(\theta_v/{\rm rad})$", "short": r"$\log \theta_v$", "kind": "scalar", "stat_scale": "linear"},
    "s": {"label": r"$s$", "short": r"$s$", "kind": "scalar", "stat_scale": "linear"},
    "ebv_source_frame": {"label": r"$E(B-V)_{\rm host}$", "short": r"$E(B-V)_{\rm host}$", "kind": "scalar", "stat_scale": "linear"},
    "z": {"label": r"Redshift $z$", "short": r"$z$", "kind": "scalar", "stat_scale": "linear"},
    "nmap_per_pt": {"label": r"$\mathrm{nmap} / N_{\rm pts}$", "short": r"$\mathrm{nmap}/N$", "kind": "scalar", "stat_scale": "linear"},
}

VARIANT_X_PARAMS = {
    "wall": ["R_bubble", "n_bubble", "omega", "k_eff"],
    "powerlaw": ["n017", "k"],
    "wall_free_q": ["R_bubble", "q", "R_eq", "n_bubble", "omega", "k_eff"],
}
OTHER_Y_PARAMS = [
    "E_j_core_52",
    "Gamma_0_core_avg",
    "eps_e",
    "eps_b",
    "p",
    "theta_c",
    "theta_v",
    "s",
    "ebv_source_frame",
    "z",
    "R_lc_min",
    "R_lc_max",
    "t_obs_min",
    "t_obs_max",
    "nmap_per_pt",
]


def add_radius_dual_axis(ax, axis: str = "x", label: str | None = None, labelsize: float = 8.0):
    """Attach a pc secondary axis opposite to a cm primary log axis."""
    if axis == "x":
        sec = ax.secondary_xaxis("top", functions=(lambda cm: cm / PC_CM, lambda pc: pc * PC_CM))
        sec.set_xlabel(label or "pc", fontsize=labelsize, labelpad=4)
        sec.tick_params(axis="x", labelsize=max(6.5, labelsize - 1.0))
        ax.tick_params(axis="x", top=False, bottom=True)
    else:
        sec = ax.secondary_yaxis("right", functions=(lambda cm: cm / PC_CM, lambda pc: pc * PC_CM))
        sec.set_ylabel(label or "pc", fontsize=labelsize, labelpad=5)
        sec.tick_params(axis="y", labelsize=max(6.5, labelsize - 1.0))
        ax.tick_params(axis="y", right=False, left=True)
    return sec


def add_time_dual_axis(ax, axis: str = "x", label: str | None = None, labelsize: float = 8.0):
    """Attach a seconds secondary axis opposite to a days primary log axis."""
    if axis == "x":
        sec = ax.secondary_xaxis("top", functions=(lambda d: d * SEC_PER_DAY, lambda s: s / SEC_PER_DAY))
        sec.set_xlabel(label or "s", fontsize=labelsize, labelpad=4)
        sec.tick_params(axis="x", labelsize=max(6.5, labelsize - 1.0))
        ax.tick_params(axis="x", top=False, bottom=True)
    else:
        sec = ax.secondary_yaxis("right", functions=(lambda d: d * SEC_PER_DAY, lambda s: s / SEC_PER_DAY))
        sec.set_ylabel(label or "s", fontsize=labelsize, labelpad=5)
        sec.tick_params(axis="y", labelsize=max(6.5, labelsize - 1.0))
        ax.tick_params(axis="y", right=False, left=True)
    return sec


def configure_axis(ax, qty_name: str, axis: str = "x", labelsize: float = 8.5):
    """Configure primary label, log scale, and opposite dual unit axis for any quantity."""
    spec = QTY_SPECS[qty_name]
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


def _qty_arrays(records: list[dict], qty_name: str):
    """Return (plot_val, plot_err_low, plot_err_high, stat_val, selected_val) arrays."""
    vals, lo_err, hi_err, stat_vals, sel_vals = [], [], [], [], []
    spec = QTY_SPECS[qty_name]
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
        sel = q.get("selected", v)
        if spec["stat_scale"] == "log10":
            sv = math.log10(v) if v > 0 else np.nan
        else:
            sv = v
        vals.append(v)
        lo_err.append(max(0.0, v - lo) if lo is not None and np.isfinite(lo) else 0.0)
        hi_err.append(max(0.0, hi - v) if hi is not None and np.isfinite(hi) else 0.0)
        stat_vals.append(sv)
        sel_vals.append(sel)
    return (
        np.asarray(vals, dtype=float),
        np.asarray(lo_err, dtype=float),
        np.asarray(hi_err, dtype=float),
        np.asarray(stat_vals, dtype=float),
        np.asarray(sel_vals, dtype=float),
    )


def load_run_record(repo_root: Path, results_root: Path, event: str, variant: str) -> dict | None:
    """Load completed run summary, diagnostics, and posterior parameters for one (event, variant)."""
    run_dir = results_root / event / variant
    comp_path = run_dir / "completed.json"
    diag_path = run_dir / "plots" / "fit_diagnostics.json"
    post_path = run_dir / "plots" / "posterior_parameters.csv"
    if not (comp_path.exists() and diag_path.exists() and post_path.exists()):
        return None

    comp = json.loads(comp_path.read_text(encoding="utf-8"))
    diag = json.loads(diag_path.read_text(encoding="utf-8"))

    # Read fixed redshift from case model.toml
    case_toml = repo_root / "campaigns" / "sycamore_3model_vegas208" / "cases" / event / "wall" / "model.toml"
    cfg = tomllib.loads(case_toml.read_text(encoding="utf-8"))
    z_val = float(next(e["value"] for e in cfg["model"] if e["name"] == "z"))

    post = {}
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

    qty = {}
    # Posterior parameters (kept in TOML fitting scale unless radius)
    for name in ("E_j_core_52", "Gamma_0_core_avg", "eps_e", "eps_b", "p", "theta_c", "theta_v", "s",
                 "n_bubble", "omega", "n017", "k", "q", "ebv_source_frame"):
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

    # R_bubble is sampled as log10(cm) -> store physical cm so axes show cm + pc cleanly
    if "R_bubble" in post:
        rb = post["R_bubble"]
        qty["R_bubble"] = {
            "val": 10.0 ** rb["median"],
            "lo": 10.0 ** rb["q16"],
            "hi": 10.0 ** rb["q84"],
            "std_log10": rb["std"],
            "selected": 10.0 ** rb["selected"],
        }

    # R_eq = R_bubble / q (for wall_free_q; use selected ratio with log10 uncertainty proxy or posterior q/R_bubble)
    if variant == "wall_free_q" and "R_bubble" in post and "q" in post:
        r_med = (10.0 ** post["R_bubble"]["median"]) / max(1e-6, post["q"]["median"])
        r_sel = (10.0 ** post["R_bubble"]["selected"]) / max(1e-6, post["q"]["selected"])
        # Conservative propagated error bar across [q16, q84] of R_bubble and q
        r_lo = (10.0 ** post["R_bubble"]["q16"]) / max(1e-6, post["q"]["q84"])
        r_hi = (10.0 ** post["R_bubble"]["q84"]) / max(1e-6, post["q"]["q16"])
        qty["R_eq"] = {"val": r_med, "lo": r_lo, "hi": r_hi, "selected": r_sel}

    # Effective k over light curve (selected + walker posterior spread)
    ek = diag.get("effective_k_over_light_curve", {}) or {}
    ek_sel = ek.get("selected") or {}
    ek_walk = ek.get("walkers") or {}
    if variant == "powerlaw" and "k" in post:
        # For powerlaw, local/effective k over light curve equals k identically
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

    # Light-curve traversed radius (cm) and observer time (days)
    r_min_cm = float(ek_sel["r_min_cm"]) if ek_sel and ek_sel.get("r_min_cm") else float(diag.get("model_mapped_radius_min_pc") or np.nan) * PC_CM
    r_max_cm = float(ek_sel["r_max_cm"]) if ek_sel and ek_sel.get("r_max_cm") else float(diag.get("model_mapped_radius_max_pc") or np.nan) * PC_CM
    qty["R_lc_min"] = {"val": r_min_cm, "selected": r_min_cm}
    qty["R_lc_max"] = {"val": r_max_cm, "selected": r_max_cm}
    qty.setdefault('k_eff', {name: float('nan') for name in ('val', 'selected', 'lo', 'hi', 'std')})

    t_min_d = float(diag["observer_time_min_days"])
    t_max_d = float(diag["observer_time_max_days"])
    qty["t_obs_min"] = {"val": t_min_d, "selected": t_min_d}
    qty["t_obs_max"] = {"val": t_max_d, "selected": t_max_d}

    n_pts = int(diag["included_points"])
    nmap = float(comp["nmap"])
    qty["z"] = {"val": z_val, "selected": z_val}
    qty["nmap_per_pt"] = {"val": nmap / max(1, n_pts), "selected": nmap / max(1, n_pts)}

    return {
        "event": event,
        "variant": variant,
        "nmap": nmap,
        "dimension": int(comp.get("dimension") or len(post)),
        "included_points": n_pts,
        "workers": int(comp.get("workers") or 0),
        "wall_hours": float(comp.get("wall_seconds_this_invocation") or 0.0) / 3600.0,
        "median_abs_resid": float(diag["median_abs_residual_in_quoted_sigma"]),
        "p90_abs_resid": float(diag["p90_abs_residual_in_quoted_sigma"]),
        "qty": qty,
        "post": post,
        "diag": diag,
    }


def compute_pair_stats(x_stat: np.ndarray, y_stat: np.ndarray) -> dict | None:
    """Compute Pearson and Spearman correlations on finite overlapping samples."""
    mask = np.isfinite(x_stat) & np.isfinite(y_stat)
    n = int(mask.sum())
    if n < 3 or np.std(x_stat[mask]) == 0.0 or np.std(y_stat[mask]) == 0.0:
        return None
    r, p_p = pearsonr(x_stat[mask], y_stat[mask])
    rho, p_s = spearmanr(x_stat[mask], y_stat[mask])
    slope, intercept = np.polyfit(x_stat[mask], y_stat[mask], 1)
    return {
        "n": n,
        "pearson_r": float(r),
        "pearson_p": float(p_p),
        "spearman_rho": float(rho),
        "spearman_p": float(p_s),
        "slope": float(slope),
        "intercept": float(intercept),
    }


def _draw_corr_panel(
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
    *,
    labelsize: float = 8.5,
    annot_size: float = 6.5,
    stat_size: float = 7.2,
) -> dict | None:
    """Render one cross-event scatter + errorbar correlation panel and return stats."""
    color = VARIANT_COLORS[variant]
    y_val, y_lo, y_hi, y_stat, _ = _qty_arrays(records, y_name)
    mask = valid_x & np.isfinite(y_val)
    stats = compute_pair_stats(x_stat, y_stat)

    configure_axis(ax, x_name, "x", labelsize=labelsize)
    configure_axis(ax, y_name, "y", labelsize=labelsize)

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
            markersize=5.8, alpha=0.88, zorder=4,
        )
        if QTY_SPECS[x_name]["kind"] != "scalar":
            pos_x_lo = np.where((xv - xerr_lo) > 0.1 * xv, xv - xerr_lo, 0.35 * xv)
            ax.set_xlim(float(pos_x_lo.min()) * 0.55, float((xv + xerr_hi).max()) * 2.2)
        if QTY_SPECS[y_name]["kind"] != "scalar":
            pos_y_lo = np.where((yv - yerr_lo) > 0.1 * yv, yv - yerr_lo, 0.35 * yv)
            ax.set_ylim(float(pos_y_lo.min()) * 0.5, float((yv + yerr_hi).max()) * 2.8)
        else:
            yspan = max(1e-6, float((yv + yerr_hi).max() - (yv - yerr_lo).min()))
            ax.set_ylim(float((yv - yerr_lo).min()) - 0.12 * yspan, float((yv + yerr_hi).max()) + 0.36 * yspan)

        for rec, xp, yp in zip([r for r, m in zip(records, mask) if m], xv, yv):
            ax.annotate(
                SHORT_EVENT[rec["event"]],
                (xp, yp),
                xytext=(4, 3),
                textcoords="offset points",
                fontsize=annot_size,
                color="#222222",
                alpha=0.88,
            )

        if stats is not None and (abs(stats["pearson_r"]) >= 0.45 or abs(stats["spearman_rho"]) >= 0.50 or stats["spearman_p"] < 0.15):
            xs_grid = np.linspace(float(x_stat[mask].min()), float(x_stat[mask].max()), 50)
            ys_grid = stats["slope"] * xs_grid + stats["intercept"]
            xp_line = (10.0 ** xs_grid) if QTY_SPECS[x_name]["stat_scale"] == "log10" else xs_grid
            yp_line = (10.0 ** ys_grid) if QTY_SPECS[y_name]["stat_scale"] == "log10" else ys_grid
            ax.plot(xp_line, yp_line, color="#c4512d" if variant != "wall_free_q" else "#1f2b3a", ls="--", lw=1.4, alpha=0.85, zorder=3)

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
    ax.grid(alpha=0.22, which="both" if (QTY_SPECS[x_name]["kind"] != "scalar" or QTY_SPECS[y_name]["kind"] != "scalar") else "major")
    return stats


def plot_x_param_correlations(
    records: list[dict],
    variant: str,
    x_name: str,
    y_names: list[str],
    out_dir: Path,
) -> list[dict]:
    """Create both full-grid overview and 2x2 paginated cross-event correlation figures."""
    x_val, x_lo, x_hi, x_stat, _ = _qty_arrays(records, x_name)
    valid_x = np.isfinite(x_val)
    if valid_x.sum() < 3:
        return []

    ncols = 4
    nrows = math.ceil(len(y_names) / ncols)
    fig, axes = plt.subplots(nrows, ncols, figsize=(19.5, 4.7 * nrows))
    axes_flat = np.atleast_1d(axes).ravel()
    rows_out = []

    for idx, y_name in enumerate(y_names):
        stats = _draw_corr_panel(
            axes_flat[idx], records, variant, x_name, y_name,
            x_val, x_lo, x_hi, x_stat, valid_x,
            labelsize=8.5, annot_size=6.5, stat_size=7.2,
        )
        if stats is not None:
            rows_out.append({"variant": variant, "x_param": x_name, "y_param": y_name, **stats})

    for j in range(len(y_names), len(axes_flat)):
        axes_flat[j].axis("off")

    x_disp = QTY_SPECS[x_name]["short"]
    n_valid = int(valid_x.sum())
    fig.suptitle(
        f"{VARIANT_TITLES[variant]} — Cross-Event Correlations for {x_disp} (N = {n_valid} GRBs)",
        fontsize=14, y=0.995,
    )
    fig.subplots_adjust(left=0.055, right=0.955, top=0.92, bottom=0.05, hspace=0.58, wspace=0.52)
    stem = out_dir / f"corr_{x_name}"
    fig.savefig(stem.with_suffix(".png"), dpi=180, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)

    # Paginated 2x2 pages (max 4 legible panels per PDF page)
    pages_dir = out_dir / "corr_pages"
    pages_dir.mkdir(parents=True, exist_ok=True)
    for old_page in pages_dir.glob(f"corr_{x_name}_p*.*"):
        old_page.unlink()

    page_size = 4
    total_pages = math.ceil(len(y_names) / page_size)
    for page_idx in range(total_pages):
        chunk = y_names[page_idx * page_size : (page_idx + 1) * page_size]
        fig_p, axes_p = plt.subplots(2, 2, figsize=(12.2, 9.2))
        axes_p_flat = np.atleast_1d(axes_p).ravel()
        for k, y_name in enumerate(chunk):
            _draw_corr_panel(
                axes_p_flat[k], records, variant, x_name, y_name,
                x_val, x_lo, x_hi, x_stat, valid_x,
                labelsize=9.5, annot_size=8.0, stat_size=8.2,
            )
        for k in range(len(chunk), 4):
            axes_p_flat[k].axis("off")
        fig_p.suptitle(
            f"{VARIANT_TITLES[variant]} — {x_disp} Correlations (N = {n_valid}, Page {page_idx + 1}/{total_pages})",
            fontsize=13, y=0.99,
        )
        fig_p.subplots_adjust(left=0.08, right=0.92, top=0.90, bottom=0.07, hspace=0.48, wspace=0.42)
        p_stem = pages_dir / f"corr_{x_name}_p{page_idx + 1}"
        fig_p.savefig(p_stem.with_suffix(".png"), dpi=180, bbox_inches="tight")
        fig_p.savefig(p_stem.with_suffix(".pdf"), bbox_inches="tight")
        plt.close(fig_p)

    return rows_out


def plot_correlation_heatmaps(records: list[dict], variant: str, param_list: list[str], out_dir: Path) -> None:
    """Create annotated Spearman & Pearson correlation heatmaps across events."""
    n = len(param_list)
    mat_r = np.full((n, n), np.nan)
    mat_pr = np.full((n, n), np.nan)
    mat_rho = np.full((n, n), np.nan)
    mat_ps = np.full((n, n), np.nan)

    stat_cols = {}
    for p in param_list:
        _, _, _, s, _ = _qty_arrays(records, p)
        stat_cols[p] = s

    for i, pi in enumerate(param_list):
        for j, pj in enumerate(param_list):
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

    labels = [QTY_SPECS[p]["short"] for p in param_list]
    for metric_name, val_mat, p_mat, fname in [
        ("Spearman rank correlation ρ", mat_rho, mat_ps, "correlation_heatmap_spearman"),
        ("Pearson linear correlation r", mat_r, mat_pr, "correlation_heatmap_pearson"),
    ]:
        fig, ax = plt.subplots(figsize=(13.5, 11.2))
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
                ax.text(j, i, f"{val:.2f}{star}", ha="center", va="center", fontsize=6.5, color=txt_col)
        cbar = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03)
        cbar.set_label(metric_name, fontsize=10)
        ax.set_title(
            f"{VARIANT_TITLES[variant]}: {metric_name} across N={len(records)} events (* p<0.05, ** p<0.01)",
            fontsize=12, pad=12,
        )
        fig.tight_layout()
        fig.savefig((out_dir / fname).with_suffix(".png"), dpi=200, bbox_inches="tight")
        fig.savefig((out_dir / fname).with_suffix(".pdf"), bbox_inches="tight")
        plt.close(fig)


def make_comparison_plots(by_event: dict[str, dict[str, dict]], comp_dir: Path) -> list[dict]:
    """Generate cross-model comparisons for nmap, effective k, radius, and observer time."""
    comp_dir.mkdir(parents=True, exist_ok=True)
    delta_rows = []
    for ev in EVENTS:
        pl = by_event.get(ev, {}).get("powerlaw")
        wl = by_event.get(ev, {}).get("wall")
        fq = by_event.get(ev, {}).get("wall_free_q")
        row = {"event": ev}
        if pl:
            row.update({
                "nmap_powerlaw": pl["nmap"],
                "k_eff_powerlaw": pl["qty"]["k_eff"]["val"],
                "k_eff_powerlaw_q16": pl["qty"]["k_eff"]["lo"],
                "k_eff_powerlaw_q84": pl["qty"]["k_eff"]["hi"],
                "r_lc_min_cm_powerlaw": pl["qty"]["R_lc_min"]["val"],
                "r_lc_max_cm_powerlaw": pl["qty"]["R_lc_max"]["val"],
                "t_obs_min_days": pl["qty"]["t_obs_min"]["val"],
                "t_obs_max_days": pl["qty"]["t_obs_max"]["val"],
            })
        if wl:
            row.update({
                "nmap_wall": wl["nmap"],
                "k_eff_wall": wl["qty"]["k_eff"]["val"],
                "k_eff_wall_q16": wl["qty"]["k_eff"]["lo"],
                "k_eff_wall_q84": wl["qty"]["k_eff"]["hi"],
                "r_lc_min_cm_wall": wl["qty"]["R_lc_min"]["val"],
                "r_lc_max_cm_wall": wl["qty"]["R_lc_max"]["val"],
                "r_bubble_cm_wall": wl["qty"]["R_bubble"]["val"],
                "r_bubble_pc_wall": wl["qty"]["R_bubble"]["val"] / PC_CM,
                "n_bubble_log10_wall": wl["qty"]["n_bubble"]["val"],
                "omega_wall": wl["qty"]["omega"]["val"],
            })
        if fq:
            row.update({
                "nmap_free_q": fq["nmap"],
                "k_eff_free_q": fq["qty"]["k_eff"]["val"],
                "k_eff_free_q_q16": fq["qty"]["k_eff"]["lo"],
                "k_eff_free_q_q84": fq["qty"]["k_eff"]["hi"],
                "r_lc_min_cm_free_q": fq["qty"]["R_lc_min"]["val"],
                "r_lc_max_cm_free_q": fq["qty"]["R_lc_max"]["val"],
                "r_bubble_cm_free_q": fq["qty"]["R_bubble"]["val"],
                "r_bubble_pc_free_q": fq["qty"]["R_bubble"]["val"] / PC_CM,
                "q_med_free_q": fq["qty"]["q"]["val"],
                "q_selected_free_q": fq["qty"]["q"]["selected"],
                "r_eq_cm_free_q": fq["qty"]["R_eq"]["val"],
                "r_eq_pc_free_q": fq["qty"]["R_eq"]["val"] / PC_CM,
            })
        if pl and wl:
            row["dnmap_wall_minus_pl"] = wl["nmap"] - pl["nmap"]
            row["daic_wall_minus_pl"] = (wl["nmap"] - pl["nmap"]) + 2.0 * (wl["dimension"] - pl["dimension"])
            row["dk_eff_wall_minus_pl"] = wl["qty"]["k_eff"]["val"] - pl["qty"]["k_eff"]["val"]
        if wl and fq:
            row["dnmap_freeq_minus_wall"] = fq["nmap"] - wl["nmap"]
            row["daic_freeq_minus_wall"] = (fq["nmap"] - wl["nmap"]) + 2.0 * (fq["dimension"] - wl["dimension"])
            row["dk_eff_freeq_minus_wall"] = fq["qty"]["k_eff"]["val"] - wl["qty"]["k_eff"]["val"]
        if pl and fq:
            row["dnmap_freeq_minus_pl"] = fq["nmap"] - pl["nmap"]
        delta_rows.append(row)

    # Write model_deltas.csv
    fieldnames = []
    for r in delta_rows:
        for k in r.keys():
            if k not in fieldnames:
                fieldnames.append(k)
    with (comp_dir / "model_deltas.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(delta_rows)

    # 1. nmap_comparison
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.8))
    x = np.arange(len(delta_rows))
    dn_w_pl = [r.get("dnmap_wall_minus_pl", np.nan) for r in delta_rows]
    bar_cols = ["#137d83" if np.isfinite(v) and v < 0 else "#c4512d" for v in dn_w_pl]
    bars = axes[0].bar(x, dn_w_pl, color=bar_cols, alpha=0.88, edgecolor="white")
    axes[0].axhline(0.0, color="#222222", lw=1.1)
    axes[0].axhline(-2.0, color="#137d83", ls=":", lw=1.0, label=r"$\Delta \mathrm{AIC} = 0$ threshold ($\Delta\mathrm{nmap} = -2$)")
    for b, v in zip(bars, dn_w_pl):
        if np.isfinite(v):
            va = "bottom" if v >= 0 else "top"
            dy = 12 if v >= 0 else -12
            axes[0].annotate(f"{v:+.1f}", (b.get_x() + b.get_width() / 2, v), xytext=(0, 3 if v >= 0 else -11),
                             textcoords="offset points", ha="center", fontsize=7.5)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([r["event"] for r in delta_rows], rotation=35, ha="right", fontsize=8.5)
    axes[0].set_ylabel(r"$\Delta \mathrm{nmap} = \mathrm{nmap}_{\rm wall} - \mathrm{nmap}_{\rm powerlaw}$ ($\approx \Delta \chi^2$; negative = wall better)")
    axes[0].set_title(r"Spherical Wall ($q=1$) vs Power-Law CSM (N = 10 bursts)")
    axes[0].grid(axis="y", alpha=0.22)
    axes[0].legend(loc="best", fontsize=8)

    fq_rows = [r for r in delta_rows if "dnmap_freeq_minus_wall" in r]
    xfq = np.arange(len(fq_rows))
    dn_fq_w = [r["dnmap_freeq_minus_wall"] for r in fq_rows]
    fq_cols = ["#137d83" if v < 0 else "#c4512d" for v in dn_fq_w]
    bars2 = axes[1].bar(xfq, dn_fq_w, color=fq_cols, alpha=0.88, edgecolor="white")
    axes[1].axhline(0.0, color="#222222", lw=1.1)
    axes[1].axhline(-2.0, color="#137d83", ls=":", lw=1.0, label=r"$\Delta \mathrm{AIC} = 0$ threshold ($\Delta\mathrm{nmap} = -2$)")
    for b, r_row, v in zip(bars2, fq_rows, dn_fq_w):
        axes[1].annotate(f"{v:+.1f}\n(q={r_row['q_selected_free_q']:.2f})",
                         (b.get_x() + b.get_width() / 2, v),
                         xytext=(0, 4 if v >= 0 else -20),
                         textcoords="offset points", ha="center", fontsize=7.5)
    axes[1].set_xticks(xfq)
    axes[1].set_xticklabels([r["event"] for r in fq_rows], rotation=35, ha="right", fontsize=8.5)
    axes[1].set_ylabel(r"$\Delta \mathrm{nmap} = \mathrm{nmap}_{\rm free\,q} - \mathrm{nmap}_{\rm wall}$ (negative = free $q$ better)")
    axes[1].set_title(f"Free-q Wall vs Spherical Wall (N = {len(fq_rows)}/10 completed bursts)")
    axes[1].grid(axis="y", alpha=0.22)
    axes[1].legend(loc="best", fontsize=8)

    fig.suptitle("Model Fit Quality Comparison (nmap = -2 max log posterior)", fontsize=13, y=1.01)
    fig.tight_layout()
    fig.savefig(comp_dir / "nmap_comparison.png", dpi=200, bbox_inches="tight")
    fig.savefig(comp_dir / "nmap_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 2. effective_k_comparison
    fig, axes = plt.subplots(1, 2, figsize=(15.5, 5.8))
    width = 0.26
    for idx_v, (var, offset) in enumerate([("powerlaw", -width), ("wall", 0.0), ("wall_free_q", width)]):
        ys = []
        yerr_lo = []
        yerr_hi = []
        xs = []
        for i, ev in enumerate(EVENTS):
            rec = by_event.get(ev, {}).get(var)
            if rec is None or "k_eff" not in rec["qty"]:
                continue
            ke = rec["qty"]["k_eff"]
            v = ke["val"]
            xs.append(i + offset)
            ys.append(v)
            yerr_lo.append(max(0.0, v - ke["lo"]))
            yerr_hi.append(max(0.0, ke["hi"] - v))
        axes[0].bar(xs, ys, width=width, color=VARIANT_COLORS[var], alpha=0.85, label=VARIANT_TITLES[var])
        axes[0].errorbar(xs, ys, yerr=[yerr_lo, yerr_hi], fmt="none", ecolor="#222222", elinewidth=0.9, capsize=2)
    axes[0].axhline(0.0, color="0.4", ls=":", lw=1.0, label="ISM (k = 0)")
    axes[0].axhline(2.0, color="0.2", ls="--", lw=1.0, label="Wind (k = 2)")
    axes[0].set_xticks(np.arange(len(EVENTS)))
    axes[0].set_xticklabels(EVENTS, rotation=35, ha="right", fontsize=8.5)
    axes[0].set_ylabel(r"Effective density slope $k_{\rm eff}$ ($n \propto r^{-k_{\rm eff}}$ over light curve)")
    axes[0].set_title("Effective k per Event Across Models (with q16–q84 spread)")
    axes[0].grid(axis="y", alpha=0.22)
    axes[0].legend(loc="lower left", fontsize=7.5)

    # Panel B: wall & free-q k_eff vs powerlaw k
    for var, marker in [("wall", "o"), ("wall_free_q", "s")]:
        x_pl, y_var, evs = [], [], []
        for ev in EVENTS:
            pl = by_event.get(ev, {}).get("powerlaw")
            vr = by_event.get(ev, {}).get(var)
            if pl and vr:
                x_pl.append(pl["qty"]["k_eff"]["val"])
                y_var.append(vr["qty"]["k_eff"]["val"])
                evs.append(ev)
        axes[1].scatter(x_pl, y_var, marker=marker, s=55, color=VARIANT_COLORS[var], label=VARIANT_TITLES[var], zorder=4)
        for xp, yp, ev in zip(x_pl, y_var, evs):
            axes[1].annotate(ev, (xp, yp), xytext=(4, 3), textcoords="offset points", fontsize=7)
    lims = [min(-14.5, float(axes[1].get_xlim()[0]), float(axes[1].get_ylim()[0])), 3.0]
    axes[1].plot(lims, lims, "k:", lw=1.1, label="1:1")
    axes[1].axhline(0.0, color="0.5", ls=":", lw=0.9)
    axes[1].axvline(0.0, color="0.5", ls=":", lw=0.9)
    axes[1].set_xlabel(r"$k_{\rm powerlaw}$")
    axes[1].set_ylabel(r"$k_{\rm eff}$ (Wall models)")
    axes[1].set_title("Power-Law Slope vs Wall Effective Slope")
    axes[1].grid(alpha=0.22)
    axes[1].legend(loc="best", fontsize=8)

    fig.suptitle("Effective Density Slope $k_{\\rm eff}$ Across Models", fontsize=13, y=1.01)
    fig.tight_layout()
    fig.savefig(comp_dir / "effective_k_comparison.png", dpi=200, bbox_inches="tight")
    fig.savefig(comp_dir / "effective_k_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 3. radius_comparison (cm bottom / pc top on BOTH panels!)
    fig, axes = plt.subplots(1, 2, figsize=(16.5, 6.8))
    y_positions = np.arange(len(EVENTS))[::-1]
    for i, ev in enumerate(EVENTS):
        y0 = y_positions[i]
        for dy, var in [(+0.24, "powerlaw"), (0.0, "wall"), (-0.24, "wall_free_q")]:
            rec = by_event.get(ev, {}).get(var)
            if rec is None:
                continue
            r1 = rec["qty"]["R_lc_min"]["val"]
            r2 = rec["qty"]["R_lc_max"]["val"]
            axes[0].plot([r1, r2], [y0 + dy, y0 + dy], color=VARIANT_COLORS[var], lw=4.0, solid_capstyle="butt",
                         label=f"{VARIANT_TITLES[var]} traversed range" if i == 0 else None)
            if "R_bubble" in rec["qty"]:
                rb = rec["qty"]["R_bubble"]["selected"]
                axes[0].scatter([rb], [y0 + dy], marker="D", s=34, color="white", edgecolor=VARIANT_COLORS[var], linewidth=1.6, zorder=6,
                                label=r"Selected $R_{\rm bubble}$" if (i == 0 and var == "wall") else None)
            if "R_eq" in rec["qty"]:
                req = rec["qty"]["R_eq"]["selected"]
                axes[0].scatter([req], [y0 + dy], marker="^", s=38, color="#f2a900", edgecolor="#222222", linewidth=0.8, zorder=7,
                                label=r"Free-$q$ $R_{\rm eq} = R_{\rm bubble}/q$" if (i == 0 and var == "wall_free_q") else None)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y_positions)
    axes[0].set_yticklabels(EVENTS, fontsize=9)
    axes[0].set_xlabel(r"Radius [cm]", fontsize=10)
    add_radius_dual_axis(axes[0], "x", r"Radius [pc]", labelsize=9.5)
    axes[0].set_title(r"Traversed Light-Curve Shock Radius Span & $R_{\rm bubble}$", pad=22)
    axes[0].grid(axis="x", alpha=0.22, which="both")
    axes[0].legend(loc="upper left", fontsize=7.5, framealpha=0.92)

    # Panel B: R_lc_max wall & wall_free_q vs powerlaw (cm + pc on both axes!)
    all_r = []
    for var, marker in [("wall", "o"), ("wall_free_q", "s")]:
        xr, yr, evs = [], [], []
        for ev in EVENTS:
            pl = by_event.get(ev, {}).get("powerlaw")
            vr = by_event.get(ev, {}).get(var)
            if pl and vr:
                x_v = pl["qty"]["R_lc_max"]["val"]
                y_v = vr["qty"]["R_lc_max"]["val"]
                xr.append(x_v); yr.append(y_v); evs.append(ev)
                all_r.extend([x_v, y_v])
        axes[1].scatter(xr, yr, marker=marker, s=55, color=VARIANT_COLORS[var], label=VARIANT_TITLES[var], zorder=5)
        for xv, yv, ev in zip(xr, yr, evs):
            axes[1].annotate(ev, (xv, yv), xytext=(4, 3), textcoords="offset points", fontsize=7)
    rlo = min(all_r) * 0.6
    rhi = max(all_r) * 1.6
    axes[1].plot([rlo, rhi], [rlo, rhi], "k:", lw=1.1, label="1:1")
    axes[1].set_xlim(rlo, rhi)
    axes[1].set_ylim(rlo, rhi)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"Power-Law $R_{\rm lc,max}$ [cm]", fontsize=10)
    axes[1].set_ylabel(r"Wall $R_{\rm lc,max}$ [cm]", fontsize=10)
    add_radius_dual_axis(axes[1], "x", r"Power-Law $R_{\rm lc,max}$ [pc]", labelsize=9.5)
    add_radius_dual_axis(axes[1], "y", r"Wall $R_{\rm lc,max}$ [pc]", labelsize=9.5)
    axes[1].set_title(r"Maximum Shock Radius: Wall Models vs Power-Law", pad=22)
    axes[1].grid(alpha=0.22, which="both")
    axes[1].legend(loc="upper left", fontsize=8)

    fig.suptitle("Blast-Wave Radius Comparison Across Models", fontsize=13.5, y=1.08)
    fig.subplots_adjust(wspace=0.38, top=0.84)
    fig.savefig(comp_dir / "radius_comparison.png", dpi=200, bbox_inches="tight")
    fig.savefig(comp_dir / "radius_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    # 4. time_vs_radius_comparison (days/seconds on x-axis, cm/pc on y-axis!)
    fig, axes = plt.subplots(1, 2, figsize=(16.5, 6.2))
    # Panel A: Observer time range per event (days bottom, seconds top)
    for i, ev in enumerate(EVENTS):
        rec = by_event.get(ev, {}).get("wall") or by_event.get(ev, {}).get("powerlaw")
        if rec:
            t1 = rec["qty"]["t_obs_min"]["val"]
            t2 = rec["qty"]["t_obs_max"]["val"]
            axes[0].plot([t1, t2], [y_positions[i], y_positions[i]], color="#3d4c7a", lw=4.0, solid_capstyle="butt")
            axes[0].scatter([t1, t2], [y_positions[i], y_positions[i]], color="#3d4c7a", s=26)
    axes[0].set_xscale("log")
    axes[0].set_yticks(y_positions)
    axes[0].set_yticklabels(EVENTS, fontsize=9)
    axes[0].set_xlabel("Observer time [days]", fontsize=10)
    add_time_dual_axis(axes[0], "x", "Observer time [s]", labelsize=9.5)
    axes[0].set_title("Observed Light-Curve Time Span by Burst", pad=22)
    axes[0].grid(axis="x", alpha=0.22, which="both")

    # Panel B: t_obs_max (days/sec) vs R_lc_max (cm/pc) across all 3 models
    for var, marker in [("powerlaw", "^"), ("wall", "o"), ("wall_free_q", "s")]:
        tx, ry, evs = [], [], []
        for ev in EVENTS:
            rec = by_event.get(ev, {}).get(var)
            if rec:
                tx.append(rec["qty"]["t_obs_max"]["val"])
                ry.append(rec["qty"]["R_lc_max"]["val"])
                evs.append(ev)
        axes[1].scatter(tx, ry, marker=marker, s=55, color=VARIANT_COLORS[var], alpha=0.88, label=VARIANT_TITLES[var], zorder=4)
        if var == "wall":
            for xv, yv, ev in zip(tx, ry, evs):
                axes[1].annotate(ev, (xv, yv), xytext=(4, 3), textcoords="offset points", fontsize=7)
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_xlabel(r"$t_{\rm obs,max}$ [days]", fontsize=10)
    axes[1].set_ylabel(r"$R_{\rm lc,max}$ [cm]", fontsize=10)
    add_time_dual_axis(axes[1], "x", r"$t_{\rm obs,max}$ [s]", labelsize=9.5)
    add_radius_dual_axis(axes[1], "y", r"$R_{\rm lc,max}$ [pc]", labelsize=9.5)
    axes[1].set_title("End Observer Time vs Maximum Forward-Shock Radius", pad=22)
    axes[1].grid(alpha=0.22, which="both")
    axes[1].legend(loc="lower right", fontsize=8)

    fig.suptitle("Observer Time vs Shock Radius Across Models", fontsize=13.5, y=1.08)
    fig.subplots_adjust(wspace=0.35, top=0.84)
    fig.savefig(comp_dir / "time_vs_radius_comparison.png", dpi=200, bbox_inches="tight")
    fig.savefig(comp_dir / "time_vs_radius_comparison.pdf", bbox_inches="tight")
    plt.close(fig)

    return delta_rows


def write_summary_csv(all_records: list[dict], out_path: Path) -> None:
    """Write flat CSV summarizing all completed (event, variant) runs."""
    cols = [
        "event", "variant", "dimension", "included_points", "nmap", "nmap_per_pt", "wall_hours",
        "z", "t_obs_min_days", "t_obs_min_sec", "t_obs_max_days", "t_obs_max_sec",
        "r_lc_min_cm", "r_lc_min_pc", "r_lc_max_cm", "r_lc_max_pc",
        "k_eff_selected", "k_eff_walker_med", "k_eff_walker_std",
        "R_bubble_log10_cm_med", "R_bubble_cm_med", "R_bubble_pc_med", "R_bubble_log10_std",
        "q_med", "q_std", "q_selected", "R_eq_cm_med", "R_eq_pc_med",
        "n_bubble_log10_med", "n_bubble_log10_std", "omega_med", "omega_std",
        "n017_log10_med", "n017_log10_std", "k_med", "k_std",
        "E_j_core_52_log10_med", "Gamma_0_core_avg_log10_med", "eps_e_log10_med", "eps_b_log10_med",
        "p_med", "theta_c_log10_med", "theta_v_log10_med", "s_med", "ebv_source_frame_med",
    ]
    rows = []
    for rec in all_records:
        q = rec["qty"]
        p = rec["post"]
        rb_cm = q["R_bubble"]["val"] if "R_bubble" in q else None
        req_cm = q["R_eq"]["val"] if "R_eq" in q else None
        row = {
            "event": rec["event"],
            "variant": rec["variant"],
            "dimension": rec["dimension"],
            "included_points": rec["included_points"],
            "nmap": rec["nmap"],
            "nmap_per_pt": q["nmap_per_pt"]["val"],
            "wall_hours": rec["wall_hours"],
            "z": q["z"]["val"],
            "t_obs_min_days": q["t_obs_min"]["val"],
            "t_obs_min_sec": q["t_obs_min"]["val"] * SEC_PER_DAY,
            "t_obs_max_days": q["t_obs_max"]["val"],
            "t_obs_max_sec": q["t_obs_max"]["val"] * SEC_PER_DAY,
            "r_lc_min_cm": q["R_lc_min"]["val"],
            "r_lc_min_pc": q["R_lc_min"]["val"] / PC_CM,
            "r_lc_max_cm": q["R_lc_max"]["val"],
            "r_lc_max_pc": q["R_lc_max"]["val"] / PC_CM,
            "k_eff_selected": q["k_eff"]["selected"],
            "k_eff_walker_med": q["k_eff"].get("walker_med"),
            "k_eff_walker_std": q["k_eff"].get("std"),
            "R_bubble_log10_cm_med": p["R_bubble"]["median"] if "R_bubble" in p else None,
            "R_bubble_cm_med": rb_cm,
            "R_bubble_pc_med": rb_cm / PC_CM if rb_cm else None,
            "R_bubble_log10_std": p["R_bubble"]["std"] if "R_bubble" in p else None,
            "q_med": p["q"]["median"] if "q" in p else None,
            "q_std": p["q"]["std"] if "q" in p else None,
            "q_selected": p["q"]["selected"] if "q" in p else None,
            "R_eq_cm_med": req_cm,
            "R_eq_pc_med": req_cm / PC_CM if req_cm else None,
            "n_bubble_log10_med": p["n_bubble"]["median"] if "n_bubble" in p else None,
            "n_bubble_log10_std": p["n_bubble"]["std"] if "n_bubble" in p else None,
            "omega_med": p["omega"]["median"] if "omega" in p else None,
            "omega_std": p["omega"]["std"] if "omega" in p else None,
            "n017_log10_med": p["n017"]["median"] if "n017" in p else None,
            "n017_log10_std": p["n017"]["std"] if "n017" in p else None,
            "k_med": p["k"]["median"] if "k" in p else None,
            "k_std": p["k"]["std"] if "k" in p else None,
            "E_j_core_52_log10_med": p["E_j_core_52"]["median"],
            "Gamma_0_core_avg_log10_med": p["Gamma_0_core_avg"]["median"],
            "eps_e_log10_med": p["eps_e"]["median"],
            "eps_b_log10_med": p["eps_b"]["median"],
            "p_med": p["p"]["median"],
            "theta_c_log10_med": p["theta_c"]["median"],
            "theta_v_log10_med": p["theta_v"]["median"],
            "s_med": p["s"]["median"],
            "ebv_source_frame_med": p["ebv_source_frame"]["median"] if "ebv_source_frame" in p else None,
        }
        rows.append(row)

    with out_path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=cols)
        writer.writeheader()
        writer.writerows(rows)


def write_markdown_report(
    by_variant: dict[str, list[dict]],
    corr_by_variant: dict[str, list[dict]],
    delta_rows: list[dict],
    out_path: Path,
) -> None:
    """Write concise Markdown analysis report summarizing correlations and model comparisons."""
    lines = [
        "# Sycamore Cross-Event Wall vs Power-Law vs Free-q Analysis Report",
        "",
        "## Dataset Coverage",
        "",
    ]
    for var in VARIANTS:
        evs = [r["event"] for r in by_variant.get(var, [])]
        lines.append(f"- **{VARIANT_TITLES[var]}** (`{var}`): **{len(evs)}/10** completed bursts ({', '.join(evs)})")

    lines.extend([
        "",
        "## Cross-Model Comparison (`nmap`, Effective $k$, Shock Radius)",
        "",
        "| Event | `nmap` (PL) | `nmap` (Wall q=1) | `Δnmap` (Wall−PL) | `nmap` (Free-q) | `Δnmap` (FreeQ−Wall) | $k_{\\rm pl}$ | $k_{\\rm eff}$ (Wall) | $k_{\\rm eff}$ (Free-q) | $R_{\\rm bubble}$ [pc] (Wall) | $q_{\\rm best}$ (Free-q) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for r in delta_rows:
        n_pl = f"{r['nmap_powerlaw']:.2f}" if "nmap_powerlaw" in r else "—"
        n_wl = f"{r['nmap_wall']:.2f}" if "nmap_wall" in r else "—"
        d_wp = f"{r['dnmap_wall_minus_pl']:+.2f}" if "dnmap_wall_minus_pl" in r else "—"
        n_fq = f"{r['nmap_free_q']:.2f}" if "nmap_free_q" in r else "—"
        d_fw = f"{r['dnmap_freeq_minus_wall']:+.2f}" if "dnmap_freeq_minus_wall" in r else "—"
        k_pl = f"{r['k_eff_powerlaw']:.2f}" if "k_eff_powerlaw" in r else "—"
        k_wl = f"{r['k_eff_wall']:.2f}" if "k_eff_wall" in r else "—"
        k_fq = f"{r['k_eff_free_q']:.2f}" if "k_eff_free_q" in r else "—"
        rb_w = f"{r['r_bubble_pc_wall']:.3f}" if "r_bubble_pc_wall" in r else "—"
        q_fq = f"{r['q_selected_free_q']:.2f}" if "q_selected_free_q" in r else "—"
        lines.append(f"| {r['event']} | {n_pl} | {n_wl} | {d_wp} | {n_fq} | {d_fw} | {k_pl} | {k_wl} | {k_fq} | {rb_w} | {q_fq} |")

    for var in VARIANTS:
        rows = sorted(corr_by_variant.get(var, []), key=lambda r: (r["spearman_p"], -abs(r["spearman_rho"])))
        lines.extend([
            "",
            f"## Strongest Cross-Event Correlations — {VARIANT_TITLES[var]} (N={len(by_variant.get(var, []))})",
            "",
            "| Medium/Wall Param | Other Param | N | Pearson r (p) | Spearman ρ (p) |",
            "|---|---|---:|---:|---:|",
        ])
        for cr in rows[:12]:
            sig = "**" if cr["spearman_p"] < 0.01 else ("*" if cr["spearman_p"] < 0.05 else "")
            lines.append(
                f"| `{cr['x_param']}` | `{cr['y_param']}` | {cr['n']} | "
                f"{cr['pearson_r']:+.3f} ({cr['pearson_p']:.3g}) | "
                f"{cr['spearman_rho']:+.3f} ({cr['spearman_p']:.3g}){sig} |"
            )

    with out_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-root",
        type=Path,
        default=Path(__file__).resolve().parents[2] / "results" / "sycamore_3model_vegas208",
        help="Results root directory containing <EVENT>/<VARIANT>/",
    )
    args = parser.parse_args()

    repo_root = Path(__file__).resolve().parents[2]
    results_root = args.results_root.resolve()
    analysis_root = results_root / "analysis"
    analysis_root.mkdir(parents=True, exist_ok=True)

    all_records = []
    by_event = {}
    by_variant = {v: [] for v in VARIANTS}

    for ev in EVENTS:
        for var in VARIANTS:
            rec = load_run_record(repo_root, results_root, ev, var)
            if rec is None:
                continue
            all_records.append(rec)
            by_event.setdefault(ev, {})[var] = rec
            by_variant[var].append(rec)

    write_summary_csv(all_records, analysis_root / "all_runs_summary.csv")

    corr_by_variant = {}
    for var in VARIANTS:
        recs = by_variant[var]
        if len(recs) < 3:
            continue
        var_dir = analysis_root / var
        var_dir.mkdir(parents=True, exist_ok=True)

        x_params = VARIANT_X_PARAMS[var]
        corr_rows = []
        for xp in x_params:
            # Also include correlations between wall/medium parameters and all other parameters
            extra_x = [p for p in x_params if p != xp]
            y_targets = extra_x + OTHER_Y_PARAMS
            corr_rows.extend(plot_x_param_correlations(recs, var, xp, y_targets, var_dir))

        corr_rows.sort(key=lambda r: (r["spearman_p"], -abs(r["spearman_rho"])))
        if corr_rows:
            with (var_dir / "correlations.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=list(corr_rows[0].keys()))
                writer.writeheader()
                writer.writerows(corr_rows)
        corr_by_variant[var] = corr_rows

        heatmap_params = x_params + OTHER_Y_PARAMS
        plot_correlation_heatmaps(recs, var, heatmap_params, var_dir)

    delta_rows = make_comparison_plots(by_event, analysis_root / "model_comparison")
    write_markdown_report(by_variant, corr_by_variant, delta_rows, analysis_root / "ANALYSIS_REPORT.md")
    print(f"ANALYSIS_COMPLETE -> {analysis_root}")


if __name__ == "__main__":
    main()
