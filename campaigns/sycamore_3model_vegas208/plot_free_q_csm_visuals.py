#!/usr/bin/env python3
"""Generate 2D meridional, 3D cutaway, scale-comparison, and per-burst CSM visualizations for Sycamore wall_free_q fits."""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, MaxNLocator, ScalarFormatter
from mpl_toolkits.axes_grid1 import make_axes_locatable
import numpy as np

# Ensure WallVegasAMpy/VegasJetFit is importable when invoked from any working directory.
REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from jetfit.models.spheroidShellVegas import (  # noqa: E402
    TWO_LN_9_OVER_3,
    spheroid_bubble_radius,
    spheroid_shell_number_density_cm3,
)

PC_CM = 3.085677581491367e18
DEFAULT_RESULTS_ROOT = REPO_ROOT / "results" / "sycamore_3model_vegas208"
DEFAULT_OUT_DIR = DEFAULT_RESULTS_ROOT / "analysis" / "wall_free_q_csm_visuals"

BURST_COLORS = [
    "#1f77b4",
    "#d62728",
    "#2ca02c",
    "#9467bd",
    "#ff7f0e",
    "#17becf",
    "#8c564b",
    "#e377c2",
    "#7f7f7f",
    "#bcbd22",
]


def _param_to_linear(row: dict[str, str], col: str) -> float:
    val = float(row[col])
    scale = str(row.get("scale", "")).upper()
    if "LOG" in scale:
        return 10.0 ** val
    return val


def load_free_q_events(results_root: Path, variant: str = 'wall_free_q') -> list[dict]:
    """Discover and load all completed wall_free_q burst results."""
    events: list[dict] = []
    required_params = ("q", "R_bubble", "n_bubble", "omega", "theta_c", "theta_v")
    for diag_path in sorted(results_root.glob(f"*/{variant}/plots/fit_diagnostics.json")):
        event = diag_path.parent.parent.parent.name
        post_path = diag_path.parent / "posterior_parameters.csv"
        if not post_path.exists():
            continue
        diag = json.loads(diag_path.read_text(encoding="utf-8"))
        if (diag.get('radii_diagnostics') or {}).get('selection_mode') != 'line_of_sight_nearest_cell':
            raise ValueError(f'{diag_path}: regenerate LOS diagnostics before drawing free-q geometry')
        with post_path.open("r", encoding="utf-8", newline="") as f:
            rows = {r["name"]: r for r in csv.DictReader(f)}

        missing_p = [k for k in required_params if k not in rows]
        if missing_p:
            raise KeyError(f"{event}: missing posterior parameters {missing_p}")
        for k in ("model_mapped_radius_min_pc", "model_mapped_radius_max_pc"):
            if k not in diag:
                raise KeyError(f"{event}: missing fit_diagnostics key {k}")

        def extract_mode(col: str) -> dict[str, float]:
            r_bub = _param_to_linear(rows["R_bubble"], col)
            q_val = _param_to_linear(rows["q"], col)
            n_bub = _param_to_linear(rows["n_bubble"], col)
            om_val = _param_to_linear(rows["omega"], col)
            th_c = _param_to_linear(rows["theta_c"], col)
            th_v = _param_to_linear(rows["theta_v"], col)
            r_los = float(spheroid_bubble_radius(th_v, r_bub, q_val))
            return {
                "q": q_val,
                "R_bubble_cm": r_bub,
                "R_bubble_pc": r_bub / PC_CM,
                "R_eq_cm": r_bub / q_val,
                "R_eq_pc": (r_bub / q_val) / PC_CM,
                "n_bubble": n_bub,
                "log10_n_bubble": math.log10(n_bub),
                "omega": om_val,
                "theta_c_rad": th_c,
                "theta_c_deg": math.degrees(th_c),
                "theta_v_rad": th_v,
                "theta_v_deg": math.degrees(th_v),
                "R_los_cm": r_los,
                "R_los_pc": r_los / PC_CM,
            }

        selected = extract_mode('selected_sample')
        median = extract_mode('median')
        selected['r_lc_min_pc'] = float(diag['model_mapped_radius_min_pc']) if diag['model_mapped_radius_min_pc'] is not None else float('nan')
        selected['r_lc_max_pc'] = float(diag['model_mapped_radius_max_pc']) if diag['model_mapped_radius_max_pc'] is not None else float('nan')
        # The median geometry has its own theta_v and dynamical parameters.
        # Do not overlay the selected sample's radius interval on that model.
        from jetfit.ampy import model_factory
        from jetfit.models.powerlawVegas import powerlawVegasModel
        payload = json.loads((diag_path.parent.parent / 'best_fit.json').read_text(encoding='utf-8'))
        selected['n_inside'] = _param_to_linear(rows['n_inside'], 'selected_sample') if 'n_inside' in rows else payload['model'].get('n_inside')
        median['n_inside'] = _param_to_linear(rows['n_inside'], 'median') if 'n_inside' in rows else payload['model'].get('n_inside')
        median_params = dict(payload['model'])
        for name, row in rows.items():
            if row['category'] == 'model':
                median_params[name] = _param_to_linear(row, 'median')
        model_name = 'StructuredSpheroidShellVegasDylanSpectrumModel'
        anchor = (diag.get('radii_diagnostics') or {}).get('anchor_seconds_used')
        median_model = model_factory(model_name)(**median_params, request_anchor_seconds=anchor)
        median_radii, median_diag = powerlawVegasModel.radii(
            median_model,
            np.geomspace(float(diag['observer_time_min_days']), float(diag['observer_time_max_days']), 180),
            return_diagnostics=True,
        )
        finite_median = median_radii[np.isfinite(median_radii) & (median_radii > 0)]
        median['r_lc_min_pc'] = float(np.min(finite_median)) / PC_CM if finite_median.size else float('nan')
        median['r_lc_max_pc'] = float(np.max(finite_median)) / PC_CM if finite_median.size else float('nan')
        median['radii_diagnostics'] = median_diag

        keff_block = diag.get("effective_k_over_light_curve")
        if isinstance(keff_block, dict):
            k_eff_val = float((keff_block.get("selected") or {}).get("k_eff_loglog_fit", float("nan")))
        elif keff_block is not None:
            k_eff_val = float(keff_block)
        else:
            k_eff_val = float("nan")

        events.append(
            {
                "event": event,
                "selected": selected,
                "median": median,
                "variant": diag_path.parent.parent.name,
                "q16": {k: float(rows[k]["q16"]) for k in required_params},
                "q84": {k: float(rows[k]["q84"]) for k in required_params},
                "r_lc_min_pc": selected['r_lc_min_pc'],
                "r_lc_max_pc": selected['r_lc_max_pc'],
                "r_lc_min_cm": selected['r_lc_min_pc'] * PC_CM,
                "r_lc_max_cm": selected['r_lc_max_pc'] * PC_CM,
                "t_obs_min_days": float(diag.get("observer_time_min_days", float("nan"))),
                "t_obs_max_days": float(diag.get("observer_time_max_days", float("nan"))),
                "k_eff": k_eff_val,
                "med_abs_resid": float(diag.get("median_abs_residual_in_quoted_sigma", float("nan"))),
            }
        )
    if not events:
        raise FileNotFoundError(f"No completed wall_free_q runs found under {results_root}")
    return events


def wall_10_90_radii(r_theta: float, omega: float) -> tuple[float, float]:
    """Compute transition radii along the supplied angular direction."""
    # s = 0.1 -> z = +ln(9), u^3 = 1 - 1.5*omega
    # s = 0.9 -> z = -ln(9), u^3 = 1 + 1.5*omega
    u10 = max(1.0 - 1.5 * omega, 1.0e-6) ** (1.0 / 3.0)
    u90 = (1.0 + 1.5 * omega) ** (1.0 / 3.0)
    return r_theta * u10, r_theta * u90


def _sci_fmt_pc(val: float) -> str:
    if val >= 0.1:
        return f"{val:.3g} pc"
    return f"{val:.2e} pc"


def _scale_pow10(max_abs: float) -> int:
    if max_abs <= 0.0 or not math.isfinite(max_abs):
        return 0
    return int(math.floor(math.log10(max_abs)))


def _fmt_scaled(pow10: int):
    scale = 10.0 ** pow10
    def _fn(val: float, _pos=None) -> str:
        s = val / scale
        if abs(s) < 1.0e-10:
            return "0"
        return f"{s:.3g}"
    return FuncFormatter(_fn)


def _apply_dual_linear_cm_pc_axes(
    ax: plt.Axes,
    half_pc: float,
    nbins: int = 4,
    tick_fontsize: float = 8.0,
    label_fontsize: float = 8.8,
) -> tuple[plt.Axes, plt.Axes]:
    """Configure bottom/left in pc and top/right in cm using explicit 10^k unit labels (zero offsetText overlaps)."""
    half_cm = half_pc * PC_CM
    pow_cm = _scale_pow10(half_cm)
    pow_pc = _scale_pow10(half_pc)
    use_pow_pc = abs(pow_pc) >= 2

    ax.xaxis.set_major_locator(MaxNLocator(nbins=nbins, symmetric=True))
    ax.yaxis.set_major_locator(MaxNLocator(nbins=nbins, symmetric=True))
    if use_pow_pc:
        ax.xaxis.set_major_formatter(_fmt_scaled(pow_pc))
        ax.yaxis.set_major_formatter(_fmt_scaled(pow_pc))
        xl_bot = rf"$x$ [$10^{{{pow_pc}}}$ pc]"
        yl_left = rf"$z$ [$10^{{{pow_pc}}}$ pc]"
    else:
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: "0" if abs(v) < 1e-12 else f"{v:.3g}"))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "0" if abs(v) < 1e-12 else f"{v:.3g}"))
        xl_bot = r"$x$ [pc]"
        yl_left = r"$z$ [pc]"

    ax.tick_params(axis="both", which="major", labelsize=tick_fontsize)
    ax.set_xlabel(xl_bot, fontsize=label_fontsize)
    ax.set_ylabel(yl_left, fontsize=label_fontsize)

    sec_x = ax.secondary_xaxis("top", functions=(lambda pc: pc * PC_CM, lambda cm: cm / PC_CM))
    sec_x.xaxis.set_major_locator(MaxNLocator(nbins=nbins, symmetric=True))
    sec_x.xaxis.set_major_formatter(_fmt_scaled(pow_cm))
    sec_x.tick_params(axis="x", which="major", labelsize=tick_fontsize)
    sec_x.set_xlabel(rf"$x$ [$10^{{{pow_cm}}}$ cm]", fontsize=label_fontsize, labelpad=5)

    sec_y = ax.secondary_yaxis("right", functions=(lambda pc: pc * PC_CM, lambda cm: cm / PC_CM))
    sec_y.yaxis.set_major_locator(MaxNLocator(nbins=nbins, symmetric=True))
    sec_y.yaxis.set_major_formatter(_fmt_scaled(pow_cm))
    sec_y.tick_params(axis="y", which="major", labelsize=tick_fontsize)
    sec_y.set_ylabel(rf"$z$ [$10^{{{pow_cm}}}$ cm]", fontsize=label_fontsize, labelpad=5)

    return sec_x, sec_y


def draw_meridional_panel(
    ax: plt.Axes,
    ev: dict,
    mode: str = "selected",
    alt_mode_contour: str | None = None,
    grid_n: int = 340,
    box_factor: float = 1.45,
    cbar_labelsize: float = 8.0,
    tick_fontsize: float = 8.0,
    label_fontsize: float = 9.0,
    show_title: bool = True,
) -> None:
    """Draw a 2D meridional (x, z) density slice with dual pc/cm axes and wall/jet overlays."""
    p = ev[mode]
    r_pole_pc = p["R_bubble_pc"]
    r_pole_cm = p["R_bubble_cm"]
    r_eq_pc = p["R_eq_pc"]
    q = p["q"]
    omega = p["omega"]
    n_bub = p["n_bubble"]
    th_c = p["theta_c_rad"]
    th_v = p["theta_v_rad"]

    half_pc = box_factor * r_pole_pc
    half_cm = half_pc * PC_CM
    coords_pc = np.linspace(-half_pc, half_pc, grid_n)
    coords_cm = coords_pc * PC_CM
    xx_cm, zz_cm = np.meshgrid(coords_cm, coords_cm)
    rr_cm = np.hypot(xx_cm, zz_cm)
    theta_grid = np.arctan2(np.abs(xx_cm), zz_cm)

    n_grid = spheroid_shell_number_density_cm3(
        rr_cm, theta_grid, r_pole_cm, n_bub, omega, q, n_inside=p.get('n_inside')
    )
    log_n = np.log10(np.maximum(n_grid, 1.0e-30))
    vmin = p["log10_n_bubble"] - 4.15
    vmax = p["log10_n_bubble"] + 0.15

    im = ax.imshow(
        log_n,
        origin="lower",
        extent=(-half_pc, half_pc, -half_pc, half_pc),
        cmap="inferno",
        vmin=vmin,
        vmax=vmax,
        aspect="equal",
        interpolation="bilinear",
    )

    # Spheroid midpoint wall R_theta(theta, q) and spherical q=1 reference
    th_ring = np.linspace(0.0, 2.0 * math.pi, 720)
    r_sph_pc = spheroid_bubble_radius(th_ring, r_pole_pc, q)
    ax.plot(
        r_sph_pc * np.sin(th_ring),
        r_sph_pc * np.cos(th_ring),
        color="#ffffff",
        lw=1.7,
        label=r"Wall $R_\theta(q)$",
        zorder=5,
    )
    ax.plot(
        r_pole_pc * np.sin(th_ring),
        r_pole_pc * np.cos(th_ring),
        color="#ffffff",
        alpha=0.45,
        ls=":",
        lw=1.0,
        label=r"Sphere $q=1$",
        zorder=4,
    )

    # Optional comparison contour (e.g. posterior median on individual burst figure)
    if alt_mode_contour and alt_mode_contour in ev:
        pa = ev[alt_mode_contour]
        r_alt_pc = spheroid_bubble_radius(th_ring, pa["R_bubble_pc"], pa["q"])
        ax.plot(
            r_alt_pc * np.sin(th_ring),
            r_alt_pc * np.cos(th_ring),
            color="#ffb703",
            ls="--",
            lw=1.3,
            alpha=0.9,
            label=rf"Median ($q={pa['q']:.2f}$)",
            zorder=5,
        )

    # Bipolar jet core cone +-theta_c around +-z axis
    rmax_cone = 1.42 * half_pc
    for sign in (1.0, -1.0):
        xs = np.array([0.0, rmax_cone * math.sin(th_c), -rmax_cone * math.sin(th_c)])
        zs = np.array([0.0, sign * rmax_cone * math.cos(th_c), sign * rmax_cone * math.cos(th_c)])
        ax.fill(xs, zs, color="#00e5ff", alpha=0.22, zorder=3)
        ax.plot([0.0, rmax_cone * math.sin(th_c)], [0.0, sign * rmax_cone * math.cos(th_c)], color="#00e5ff", lw=1.0, alpha=0.85, zorder=4)
        ax.plot([0.0, -rmax_cone * math.sin(th_c)], [0.0, sign * rmax_cone * math.cos(th_c)], color="#00e5ff", lw=1.0, alpha=0.85, zorder=4)
        # Ensure sub-degree jets remain plainly visible via thin core centerline
        if p["theta_c_deg"] < 2.5:
            ax.plot([0.0, 0.0], [0.0, sign * rmax_cone], color="#00e5ff", lw=1.0, ls="-.", alpha=0.7, zorder=4)

    # Observer line of sight theta_v (upper hemisphere, +x,+z)
    ax.plot(
        [0.0, rmax_cone * math.sin(th_v)],
        [0.0, rmax_cone * math.cos(th_v)],
        color="#ffd166",
        ls="--",
        lw=1.4,
        alpha=0.95,
        label=rf"LOS $\theta_v={p['theta_v_deg']:.2f}^\circ$",
        zorder=6,
    )

    # The sampled radial interval lies on the observer ray, not a polar arc.
    r_min_pc = p["r_lc_min_pc"]
    r_max_pc = p["r_lc_max_pc"]
    visible_radii = np.clip([r_min_pc, r_max_pc], 0.0, half_pc)
    ax.plot(visible_radii * math.sin(th_v), visible_radii * math.cos(th_v),
            color='#70ff70', lw=3.0, zorder=7, label=r'LOS shock span at $\theta_v$')
    outside_notes = []
    for r_val, tag in ((r_min_pc, "min"), (r_max_pc, "max")):
        if not math.isfinite(r_val):
            if not outside_notes:
                outside_notes.append('LOS shock trajectory unavailable')
            continue
        if r_val <= half_pc * 1.15:
            ax.plot(
                [r_val * math.sin(th_v)],
                [r_val * math.cos(th_v)],
                color="#70ff70",
                ls="--" if tag == "min" else "-",
                lw=1.45,
                marker='o',
                alpha=0.95,
                zorder=6,
            )
        else:
            outside_notes.append(f"R_{tag}={_sci_fmt_pc(r_val)} > box")

    ax.set_xlim(-half_pc, half_pc)
    ax.set_ylim(-half_pc, half_pc)
    ax.set_aspect("equal", adjustable="box")

    _apply_dual_linear_cm_pc_axes(
        ax,
        half_pc=half_pc,
        nbins=4,
        tick_fontsize=tick_fontsize,
        label_fontsize=label_fontsize,
    )

    # Horizontal colorbar below bottom x-axis so it cannot collide with right cm y-axis
    divider = make_axes_locatable(ax)
    cax = divider.append_axes("bottom", size="5.2%", pad=0.46)
    cb = ax.figure.colorbar(im, cax=cax, orientation="horizontal")
    cb.ax.tick_params(labelsize=cbar_labelsize - 0.5)
    cb.set_label(r"$\log_{10}(n / {\rm cm}^{-3})$", fontsize=cbar_labelsize, labelpad=2)

    if show_title:
        ax.set_title(
            f"{ev['event']}   ($q={q:.2f}$, $\\omega={omega:.3f}$)",
            fontsize=label_fontsize + 1.2,
            fontweight="bold",
            pad=22,
        )

    info_lines = [
        rf"$R_{{\rm pole}}$ = {_sci_fmt_pc(r_pole_pc)} ({r_pole_cm:.2e} cm)",
        rf"$R_{{\rm eq}}$ = {_sci_fmt_pc(r_eq_pc)} ({p['R_eq_cm']:.2e} cm)",
        rf"$\log n_{{\rm bub}}$ = {p['log10_n_bubble']:.2f}",
        rf"$\theta_c$ = {p['theta_c_deg']:.2f}°,  $\theta_v$ = {p['theta_v_deg']:.2f}°",
    ]
    if outside_notes:
        info_lines.append("LC: " + ", ".join(outside_notes))
    else:
        info_lines.append(f"LC: [{_sci_fmt_pc(r_min_pc)}, {_sci_fmt_pc(r_max_pc)}]")

    ax.text(
        0.03,
        0.97,
        "\n".join(info_lines),
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=tick_fontsize - 0.8,
        color="#f8f9fa",
        bbox=dict(boxstyle="round,pad=0.32", facecolor="#0b0d14", edgecolor="#495057", alpha=0.80),
        zorder=8,
    )


def plot_gallery(events: list[dict], out_dir: Path, mode: str) -> None:
    n = len(events)
    ncols = 3
    nrows = math.ceil(n / ncols)
    fig, axes = plt.subplots(
        nrows, ncols,
        figsize=(17.2, 6.9 * nrows),
        squeeze=False,
    )
    for idx, ev in enumerate(events):
        r, c = divmod(idx, ncols)
        draw_meridional_panel(
            axes[r, c],
            ev,
            mode=mode,
            grid_n=340,
            box_factor=1.45,
            cbar_labelsize=8.2,
            tick_fontsize=8.0,
            label_fontsize=8.8,
        )
    for idx in range(n, nrows * ncols):
        r, c = divmod(idx, ncols)
        axes[r, c].axis("off")

    mode_label = "Selected Best-Posterior Sample" if mode == "selected" else "Posterior Median"
    fig.suptitle(
        f"Free-q Spheroidal Wall CSM Geometry Across Events — {mode_label}\n"
        "White: spheroid wall $R_\\theta(q)$  |  Dotted: $q=1$ sphere  |  Cyan: jet core $\\pm\\theta_c$  |  "
        "Gold: LOS $\\theta_v$  |  Lime segment: LOS $[R_{\\rm lc,min}, R_{\\rm lc,max}]$",
        fontsize=12.5,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.055, right=0.945, top=0.875, bottom=0.075, wspace=0.42, hspace=0.46)
    stem = out_dir / f"free_q_csm_gallery_{mode}"
    fig.savefig(stem.with_suffix(".png"), dpi=220)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)


def plot_3d_surfaces(events: list[dict], out_dir: Path, mode: str = "selected") -> None:
    n = len(events)
    ncols = 3
    nrows = math.ceil(n / ncols)
    fig = plt.figure(figsize=(17.0, 6.2 * nrows))

    # 270-degree cutaway azimuthal range phi in [pi/2, 2*pi]
    th_vals = np.linspace(0.0, math.pi, 75)
    ph_vals = np.linspace(0.5 * math.pi, 2.0 * math.pi, 80)
    th_g, ph_g = np.meshgrid(th_vals, ph_vals)

    for idx, ev in enumerate(events):
        ax = fig.add_subplot(nrows, ncols, idx + 1, projection="3d")
        p = ev[mode]
        r_pole_pc = p["R_bubble_pc"]
        r_pole_cm = p["R_bubble_cm"]
        r_eq_pc = p["R_eq_pc"]
        q = p["q"]
        omega = p["omega"]
        th_c = p["theta_c_rad"]
        th_v = p["theta_v_rad"]

        # 3D wall surface (outer 270-deg shell)
        r_surf = spheroid_bubble_radius(th_g, r_pole_pc, q)
        xs = r_surf * np.sin(th_g) * np.cos(ph_g)
        ys = r_surf * np.sin(th_g) * np.sin(ph_g)
        zs = r_surf * np.cos(th_g)
        ax.plot_surface(
            xs, ys, zs,
            color="#e07a5f",
            alpha=0.46,
            edgecolor="#8d3b28",
            linewidth=0.15,
            rcount=45,
            ccount=45,
            shade=True,
        )

        # Cutaway boundary edges on phi=pi/2 (x=0, y>0) and phi=2pi (x>0, y=0)
        r_cut = spheroid_bubble_radius(th_vals, r_pole_pc, q)
        ax.plot(np.zeros_like(r_cut), r_cut * np.sin(th_vals), r_cut * np.cos(th_vals), color="#ffffff", lw=1.4)
        ax.plot(r_cut * np.sin(th_vals), np.zeros_like(r_cut), r_cut * np.cos(th_vals), color="#ffffff", lw=1.4)
        # Equatorial ring over cutaway azimuth
        ax.plot(
            r_eq_pc * np.cos(ph_vals),
            r_eq_pc * np.sin(ph_vals),
            np.zeros_like(ph_vals),
            color="#ffd166",
            lw=1.1,
            ls="--",
        )

        # Bipolar jet cone (minimum visual half-angle 1.6 deg for 3D cone surface readability, plus exact ray)
        cone_len = 1.22 * r_pole_pc
        vis_th_c = max(th_c, math.radians(1.6))
        phi_c = np.linspace(0.0, 2.0 * math.pi, 40)
        rc_vals = np.linspace(0.0, cone_len, 16)
        rr_c, pp_c = np.meshgrid(rc_vals, phi_c)
        for sign in (1.0, -1.0):
            ax.plot_surface(
                rr_c * math.sin(vis_th_c) * np.cos(pp_c),
                rr_c * math.sin(vis_th_c) * np.sin(pp_c),
                sign * rr_c * math.cos(vis_th_c),
                color="#00e5ff",
                alpha=0.55,
                linewidth=0,
                shade=False,
            )
            ax.plot([0.0, 0.0], [0.0, 0.0], [0.0, sign * cone_len], color="#00ffff", lw=1.4)

        # Observer line-of-sight vector in x-z plane
        ax.plot(
            [0.0, cone_len * math.sin(th_v)],
            [0.0, 0.0],
            [0.0, cone_len * math.cos(th_v)],
            color="#ffbe0b",
            lw=2.2,
            ls="-",
        )

        lim = 1.24 * r_pole_pc
        ax.set_xlim(-lim, lim)
        ax.set_ylim(-lim, lim)
        ax.set_zlim(-lim, lim)
        ax.set_box_aspect((1.0, 1.0, 1.0))
        ax.view_init(elev=22, azim=38)

        pow_pc3 = _scale_pow10(lim)
        use_p3 = abs(pow_pc3) >= 2
        for axis_obj in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis_obj.set_major_locator(MaxNLocator(nbins=3, symmetric=True))
            if use_p3:
                axis_obj.set_major_formatter(_fmt_scaled(pow_pc3))
            else:
                axis_obj.set_major_formatter(FuncFormatter(lambda v, _: "0" if abs(v) < 1e-12 else f"{v:.2g}"))
        u_lbl = rf"[$10^{{{pow_pc3}}}$ pc]" if use_p3 else "[pc]"
        ax.tick_params(labelsize=7.2, pad=1)
        ax.set_xlabel(f"x {u_lbl}", fontsize=7.8, labelpad=3)
        ax.set_ylabel(f"y {u_lbl}", fontsize=7.8, labelpad=3)
        ax.set_zlabel(f"z {u_lbl}", fontsize=7.8, labelpad=3)

        ax.set_title(
            f"{ev['event']}   (q = {q:.2f}, ω = {omega:.3f})\n"
            f"R_pole = {_sci_fmt_pc(r_pole_pc)} ({r_pole_cm:.2e} cm)  |  "
            f"R_eq = {_sci_fmt_pc(r_eq_pc)} ({p['R_eq_cm']:.2e} cm)\n"
            f"log n_bub = {p['log10_n_bubble']:.2f}  |  θ_c = {p['theta_c_deg']:.2f}°, θ_v = {p['theta_v_deg']:.2f}°",
            fontsize=8.4,
            pad=6,
        )

    fig.suptitle(
        "Free-q Spheroidal Wall CSMs — 3D Cutaway Geometry (Selected Best-Posterior Samples)\n"
        "Copper shell: 270° cutaway of R_θ(θ, q)  |  Cyan cones: bipolar jet core ±θ_c  |  Gold ray: observer LOS θ_v  |  Dashed ring: R_eq",
        fontsize=12.0,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.02, right=0.98, top=0.87, bottom=0.04, wspace=0.14, hspace=0.28)
    stem = out_dir / "free_q_csm_3d_surfaces"
    fig.savefig(stem.with_suffix(".png"), dpi=220)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)


def plot_scale_comparison(events: list[dict], out_dir: Path) -> None:
    fig, (ax_shape, ax_scale) = plt.subplots(
        1, 2, figsize=(15.5, 6.8), gridspec_kw={"width_ratios": [1.0, 1.25]}
    )

    th_ring = np.linspace(0.0, 2.0 * math.pi, 720)
    ax_shape.plot(
        np.sin(th_ring), np.cos(th_ring),
        color="#6c757d", ls="--", lw=1.4, label=r"$q = 1$ sphere",
    )

    for idx, ev in enumerate(events):
        col = BURST_COLORS[idx % len(BURST_COLORS)]
        ps = ev["selected"]
        pm = ev["median"]
        r_sel = spheroid_bubble_radius(th_ring, 1.0, ps["q"])
        r_med = spheroid_bubble_radius(th_ring, 1.0, pm["q"])
        ax_shape.plot(
            r_sel * np.sin(th_ring), r_sel * np.cos(th_ring),
            color=col, lw=2.1,
            label=rf"{ev['event']}: $q_{{\rm sel}}={ps['q']:.2f}$ ($q_{{\rm med}}={pm['q']:.2f}$)",
        )
        ax_shape.plot(
            r_med * np.sin(th_ring), r_med * np.cos(th_ring),
            color=col, lw=1.0, ls=":", alpha=0.65,
        )

    ax_shape.axhline(0.0, color="#adb5bd", lw=0.7)
    ax_shape.axvline(0.0, color="#adb5bd", lw=0.7)
    ax_shape.set_xlim(-1.12, 1.12)
    ax_shape.set_ylim(-1.12, 1.12)
    ax_shape.set_aspect("equal", adjustable="box")
    ax_shape.set_xlabel(r"Normalized Equatorial Radius $x / R_{\rm pole}$", fontsize=10)
    ax_shape.set_ylabel(r"Normalized Polar Radius $z / R_{\rm pole}$", fontsize=10)
    ax_shape.set_title(
        "Dimensionless Spheroid Shape ($R_\\theta / R_{\\rm pole}$)\nSolid: Selected   |   Dotted: Posterior Median",
        fontsize=10.5,
        fontweight="bold",
    )
    ax_shape.legend(loc="lower right", fontsize=8.0, framealpha=0.92)
    ax_shape.grid(alpha=0.22)

    # Right panel: Physical log radius ladder in cm (bottom) and pc (top)
    log_nb = np.array([ev["selected"]["log10_n_bubble"] for ev in events])
    norm = plt.Normalize(vmin=float(np.min(log_nb)) - 0.3, vmax=float(np.max(log_nb)) + 0.3)
    cmap = plt.get_cmap("plasma")

    y_pos = np.arange(len(events))[::-1]
    all_r_cm = []
    for y, ev in zip(y_pos, events):
        ps = ev["selected"]
        r10_cm, r90_cm = wall_10_90_radii(ps["R_los_cm"], ps["omega"])
        rmin_cm = ev["r_lc_min_cm"]
        rmax_cm = ev["r_lc_max_cm"]
        all_r_cm.extend(r for r in [ps["R_eq_cm"], ps["R_bubble_cm"], r10_cm, r90_cm, rmin_cm, rmax_cm] if math.isfinite(r))

        c = cmap(norm(ps["log10_n_bubble"]))
        # Observed light-curve radius range
        if math.isfinite(rmin_cm) and math.isfinite(rmax_cm):
            ax_scale.plot([rmin_cm, rmax_cm], [y + 0.14, y + 0.14], color="#2a9d8f", lw=4.5, alpha=0.85, solid_capstyle="round")
            ax_scale.scatter([rmin_cm, rmax_cm], [y + 0.14, y + 0.14], color="#1d6f65", s=26, zorder=5)
        else:
            ax_scale.text(ps['R_los_cm'], y + 0.14, 'LOS trajectory unavailable', fontsize=7, color='#b2182b')
        # 10% - 90% wall transition along the line of sight.
        ax_scale.plot([r10_cm, r90_cm], [y - 0.12, y - 0.12], color=c, lw=6.0, alpha=0.45, solid_capstyle="butt")
        # Line connecting R_eq to R_pole
        ax_scale.plot([ps["R_eq_cm"], ps["R_bubble_cm"]], [y - 0.12, y - 0.12], color="#495057", lw=1.4, zorder=4)
        ax_scale.scatter([ps["R_eq_cm"]], [y - 0.12], marker="D", s=62, facecolor=c, edgecolor="#111111", lw=0.8, zorder=6)
        ax_scale.scatter([ps["R_bubble_cm"]], [y - 0.12], marker="o", s=72, facecolor=c, edgecolor="#111111", lw=0.8, zorder=6)
        ax_scale.scatter([ps['R_los_cm']], [y - 0.12], marker='*', s=90, facecolor='#70ff70', edgecolor='#111111', lw=0.8, zorder=7)

        ax_scale.text(
            max(r for r in [rmax_cm, ps["R_bubble_cm"], r90_cm] if math.isfinite(r)) * 1.25,
            y,
            f"q={ps['q']:.2f}, ω={ps['omega']:.3f}\nlog n={ps['log10_n_bubble']:.1f}",
            va="center",
            ha="left",
            fontsize=7.8,
            color="#212529",
        )

    ax_scale.set_xscale("log")
    xmin = 10 ** (math.floor(math.log10(min(all_r_cm))) - 0.25)
    xmax = 10 ** (math.ceil(math.log10(max(all_r_cm))) + 1.30)
    ax_scale.set_xlim(xmin, xmax)
    ax_scale.set_ylim(-0.7, len(events) - 0.3)
    ax_scale.set_yticks(y_pos)
    ax_scale.set_yticklabels([ev["event"] for ev in events], fontsize=9.5, fontweight="bold")
    ax_scale.set_xlabel(r"Radius $r$ [cm]", fontsize=10)
    ax_scale.grid(True, which="major", axis="x", alpha=0.25)

    sec_top = ax_scale.secondary_xaxis("top", functions=(lambda cm: cm / PC_CM, lambda pc: pc * PC_CM))
    sec_top.set_xlabel(r"Radius $r$ [pc]", fontsize=10, labelpad=6)

    # Legend proxies for scale ladder
    h_lc = ax_scale.plot([], [], color="#2a9d8f", lw=4.5, label=r"LOS shock span $[R_{\rm lc,min}, R_{\rm lc,max}]$")[0]
    h_req = ax_scale.scatter([], [], marker="D", s=55, facecolor="#cccccc", edgecolor="#111111", label=r"Equatorial wall $R_{\rm eq} = R_{\rm pole}/q$")
    h_rp = ax_scale.scatter([], [], marker="o", s=60, facecolor="#cccccc", edgecolor="#111111", label=r"Polar wall $R_{\rm pole} = R_{\rm bubble}$")
    h_tw = ax_scale.plot([], [], color="#888888", lw=6.0, alpha=0.45, label=r"10%–90% LOS transition $[R_{10}, R_{90}]$")[0]
    h_los = ax_scale.scatter([], [], marker='*', s=70, facecolor='#70ff70', edgecolor='#111111', label=r'LOS wall $R_\theta(\theta_v)$')
    ax_scale.legend(handles=[h_req, h_rp, h_los, h_tw, h_lc], loc="lower left", fontsize=8.0, framealpha=0.92)

    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    cb = fig.colorbar(sm, ax=ax_scale, pad=0.03, fraction=0.042)
    cb.set_label(r"$\log_{10}(n_{\rm bubble}/{\rm cm}^{-3})$", fontsize=9.5)

    ax_scale.set_title(
        "Physical Size, Anisotropy & Shock-Radius Ladder (Selected Samples)",
        fontsize=10.5,
        fontweight="bold",
        pad=10,
    )

    fig.suptitle(
        "Free-q Spheroidal Wall CSMs — Anisotropy Shape & Physical Scale Comparison",
        fontsize=13.0,
        fontweight="bold",
        y=0.985,
    )
    fig.subplots_adjust(left=0.06, right=0.94, top=0.84, bottom=0.11, wspace=0.24)
    stem = out_dir / "free_q_csm_scale_comparison"
    fig.savefig(stem.with_suffix(".png"), dpi=220)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)


def plot_individual_burst(ev: dict, out_dir: Path) -> None:
    fig, (ax2d, ax1d) = plt.subplots(
        1, 2, figsize=(14.6, 6.8), gridspec_kw={"width_ratios": [1.05, 1.0]}
    )

    draw_meridional_panel(
        ax2d,
        ev,
        mode="selected",
        alt_mode_contour="median",
        grid_n=380,
        box_factor=1.45,
        cbar_labelsize=8.8,
        tick_fontsize=8.5,
        label_fontsize=9.2,
        show_title=False,
    )
    ax2d.set_title(
        f"2D Meridional Density Slice (Selected q={ev['selected']['q']:.2f}, Median q={ev['median']['q']:.2f})",
        fontsize=10.0,
        fontweight="bold",
        pad=22,
    )

    # Compare selected and median density profiles along their own sightlines.
    ps = ev["selected"]
    pm = ev["median"]
    r_pole_cm = ps["R_bubble_cm"]
    r_eq_cm = ps["R_eq_cm"]
    r_lo = min(r for r in (0.08*r_eq_cm, 0.25*ev['r_lc_min_cm'], 0.1*r_pole_cm,
                           0.08*pm['R_eq_cm'], 0.25*pm['r_lc_min_pc']*PC_CM) if math.isfinite(r) and r > 0)
    r_hi = max(r for r in (6.0*r_pole_cm, 2.5*ev['r_lc_max_cm'], 6.0*pm['R_bubble_cm'],
                           2.5*pm['r_lc_max_pc']*PC_CM) if math.isfinite(r))
    r_grid_cm = np.logspace(math.log10(r_lo), math.log10(r_hi), 600)

    n_los = spheroid_shell_number_density_cm3(r_grid_cm, ps['theta_v_rad'], ps["R_bubble_cm"], ps["n_bubble"], ps["omega"], ps["q"], n_inside=ps.get('n_inside'))
    n_los_med = spheroid_shell_number_density_cm3(r_grid_cm, pm['theta_v_rad'], pm["R_bubble_cm"], pm["n_bubble"], pm["omega"], pm["q"], n_inside=pm.get('n_inside'))
    ax1d.loglog(r_grid_cm, n_los, color="#d62728", lw=2.2, label=rf"Selected LOS: $\theta_v={ps['theta_v_deg']:.2f}^\circ$")
    ax1d.loglog(r_grid_cm, n_los_med, color="#f4a261", lw=1.6, ls=":", label=rf"Median LOS: $\theta_v={pm['theta_v_deg']:.2f}^\circ$")

    if math.isfinite(ev['r_lc_min_cm']) and math.isfinite(ev['r_lc_max_cm']):
        ax1d.axvspan(ev["r_lc_min_cm"], ev["r_lc_max_cm"], color="#70ff70", alpha=0.22, label=f"Selected LOS shock span [{_sci_fmt_pc(ev['r_lc_min_pc'])}, {_sci_fmt_pc(ev['r_lc_max_pc'])}]")
    else:
        ax1d.text(0.02, 0.97, 'Selected LOS trajectory unavailable', transform=ax1d.transAxes, va='top', fontsize=8, color='#b2182b')
    if math.isfinite(pm['r_lc_min_pc']) and math.isfinite(pm['r_lc_max_pc']):
        ax1d.axvspan(pm['r_lc_min_pc']*PC_CM, pm['r_lc_max_pc']*PC_CM, color='#f4a261', alpha=0.12, label='Median LOS shock span')
    ax1d.axvline(ps['R_los_cm'], color='#d62728', ls=':', lw=1.3, label=r'Selected $R_{\rm wall}(\theta_v)$')
    ax1d.axvline(pm['R_los_cm'], color='#f4a261', ls=':', lw=1.3, label=r'Median $R_{\rm wall}(\theta_v)$')

    ax1d.set_xlim(r_lo, r_hi)
    n_min = min(ps["n_bubble"], pm["n_bubble"]) * 1.0e-4 * 0.4
    n_max = max(ps["n_bubble"], pm["n_bubble"]) * 3.0
    ax1d.set_ylim(n_min, n_max)
    ax1d.set_xlabel(r"Radius $r$ [cm]", fontsize=9.8)
    ax1d.set_ylabel(r"Number Density $n(r, \theta)$ [cm$^{-3}$]", fontsize=9.8)
    ax1d.grid(True, which="major", alpha=0.28)
    ax1d.grid(True, which="minor", alpha=0.10)

    sec_top = ax1d.secondary_xaxis("top", functions=(lambda cm: cm / PC_CM, lambda pc: pc * PC_CM))
    sec_top.set_xlabel(r"Radius $r$ [pc]", fontsize=9.8, labelpad=5)

    keff_label = f"{ev['k_eff']:.2f}" if math.isfinite(ev['k_eff']) else r'\mathrm{unavailable}'
    ax1d.set_title(
        f"Radial CSM Profile Along LOS ($k_{{\\rm eff}}={keff_label}$)",
        fontsize=10.0,
        fontweight="bold",
        pad=22,
    )
    ax1d.legend(loc="lower right", fontsize=7.8, framealpha=0.92)

    fig.suptitle(
        f"GRB {ev['event']} — Free-q Spheroidal Wall CSM Geometry & Radial Structure",
        fontsize=12.8,
        fontweight="bold",
        y=0.975,
    )
    fig.subplots_adjust(left=0.065, right=0.94, top=0.77, bottom=0.11, wspace=0.36)
    stem = out_dir / f"csm_2d_{ev['event']}"
    fig.savefig(stem.with_suffix(".png"), dpi=220)
    fig.savefig(stem.with_suffix(".pdf"))
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-root", type=Path, default=DEFAULT_RESULTS_ROOT)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    parser.add_argument('--variant', choices=('wall_free_q', 'wall_free_q_log'), default='wall_free_q')
    args = parser.parse_args()

    events = load_free_q_events(args.results_root, args.variant)
    args.out_dir.mkdir(parents=True, exist_ok=True)

    plot_gallery(events, args.out_dir, mode="selected")
    plot_gallery(events, args.out_dir, mode="median")
    plot_3d_surfaces(events, args.out_dir, mode="selected")
    plot_scale_comparison(events, args.out_dir)
    for ev in events:
        plot_individual_burst(ev, args.out_dir)

    summary = {
        "events": [e["event"] for e in events],
        "count": len(events),
        "output_dir": str(args.out_dir),
        "selection": "line_of_sight_nearest_cell",
        "profiles": events,
    }
    (args.out_dir / "csm_visuals_manifest.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Generated wall_free_q CSM visuals for {len(events)} bursts in {args.out_dir}")


if __name__ == "__main__":
    main()
