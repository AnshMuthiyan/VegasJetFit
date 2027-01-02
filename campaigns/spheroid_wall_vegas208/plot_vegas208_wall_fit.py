"""Plot one validated VEGAS 2.0.8 wall or old-medium chain without changing it.

Run with an isolated 2.0.8 wheel and the farm's pinned adapter first on
PYTHONPATH. The selected model is the highest saved cold log-posterior sample,
not a separately optimized fit. Last-half corners are descriptive only.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import tomllib

_REPO_ROOT = str(Path(__file__).resolve().parents[2])
if not sys.path or sys.path[0] != _REPO_ROOT:
    sys.path.insert(0, _REPO_ROOT)

import corner
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native

from jetfit.ampy import Ampy
from jetfit.mcmc.parameters import Parameters
from jetfit.models.powerlawVegas import powerlawVegasModel
from scripts.plot.base import OPTION_MAP
from scripts.plot.visualize import LightCurvePlot
from scripts.plot_spread_light_curves import fast_model_fluxes


PC_CM = 3.085677581491367e18
UNIFORM_LOG_R_SAMPLES = 256


CORE_NAMES = (
    "E_j_core_52", "Gamma_0_core_avg", "eps_e", "eps_b", "p",
    "theta_c", "theta_v", "s", "R_bubble", "n_bubble", "omega", "n017", "k",
)
OFFICIAL_NATIVE_SHA = {
    "arm64": "8a816096e8b63dc06d05ac38b56cf5835a5e36c7d6696ab176143b4e5c95f674",
    "x86_64": "4bb8551a1ce68cdc36ccc760f888c714da1271f098f6e9d94e2273fb5a44127a",
}
PARAMETER_LABELS = {
    "R_bubble": r"$\log_{10}(R_{\rm bubble}/{\rm cm})$",
    "n_bubble": r"$\log_{10}(n_{\rm bubble}/{\rm cm}^{-3})$",
    "omega": r"$\omega$",
    "E_j_core_52": r"$\log_{10}(E_{j,52})$",
    "Gamma_0_core_avg": r"$\log_{10}(\Gamma_0)$",
    "eps_e": r"$\log_{10}(\epsilon_e)$",
    "eps_b": r"$\log_{10}(\epsilon_B)$",
    "p": r"$p$",
    "theta_c": r"$\log_{10}(\theta_c)$",
    "theta_v": r"$\log_{10}(\theta_v)$",
    "s": r"$s$",
    "n017": r"$\log_{10}(n_{0,17}/{\rm cm}^{-3})$",
    "k": r"$k$",
}


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _add_radius_pc_axis(ax):
    """Add a secondary top x-axis showing radius in parsecs."""
    sec = ax.secondary_xaxis("top", functions=(lambda cm: cm / PC_CM, lambda pc: pc * PC_CM))
    sec.set_xlabel("Radius (pc)", labelpad=8)
    sec.tick_params(axis="x", top=True, bottom=False, labelsize=8)
    ax.tick_params(axis="x", top=False, bottom=True)
    return sec


def _uniform_radius_grid(radii_cm, n_samples=UNIFORM_LOG_R_SAMPLES):
    """Build a uniform log10(r) grid spanning valid positive shock radii."""
    r_arr = np.asarray(radii_cm, dtype=float)
    valid = np.isfinite(r_arr) & (r_arr > 0.0)
    if np.count_nonzero(valid) < 2:
        return np.array([], dtype=float)
    r_min = float(np.min(r_arr[valid]))
    r_max = float(np.max(r_arr[valid]))
    if r_max <= r_min:
        return np.array([], dtype=float)
    return np.geomspace(r_min, r_max, int(n_samples))


def _eval_density_and_k(ag_model_obj, model_params, r_cm, is_control):
    """Evaluate density and local slope along this sample's theta_v."""
    if r_cm.size == 0:
        empty = np.array([], dtype=float)
        return empty, empty
    if is_control:
        n_cm3 = model_params["n017"] * (r_cm / 1.0e17) ** (-model_params["k"])
        k_local = np.full_like(r_cm, float(model_params["k"]))
    else:
        theta_v = float(model_params.get("theta_v", 0.0))
        n_cm3 = np.asarray(ag_model_obj.number_density_cm3(r_cm, theta=theta_v), dtype=float)
        k_local = np.asarray(ag_model_obj.local_k(r_cm, theta=theta_v), dtype=float)
    return n_cm3, k_local


def compute_effective_k(r_cm, n_cm3, k_local=None, n_uniform=UNIFORM_LOG_R_SAMPLES):
    """Compute effective power-law slope n(r) ~ r^(-k) uniformly in log10(r)."""
    r_arr = np.asarray(r_cm, dtype=float)
    n_arr = np.asarray(n_cm3, dtype=float)
    valid = np.isfinite(r_arr) & np.isfinite(n_arr) & (r_arr > 0.0) & (n_arr > 0.0)
    if k_local is not None:
        k_arr = np.asarray(k_local, dtype=float)
        valid &= np.isfinite(k_arr)
    else:
        k_arr = None
    if np.count_nonzero(valid) < 2:
        return None

    order = np.argsort(r_arr[valid])
    r = r_arr[valid][order]
    n = n_arr[valid][order]
    if r[-1] <= r[0]:
        return None

    log_r = np.log10(r)
    log_n = np.log10(n)
    uniq_lr, uniq_idx = np.unique(log_r, return_index=True)
    if uniq_lr.size < 2 or uniq_lr[-1] <= uniq_lr[0]:
        return None

    # Resample onto a uniform log10(r) grid to remove jet deceleration timing bias.
    log_r_u = np.linspace(uniq_lr[0], uniq_lr[-1], int(n_uniform))
    log_n_u = np.interp(log_r_u, uniq_lr, log_n[uniq_idx])
    var_r = float(np.var(log_r_u))
    if var_r <= 0.0:
        return None

    k_fit = float(-np.cov(log_r_u, log_n_u, ddof=0)[0, 1] / var_r)
    k_endpoint = float(-np.log(n[-1] / n[0]) / np.log(r[-1] / r[0]))
    r_geom_mid = float(np.sqrt(r[0] * r[-1]))
    out = {
        "r_min_cm": float(r[0]),
        "r_max_cm": float(r[-1]),
        "r_min_pc": float(r[0] / PC_CM),
        "r_max_pc": float(r[-1] / PC_CM),
        "n_at_r_min_cm3": float(n[0]),
        "n_at_r_max_cm3": float(n[-1]),
        "k_eff_loglog_fit": k_fit,
        "k_eff_endpoint": k_endpoint,
        "k_local_at_geom_mid": None,
        "k_local_median": None,
        "k_local_min": None,
        "k_local_max": None,
    }
    if k_arr is not None:
        k_loc_u = np.interp(log_r_u, uniq_lr, k_arr[valid][order][uniq_idx])
        out["k_local_at_geom_mid"] = float(np.interp(np.log10(r_geom_mid), log_r_u, k_loc_u))
        out["k_local_median"] = float(np.median(k_loc_u))
        out["k_local_min"] = float(np.min(k_loc_u))
        out["k_local_max"] = float(np.max(k_loc_u))
    return out


def evaluate_walker_density_track(ag_model_cls, model_params, afg_kw, mapped_times, is_control, return_diag=False):
    """Evaluate r(t) endpoints and sample n(r), k(r) uniformly in log10(r) across the light curve."""
    w_model = ag_model_cls(**model_params, **afg_kw)
    r_obs = np.asarray(powerlawVegasModel.radii(w_model, mapped_times), dtype=float)
    r_cm = _uniform_radius_grid(r_obs)
    n_cm3, k_local = _eval_density_and_k(w_model, model_params, r_cm, is_control)
    if return_diag:
        return r_cm, n_cm3, k_local, getattr(w_model, "_last_radii_diagnostics", None)
    return r_cm, n_cm3, k_local


def plot_walker_density_and_k(
    out_dir, event, medium_label, chain, params, ampy, ag_model,
    mapped_times, mapped_radii_cm, best_model_params, is_control, max_walkers,
    issues=None,
):
    """Plot terminal-walker density/slope tracks and compute effective k over the light curve."""
    r_sel_uniform = _uniform_radius_grid(mapped_radii_cm)
    best_n, best_k_loc = _eval_density_and_k(ag_model, best_model_params, r_sel_uniform, is_control)
    selected_keff = compute_effective_k(r_sel_uniform, best_n, best_k_loc)
    terminal = chain[-1] if chain is not None else np.empty((0, 0))
    n_term = len(terminal)
    if max_walkers <= 0 or max_walkers >= n_term:
        indices = list(range(n_term))
    else:
        indices = np.linspace(0, n_term - 1, max_walkers, dtype=int).tolist()

    walker_tracks = []
    walker_rows = []
    failed_walkers = 0
    failed_reasons = []
    invalid_keff_walkers = 0
    theta0_fallback_walkers = 0
    nan_theta_walkers = 0
    partial_radius_walkers = 0
    for w_idx in indices:
        try:
            w_params = params.samples_to_dict(terminal[w_idx], cat="model")["model"]
            r_cm, n_cm3, k_loc, w_diag = evaluate_walker_density_track(
                ampy.mcmc.models.afg_model, w_params, ampy.mcmc.models.afg_kw,
                mapped_times, is_control, return_diag=True,
            )
            if isinstance(w_diag, dict):
                if w_diag.get("angular_fallback_used"):
                    theta0_fallback_walkers += 1
                if int(w_diag.get("nan_theta_cells", 0)) > 0:
                    nan_theta_walkers += 1
                if int(w_diag.get("finite_interpolated_points", 0)) < int(w_diag.get("requested_points", 0)):
                    partial_radius_walkers += 1
            keff = compute_effective_k(r_cm, n_cm3, k_loc)
        except Exception as exc:
            failed_walkers += 1
            reason = f"{type(exc).__name__}: {exc}"
            if reason not in failed_reasons and len(failed_reasons) < 5:
                failed_reasons.append(reason)
            continue
        if keff is None:
            invalid_keff_walkers += 1
            continue
        valid = np.isfinite(r_cm) & np.isfinite(n_cm3) & (r_cm > 0.0) & (n_cm3 > 0.0) & np.isfinite(k_loc)
        order = np.argsort(r_cm[valid])
        walker_tracks.append((r_cm[valid][order], n_cm3[valid][order], k_loc[valid][order]))
        walker_rows.append({"walker_index": int(w_idx), **keff})

    if issues is not None:
        n_sel = len(indices)
        if chain is None:
            issues.add(
                'WARNING', 'walker_density_and_k', 'NoLocalWalkerSamples',
                'Original walker samples are unavailable locally; only the best-fit LOS profile is shown.',
            )
        elif len(walker_rows) == 0:
            issues.add(
                "ERROR",
                "walker_density_and_k",
                "NoValidWalkers",
                f"0/{n_sel} terminal walkers produced valid density/effective-k tracks.",
                count=n_sel,
                details="; ".join(failed_reasons) if failed_reasons else None,
            )
        elif failed_walkers > 0 or invalid_keff_walkers > 0:
            issues.add(
                "WARNING",
                "walker_density_and_k",
                "WalkerEvalDropped",
                f"{failed_walkers}/{n_sel} terminal walkers raised errors and {invalid_keff_walkers}/{n_sel} yielded invalid k_eff.",
                count=failed_walkers + invalid_keff_walkers,
                details="; ".join(failed_reasons) if failed_reasons else None,
            )
        if nan_theta_walkers > 0 or theta0_fallback_walkers > 0:
            issues.add(
                "WARNING",
                "walker_density_and_k",
                "WalkerThetaNanOrFallback",
                f"{nan_theta_walkers}/{n_sel} terminal walkers had non-finite ODE theta cells in details(); "
                f"{theta0_fallback_walkers}/{n_sel} used angular fallback; tracks target each sample's theta_v.",
                count=max(nan_theta_walkers, theta0_fallback_walkers),
            )
        if partial_radius_walkers > 0:
            issues.add(
                "WARNING",
                "walker_density_and_k",
                "WalkerPartialRadiusTrack",
                f"{partial_radius_walkers}/{n_sel} terminal walkers had incomplete r(t_obs) coverage over the data span.",
                count=partial_radius_walkers,
            )

    csv_fields = [
        "walker_index", "r_min_cm", "r_max_cm", "r_min_pc", "r_max_pc",
        "n_at_r_min_cm3", "n_at_r_max_cm3", "k_eff_loglog_fit", "k_eff_endpoint",
        "k_local_at_geom_mid", "k_local_median", "k_local_min", "k_local_max",
    ]
    with (out_dir / "walker_effective_k.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=csv_fields)
        writer.writeheader()
        writer.writerows(walker_rows)

    k_fit_vals = np.asarray([row["k_eff_loglog_fit"] for row in walker_rows], dtype=float)
    k_end_vals = np.asarray([row["k_eff_endpoint"] for row in walker_rows], dtype=float)
    k_mid_vals = np.asarray([row["k_local_at_geom_mid"] for row in walker_rows if row["k_local_at_geom_mid"] is not None], dtype=float)

    def _stats(arr):
        if arr.size == 0:
            return None
        return {
            "q16_50_84": [float(v) for v in np.quantile(arr, (0.16, 0.5, 0.84))],
            "mean": float(np.mean(arr)),
            "std": float(np.std(arr)),
        }

    fit_stats = _stats(k_fit_vals)
    end_stats = _stats(k_end_vals)
    mid_stats = _stats(k_mid_vals)

    # 1. Walker density profiles over the light-curve radius range
    fig, ax = plt.subplots(figsize=(8.8, 5.4))
    for i, (r_w, n_w, _) in enumerate(walker_tracks):
        ax.loglog(
            r_w, n_w, color="#137d83", alpha=0.16, lw=0.9,
            label=f"Terminal cold walkers (N={len(walker_tracks)})" if i == 0 else None,
        )
    sel_valid = np.isfinite(r_sel_uniform) & np.isfinite(best_n) & (r_sel_uniform > 0.0) & (best_n > 0.0)
    if sel_valid.any():
        sel_order = np.argsort(r_sel_uniform[sel_valid])
        r_sel = r_sel_uniform[sel_valid][sel_order]
        n_sel = best_n[sel_valid][sel_order]
        k_sel_plotted = best_k_loc[sel_valid][sel_order]
        ax.loglog(r_sel, n_sel, color="#c4512d", lw=2.2, zorder=10, label="Highest saved posterior")
    else:
        r_sel = np.array([], dtype=float)
        k_sel_plotted = np.array([], dtype=float)

    if not is_control and "R_bubble" in best_model_params:
        from jetfit.models.spheroidShellVegas import spheroid_bubble_radius
        wall_los = spheroid_bubble_radius(float(best_model_params.get("theta_v", 0.0)), best_model_params["R_bubble"], best_model_params.get("q", 1.0))
        ax.axvline(wall_los, color="#c4512d", ls="--", lw=1.1, alpha=0.75, label=r"Selected $R_{\rm wall}(\theta_v)$")

    info_lines = []
    if selected_keff is not None:
        info_lines.append(
            f"Best $k_{{\\rm eff}}$: {selected_keff['k_eff_loglog_fit']:.3f} (fit), "
            f"{selected_keff['k_eff_endpoint']:.3f} (end)"
        )
    if fit_stats is not None:
        med_k = fit_stats["q16_50_84"][1]
        info_lines.append(f"Walkers $k_{{\\rm eff}}$: {med_k:.3f} $\\pm$ {fit_stats['std']:.3f}")
    if info_lines:
        ax.text(
            0.03, 0.96, "\n".join(info_lines), transform=ax.transAxes,
            va="top", ha="left", fontsize=8.5,
            bbox={"boxstyle": "round,pad=0.35", "facecolor": "white", "alpha": 0.85, "edgecolor": "0.8"},
        )
    ax.set(xlabel="Radius [cm]", ylabel=r"$n_{\rm H}$ [cm$^{-3}$]")
    ax.grid(alpha=0.22, which="both")
    ax.legend(loc="lower right", fontsize=8.5)
    _add_radius_pc_axis(ax)
    profile_note = '\nBest-fit only; original walker samples unavailable' if chain is None else ''
    fig.suptitle(f"GRB {event}: {medium_label} density profiles along LOS theta_v{profile_note}", y=0.99, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out_dir / "walker_density_profiles.pdf", bbox_inches="tight")
    fig.savefig(out_dir / "walker_density_profiles.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    # 2. Local slope k(r) and walker effective k distribution
    fig, axes = plt.subplots(1, 2, figsize=(11.6, 4.8))
    for i, (r_w, _, k_w) in enumerate(walker_tracks):
        axes[0].semilogx(
            r_w, k_w, color="#137d83", alpha=0.16, lw=0.9,
            label=f"Terminal cold walkers (N={len(walker_tracks)})" if i == 0 else None,
        )
    if r_sel.size:
        axes[0].semilogx(r_sel, k_sel_plotted, color="#c4512d", lw=2.2, zorder=10, label="Highest saved posterior")
    axes[0].set(xlabel="Radius [cm]", ylabel=r"Local slope $k(r) = -d\ln n/d\ln r$")
    axes[0].grid(alpha=0.22)
    axes[0].legend(loc="best", fontsize=8)
    _add_radius_pc_axis(axes[0])

    if k_fit_vals.size >= 1:
        axes[1].hist(k_fit_vals, bins=min(20, max(6, k_fit_vals.size // 3)), color="#137d83", alpha=0.72, edgecolor="white")
        if fit_stats is not None:
            med_k = fit_stats["q16_50_84"][1]
            std_k = fit_stats["std"]
            axes[1].axvspan(med_k - std_k, med_k + std_k, color="#137d83", alpha=0.16, label=rf"Median $\pm$ STD ({med_k:.3f} $\pm$ {std_k:.3f})")
            axes[1].axvline(med_k, color="#0c5256", ls=":", lw=1.6)
        if selected_keff is not None:
            axes[1].axvline(selected_keff["k_eff_loglog_fit"], color="#c4512d", ls="--", lw=1.8, label=f"Best ({selected_keff['k_eff_loglog_fit']:.3f})")
        axes[1].legend(loc="best", fontsize=8)
    else:
        label = 'Original walker samples unavailable' if chain is None else 'No finite walker effective-k samples'
        axes[1].text(0.5, 0.5, label, ha="center", va="center", transform=axes[1].transAxes)
    axes[1].set(xlabel=r"Effective $k$ (uniform-$\log r$ OLS over light curve)", ylabel="Terminal-walker count")
    axes[1].grid(alpha=0.22)
    fig.suptitle(f"GRB {event}: effective $k$ over LOS light-curve radius range{profile_note}", y=0.99, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(out_dir / "walker_effective_k.pdf", bbox_inches="tight")
    fig.savefig(out_dir / "walker_effective_k.png", dpi=200, bbox_inches="tight")
    plt.close(fig)

    return {
        "definition": (
            f"Effective power-law index k for n(r) ~ r^(-k) sampled uniformly in log10(r) "
            f"({UNIFORM_LOG_R_SAMPLES} points) along each sample's theta_v over the LOS forward-shock radius span [r_min, r_max] across [t_obs_min, t_obs_max]."
        ),
        "selected": selected_keff,
        "walkers": {
            "missing_samples": chain is None,
            "count": len(walker_rows),
            "requested_count": len(indices),
            "failed_walkers": failed_walkers,
            "invalid_keff_walkers": invalid_keff_walkers,
            "theta0_fallback_walkers": theta0_fallback_walkers,
            "nan_theta_walkers": nan_theta_walkers,
            "partial_radius_walkers": partial_radius_walkers,
            "k_eff_loglog_fit_q16_50_84": fit_stats["q16_50_84"] if fit_stats else None,
            "k_eff_loglog_fit_mean": fit_stats["mean"] if fit_stats else None,
            "k_eff_loglog_fit_std": fit_stats["std"] if fit_stats else None,
            "k_eff_endpoint_q16_50_84": end_stats["q16_50_84"] if end_stats else None,
            "k_eff_endpoint_mean": end_stats["mean"] if end_stats else None,
            "k_eff_endpoint_std": end_stats["std"] if end_stats else None,
            "k_local_at_geom_mid_q16_50_84": mid_stats["q16_50_84"] if mid_stats else None,
        },
    }


def save_corner(samples, names, title, path, best_values=None):
    samples = np.asarray(samples, dtype=float)
    ndim = samples.shape[1]
    col_ranges = []
    for j in range(ndim):
        col = samples[:, j]
        col = col[np.isfinite(col)]
        if col.size == 0:
            col_ranges.append((-1.0, 1.0))
        else:
            lo, hi = float(np.min(col)), float(np.max(col))
            if hi > lo:
                col_ranges.append((lo, hi))
            else:
                pad = max(1.0e-3, 0.01 * abs(lo))
                col_ranges.append((lo - pad, hi + pad))
    is_large = ndim > 20
    fig = corner.corner(
        samples, labels=names, bins=20 if is_large else 28,
        quantiles=(0.16, 0.5, 0.84),
        range=col_ranges,
        max_n_ticks=3 if is_large else 5,
        show_titles=False, plot_datapoints=False, fill_contours=True,
        levels=(0.393, 0.865), color="#137d83",
        truths=best_values, truth_color="#c4512d",
        hist_kwargs={"color": "#137d83"},
        label_kwargs={"fontsize": 6 if is_large else (8 if ndim > 4 else 9)},
    )
    axes = np.asarray(fig.axes).reshape((ndim, ndim))
    title_fs = 5.0 if is_large else (8.0 if ndim <= 5 else 6.0)
    for j in range(ndim):
        col = samples[:, j]
        col = col[np.isfinite(col)]
        if col.size == 0:
            continue
        q16, q50, q84 = np.quantile(col, (0.16, 0.5, 0.84))
        std = float(np.std(col))
        if best_values is not None and np.isfinite(best_values[j]):
            if ndim <= 5:
                diag_title = (
                    f"{names[j]}\n"
                    f"best={best_values[j]:.3f} $\\pm$ {std:.3f}\n"
                    f"med={q50:.3f} (+{q84 - q50:.3f}/-{q50 - q16:.3f})"
                )
            else:
                diag_title = f"{names[j]}\nbest={best_values[j]:.3f} $\\pm$ {std:.3f}"
        else:
            diag_title = f"{names[j]}\nmed={q50:.3f} $\\pm$ {std:.3f}"
        axes[j, j].set_title(diag_title, fontsize=title_fs, pad=4)

    fig.suptitle(title, fontsize=11 if ndim <= 4 else 12, y=1.045 if ndim <= 5 else 1.01)
    fig.savefig(path, bbox_inches="tight")
    fig.savefig(Path(path).with_suffix(".png"), dpi=100 if is_large else 200, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("farm", type=Path)
    parser.add_argument("event")
    parser.add_argument("out", type=Path)
    parser.add_argument("--control", action="store_true", help="Use Lyra's queue_v2 old-medium control layout")
    parser.add_argument("--walker-profiles", type=int, default=0, help="Terminal cold-chain walkers to plot for density/effective-k (0 = all 100)")
    parser.add_argument("--allow-local-native", action="store_true", help="Allow running with any VegasAfterglow 2.0.8 native library build")
    args = parser.parse_args()
    farm = args.farm.resolve()
    event = args.event
    queue_name = "queue_v2" if args.control else "queue"
    medium_label = "old power-law medium" if args.control else "spherical wall"
    case = farm / queue_name / event
    report_path = farm / queue_name / f"validation_{event}.json" if args.control else farm / f"validation_{event}.json"
    report = json.loads(report_path.read_text())
    if report["event"] != event or report["vegas_version"] != "2.0.8":
        raise ValueError("Independent validation report is not for this 2.0.8 event")
    local_native_sha = sha256(native.__file__)
    if VegasAfterglow.__version__ != "2.0.8":
        raise ValueError("Run or plotting binary differs from VEGAS 2.0.8")
    if not args.allow_local_native and (
        report["native_sha256"] not in OFFICIAL_NATIVE_SHA.values()
        or local_native_sha != OFFICIAL_NATIVE_SHA["arm64"]
    ):
        raise ValueError("Run or plotting binary differs from the pinned official 2.0.8 builds")
    dispatch = json.loads((case / "dispatch.json").read_text())
    if args.control:
        bundle = Path(dispatch["command"][4])
        if bundle != farm.parent / "bundles" / event:
            raise ValueError("Control bundle path differs from its pinned local layout")
    else:
        remote_root = Path(dispatch["command"][2]).parent.parent
        bundle = farm / Path(dispatch["command"][3]).relative_to(remote_root)
    pins = json.loads((bundle / "pins.json").read_text())
    if sha256(bundle / "pins.json") != report["bundle_pins_sha256"]:
        raise ValueError("Bundle pin hash differs from validated run")
    params = Parameters.from_toml(tomllib.loads((bundle / "model.toml").read_text()))
    names = [item.name for item in params.fitting]
    if names != [item["name"] for item in pins["fitting_parameters"]]:
        raise ValueError("Chain parameter order differs from pinned model")
    with np.load(case / "result/chain.npz", allow_pickle=False) as data:
        chain = data["chain"]
        lnprob = data["lnprob"]
    if chain.shape != (report["iterations"], 100, report["dimension"]):
        raise ValueError("Chain shape differs from validated report")
    late_start = len(chain) // 2
    late_chain = chain[late_start:]
    late_prob = lnprob[late_start:]
    best_i = np.unravel_index(np.argmax(late_prob), late_prob.shape)
    best_theta = late_chain[best_i]
    best = params.samples_to_dict(best_theta)
    ampy = Ampy(
        bundle / "obs.csv", params,
        model_kw={"request_anchor_seconds": pins["anchor_seconds"]},
        bandpass_integration="none",
    )
    obs = ampy.obs.as_arrays
    predicted = np.asarray(ampy.mcmc.models.model(best), dtype=float)
    if predicted.shape != obs.values.shape or not np.isfinite(predicted).all():
        raise ValueError("Highest sampled point did not produce finite fluxes")
    ag_model = ampy.mcmc.models.afg_model(**best["model"], **ampy.mcmc.models.afg_kw)
    observed_times = obs.times[np.isfinite(obs.times) & (obs.times > 0)]
    mapped_times = np.geomspace(float(observed_times.min()), float(observed_times.max()), 180)
    mapped_radii_cm = np.asarray(powerlawVegasModel.radii(ag_model, mapped_times), dtype=float)
    if mapped_radii_cm.shape != mapped_times.shape:
        raise ValueError("Selected model returned an unexpected radius-time track shape")
    valid_radii = np.isfinite(mapped_radii_cm) & (mapped_radii_cm > 0)
    good = np.isfinite(obs.values) & np.isfinite(obs.errors) & (obs.errors > 0)
    resid = np.full(len(obs.values), np.nan)
    resid[good] = (obs.values[good] - predicted[good]) / obs.errors[good]

    args.out.mkdir(parents=True, exist_ok=False)
    summary = {
        "event": event,
        "solver": "VegasAfterglow 2.0.8",
        "medium": medium_label,
        "model_point": "highest saved cold-chain log posterior in last half; not optimized",
        "last_half_start_iteration": late_start,
        "log_posterior_at_selected_sample": float(late_prob[best_i]),
        "included_points": int(len(obs.values)),
        "finite_error_points": int(good.sum()),
        "observer_time_min_days": float(observed_times.min()),
        "observer_time_max_days": float(observed_times.max()),
        "model_mapped_radius_min_pc": float(mapped_radii_cm[valid_radii].min() / 3.085677581491367e18) if valid_radii.any() else None,
        "model_mapped_radius_max_pc": float(mapped_radii_cm[valid_radii].max() / 3.085677581491367e18) if valid_radii.any() else None,
        "radius_valid_points": int(valid_radii.sum()),
        "radius_requested_points": int(len(mapped_times)),
        "radius_note": "R(t) is from the selected forward model, not a direct radius measurement or posterior interval. Invalid returned radii are omitted and counted.",
        "median_abs_residual_in_quoted_sigma": float(np.median(np.abs(resid[good]))),
        "p90_abs_residual_in_quoted_sigma": float(np.quantile(np.abs(resid[good]), 0.9)),
        "residual_note": "Quoted-measurement-error units only; ignores fitted slop. Not reduced chi-square, evidence or model odds.",
        "run_host_native_sha256": report["native_sha256"],
        "lyra_plot_native_sha256": local_native_sha,
        "plot_architecture_note": "Saved parameters reevaluated with official arm64 2.0.8 on Lyra; Linux chains used the pinned x86_64 2.0.8 build where applicable.",
        "chain_sha256": report["chain_sha256"],
        "bundle_pins_sha256": report["bundle_pins_sha256"],
    }
    fig, ax = plt.subplots(figsize=(8.5, 5))
    if valid_radii.any():
        plotted_radii = np.where(valid_radii, mapped_radii_cm / 3.085677581491367e18, np.nan)
        ax.loglog(mapped_times, plotted_radii, color="#137d83", lw=2)
    else:
        ax.text(0.5, 0.5, "No finite positive model-mapped radii", ha="center", va="center", transform=ax.transAxes)
    if not args.control:
        wall_pc = float(best["model"]["R_bubble"] / 3.085677581491367e18)
        summary["selected_wall_radius_pc"] = wall_pc
        summary["wall_radius_over_last_model_mapped_radius"] = wall_pc / summary["model_mapped_radius_max_pc"] if valid_radii.any() else None
        ax.axhline(wall_pc, color="#c4512d", ls="--", label=r"Selected $R_{\rm bubble}$")
        ax.legend()
    ax.set(xlabel="Observer time (days)", ylabel="Model-mapped LOS radius (pc)")
    ax.grid(alpha=0.2)
    ax.set_title(f"GRB {event}: selected {medium_label} track over included data times")
    fig.tight_layout()
    fig.savefig(args.out / "radius_vs_observer_time.pdf")
    plt.close(fig)
    summary["effective_k_over_light_curve"] = plot_walker_density_and_k(
        args.out, event, medium_label, chain, params, ampy, ag_model,
        mapped_times, mapped_radii_cm, best["model"], args.control, args.walker_profiles,
    )
    (args.out / "fit_diagnostics.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (args.out / "posterior_parameters.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("category", "name", "scale", "q16", "median", "q84", "mean", "std", "selected_sample"))
        flat = late_chain.reshape(-1, late_chain.shape[-1])
        quantiles = np.quantile(flat, (0.16, 0.5, 0.84), axis=0)
        means = np.mean(flat, axis=0)
        stds = np.std(flat, axis=0)
        for j, item in enumerate(params.fitting):
            writer.writerow((item.category, item.name, item.scale, *quantiles[:, j], means[j], stds[j], best_theta[j]))

    lcg = LightCurvePlot(
        ampy.mcmc.models.afg_model, best, ampy.obs,
        meta=ampy.mcmc.models.afg_kw, title=None, dual=False,
    )
    times = lcg.default_times(160)
    extinction = ampy.extinction_model(Rv=3.1) if ampy.extinction_model is not None else None
    fluxes = fast_model_fluxes(lcg, best, times, extinction)
    for band, flux in fluxes.items():
        if band not in OPTION_MAP:
            continue
        lcg.ax.loglog(
            times, np.asarray(flux, dtype=float),
            color=OPTION_MAP[band]["color"], lw=1.4, ls="--", zorder=8,
        )
    lcg.plot_observation(best, excluded=True)
    lcg.ax.set_xlim(times.min(), times.max())
    lcg.ax.set_title(f"GRB {event}: 2.0.8 {medium_label}, highest saved sample")
    lcg.ax.figure.savefig(args.out / "light_curve.pdf", bbox_inches="tight")
    plt.close(lcg.ax.figure)

    fig, axes = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True, gridspec_kw={"height_ratios": [1.1, 1]})
    for band in sorted(set(obs.bands[good])):
        mask = good & (obs.bands == band)
        label = "spectral index" if str(band) == "nan" else str(band)
        color = "#666666" if label == "spectral index" else OPTION_MAP.get(label, {}).get("color", None)
        for ax in axes:
            ax.scatter(obs.times[mask], resid[mask], s=12, alpha=0.7, label=label, color=color)
    for ax in axes:
        ax.axhline(0, color="0.3", lw=1)
        ax.grid(alpha=0.2)
        ax.set_ylabel("Residual / quoted error")
    axes[0].set_title(f"GRB {event}: included-point residuals; full range")
    axes[1].set_ylim(-3.5, 3.5)
    axes[1].set_title("Central residuals (same points; outliers clipped by axis)")
    axes[1].set(xscale="log", xlabel="Observer time (days)")
    axes[0].legend(ncol=7, fontsize=6.5, loc="lower left")
    fig.text(0.5, 0.01, "Quoted errors exclude fitted slop; this is not a reduced chi-square.", ha="center", fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out / "residuals.pdf")
    plt.close(fig)

    stride = max(1, int(np.ceil(flat.shape[0] / 12000)))
    corner_samples = flat[::stride]
    medium_names = ("n017", "k") if args.control else ("R_bubble", "n_bubble", "omega")
    if not all(name in names for name in medium_names):
        raise ValueError("Missing required medium parameters for corner plot")
    med_idx = [names.index(name) for name in medium_names]
    save_corner(
        corner_samples[:, med_idx],
        [PARAMETER_LABELS[name] for name in medium_names],
        f"GRB {event}: {medium_label} parameters, last-half cold chain (not convergence-certified)",
        args.out / ("control_medium_corner.pdf" if args.control else "wall_corner.pdf"),
        best_values=best_theta[med_idx],
    )
    core_names = [name for name in CORE_NAMES if name in names]
    core_idx = [names.index(name) for name in core_names]
    save_corner(
        corner_samples[:, core_idx],
        [PARAMETER_LABELS[name] for name in core_names],
        f"GRB {event}: jet and {medium_label}, last-half cold chain",
        args.out / ("jet_control_corner.pdf" if args.control else "jet_wall_corner.pdf"),
        best_values=best_theta[core_idx],
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
