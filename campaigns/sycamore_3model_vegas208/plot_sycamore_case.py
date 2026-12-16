#!/usr/bin/env python3
"""Generate post-fit diagnostics, light curves, walker density/effective-k plots, and corner plots for Sycamore runs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_REPO_ROOT = str(Path(__file__).resolve().parents[2])
if not sys.path or sys.path[0] != _REPO_ROOT:
    sys.path.insert(0, _REPO_ROOT)

import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native
from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import (
    CORE_NAMES,
    PARAMETER_LABELS as BASE_PARAMETER_LABELS,
    _add_radius_pc_axis,
    plot_walker_density_and_k,
    save_corner,
)
from jetfit.ampy import Ampy
from jetfit.mcmc.parameters import Parameters
from jetfit.models.powerlawVegas import powerlawVegasModel
from scripts.plot.base import OPTION_MAP
from scripts.plot.visualize import LightCurvePlot
from scripts.plot_spread_light_curves import fast_model_fluxes


PARAMETER_LABELS = {
    **BASE_PARAMETER_LABELS,
    "ebv_source_frame": r"$E(B-V)_{\rm host}$",
    "rv_milky_way": r"$\log_{10}(R_{V,{\rm MW}})$",
    "av_source_frame": r"$A_{V,{\rm host}}$",
    "c2": r"$c_2$",
    "c4": r"$c_4$",
}
TROTTER_CORNER_NAMES = ("av_source_frame", "c2", "c4")
SYCAMORE_CORE_NAMES = (
    "E_j_core_52", "Gamma_0_core_avg", "eps_e", "eps_b", "p",
    "theta_c", "theta_v", "s", "R_bubble", "q", "n_bubble", "omega", "n017", "k",
)


def _param_label(name: str, scale_map: dict[str, str]) -> str:
    if name == "q":
        return r"$q$" if scale_map.get("q") == "linear" else r"$\log_{10}(q)$"
    return PARAMETER_LABELS.get(name, name)


def _plot_anisotropy_profiles(out_dir: Path, event: str, ag_model, best_model: dict, mapped_radii_cm: np.ndarray) -> None:
    """Plot polar, jet-edge, and equatorial density profiles for anisotropic free-q wall models."""
    valid = np.isfinite(mapped_radii_cm) & (mapped_radii_cm > 0)
    r_polar = float(best_model["R_bubble"])
    r_eq = r_polar / float(best_model["q"])
    r_min = min(float(mapped_radii_cm[valid].min()) * 0.5, min(r_polar, r_eq) * 0.25) if valid.any() else min(r_polar, r_eq) * 0.2
    r_max = max(float(mapped_radii_cm[valid].max()) * 1.5, max(r_polar, r_eq) * 2.5) if valid.any() else max(r_polar, r_eq) * 5.0
    r_grid = np.geomspace(r_min, r_max, 400)
    theta_c = float(best_model.get("theta_c", 0.05))
    angles = [
        (0.0, r"Polar ($\theta = 0$)", "#c4512d", "-"),
        (theta_c, rf"Jet core edge ($\theta = \theta_c = {theta_c:.3f}$ rad)", "#137d83", "--"),
        (0.5 * np.pi, r"Equator ($\theta = \pi/2$)", "#3d4c7a", "-."),
    ]
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    for theta, label, color, ls in angles:
        n_vals = np.asarray(ag_model.number_density_cm3(r_grid, theta=theta), dtype=float)
        ax.loglog(r_grid, n_vals, color=color, ls=ls, lw=2.0, label=label)
    if valid.any():
        ax.axvspan(float(mapped_radii_cm[valid].min()), float(mapped_radii_cm[valid].max()), color="#137d83", alpha=0.10, label="Traversed on-axis light-curve radii")
    ax.axvline(float(best_model["R_bubble"]), color="#c4512d", ls=":", lw=1.2, alpha=0.8, label=r"Selected $R_{\rm polar}$")
    ax.axvline(float(best_model["R_bubble"]) / float(best_model["q"]), color="#3d4c7a", ls=":", lw=1.2, alpha=0.8, label=r"Selected $R_{\rm eq} = R_{\rm bubble}/q$")
    ax.set(xlabel="Radius [cm]", ylabel=r"$n_{\rm H}$ [cm$^{-3}$]")
    ax.grid(alpha=0.22, which="both")
    ax.legend(loc="best", fontsize=8.5)
    _add_radius_pc_axis(ax)
    fig.suptitle(f"GRB {event}: anisotropic spheroidal wall ($q={best_model['q']:.3f}$)", y=0.99, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out_dir / "anisotropy_density_profiles.pdf", bbox_inches="tight")
    fig.savefig(out_dir / "anisotropy_density_profiles.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def plot_case(case_dir: Path, result_dir: Path, out_dir: Path, walker_profiles: int = 0) -> dict:
    """Create all post-fit diagnostic plots and CSV/JSON summaries for one completed case."""
    case_dir = case_dir.resolve()
    result_dir = result_dir.resolve()
    out_dir = out_dir.resolve()

    if VegasAfterglow.__version__ != "2.0.8":
        raise RuntimeError(f"Expected VegasAfterglow==2.0.8, found {VegasAfterglow.__version__}")

    case_meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
    event = case_meta["event"]
    variant = case_meta["variant"]
    is_powerlaw = variant == "powerlaw"
    medium_label = {
        "powerlaw": "power-law CSM (CCM89)",
        "wall": "spherical wall (CCM89)",
        "wall_trotter_dust": "spherical wall (Trotter dust)",
        "wall_free_q": "spheroidal wall (free q, CCM89)",
        "wall_free_q_log": "spheroidal wall (free log10 q, CCM89)",
        "wall_t10": "spherical wall (q = 1, 10 temps, CCM89)",
        "wall_prod10k": "spherical wall (q = 1, 10k prod, CCM89)",
    }.get(variant, f"spherical wall ({variant})")

    params = Parameters.from_toml(tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8")))
    names = [item.name for item in params.fitting]
    scale_map = {item.name: str(item.scale.value) for item in params.fitting}
    if names != [item["name"] for item in case_meta["fitting_parameters"]]:
        raise ValueError("Chain parameter order differs from case.json")

    with np.load(result_dir / "chain.npz", allow_pickle=False) as data:
        chain = np.asarray(data["chain"], dtype=float)
        lnprob = np.asarray(data["lnprob"], dtype=float)
    if chain.ndim == 4:
        chain = chain[:, 0, :, :]
    if lnprob.ndim == 3:
        lnprob = lnprob[:, 0, :]

    late_start = max(0, len(chain) // 2)
    late_chain = chain[late_start:]
    late_prob = lnprob[late_start:]
    best_i = np.unravel_index(np.nanargmax(late_prob), late_prob.shape)
    best_theta = late_chain[best_i]
    best = params.samples_to_dict(best_theta)

    model_kw = (
        {"request_anchor_seconds": case_meta["anchor_seconds"]}
        if case_meta["model_name"] == "StructuredSpheroidShellVegasDylanSpectrumModel"
        and case_meta.get("anchor_seconds") is not None
        else {}
    )
    ampy = Ampy(
        case_dir / "obs.csv",
        params,
        model_kw=model_kw,
        bandpass_integration=case_meta.get("bandpass_integration", "none"),
    )
    obs = ampy.obs.as_arrays
    predicted = np.asarray(ampy.mcmc.models.model(best), dtype=float)
    if predicted.shape != obs.values.shape or not np.isfinite(predicted).all():
        raise ValueError("Highest saved posterior sample did not produce finite fluxes")

    ag_model = ampy.mcmc.models.afg_model(**best["model"], **ampy.mcmc.models.afg_kw)
    observed_times = obs.times[np.isfinite(obs.times) & (obs.times > 0)]
    mapped_times = np.geomspace(float(observed_times.min()), float(observed_times.max()), 180)
    mapped_radii_cm = np.asarray(powerlawVegasModel.radii(ag_model, mapped_times), dtype=float)
    valid_radii = np.isfinite(mapped_radii_cm) & (mapped_radii_cm > 0)

    good = np.isfinite(obs.values) & np.isfinite(obs.errors) & (obs.errors > 0)
    resid = np.full(len(obs.values), np.nan)
    resid[good] = (obs.values[good] - predicted[good]) / obs.errors[good]

    out_dir.mkdir(parents=True, exist_ok=True)
    for stale_name in ("walker_effective_k.csv", "posterior_parameters.csv"):
        stale = out_dir / stale_name
        if stale.exists():
            stale.unlink()

    summary = {
        "event": event,
        "variant": variant,
        "solver": "VegasAfterglow 2.0.8",
        "medium": medium_label,
        "source_extinction_model": case_meta["source_extinction_model"],
        "chain_iterations": int(chain.shape[0]),
        "last_half_start_iteration": int(late_start),
        "log_posterior_at_selected_sample": float(late_prob[best_i]),
        "included_points": int(len(obs.values)),
        "finite_error_points": int(good.sum()),
        "observer_time_min_days": float(observed_times.min()),
        "observer_time_max_days": float(observed_times.max()),
        "model_mapped_radius_min_pc": float(mapped_radii_cm[valid_radii].min() / 3.085677581491367e18) if valid_radii.any() else None,
        "model_mapped_radius_max_pc": float(mapped_radii_cm[valid_radii].max() / 3.085677581491367e18) if valid_radii.any() else None,
        "median_abs_residual_in_quoted_sigma": float(np.median(np.abs(resid[good]))),
        "p90_abs_residual_in_quoted_sigma": float(np.quantile(np.abs(resid[good]), 0.9)),
        "native_sha256": sha256(Path(native.__file__)),
        "chain_sha256": sha256(result_dir / "chain.npz"),
    }

    fig, ax = plt.subplots(figsize=(8.5, 5))
    if valid_radii.any():
        plotted_radii = np.where(valid_radii, mapped_radii_cm / 3.085677581491367e18, np.nan)
        ax.loglog(mapped_times, plotted_radii, color="#137d83", lw=2)
    else:
        ax.text(0.5, 0.5, "No finite positive model-mapped radii", ha="center", va="center", transform=ax.transAxes)
    if not is_powerlaw and "R_bubble" in best["model"]:
        wall_pc = float(best["model"]["R_bubble"] / 3.085677581491367e18)
        summary["selected_wall_radius_pc"] = wall_pc
        if "q" in best["model"]:
            q_val = float(best["model"]["q"])
            summary["selected_q"] = q_val
            summary["selected_equatorial_wall_radius_pc"] = wall_pc / q_val
        summary["wall_radius_over_last_model_mapped_radius"] = (
            wall_pc / summary["model_mapped_radius_max_pc"] if valid_radii.any() else None
        )
        ax.axhline(wall_pc, color="#c4512d", ls="--", label=r"Selected $R_{\rm bubble}$")
        ax.legend()
    ax.set(xlabel="Observer time (days)", ylabel="Model-mapped on-axis radius (pc)")
    ax.grid(alpha=0.2)
    ax.set_title(f"GRB {event}: selected {medium_label} track")
    fig.tight_layout()
    fig.savefig(out_dir / "radius_vs_observer_time.pdf")
    plt.close(fig)

    summary["effective_k_over_light_curve"] = plot_walker_density_and_k(
        out_dir, event, medium_label, chain, params, ampy, ag_model,
        mapped_times, mapped_radii_cm, best["model"], is_powerlaw, walker_profiles,
    )
    if variant in ("wall_free_q", "wall_free_q_log"):
        _plot_anisotropy_profiles(out_dir, event, ag_model, best["model"], mapped_radii_cm)
    with (out_dir / "fit_diagnostics.json").open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")

    flat = late_chain.reshape(-1, late_chain.shape[-1])
    quantiles = np.quantile(flat, (0.16, 0.5, 0.84), axis=0)
    means = np.mean(flat, axis=0)
    stds = np.std(flat, axis=0)
    with (out_dir / "posterior_parameters.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("category", "name", "scale", "q16", "median", "q84", "mean", "std", "selected_sample"))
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
    lcg.ax.figure.savefig(out_dir / "light_curve.pdf", bbox_inches="tight")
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
    axes[0].set_title(f"GRB {event} ({variant}): included-point residuals")
    axes[1].set_ylim(-3.5, 3.5)
    axes[1].set_title("Central residuals (clipped to +/-3.5 sigma)")
    axes[1].set(xscale="log", xlabel="Observer time (days)")
    axes[0].legend(ncol=7, fontsize=6.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(out_dir / "residuals.pdf")
    plt.close(fig)

    stride = max(1, int(np.ceil(flat.shape[0] / 12000)))
    corner_samples = flat[::stride]

    if is_powerlaw:
        medium_names = ("n017", "k")
    elif variant in ("wall_free_q", "wall_free_q_log"):
        medium_names = ("R_bubble", "q", "n_bubble", "omega")
    else:
        medium_names = ("R_bubble", "n_bubble", "omega")
    med_idx = [names.index(name) for name in medium_names if name in names]
    if len(med_idx) >= 2:
        save_corner(
            corner_samples[:, med_idx],
            [_param_label(names[i], scale_map) for i in med_idx],
            f"GRB {event}: {medium_label} parameters",
            out_dir / "corner_medium.pdf",
            best_values=best_theta[med_idx],
        )

    core_names = [name for name in SYCAMORE_CORE_NAMES if name in names]
    core_idx = [names.index(name) for name in core_names]
    save_corner(
        corner_samples[:, core_idx],
        [_param_label(name, scale_map) for name in core_names],
        f"GRB {event}: jet and {medium_label}",
        out_dir / "corner_core.pdf",
        best_values=best_theta[core_idx],
    )

    if variant == "wall_trotter_dust":
        dust_names = [name for name in TROTTER_CORNER_NAMES if name in names]
        if len(dust_names) >= 2:
            dust_idx = [names.index(name) for name in dust_names]
            save_corner(
                corner_samples[:, dust_idx],
                [PARAMETER_LABELS.get(name, name) for name in dust_names],
                f"GRB {event}: Trotter dust parameters",
                out_dir / "corner_dust.pdf",
                best_values=best_theta[dust_idx],
            )

    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, help="Single case directory.")
    parser.add_argument("--result-dir", type=Path, help="Single result directory containing chain.npz.")
    parser.add_argument("--out-dir", type=Path, help="Output plot directory (defaults to <result_dir>/plots).")
    parser.add_argument("--all", action="store_true", help="Plot all completed runs found under --results-root.")
    parser.add_argument(
        "--results-root",
        type=Path,
        default=Path(_REPO_ROOT) / "results" / "sycamore_3model_vegas208",
        help="Root directory containing <EVENT>/<VARIANT>/chain.npz when --all is used.",
    )
    parser.add_argument(
        "--tasks-tsv",
        type=Path,
        default=Path(__file__).resolve().parent / "tasks.tsv",
        help="Path to tasks.tsv when --all is used.",
    )
    parser.add_argument("--walker-profiles", type=int, default=0, help="Terminal cold walkers to plot (0 = all).")
    args = parser.parse_args()

    if args.all:
        tasks_path = args.tasks_tsv.resolve()
        plotted = 0
        with tasks_path.open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                ev, var = row["event"], row["variant"]
                case_dir = Path(_REPO_ROOT) / row["case_dir"]
                res_dir = args.results_root / ev / var
                if not (res_dir / "chain.npz").exists():
                    continue
                out_dir = res_dir / "plots"
                print(f"Plotting {ev}/{var} -> {out_dir}", flush=True)
                plot_case(case_dir, res_dir, out_dir, walker_profiles=args.walker_profiles)
                plotted += 1
        print(f"PLOTTED {plotted} completed Sycamore runs.", flush=True)
        return

    if args.case_dir is None or args.result_dir is None:
        parser.error("Provide --case-dir and --result-dir, or pass --all.")
    out_dir = args.out_dir if args.out_dir is not None else (args.result_dir / "plots")
    summary = plot_case(args.case_dir, args.result_dir, out_dir, walker_profiles=args.walker_profiles)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
