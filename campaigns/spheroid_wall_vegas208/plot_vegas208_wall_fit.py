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
import tomllib

import corner
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native

from jetfit.ampy import Ampy
from jetfit.mcmc.parameters import Parameters
from scripts.plot.base import OPTION_MAP
from scripts.plot.visualize import LightCurvePlot
from scripts.plot_spread_light_curves import fast_model_fluxes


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


def save_corner(samples, names, title, path):
    fig = corner.corner(
        samples, labels=names, bins=28, quantiles=(0.16, 0.5, 0.84),
        show_titles=False, plot_datapoints=False, fill_contours=True,
        levels=(0.393, 0.865), color="#137d83",
        hist_kwargs={"color": "#137d83"},
        label_kwargs={"fontsize": 8},
    )
    fig.suptitle(title, fontsize=12)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("farm", type=Path)
    parser.add_argument("event")
    parser.add_argument("out", type=Path)
    parser.add_argument("--control", action="store_true", help="Use Lyra's queue_v2 old-medium control layout")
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
    if (
        VegasAfterglow.__version__ != "2.0.8"
        or report["native_sha256"] not in OFFICIAL_NATIVE_SHA.values()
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
    mapped_radii_cm = np.asarray(ag_model.radii(mapped_times), dtype=float)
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
    ax.set(xlabel="Observer time (days)", ylabel="Model-mapped on-axis radius (pc)")
    ax.grid(alpha=0.2)
    ax.set_title(f"GRB {event}: selected {medium_label} track over included data times")
    fig.tight_layout()
    fig.savefig(args.out / "radius_vs_observer_time.pdf")
    plt.close(fig)
    (args.out / "fit_diagnostics.json").write_text(json.dumps(summary, indent=2) + "\n")
    with (args.out / "posterior_parameters.csv").open("x", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(("category", "name", "scale", "q16", "median", "q84", "selected_sample"))
        flat = late_chain.reshape(-1, late_chain.shape[-1])
        quantiles = np.quantile(flat, (0.16, 0.5, 0.84), axis=0)
        for j, item in enumerate(params.fitting):
            writer.writerow((item.category, item.name, item.scale, *quantiles[:, j], best_theta[j]))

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
    save_corner(
        corner_samples[:, [names.index(name) for name in medium_names]],
        [PARAMETER_LABELS[name] for name in medium_names],
        f"GRB {event}: {medium_label} parameters, last-half cold chain (not convergence-certified)",
        args.out / ("control_medium_corner.pdf" if args.control else "wall_corner.pdf"),
    )
    core_names = [name for name in CORE_NAMES if name in names]
    save_corner(
        corner_samples[:, [names.index(name) for name in core_names]],
        [PARAMETER_LABELS[name] for name in core_names],
        f"GRB {event}: jet and {medium_label}, last-half cold chain",
        args.out / ("jet_control_corner.pdf" if args.control else "jet_wall_corner.pdf"),
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
