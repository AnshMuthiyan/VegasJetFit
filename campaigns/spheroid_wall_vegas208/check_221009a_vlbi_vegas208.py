"""Out-of-sample 5 GHz VLBI check for the saved 221009A wall fit.

Use the paper's circular-Gaussian-equivalent second-moment FWHM, not a shock
radius. This reads an existing chain and never changes or resumes a fit.
"""

import argparse
import csv
import hashlib
import json
from pathlib import Path
import tomllib

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
import numpy as np
import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native
from VegasAfterglow.units import mas

from jetfit.ampy import Ampy
from jetfit.mcmc.parameters import Parameters


ARM64_SHA = "8a816096e8b63dc06d05ac38b56cf5835a5e36c7d6696ab176143b4e5c95f674"
OBSERVED_FWHM_MAS = 0.31
OBSERVED_SIGMA_MAS = 0.04
OBSERVED_FLUX_UJY = 180.0
OBSERVED_FLUX_SIGMA_UJY = 10.0
TIME_SECONDS = 231.0 * 86400.0
FREQUENCY_HZ = 5e9


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def image_diagnostics(model, pixels, fov_mas):
    image = model.sky_image(np.array([TIME_SECONDS]), nu_obs=FREQUENCY_HZ,
                            fov=fov_mas * mas, npixel=pixels)
    brightness = np.asarray(image.image[0], dtype=np.float64)
    if brightness.shape != (pixels, pixels) or not np.isfinite(brightness).all():
        raise ValueError("Sky image has wrong shape or nonfinite brightness")
    if np.min(brightness) < 0 or np.sum(brightness) <= 0:
        raise ValueError("Sky image is negative or blank")
    # The image's equal-area pixels turn the paper's integral into a sum.
    coordinate = (np.arange(pixels) + 0.5 - pixels / 2) * fov_mas / pixels
    x, y = np.meshgrid(coordinate, coordinate, indexing="ij")
    weight = float(np.sum(brightness))
    x_center = float(np.sum(brightness * x) / weight)
    y_center = float(np.sum(brightness * y) / weight)
    second_central = float(np.sum(brightness * ((x - x_center) ** 2 + (y - y_center) ** 2)) / weight)
    fwhm_mas = float(np.sqrt(4 * np.log(2) * second_central))
    flux_ujy = float(weight * image.pixel_solid_angle / 1e-23 * 1e6)
    edge = max(1, pixels // 100)
    edge_fraction = float((np.sum(brightness[:edge, :]) + np.sum(brightness[-edge:, :])
                           + np.sum(brightness[:, :edge]) + np.sum(brightness[:, -edge:])) / weight)
    return {
        "pixels": pixels,
        "field_of_view_mas": fov_mas,
        "pixel_mas": fov_mas / pixels,
        "fwhm_mas": fwhm_mas,
        "image_flux_ujy": flux_ujy,
        "brightness_centroid_mas": [x_center, y_center],
        "edge_brightness_fraction_upper_bound": edge_fraction,
        "image": brightness,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("farm", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--pixels", type=int, default=256)
    parser.add_argument("--fov-mas", type=float, default=4.0)
    parser.add_argument("--ensemble", type=int, default=0,
                        help="Deterministic last-half cold-chain image checks; descriptive, not a credible interval")
    args = parser.parse_args()
    farm = args.farm.resolve()
    report = json.loads((farm / "validation_221009A.json").read_text())
    if report["event"] != "221009A" or report["vegas_version"] != "2.0.8":
        raise ValueError("Wrong validated event or Vegas version")
    if VegasAfterglow.__version__ != "2.0.8" or sha256(native.__file__) != ARM64_SHA:
        raise ValueError("Run with the official pinned arm64 Vegas 2.0.8 build")
    case = farm / "queue/221009A"
    dispatch = json.loads((case / "dispatch.json").read_text())
    remote_root = Path(dispatch["command"][2]).parent.parent
    bundle = farm / Path(dispatch["command"][3]).relative_to(remote_root)
    pins = json.loads((bundle / "pins.json").read_text())
    if sha256(bundle / "pins.json") != report["bundle_pins_sha256"]:
        raise ValueError("Bundle does not match validated fit")
    chain_file = case / "result/chain.npz"
    if sha256(chain_file) != report["chain_sha256"]:
        raise ValueError("Chain does not match validated fit")
    params = Parameters.from_toml(tomllib.loads((bundle / "model.toml").read_text()))
    with np.load(chain_file, allow_pickle=False) as data:
        chain, lnprob = data["chain"], data["lnprob"]
    if chain.shape != (report["iterations"], report["walkers"], report["dimension"]):
        raise ValueError("Unexpected chain shape")
    late_start = len(chain) // 2
    best_i = np.unravel_index(np.argmax(lnprob[late_start:]), lnprob[late_start:].shape)
    selected_theta = chain[late_start:][best_i]
    best = params.samples_to_dict(selected_theta)
    ampy = Ampy(bundle / "obs.csv", params,
                model_kw={"request_anchor_seconds": pins["anchor_seconds"]},
                bandpass_integration="none")
    model = ampy.mcmc.models.afg_model(**best["model"], **ampy.mcmc.models.afg_kw)
    diagnostic = image_diagnostics(model.vegas_model, args.pixels, args.fov_mas)
    image = diagnostic.pop("image")
    direct_flux = model.vegas_model.flux_density(
        np.array([TIME_SECONDS]), np.array([FREQUENCY_HZ])
    )
    direct_flux_ujy = float(np.asarray(direct_flux.total).reshape(-1)[0] / 1e-23 * 1e6)
    with (bundle / "obs.csv").open(newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if row["Include"] and float(row["Include"]) == 1.0]
    max_time_days = max(float(row["Time"]) / 86400 if row["TimeUnits"] == "s"
                        else float(row["Time"]) for row in rows if row["TimeUnits"] in ("s", "d"))
    radio_rows = [row for row in rows if row["Wave"] and row["WaveUnits"] == "Hz"
                  and float(row["Wave"]) < 1e12]
    result = {
        "event": "221009A", "solver": "VegasAfterglow 2.0.8",
        "sample": "highest saved cold log-posterior in final 1500 iterations; not converged or optimized",
        "observer_time_days": 231.0, "frequency_hz": FREQUENCY_HZ,
        "observed_fwhm_mas": OBSERVED_FWHM_MAS,
        "observed_fwhm_sigma_mas": OBSERVED_SIGMA_MAS,
        "observed_flux_ujy": OBSERVED_FLUX_UJY,
        "observed_flux_sigma_ujy": OBSERVED_FLUX_SIGMA_UJY,
        "max_included_time_days": max_time_days,
        "included_radio_frequencies_hz": sorted({float(row["Wave"]) for row in radio_rows}),
        "included_5ghz_points": sum(abs(float(row["Wave"]) - FREQUENCY_HZ) < 1e8 for row in radio_rows),
        "selected_log_posterior": float(lnprob[late_start:][best_i]),
        "direct_model_flux_ujy": direct_flux_ujy,
        "image_to_direct_flux_ratio": diagnostic["image_flux_ujy"] / direct_flux_ujy,
        "selected_parameters": {name: float(value) for name, value in zip((p.name for p in params.fitting), selected_theta)},
        "run_native_sha256": report["native_sha256"],
        "local_native_sha256": sha256(native.__file__),
        "chain_sha256": report["chain_sha256"],
        "bundle_pins_sha256": report["bundle_pins_sha256"],
        "method": "Central second moment, Eq. 5 of Giarratana et al. arXiv:2610.02988v1; finite-field image flux uses pixel solid angle.",
        "method_uncertainty": "Paper reports 10-20% agreement between this image statistic and circular-Gaussian visibility fit; formal measurement sigma alone is not total model-comparison uncertainty.",
        **diagnostic,
    }
    result["fwhm_residual_mas"] = diagnostic["fwhm_mas"] - OBSERVED_FWHM_MAS
    result["fwhm_residual_over_measurement_sigma_only"] = result["fwhm_residual_mas"] / OBSERVED_SIGMA_MAS
    ensemble_rows = []
    if args.ensemble:
        flat = chain[late_start:].reshape(-1, chain.shape[-1])
        positions = np.sort(np.random.default_rng(20261201).choice(
            len(flat), size=min(args.ensemble, len(flat)), replace=False))
        for position in positions:
            try:
                sample = params.samples_to_dict(flat[position])
                sample_model = ampy.mcmc.models.afg_model(
                    **sample["model"], **ampy.mcmc.models.afg_kw)
                sampled = image_diagnostics(sample_model.vegas_model, args.pixels, args.fov_mas)
                sampled.pop("image")
                ensemble_rows.append({
                    "flat_late_chain_position": int(position),
                    "fwhm_mas": sampled["fwhm_mas"],
                    "image_flux_ujy": sampled["image_flux_ujy"],
                    "edge_brightness_fraction_upper_bound": sampled["edge_brightness_fraction_upper_bound"],
                    "error": "",
                })
            except (ValueError, RuntimeError, OverflowError) as exc:
                ensemble_rows.append({
                    "flat_late_chain_position": int(position),
                    "fwhm_mas": "", "image_flux_ujy": "",
                    "edge_brightness_fraction_upper_bound": "", "error": str(exc),
                })
        finite_sizes = [row["fwhm_mas"] for row in ensemble_rows if row["fwhm_mas"] != ""]
        result["ensemble_note"] = "Deterministic scattered last-half cold-chain image checks only; chain is not convergence-certified."
        result["ensemble_requested"] = len(positions)
        result["ensemble_finite"] = len(finite_sizes)
        result["ensemble_fwhm_min_mas"] = float(min(finite_sizes)) if finite_sizes else None
        result["ensemble_fwhm_max_mas"] = float(max(finite_sizes)) if finite_sizes else None
    args.out.mkdir(parents=True, exist_ok=False)
    (args.out / "vlbi_diagnostic.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    if ensemble_rows:
        with (args.out / "posterior_image_checks.csv").open("x", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(ensemble_rows[0]))
            writer.writeheader()
            writer.writerows(ensemble_rows)
    fig, ax = plt.subplots(figsize=(6, 5))
    positive = image[image > 0]
    ax.imshow(image.T, origin="lower", extent=(-args.fov_mas / 2, args.fov_mas / 2,
                                                -args.fov_mas / 2, args.fov_mas / 2),
              cmap="inferno", norm=LogNorm(vmin=max(float(np.max(image)) * 1e-4,
                                               float(np.min(positive))), vmax=float(np.max(image))))
    zoom_mas = max(0.03, 3 * diagnostic["fwhm_mas"])
    ax.set_xlim(-zoom_mas, zoom_mas)
    ax.set_ylim(-zoom_mas, zoom_mas)
    ax.set(xlabel="Angular offset (mas)", ylabel="Angular offset (mas)",
           title="GRB 221009A: saved wall fit at 231 d, 5 GHz")
    ax.text(0.02, 0.98, f"Gaussian-equivalent FWHM = {diagnostic['fwhm_mas']:.3f} mas\n"
            f"VLBI = {OBSERVED_FWHM_MAS:.2f} +/- {OBSERVED_SIGMA_MAS:.2f} mas",
            transform=ax.transAxes, va="top", color="white")
    fig.tight_layout()
    fig.savefig(args.out / "sky_image_231d_5ghz.png", dpi=180)
    plt.close(fig)
    if ensemble_rows:
        finite_rows = [row for row in ensemble_rows if row["fwhm_mas"] != ""]
        fig, axes = plt.subplots(1, 2, figsize=(9, 4.2))
        for ax, key, observed, sigma, selected, ylabel in (
            (axes[0], "fwhm_mas", OBSERVED_FWHM_MAS, OBSERVED_SIGMA_MAS,
             diagnostic["fwhm_mas"], "Gaussian-equivalent FWHM (mas)"),
            (axes[1], "image_flux_ujy", OBSERVED_FLUX_UJY, OBSERVED_FLUX_SIGMA_UJY,
             diagnostic["image_flux_ujy"], "5 GHz flux (microJy)"),
        ):
            ax.errorbar([1], [observed], yerr=[sigma], fmt="o", color="#ad3d27",
                        capsize=5, label="VLBI measurement")
            ax.scatter(np.linspace(-0.15, 0.15, len(finite_rows)),
                       [row[key] for row in finite_rows], s=24, alpha=0.75,
                       color="#137d83", label="Saved chain points")
            ax.scatter([0], [selected], marker="D", s=58, color="#102f41",
                       label="Highest saved sample")
            ax.set_xlim(-0.5, 1.5)
            ax.set_xticks([0, 1], ["Existing fit", "VLBI"])
            ax.set_ylabel(ylabel)
            ax.grid(axis="y", alpha=0.2)
        axes[0].legend(fontsize=8, loc="upper left")
        fig.suptitle("GRB 221009A at 231 days: out-of-sample 5 GHz test")
        fig.text(0.5, 0.01, "Saved chain is not convergence-certified; points are descriptive, not a credible interval.",
                 ha="center", fontsize=8)
        fig.tight_layout(rect=(0, 0.04, 1, 0.96))
        fig.savefig(args.out / "vlbi_comparison_231d_5ghz.pdf")
        fig.savefig(args.out / "vlbi_comparison_231d_5ghz.png", dpi=180)
        plt.close(fig)
    print(json.dumps({key: value for key, value in result.items() if key not in ("selected_parameters",)},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
