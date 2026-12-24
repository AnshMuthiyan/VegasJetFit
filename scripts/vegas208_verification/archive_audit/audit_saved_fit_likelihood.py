# Adapted 2026-12-23 from the team's November 2026 archive: repository paths now
# resolve to THIS checkout (env JETFIT_REPO overrides). Inputs not in the repo
# (jetfit/results/<tag>/...) come from scripts/production/package_lyra_fits.py
# unpacked at the repository root. Not executed here: those inputs are absent.
"""Read-only GRB 090424 request-group exposure at saved cold walker positions."""

import os
import argparse
import copy
import csv
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(os.environ.get("JETFIT_REPO", Path(__file__).resolve().parents[3]))
AUDIT = ROOT
CONFIG = AUDIT / "run_configs/bandpass_integration/090424_trotter"
sys.path.insert(0, str(AUDIT))

from jetfit.ampy import Ampy  # noqa: E402
from jetfit.mcmc.mcmc import calibration_offsets, chi_squared, slop  # noqa: E402
from jetfit.models.powerlawJetVegasDylanSpectrum import (  # noqa: E402
    PowerlawJetVegasDylanSpectrumModel,
)
import VegasAfterglow.VegasAfterglowC as native  # noqa: E402


class EarlyAnchorModel(PowerlawJetVegasDylanSpectrumModel):
    """Counterfactual: prepend one unused epoch to each spectral request."""

    def spectral_flux(self, t, nu, **kwargs):
        times = np.atleast_1d(np.asarray(t, dtype=float))
        freqs = np.atleast_1d(np.asarray(nu, dtype=float))
        if times.size == 1 and freqs.size > 1:
            times = np.full(freqs.shape, times[0])
        elif freqs.size == 1 and times.size > 1:
            freqs = np.full(times.shape, freqs[0])
        if times.shape != freqs.shape or np.any(times <= 0):
            raise ValueError("Expected positive, paired time/frequency arrays")
        augmented = super().spectral_flux(
            np.r_[0.01 * times.min(), times], np.r_[freqs[0], freqs],
            **kwargs,
        )
        return np.asarray(augmented)[1:]


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def pointwise_chi2(modeled, obs, slops):
    values = obs.as_arrays.values
    errors = obs.as_arrays.errors
    result = ((values - modeled) / errors) ** 2
    if slops is not None:
        flux = obs.flux_loc
        s = slops if isinstance(slops, float) else slops[flux]
        f = modeled[flux]
        sig = np.sqrt((f * (10**s - 10**-s) / 2) ** 2 + errors[flux] ** 2)
        result[flux] = 2 * np.log(sig) + ((values[flux] - f) / sig) ** 2
    return result


def evaluate(wrapper, parameter_dict):
    modeled = np.asarray(wrapper.model(parameter_dict), dtype=float)
    if modeled.shape != wrapper.obs.as_arrays.values.shape or not np.all(np.isfinite(modeled)):
        raise ValueError("Non-finite or wrong-shaped modeled observation vector")
    modeled = calibration_offsets(
        modeled.copy(), parameter_dict.get("offsets"), wrapper.obs.offsets
    )
    s = slop(parameter_dict.get("slop"), wrapper.obs)
    point_chi2 = pointwise_chi2(modeled, wrapper.obs, s)
    expected = chi_squared(modeled, wrapper.obs, s)
    if not np.isclose(np.sum(point_chi2), expected, rtol=1e-10, atol=1e-7):
        raise AssertionError("Pointwise chi-squared does not match production reduction")
    if not np.all(np.isfinite(point_chi2)):
        raise ValueError("Non-finite chi-squared")
    return modeled, point_chi2, -0.5 * expected


def write_csv(path, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New, nonexistent output directory")
    parser.add_argument("--walkers", type=int, default=100)
    args = parser.parse_args()
    if not 1 <= args.walkers <= 100:
        parser.error("--walkers must be between 1 and 100")
    args.output.mkdir(parents=True, exist_ok=False)

    ampy = Ampy(
        CONFIG / "obs.csv", CONFIG / "model.toml",
        bandpass_integration="verified", bandpass_nodes=16,
    )
    params = ampy.mcmc.params
    base = ampy.mcmc.models
    anchored = copy.copy(base)
    anchored.afg_model = EarlyAnchorModel
    with np.load(CONFIG / "initial_positions_long.npz") as seed:
        positions = seed["positions"][0].copy()
        names = list(map(str, seed["parameter_names"]))
    if names != [p.name for p in params.fitting]:
        raise AssertionError("Seed coordinates do not match model TOML")
    # Observation.from_csv sorts by time; all pointwise labels must use its order.
    observations = base.obs.as_arrays

    walker_indices = np.linspace(0, 99, args.walkers, dtype=int)
    walker_rows = []
    by_row = [[] for _ in range(base.obs.length)]
    spectral = np.asarray(observations.sflux_loc, dtype=bool)
    integrated = np.asarray(observations.iflux_loc, dtype=bool)
    flux = np.asarray(base.obs.flux_loc, dtype=bool)
    for i in walker_indices:
        p = params.samples_to_dict(positions[i])
        row = {"cold_walker": int(i)}
        try:
            f0, c0, ll0 = evaluate(base, p)
            f1, c1, ll1 = evaluate(anchored, p)
            relative = np.full(len(f0), np.nan)
            positive = flux & (f0 > 0)
            relative[positive] = f1[positive] / f0[positive] - 1
            row.update(
                baseline_log_likelihood=ll0,
                anchored_log_likelihood=ll1,
                delta_log_likelihood=ll1 - ll0,
                spectral_rows_over_1pct=int(np.count_nonzero(spectral & (np.abs(relative) > 0.01))),
                integrated_rows_over_1pct=int(np.count_nonzero(integrated & (np.abs(relative) > 0.01))),
                spectral_rows_over_10pct=int(np.count_nonzero(spectral & (np.abs(relative) > 0.1))),
                integrated_rows_over_10pct=int(np.count_nonzero(integrated & (np.abs(relative) > 0.1))),
                max_abs_flux_change=float(np.nanmax(np.abs(relative))),
                status="ok",
            )
            for j, (a, b, x, y) in enumerate(zip(f0, f1, relative, c1 - c0, strict=True)):
                by_row[j].append((float(a), float(b), float(x), float(-0.5 * y)))
        except (ValueError, FloatingPointError) as exc:
            row.update(status=f"failed: {type(exc).__name__}: {exc}")
        walker_rows.append(row)
        if len(walker_rows) % 10 == 0 or len(walker_rows) == args.walkers:
            print(f"evaluated {len(walker_rows)}/{args.walkers} cold walkers", flush=True)

    if not any(r["status"] == "ok" for r in walker_rows):
        raise RuntimeError("No valid saved walker evaluations")
    observation_rows = []
    for j in range(base.obs.length):
        samples = np.asarray(by_row[j], dtype=float)
        relative = samples[:, 2] if samples.size else np.array([])
        observation_rows.append({
            "model_row": j,
            "time_s": float(observations.times[j] * 86400),
            "frequency_hz": float(observations.frequencies[j]) if spectral[j] else "",
            "filter": str(observations.bands[j]),
            "value_type": str(observations.types[j].value),
            "observed_value": float(observations.values[j]),
            "observed_error": float(observations.errors[j]),
            "n_valid_walkers": len(samples),
            "median_baseline_model": float(np.median(samples[:, 0])) if len(samples) else "",
            "median_anchored_model": float(np.median(samples[:, 1])) if len(samples) else "",
            "median_abs_relative_flux_change": float(np.nanmedian(np.abs(relative))) if np.isfinite(relative).any() else "",
            "max_abs_relative_flux_change": float(np.nanmax(np.abs(relative))) if np.isfinite(relative).any() else "",
            "median_delta_log_likelihood": float(np.median(samples[:, 3])) if len(samples) else "",
        })
    write_csv(args.output / "walkers.csv", walker_rows)
    write_csv(args.output / "observations.csv", observation_rows)
    good = [r for r in walker_rows if r["status"] == "ok"]
    changes = np.asarray([r["delta_log_likelihood"] for r in good])
    summary = {
        "sample": "cold-temperature seed positions from completed GRB 090424 Trotter source fit",
        "not_a_posterior_shift": True,
        "counterfactual": "prepend an unused time at 1% of earliest time in every native spectral-flux request",
        "bandpass_mode": base.bandpass_mode,
        "bandpass_nodes": base.bandpass_nodes,
        "included_observations": base.obs.length,
        "spectral_flux_observations": int(spectral.sum()),
        "valid_walkers": len(good),
        "requested_walkers": args.walkers,
        "median_delta_log_likelihood": float(np.median(changes)),
        "delta_log_likelihood_range": [float(changes.min()), float(changes.max())],
        "walkers_abs_delta_log_likelihood_over_1": int(np.count_nonzero(np.abs(changes) > 1)),
        "walkers_abs_delta_log_likelihood_over_10": int(np.count_nonzero(np.abs(changes) > 10)),
        "max_flux_change": max(r["max_abs_flux_change"] for r in good),
        "pinned_inputs_sha256": {
            str(path.relative_to(ROOT)): sha256(path) for path in (
                CONFIG / "obs.csv", CONFIG / "model.toml",
                CONFIG / "initial_positions_long.npz",
                AUDIT / "jetfit/mcmc/mcmc.py",
                AUDIT / "jetfit/models/powerlawVegas.py",
                Path(native.__file__).resolve(),
            )
        },
        "native_extension": str(Path(native.__file__).resolve()),
        "limitations": [
            "The counterfactual anchor is not an accuracy reference or approved fix.",
            "The Lyra native extension source provenance remains unpinned.",
            "Saved positions are source-fit seeds, not posterior samples from this bandpass fit.",
            "Only the GRB 090424 Trotter configuration was audited.",
        ],
    }
    with (args.output / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
