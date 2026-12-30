# Adapted 2026-12-23 from the team's November 2026 archive: repository paths now
# resolve to THIS checkout (env JETFIT_REPO overrides). Inputs not in the repo
# (jetfit/results/<tag>/...) come from scripts/production/package_lyra_fits.py
# unpacked at the repository root. Not executed here: those inputs are absent.
"""Read-only request-group sensitivity of the selected 15 Ansh-spec GRB fits."""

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
VJF = ROOT
sys.path.insert(0, str(VJF))
sys.path.insert(0, str(VJF / "scripts"))

from build_powerlaw_radius_ranges import RUNS  # noqa: E402
from jetfit.ampy import Ampy  # noqa: E402
from jetfit.mcmc.mcmc import calibration_offsets, chi_squared, slop  # noqa: E402
from jetfit.models.powerlawJetVegasDylanSpectrum import (  # noqa: E402
    PowerlawJetVegasDylanSpectrumModel,
)
import VegasAfterglow.VegasAfterglowC as native  # noqa: E402


class EarlyAnchorModel(PowerlawJetVegasDylanSpectrumModel):
    """Counterfactual early time, removed from each spectral-flux output."""

    anchor_fraction = 0.01

    def spectral_flux(self, t, nu, **kwargs):
        times = np.atleast_1d(np.asarray(t, dtype=float))
        freqs = np.atleast_1d(np.asarray(nu, dtype=float))
        if times.size == 1 and freqs.size > 1:
            times = np.full(freqs.shape, times[0])
        elif freqs.size == 1 and times.size > 1:
            freqs = np.full(times.shape, freqs[0])
        if times.shape != freqs.shape or np.any(times <= 0):
            raise ValueError("Expected positive paired time/frequency arrays")
        flux = super().spectral_flux(
            np.r_[self.anchor_fraction * times.min(), times],
            np.r_[freqs[0], freqs],
            **kwargs,
        )
        return np.asarray(flux)[1:]


class EarlierAnchorModel(EarlyAnchorModel):
    anchor_fraction = 0.001


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def evaluate(wrapper, fit):
    modeled = np.asarray(wrapper.model(fit), dtype=float)
    if modeled.shape != wrapper.obs.as_arrays.values.shape or not np.all(np.isfinite(modeled)):
        raise ValueError("Non-finite or wrong-shaped model vector")
    modeled = calibration_offsets(modeled.copy(), fit.get("offsets"), wrapper.obs.offsets)
    s = slop(fit.get("slop"), wrapper.obs)
    ll = -0.5 * chi_squared(modeled, wrapper.obs, s)
    if not np.isfinite(ll):
        raise ValueError("Non-finite log likelihood")
    return modeled, float(ll)


def fit_samples(folder, params):
    with (folder / "best_fit.json").open(encoding="utf-8") as stream:
        best = json.load(stream)
    if best["mcmc"]["model"] != params.model:
        raise ValueError(f"Best-fit model mismatch: {folder}")
    yield "best_fit", {cat: best.get(cat) or {} for cat in params._valid_cats}
    with np.load(folder / "chain.npz") as saved:
        chain = saved["chain"]
        if chain.ndim != 3 or chain.shape[1] != 100 or chain.shape[2] != len(params.fitting):
            raise ValueError(f"Unexpected saved cold-chain shape: {folder}")
        terminal = chain[-1, [0, 50, 99], :].copy()
    for walker, vector in zip((0, 50, 99), terminal, strict=True):
        yield f"terminal_walker_{walker}", params.samples_to_dict(vector)


def write_csv(path, rows):
    with path.open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New, nonexistent output directory")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    rows = []
    sources = []
    for event, tag in RUNS.items():
        folder = VJF / "jetfit/results" / tag
        for name in ("model.toml", "obs.csv", "best_fit.json", "chain.npz"):
            if not (folder / name).is_file():
                raise FileNotFoundError(folder / name)
        ampy = Ampy(folder / "obs.csv", folder / "model.toml")
        base = ampy.mcmc.models
        if base.afg_model is not PowerlawJetVegasDylanSpectrumModel:
            raise ValueError(f"Unexpected model class in {folder}")
        anchored = copy.copy(base)
        anchored.afg_model = EarlyAnchorModel
        earlier = copy.copy(base)
        earlier.afg_model = EarlierAnchorModel
        flux_mask = np.asarray(base.obs.flux_loc, dtype=bool)
        spectral = np.asarray(base.obs.as_arrays.sflux_loc, dtype=bool)
        integrated = np.asarray(base.obs.as_arrays.iflux_loc, dtype=bool)
        event_rows = []
        for sample_name, fit in fit_samples(folder, ampy.mcmc.params):
            item = {
                "event": event,
                "fit_tag": tag,
                "sample": sample_name,
                "included_rows": base.obs.length,
                "spectral_rows": int(spectral.sum()),
                "integrated_rows": int(integrated.sum()),
                "anchor_0p1pct_minus_1pct_log_likelihood": "",
                "anchor_0p1pct_vs_1pct_max_abs_flux_fraction": "",
                "status": "ok",
            }
            try:
                original, ll_original = evaluate(base, fit)
                counterfactual, ll_counterfactual = evaluate(anchored, fit)
                relative = np.full(base.obs.length, np.nan)
                positive = flux_mask & (original > 0)
                relative[positive] = counterfactual[positive] / original[positive] - 1
                item.update(
                    log_likelihood_original=ll_original,
                    log_likelihood_anchor=ll_counterfactual,
                    delta_log_likelihood=ll_counterfactual - ll_original,
                    flux_rows_over_1pct=int(np.count_nonzero(np.abs(relative) > 0.01)),
                    flux_rows_over_10pct=int(np.count_nonzero(np.abs(relative) > 0.1)),
                    spectral_rows_over_1pct=int(np.count_nonzero(spectral & (np.abs(relative) > 0.01))),
                    integrated_rows_over_1pct=int(np.count_nonzero(integrated & (np.abs(relative) > 0.01))),
                    max_abs_relative_flux_change=float(np.nanmax(np.abs(relative))),
                )
                if sample_name == "best_fit":
                    finer, ll_finer = evaluate(earlier, fit)
                    both_positive = flux_mask & (counterfactual > 0)
                    item.update(
                        anchor_0p1pct_minus_1pct_log_likelihood=ll_finer - ll_counterfactual,
                        anchor_0p1pct_vs_1pct_max_abs_flux_fraction=float(
                            np.max(np.abs(finer[both_positive] / counterfactual[both_positive] - 1))
                        ),
                    )
            except (ValueError, FloatingPointError) as exc:
                item["status"] = f"failed: {type(exc).__name__}: {exc}"
            rows.append(item)
            event_rows.append(item)
        sources.append({
            "event": event,
            "fit_tag": tag,
            "model_toml_sha256": sha256(folder / "model.toml"),
            "obs_csv_sha256": sha256(folder / "obs.csv"),
            "best_fit_sha256": sha256(folder / "best_fit.json"),
            "chain_npz_sha256": sha256(folder / "chain.npz"),
        })
        successes = sum(row["status"] == "ok" for row in event_rows)
        print(f"{event}: {successes}/{len(event_rows)} saved evaluations", flush=True)

    write_csv(args.output / "fit_evaluations.csv", rows)
    write_csv(args.output / "source_hashes.csv", sources)
    good = [row for row in rows if row["status"] == "ok"]
    best = [row for row in good if row["sample"] == "best_fit"]
    summary = {
        "scope": "15 explicitly selected Ansh-spec power-law structured-jet fits",
        "evaluations": len(rows),
        "valid_evaluations": len(good),
        "valid_best_fits": len(best),
        "best_fits_abs_delta_log_likelihood_over_1": sum(abs(r["delta_log_likelihood"]) > 1 for r in best),
        "best_fits_abs_delta_log_likelihood_over_10": sum(abs(r["delta_log_likelihood"]) > 10 for r in best),
        "best_fits_anchor_nonconvergence_abs_delta_log_likelihood_over_1": sum(
            abs(r["anchor_0p1pct_minus_1pct_log_likelihood"]) > 1 for r in best
        ),
        "best_fit_delta_log_likelihood_by_event": {
            r["event"]: r["delta_log_likelihood"] for r in best
        },
        "native_extension": str(Path(native.__file__).resolve()),
        "native_sha256": sha256(native.__file__),
        "python_model_sha256": sha256(VJF / "jetfit/models/powerlawJetVegasDylanSpectrum.py"),
        "note": "An otherwise unused 1%-of-earliest-time anchor is added to every spectral-flux request; this is a sensitivity test, not a validated correction or refit.",
        "limitations": [
            "The Lyra native extension source provenance remains unpinned.",
            "Current Lyra code/native may differ from each original fitting host and epoch.",
            "Best-fit and three terminal cold walkers per event are a stratified probe, not a posterior-impact census.",
            "The selected fit versions and data selections are heterogeneous.",
        ],
    }
    with (args.output / "summary.json").open("x", encoding="utf-8") as stream:
        json.dump(summary, stream, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
