"""Separate prior, model and likelihood failures for a saved control seed."""

import argparse
import json
from pathlib import Path
import tomllib

import numpy as np
import VegasAfterglow
from jetfit.ampy import Ampy
from jetfit.mcmc.mcmc import log_likelihood_fn, log_prior_fn
from jetfit.mcmc.parameters import Parameters


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    args = parser.parse_args()
    if VegasAfterglow.__version__ != "2.0.8":
        raise ValueError("Diagnostic requires VEGAS 2.0.8")
    pins = json.loads((args.bundle / "pins.json").read_text())
    params = Parameters.from_toml(tomllib.loads((args.bundle / "model.toml").read_text()))
    ampy = Ampy(args.bundle / "obs.csv", params,
                model_kw={"request_anchor_seconds": pins["anchor_seconds"]},
                bandpass_integration="none")
    points = np.load(args.bundle / "initial_positions.npy", allow_pickle=False)
    for temp in range(5):
        theta = points[temp, 0]
        physical = params.samples_to_dict(theta)
        raw = np.asarray(ampy.mcmc.models.model(physical))
        print(json.dumps({
            "temperature": temp, "log_prior": float(log_prior_fn(theta, params)),
            "log_likelihood": float(log_likelihood_fn(theta, params, ampy.mcmc.models)),
            "raw_flux_shape": raw.shape, "raw_flux_finite": int(np.isfinite(raw).sum()),
            "raw_flux_total": int(raw.size),
            "raw_flux_min": float(np.nanmin(raw)), "raw_flux_max": float(np.nanmax(raw)),
        }))


if __name__ == "__main__":
    main()
