#!/usr/bin/env python3
"""Build 2 Sycamore convergence-test bundles for GRB 050525A (q=1, s=4 fixed: 10 temps and 10k prod)."""

from __future__ import annotations

import json
from pathlib import Path
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_sycamore_campaign import (
    ANCHOR_SECONDS,
    dump_model_toml,
    make_wall_config,
    seed_matching_positions,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.mcmc import log_prior_fn
from jetfit.mcmc.parameters import Parameters


EVENT = "050525A"
SPECS = (
    {
        "array_id": 0,
        "variant": "wall_t10",
        "ntemps": 10,
        "burn_length": 1000,
        "run_length": 5000,
        "num_walkers": 100,
        "workers": 100,
        "checkpoint_interval": 50,
    },
    {
        "array_id": 1,
        "variant": "wall_prod10k",
        "ntemps": 5,
        "burn_length": 1000,
        "run_length": 10000,
        "num_walkers": 100,
        "workers": 100,
        "checkpoint_interval": 50,
    },
)


def make_mcmc_settings_text(spec: dict) -> str:
    return (
        f"# Sycamore 100-core convergence test settings for {EVENT}/{spec['variant']} (VegasAfterglow 2.0.8)\n\n"
        "[sampler]\n"
        "name = 'parallel_tempered'\n"
        f"num_walkers = {spec['num_walkers']}\n"
        f"burn_length = {spec['burn_length']}\n"
        f"run_length = {spec['run_length']}\n"
        f"ntemps = {spec['ntemps']}\n"
        f"workers = {spec['workers']}\n"
        f"checkpoint_interval = {spec['checkpoint_interval']}\n"
    )


def expand_seed_temperatures(
    base_5: np.ndarray,
    ntemps_target: int,
    params: Parameters,
    rng: np.random.Generator,
) -> np.ndarray:
    """Expand a 5-temperature (5, W, D) walker cloud to ntemps_target with prior-safe jitter."""
    ntemps_src, nwalkers, ndim = base_5.shape
    if ntemps_target == ntemps_src:
        out = base_5.copy()
    elif ntemps_target == 10 and ntemps_src == 5:
        out = np.empty((ntemps_target, nwalkers, ndim), dtype=float)
        stds_by_temp = [np.maximum(np.std(base_5[t], axis=0), 1.0e-4) for t in range(ntemps_src)]
        for t in range(ntemps_target):
            if t % 2 == 0:
                out[t] = base_5[t // 2]
            else:
                src_idx = 4 if t == 9 else (t // 2)
                frac = 0.08 if t == 9 else 0.02
                sigma = frac * stds_by_temp[src_idx]
                for w in range(nwalkers):
                    base_w = base_5[src_idx, w]
                    chosen = base_w
                    scale = 1.0
                    for _ in range(25):
                        cand = base_w + rng.normal(0.0, sigma * scale)
                        if np.isfinite(log_prior_fn(cand, params)):
                            chosen = cand
                            break
                        scale *= 0.5
                    out[t, w] = chosen
    else:
        raise ValueError(f"Unsupported temperature expansion {ntemps_src} -> {ntemps_target}")

    for t in range(ntemps_target):
        for w in range(nwalkers):
            if not np.isfinite(log_prior_fn(out[t, w], params)):
                raise ValueError(f"Non-finite log_prior_fn at temp={t}, walker={w}")
    return out


def main() -> None:
    src_bundle = _REPO_ROOT / "campaigns" / "spheroid_wall_vegas208" / "bundles" / EVENT
    obs_text = (src_bundle / "obs.csv").read_text(encoding="utf-8")
    wall_raw = tomllib.loads((src_bundle / "model.toml").read_text(encoding="utf-8"))
    wall_params_src = Parameters.from_toml(wall_raw)
    wall_seed = np.load(src_bundle / "initial_positions.npy", allow_pickle=False)

    target_cfg = make_wall_config(wall_raw)
    q_entry = next(e for e in target_cfg["model"] if e.get("name") == "q")
    s_entry = next(e for e in target_cfg["model"] if e.get("name") == "s")
    assert "prior" not in q_entry and str(q_entry.get("scale")) == "log" and float(q_entry.get("value")) == 0.0
    assert "prior" not in s_entry and str(s_entry.get("scale")) == "linear" and float(s_entry.get("value")) == 4.0

    target_params = Parameters.from_toml(target_cfg)
    base_5 = seed_matching_positions(wall_seed, wall_params_src, target_params)
    assert len(target_params.fitting) == 23, f"Expected 23 fitting dims, got {len(target_params.fitting)}"

    out_campaign = Path(__file__).resolve().parent
    cases_root = out_campaign / "cases"
    cases_root.mkdir(parents=True, exist_ok=True)

    tasks_rows = []
    manifest_cases = []

    for spec in SPECS:
        variant = spec["variant"]
        array_id = int(spec["array_id"])
        rng = np.random.default_rng(20261216 + array_id)
        seed_cloud = expand_seed_temperatures(base_5, spec["ntemps"], target_params, rng)

        expected_shape = (spec["ntemps"], spec["num_walkers"], len(target_params.fitting))
        if seed_cloud.shape != expected_shape or not np.isfinite(seed_cloud).all():
            raise ValueError(f"Invalid seed shape/finiteness for {variant}: {seed_cloud.shape} vs {expected_shape}")

        case_dir = cases_root / EVENT / variant
        case_dir.mkdir(parents=True, exist_ok=True)

        write_text_lf(case_dir / "obs.csv", obs_text)
        write_text_lf(case_dir / "model.toml", dump_model_toml(target_cfg))
        write_text_lf(case_dir / "mcmc_settings.toml", make_mcmc_settings_text(spec))
        np.save(case_dir / "initial_positions.npy", seed_cloud, allow_pickle=False)

        fitting_list = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in target_params.fitting
        ]
        case_meta = {
            "array_id": array_id,
            "event": EVENT,
            "variant": variant,
            "model_name": target_cfg["name"],
            "source_extinction_model": target_params.source_extinction_model,
            "igm_absorption_model": target_params.igm_absorption_model,
            "host_hi_absorption_model": target_params.host_hi_absorption_model,
            "anchor_seconds": ANCHOR_SECONDS,
            "bandpass_integration": "none",
            "dimension": len(fitting_list),
            "fixed_constraints": {"q_log10": 0.0, "q_linear": 1.0, "s_linear": 4.0},
            "sampler_settings": {
                "ntemps": spec["ntemps"],
                "num_walkers": spec["num_walkers"],
                "burn_length": spec["burn_length"],
                "run_length": spec["run_length"],
                "workers": spec["workers"],
                "checkpoint_interval": spec["checkpoint_interval"],
            },
            "seed_source": f"campaigns/spheroid_wall_vegas208/bundles/{EVENT}/initial_positions.npy",
            "fitting_parameters": fitting_list,
            "sha256": {
                "obs.csv": sha256(case_dir / "obs.csv"),
                "model.toml": sha256(case_dir / "model.toml"),
                "mcmc_settings.toml": sha256(case_dir / "mcmc_settings.toml"),
                "initial_positions.npy": sha256(case_dir / "initial_positions.npy"),
            },
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_meta, indent=2) + "\n")

        rel_case = f"campaigns/sycamore_050525A_conv_vegas208/cases/{EVENT}/{variant}"
        tasks_rows.append(
            f"{array_id}\t{EVENT}\t{variant}\t{rel_case}\t{target_cfg['name']}\t{target_params.source_extinction_model}\t{len(fitting_list)}"
        )
        manifest_cases.append(case_meta)

    header = "array_id\tevent\tvariant\tcase_dir\tmodel_name\tsource_extinction_model\tdim"
    write_text_lf(out_campaign / "tasks.tsv", header + "\n" + "\n".join(tasks_rows) + "\n")

    manifest = {
        "campaign": "sycamore_050525A_conv_vegas208",
        "vegas_version": "2.0.8",
        "event": EVENT,
        "partition": "lowpri",
        "workers_per_job": 100,
        "total_jobs": len(manifest_cases),
        "cases": manifest_cases,
    }
    write_text_lf(out_campaign / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    print(f"BUILT {len(manifest_cases)} 050525A convergence bundles in {out_campaign}")


if __name__ == "__main__":
    main()
