#!/usr/bin/env python3
"""Build all 30 Sycamore SLURM case bundles (10 bursts x 3 model variants) for VegasAfterglow 2.0.8."""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from jetfit.mcmc.mcmc import log_prior_fn
from jetfit.mcmc.parameters import Parameters, add_source_extinction_toml_comments
from jetfit.mcmc.trotter_extinction import TrotterDustPrior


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
VARIANTS = ("powerlaw", "wall", "wall_trotter_dust")
SECTIONS = ("model", "extinction", "absorption", "offsets", "host", "slop")
WALL_MEDIUM_PARAMS = {"R_bubble", "q", "n_bubble", "omega"}
ANCHOR_SECONDS = 0.01

MCMC_SETTINGS_TEXT = """# Sycamore 25-core parallel-tempered MCMC settings (VegasAfterglow 2.0.8)

[sampler]
name = 'parallel_tempered'
num_walkers = 100
burn_length = 1000
run_length = 5000
ntemps = 5
workers = 25
checkpoint_interval = 100
"""


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _toml_scalar(value) -> str:
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return repr(float(value))
    if isinstance(value, str):
        return json.dumps(value)
    raise TypeError(f"Unsupported TOML scalar type: {type(value)!r}")


def dump_model_toml(config: dict) -> str:
    """Serialize a model configuration dictionary to deterministic LF TOML."""
    lines = [f"name = {_toml_scalar(config['name'])}"]
    for key in ("source_extinction_model", "igm_absorption_model", "host_hi_absorption_model"):
        if key in config and config[key] is not None:
            lines.append(f"{key} = {_toml_scalar(config[key])}")

    for section in SECTIONS:
        entries = config.get(section)
        if not entries:
            continue
        for entry in entries:
            lines.append("")
            lines.append(f"[[{section}]]")
            for k, v in entry.items():
                if k == "prior":
                    continue
                lines.append(f"{k} = {_toml_scalar(v)}")
            prior = entry.get("prior")
            if isinstance(prior, dict):
                lines.append("")
                lines.append(f"[{section}.prior]")
                for pk, pv in prior.items():
                    lines.append(f"{pk} = {_toml_scalar(pv)}")

    text = "\n".join(lines) + "\n"
    return add_source_extinction_toml_comments(text)


def fix_s_at_value(cfg: dict, value: float = 4.0) -> dict:
    """Fix the structured-jet bookkeeping parameter s at a constant linear value."""
    for entry in cfg.get("model", []):
        if entry.get("name") == "s":
            entry.pop("prior", None)
            entry["scale"] = "linear"
            entry["value"] = float(value)
    return cfg


def uniform_entry(name: str, scale: str, lower: float, upper: float, initial_guess: float, initial_sigma: float) -> dict:
    return {
        "name": name,
        "scale": scale,
        "prior": {
            "type": "uniform",
            "lower": float(lower),
            "upper": float(upper),
            "initial_guess": float(initial_guess),
            "initial_sigma": float(initial_sigma),
        },
    }


def make_powerlaw_config(wall_cfg: dict) -> dict:
    """Convert a wall model TOML dict into the PowerlawJetVegasDylanSpectrumModel equivalent."""
    cfg = copy.deepcopy(wall_cfg)
    cfg["name"] = "PowerlawJetVegasDylanSpectrumModel"
    cfg["source_extinction_model"] = "ccm89"

    n_bubble_entry = next(
        (e for e in cfg["model"] if e.get("name") == "n_bubble"), None
    )
    n017_guess = float(n_bubble_entry.get("prior", {}).get("initial_guess", 0.0)) if n_bubble_entry else 0.0
    n017_entry = uniform_entry("n017", "log", -6.0, 10.0, n017_guess, 1.5)
    k_entry = uniform_entry("k", "linear", -10.0, 3.0, 0.0, 1.5)

    new_model = []
    for entry in cfg["model"]:
        ename = entry.get("name")
        if ename in WALL_MEDIUM_PARAMS:
            continue
        new_model.append(entry)
        if ename == "Gamma_0_core_avg":
            new_model.append(n017_entry)
        elif ename == "p":
            new_model.append(k_entry)

    # Fallback in case Gamma_0_core_avg or p was ordered differently
    present = {e.get("name") for e in new_model}
    if "n017" not in present:
        new_model.append(n017_entry)
    if "k" not in present:
        new_model.append(k_entry)

    cfg["model"] = new_model
    return fix_s_at_value(cfg, 4.0)


def make_wall_config(wall_cfg: dict) -> dict:
    """Ensure explicit ccm89 source extinction marker while keeping wall parameters intact."""
    cfg = copy.deepcopy(wall_cfg)
    cfg["source_extinction_model"] = "ccm89"
    return fix_s_at_value(cfg, 4.0)


def make_wall_trotter_config(wall_cfg: dict) -> dict:
    """Convert a wall CCM89 config to use Trotter (2011) source-frame dust extinction."""
    cfg = copy.deepcopy(wall_cfg)
    fix_s_at_value(cfg, 4.0)
    cfg["source_extinction_model"] = "trotter2011"
    cfg["igm_absorption_model"] = "none"
    cfg["host_hi_absorption_model"] = "none"

    old_ext = cfg.get("extinction", [])
    ebv_entry = next((e for e in old_ext if e.get("name") == "ebv_source_frame"), None)
    ebv_guess = float(ebv_entry.get("prior", {}).get("initial_guess", 0.05)) if ebv_entry else 0.05
    av_guess = float(np.clip(3.1 * ebv_guess, 0.01, 9.5))
    av_sigma = float(max(0.05, 0.2 * av_guess))

    kept_ext = [e for e in old_ext if e.get("name") != "ebv_source_frame"]
    dust_head = [
        uniform_entry("av_source_frame", "linear", 0.0, 10.0, av_guess, av_sigma),
        uniform_entry("c2", "linear", -1.0, 3.5, 1.0, 0.2),
        uniform_entry("c4", "linear", 0.0, 2.0, 0.5, 0.25),
    ]
    prior = TrotterDustPrior()
    dust_deltas = [
        uniform_entry(
            name,
            "linear",
            -5.0 * float(sigma_minus),
            5.0 * float(sigma_plus),
            0.0,
            min(float(sigma_plus), float(sigma_minus)),
        )
        for name, (sigma_plus, sigma_minus) in prior.delta_sigmas.items()
    ]
    cfg["extinction"] = dust_head + kept_ext + dust_deltas
    return cfg


def seed_powerlaw_positions(
    source_positions: np.ndarray,
    source_params: Parameters,
    target_params: Parameters,
    rng: np.random.Generator,
) -> np.ndarray:
    """Create initial PT walker cloud for powerlaw variant by transferring shared dims."""
    ntemps, nwalkers, _ = source_positions.shape
    src_map = {(p.category, p.name): idx for idx, p in enumerate(source_params.fitting)}
    tgt_list = list(target_params.fitting)
    positions = np.empty((ntemps, nwalkers, len(tgt_list)), dtype=float)

    n_bub_idx = src_map.get(("model", "n_bubble"))
    for t in range(ntemps):
        for w in range(nwalkers):
            row = source_positions[t, w]
            for j, p in enumerate(tgt_list):
                key = (p.category, p.name)
                if key in src_map:
                    positions[t, w, j] = float(row[src_map[key]])
                elif key == ("model", "n017"):
                    base = float(row[n_bub_idx]) if n_bub_idx is not None else 0.0
                    positions[t, w, j] = float(np.clip(base + rng.normal(0.0, 0.5), -5.9, 9.9))
                elif key == ("model", "k"):
                    positions[t, w, j] = float(rng.uniform(-1.5, 2.0))
                else:
                    raise KeyError(f"Unexpected unmapped powerlaw parameter: {key}")

            if not np.isfinite(log_prior_fn(positions[t, w], target_params)):
                raise ValueError(f"Non-finite log_prior_fn in powerlaw seed at t={t}, w={w}")
    return positions


def draw_valid_trotter_dust(
    rng: np.random.Generator,
    prior: TrotterDustPrior,
    old_ebv: float,
    bounds_by_name: dict[str, tuple[float, float]],
) -> dict[str, float]:
    """Draw a Trotter dust parameter vector inside both physical priors and TOML bounds."""
    for _ in range(20_000):
        values = {
            "av_source_frame": float(np.clip(3.1 * old_ebv + rng.normal(0.0, 0.02), 1.0e-4, 9.9)),
            "c2": float(np.clip(rng.normal(1.0, 0.20), -0.99, 3.49)),
            "c4": float(rng.uniform(0.01, 1.99)),
        }
        for name, (sigma_plus, sigma_minus) in prior.delta_sigmas.items():
            positive = rng.random() < sigma_plus / (sigma_plus + sigma_minus)
            sigma = sigma_plus if positive else sigma_minus
            sign = 1.0 if positive else -1.0
            lo, hi = bounds_by_name[name]
            values[name] = float(np.clip(sign * abs(rng.normal(0.0, sigma)), lo + 1.0e-6, hi - 1.0e-6))

        if all(bounds_by_name[k][0] <= v <= bounds_by_name[k][1] for k, v in values.items()) and np.isfinite(
            prior.log_prior(values)
        ):
            return values
    raise RuntimeError("Failed to draw physically valid Trotter dust initial positions")


def seed_trotter_positions(
    source_positions: np.ndarray,
    source_params: Parameters,
    target_params: Parameters,
    target_cfg: dict,
    rng: np.random.Generator,
) -> np.ndarray:
    """Create initial PT walker cloud for wall_trotter_dust variant."""
    ntemps, nwalkers, _ = source_positions.shape
    src_map = {(p.category, p.name): idx for idx, p in enumerate(source_params.fitting)}
    tgt_list = list(target_params.fitting)
    positions = np.empty((ntemps, nwalkers, len(tgt_list)), dtype=float)

    ebv_idx = src_map[("extinction", "ebv_source_frame")]
    prior = TrotterDustPrior()
    dust_names = {"av_source_frame", "c2", "c4", *prior.delta_sigmas}
    bounds_by_name = {
        entry["name"]: (float(entry["prior"]["lower"]), float(entry["prior"]["upper"]))
        for entry in target_cfg.get("extinction", [])
        if isinstance(entry.get("prior"), dict) and entry["name"] in dust_names
    }

    for t in range(ntemps):
        for w in range(nwalkers):
            row = source_positions[t, w]
            dust = draw_valid_trotter_dust(rng, prior, float(row[ebv_idx]), bounds_by_name)
            for j, p in enumerate(tgt_list):
                key = (p.category, p.name)
                if p.category == "extinction" and p.name in dust_names:
                    positions[t, w, j] = dust[p.name]
                else:
                    positions[t, w, j] = float(row[src_map[key]])

            if not np.isfinite(log_prior_fn(positions[t, w], target_params)):
                raise ValueError(f"Non-finite log_prior_fn in wall_trotter_dust seed at t={t}, w={w}")
    return positions


def seed_matching_positions(
    source_positions: np.ndarray,
    source_params: Parameters,
    target_params: Parameters,
) -> np.ndarray:
    """Transfer shared parameters by (category, name) when target fixes parameters such as s."""
    ntemps, nwalkers, _ = source_positions.shape
    src_map = {(p.category, p.name): idx for idx, p in enumerate(source_params.fitting)}
    tgt_list = list(target_params.fitting)
    positions = np.empty((ntemps, nwalkers, len(tgt_list)), dtype=float)
    for t in range(ntemps):
        for w in range(nwalkers):
            row = source_positions[t, w]
            for j, p in enumerate(tgt_list):
                key = (p.category, p.name)
                if key not in src_map:
                    raise KeyError(f"Unmapped parameter: {key}")
                positions[t, w, j] = float(row[src_map[key]])
            if not np.isfinite(log_prior_fn(positions[t, w], target_params)):
                raise ValueError(f"Non-finite log_prior_fn in matched seed at t={t}, w={w}")
    return positions


def write_text_lf(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(text.replace("\r\n", "\n"))


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--variants",
        nargs="+",
        choices=VARIANTS,
        default=list(VARIANTS),
        help="Subset of variants to rebuild (existing metadata is preserved for untouched variants).",
    )
    args = parser.parse_args()
    rebuild_variants = set(args.variants)

    src_campaign = _REPO_ROOT / "campaigns" / "spheroid_wall_vegas208"
    bundles_root = src_campaign / "bundles"
    ctrl_080413b = src_campaign / "control" / "080413B"

    out_campaign = Path(__file__).resolve().parent
    cases_root = out_campaign / "cases"
    cases_root.mkdir(parents=True, exist_ok=True)

    tasks_rows = []
    manifest_cases = []
    array_id = 0

    for ev_idx, event in enumerate(EVENTS):
        wall_bundle = bundles_root / event
        wall_raw = tomllib.loads((wall_bundle / "model.toml").read_text(encoding="utf-8"))
        wall_params_src = Parameters.from_toml(wall_raw)
        wall_seed = np.load(wall_bundle / "initial_positions.npy", allow_pickle=False)

        for var_idx, variant in enumerate(VARIANTS):
            case_dir = cases_root / event / variant
            if variant not in rebuild_variants:
                existing_meta_path = case_dir / "case.json"
                if not existing_meta_path.exists():
                    raise FileNotFoundError(
                        f"Cannot skip variant '{variant}' for {event}: missing {existing_meta_path}"
                    )
                case_meta = json.loads(existing_meta_path.read_text(encoding="utf-8"))
                tasks_rows.append(
                    f"{array_id}\t{event}\t{variant}\tcampaigns/sycamore_3model_vegas208/cases/{event}/{variant}"
                    f"\t{case_meta['model_name']}\t{case_meta['source_extinction_model']}\t{case_meta['dimension']}"
                )
                manifest_cases.append(case_meta)
                array_id += 1
                continue

            case_dir.mkdir(parents=True, exist_ok=True)
            rng = np.random.default_rng(20261203 + 100 * ev_idx + var_idx)

            if variant == "powerlaw":
                if event == "080413B":
                    obs_src = ctrl_080413b / "obs.csv"
                    ctrl_cfg = tomllib.loads((ctrl_080413b / "model.toml").read_text(encoding="utf-8"))
                    ctrl_params = Parameters.from_toml(ctrl_cfg)
                    ctrl_cfg["source_extinction_model"] = "ccm89"
                    fix_s_at_value(ctrl_cfg, 4.0)
                    target_cfg = ctrl_cfg
                    target_params = Parameters.from_toml(target_cfg)
                    ctrl_seed = np.load(ctrl_080413b / "initial_positions.npy", allow_pickle=False)
                    target_seed = seed_matching_positions(ctrl_seed, ctrl_params, target_params)
                    seed_source = "control/080413B/initial_positions.npy"
                else:
                    obs_src = wall_bundle / "obs.csv"
                    target_cfg = make_powerlaw_config(wall_raw)
                    target_params = Parameters.from_toml(target_cfg)
                    target_seed = seed_powerlaw_positions(wall_seed, wall_params_src, target_params, rng)
                    seed_source = f"derived from bundles/{event}/initial_positions.npy"
            elif variant == "wall":
                obs_src = wall_bundle / "obs.csv"
                target_cfg = make_wall_config(wall_raw)
                target_params = Parameters.from_toml(target_cfg)
                target_seed = seed_matching_positions(wall_seed, wall_params_src, target_params)
                seed_source = f"bundles/{event}/initial_positions.npy"
            elif variant == "wall_trotter_dust":
                obs_src = wall_bundle / "obs.csv"
                target_cfg = make_wall_trotter_config(wall_raw)
                target_params = Parameters.from_toml(target_cfg)
                target_seed = seed_trotter_positions(wall_seed, wall_params_src, target_params, target_cfg, rng)
                seed_source = f"derived from bundles/{event}/initial_positions.npy + TrotterDustPrior"
            else:
                raise ValueError(f"Unknown variant {variant}")

            # Verify shape & finiteness of initial positions
            if target_seed.shape != (5, 100, len(target_params.fitting)) or not np.isfinite(target_seed).all():
                raise ValueError(f"Invalid seed shape/finiteness for {event}/{variant}: {target_seed.shape}")

            # Write case artifacts with deterministic LF line endings
            obs_text = obs_src.read_text(encoding="utf-8")
            write_text_lf(case_dir / "obs.csv", obs_text)
            write_text_lf(case_dir / "model.toml", dump_model_toml(target_cfg))
            write_text_lf(case_dir / "mcmc_settings.toml", MCMC_SETTINGS_TEXT)
            np.save(case_dir / "initial_positions.npy", target_seed, allow_pickle=False)

            fitting_list = [{"category": p.category, "name": p.name, "scale": str(p.scale.value)} for p in target_params.fitting]
            case_meta = {
                "array_id": array_id,
                "event": event,
                "variant": variant,
                "model_name": target_cfg["name"],
                "source_extinction_model": target_params.source_extinction_model,
                "igm_absorption_model": target_params.igm_absorption_model,
                "host_hi_absorption_model": target_params.host_hi_absorption_model,
                "anchor_seconds": ANCHOR_SECONDS,
                "bandpass_integration": "none",
                "dimension": len(fitting_list),
                "seed_source": seed_source,
                "fitting_parameters": fitting_list,
                "sha256": {
                    "obs.csv": sha256(case_dir / "obs.csv"),
                    "model.toml": sha256(case_dir / "model.toml"),
                    "mcmc_settings.toml": sha256(case_dir / "mcmc_settings.toml"),
                    "initial_positions.npy": sha256(case_dir / "initial_positions.npy"),
                },
            }
            write_text_lf(case_dir / "case.json", json.dumps(case_meta, indent=2) + "\n")

            rel_case = f"campaigns/sycamore_3model_vegas208/cases/{event}/{variant}"
            tasks_rows.append(
                f"{array_id}\t{event}\t{variant}\t{rel_case}\t{target_cfg['name']}\t{target_params.source_extinction_model}\t{len(fitting_list)}"
            )
            manifest_cases.append(case_meta)
            array_id += 1

    header = "array_id\tevent\tvariant\tcase_dir\tmodel_name\tsource_extinction_model\tdim"
    write_text_lf(out_campaign / "tasks.tsv", header + "\n" + "\n".join(tasks_rows) + "\n")

    manifest = {
        "campaign": "sycamore_3model_vegas208",
        "vegas_version": "2.0.8",
        "workers_per_job": 25,
        "total_jobs": len(manifest_cases),
        "events": list(EVENTS),
        "variants": list(VARIANTS),
        "cases": manifest_cases,
    }
    write_text_lf(out_campaign / "manifest.json", json.dumps(manifest, indent=2) + "\n")
    print(f"BUILT {len(manifest_cases)} Sycamore case bundles in {out_campaign}")


if __name__ == "__main__":
    main()
