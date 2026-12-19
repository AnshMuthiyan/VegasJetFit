#!/usr/bin/env python3
"""Build the 8-burst Meeting-Book-matched Sycamore powerlaw campaign (`powerlaw_mb`).

Each case copies Jonathan's authoritative September 8 Meeting Book `model.toml`
and `obs.csv` verbatim—preserving every prior bound, Gaussian offset, host
component, slop parameter, and VegasAfterglow numerical grid—while fixing `s = 4.0`
(linear) and seeding all 5 temperatures x 100 walkers from the correlated terminal
state (`last_pos`) of Jonathan's authoritative `pt_resume_state.npz`.
"""

from __future__ import annotations

import argparse
import copy
import json
import os
from pathlib import Path
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_sycamore_campaign import (
    dump_model_toml,
    fix_s_at_value,
    seed_matching_positions,
    sha256,
    write_text_lf,
)
from jetfit.mcmc.parameters import Parameters
from jetfit.mcmc.priors import UniformPrior

DEFAULT_SOURCES_DIR = Path(
    r"C:\Users\anshm\.gemini\antigravity\brain\68bfb854-e63a-449b-a4eb-01eb97adb274\scratch\meeting_book_sources"
)
CAMPAIGN_DIR = Path(__file__).resolve().parent
CASES_DIR = CAMPAIGN_DIR / "cases"
VARIANT = "powerlaw_mb"
RESULTS_ROOT = "results/sycamore_powerlaw_mb_vegas208"

# First 3 are the upper-bound / Meeting-Book-realign reruns; next 5 are the untouched MB bursts.
EVENTS = [
    "080319B",
    "130612A",
    "080413B",
    "090424",
    "160131A",
    "171010A",
    "210905A",
    "220101A",
]

SYCAMORE_SAMPLER = {
    "name": "parallel_tempered",
    "num_walkers": 100,
    "burn_length": 1000,
    "run_length": 5000,
    "ntemps": 5,
    "workers": 25,
    "checkpoint_interval": 100,
}


def _dump_mcmc_settings_toml(sampler_cfg: dict) -> str:
    lines = ["[sampler]"]
    for key in (
        "name",
        "num_walkers",
        "burn_length",
        "run_length",
        "ntemps",
        "workers",
        "checkpoint_interval",
    ):
        val = sampler_cfg[key]
        lines.append(f'{key} = "{val}"' if isinstance(val, str) else f"{key} = {val}")
    return "\n".join(lines) + "\n"


def _normalize_prior_for_compare(entry: dict) -> dict:
    """Return comparable representation of an entry ignoring only initial_guess/sigma."""
    out = {"name": entry.get("name"), "scale": entry.get("scale")}
    if "value" in entry:
        out["value"] = entry["value"]
    if "prior" in entry:
        pr = dict(entry["prior"])
        pr.pop("initial_guess", None)
        pr.pop("initial_sigma", None)
        out["prior"] = pr
    return out


def _assert_verbatim_bounds_except_s(src_cfg: dict, tgt_cfg: dict, event: str) -> None:
    """Assert that every non-`s` parameter/prior/value in tgt_cfg matches Jonathan's src_cfg."""
    if tgt_cfg.get("name") != src_cfg.get("name"):
        raise AssertionError(f"{event}: model name changed: {tgt_cfg.get('name')} != {src_cfg.get('name')}")

    for section in ("model", "extinction", "offsets", "host", "slop"):
        src_entries = src_cfg.get(section, [])
        tgt_entries = tgt_cfg.get(section, [])
        if len(src_entries) != len(tgt_entries):
            raise AssertionError(f"{event}/{section}: entry count changed ({len(tgt_entries)} != {len(src_entries)})")
        for s_item, t_item in zip(src_entries, tgt_entries):
            if s_item.get("name") != t_item.get("name"):
                raise AssertionError(f"{event}/{section}: parameter order/name mismatch {t_item} vs {s_item}")
            if s_item.get("name") == "s" and section == "model":
                if t_item.get("scale") != "linear" or float(t_item.get("value")) != 4.0 or "prior" in t_item:
                    raise AssertionError(f"{event}: s was not fixed at linear 4.0: {t_item}")
                continue
            if _normalize_prior_for_compare(s_item) != _normalize_prior_for_compare(t_item):
                raise AssertionError(
                    f"{event}/{section}/{s_item.get('name')}: bound or setting drifted from Jonathan's config:\n"
                    f"  expected={_normalize_prior_for_compare(s_item)}\n"
                    f"  actual={_normalize_prior_for_compare(t_item)}"
                )


def _extract_correlated_seed(
    npz_path: Path,
    src_params: Parameters,
    tgt_params: Parameters,
    expected_ntemps: int,
    expected_walkers: int,
) -> tuple[np.ndarray, str]:
    """Load correlated terminal positions from Jonathan's pt_resume_state.npz (or initial_positions.npz)."""
    with np.load(npz_path, allow_pickle=False) as archive:
        if "last_pos" in archive:
            raw_pos = np.asarray(archive["last_pos"], dtype=float)
            key_used = "last_pos"
        elif "pos" in archive:
            raw_pos = np.asarray(archive["pos"], dtype=float)
            key_used = "pos"
        elif "chain" in archive:
            chain = np.asarray(archive["chain"], dtype=float)
            # In ptemcee chain may be (niter, nwalkers, ndim) at beta=1 only; prefer last_pos when present.
            if chain.ndim == 4 and chain.shape[0] == expected_ntemps:
                raw_pos = chain[:, -1, :, :]
            elif chain.ndim == 3:
                raw_pos = np.broadcast_to(chain[-1], (expected_ntemps, chain.shape[1], chain.shape[2])).copy()
            else:
                raise ValueError(f"Unsupported chain shape {chain.shape} in {npz_path}")
            key_used = "chain[-1]"
        else:
            raise KeyError(f"No last_pos, pos, or chain in {npz_path}: keys={list(archive.keys())}")

    if raw_pos.shape != (expected_ntemps, expected_walkers, len(src_params.fitting)):
        raise ValueError(
            f"Unexpected source seed shape {raw_pos.shape} in {npz_path}, "
            f"expected ({expected_ntemps}, {expected_walkers}, {len(src_params.fitting)})"
        )

    seeded = seed_matching_positions(raw_pos, src_params, tgt_params)
    expected_target_shape = (expected_ntemps, expected_walkers, len(tgt_params.fitting))
    if seeded.shape != expected_target_shape:
        raise ValueError(f"Seeded shape mismatch {seeded.shape} != {expected_target_shape}")
    if not np.isfinite(seeded).all():
        raise ValueError(f"Non-finite values in seeded positions for {npz_path}")

    for idx, param in enumerate(tgt_params.fitting):
        prior = param.prior
        if isinstance(prior, UniformPrior):
            vals = seeded[..., idx]
            lo, hi = float(prior.lower), float(prior.upper)
            if np.any((vals < lo) | (vals > hi)):
                raise ValueError(
                    f"Seed out of UniformPrior bounds for {param.name}: "
                    f"[{vals.min()}, {vals.max()}] not in [{lo}, {hi}]"
                )
    return seeded, key_used


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--sources-dir",
        type=Path,
        default=DEFAULT_SOURCES_DIR,
        help="Directory holding downloaded Meeting Book event folders and authoritative_drive_files.json.",
    )
    args = parser.parse_args()
    sources_dir = args.sources_dir.resolve()
    drive_meta = json.loads((sources_dir / "authoritative_drive_files.json").read_text(encoding="utf-8"))

    CASES_DIR.mkdir(parents=True, exist_ok=True)
    task_lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\n"]
    manifest_entries = []

    for array_id, event in enumerate(EVENTS):
        ev_src = sources_dir / event
        src_toml_path = ev_src / "model.toml"
        src_obs_path = ev_src / "obs.csv"
        src_seed_path = ev_src / "pt_resume_state.npz"
        if not src_seed_path.exists():
            src_seed_path = ev_src / "initial_positions.npz"

        src_cfg = tomllib.loads(src_toml_path.read_text(encoding="utf-8"))
        src_params = Parameters.from_toml(copy.deepcopy(src_cfg))

        tgt_cfg = fix_s_at_value(copy.deepcopy(src_cfg), 4.0)
        tgt_cfg.setdefault("source_extinction_model", str(src_params.source_extinction_model or "ccm89"))
        _assert_verbatim_bounds_except_s(src_cfg, tgt_cfg, event)

        dumped_toml = dump_model_toml(tgt_cfg)
        parsed_tgt_cfg = tomllib.loads(dumped_toml)
        _assert_verbatim_bounds_except_s(src_cfg, parsed_tgt_cfg, event)
        tgt_params = Parameters.from_toml(parsed_tgt_cfg)

        seeded, seed_key = _extract_correlated_seed(
            src_seed_path,
            src_params,
            tgt_params,
            SYCAMORE_SAMPLER["ntemps"],
            SYCAMORE_SAMPLER["num_walkers"],
        )

        case_dir = CASES_DIR / event / VARIANT
        case_dir.mkdir(parents=True, exist_ok=True)

        obs_dest = case_dir / "obs.csv"
        obs_dest.write_bytes(src_obs_path.read_bytes().replace(b"\r\n", b"\n"))

        model_dest = case_dir / "model.toml"
        write_text_lf(model_dest, dumped_toml)

        mcmc_dest = case_dir / "mcmc_settings.toml"
        write_text_lf(mcmc_dest, _dump_mcmc_settings_toml(SYCAMORE_SAMPLER))

        init_dest = case_dir / "initial_positions.npy"
        np.save(init_dest, seeded, allow_pickle=False)

        fitting_params = [
            {"category": p.category, "name": p.name, "scale": str(p.scale.value)}
            for p in tgt_params.fitting
        ]
        ev_drive = drive_meta.get(event, {})
        case_json = {
            "array_id": array_id,
            "event": event,
            "variant": VARIANT,
            "model_name": str(tgt_cfg["name"]),
            "source_extinction_model": str(tgt_params.source_extinction_model or "ccm89"),
            "igm_absorption_model": str(tgt_params.igm_absorption_model or "none"),
            "host_hi_absorption_model": str(tgt_params.host_hi_absorption_model or "none"),
            "anchor_seconds": None,
            "bandpass_integration": "none",
            "dimension": len(fitting_params),
            "source_campaign": ev_drive.get("source_campaign"),
            "source_drive_folder_id": ev_drive.get("folder_id"),
            "seed_source": f"{src_seed_path.name}[{seed_key}]",
            "fitting_parameters": fitting_params,
            "sha256": {
                "obs.csv": sha256(obs_dest),
                "model.toml": sha256(model_dest),
                "mcmc_settings.toml": sha256(mcmc_dest),
                "initial_positions.npy": sha256(init_dest),
            },
        }
        write_text_lf(case_dir / "case.json", json.dumps(case_json, indent=2) + "\n")

        rel_case = os.path.relpath(case_dir, _REPO_ROOT).replace("\\", "/")
        rel_out = f"{RESULTS_ROOT}/{event}/{VARIANT}"
        task_lines.append(f"{array_id}\t{event}\t{VARIANT}\t{rel_case}\t{rel_out}\n")

        priors_summary = {}
        for sec in ("model", "extinction", "offsets", "host", "slop"):
            for item in parsed_tgt_cfg.get(sec, []):
                if "prior" in item:
                    priors_summary[item["name"]] = item["prior"]
        n017_pr = priors_summary["n017"]
        res = {
            m["name"]: m["value"]
            for m in parsed_tgt_cfg["model"]
            if m["name"].startswith("vegas_resolution_")
        }
        manifest_entries.append(
            {
                "array_id": array_id,
                "event": event,
                "variant": VARIANT,
                "case_dir": rel_case,
                "out_dir": rel_out,
                "dimension": len(fitting_params),
                "n017_bounds": [n017_pr["lower"], n017_pr["upper"]],
                "s_fixed": 4.0,
                "resolution": res,
                "source_campaign": ev_drive.get("source_campaign"),
                "source_drive_folder_id": ev_drive.get("folder_id"),
                "source_sha256": {
                    "model.toml": sha256(src_toml_path),
                    "obs.csv": sha256(src_obs_path),
                    "seed": sha256(src_seed_path),
                },
            }
        )
        print(
            f"[{array_id}] {event:8s} dim={len(fitting_params):2d} "
            f"n017=[{n017_pr['lower']}, {n017_pr['upper']}] s=4.0(fixed) "
            f"res=({res['vegas_resolution_phi']}, {res['vegas_resolution_theta']}, {res['vegas_resolution_t']}) "
            f"seed={src_seed_path.name}[{seed_key}]",
            flush=True,
        )

    write_text_lf(CAMPAIGN_DIR / "tasks.tsv", "".join(task_lines))
    write_text_lf(
        CAMPAIGN_DIR / "manifest.json",
        json.dumps(
            {
                "campaign": "sycamore_powerlaw_mb_vegas208",
                "variant": VARIANT,
                "vegas_version": "2.0.8",
                "s_fixed": 4.0,
                "sampler": SYCAMORE_SAMPLER,
                "events": manifest_entries,
            },
            indent=2,
        )
        + "\n",
    )
    print(f"\nBuilt {len(manifest_entries)} cases in {CAMPAIGN_DIR}", flush=True)


if __name__ == "__main__":
    main()
