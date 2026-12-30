#!/usr/bin/env python3
"""Build the 9 omega<=1.0 non-spreading fixed-q=1 wall cases and TSVs for the 500-CPU Wave v2b batch."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import re
import shutil

import numpy as np

_CAMPAIGN_DIR = Path(__file__).resolve().parent
_REPO_ROOT = _CAMPAIGN_DIR.parents[1]
_CASES_DIR = _CAMPAIGN_DIR / "cases"

SMALL_SPECS = [
    # (array_id, event, src_case_rel, local_seed_ckpt_rel, remote_seed_ckpt_rel, burn_length, workers)
    (
        0, "160131A",
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/160131A/wall",
        "results/sycamore_wave_v2_nospread_vegas208/160131A/wall/pt_resume_state.npz",
        "", 0, 25,
    ),
    (
        1, "050525A",
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/050525A/wall",
        "",
        "results/sycamore_wave_v2_nospread_vegas208/050525A/wall/pt_resume_state.npz",
        0, 25,
    ),
    (
        2, "090618",
        "campaigns/sycamore_wave_v2_vegas208/cases/090618/wall",
        "results/sycamore_wave_v2_vegas208/090618/wall/pt_resume_state.npz",
        "", 0, 25,
    ),
    (
        3, "080413B",
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/080413B/wall",
        "",
        "results/sycamore_wave_v2_nospread_vegas208/080413B/wall/pt_resume_state.npz",
        0, 25,
    ),
]

BATCH_SPECS = [
    # 130612A is already built with burn=1000; included in TSV row 0.
    (
        1, "050922C",
        "campaigns/sycamore_wave_v2_vegas208/cases/050922C/wall",
        "results/sycamore_wave_v2_vegas208/050922C/wall/pt_resume_state.npz",
        "", 400, 50,
    ),
    (
        2, "131030A",
        "campaigns/sycamore_wall_hires_vegas208/cases/131030A/wall_hires",
        "results/sycamore_wall_hires_vegas208/131030A/wall_hires/pt_resume_state.npz",
        "", 0, 50,
    ),
    (
        3, "111228A",
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/111228A/wall",
        "",
        "results/sycamore_wave_v2_nospread_vegas208/111228A/wall/pt_resume_state.npz",
        0, 50,
    ),
    (
        4, "221009A",
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/221009A/wall",
        "",
        "results/sycamore_wave_v2_nospread_vegas208/221009A/wall/pt_resume_state.npz",
        0, 50,
    ),
]

AFTER_080319B_SPECS = [
    (
        0, "080319B",
        "campaigns/sycamore_wave_v2_nospread_vegas208/cases/080319B/wall",
        "",
        "results/sycamore_wave_v2_nospread_vegas208/080319B/wall/pt_resume_state.npz",
        0, 50,
    ),
]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _replace_prior_bounds(text: str, param_name: str, lower: float | None, upper: float) -> str:
    pat = re.compile(
        rf'(\[\[model\]\]\s+name = "{re.escape(param_name)}"\s+scale = "(?:linear|log)"\s+\[model\.prior\]\s+type = "uniform"\s+lower = )([^\n]+)(\s+upper = )([^\n]+)',
        re.MULTILINE,
    )
    match = pat.search(text)
    if not match:
        raise ValueError(f"Could not find uniform prior block for {param_name!r}")
    new_lower = f"{lower!r}" if lower is not None else match.group(2)
    return text[: match.start()] + f"{match.group(1)}{new_lower}{match.group(3)}{upper!r}" + text[match.end() :]


def _build_case(
    array_id: int,
    event: str,
    src_case_rel: str,
    local_seed_ckpt_rel: str,
    remote_seed_ckpt_rel: str,
    burn_length: int,
    workers: int,
) -> None:
    src_dir = _REPO_ROOT / src_case_rel
    dst_dir = _CASES_DIR / event / "wall"
    dst_dir.mkdir(parents=True, exist_ok=True)
    for fname in ("obs.csv", "model.toml", "mcmc_settings.toml", "case.json", "initial_positions.npy"):
        shutil.copy2(src_dir / fname, dst_dir / fname)

    # Normalize text files to LF and update bounds.
    obs_bytes = (dst_dir / "obs.csv").read_bytes().replace(b"\r\n", b"\n")
    (dst_dir / "obs.csv").write_bytes(obs_bytes)

    model_text = (dst_dir / "model.toml").read_text(encoding="utf-8").replace("\r\n", "\n")
    model_text = _replace_prior_bounds(model_text, "omega", None, 1.0)
    if event == "131030A":
        model_text = _replace_prior_bounds(model_text, "R_bubble", 16.0, 20.0)
        model_text = _replace_prior_bounds(model_text, "n_bubble", -6.0, 15.0)
    if 'name = "lateral_spreading"' in model_text:
        model_text = re.sub(
            r'(name = "lateral_spreading"\s+scale = "linear"\s+value = )true',
            r"\1false",
            model_text,
        )
    (dst_dir / "model.toml").write_text(model_text, encoding="utf-8", newline="\n")

    mcmc_text = (dst_dir / "mcmc_settings.toml").read_text(encoding="utf-8").replace("\r\n", "\n")
    mcmc_text = re.sub(r"(?m)^burn_length\s*=\s*\d+$", f"burn_length = {burn_length}", mcmc_text)
    mcmc_text = re.sub(r"(?m)^run_length\s*=\s*\d+$", "run_length = 5000", mcmc_text)
    mcmc_text = re.sub(r"(?m)^workers\s*=\s*\d+$", f"workers = {workers}", mcmc_text)
    mcmc_text = re.sub(r"(?m)^ntemps\s*=\s*\d+$", "ntemps = 5", mcmc_text)
    mcmc_text = re.sub(r"(?m)^num_walkers\s*=\s*\d+$", "num_walkers = 100", mcmc_text)
    mcmc_text = re.sub(r"(?m)^checkpoint_interval\s*=\s*\d+$", "checkpoint_interval = 100", mcmc_text)
    (dst_dir / "mcmc_settings.toml").write_text(mcmc_text, encoding="utf-8", newline="\n")

    # Bake local checkpoint last_pos directly when available.
    orig_pos = np.load(dst_dir / "initial_positions.npy")
    seed_source = remote_seed_ckpt_rel or f"{src_case_rel}/initial_positions.npy"
    if local_seed_ckpt_rel:
        ckpt_path = _REPO_ROOT / local_seed_ckpt_rel
        with np.load(ckpt_path, allow_pickle=False) as z:
            last_pos = np.asarray(z["last_pos"], dtype=float)
        if last_pos.shape != orig_pos.shape:
            raise ValueError(f"{event}: last_pos shape {last_pos.shape} != expected {orig_pos.shape}")
        if not np.all(np.isfinite(last_pos)):
            raise ValueError(f"{event}: non-finite values in local seed last_pos")
        np.save(dst_dir / "initial_positions.npy", last_pos)
        seed_source = local_seed_ckpt_rel

    cj_path = dst_dir / "case.json"
    cj = json.loads(cj_path.read_text(encoding="utf-8"))
    cj["array_id"] = array_id
    cj["event"] = event
    cj["variant"] = "wall"
    cj["priority"] = 1
    cj["lateral_spreading"] = False
    cj["omega_upper"] = 1.0
    cj["burn_length"] = burn_length
    cj["seed_source"] = seed_source
    if event == "131030A":
        cj["note"] = "Wave v2b omega<=1.0 rerun seeded from wall_hires (R_bubble [16,20], n_bubble [-6,15], omega [0.001,1.0])"
    else:
        cj["note"] = f"Wave v2b omega<=1.0 non-spreading rerun (burn={burn_length}, workers={workers})"
    cj["sha256"] = {
        fname: _sha256(dst_dir / fname)
        for fname in ("obs.csv", "model.toml", "mcmc_settings.toml", "initial_positions.npy")
    }
    cj_path.write_text(json.dumps(cj, indent=2) + "\n", encoding="utf-8", newline="\n")
    print(f"BUILT {event}/wall  arr={array_id}  burn={burn_length:4d}  workers={workers}  seed={'LOCAL_CKPT' if local_seed_ckpt_rel else 'REMOTE_CKPT'}")


def _write_tsv(path: Path, rows: list[tuple[int, str, str, str, str, int, str]]) -> None:
    lines = ["array_id\tevent\tvariant\tcase_dir\tout_dir\tpriority\tseed_ckpt"]
    for row in rows:
        lines.append("\t".join(str(x) for x in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8", newline="\n")
    print(f"WROTE {path.name} ({len(rows)} rows)")


def main() -> None:
    for spec in (*SMALL_SPECS, *BATCH_SPECS, *AFTER_080319B_SPECS):
        _build_case(*spec)

    _write_tsv(
        _CAMPAIGN_DIR / "tasks_wall_om1_small_25c.tsv",
        [
            (
                aid, ev, "wall",
                f"campaigns/sycamore_wave_v2b_nospread_vegas208/cases/{ev}/wall",
                f"results/sycamore_wave_v2b_nospread_vegas208/{ev}/wall",
                1, rem,
            )
            for aid, ev, _, _, rem, _, _ in SMALL_SPECS
        ],
    )

    batch_rows = [
        (
            0, "130612A", "wall",
            "campaigns/sycamore_wave_v2b_nospread_vegas208/cases/130612A/wall",
            "results/sycamore_wave_v2b_nospread_vegas208/130612A/wall",
            1, "",
        )
    ] + [
        (
            aid, ev, "wall",
            f"campaigns/sycamore_wave_v2b_nospread_vegas208/cases/{ev}/wall",
            f"results/sycamore_wave_v2b_nospread_vegas208/{ev}/wall",
            1, rem,
        )
        for aid, ev, _, _, rem, _, _ in BATCH_SPECS
    ]
    _write_tsv(_CAMPAIGN_DIR / "tasks_wall_om1_batch_50c.tsv", batch_rows)

    _write_tsv(
        _CAMPAIGN_DIR / "tasks_wall_080319B_50c.tsv",
        [
            (
                aid, ev, "wall",
                f"campaigns/sycamore_wave_v2b_nospread_vegas208/cases/{ev}/wall",
                f"results/sycamore_wave_v2b_nospread_vegas208/{ev}/wall",
                1, rem,
            )
            for aid, ev, _, _, rem, _, _ in AFTER_080319B_SPECS
        ],
    )


if __name__ == "__main__":
    main()
