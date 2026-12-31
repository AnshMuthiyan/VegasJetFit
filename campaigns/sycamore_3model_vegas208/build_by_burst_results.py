#!/usr/bin/env python3
"""Organize lightweight copies of all local Sycamore run results under results/by_burst/<GRB>/<LABEL>/.

Leaves results/sycamore_* completely intact so future Sycamore scp pulls and report scripts keep working.
Skips large MCMC binaries (chain.npz, pt_resume_state.npz) and LaTeX scratch files.
Safe and idempotent to re-run after pulling new results from Sycamore.
"""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import sys

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.build_burst_inventory_html import (
    MAIN_11_GRBS,
    _collect_runs,
)

_DEST_ROOT = _REPO_ROOT / "results" / "by_burst"
_SKIP_NAMES = {"chain.npz", "pt_resume_state.npz"}
_SKIP_SUFFIXES = {".aux", ".log", ".out"}


def _label_for(campaign: str, variant: str) -> str:
    table = {
        ("sycamore_3model_vegas208", "powerlaw"): "PL",
        ("sycamore_powerlaw_mb_vegas208", "powerlaw_mb"): "PL_MB",
        ("sycamore_3model_vegas208", "wall"): "Wall",
        ("sycamore_wall_hires_vegas208", "wall_hires"): "Wall_HR",
        ("sycamore_free_q_vegas208", "wall_free_q"): "fq_lin",
        ("sycamore_free_q_log_vegas208", "wall_free_q_log"): "fq_log",
        ("sycamore_reverse_shock_vegas208", "powerlaw_rs"): "PL_RS",
        ("sycamore_reverse_shock_vegas208", "wall_rs"): "Wall_RS",
        ("sycamore_wall_rs_hires_vegas208", "wall_rs_hires"): "Wall_RS_HR",
        ("sycamore_wave_v2_vegas208", "wall"): "Wall_v2",
        ("sycamore_wave_v2_vegas208", "wall_free_q_log"): "fq_log_v2",
        ("sycamore_wave_v2_vegas208", "wall_rs"): "Wall_RS_v2",
        ("sycamore_wave_v2_vegas208", "powerlaw_rs"): "PL_RS_v2",
        ("sycamore_wave_v2_nospread_vegas208", "wall"): "Wall_v2_ns",
        ("sycamore_wave_v2_nospread_vegas208", "wall_free_q_log"): "fq_log_v2_ns",
        ("sycamore_wave_v2_nospread_vegas208", "wall_rs"): "Wall_RS_v2_ns",
        ("sycamore_wave_v2_nospread_vegas208", "powerlaw_rs"): "PL_RS_v2_ns",
        ("sycamore_wave_v2_nospread_vegas208", "wall_free_q_log_rs"): "fq_log_RS_v2_ns",
        ("sycamore_wave_v2b_nospread_vegas208", "wall"): "Wall_v2b",
        ("sycamore_wave_v2b_nospread_vegas208", "wall_free_q_log"): "fq_log_v2b",
        ("sycamore_wave_v2b_nospread_vegas208", "wall_rs"): "Wall_RS_v2b",
        ("sycamore_wave_v2b_nospread_vegas208", "powerlaw_rs"): "PL_RS_v2b",
        ("sycamore_160131A_vegas208", "wall"): "Wall_v2",
        ("sycamore_160131A_vegas208", "wall_free_q_log"): "fq_log_v2",
        ("sycamore_160131A_vegas208", "wall_rs"): "Wall_RS_v2",
        ("sycamore_160131A_vegas208", "powerlaw_rs"): "PL_RS_v2",
        ("sycamore_050525A_conv_vegas208", "wall_t10"): "t10",
        ("sycamore_050525A_conv_vegas208", "wall_prod10k"): "10k",
        ("sycamore_3model_vegas208", "wall_trotter_dust"): "Wall_Trotter",
    }
    if (campaign, variant) not in table:
        raise ValueError(f"Unmapped (campaign, variant): ({campaign!r}, {variant!r})")
    return table[(campaign, variant)]


def _copy_tree_light(src: Path, dst: Path) -> tuple[int, int, int]:
    """Copy lightweight files from src to dst idempotently. Returns (total_files, copied_now, total_bytes)."""
    total_files = 0
    copied_now = 0
    total_bytes = 0
    for fp in src.rglob("*"):
        if not fp.is_file():
            continue
        if fp.name in _SKIP_NAMES or fp.suffix.lower() in _SKIP_SUFFIXES:
            continue
        rel = fp.relative_to(src)
        target = dst / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        st = fp.stat()
        total_files += 1
        total_bytes += st.st_size
        if target.exists():
            tst = target.stat()
            if tst.st_size == st.st_size and st.st_mtime <= tst.st_mtime + 0.5:
                continue
        shutil.copy2(fp, target)
        copied_now += 1
    return total_files, copied_now, total_bytes


def main() -> None:
    records = _collect_runs()
    _DEST_ROOT.mkdir(parents=True, exist_ok=True)

    seen: set[tuple[str, str]] = set()
    manifest_entries: list[dict] = []
    by_event: dict[str, list[tuple[str, str, int, float]]] = {}

    tot_files = 0
    tot_copied = 0
    tot_bytes = 0

    for rec in records:
        src = _REPO_ROOT / rec["out_dir"]
        if not src.exists():
            continue
        ev = rec["event"]
        label = _label_for(rec["campaign"], rec["variant"])
        key = (ev, label)
        if key in seen:
            raise RuntimeError(f"Collision detected for {ev}/{label}: {rec['out_dir']}")
        seen.add(key)

        dst = _DEST_ROOT / ev / label
        n_files, n_copied, n_bytes = _copy_tree_light(src, dst)
        if n_files == 0:
            continue

        tot_files += n_files
        tot_copied += n_copied
        tot_bytes += n_bytes
        mb = n_bytes / 1048576.0
        by_event.setdefault(ev, []).append((label, rec["status"], n_files, mb))
        manifest_entries.append({
            "event": ev,
            "label": label,
            "dest_dir": f"results/by_burst/{ev}/{label}",
            "source_out_dir": rec["out_dir"],
            "campaign": rec["campaign"],
            "variant": rec["variant"],
            "status": rec["status"],
            "progress": rec["progress"],
            "files": n_files,
            "size_mb": round(mb, 3),
        })

    def ev_key(ev: str) -> tuple[int, int, str]:
        return (0, MAIN_11_GRBS.index(ev), ev) if ev in MAIN_11_GRBS else (1, 999, ev)

    manifest_entries.sort(key=lambda e: (*ev_key(e["event"]), e["label"]))
    manifest = {
        "dest_root": "results/by_burst",
        "excluded_files": sorted(_SKIP_NAMES),
        "total_grbs": len(by_event),
        "total_run_folders": len(manifest_entries),
        "total_files": tot_files,
        "total_size_mb": round(tot_bytes / 1048576.0, 2),
        "runs": manifest_entries,
    }
    (_DEST_ROOT / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    print(f"DONE -> {_DEST_ROOT}")
    print(f"GRBs: {len(by_event)} | Run folders: {len(manifest_entries)} | Files: {tot_files} (copied now: {tot_copied}) | Size: {tot_bytes/1048576:.2f} MB")
    for ev in sorted(by_event, key=ev_key):
        items = sorted(by_event[ev], key=lambda x: x[0])
        desc = ", ".join(f"{lbl}({st[:4]})" for lbl, st, _, _ in items)
        print(f"  {ev:8s} ({len(items):2d}): {desc}")


if __name__ == "__main__":
    main()
