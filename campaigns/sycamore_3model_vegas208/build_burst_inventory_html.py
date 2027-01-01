#!/usr/bin/env python3
"""Generate a self-contained, interactive (and print-to-PDF) HTML inventory of all GRBs and Sycamore runs.

Outputs:
    results/reports/grb_run_inventory.html
"""

from __future__ import annotations

import csv
import datetime
import html
import json
import math
import os
from pathlib import Path
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
_CAMPAIGNS_DIR = _REPO_ROOT / "campaigns"
_RESULTS_DIR = _REPO_ROOT / "results"
_REPORTS_DIR = _RESULTS_DIR / "reports"
_OUT_HTML = _REPORTS_DIR / "grb_run_inventory.html"

MAIN_11_GRBS = (
    "050525A", "050922C", "080319B", "080413B", "090618",
    "111228A", "130612A", "131030A", "140506A", "160131A", "221009A",
)

LATEST_COL_IDS = {"latest_wall", "latest_fqlog", "latest_wall_rs", "latest_pl_rs"}
ACTIVE_NS_CAMPAIGNS = (
    "sycamore_wave_v2b_nospread_vegas208",
    "sycamore_wave_v2_nospread_vegas208",
)

# Logical column definition: (col_id, label, short_label, group_id, is_extra, match_fn)
MATRIX_COLUMNS = [
    ("pl_base", "PL base", "PL", "baseline", False, lambda r: r["campaign"] == "sycamore_3model_vegas208" and r["variant"] == "powerlaw"),
    ("pl_mb", "PL MB", "PL MB", "baseline", False, lambda r: r["campaign"] == "sycamore_powerlaw_mb_vegas208" and r["variant"] == "powerlaw_mb"),
    ("wall_base", "Wall q=1 base", "Wall", "baseline", False, lambda r: r["campaign"] == "sycamore_3model_vegas208" and r["variant"] == "wall"),
    ("wall_hires", "Wall hi-res", "W-HR", "baseline", False, lambda r: r["campaign"] == "sycamore_wall_hires_vegas208" and r["variant"] == "wall_hires"),
    ("wall_free_q", "Wall free-q (lin)", "fq-lin", "freeq", False, lambda r: r["campaign"] == "sycamore_free_q_vegas208" and r["variant"] == "wall_free_q"),
    ("wall_free_q_log", "Wall free-q (log)", "fq-log", "freeq", False, lambda r: r["campaign"] == "sycamore_free_q_log_vegas208" and r["variant"] == "wall_free_q_log"),
    ("latest_wall", "Wall q=1 (latest non-spread ω≤1.0)", "Wall v2b", "latest", False, lambda r: (
        r["campaign"] == "sycamore_wave_v2b_nospread_vegas208" and r["variant"] == "wall"
    )),
    ("latest_fqlog", "Wall fq-log (latest non-spread v2/v2b)", "fq-log v2", "latest", False, lambda r: r["variant"] == "wall_free_q_log" and (
        r["campaign"] == "sycamore_wave_v2b_nospread_vegas208"
        or (r["campaign"] == "sycamore_wave_v2_vegas208" and r["event"] == "050922C")
        or (r["campaign"] == "sycamore_160131A_vegas208" and r["event"] == "160131A")
    )),
    ("latest_wall_rs", "Wall+RS (v2b non-spread)", "W+RS v2b", "latest", False, lambda r: r["campaign"] == "sycamore_wave_v2b_nospread_vegas208" and r["variant"] == "wall_rs"),
    ("latest_pl_rs", "PL+RS (v2b non-spread)", "PL+RS v2b", "latest", False, lambda r: r["campaign"] == "sycamore_wave_v2b_nospread_vegas208" and r["variant"] == "powerlaw_rs"),
    # Extra columns (toggleable)
    ("wall_trotter", "Wall Trotter dust", "Trotter", "extra", True, lambda r: r["campaign"] == "sycamore_3model_vegas208" and r["variant"] == "wall_trotter_dust"),
    ("conv_t10", "050525A t10", "t10", "extra", True, lambda r: r["campaign"] == "sycamore_050525A_conv_vegas208" and r["variant"] == "wall_t10"),
    ("conv_10k", "050525A 10k", "10k", "extra", True, lambda r: r["campaign"] == "sycamore_050525A_conv_vegas208" and r["variant"] == "wall_prod10k"),
]

GROUP_META = [
    ("baseline", "Baseline (3model & PL MB)", "#3b82f6"),
    ("freeq", "Free-q (lin & log)", "#8b5cf6"),
    ("latest", "Latest Wave v2 / v2b", "#059669"),
    ("extra", "Extra / Convergence", "#64748b"),
]

SYCAMORE_SNAPSHOT_TIME = "2026-12-31 16:27"

# Overlay from live Sycamore queue + checkpoint status dump (applied unless local completed.json exists).
# Maps (campaign, event, variant) -> (status, progress, mtime, note)
SYCAMORE_SNAPSHOT: dict[tuple[str, str, str], tuple[str, str, str, str]] = {
    # --- Active Wave v2b non-spread (500-CPU omega <= 1.0 wall batch + RS P1 + free-q deferred P2) ---
    ("sycamore_wave_v2b_nospread_vegas208", "140506A", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-31 07:49", "5683194_0 · 25c · P1 ω≤1 · nmap=-8469.3 · pull from Sycamore"),
    ("sycamore_wave_v2b_nospread_vegas208", "160131A", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-31 05:23", "5683275_0 · 25c · P1 ω≤1 · nmap=-15318.3 · pull from Sycamore"),
    ("sycamore_wave_v2b_nospread_vegas208", "050525A", "wall"): ("RUNNING", "P:4000/5000", "2026-12-31 16:05", "5683275_1 · 25c · P1 ω≤1"),
    ("sycamore_wave_v2b_nospread_vegas208", "090618", "wall"): ("RUNNING", "P:4400/5000", "2026-12-31 16:23", "5683275_2 · 25c · P1 ω≤1"),
    ("sycamore_wave_v2b_nospread_vegas208", "080413B", "wall"): ("RUNNING", "P:1500/5000", "2026-12-31 16:27", "5683275_3 · 25c · P1 ω≤1"),
    ("sycamore_wave_v2b_nospread_vegas208", "130612A", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-31 04:16", "5683276_0 · 50c · P1 ω≤1 · nmap=-1207.9 · pull from Sycamore"),
    ("sycamore_wave_v2b_nospread_vegas208", "050922C", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-30 19:48", "5683276_1 · 50c · P1 ω≤1 · nmap=-7340.0 · pull from Sycamore"),
    ("sycamore_wave_v2b_nospread_vegas208", "131030A", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-31 07:28", "5683276_2 · 50c · P1 ω≤1 · nmap=-14290.0 · pull from Sycamore"),
    ("sycamore_wave_v2b_nospread_vegas208", "111228A", "wall"): ("RUNNING", "P:4200/5000", "2026-12-31 16:19", "5683276_3 · 50c · P1 ω≤1"),
    ("sycamore_wave_v2b_nospread_vegas208", "221009A", "wall"): ("RUNNING", "P:3100/5000", "2026-12-31 16:08", "5683276_4 · 50c · P1 ω≤1"),
    ("sycamore_wave_v2b_nospread_vegas208", "080319B", "wall"): ("RUNNING", "P:3200/5000", "2026-12-31 16:21", "5683277_0 · 50c · P1 ω≤1 · seeded 5000/5000"),
    ("sycamore_wave_v2b_nospread_vegas208", "080319B", "wall_rs"): ("RUNNING", "P:1500/5000", "2026-12-31 15:44", "5677475_0 · 50c · P1"),
    ("sycamore_wave_v2b_nospread_vegas208", "221009A", "wall_rs"): ("QUEUED", "QUEUED", "", "5677475_1 · 50c · P1 · ω≤1, 3 sidx excl."),
    ("sycamore_wave_v2b_nospread_vegas208", "221009A", "powerlaw_rs"): ("QUEUED", "QUEUED", "", "5677475_2 · 50c · P1 · ω≤1, 3 sidx excl."),
    ("sycamore_wave_v2b_nospread_vegas208", "080413B", "wall_free_q_log"): ("QUEUED", "QUEUED", "", "5683195_0 · 50c · P2 (Dependency)"),
    ("sycamore_wave_v2b_nospread_vegas208", "080319B", "powerlaw_rs"): ("RUNNING", "P:4000/5000", "2026-12-31 16:09", "5677476_0 · 25c · P1"),
    ("sycamore_wave_v2b_nospread_vegas208", "050525A", "wall_free_q_log"): ("QUEUED", "P:300/5000", "2026-12-30 11:03", "5683196_0 · 25c · paused P2 (Dependency)"),
    ("sycamore_wave_v2b_nospread_vegas208", "080319B", "wall_free_q_log"): ("QUEUED", "QUEUED", "", "5683196_1 · 25c · P2 (Dependency)"),
    ("sycamore_wave_v2b_nospread_vegas208", "090618", "wall_free_q_log"): ("QUEUED", "QUEUED", "", "5683196_2 · 25c · P2 (Dependency)"),
    ("sycamore_wave_v2b_nospread_vegas208", "130612A", "wall_free_q_log"): ("QUEUED", "QUEUED", "", "5683196_3 · 25c · P2 (Dependency)"),
    # --- Wave v2 non-spread fixed-q=1 walls (4 paused to seed v2b ω≤1, 080319B DONE on Sycamore, 160131A & 140506A local DONE) + 3 cancelled flare RS ---
    ("sycamore_wave_v2_nospread_vegas208", "050525A", "wall"): ("STOPPED", "STOP P:3200/5000", "2026-12-30 12:21", "paused → seeded v2b ω≤1"),
    ("sycamore_wave_v2_nospread_vegas208", "080319B", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-30 14:35", "pulled locally (rerun w/ ω≤1 in v2b)"),
    ("sycamore_wave_v2_nospread_vegas208", "111228A", "wall"): ("STOPPED", "STOP P:2100/5000", "2026-12-30 12:19", "paused → seeded v2b ω≤1"),
    ("sycamore_wave_v2_nospread_vegas208", "160131A", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-29 21:54", "pulled locally (rerun w/ ω≤1 in v2b)"),
    ("sycamore_wave_v2_nospread_vegas208", "080413B", "wall"): ("STOPPED", "STOP P:700/5000", "2026-12-30 12:39", "paused → seeded v2b ω≤1"),
    ("sycamore_wave_v2_nospread_vegas208", "140506A", "wall"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-30 01:29", "pulled locally (rerun w/ ω≤1 in v2b)"),
    ("sycamore_wave_v2_nospread_vegas208", "221009A", "wall"): ("STOPPED", "STOP P:2900/5000", "2026-12-30 12:21", "paused → seeded v2b ω≤1"),
    ("sycamore_wave_v2_nospread_vegas208", "111228A", "wall_rs"): ("STOPPED", "CANCELLED", "2026-12-29 20:26", "cancelled (flare, not RS)"),
    ("sycamore_wave_v2_nospread_vegas208", "160131A", "wall_free_q_log_rs"): ("STOPPED", "CANCELLED", "", "cancelled (flare, not RS)"),
    ("sycamore_wave_v2_nospread_vegas208", "160131A", "wall_rs"): ("STOPPED", "CANCELLED", "", "cancelled (flare, not RS)"),
    # --- Old Wave v2 ---
    ("sycamore_wave_v2_vegas208", "050922C", "wall_free_q_log"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-28 05:29", "non-spread · pull from Sycamore"),
    ("sycamore_wave_v2_vegas208", "050525A", "wall_free_q_log"): ("STOPPED", "STOP P:2300/5000", "2026-12-28 20:59", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "080319B", "wall_free_q_log"): ("STOPPED", "STOP P:1500/5000", "2026-12-28 21:19", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "080413B", "wall"): ("STOPPED", "STOP P:2600/5000", "2026-12-28 21:58", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "090618", "wall_free_q_log"): ("STOPPED", "STOP P:900/5000", "2026-12-28 21:53", "re-queued in NS Wave v2"),
    ("sycamore_wave_v2_vegas208", "111228A", "powerlaw_rs"): ("STOPPED", "STOP P:900/5000", "2026-12-28 21:16", "cancelled & dropped"),
    ("sycamore_wave_v2_vegas208", "111228A", "wall"): ("STOPPED", "STOP P:4600/5000", "2026-12-28 22:30", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "111228A", "wall_rs"): ("STOPPED", "STOP P:1500/5000", "2026-12-28 07:54", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "221009A", "powerlaw_rs"): ("STOPPED", "STOP B:200/1000", "2026-12-28 20:56", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "221009A", "wall"): ("STOPPED", "STOP P:3500/5000", "2026-12-28 22:07", "cancelled (spreading)"),
    ("sycamore_wave_v2_vegas208", "080413B", "wall_free_q_log"): ("STOPPED", "CANCELLED", "", "cancelled before start"),
    ("sycamore_wave_v2_vegas208", "111228A", "wall_free_q_log"): ("STOPPED", "CANCELLED", "", "cancelled before start (dropped)"),
    ("sycamore_wave_v2_vegas208", "130612A", "wall_free_q_log"): ("STOPPED", "CANCELLED", "", "cancelled before start"),
    ("sycamore_wave_v2_vegas208", "221009A", "wall_free_q_log"): ("STOPPED", "CANCELLED", "", "cancelled before start (dropped)"),
    ("sycamore_wave_v2_vegas208", "221009A", "wall_rs"): ("STOPPED", "CANCELLED", "", "cancelled before start"),
    # --- Older campaigns confirmed DONE or STOPPED on Sycamore ---
    ("sycamore_free_q_vegas208", "080319B", "wall_free_q"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-18 00:48", "pull from Sycamore"),
    ("sycamore_free_q_vegas208", "090618", "wall_free_q"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-15 22:42", "pull from Sycamore"),
    ("sycamore_free_q_vegas208", "140506A", "wall_free_q"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-15 16:20", "pull from Sycamore"),
    ("sycamore_free_q_vegas208", "221009A", "wall_free_q"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-17 07:08", "pull from Sycamore"),
    ("sycamore_reverse_shock_vegas208", "111228A", "wall_rs"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-24 04:42", "pull from Sycamore"),
    ("sycamore_reverse_shock_vegas208", "210905A", "powerlaw_rs"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-23 23:38", "pull from Sycamore"),
    ("sycamore_reverse_shock_vegas208", "111228A", "powerlaw_rs"): ("STOPPED", "STOP P:2500/5000", "2026-12-23 01:45", "cancelled v1 RS"),
    ("sycamore_reverse_shock_vegas208", "221009A", "powerlaw_rs"): ("STOPPED", "STOP P:500/5000", "2026-12-22 21:31", "cancelled v1 RS"),
    ("sycamore_reverse_shock_vegas208", "221009A", "wall_rs"): ("STOPPED", "STOP P:2000/5000", "2026-12-23 01:43", "cancelled v1 RS"),
    ("sycamore_wall_rs_hires_vegas208", "131030A", "wall_rs_hires"): ("DONE_REMOTE", "DONE (Sycamore)", "2026-12-24 22:22", "pull from Sycamore"),
    ("sycamore_wall_rs_hires_vegas208", "111228A", "wall_rs_hires"): ("STOPPED", "STOP P:300/5000", "2026-12-23 00:05", "cancelled v1 RS-HR"),
    ("sycamore_wall_rs_hires_vegas208", "140506A", "wall_rs_hires"): ("STOPPED", "STOP P:2800/5000", "2026-12-25 21:19", "stopped v1 RS-HR"),
    ("sycamore_wall_rs_hires_vegas208", "221009A", "wall_rs_hires"): ("STOPPED", "STOP P:200/5000", "2026-12-22 22:09", "cancelled v1 RS-HR"),
}


def _rel_link(path: Path) -> str:
    return os.path.relpath(path, _REPORTS_DIR).replace("\\", "/")


def _extract_entry(entries: list[dict], name: str) -> dict | None:
    for e in entries:
        if e.get("name") == name:
            return e
    return None


def _fmt_bound(entry: dict | None, decimals: int = 2) -> str:
    if entry is None:
        return "—"
    if "value" in entry:
        v = entry["value"]
        return f"={v}" if isinstance(v, bool) else f"={v:.{decimals}g}"
    pr = entry.get("prior") or {}
    if "lower" in pr and "upper" in pr:
        return f"[{pr['lower']:.{decimals}g}, {pr['upper']:.{decimals}g}]"
    return pr.get("type", "?")


def _is_included_flag(raw: str) -> bool:
    return (raw or "").strip().lower() not in ("0", "0.0", "false", "")


def _obs_counts(obs_path: Path) -> tuple[int, int, int]:
    if not obs_path.exists():
        return 0, 0, 0
    with obs_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        cols = list(reader.fieldnames or [])
        rows = list(reader)
    total = len(rows)
    inc_col = next((c for c in cols if c.strip().lower() == "include"), None)
    if inc_col is None:
        return total, total, 0
    inc = sum(1 for r in rows if _is_included_flag(r.get(inc_col, "")))
    return total, inc, total - inc


def _fmt_num(val, fmt: str = ".2f", fallback: str = "—") -> str:
    if val is None:
        return fallback
    try:
        fv = float(val)
    except (TypeError, ValueError):
        return fallback
    return format(fv, fmt) if math.isfinite(fv) else fallback


def _fmt_mtime(path: Path) -> str:
    return datetime.datetime.fromtimestamp(path.stat().st_mtime).strftime("%Y-%m-%d %H:%M")


def _extract_k_eff(fd: dict) -> float | None:
    ek = fd.get("effective_k_over_light_curve")
    if not isinstance(ek, dict):
        return None
    sel = ek.get("selected")
    if isinstance(sel, dict) and sel.get("k_eff_loglog_fit") is not None:
        val = sel["k_eff_loglog_fit"]
        if isinstance(val, (int, float)) and math.isfinite(val):
            return float(val)
    wm = ek.get("walker_median")
    if isinstance(wm, dict) and wm.get("k_eff_loglog_fit") is not None:
        val = wm["k_eff_loglog_fit"]
        if isinstance(val, (int, float)) and math.isfinite(val):
            return float(val)
    walkers = ek.get("walkers")
    if isinstance(walkers, dict):
        for k in ("k_eff_loglog_fit_median", "median_k_eff_loglog_fit"):
            if walkers.get(k) is not None and math.isfinite(float(walkers[k])):
                return float(walkers[k])
    return None


def _resolve_out_dir(campaign: str, row: dict) -> str:
    if row.get("out_dir"):
        return row["out_dir"].replace("\\", "/").rstrip("/")
    # Legacy campaigns share results/sycamore_3model_vegas208/<EVENT>/<VARIANT>
    return f"results/sycamore_3model_vegas208/{row['event']}/{row['variant']}"


def _inspect_result(out_dir_rel: str) -> dict:
    d = _REPO_ROOT / out_dir_rel
    info = {
        "status": "NOT_STARTED",
        "progress": "not started",
        "mtime": "",
        "nmap": None,
        "selected_lp": None,
        "med_resid": None,
        "k_eff": None,
        "r_min_pc": None,
        "r_max_pc": None,
        "best_summary": "",
        "links": {},
    }
    if not d.exists():
        return info

    comp_path = d / "completed.json"
    bf_path = d / "best_fit.json"
    ck_path = d / "pt_resume_state.npz"
    pre_path = d / "preflight.json"
    fd_path = d / "plots" / "fit_diagnostics.json"

    if comp_path.exists():
        info["status"] = "COMPLETE"
        info["mtime"] = _fmt_mtime(comp_path)
        info["progress"] = f"DONE ({info['mtime'][:10]})"
    elif ck_path.exists():
        info["status"] = "IN_PROGRESS"
        info["mtime"] = _fmt_mtime(ck_path)
        try:
            with np.load(ck_path, allow_pickle=False) as z:
                ph = z["phase"].item() if "phase" in z else "prod"
                if isinstance(ph, bytes):
                    ph = ph.decode()
                if ph == "burn":
                    b = int(z["burn_completed_iterations"]) if "burn_completed_iterations" in z else 0
                    bt = int(z["burn_target_iterations"]) if "burn_target_iterations" in z else 1000
                    info["progress"] = f"B:{b}/{bt}"
                else:
                    it = int(z["completed_iterations"]) if "completed_iterations" in z else 0
                    tgt = int(z["target_iterations"]) if "target_iterations" in z else 5000
                    info["progress"] = f"P:{it}/{tgt}"
        except Exception:
            info["progress"] = "CHECKPT"
    elif pre_path.exists():
        info["status"] = "PREFLIGHT_ONLY"
        info["mtime"] = _fmt_mtime(pre_path)
        info["progress"] = "LOCAL PREFLIGHT ONLY"

    if bf_path.exists():
        bf = json.loads(bf_path.read_text(encoding="utf-8"))
        info["nmap"] = bf.get("nmap")
        m = bf.get("model") or {}
        parts = []
        if "R_bubble" in m and m["R_bubble"] and m["R_bubble"] > 0:
            parts.append(f"logRb={math.log10(float(m['R_bubble'])):.2f}")
        if "n_bubble" in m and m["n_bubble"] and m["n_bubble"] > 0:
            parts.append(f"lognb={math.log10(float(m['n_bubble'])):.2f}")
        if "n_inside" in m and m["n_inside"] and m["n_inside"] > 0:
            parts.append(f"lognin={math.log10(float(m['n_inside'])):.2f}")
        if "omega" in m and m["omega"] is not None:
            parts.append(f"ω={float(m['omega']):.3g}")
        if "q" in m and m["q"] is not None and abs(float(m["q"]) - 1.0) > 1e-6:
            parts.append(f"q={float(m['q']):.2f}")
        if "n017" in m and m["n017"] and m["n017"] > 0 and "R_bubble" not in m:
            parts.append(f"logn017={math.log10(float(m['n017'])):.2f}")
        if "k" in m and m["k"] is not None and "R_bubble" not in m:
            parts.append(f"k={float(m['k']):.2f}")
        if "jet_duration" in m and m["jet_duration"] and m["jet_duration"] > 0:
            parts.append(f"logT={math.log10(float(m['jet_duration'])):.2f}")
        info["best_summary"] = ", ".join(parts)

    if fd_path.exists():
        fd = json.loads(fd_path.read_text(encoding="utf-8"))
        info["selected_lp"] = fd.get("log_posterior_at_selected_sample")
        info["med_resid"] = fd.get("median_abs_residual_in_quoted_sigma")
        info["r_min_pc"] = fd.get("model_mapped_radius_min_pc")
        info["r_max_pc"] = fd.get("model_mapped_radius_max_pc")
        info["k_eff"] = _extract_k_eff(fd)

    plots_dir = d / "plots"
    for label, fname in (
        ("LC", "light_curve.pdf"),
        ("Breaks", "frequencies.pdf"),
        ("Density", "walker_density_profiles.pdf"),
        ("k_eff", "walker_effective_k.pdf"),
        ("Medium", "corner_medium.pdf"),
        ("Core", "corner_core.pdf"),
    ):
        fp = plots_dir / fname
        if fp.exists():
            info["links"][label] = _rel_link(fp)

    return info


def _collect_runs() -> list[dict]:
    records: list[dict] = []
    seen_keys: set[tuple[str, str]] = set()
    covered_outs: set[str] = set()

    tsv_files = sorted(
        _CAMPAIGNS_DIR.glob("sycamore_*/tasks*.tsv"),
        key=lambda p: (
            0 if p.parent.name == "sycamore_wave_v2b_nospread_vegas208" else (
                1 if p.parent.name == "sycamore_wave_v2_nospread_vegas208" else 2
            ),
            str(p),
        ),
    )
    for tsv in tsv_files:
        campaign = tsv.parent.name
        with tsv.open("r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter="\t"))
        for row in rows:
            case_dir_rel = row["case_dir"].replace("\\", "/").rstrip("/")
            out_dir_rel = _resolve_out_dir(campaign, row)
            # Skip superseded v2_nospread rows whose out_dir is now owned by v2b_nospread
            if campaign == "sycamore_wave_v2_nospread_vegas208" and out_dir_rel in covered_outs:
                continue
            key = (case_dir_rel, out_dir_rel)
            if key in seen_keys:
                continue
            seen_keys.add(key)
            covered_outs.add(out_dir_rel)

            # For unified wave_v2 table, keep 160131A labeled under sycamore_160131A_vegas208
            effective_campaign = campaign
            if campaign == "sycamore_wave_v2_vegas208" and "sycamore_160131A_vegas208" in case_dir_rel:
                effective_campaign = "sycamore_160131A_vegas208"

            case_dir = _REPO_ROOT / case_dir_rel
            meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8")) if (case_dir / "case.json").exists() else {}
            model_cfg = tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8")) if (case_dir / "model.toml").exists() else {}
            mcmc_cfg = tomllib.loads((case_dir / "mcmc_settings.toml").read_text(encoding="utf-8")) if (case_dir / "mcmc_settings.toml").exists() else {}
            sampler = mcmc_cfg.get("sampler") or {}
            m_entries = model_cfg.get("model") or []

            z_entry = _extract_entry(m_entries, "z")
            dl_entry = _extract_entry(m_entries, "dl28")
            r_phi = _extract_entry(m_entries, "vegas_resolution_phi")
            r_th = _extract_entry(m_entries, "vegas_resolution_theta")
            r_t = _extract_entry(m_entries, "vegas_resolution_t")
            s_entry = _extract_entry(m_entries, "s")
            sp_entry = _extract_entry(m_entries, "lateral_spreading")
            rs_entry = _extract_entry(m_entries, "reverse_shock")
            nin_entry = _extract_entry(m_entries, "n_inside")
            rb_entry = _extract_entry(m_entries, "R_bubble")
            nb_entry = _extract_entry(m_entries, "n_bubble")
            n017_entry = _extract_entry(m_entries, "n017")
            om_entry = _extract_entry(m_entries, "omega")
            q_entry = _extract_entry(m_entries, "q")

            is_wall = meta.get("model_name") == "StructuredSpheroidShellVegasDylanSpectrumModel" or rb_entry is not None
            spreading = bool(sp_entry.get("value")) if sp_entry and "value" in sp_entry else False
            has_rs = bool(rs_entry.get("value")) if rs_entry and "value" in rs_entry else False
            free_nin = bool(nin_entry and "prior" in nin_entry)

            if q_entry is None:
                q_mode = "—"
            elif "value" in q_entry:
                q_mode = "fixed 1" if float(q_entry["value"]) in (0.0, 1.0) else f"fixed {q_entry['value']}"
            else:
                q_mode = f"free ({q_entry.get('scale', 'lin')})"

            grid = (
                f"({r_phi['value']:g}, {r_th['value']:g}, {r_t['value']:g})"
                if (r_phi and r_th and r_t and "value" in r_phi and "value" in r_th and "value" in r_t)
                else "default"
            )
            bounds_parts = []
            if is_wall:
                bounds_parts.append(f"Rb:{_fmt_bound(rb_entry, 3)}")
                bounds_parts.append(f"nb:{_fmt_bound(nb_entry, 3)}")
                bounds_parts.append(f"ω:{_fmt_bound(om_entry, 3)}")
                if free_nin:
                    bounds_parts.append(f"nin:{_fmt_bound(nin_entry, 3)}")
            else:
                bounds_parts.append(f"n017:{_fmt_bound(n017_entry, 3)}")
            bounds_parts.append(f"s:{_fmt_bound(s_entry, 2)}")

            total_rows, inc_rows, exc_rows = _obs_counts(case_dir / "obs.csv")
            res = _inspect_result(out_dir_rel)
            res["status_note"] = ""
            snap = SYCAMORE_SNAPSHOT.get((effective_campaign, row["event"], row["variant"]))
            if res["status"] != "COMPLETE" and snap is not None:
                res["status"], res["progress"], res["mtime"], res["status_note"] = snap

            if row.get("wave"):
                wave_lbl = f"W{row['wave']}"
            elif row.get("priority"):
                wave_lbl = f"P{row['priority']}"
            else:
                wave_lbl = ""

            # Determine matrix column id
            rec = {
                "event": row["event"],
                "variant": row["variant"],
                "campaign": effective_campaign,
                "case_dir": case_dir_rel,
                "out_dir": out_dir_rel,
                "wave": wave_lbl,
                "z": float(z_entry["value"]) if z_entry and "value" in z_entry else None,
                "dl28": float(dl_entry["value"]) if dl_entry and "value" in dl_entry else None,
                "dim": meta.get("dimension"),
                "ext_model": model_cfg.get("source_extinction_model", "ccm89"),
                "is_wall": is_wall,
                "q_mode": q_mode,
                "spreading": spreading,
                "has_rs": has_rs,
                "free_nin": free_nin,
                "grid": grid,
                "bounds_str": " · ".join(bounds_parts),
                "workers": sampler.get("workers"),
                "ntemps": sampler.get("ntemps"),
                "run_length": sampler.get("run_length"),
                "total_rows": total_rows,
                "inc_rows": inc_rows,
                "exc_rows": exc_rows,
                "col_id": None,
                **res,
            }
            for col_id, _, _, _, _, fn in MATRIX_COLUMNS:
                if fn(rec):
                    rec["col_id"] = col_id
                    break
            records.append(rec)

    # Sanity check: ensure no completed.json in results/sycamore_* was missed.
    all_comp = sorted(
        str(p.parent.relative_to(_REPO_ROOT)).replace("\\", "/")
        for p in _RESULTS_DIR.glob("sycamore_*/*/*/completed.json")
    )
    uncovered = [c for c in all_comp if c not in covered_outs]
    if uncovered:
        print(f"WARNING: {len(uncovered)} completed.json not matched to tasks*.tsv:")
        for u in uncovered:
            print(f"  - {u}")

    return records


def _collect_reports() -> list[tuple[str, str, float]]:
    out = []
    for p in sorted(_REPORTS_DIR.glob("*.pdf")):
        if p.name.endswith("_updated.pdf"):
            continue
        size_bytes = p.stat().st_size
        upd = p.with_name(f"{p.stem}_updated.pdf")
        if upd.exists() and upd.stat().st_mtime > p.stat().st_mtime:
            size_bytes = upd.stat().st_size
        out.append((p.name, p.name, size_bytes / 1048576))
    legacy_dir = _RESULTS_DIR / "sycamore_3model_vegas208" / "analysis" / "reports"
    if legacy_dir.exists():
        for name in (
            "sycamore_powerlaw_report_with_breaks.pdf",
            "sycamore_wall_q1_report_with_breaks.pdf",
            "sycamore_wall_free_q_report_with_breaks.pdf",
        ):
            p = legacy_dir / name
            if p.exists():
                size_bytes = p.stat().st_size
                stem_base = name[: -len("_with_breaks.pdf")]
                sib = legacy_dir / f"{stem_base}.pdf"
                if sib.exists() and sib.stat().st_mtime > p.stat().st_mtime:
                    size_bytes = sib.stat().st_size
                out.append((name, _rel_link(p), size_bytes / 1048576))
    return out


def _status_badge(status: str, progress: str) -> str:
    cls = {
        "COMPLETE": "badge-done",
        "DONE_REMOTE": "badge-remote",
        "RUNNING": "badge-prog",
        "IN_PROGRESS": "badge-prog",
        "QUEUED": "badge-start",
        "PREFLIGHT_ONLY": "badge-start",
        "STOPPED": "badge-stop",
        "NOT_STARTED": "badge-wait",
    }.get(status, "badge-wait")
    txt = {
        "COMPLETE": "DONE",
        "DONE_REMOTE": "DONE (Sycamore)",
        "RUNNING": f"RUN {progress}",
        "IN_PROGRESS": progress,
        "QUEUED": "QUEUED",
        "PREFLIGHT_ONLY": "LOCAL ONLY",
        "STOPPED": progress,
        "NOT_STARTED": "WAIT",
    }.get(status, status)
    return f'<span class="badge {cls}">{html.escape(txt)}</span>'


def _physics_chips(r: dict, compact: bool = False) -> str:
    chips = []
    if r["spreading"]:
        chips.append(f'<span class="chip chip-spread" title="Lateral spreading ON">{"S" if compact else "Spread"}</span>')
    if r["free_nin"]:
        chips.append(f'<span class="chip chip-nin" title="Free wall floor density n_inside">{"F" if compact else "Free n_in"}</span>')
    if r["has_rs"]:
        chips.append('<span class="chip chip-rs" title="Reverse shock ON (all data included)">RS</span>')
    if not compact and r["ext_model"] == "trotter2011":
        chips.append('<span class="chip chip-ext">Trotter</span>')
    if not compact and "free" in r["q_mode"]:
        chips.append(f'<span class="chip chip-q">{html.escape(r["q_mode"])}</span>')
    return "".join(chips)


def _render_html(records: list[dict], reports: list[tuple[str, str, float]]) -> str:
    now_str = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    orig_set = set(MAIN_11_GRBS)
    orig_rank = {ev: i for i, ev in enumerate(MAIN_11_GRBS)}
    events = sorted(
        {r["event"] for r in records},
        key=lambda ev: (0 if ev in orig_set else 1, orig_rank.get(ev, 999), ev),
    )
    by_ev: dict[str, list[dict]] = {ev: [] for ev in events}
    for r in records:
        by_ev[r["event"]].append(r)

    n_total = len(records)
    n_done = sum(1 for r in records if r["status"] == "COMPLETE")
    n_done_remote = sum(1 for r in records if r["status"] == "DONE_REMOTE")
    n_running = sum(1 for r in records if r["status"] == "RUNNING")
    n_queued = sum(1 for r in records if r["status"] == "QUEUED")
    n_stopped = sum(1 for r in records if r["status"] == "STOPPED")
    n_wait = sum(1 for r in records if r["status"] == "NOT_STARTED")
    n_ns_active = [r for r in records if r["campaign"] in ACTIVE_NS_CAMPAIGNS and r["status"] != "STOPPED"]
    n_ns_done = sum(1 for r in n_ns_active if r["status"] in ("COMPLETE", "DONE_REMOTE"))
    n_ns_run = sum(1 for r in n_ns_active if r["status"] == "RUNNING")
    n_ns_total = len(n_ns_active)

    # Group header cells
    group_counts = []
    for gid, glabel, gcol in GROUP_META:
        cols = [c for c in MATRIX_COLUMNS if c[3] == gid]
        extra_cls = " col-extra" if gid == "extra" else ""
        group_counts.append(
            f'<th colspan="{len(cols)}" class="grp-hdr{extra_cls}" style="--grp:{gcol}">{html.escape(glabel)}</th>'
        )
    col_headers = []
    for col_id, label, short_label, gid, is_extra, _ in MATRIX_COLUMNS:
        extra_cls = " col-extra" if is_extra else ""
        col_headers.append(f'<th class="col-hdr{extra_cls}" title="{html.escape(label)}">{html.escape(short_label)}</th>')

    # Matrix body rows (Main 11 bursts first, then separator, then additional 4 bursts)
    matrix_rows = []
    inserted_sep = False
    total_cols = 1 + len(MATRIX_COLUMNS)
    for ev in events:
        if not inserted_sep and ev not in orig_set:
            matrix_rows.append(
                f'<tr class="mtx-sep"><td colspan="{total_cols}">Additional 4 bursts (outside main 11-burst wall set)</td></tr>'
            )
            inserted_sep = True
        ev_recs = by_ev[ev]
        by_col = {r["col_id"]: r for r in ev_recs if r["col_id"]}
        ev_done = sum(1 for r in ev_recs if r["status"] in ("COMPLETE", "DONE_REMOTE"))
        ev_tot = len(ev_recs)
        z_val = next((r["z"] for r in ev_recs if r["z"] is not None), None)
        statuses = " ".join(sorted({r["status"].lower() for r in ev_recs}))
        has_rs = "1" if any(r["has_rs"] for r in ev_recs) else "0"
        has_pl = "1" if any(not r["is_wall"] for r in ev_recs) else "0"
        has_fq = "1" if any("free" in r["q_mode"] for r in ev_recs) else "0"
        has_wq1 = "1" if any(r["is_wall"] and "fixed" in r["q_mode"] for r in ev_recs) else "0"
        has_latest = "1" if any(r["col_id"] in LATEST_COL_IDS for r in ev_recs) else "0"
        has_ns = "1" if any(r["campaign"] in ACTIVE_NS_CAMPAIGNS for r in ev_recs) else "0"

        orig_tag = ' <span class="chip chip-orig">Main</span>' if ev in orig_set else ""
        cells = [
            f'<td class="ev-cell"><a href="#grb-{ev}">GRB {ev}</a>{orig_tag}'
            f'<div class="ev-sub">z={_fmt_num(z_val, ".3f")} · {ev_done}/{ev_tot}</div></td>'
        ]
        for col_id, label, _, gid, is_extra, _ in MATRIX_COLUMNS:
            extra_cls = " col-extra" if is_extra else ""
            r = by_col.get(col_id)
            if r is None:
                cells.append(f'<td class="mtx-empty{extra_cls}">—</td>')
                continue
            st_cls = {
                "COMPLETE": "cell-done",
                "DONE_REMOTE": "cell-remote",
                "RUNNING": "cell-prog",
                "IN_PROGRESS": "cell-prog",
                "QUEUED": "cell-start",
                "PREFLIGHT_ONLY": "cell-start",
                "STOPPED": "cell-stop",
                "NOT_STARTED": "cell-wait",
            }.get(r["status"], "cell-wait")
            if r["status"] == "COMPLETE":
                top = "DONE"
                mid = f'nmap {_fmt_num(r["nmap"], ".1f")}' if r["nmap"] is not None else "complete"
            elif r["status"] == "DONE_REMOTE":
                top = "DONE"
                mid = "on Sycamore"
            elif r["status"] == "RUNNING":
                top = html.escape(r["progress"])
                mid = "running"
            elif r["status"] == "IN_PROGRESS":
                top = html.escape(r["progress"])
                mid = "running/ckpt"
            elif r["status"] == "QUEUED":
                top = "QUEUED"
                mid = html.escape(r["wave"] or "queued")
            elif r["status"] == "STOPPED":
                top = "STOP"
                if r["progress"].startswith("STOP "):
                    mid = html.escape(r["progress"][5:])
                else:
                    mid = "cancelled"
            elif r["status"] == "PREFLIGHT_ONLY":
                top = "NO DATA"
                mid = "preflight only"
            else:
                top = "WAIT"
                mid = html.escape(r["wave"] or "queued")
            tip_parts = [f"GRB {ev}", f"{r['campaign']}/{r['variant']}", r["status"], r["progress"], f"grid {r['grid']}"]
            if r.get("status_note"):
                tip_parts.append(r["status_note"])
            if r["mtime"]:
                tip_parts.append(r["mtime"])
            tip = " | ".join(tip_parts)
            cells.append(
                f'<td class="mtx-cell {st_cls}{extra_cls}" data-status="{r["status"].lower()}" '
                f'title="{html.escape(tip)}" onclick="jumpTo(\'grb-{ev}\')">'
                f'<div class="ct">{top}</div>'
                f'<div class="cm">{mid}</div>'
                f'<div class="cc">{_physics_chips(r, compact=True)}</div>'
                f'</td>'
            )
        matrix_rows.append(
            f'<tr class="mtx-row" data-event="{ev.lower()}" data-statuses="{statuses}" '
            f'data-latest="{has_latest}" data-ns="{has_ns}" data-wq1="{has_wq1}" data-fq="{has_fq}" data-pl="{has_pl}" data-rs="{has_rs}">'
            + "".join(cells) + "</tr>"
        )

    # Detailed per-GRB cards
    cards = []
    camp_order = {
        "sycamore_wave_v2b_nospread_vegas208": 0,
        "sycamore_wave_v2_nospread_vegas208": 1,
        "sycamore_wave_v2_vegas208": 2,
        "sycamore_160131A_vegas208": 3,
        "sycamore_wall_rs_hires_vegas208": 4,
        "sycamore_reverse_shock_vegas208": 5,
        "sycamore_wall_hires_vegas208": 6,
        "sycamore_free_q_log_vegas208": 7,
        "sycamore_free_q_vegas208": 8,
        "sycamore_powerlaw_mb_vegas208": 9,
        "sycamore_3model_vegas208": 10,
        "sycamore_050525A_conv_vegas208": 11,
    }
    inserted_card_sep = False
    for ev in events:
        if not inserted_card_sep and ev not in orig_set:
            cards.append('<h2 class="section-sep">Additional 4 Bursts (outside main 11-burst wall set)</h2>')
            inserted_card_sep = True
        ev_recs = sorted(by_ev[ev], key=lambda r: (camp_order.get(r["campaign"], 99), r["variant"]))
        ev_done = sum(1 for r in ev_recs if r["status"] in ("COMPLETE", "DONE_REMOTE"))
        ev_prog = sum(1 for r in ev_recs if r["status"] in ("RUNNING", "IN_PROGRESS"))
        ev_tot = len(ev_recs)
        z_val = next((r["z"] for r in ev_recs if r["z"] is not None), None)
        dl_val = next((r["dl28"] for r in ev_recs if r["dl28"] is not None), None)
        max_rows = max((r["total_rows"] for r in ev_recs), default=0)
        any_exc = max((r["exc_rows"] for r in ev_recs), default=0)
        exc_badge = (
            f'<span class="meta-pill meta-warn">{any_exc} pts excluded in FS-only</span>'
            if any_exc > 0
            else '<span class="meta-pill meta-ok">All data included</span>'
        )
        statuses = " ".join(sorted({r["status"].lower() for r in ev_recs}))
        has_rs = "1" if any(r["has_rs"] for r in ev_recs) else "0"
        has_pl = "1" if any(not r["is_wall"] for r in ev_recs) else "0"
        has_fq = "1" if any("free" in r["q_mode"] for r in ev_recs) else "0"
        has_wq1 = "1" if any(r["is_wall"] and "fixed" in r["q_mode"] for r in ev_recs) else "0"
        has_latest = "1" if any(r["col_id"] in LATEST_COL_IDS for r in ev_recs) else "0"
        has_ns = "1" if any(r["campaign"] in ACTIVE_NS_CAMPAIGNS for r in ev_recs) else "0"

        trows = []
        for r in ev_recs:
            camp_short = r["campaign"].replace("sycamore_", "").replace("_vegas208", "")
            r_span = (
                f"{_fmt_num(r['r_min_pc'], '.2g')}–{_fmt_num(r['r_max_pc'], '.2g')} pc"
                if r["r_min_pc"] is not None and r["r_max_pc"] is not None
                else "—"
            )
            keff_txt = _fmt_num(r["k_eff"], ".2f")
            data_txt = f"{r['inc_rows']}/{r['total_rows']}"
            if r["exc_rows"] > 0:
                data_txt += f' <span class="muted">(-{r["exc_rows"]})</span>'
            links_html = " ".join(
                f'<a class="plink" href="{html.escape(url)}" target="_blank">{html.escape(lbl)}</a>'
                for lbl, url in r["links"].items()
            ) or '<span class="muted">—</span>'
            wave_tag = f' <span class="chip chip-wave">{html.escape(r["wave"])}</span>' if r["wave"] else ""
            row_latest = "1" if r["col_id"] in LATEST_COL_IDS else "0"
            is_ns_row = "1" if r["campaign"] in ACTIVE_NS_CAMPAIGNS else "0"
            note_bits = []
            if r.get("status_note"):
                note_bits.append(r["status_note"])
            if r["mtime"] and r["status"] in ("RUNNING", "IN_PROGRESS", "DONE_REMOTE", "STOPPED"):
                note_bits.append(r["mtime"])
            note_html = (
                f'<div class="muted-xs">{html.escape(" · ".join(note_bits))}</div>'
                if note_bits
                else ""
            )
            trows.append(
                f'<tr class="run-row" data-status="{r["status"].lower()}" '
                f'data-latest="{row_latest}" '
                f'data-ns="{is_ns_row}" '
                f'data-wq1="{"1" if r["is_wall"] and "fixed" in r["q_mode"] else "0"}" '
                f'data-fq="{"1" if "free" in r["q_mode"] else "0"}" '
                f'data-pl="{"1" if not r["is_wall"] else "0"}" '
                f'data-rs="{"1" if r["has_rs"] else "0"}">'
                f'<td><div class="run-var">{html.escape(r["variant"])}{wave_tag}</div>'
                f'<div class="run-camp">{html.escape(camp_short)} · dim={r["dim"] or "?"} · {r["workers"] or "?"}c</div></td>'
                f'<td>{_status_badge(r["status"], r["progress"])}{note_html}</td>'
                f'<td class="mono-sm">{html.escape(r["grid"])}</td>'
                f'<td>{_physics_chips(r, compact=False) or "<span class=muted>base</span>"}</td>'
                f'<td class="bounds-sm">{html.escape(r["bounds_str"])}</td>'
                f'<td class="mono-sm">{data_txt}</td>'
                f'<td class="mono-sm"><div>{_fmt_num(r["nmap"], ".2f")}</div>'
                f'<div class="muted-xs">med|r|={_fmt_num(r["med_resid"], ".2f")}σ</div></td>'
                f'<td class="mono-sm"><div>k<sub>eff</sub>={keff_txt}</div>'
                f'<div class="muted-xs">{r_span}</div></td>'
                f'<td class="mono-sm">{html.escape(r["best_summary"] or "—")}</td>'
                f'<td class="links-cell">{links_html}</td>'
                f'</tr>'
            )

        open_attr = " open"
        cards.append(
            f'<details class="grb-card" id="grb-{ev}"{open_attr} '
            f'data-event="{ev.lower()}" data-statuses="{statuses}" '
            f'data-latest="{has_latest}" data-ns="{has_ns}" data-wq1="{has_wq1}" data-fq="{has_fq}" data-pl="{has_pl}" data-rs="{has_rs}">'
            f'<summary>'
            f'<div class="card-title">GRB {ev}</div>'
            f'<div class="card-meta">'
            f'<span class="meta-pill">z = {_fmt_num(z_val, ".3f")}</span>'
            f'<span class="meta-pill">dL28 = {_fmt_num(dl_val, ".3f")}</span>'
            f'<span class="meta-pill">{max_rows} pts</span>'
            f'{exc_badge}'
            f'<span class="meta-pill meta-count">{ev_done}/{ev_tot} done'
            f'{f", {ev_prog} active" if ev_prog else ""}</span>'
            f'</div></summary>'
            f'<div class="table-wrap"><table class="run-table"><thead><tr>'
            f'<th>Variant / Campaign</th><th>Status</th><th>Grid (φ,θ,t)</th><th>Flags</th>'
            f'<th>Prior Bounds</th><th>Data</th><th>nmap / resid</th><th>k<sub>eff</sub> / Radii</th>'
            f'<th>Best-Fit CSM</th><th>Plots</th>'
            f'</tr></thead><tbody>' + "".join(trows) + '</tbody></table></div></details>'
        )

    report_links = "".join(
        f'<a class="rlink" href="{html.escape(url)}" target="_blank">{html.escape(name)} '
        f'<span class="muted">({mb:.1f} MB)</span></a>'
        for name, url, mb in reports
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>GRB Modeling Run Inventory — VegasAfterglow 2.0.8</title>
<style>
  :root {{
    --bg: #f8fafc; --panel: #ffffff; --text: #0f172a; --muted: #64748b;
    --border: #e2e8f0; --accent: #0f766e;
    --done-bg: #dcfce7; --done-fg: #166534; --done-bd: #86efac;
    --remote-bg: #ccfbf1; --remote-fg: #115e59; --remote-bd: #5eead4;
    --prog-bg: #fef3c7; --prog-fg: #92400e; --prog-bd: #fcd34d;
    --stop-bg: #ffe4e6; --stop-fg: #9f1239; --stop-bd: #fda4af;
    --wait-bg: #f1f5f9; --wait-fg: #475569; --wait-bd: #cbd5e1;
    --start-bg: #dbeafe; --start-fg: #1e40af; --start-bd: #93c5fd;
  }}
  * {{ box-sizing: border-box; }}
  body {{
    margin: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: var(--bg); color: var(--text); font-size: 13px; line-height: 1.4;
  }}
  .page {{ max-width: 1520px; margin: 0 auto; padding: 20px 24px 48px; }}
  header {{ display: flex; flex-wrap: wrap; justify-content: space-between; align-items: flex-end; gap: 12px; margin-bottom: 16px; }}
  h1 {{ margin: 0; font-size: 22px; font-weight: 700; letter-spacing: -0.02em; }}
  .subtitle {{ color: var(--muted); font-size: 12.5px; margin-top: 3px; }}
  .kpi-grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px; margin-bottom: 14px; }}
  .kpi {{ background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 12px 14px; }}
  .kpi-val {{ font-size: 24px; font-weight: 700; line-height: 1.1; }}
  .kpi-lbl {{ color: var(--muted); font-size: 11.5px; margin-top: 4px; text-transform: uppercase; letter-spacing: 0.04em; }}
  .kpi-done .kpi-val {{ color: var(--done-fg); }}
  .kpi-prog .kpi-val {{ color: var(--prog-fg); }}
  .kpi-wait .kpi-val {{ color: var(--wait-fg); }}
  .kpi-v2 .kpi-val {{ color: var(--accent); }}
  .panel {{ background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 14px 16px; margin-bottom: 16px; }}
  .panel h2 {{ margin: 0 0 10px; font-size: 14.5px; font-weight: 600; display: flex; justify-content: space-between; align-items: center; gap: 10px; }}
  .reports-bar {{ display: flex; flex-wrap: wrap; gap: 6px; }}
  .rlink {{
    display: inline-block; padding: 4px 9px; border-radius: 6px; font-size: 11.5px;
    background: #f1f5f9; border: 1px solid var(--border); color: #0f172a; text-decoration: none;
  }}
  .rlink:hover {{ background: #e2e8f0; }}
  .controls {{ display: flex; flex-wrap: wrap; gap: 8px; align-items: center; margin-bottom: 14px; }}
  .controls input[type="search"], .controls select {{
    padding: 6px 10px; border: 1px solid var(--border); border-radius: 7px; font-size: 12.5px; background: #fff;
  }}
  .btn {{
    padding: 6px 11px; border: 1px solid var(--border); border-radius: 7px; background: #fff;
    font-size: 12px; cursor: pointer; color: var(--text);
  }}
  .btn:hover {{ background: #f1f5f9; }}
  .btn.active {{ background: #0f172a; color: #fff; border-color: #0f172a; }}
  .table-wrap {{ overflow-x: auto; }}
  table.matrix {{ width: 100%; border-collapse: separate; border-spacing: 3px; font-size: 11px; }}
  table.matrix th.grp-hdr {{
    text-align: center; padding: 5px 6px; border-radius: 5px; font-size: 11px; font-weight: 600;
    color: #fff; background: var(--grp);
  }}
  table.matrix th.col-hdr {{
    padding: 5px 3px; font-size: 10.5px; font-weight: 600; color: #334155; text-align: center;
    background: #f8fafc; border-bottom: 2px solid var(--border); white-space: nowrap;
  }}
  table.matrix th.sticky {{ text-align: left; padding-left: 8px; }}
  td.ev-cell {{
    white-space: nowrap; padding: 4px 8px; font-weight: 600; background: #f8fafc; border-radius: 5px;
    border: 1px solid var(--border);
  }}
  td.ev-cell a {{ color: var(--text); text-decoration: none; }}
  td.ev-cell a:hover {{ color: var(--accent); text-decoration: underline; }}
  .ev-sub {{ font-weight: 400; font-size: 10px; color: var(--muted); }}
  td.mtx-empty {{ text-align: center; color: #cbd5e1; background: #f8fafc; border-radius: 5px; }}
  td.mtx-cell {{
    text-align: center; padding: 4px 3px; border-radius: 5px; cursor: pointer; border: 1px solid transparent;
    min-width: 68px; vertical-align: middle; transition: transform 0.08s;
  }}
  td.mtx-cell:hover {{ transform: translateY(-1px); box-shadow: 0 1px 4px rgba(15,23,42,0.12); }}
  .cell-done {{ background: var(--done-bg); color: var(--done-fg); border-color: var(--done-bd); }}
  .cell-remote {{ background: var(--remote-bg); color: var(--remote-fg); border-color: var(--remote-bd); }}
  .cell-prog {{ background: var(--prog-bg); color: var(--prog-fg); border-color: var(--prog-bd); }}
  .cell-stop {{ background: var(--stop-bg); color: var(--stop-fg); border-color: var(--stop-bd); }}
  .cell-start {{ background: var(--start-bg); color: var(--start-fg); border-color: var(--start-bd); }}
  .cell-wait {{ background: var(--wait-bg); color: var(--wait-fg); border-color: var(--wait-bd); }}
  .ct {{ font-weight: 700; font-size: 10px; }}
  .cm {{ font-size: 9.5px; opacity: 0.9; white-space: nowrap; }}
  .cc {{ display: flex; justify-content: center; gap: 2px; margin-top: 2px; flex-wrap: wrap; }}
  .chip {{
    display: inline-block; padding: 0px 4px; border-radius: 4px; font-size: 9px; font-weight: 600;
    line-height: 1.4; margin-right: 2px;
  }}
  .chip-spread {{ background: #dbeafe; color: #1d4ed8; }}
  .chip-nin {{ background: #ede9fe; color: #6d28d9; }}
  .chip-rs {{ background: #ffedd5; color: #c2410c; }}
  .chip-ext {{ background: #fef9c3; color: #854d0e; }}
  .chip-q {{ background: #f3e8ff; color: #7e22ce; }}
  .chip-wave {{ background: #e2e8f0; color: #334155; }}
  .chip-orig {{ background: #e0f2fe; color: #0369a1; font-size: 8.5px; vertical-align: middle; }}
  tr.mtx-sep td {{
    padding: 5px 8px; font-size: 10.5px; font-weight: 700; text-transform: uppercase;
    letter-spacing: 0.04em; color: #475569; background: #e2e8f0; border-radius: 4px;
  }}
  h2.section-sep {{
    margin: 20px 0 10px; font-size: 13px; font-weight: 700; text-transform: uppercase;
    letter-spacing: 0.04em; color: #475569; border-bottom: 2px solid var(--border); padding-bottom: 4px;
  }}
  .guide-grid {{
    display: grid; grid-template-columns: repeat(auto-fit, minmax(260px, 1fr)); gap: 10px; font-size: 11.5px;
  }}
  .guide-box {{
    border: 1px solid var(--border); border-left: 4px solid var(--grp, #64748b);
    border-radius: 6px; padding: 8px 11px; background: #f8fafc;
  }}
  .guide-box h3 {{ margin: 0 0 4px; font-size: 12px; font-weight: 700; color: var(--text); }}
  .guide-box ul {{ margin: 0; padding-left: 16px; }}
  .guide-box li {{ margin-bottom: 3px; color: #334155; }}
  .guide-note {{
    margin-top: 9px; padding: 7px 10px; border-radius: 6px; font-size: 11.5px;
    background: #eff6ff; border: 1px solid #bfdbfe; color: #1e3a8a;
  }}
  .col-extra {{ display: none; }}
  body.show-extra .col-extra {{ display: table-cell; }}
  .legend {{ display: flex; flex-wrap: wrap; gap: 12px; font-size: 11px; color: var(--muted); margin-top: 8px; }}
  details.grb-card {{
    background: var(--panel); border: 1px solid var(--border); border-radius: 10px;
    margin-bottom: 12px; overflow: hidden;
  }}
  details.grb-card.flash {{ box-shadow: 0 0 0 3px rgba(15,118,110,0.35); }}
  details.grb-card > summary {{
    list-style: none; cursor: pointer; padding: 10px 14px; background: #f8fafc;
    border-bottom: 1px solid var(--border); display: flex; flex-wrap: wrap;
    justify-content: space-between; align-items: center; gap: 8px;
  }}
  details.grb-card > summary::-webkit-details-marker {{ display: none; }}
  .card-title {{ font-size: 15px; font-weight: 700; }}
  .card-meta {{ display: flex; flex-wrap: wrap; gap: 6px; align-items: center; }}
  .meta-pill {{
    padding: 2px 8px; border-radius: 999px; font-size: 11px; background: #e2e8f0; color: #334155; font-weight: 500;
  }}
  .meta-warn {{ background: #fef3c7; color: #92400e; }}
  .meta-ok {{ background: #dcfce7; color: #166534; }}
  .meta-count {{ background: #0f172a; color: #fff; }}
  table.run-table {{ width: 100%; border-collapse: collapse; font-size: 11.5px; }}
  table.run-table th {{
    text-align: left; padding: 7px 8px; background: #fff; border-bottom: 1px solid var(--border);
    color: var(--muted); font-weight: 600; font-size: 10.5px; text-transform: uppercase; letter-spacing: 0.03em; white-space: nowrap;
  }}
  table.run-table td {{ padding: 6px 8px; border-bottom: 1px solid #f1f5f9; vertical-align: top; }}
  table.run-table tr:last-child td {{ border-bottom: none; }}
  .run-var {{ font-weight: 600; white-space: nowrap; }}
  .run-camp {{ font-size: 10.5px; color: var(--muted); white-space: nowrap; }}
  .badge {{ display: inline-block; padding: 2px 7px; border-radius: 999px; font-size: 10.5px; font-weight: 700; white-space: nowrap; }}
  .badge-done {{ background: var(--done-bg); color: var(--done-fg); }}
  .badge-remote {{ background: var(--remote-bg); color: var(--remote-fg); }}
  .badge-prog {{ background: var(--prog-bg); color: var(--prog-fg); }}
  .badge-stop {{ background: var(--stop-bg); color: var(--stop-fg); }}
  .badge-start {{ background: var(--start-bg); color: var(--start-fg); }}
  .badge-wait {{ background: var(--wait-bg); color: var(--wait-fg); }}
  .mono-sm {{ font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 10.8px; white-space: nowrap; }}
  .bounds-sm {{ font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 10px; color: #334155; max-width: 240px; }}
  .muted {{ color: var(--muted); }}
  .muted-xs {{ font-size: 10px; color: var(--muted); }}
  .links-cell {{ white-space: nowrap; }}
  .plink {{
    display: inline-block; padding: 1px 5px; margin: 0 2px 2px 0; border-radius: 4px;
    background: #eff6ff; color: #1d4ed8; text-decoration: none; font-size: 10.5px; border: 1px solid #bfdbfe;
  }}
  .plink:hover {{ background: #dbeafe; }}
  @media print {{
    body {{ background: #fff; font-size: 10px; }}
    .page {{ max-width: none; padding: 6px; }}
    .controls, .no-print {{ display: none !important; }}
    details.grb-card {{ break-inside: avoid; page-break-inside: avoid; border: 1px solid #94a3b8; }}
    .col-extra {{ display: table-cell; }}
  }}
</style>
</head>
<body>
<div class="page">
  <header>
    <div>
      <h1>GRB Modeling Run Inventory</h1>
      <div class="subtitle">VegasAfterglow 2.0.8 · Branch <code>codex/vegas208-wall-reproduction-20261201</code> · Sycamore snapshot {SYCAMORE_SNAPSHOT_TIME} · Generated {now_str}</div>
    </div>
    <div class="no-print">
      <button class="btn" onclick="window.print()">Print / Save PDF</button>
    </div>
  </header>

  <div class="kpi-grid">
    <div class="kpi"><div class="kpi-val">{len(events)}</div><div class="kpi-lbl">Total GRBs</div></div>
    <div class="kpi"><div class="kpi-val">{n_total}</div><div class="kpi-lbl">Unique Runs</div></div>
    <div class="kpi kpi-done"><div class="kpi-val">{n_done + n_done_remote}</div><div class="kpi-lbl">Complete ({n_done} local + {n_done_remote} Sycamore)</div></div>
    <div class="kpi kpi-prog"><div class="kpi-val">{n_running}</div><div class="kpi-lbl">Running Now (P1)</div></div>
    <div class="kpi"><div class="kpi-val" style="color:var(--start-fg)">{n_queued}</div><div class="kpi-lbl">Queued (P1 + Deferred fq)</div></div>
    <div class="kpi"><div class="kpi-val" style="color:var(--stop-fg)">{n_stopped}</div><div class="kpi-lbl">Stopped / Cancelled</div></div>
    <div class="kpi kpi-v2"><div class="kpi-val">{n_ns_done}/{n_ns_total}</div><div class="kpi-lbl">Active Wave v2/v2b · {n_ns_run} run</div></div>
  </div>

  <div class="panel">
    <h2>Existing PDF Reports</h2>
    <div class="reports-bar">{report_links}</div>
  </div>

  <div class="panel">
    <h2>Run Types &amp; Campaign Guide</h2>
    <div class="guide-grid">
      <div class="guide-box" style="--grp:#3b82f6">
        <h3>Baseline (3model &amp; PL MB)</h3>
        <ul>
          <li><b>PL</b> (<code>powerlaw</code>): Original power-law CSM (<i>n</i> = <i>n</i><sub>0,17</sub>(<i>r</i>/10<sup>17</sup>)<sup>&minus;<i>k</i></sup>), initial bounds (<i>n</i><sub>0,17</sub> &le; 10), <code>s</code> free or fixed, CCM89 dust.</li>
          <li><b>PL MB</b> (<code>powerlaw_mb</code>): Power-law CSM rerun with Meeting Book integration grids and expanded density/slope bounds for bursts missing or hitting limits.</li>
          <li><b>Wall</b> (<code>wall</code>): Original spherical wind-bubble conduction wall (<i>q</i> = 1 fixed, <i>n</i><sub>inside</sub> = 10<sup>&minus;4</sup><i>n</i><sub>bubble</sub>, CCM89, anchor 0.01 s).</li>
          <li><b>W-HR</b> (<code>wall_hires</code>): Fixed <i>q</i> = 1 spherical wall rerun with finer Meeting Book integration grids (8/10 bursts that improved with resolution).</li>
        </ul>
      </div>
      <div class="guide-box" style="--grp:#8b5cf6">
        <h3>Free-<i>q</i> Spheroidal Walls</h3>
        <ul>
          <li><b>fq-lin</b> (<code>wall_free_q</code>): Anisotropic spheroidal wall with <b>linear uniform prior</b> on axis ratio <i>q</i> = <i>R</i><sub>polar</sub>/<i>R</i><sub>eq</sub> (note: linear prior heavily favors <i>q</i> &gt; 1).</li>
          <li><b>fq-log</b> (<code>wall_free_q_log</code>): Same anisotropic wall, switched to a <b>log<sub>10</sub> uniform prior</b> on <i>q</i> &isin; [&minus;1, 1] (0.1 to 10) for unbiased prolate vs oblate comparison.</li>
        </ul>
      </div>
      <div class="guide-box" style="--grp:#059669">
        <h3>Latest Wave v2 / v2b</h3>
        <ul>
          <li><b>Wall v2b:</b> All <b>11 main fixed-<i>q</i>=1 walls</b> non-spreading with &omega;&le;1.0 in <code>wave_v2b_nospread</code>: <b>5/11 DONE (pulled locally)</b> (<code>140506A</code>, <code>160131A</code>, <code>130612A</code>, <code>050922C</code>, <code>131030A</code>) and <b>6/11 running</b> (3 on <code>small</code> 25c: <code>050525A</code>, <code>090618</code>, <code>080413B</code>; 3 on <code>batch</code> 50c: <code>111228A</code>, <code>221009A</code>, <code>080319B</code>).</li>
          <li><b>fq-log v2:</b> Log-uniform free-<i>q</i> non-spreading walls — 5 bursts in <code>wave_v2b_nospread</code> (&omega; &le; 1.0), plus completed non-spread <code>050922C</code> (<code>wave_v2</code>) and <code>160131A</code> (<code>sycamore_160131A</code>).</li>
          <li><b>W+RS v2b / PL+RS v2b:</b> Non-spreading reverse-shock runs for <b>080319B</b> (combined 2,549-row CSV) and <b>221009A</b> (3 <code>Spectral Index</code> rows excluded, 1,653/1,656). Other RS runs were flares and were cancelled.</li>
          <li><b>Updated bounds &amp; speedups:</b> <code>s = 4</code> fixed, log<sub>10</sub><i>R</i><sub>bubble</sub> &isin; [16, 20], log<sub>10</sub><i>n</i><sub>bubble</sub>/<i>n</i><sub>0,17</sub> &isin; [&minus;6, 15], &omega; &le; 1.0 in v2b, free <code>n_inside</code> (<code>F</code>) on 5 bursts, commit <code>2130687a</code> (RS guards + 2-call grid batching).</li>
          <li><b>Live status ({SYCAMORE_SNAPSHOT_TIME}):</b> <b>5 P1 walls DONE (pulled locally)</b> (<code>140506A</code>, <code>160131A</code>, <code>130612A</code>, <code>050922C</code>, <code>131030A</code>); <b>8 P1 running (300 CPUs: 6 walls + 2 RS)</b>; 2 P1 RS queued (<code>5677475_[1-2%1]</code>); all 5 free-<i>q</i> deferred in <code>(Dependency)</code> (<code>5683195</code>, <code>5683196</code>).</li>
        </ul>
      </div>
      <div class="guide-box" style="--grp:#64748b">
        <h3>Extra / Convergence (toggleable)</h3>
        <ul>
          <li><b>Trotter</b> (<code>wall_trotter_dust</code>): Spherical wall with Trotter (2011) empirical dust extinction instead of CCM89.</li>
          <li><b>t10</b> / <b>10k</b> (<code>sycamore_050525A_conv</code>): Convergence checks on 050525A using 10 temperatures or 10,000 production iterations.</li>
          <li><i>Note:</i> Matrix columns that held only legacy v1 reverse-shock runs or cancelled spreading runs are hidden for clarity; all historical runs remain in each burst&rsquo;s detail table below.</li>
        </ul>
      </div>
    </div>
    <div class="guide-note">
      <b>Note on &ldquo;DONE (Sycamore)&rdquo; (teal cells):</b> These {n_done_remote} runs are confirmed <b>complete on Sycamore</b> as of the {SYCAMORE_SNAPSHOT_TIME} snapshot, awaiting pull to this local folder (the 4 legacy <code>fq-lin</code> runs: 080319B, 090618, 140506A, 221009A). The 5 completed Wave v2b &omega;&le;1.0 walls (<code>140506A</code>, <code>160131A</code>, <code>130612A</code>, <code>050922C</code>, <code>131030A</code>) and earlier &omega;&le;0.5 walls (<code>080319B</code>, <code>160131A</code>, <code>140506A</code>) are all pulled locally. Rose cells (<b>STOP</b>) mark paused/cancelled runs.
    </div>
  </div>

  <div class="panel">
    <h2>
      <span>Coverage Matrix ({len(events)} GRBs × Campaigns)</span>
      <button class="btn no-print" id="toggleExtraBtn" onclick="toggleExtra()">Show extra cols (Trotter, t10, 10k)</button>
    </h2>
    <div class="table-wrap">
      <table class="matrix">
        <thead>
          <tr><th rowspan="2" class="col-hdr sticky">GRB</th>{"".join(group_counts)}</tr>
          <tr>{"".join(col_headers)}</tr>
        </thead>
        <tbody>{"".join(matrix_rows)}</tbody>
      </table>
    </div>
    <div class="legend">
      <span><span class="chip chip-spread">S</span> Lateral spreading ON</span>
      <span><span class="chip chip-nin">F</span> Free <code>n_inside</code> floor</span>
      <span><span class="chip chip-rs">RS</span> Reverse shock ON (all data included)</span>
      <span>Click any cell to jump to that burst's detailed table below.</span>
    </div>
  </div>

  <div class="controls no-print">
    <input type="search" id="searchBox" placeholder="Filter GRB (e.g. 111228A)..." oninput="applyFilters()">
    <select id="statusFilter" onchange="applyFilters()">
      <option value="all">Status: All</option>
      <option value="complete">Complete (Local)</option>
      <option value="done_remote">Complete (Sycamore — Not Pulled)</option>
      <option value="running">Running Now</option>
      <option value="queued">Queued</option>
      <option value="stopped">Stopped / Cancelled</option>
      <option value="not_started">Not Started</option>
    </select>
    <select id="groupFilter" onchange="applyFilters()">
      <option value="all">Group: All</option>
      <option value="latest">Latest Wave v2 / v2b</option>
      <option value="ns">Active Wave v2 / v2b Campaigns</option>
      <option value="wq1">Wall q=1</option>
      <option value="fq">Wall free-q</option>
      <option value="pl">Power-law</option>
      <option value="rs">Reverse Shock</option>
    </select>
    <button class="btn" onclick="setAllDetails(true)">Expand All</button>
    <button class="btn" onclick="setAllDetails(false)">Collapse All</button>
    <span class="muted" id="filterCount"></span>
  </div>

  <div id="cardsContainer">{"".join(cards)}</div>
</div>

<script>
function toggleExtra() {{
  document.body.classList.toggle("show-extra");
  const btn = document.getElementById("toggleExtraBtn");
  btn.textContent = document.body.classList.contains("show-extra")
    ? "Hide extra cols (Trotter, t10, 10k)"
    : "Show extra cols (Trotter, t10, 10k)";
}}
function jumpTo(id) {{
  const el = document.getElementById(id);
  if (!el) return;
  el.open = true;
  el.scrollIntoView({{ behavior: "smooth", block: "start" }});
  el.classList.add("flash");
  setTimeout(() => el.classList.remove("flash"), 1400);
}}
function setAllDetails(openState) {{
  document.querySelectorAll("details.grb-card").forEach(d => {{
    if (d.style.display !== "none") d.open = openState;
  }});
}}
function applyFilters() {{
  const q = document.getElementById("searchBox").value.trim().toLowerCase();
  const st = document.getElementById("statusFilter").value;
  const grp = document.getElementById("groupFilter").value;

  let visCards = 0, visRows = 0;
  document.querySelectorAll("tr.mtx-row").forEach(tr => {{
    const matchEv = !q || tr.dataset.event.includes(q);
    const matchSt = st === "all" || tr.dataset.statuses.includes(st);
    const matchGrp = grp === "all" || tr.dataset[grp] === "1";
    tr.style.display = (matchEv && matchSt && matchGrp) ? "" : "none";
  }});
  document.querySelectorAll("details.grb-card").forEach(card => {{
    const matchEv = !q || card.dataset.event.includes(q);
    let shownInCard = 0;
    card.querySelectorAll("tr.run-row").forEach(tr => {{
      const mSt = st === "all" || tr.dataset.status === st;
      const mGrp = grp === "all" || tr.dataset[grp] === "1";
      const show = matchEv && mSt && mGrp;
      tr.style.display = show ? "" : "none";
      if (show) {{ shownInCard++; visRows++; }}
    }});
    card.style.display = (matchEv && shownInCard > 0) ? "" : "none";
    if (matchEv && shownInCard > 0) visCards++;
  }});
  document.getElementById("filterCount").textContent = `Showing ${{visCards}} GRBs · ${{visRows}} runs`;
}}
applyFilters();
</script>
</body>
</html>
"""


def main() -> None:
    _REPORTS_DIR.mkdir(parents=True, exist_ok=True)
    records = _collect_runs()
    reports = _collect_reports()
    html_text = _render_html(records, reports)
    _OUT_HTML.write_text(html_text, encoding="utf-8", newline="\n")

    n_ev = len({r["event"] for r in records})
    n_done = sum(1 for r in records if r["status"] == "COMPLETE")
    n_done_remote = sum(1 for r in records if r["status"] == "DONE_REMOTE")
    n_running = sum(1 for r in records if r["status"] == "RUNNING")
    n_queued = sum(1 for r in records if r["status"] == "QUEUED")
    n_stopped = sum(1 for r in records if r["status"] == "STOPPED")
    n_preonly = sum(1 for r in records if r["status"] == "PREFLIGHT_ONLY")
    n_wait = sum(1 for r in records if r["status"] == "NOT_STARTED")
    print(f"WROTE {_OUT_HTML} ({_OUT_HTML.stat().st_size / 1024:.1f} KB)")
    print(
        f"GRBs: {n_ev} | Unique runs: {len(records)} | Complete local: {n_done} | "
        f"Done Sycamore: {n_done_remote} | Running: {n_running} | Queued: {n_queued} | "
        f"Stopped: {n_stopped} | Preflight only: {n_preonly} | Not started: {n_wait}"
    )
    print(f"Reports linked: {len(reports)}")


if __name__ == "__main__":
    main()
