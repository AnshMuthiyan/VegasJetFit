#!/usr/bin/env python3
"""Regenerate plots for affected completed Sycamore runs and record plot_issues.{json,txt} across all completed runs."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
import os
from pathlib import Path
import sys
import tomllib

import numpy as np

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

# Ensure astropy/synphot cache stays inside the workspace on Windows sandboxes.
_CACHE_HOME = _REPO_ROOT / ".cache" / "home"
if not _CACHE_HOME.exists():
    _CACHE_HOME.mkdir(parents=True, exist_ok=True)
os.environ.setdefault("HOME", str(_CACHE_HOME))
os.environ.setdefault("XDG_CACHE_HOME", str(_CACHE_HOME / ".cache"))

EXPLICIT_REMAKE_OUT_DIRS = {
    # All 15 runs flagged by best-fit radii() / nan_theta_cells scan
    "results/sycamore_160131A_vegas208/160131A/wall_rs",
    "results/sycamore_3model_vegas208/050525A/wall",
    "results/sycamore_3model_vegas208/111228A/wall",
    "results/sycamore_3model_vegas208/221009A/wall",
    "results/sycamore_3model_vegas208/111228A/wall_free_q_log",
    "results/sycamore_3model_vegas208/221009A/wall_free_q_log",
    "results/sycamore_reverse_shock_vegas208/131030A/wall_rs",
    "results/sycamore_reverse_shock_vegas208/160131A/powerlaw_rs",
    "results/sycamore_reverse_shock_vegas208/210905A/powerlaw_rs",
    "results/sycamore_wall_hires_vegas208/050525A/wall_hires",
    "results/sycamore_wall_hires_vegas208/111228A/wall_hires",
    "results/sycamore_wall_hires_vegas208/221009A/wall_hires",
    "results/sycamore_wall_rs_hires_vegas208/131030A/wall_rs_hires",
    "results/sycamore_wave_v2_vegas208/050525A/wall",
    "results/sycamore_wave_v2_vegas208/130612A/wall",
    # All 3 completed wave_v2_nospread runs
    "results/sycamore_wave_v2_nospread_vegas208/080319B/wall",
    "results/sycamore_wave_v2_nospread_vegas208/140506A/wall",
    "results/sycamore_wave_v2_nospread_vegas208/160131A/wall",
}


def _replot_worker(task: tuple[str, str, str, str]) -> dict:
    rel_out, case_dir_s, res_dir_s, plot_dir_s = task
    sys.path.insert(0, str(_REPO_ROOT))
    from campaigns.sycamore_3model_vegas208.plot_sycamore_case import plot_case

    try:
        summary = plot_case(Path(case_dir_s), Path(res_dir_s), Path(plot_dir_s), walker_profiles=0)
        return {
            "out_dir": rel_out,
            "mode": "replot",
            "ok": True,
            "r_min_pc": summary.get("model_mapped_radius_min_pc"),
            "r_max_pc": summary.get("model_mapped_radius_max_pc"),
            "radii_diag": summary.get("radii_diagnostics"),
            "issues_summary": summary.get("plot_issues_summary"),
        }
    except Exception as exc:
        return {
            "out_dir": rel_out,
            "mode": "replot",
            "ok": False,
            "error": f"{type(exc).__name__}: {exc}",
        }


def _audit_clean_worker(task: tuple[str, str, str, str]) -> dict:
    rel_out, case_dir_s, res_dir_s, plot_dir_s = task
    sys.path.insert(0, str(_REPO_ROOT))
    from campaigns.sycamore_3model_vegas208.plot_sycamore_case import PlotIssueCollector, plot_case
    from jetfit.ampy import Ampy
    from jetfit.mcmc.parameters import Parameters
    from jetfit.models.powerlawVegas import powerlawVegasModel

    case_dir = Path(case_dir_s)
    res_dir = Path(res_dir_s)
    plot_dir = Path(plot_dir_s)
    cj = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
    event = cj["event"]
    variant = cj["variant"]
    issues = PlotIssueCollector(event, variant)
    radii_diag = None
    needs_full_replot = False

    with issues.stage("audit_radii"):
        params = Parameters.from_toml(tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8")))
        with np.load(res_dir / "chain.npz", allow_pickle=False) as ch:
            chain = np.asarray(ch["chain"], dtype=float)
            lnprob = np.asarray(ch["lnprob"], dtype=float)
        if chain.ndim == 4:
            chain = chain[:, 0, :, :]
        if lnprob.ndim == 3:
            lnprob = lnprob[:, 0, :]
        late = max(0, len(chain) // 2)
        lc, lp = chain[late:], lnprob[late:]
        bi = np.unravel_index(np.nanargmax(lp), lp.shape)
        best = params.samples_to_dict(lc[bi])
        mkw = (
            {"request_anchor_seconds": cj["anchor_seconds"]}
            if cj["model_name"] == "StructuredSpheroidShellVegasDylanSpectrumModel"
            and cj.get("anchor_seconds") is not None
            else {}
        )
        ampy = Ampy(
            case_dir / "obs.csv",
            params,
            model_kw=mkw,
            bandpass_integration=cj.get("bandpass_integration", "none"),
        )
        obs = ampy.obs.as_arrays
        ot = obs.times[np.isfinite(obs.times) & (obs.times > 0)]
        mt = np.geomspace(float(ot.min()), float(ot.max()), 180)
        ag = ampy.mcmc.models.afg_model(**best["model"], **ampy.mcmc.models.afg_kw)
        r_new, radii_diag = powerlawVegasModel.radii(ag, mt, return_diagnostics=True)
        r_new = np.asarray(r_new, dtype=float)
        v_new = np.isfinite(r_new) & (r_new > 0.0)
        diag_path = plot_dir / "fit_diagnostics.json"
        if diag_path.exists():
            old_diag = json.loads(diag_path.read_text(encoding="utf-8"))
            old_r_min = old_diag.get("model_mapped_radius_min_pc")
            old_r_max = old_diag.get("model_mapped_radius_max_pc")
            new_r_min = float(r_new[v_new].min() / 3.085677581491367e18) if v_new.any() else None
            new_r_max = float(r_new[v_new].max() / 3.085677581491367e18) if v_new.any() else None
            if old_r_min is None or old_r_max is None or new_r_min is None or new_r_max is None:
                needs_full_replot = True
            elif (
                abs(new_r_min - float(old_r_min)) / max(1e-30, abs(new_r_min)) > 0.01
                or abs(new_r_max - float(old_r_max)) / max(1e-30, abs(new_r_max)) > 0.01
            ):
                needs_full_replot = True
        else:
            needs_full_replot = True

        if (
            radii_diag.get("theta0_had_nan")
            or int(radii_diag.get("nan_theta_cells", 0)) > 0
            or int(radii_diag.get("finite_interpolated_points", 0)) < int(radii_diag.get("requested_points", 0))
        ):
            needs_full_replot = True

    if issues.issues:
        needs_full_replot = True

    if needs_full_replot:
        return _replot_worker(task)

    payload = issues.save(plot_dir, radii_diagnostics=radii_diag)
    diag_path = plot_dir / "fit_diagnostics.json"
    if diag_path.exists():
        diag = json.loads(diag_path.read_text(encoding="utf-8"))
        diag["radii_diagnostics"] = radii_diag
        diag["plot_issues_summary"] = {
            "status": payload["status"],
            "error_count": payload["error_count"],
            "warning_count": payload["warning_count"],
            "total_occurrences": payload["total_occurrences"],
        }
        with diag_path.open("w", encoding="utf-8", newline="\n") as handle:
            json.dump(diag, handle, indent=2)
            handle.write("\n")
    return {
        "out_dir": rel_out,
        "mode": "audit",
        "ok": True,
        "r_min_pc": diag.get("model_mapped_radius_min_pc") if diag_path.exists() else None,
        "r_max_pc": diag.get("model_mapped_radius_max_pc") if diag_path.exists() else None,
        "radii_diag": radii_diag,
        "issues_summary": {
            "status": payload["status"],
            "error_count": payload["error_count"],
            "warning_count": payload["warning_count"],
            "total_occurrences": payload["total_occurrences"],
        },
    }


def _bestfit_worker(task: tuple[str, str, str, str]) -> dict:
    rel_out, case_dir_s, res_dir_s, plot_dir_s = task
    sys.path.insert(0, str(_REPO_ROOT))
    from campaigns.sycamore_3model_vegas208.plot_sycamore_case import plot_case_from_best_fit

    try:
        summary = plot_case_from_best_fit(Path(case_dir_s), Path(res_dir_s), Path(plot_dir_s))
        return {
            "out_dir": rel_out,
            "mode": "bestfit",
            "ok": True,
            "included_points": summary.get("included_points"),
            "r_min_pc": summary.get("model_mapped_radius_min_pc"),
            "r_max_pc": summary.get("model_mapped_radius_max_pc"),
            "radii_diag": summary.get("radii_diagnostics"),
            "issues_summary": summary.get("plot_issues_summary"),
        }
    except Exception as exc:
        return {
            "out_dir": rel_out,
            "mode": "bestfit",
            "ok": False,
            "error": f"{type(exc).__name__}: {exc}",
        }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, help="Parallel worker processes (default: 4).")
    parser.add_argument("--all-replot", action="store_true", help="Force full plot_case() on every completed run.")
    parser.add_argument(
        "--changed-and-bestfit",
        action="store_true",
        help="Replot all completed chain.npz runs with changed/deduplicated CSVs or stale plots, plus best_fit.json-only runs.",
    )
    args = parser.parse_args()

    from campaigns.sycamore_3model_vegas208.build_burst_inventory_html import _collect_runs

    runs = [r for r in _collect_runs() if r["status"] == "COMPLETE"]
    replot_tasks = []
    bestfit_tasks = []
    audit_tasks = []
    changed_events = {"111228A", "160131A", "220101A", "221009A"}
    plotter_mtime = (_REPO_ROOT / "campaigns/sycamore_3model_vegas208/plot_sycamore_case.py").stat().st_mtime

    for r in runs:
        rel_out = r["out_dir"].replace("\\", "/")
        case_dir = _REPO_ROOT / r["case_dir"]
        res_dir = _REPO_ROOT / rel_out
        plot_dir = res_dir / "plots"
        if not (case_dir / "case.json").exists():
            print(f"SKIP {rel_out} (missing case.json)", flush=True)
            continue

        task = (rel_out, str(case_dir), str(res_dir), str(plot_dir))
        if not (res_dir / "chain.npz").exists():
            if (res_dir / "best_fit.json").exists():
                bestfit_tasks.append(task)
            else:
                print(f"SKIP {rel_out} (missing chain.npz and best_fit.json)", flush=True)
            continue

        diag_path = plot_dir / "fit_diagnostics.json"
        if args.changed_and_bestfit:
            obs_mtime = (case_dir / "obs.csv").stat().st_mtime if (case_dir / "obs.csv").exists() else 0.0
            diag_mtime = diag_path.stat().st_mtime if diag_path.exists() else 0.0
            if (
                r["event"] in changed_events
                or not diag_path.exists()
                or diag_mtime < obs_mtime
            ):
                replot_tasks.append(task)
            continue

        force_replot = args.all_replot or (rel_out in EXPLICIT_REMAKE_OUT_DIRS) or bool(r.get("has_rs"))
        if not force_replot and diag_path.exists():
            diag = json.loads(diag_path.read_text(encoding="utf-8"))
            w_count = ((diag.get("effective_k_over_light_curve") or {}).get("walkers") or {}).get("count", 0)
            if (
                w_count < 100
                or diag.get("model_mapped_radius_max_pc") is None
                or diag.get("model_mapped_radius_min_pc") is None
            ):
                force_replot = True
        else:
            force_replot = True

        if force_replot:
            replot_tasks.append(task)
        else:
            audit_tasks.append(task)

    print(
        f"Completed runs: {len(runs)} | Full replot queue: {len(replot_tasks)} | "
        f"Best-fit replot queue: {len(bestfit_tasks)} | Audit queue: {len(audit_tasks)}",
        flush=True,
    )

    results = []
    ctx = mp.get_context("spawn")
    with ProcessPoolExecutor(max_workers=max(1, args.workers), mp_context=ctx) as pool:
        for idx, res in enumerate(pool.map(_replot_worker, replot_tasks), 1):
            results.append(res)
            if res["ok"]:
                isum = res.get("issues_summary") or {}
                rdiag = res.get("radii_diag") or {}
                print(
                    f"[REPLOT {idx:2d}/{len(replot_tasks)}] {res['out_dir']:62s} "
                    f"fin={rdiag.get('finite_interpolated_points')}/{rdiag.get('requested_points')} "
                    f"th={rdiag.get('selected_theta_index')} nan_th={rdiag.get('nan_theta_cells')} "
                    f"issues={isum.get('error_count', 0)}E/{isum.get('warning_count', 0)}W",
                    flush=True,
                )
            else:
                print(f"[REPLOT {idx:2d}/{len(replot_tasks)}] FAILED {res['out_dir']}: {res['error']}", flush=True)

        for idx, res in enumerate(pool.map(_bestfit_worker, bestfit_tasks), 1):
            results.append(res)
            if res["ok"]:
                isum = res.get("issues_summary") or {}
                rdiag = res.get("radii_diag") or {}
                print(
                    f"[BESTFIT {idx:2d}/{len(bestfit_tasks)}] {res['out_dir']:61s} "
                    f"n_pts={res.get('included_points')} "
                    f"fin={rdiag.get('finite_interpolated_points')}/{rdiag.get('requested_points')} "
                    f"issues={isum.get('error_count', 0)}E/{isum.get('warning_count', 0)}W",
                    flush=True,
                )
            else:
                print(f"[BESTFIT {idx:2d}/{len(bestfit_tasks)}] FAILED {res['out_dir']}: {res['error']}", flush=True)

        for idx, res in enumerate(pool.map(_audit_clean_worker, audit_tasks), 1):
            results.append(res)
            if res["ok"]:
                isum = res.get("issues_summary") or {}
                rdiag = res.get("radii_diag") or {}
                tag = "AUDIT->REPLOT" if res["mode"] == "replot" else "AUDIT"
                print(
                    f"[{tag:13s} {idx:2d}/{len(audit_tasks)}] {res['out_dir']:58s} "
                    f"fin={rdiag.get('finite_interpolated_points')}/{rdiag.get('requested_points')} "
                    f"issues={isum.get('error_count', 0)}E/{isum.get('warning_count', 0)}W",
                    flush=True,
                )
            else:
                print(f"[AUDIT  {idx:2d}/{len(audit_tasks)}] FAILED {res['out_dir']}: {res['error']}", flush=True)

    # Final verification across all completed runs
    failed = [x for x in results if not x["ok"]]
    with_err = [x for x in results if x["ok"] and (x.get("issues_summary") or {}).get("error_count", 0) > 0]
    with_warn = [x for x in results if x["ok"] and (x.get("issues_summary") or {}).get("warning_count", 0) > 0]
    incomplete_r = [
        x for x in results
        if x["ok"]
        and (x.get("radii_diag") or {}).get("finite_interpolated_points", 0)
        < (x.get("radii_diag") or {}).get("requested_points", 180)
    ]
    missing_issue_files = []
    for r in runs:
        pdir = _REPO_ROOT / r["out_dir"] / "plots"
        if not ((pdir / "plot_issues.json").is_file() and (pdir / "plot_issues.txt").is_file()):
            missing_issue_files.append(r["out_dir"])

    print("\n=== SUMMARY ===")
    print(
        f"Processed: {len(results)}/{len(runs)} | Replot ok: {sum(1 for x in results if x['ok'] and x['mode']=='replot')} | "
        f"Best-fit ok: {sum(1 for x in results if x['ok'] and x['mode']=='bestfit')} | "
        f"Audit ok: {sum(1 for x in results if x['ok'] and x['mode']=='audit')}"
    )
    print(f"Failed workers: {len(failed)} | Runs with ERRORs: {len(with_err)} | Runs with WARNINGs: {len(with_warn)}")
    print(f"Incomplete best-fit radii (<180/180): {len(incomplete_r)} | Missing plot_issues files: {len(missing_issue_files)}")
    for x in failed:
        print("  FAILED:", x["out_dir"], x.get("error"))
    for x in incomplete_r:
        print("  INCOMPLETE_R:", x["out_dir"], x.get("radii_diag"))
    for m in missing_issue_files:
        print("  MISSING_ISSUES:", m)
    return 0 if not failed and not missing_issue_files else 1


if __name__ == "__main__":
    raise SystemExit(main())
