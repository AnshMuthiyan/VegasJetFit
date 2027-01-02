#!/usr/bin/env python3
"""Generate post-fit diagnostics, light curves, walker density/effective-k plots, and corner plots for Sycamore runs."""

from __future__ import annotations

import argparse
from contextlib import contextmanager, redirect_stderr
import csv
from datetime import UTC, datetime
import hashlib
import io
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import tomllib
import traceback
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

_REPO_ROOT = str(Path(__file__).resolve().parents[2])
if not sys.path or sys.path[0] != _REPO_ROOT:
    sys.path.insert(0, _REPO_ROOT)

import VegasAfterglow
import VegasAfterglow.VegasAfterglowC as native
from jetfit.ampy import Ampy
from jetfit.mcmc.parameters import Parameters
from jetfit.models.powerlawVegas import powerlawVegasModel
from scripts.plot.base import OPTION_MAP


PARAMETER_LABELS = {
    "ebv_source_frame": r"$E(B-V)_{\rm host}$",
    "rv_milky_way": r"$\log_{10}(R_{V,{\rm MW}})$",
    "av_source_frame": r"$A_{V,{\rm host}}$",
    "c2": r"$c_2$",
    "c4": r"$c_4$",
    "delta_c2_c1": r"$\delta_{c_2,c_1}$",
    "delta_c1": r"$\delta_{c_1}$",
    "delta_c2_rv": r"$\delta_{c_2,R_V}$",
    "delta_rv": r"$\delta_{R_V}$",
    "delta_c2_bh": r"$\delta_{c_2,b_h}$",
    "delta_bh": r"$\delta_{b_h}$",
    "delta_x0": r"$\delta_{x_0}$",
    "delta_gamma": r"$\delta_\gamma$",
    "nhi_host": r"$\log_{10}(N_{\rm HI,host}/{\rm cm}^{-2})$",
    "slop": r"$\sigma_{\rm slop}$",
    "jet_duration": r"$\log_{10}(T_{\rm dur}/{\rm s})$",
    "reverse_eps_e": r"$\log_{10}(\epsilon_{e,r})$",
    "reverse_eps_b": r"$\log_{10}(\epsilon_{B,r})$",
    "reverse_p": r"$p_r$",
    "n_inside": r"$\log_{10}(n_{\rm inside}/{\rm cm}^{-3})$",
}
TROTTER_CORNER_NAMES = ("av_source_frame", "c2", "c4")
SYCAMORE_CORE_NAMES = (
    "E_j_core_52", "Gamma_0_core_avg", "eps_e", "eps_b", "p",
    "theta_c", "theta_v", "s", "R_bubble", "q", "n_bubble", "n_inside", "omega", "n017", "k",
    "jet_duration", "reverse_eps_e", "reverse_eps_b", "reverse_p",
)


def _param_label(name: str, scale_map: dict[str, str], base_labels: dict[str, str] | None = None) -> str:
    if name == "q":
        return r"$q$" if scale_map.get("q") == "linear" else r"$\log_{10}(q)$"
    if name in PARAMETER_LABELS:
        return PARAMETER_LABELS[name]
    if base_labels and name in base_labels:
        return base_labels[name]
    return name


def _resolve_case_dir(event: str, variant: str) -> Path:
    repo = Path(_REPO_ROOT)
    if variant == "powerlaw_mb":
        return repo / "campaigns" / "sycamore_powerlaw_mb_vegas208" / "cases" / event / "powerlaw_mb"
    if variant == "wall_hires":
        return repo / "campaigns" / "sycamore_wall_hires_vegas208" / "cases" / event / "wall_hires"
    if variant in ("powerlaw_rs", "wall_rs"):
        return repo / "campaigns" / "sycamore_reverse_shock_vegas208" / "cases" / event / variant
    if variant == "wall_rs_hires":
        return repo / "campaigns" / "sycamore_wall_rs_hires_vegas208" / "cases" / event / "wall_rs_hires"
    if variant == "wall_free_q":
        return repo / "campaigns" / "sycamore_free_q_vegas208" / "cases" / event / "wall_free_q"
    if variant == "wall_free_q_log":
        return repo / "campaigns" / "sycamore_free_q_log_vegas208" / "cases" / event / "wall_free_q_log"
    if variant in ("wall_t10", "wall_prod10k"):
        return repo / "campaigns" / "sycamore_050525A_conv_vegas208" / "cases" / event / variant
    return repo / "campaigns" / "sycamore_3model_vegas208" / "cases" / event / variant


def _medium_label_for(variant: str) -> str:
    return {
        "powerlaw": "power-law CSM (CCM89)",
        "powerlaw_mb": "power-law CSM (Meeting Book, CCM89)",
        "powerlaw_rs": "power-law CSM + reverse shock (s = 4, CCM89)",
        "wall": "spherical wall (CCM89)",
        "wall_hires": "spherical wall (q = 1, s = 4, high-res, CCM89)",
        "wall_rs": "spherical wall + reverse shock (q = 1, s = 4, CCM89)",
        "wall_rs_hires": "spherical wall + reverse shock (q = 1, s = 4, high-res, CCM89)",
        "wall_trotter_dust": "spherical wall (Trotter dust)",
        "wall_free_q": "spheroidal wall (free q, CCM89)",
        "wall_free_q_log": "spheroidal wall (free log10 q, CCM89)",
        "wall_t10": "spherical wall (q = 1, 10 temps, CCM89)",
        "wall_prod10k": "spherical wall (q = 1, 10k prod, CCM89)",
    }.get(variant, f"spherical wall ({variant})")


_GRID_IDX_RE = re.compile(r"at \(i=\d+,\s*j=\d+\)")


class PlotIssueCollector:
    """Capture Python warnings, native C/C++ stderr warnings, and stage errors during plotting."""

    def __init__(self, event: str, variant: str):
        self.event = str(event)
        self.variant = str(variant)
        self.issues: list[dict] = []

    def add(
        self,
        severity: str,
        stage: str,
        code: str,
        message: str,
        count: int = 1,
        details: str | None = None,
    ) -> None:
        sev = str(severity).upper()
        if sev not in ("ERROR", "WARNING"):
            sev = "WARNING"
        self.issues.append({
            "severity": sev,
            "stage": str(stage),
            "code": str(code),
            "message": str(message).strip(),
            "count": int(max(1, count)),
            "details": str(details).strip() if details else None,
        })

    def _record_py_warnings(self, stage: str, caught: list[warnings.WarningMessage]) -> None:
        grouped: dict[tuple[str, str], dict] = {}
        for w in caught:
            if issubclass(w.category, DeprecationWarning):
                continue
            code = w.category.__name__
            msg = str(w.message).strip()
            key = (code, msg)
            entry = grouped.get(key)
            if entry is None:
                loc = f"{Path(w.filename).name}:{w.lineno}" if w.filename else ""
                grouped[key] = {"count": 1, "loc": loc}
            else:
                entry["count"] += 1
        for (code, msg), info in grouped.items():
            self.add(
                "WARNING",
                stage,
                code,
                msg,
                count=info["count"],
                details=f"first seen at {info['loc']}" if info["loc"] else None,
            )

    def _record_stderr_text(self, stage: str, text: str) -> None:
        if not text:
            return
        grouped: dict[str, dict] = {}
        for raw_line in text.splitlines():
            line = raw_line.strip()
            if not line:
                continue
            norm = _GRID_IDX_RE.sub("at (i=*, j=*)", line)
            entry = grouped.get(norm)
            if entry is None:
                grouped[norm] = {"count": 1, "samples": [line]}
            else:
                entry["count"] += 1
                if len(entry["samples"]) < 5 and line not in entry["samples"]:
                    entry["samples"].append(line)
        for norm, info in grouped.items():
            low = norm.lower()
            sev = "ERROR" if ("traceback" in low or "error:" in low or "exception:" in low) else "WARNING"
            code = "NativeWarning" if "reverse shock ode" in low or norm.startswith("Warning:") else "StderrOutput"
            samples = "\n".join(info["samples"]) if info["count"] > 1 else None
            self.add(sev, stage, code, norm, count=info["count"], details=samples)

    @contextmanager
    def stage(self, stage_name: str, fatal: bool = False, out_dir: Path | None = None, radii_diagnostics: dict | None = None):
        """Run one plotting stage while capturing Python warnings, FD-2 native stderr, and exceptions."""
        saved_fd: int | None = None
        tmp_path: Path | None = None
        fallback_buf: io.StringIO | None = None
        stderr_text = ""

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            try:
                sys.stderr.flush()
                # Native VegasAfterglow writes to FD 2 even when a batch
                # caller redirects Python's sys.stderr to a separate log.
                orig_fd = 2
                fd_handle, tmp_name = tempfile.mkstemp(prefix="vegas_plot_stderr_", suffix=".log")
                tmp_path = Path(tmp_name)
                try:
                    saved_fd = os.dup(orig_fd)
                    os.dup2(fd_handle, orig_fd)
                finally:
                    os.close(fd_handle)
            except (AttributeError, OSError, io.UnsupportedOperation, ValueError):
                saved_fd = None
                if tmp_path is not None:
                    tmp_path.unlink(missing_ok=True)
                    tmp_path = None
                fallback_buf = io.StringIO()

            raised: BaseException | None = None
            try:
                if fallback_buf is not None:
                    with redirect_stderr(fallback_buf):
                        yield
                else:
                    yield
            except Exception as exc:
                raised = exc
                self.add(
                    "ERROR",
                    stage_name,
                    type(exc).__name__,
                    str(exc),
                    count=1,
                    details=traceback.format_exc(),
                )
            finally:
                try:
                    sys.stderr.flush()
                except Exception:
                    pass
                if saved_fd is not None:
                    try:
                        os.dup2(saved_fd, 2)
                    finally:
                        os.close(saved_fd)
                    if tmp_path is not None and tmp_path.exists():
                        stderr_text = tmp_path.read_text(encoding="utf-8", errors="replace")
                        tmp_path.unlink(missing_ok=True)
                elif fallback_buf is not None:
                    stderr_text = fallback_buf.getvalue()

        self._record_py_warnings(stage_name, caught)
        self._record_stderr_text(stage_name, stderr_text)
        if raised is not None and fatal:
            if out_dir is not None:
                self.save(out_dir, radii_diagnostics=radii_diagnostics)
            raise raised

    def summary(self) -> dict:
        err_n = sum(1 for item in self.issues if item["severity"] == "ERROR")
        warn_n = sum(1 for item in self.issues if item["severity"] == "WARNING")
        if err_n > 0:
            status = "errors"
        elif warn_n > 0:
            status = "warnings"
        else:
            status = "ok"
        return {
            "status": status,
            "error_count": err_n,
            "warning_count": warn_n,
            "total_occurrences": int(sum(item["count"] for item in self.issues)),
        }

    def save(self, out_dir: Path, radii_diagnostics: dict | None = None) -> dict:
        out_dir.mkdir(parents=True, exist_ok=True)
        summ = self.summary()
        payload = {
            "event": self.event,
            "variant": self.variant,
            "generated_utc": datetime.now(UTC).isoformat(),
            **summ,
            "radii_diagnostics": radii_diagnostics,
            "issues": self.issues,
        }
        with (out_dir / "plot_issues.json").open("w", encoding="utf-8", newline="\n") as handle:
            json.dump(payload, handle, indent=2)
            handle.write("\n")

        lines = [
            f"Plot Issues Report: GRB {self.event} ({self.variant})",
            f"Generated UTC: {payload['generated_utc']}",
            f"Status: {summ['status'].upper()} ({summ['error_count']} error(s), {summ['warning_count']} warning(s), {summ['total_occurrences']} total occurrence(s))",
        ]
        if radii_diagnostics:
            lines.append(
                f"Radii diagnostics: theta[{radii_diagnostics.get('selected_theta_index')}]="
                f"{radii_diagnostics.get('selected_theta_rad', 0.0):.5g} rad, "
                f"theta0_had_nan={radii_diagnostics.get('theta0_had_nan')}, "
                f"nan_theta_cells={radii_diagnostics.get('nan_theta_cells')}/{radii_diagnostics.get('total_theta_cells')}, "
                f"finite_points={radii_diagnostics.get('finite_interpolated_points')}/{radii_diagnostics.get('requested_points')}, "
                f"anchor_s={radii_diagnostics.get('anchor_seconds_used')}"
            )
        lines.append("")
        if not self.issues:
            lines.append("No plotting or solver errors or warnings recorded.")
        else:
            for idx, item in enumerate(self.issues, 1):
                cnt_txt = f" (x{item['count']})" if item["count"] > 1 else ""
                lines.append(f"{idx}. [{item['severity']}] {item['stage']} / {item['code']}{cnt_txt}: {item['message']}")
                if item.get("details"):
                    for dline in str(item["details"]).splitlines():
                        lines.append(f"     {dline}")
        with (out_dir / "plot_issues.txt").open("w", encoding="utf-8", newline="\n") as handle:
            handle.write("\n".join(lines) + "\n")
        return payload


def plot_spectral_breaks(
    out_dir: Path,
    event: str,
    variant: str,
    medium_label: str,
    ampy,
    ag_model,
    late_chain: np.ndarray | None = None,
    params: Parameters | None = None,
    nsamps: int = 30,
    ntimes: int = 120,
    issues: PlotIssueCollector | None = None,
) -> dict:
    """Plot VegasAfterglow EATS-weighted break frequencies (nu_a, nu_m, nu_c) and spectral index."""
    obs = ampy.obs
    arr = obs.as_arrays
    flux_mask = np.asarray(arr.flux_loc, dtype=bool)
    flux_times = np.asarray(arr.times[flux_mask], dtype=float)
    flux_times = flux_times[np.isfinite(flux_times) & (flux_times > 0.0)]
    if flux_times.size == 0:
        all_times = np.asarray(arr.times, dtype=float)
        flux_times = all_times[np.isfinite(all_times) & (all_times > 0.0)]

    t_lo = float(flux_times.min()) / 1.5
    t_hi = float(flux_times.max()) * 1.5
    anchor_sec = getattr(ag_model, "request_anchor_seconds", None)
    if anchor_sec is not None and float(anchor_sec) > 0.0:
        t_lo = max(t_lo, (float(anchor_sec) * 2.0) / 86400.0)
    times = np.geomspace(t_lo, t_hi, int(ntimes))

    # Selected-model characteristic frequencies directly from VegasAfterglow
    best_cf = ag_model.critical_frequencies(times)
    best_nu_m = np.asarray(best_cf.get("nu_m"), dtype=float)
    best_nu_c = np.asarray(best_cf.get("nu_c"), dtype=float)
    best_nu_a = np.asarray(
        best_cf.get("nu_a") if best_cf.get("nu_a") is not None else np.full_like(times, np.nan),
        dtype=float,
    )
    if not (np.isfinite(best_nu_m).any() and np.isfinite(best_nu_c).any()):
        raise RuntimeError(f"{event}/{variant}: VegasAfterglow critical_frequencies returned no finite nu_m/nu_c")
    if issues is not None:
        partial_bits = []
        for bname, barr in (("nu_a", best_nu_a), ("nu_m", best_nu_m), ("nu_c", best_nu_c)):
            n_fin = int(np.count_nonzero(np.isfinite(barr) & (barr > 0.0)))
            if 0 < n_fin < barr.size:
                partial_bits.append(f"{bname}: {n_fin}/{barr.size}")
        if partial_bits:
            issues.add(
                "WARNING",
                "spectral_breaks",
                "PartialBreakFrequencies",
                f"Selected critical_frequencies had non-finite points ({', '.join(partial_bits)}).",
            )

    # Optional posterior draws from late_chain
    sample_nu_m: list[np.ndarray] = []
    sample_nu_c: list[np.ndarray] = []
    sample_nu_a: list[np.ndarray] = []
    sample_sidx: list[np.ndarray] = []
    failed_break_draws = 0
    invalid_break_draws = 0
    failed_sidx_draws = 0

    obs_sidx = obs.data[obs.sindex_loc] if hasattr(obs, "sindex_loc") else []
    has_sidx = len(obs_sidx) > 0
    sidx_lower = float(obs_sidx[0].int_range.lower.to_value("Hz")) if has_sidx else None
    sidx_upper = float(obs_sidx[0].int_range.upper.to_value("Hz")) if has_sidx else None

    best_sidx = None
    if has_sidx:
        try:
            best_sidx = np.asarray(ag_model.spectral_index(times, sidx_lower, sidx_upper), dtype=float)
        except Exception as exc:
            best_sidx = None
            if issues is not None:
                issues.add("WARNING", "spectral_breaks", "BestSpectralIndexFailed", f"{type(exc).__name__}: {exc}")

    if late_chain is not None and params is not None and nsamps > 0:
        flat = late_chain.reshape(-1, late_chain.shape[-1])
        rng = np.random.default_rng(20261217)
        n_draw = min(int(nsamps), flat.shape[0])
        draw_idx = rng.choice(flat.shape[0], size=n_draw, replace=False)
        for idx in draw_idx:
            try:
                w_params = params.samples_to_dict(flat[idx], cat="model")["model"]
                w_ag = ampy.mcmc.models.afg_model(**w_params, **ampy.mcmc.models.afg_kw)
                w_cf = w_ag.critical_frequencies(times)
                wm = np.asarray(w_cf["nu_m"], dtype=float)
                wc = np.asarray(w_cf["nu_c"], dtype=float)
                wa = np.asarray(
                    w_cf["nu_a"] if w_cf.get("nu_a") is not None else np.full_like(times, np.nan),
                    dtype=float,
                )
                if np.isfinite(wm).any() and np.isfinite(wc).any():
                    sample_nu_m.append(wm)
                    sample_nu_c.append(wc)
                    sample_nu_a.append(wa)
                else:
                    invalid_break_draws += 1
                if has_sidx:
                    try:
                        ws = np.asarray(w_ag.spectral_index(times, sidx_lower, sidx_upper), dtype=float)
                        if np.isfinite(ws).any():
                            sample_sidx.append(ws)
                    except Exception:
                        failed_sidx_draws += 1
            except Exception:
                failed_break_draws += 1
                continue
        if issues is not None:
            if failed_break_draws > 0 or invalid_break_draws > 0:
                issues.add(
                    "WARNING",
                    "spectral_breaks",
                    "PosteriorBreakDrawDropped",
                    f"{failed_break_draws}/{n_draw} posterior break draws raised errors and "
                    f"{invalid_break_draws}/{n_draw} returned non-finite nu_m/nu_c.",
                    count=failed_break_draws + invalid_break_draws,
                )
            if failed_sidx_draws > 0:
                issues.add(
                    "WARNING",
                    "spectral_breaks",
                    "PosteriorSpectralIndexFailed",
                    f"{failed_sidx_draws}/{n_draw} posterior spectral-index draws failed.",
                    count=failed_sidx_draws,
                )

    out_dir.mkdir(parents=True, exist_ok=True)
    with (out_dir / "frequencies_best_curve.csv").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("time_days,time_seconds,nu_a_hz,nu_m_hz,nu_c_hz\n")
        for td, va, vm, vc in zip(times, best_nu_a, best_nu_m, best_nu_c):
            handle.write(f"{td:.12e},{td * 86400.0:.12e},{va:.12e},{vm:.12e},{vc:.12e}\n")

    if sample_nu_m:
        np.savez_compressed(
            out_dir / "frequencies_data.npz",
            times_days=times,
            times_seconds=times * 86400.0,
            best_nu_a_hz=best_nu_a,
            best_nu_m_hz=best_nu_m,
            best_nu_c_hz=best_nu_c,
            sample_nu_a_hz=np.asarray(sample_nu_a, dtype=float),
            sample_nu_m_hz=np.asarray(sample_nu_m, dtype=float),
            sample_nu_c_hz=np.asarray(sample_nu_c, dtype=float),
        )

    # Build figure (2-panel if spectral-index measurements exist, 1-panel otherwise)
    if has_sidx:
        fig, (ax_top, ax_bot) = plt.subplots(
            2, 1, figsize=(8.8, 7.6), sharex=True, gridspec_kw={"height_ratios": [3.7, 1.15]}
        )
        fig.subplots_adjust(hspace=0.06, top=0.84, bottom=0.10, left=0.11, right=0.96)
    else:
        fig, ax_top = plt.subplots(1, 1, figsize=(8.8, 5.6))
        ax_bot = None
        fig.subplots_adjust(top=0.82, bottom=0.12, left=0.11, right=0.96)

    # Posterior break frequency samples
    for va, vm, vc in zip(sample_nu_a, sample_nu_m, sample_nu_c):
        if np.isfinite(va).any():
            ax_top.loglog(times, va, color="tab:green", alpha=0.10, lw=0.8, zorder=2)
        ax_top.loglog(times, vm, color="tab:blue", alpha=0.10, lw=0.8, zorder=2)
        ax_top.loglog(times, vc, color="tab:orange", alpha=0.10, lw=0.8, zorder=2)

    # Selected break curves
    if np.isfinite(best_nu_a).any():
        ax_top.loglog(times, best_nu_a, color="tab:green", lw=2.1, label=r"self-abs. ($\nu_a$)", zorder=5)
    ax_top.loglog(times, best_nu_m, color="tab:blue", lw=2.1, label=r"injection ($\nu_m$)", zorder=5)
    ax_top.loglog(times, best_nu_c, color="tab:orange", lw=2.1, label=r"cooling ($\nu_c$)", zorder=5)

    # Overlay observed band frequencies vs time
    obs_freqs = np.where(
        np.isfinite(arr.frequencies) & (arr.frequencies > 0.0),
        arr.frequencies,
        np.sqrt(np.maximum(arr.int_lower, 0.0) * np.maximum(arr.int_upper, 0.0)),
    )
    obs_t_all = np.asarray(arr.times, dtype=float)
    obs_b_all = np.asarray(arr.bands)
    plotted_bands = set()
    for band in sorted({str(b) for b in obs_b_all[flux_mask]}):
        bmask = flux_mask & (obs_b_all.astype(str) == band) & np.isfinite(obs_t_all) & (obs_t_all > 0.0) & np.isfinite(obs_freqs) & (obs_freqs > 0.0)
        if not bmask.any():
            continue
        col = OPTION_MAP.get(band, {}).get("color", "#555555")
        ax_top.scatter(obs_t_all[bmask], obs_freqs[bmask], s=14, alpha=0.65, color=col, edgecolors="none", zorder=4)
        plotted_bands.add(band)

    ax_top.set_xscale("log")
    ax_top.set_yscale("log")
    ax_top.set_xlim(times.min(), times.max())
    ax_top.set_ylabel("Frequency [Hz]", fontsize=10)
    ax_top.grid(alpha=0.22, which="both")

    sec_top = ax_top.secondary_xaxis("top", functions=(lambda d: np.asarray(d) * 86400.0, lambda s: np.asarray(s) / 86400.0))
    sec_top.set_xlabel("Time Since Trigger [seconds]", fontsize=10, labelpad=6)
    sec_top.tick_params(axis="x", labelsize=9)

    ax_top.legend(
        loc="upper right",
        fontsize=8.5,
        framealpha=0.92,
        edgecolor="0.75",
    )

    note = f"N={len(sample_nu_m)} posterior draws" if sample_nu_m else "selected best fit only"
    mode_tag = getattr(ag_model, "break_frequency_mode", "eats_weighted")
    fig.suptitle(
        f"GRB {event}: VegasAfterglow 2.0.8 EATS-weighted spectral breaks ({medium_label}, {note})",
        fontsize=11.0,
        fontweight="bold",
        y=0.97,
    )

    if ax_bot is not None:
        ax_top.tick_params(axis="x", which="both", bottom=False, labelbottom=False)
        for ws in sample_sidx:
            ax_bot.plot(times, ws, color="royalblue", alpha=0.16, lw=0.9, zorder=2)
        if best_sidx is not None and np.isfinite(best_sidx).any():
            ax_bot.plot(times, best_sidx, color="black", ls="--", lw=1.8, label="Model index", zorder=5)
        for item in obs_sidx:
            ax_bot.errorbar(
                float(item.time.to_value("d")),
                float(item.value.value),
                yerr=float(item.uncertainty.lower.value),
                fmt="o",
                markersize=4.5,
                capsize=3,
                color="black",
                zorder=6,
            )
        ax_bot.set_xscale("log")
        ax_bot.set_xlim(times.min(), times.max())
        ax_bot.set_xlabel("Time Since Trigger [days]", fontsize=10)
        ax_bot.set_ylabel("Spectral Index", fontsize=10)
        ax_bot.grid(alpha=0.22)
    else:
        ax_top.set_xlabel("Time Since Trigger [days]", fontsize=10)

    fig.savefig(out_dir / "frequencies.pdf", bbox_inches="tight", pad_inches=0.06)
    fig.savefig(out_dir / "frequencies.png", dpi=200, bbox_inches="tight", pad_inches=0.06)
    plt.close(fig)

    def _minmax(a: np.ndarray) -> list[float] | None:
        fin = a[np.isfinite(a) & (a > 0.0)]
        return [float(fin.min()), float(fin.max())] if fin.size else None

    return {
        "source": "VegasAfterglow details via critical_frequencies()",
        "break_frequency_mode": str(mode_tag),
        "posterior_samples_plotted": len(sample_nu_m),
        "has_spectral_index_data": bool(has_sidx),
        "time_range_days": [float(times.min()), float(times.max())],
        "nu_a_range_hz": _minmax(best_nu_a),
        "nu_m_range_hz": _minmax(best_nu_m),
        "nu_c_range_hz": _minmax(best_nu_c),
    }


def _plot_anisotropy_profiles(out_dir: Path, event: str, ag_model, best_model: dict, mapped_radii_cm: np.ndarray) -> None:
    """Plot polar, jet-edge, and equatorial density profiles for anisotropic free-q wall models."""
    valid = np.isfinite(mapped_radii_cm) & (mapped_radii_cm > 0)
    r_polar = float(best_model["R_bubble"])
    r_eq = r_polar / float(best_model["q"])
    r_min = min(float(mapped_radii_cm[valid].min()) * 0.5, min(r_polar, r_eq) * 0.25) if valid.any() else min(r_polar, r_eq) * 0.2
    r_max = max(float(mapped_radii_cm[valid].max()) * 1.5, max(r_polar, r_eq) * 2.5) if valid.any() else max(r_polar, r_eq) * 5.0
    r_grid = np.geomspace(r_min, r_max, 400)
    theta_c = float(best_model.get("theta_c", 0.05))
    angles = [
        (0.0, r"Polar ($\theta = 0$)", "#c4512d", "-"),
        (theta_c, rf"Jet core edge ($\theta = \theta_c = {theta_c:.3f}$ rad)", "#137d83", "--"),
        (0.5 * np.pi, r"Equator ($\theta = \pi/2$)", "#3d4c7a", "-."),
    ]
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    for theta, label, color, ls in angles:
        n_vals = np.asarray(ag_model.number_density_cm3(r_grid, theta=theta), dtype=float)
        ax.loglog(r_grid, n_vals, color=color, ls=ls, lw=2.0, label=label)
    if valid.any():
        ax.axvspan(float(mapped_radii_cm[valid].min()), float(mapped_radii_cm[valid].max()), color="#137d83", alpha=0.10, label="Traversed on-axis light-curve radii")
    ax.axvline(float(best_model["R_bubble"]), color="#c4512d", ls=":", lw=1.2, alpha=0.8, label=r"Selected $R_{\rm polar}$")
    ax.axvline(float(best_model["R_bubble"]) / float(best_model["q"]), color="#3d4c7a", ls=":", lw=1.2, alpha=0.8, label=r"Selected $R_{\rm eq} = R_{\rm bubble}/q$")
    ax.set(xlabel="Radius [cm]", ylabel=r"$n_{\rm H}$ [cm$^{-3}$]")
    ax.grid(alpha=0.22, which="both")
    ax.legend(loc="best", fontsize=8.5)
    from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import _add_radius_pc_axis
    _add_radius_pc_axis(ax)
    fig.suptitle(f"GRB {event}: anisotropic spheroidal wall ($q={best_model['q']:.3f}$)", y=0.99, fontsize=11)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(out_dir / "anisotropy_density_profiles.pdf", bbox_inches="tight")
    fig.savefig(out_dir / "anisotropy_density_profiles.png", dpi=200, bbox_inches="tight")
    plt.close(fig)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def plot_case(case_dir: Path, result_dir: Path, out_dir: Path, walker_profiles: int = 0, freq_samples: int = 30, regenerate_anisotropy: bool = True, regenerate_stages: set[str] | None = None) -> dict:
    """Create all post-fit diagnostic plots and CSV/JSON summaries for one completed case."""
    from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import (
        PARAMETER_LABELS as BASE_PARAMETER_LABELS,
        plot_walker_density_and_k,
        save_corner,
    )
    from scripts.plot.visualize import LightCurvePlot
    from scripts.plot_spread_light_curves import fast_model_fluxes

    case_dir = case_dir.resolve()
    result_dir = result_dir.resolve()
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if VegasAfterglow.__version__ != "2.0.8":
        raise RuntimeError(f"Expected VegasAfterglow==2.0.8, found {VegasAfterglow.__version__}")

    case_meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
    event = case_meta["event"]
    variant = case_meta["variant"]
    is_powerlaw = variant in ("powerlaw", "powerlaw_mb", "powerlaw_rs")
    medium_label = _medium_label_for(variant)
    issues = PlotIssueCollector(event, variant)
    radii_diag: dict | None = None

    with issues.stage("model_load_and_predict", fatal=True, out_dir=out_dir):
        params = Parameters.from_toml(tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8")))
        names = [item.name for item in params.fitting]
        categories = [item.category for item in params.fitting]
        scale_map = {item.name: str(item.scale.value) for item in params.fitting}
        if names != [item["name"] for item in case_meta["fitting_parameters"]]:
            raise ValueError("Chain parameter order differs from case.json")

        with np.load(result_dir / "chain.npz", allow_pickle=False) as data:
            chain = np.asarray(data["chain"], dtype=float)
            lnprob = np.asarray(data["lnprob"], dtype=float)
        if chain.ndim == 4:
            chain = chain[:, 0, :, :]
        if lnprob.ndim == 3:
            lnprob = lnprob[:, 0, :]

        late_start = max(0, len(chain) // 2)
        late_chain = chain[late_start:]
        late_prob = lnprob[late_start:]
        best_i = np.unravel_index(np.nanargmax(late_prob), late_prob.shape)
        best_theta = late_chain[best_i]
        best = params.samples_to_dict(best_theta)

        model_kw = (
            {"request_anchor_seconds": case_meta["anchor_seconds"]}
            if case_meta["model_name"] == "StructuredSpheroidShellVegasDylanSpectrumModel"
            and case_meta.get("anchor_seconds") is not None
            else {}
        )
        ampy = Ampy(
            case_dir / "obs.csv",
            params,
            model_kw=model_kw,
            bandpass_integration=case_meta.get("bandpass_integration", "none"),
            bandpass_nodes=case_meta.get("bandpass_nodes", 16),
            bandpass_selective=case_meta.get("bandpass_selective", None),
            generic_filter_policy=case_meta.get("generic_filter_policy", None),
        )
        obs = ampy.obs.as_arrays
        predicted = np.asarray(ampy.mcmc.models.model(best), dtype=float)
        if predicted.shape != obs.values.shape or not np.isfinite(predicted).all():
            n_bad = int(np.count_nonzero(~np.isfinite(predicted))) if predicted.shape == obs.values.shape else obs.values.size
            raise ValueError(f"Highest saved posterior sample did not produce finite fluxes ({n_bad} non-finite)")

        ag_model = ampy.mcmc.models.afg_model(**best["model"], **ampy.mcmc.models.afg_kw)
        observed_times = obs.times[np.isfinite(obs.times) & (obs.times > 0)]
        mapped_times = np.geomspace(float(observed_times.min()), float(observed_times.max()), 180)

    with issues.stage("radii_track", fatal=True, out_dir=out_dir):
        mapped_radii_cm, radii_diag = powerlawVegasModel.radii(
            ag_model, mapped_times, return_diagnostics=True
        )
        mapped_radii_cm = np.asarray(mapped_radii_cm, dtype=float)
        valid_radii = np.isfinite(mapped_radii_cm) & (mapped_radii_cm > 0)
        if radii_diag.get("selected_cell_had_invalid_steps"):
            issues.add(
                "WARNING",
                "radii_track",
                "LOSCellInvalidSteps",
                f"LOS cell theta[{radii_diag['selected_theta_index']}]="
                f"{radii_diag['selected_theta_rad']:.4g} rad had invalid ODE steps; no angular fallback used.",
            )
        if int(radii_diag.get("nan_theta_cells", 0)) > 0:
            issues.add(
                "WARNING",
                "radii_track",
                "DetailsNanThetaCells",
                f"VegasAfterglow details() had {radii_diag['nan_theta_cells']}/{radii_diag['total_theta_cells']} "
                "theta cells with non-finite ODE steps for the best-fit sample.",
                count=int(radii_diag["nan_theta_cells"]),
            )
        if int(radii_diag.get("finite_interpolated_points", 0)) == 0:
            issues.add(
                "ERROR",
                "radii_track",
                "EmptyRadiusTrack",
                f"0/{radii_diag['requested_points']} finite positive model-mapped radii returned.",
            )
        elif int(radii_diag.get("finite_interpolated_points", 0)) < int(radii_diag.get("requested_points", 0)):
            issues.add(
                "WARNING",
                "radii_track",
                "PartialRadiusTrack",
                f"Only {radii_diag['finite_interpolated_points']}/{radii_diag['requested_points']} "
                "model-mapped radii were finite over the observer time span.",
            )

    good = np.isfinite(obs.values) & np.isfinite(obs.errors) & (obs.errors > 0)
    resid = np.full(len(obs.values), np.nan)
    resid[good] = (obs.values[good] - predicted[good]) / obs.errors[good]

    for stale_name in ("walker_effective_k.csv", "posterior_parameters.csv"):
        stale = out_dir / stale_name
        if stale.exists():
            stale.unlink()

    summary = {
        "event": event,
        "variant": variant,
        "solver": "VegasAfterglow 2.0.8",
        "medium": medium_label,
        "source_extinction_model": case_meta["source_extinction_model"],
        "chain_iterations": int(chain.shape[0]),
        "last_half_start_iteration": int(late_start),
        "log_posterior_at_selected_sample": float(late_prob[best_i]),
        "included_points": int(len(obs.values)),
        "finite_error_points": int(good.sum()),
        "observer_time_min_days": float(observed_times.min()),
        "observer_time_max_days": float(observed_times.max()),
        "model_mapped_radius_min_pc": float(mapped_radii_cm[valid_radii].min() / 3.085677581491367e18) if valid_radii.any() else None,
        "model_mapped_radius_max_pc": float(mapped_radii_cm[valid_radii].max() / 3.085677581491367e18) if valid_radii.any() else None,
        "median_abs_residual_in_quoted_sigma": float(np.median(np.abs(resid[good]))),
        "p90_abs_residual_in_quoted_sigma": float(np.quantile(np.abs(resid[good]), 0.9)),
        "native_sha256": sha256(Path(native.__file__)),
        "chain_sha256": sha256(result_dir / "chain.npz"),
        "radii_diagnostics": radii_diag,
    }

    if regenerate_stages is None or 'radius_vs_observer_time' in regenerate_stages:
        with issues.stage("radius_vs_observer_time"):
            fig, ax = plt.subplots(figsize=(8.5, 5))
            if valid_radii.any():
                plotted_radii = np.where(valid_radii, mapped_radii_cm / 3.085677581491367e18, np.nan)
                ax.loglog(mapped_times, plotted_radii, color="#137d83", lw=2)
            else:
                ax.text(0.5, 0.5, "No finite positive model-mapped radii", ha="center", va="center", transform=ax.transAxes)
            if not is_powerlaw and "R_bubble" in best["model"]:
                from jetfit.models.spheroidShellVegas import spheroid_bubble_radius
                theta_v = float(best["model"].get("theta_v", 0.0))
                wall_pc = float(spheroid_bubble_radius(theta_v, best["model"]["R_bubble"], best["model"].get("q", 1.0)) / 3.085677581491367e18)
                summary["selected_wall_radius_pc"] = float(best["model"]["R_bubble"] / 3.085677581491367e18)
                summary["selected_los_wall_radius_pc"] = wall_pc
                if "q" in best["model"]:
                    q_val = float(best["model"]["q"])
                    summary["selected_q"] = q_val
                    summary["selected_equatorial_wall_radius_pc"] = summary["selected_wall_radius_pc"] / q_val
                summary["wall_radius_over_last_model_mapped_radius"] = (
                    wall_pc / summary["model_mapped_radius_max_pc"] if valid_radii.any() else None
                )
                ax.axhline(wall_pc, color="#c4512d", ls="--", label=r"Selected $R_{\rm wall}(\theta_v)$")
                ax.legend()
            track_note = rf"LOS $\theta_v={radii_diag['target_theta_rad']:.3g}$ rad"
            ax.set(xlabel="Observer time (days)", ylabel=f"Model-mapped radius [pc] ({track_note})")
            ax.grid(alpha=0.2)
            ax.set_title(f"GRB {event}: selected {medium_label} track")
            fig.tight_layout()
            fig.savefig(out_dir / "radius_vs_observer_time.pdf")
            plt.close(fig)

    if regenerate_stages is None or 'walker_density_and_k' in regenerate_stages:
        with issues.stage("walker_density_and_k"):
            summary["effective_k_over_light_curve"] = plot_walker_density_and_k(
                out_dir, event, medium_label, chain, params, ampy, ag_model,
                mapped_times, mapped_radii_cm, best["model"], is_powerlaw, walker_profiles,
                issues=issues,
            )

    if regenerate_anisotropy and variant in ("wall_free_q", "wall_free_q_log"):
        if regenerate_stages is None or 'anisotropy_profiles' in regenerate_stages:
            with issues.stage("anisotropy_profiles"):
                _plot_anisotropy_profiles(out_dir, event, ag_model, best["model"], mapped_radii_cm)

    if regenerate_stages is None or 'spectral_breaks' in regenerate_stages:
        with issues.stage("spectral_breaks"):
            summary["spectral_breaks"] = plot_spectral_breaks(
                out_dir, event, variant, medium_label, ampy, ag_model,
                late_chain=late_chain, params=params, nsamps=freq_samples,
                issues=issues,
            )

    flat = late_chain.reshape(-1, late_chain.shape[-1])
    if regenerate_stages is None or 'posterior_csv' in regenerate_stages:
        with issues.stage("posterior_csv"):
            quantiles = np.quantile(flat, (0.16, 0.5, 0.84), axis=0)
            means = np.mean(flat, axis=0)
            stds = np.std(flat, axis=0)
            with (out_dir / "posterior_parameters.csv").open("w", encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(("category", "name", "scale", "q16", "median", "q84", "mean", "std", "selected_sample"))
                for j, item in enumerate(params.fitting):
                    writer.writerow((item.category, item.name, item.scale, *quantiles[:, j], means[j], stds[j], best_theta[j]))

    if regenerate_stages is None or 'light_curve' in regenerate_stages:
        with issues.stage("light_curve"):
            lcg = LightCurvePlot(
                ampy.mcmc.models.afg_model, best, ampy.obs,
                meta=ampy.mcmc.models.afg_kw, title=None, dual=False,
            )
            times = lcg.default_times(160)
            extinction = ampy.extinction_model(Rv=3.1) if ampy.extinction_model is not None else None
            fluxes = fast_model_fluxes(lcg, best, times, extinction)
            for band, flux in fluxes.items():
                if band not in OPTION_MAP:
                    continue
                lcg.ax.loglog(
                    times, np.asarray(flux, dtype=float),
                    color=OPTION_MAP[band]["color"], lw=1.4, ls="--", zorder=8,
                )
            lcg.plot_observation(best, excluded=True)
            lcg.ax.set_xlim(times.min(), times.max())
            lcg.ax.set_title(f"GRB {event}: 2.0.8 {medium_label}, highest saved sample")
            lcg.ax.figure.savefig(out_dir / "light_curve.pdf", bbox_inches="tight")
            plt.close(lcg.ax.figure)

    if regenerate_stages is None or 'residuals' in regenerate_stages:
        with issues.stage("residuals"):
            fig, axes = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True, gridspec_kw={"height_ratios": [1.1, 1]})
            for band in sorted(set(obs.bands[good])):
                mask = good & (obs.bands == band)
                label = "spectral index" if str(band) == "nan" else str(band)
                color = "#666666" if label == "spectral index" else OPTION_MAP.get(label, {}).get("color", None)
                for ax in axes:
                    ax.scatter(obs.times[mask], resid[mask], s=12, alpha=0.7, label=label, color=color)
            for ax in axes:
                ax.axhline(0, color="0.3", lw=1)
                ax.grid(alpha=0.2)
                ax.set_ylabel("Residual / quoted error")
            axes[0].set_title(f"GRB {event} ({variant}): included-point residuals")
            axes[1].set_ylim(-3.5, 3.5)
            axes[1].set_title("Central residuals (clipped to +/-3.5 sigma)")
            axes[1].set(xscale="log", xlabel="Observer time (days)")
            axes[0].legend(ncol=7, fontsize=6.5, loc="lower left")
            fig.tight_layout()
            fig.savefig(out_dir / "residuals.pdf")
            plt.close(fig)

    stride = max(1, int(np.ceil(flat.shape[0] / 12000)))
    corner_samples = flat[::stride]

    if regenerate_stages is None or 'corner_medium' in regenerate_stages:
        with issues.stage("corner_medium"):
            if is_powerlaw:
                medium_names = ("n017", "k")
            elif variant in ("wall_free_q", "wall_free_q_log"):
                medium_names = ("R_bubble", "q", "n_bubble", "omega")
            else:
                medium_names = ("R_bubble", "n_bubble", "omega")
            if not is_powerlaw and "n_inside" in names:
                medium_names = (*medium_names, "n_inside")
            med_idx = [names.index(name) for name in medium_names if name in names]
            if len(med_idx) >= 2:
                save_corner(
                    corner_samples[:, med_idx],
                    [_param_label(names[i], scale_map, BASE_PARAMETER_LABELS) for i in med_idx],
                    f"GRB {event}: {medium_label} parameters",
                    out_dir / "corner_medium.pdf",
                    best_values=best_theta[med_idx],
                )

    if regenerate_stages is None or 'corner_core' in regenerate_stages:
        with issues.stage("corner_core"):
            core_names = [name for name in SYCAMORE_CORE_NAMES if name in names]
            # Append slop parameter(s) at the bottom of corner_core
            for i, cat in enumerate(categories):
                if cat == "slop" and names[i] not in core_names:
                    core_names.append(names[i])
            core_idx = [names.index(name) for name in core_names]
            save_corner(
                corner_samples[:, core_idx],
                [_param_label(name, scale_map, BASE_PARAMETER_LABELS) for name in core_names],
                f"GRB {event}: jet, {medium_label}, and slop",
                out_dir / "corner_core.pdf",
                best_values=best_theta[core_idx],
            )

    if regenerate_stages is None or 'corner_offsets' in regenerate_stages:
        with issues.stage("corner_offsets"):
            # Order: extinction -> absorption (Lyman-alpha / host H I) -> offsets -> slop
            offsets_idx = []
            for target_cat in ("extinction", "absorption", "offsets", "slop"):
                for i, cat in enumerate(categories):
                    if cat == target_cat:
                        offsets_idx.append(i)
            if len(offsets_idx) >= 2:
                save_corner(
                    corner_samples[:, offsets_idx],
                    [_param_label(names[i], scale_map, BASE_PARAMETER_LABELS) for i in offsets_idx],
                    f"GRB {event}: extinction, Lyman-alpha/HI, offsets, and slop",
                    out_dir / "corner_offsets.pdf",
                    best_values=best_theta[offsets_idx],
                )

    if regenerate_stages is None or 'corner_all' in regenerate_stages:
        with issues.stage("corner_all"):
            all_idx = list(range(len(names)))
            if len(all_idx) >= 2:
                save_corner(
                    corner_samples[:, all_idx],
                    [_param_label(names[i], scale_map, BASE_PARAMETER_LABELS) for i in all_idx],
                    f"GRB {event}: all fitted parameters (N={len(all_idx)})",
                    out_dir / "corner_all.pdf",
                    best_values=best_theta[all_idx],
                )

    if variant == "wall_trotter_dust":
        if regenerate_stages is None or 'corner_dust' in regenerate_stages:
            with issues.stage("corner_dust"):
                dust_names = [name for name in TROTTER_CORNER_NAMES if name in names]
                if len(dust_names) >= 2:
                    dust_idx = [names.index(name) for name in dust_names]
                    save_corner(
                        corner_samples[:, dust_idx],
                        [_param_label(name, scale_map, BASE_PARAMETER_LABELS) for name in dust_names],
                        f"GRB {event}: Trotter dust parameters",
                        out_dir / "corner_dust.pdf",
                        best_values=best_theta[dust_idx],
                    )

    issues.save(out_dir, radii_diagnostics=radii_diag)
    summary["plot_issues_summary"] = issues.summary()
    with (out_dir / "fit_diagnostics.json").open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")

    return summary


def plot_case_from_best_fit(case_dir: Path, result_dir: Path, out_dir: Path, regenerate_anisotropy: bool = True, regenerate_stages: set[str] | None = None) -> dict:
    """Regenerate best-fit plots and diagnostics when chain.npz is absent locally (uses best_fit.json)."""
    from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import (
        _eval_density_and_k,
        _uniform_radius_grid,
        compute_effective_k,
    )
    from scripts.plot.visualize import LightCurvePlot
    from scripts.plot_spread_light_curves import fast_model_fluxes

    case_dir = case_dir.resolve()
    result_dir = result_dir.resolve()
    out_dir = out_dir.resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if VegasAfterglow.__version__ != "2.0.8":
        raise RuntimeError(f"Expected VegasAfterglow==2.0.8, found {VegasAfterglow.__version__}")

    case_meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
    event = case_meta["event"]
    variant = case_meta["variant"]
    is_powerlaw = variant in ("powerlaw", "powerlaw_mb", "powerlaw_rs")
    medium_label = _medium_label_for(variant)
    issues = PlotIssueCollector(event, variant)
    radii_diag: dict | None = None

    with issues.stage("model_load_and_predict", fatal=True, out_dir=out_dir):
        params = Parameters.from_toml(tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8")))
        best_payload = json.loads((result_dir / "best_fit.json").read_text(encoding="utf-8"))
        best = {k: v for k, v in best_payload.items() if k != "nmap"}
        model_kw = (
            {"request_anchor_seconds": case_meta["anchor_seconds"]}
            if case_meta["model_name"] == "StructuredSpheroidShellVegasDylanSpectrumModel"
            and case_meta.get("anchor_seconds") is not None
            else {}
        )
        ampy = Ampy(
            case_dir / "obs.csv",
            params,
            model_kw=model_kw,
            bandpass_integration=case_meta.get("bandpass_integration", "none"),
            bandpass_nodes=case_meta.get("bandpass_nodes", 16),
            bandpass_selective=case_meta.get("bandpass_selective", None),
            generic_filter_policy=case_meta.get("generic_filter_policy", None),
        )
        obs = ampy.obs.as_arrays
        predicted = np.asarray(ampy.mcmc.models.model(best), dtype=float)
        if predicted.shape != obs.values.shape or not np.isfinite(predicted).all():
            n_bad = int(np.count_nonzero(~np.isfinite(predicted))) if predicted.shape == obs.values.shape else obs.values.size
            raise ValueError(f"best_fit.json sample did not produce finite fluxes ({n_bad} non-finite)")
        ag_model = ampy.mcmc.models.afg_model(**best["model"], **ampy.mcmc.models.afg_kw)
        observed_times = obs.times[np.isfinite(obs.times) & (obs.times > 0)]
        mapped_times = np.geomspace(float(observed_times.min()), float(observed_times.max()), 180)

    with issues.stage("radii_track", fatal=True, out_dir=out_dir):
        mapped_radii_cm, radii_diag = powerlawVegasModel.radii(
            ag_model, mapped_times, return_diagnostics=True
        )
        mapped_radii_cm = np.asarray(mapped_radii_cm, dtype=float)
        valid_radii = np.isfinite(mapped_radii_cm) & (mapped_radii_cm > 0)
        if radii_diag.get("selected_cell_had_invalid_steps"):
            issues.add(
                "WARNING",
                "radii_track",
                "LOSCellInvalidSteps",
                f"LOS cell theta[{radii_diag['selected_theta_index']}]="
                f"{radii_diag['selected_theta_rad']:.4g} rad had invalid ODE steps; no angular fallback used.",
            )
        if int(radii_diag.get("nan_theta_cells", 0)) > 0:
            issues.add(
                "WARNING",
                "radii_track",
                "DetailsNanThetaCells",
                f"VegasAfterglow details() had {radii_diag['nan_theta_cells']}/{radii_diag['total_theta_cells']} "
                "theta cells with non-finite ODE steps for the best-fit sample.",
                count=int(radii_diag["nan_theta_cells"]),
            )
        if int(radii_diag.get("finite_interpolated_points", 0)) == 0:
            issues.add(
                "ERROR",
                "radii_track",
                "EmptyRadiusTrack",
                f"0/{radii_diag['requested_points']} finite positive model-mapped radii returned.",
            )
        elif int(radii_diag.get("finite_interpolated_points", 0)) < int(radii_diag.get("requested_points", 0)):
            issues.add(
                "WARNING",
                "radii_track",
                "PartialRadiusTrack",
                f"Only {radii_diag['finite_interpolated_points']}/{radii_diag['requested_points']} "
                "model-mapped radii were finite over the observer time span.",
            )

    issues.add(
        "WARNING",
        "best_fit_replot",
        "NoLocalChain",
        "chain.npz is not present locally; regenerated best-fit plots (radius, anisotropy, breaks, light curve, residuals) "
        "from best_fit.json against the current CSV. Walker density/k plots show the best-fit LOS profile only; original walker samples are unavailable. Posterior parameter summaries and corners are retained.",
    )

    good = np.isfinite(obs.values) & np.isfinite(obs.errors) & (obs.errors > 0)
    resid = np.full(len(obs.values), np.nan)
    resid[good] = (obs.values[good] - predicted[good]) / obs.errors[good]

    diag_path = out_dir / "fit_diagnostics.json"
    summary = json.loads(diag_path.read_text(encoding="utf-8")) if diag_path.is_file() else {}
    summary.update({
        "event": event,
        "variant": variant,
        "solver": "VegasAfterglow 2.0.8",
        "medium": medium_label,
        "source_extinction_model": case_meta["source_extinction_model"],
        "included_points": int(len(obs.values)),
        "finite_error_points": int(good.sum()),
        "observer_time_min_days": float(observed_times.min()),
        "observer_time_max_days": float(observed_times.max()),
        "model_mapped_radius_min_pc": float(mapped_radii_cm[valid_radii].min() / 3.085677581491367e18) if valid_radii.any() else None,
        "model_mapped_radius_max_pc": float(mapped_radii_cm[valid_radii].max() / 3.085677581491367e18) if valid_radii.any() else None,
        "median_abs_residual_in_quoted_sigma": float(np.median(np.abs(resid[good]))),
        "p90_abs_residual_in_quoted_sigma": float(np.quantile(np.abs(resid[good]), 0.9)),
        "native_sha256": sha256(Path(native.__file__)),
        "radii_diagnostics": radii_diag,
    })

    if regenerate_stages is None or 'radius_vs_observer_time' in regenerate_stages:
        with issues.stage("radius_vs_observer_time"):
            fig, ax = plt.subplots(figsize=(8.5, 5))
            if valid_radii.any():
                plotted_radii = np.where(valid_radii, mapped_radii_cm / 3.085677581491367e18, np.nan)
                ax.loglog(mapped_times, plotted_radii, color="#137d83", lw=2)
            else:
                ax.text(0.5, 0.5, "No finite positive model-mapped radii", ha="center", va="center", transform=ax.transAxes)
            if not is_powerlaw and "R_bubble" in best["model"]:
                from jetfit.models.spheroidShellVegas import spheroid_bubble_radius
                theta_v = float(best["model"].get("theta_v", 0.0))
                wall_pc = float(spheroid_bubble_radius(theta_v, best["model"]["R_bubble"], best["model"].get("q", 1.0)) / 3.085677581491367e18)
                summary["selected_wall_radius_pc"] = float(best["model"]["R_bubble"] / 3.085677581491367e18)
                summary["selected_los_wall_radius_pc"] = wall_pc
                if "q" in best["model"]:
                    q_val = float(best["model"]["q"])
                    summary["selected_q"] = q_val
                    summary["selected_equatorial_wall_radius_pc"] = summary["selected_wall_radius_pc"] / q_val
                summary["wall_radius_over_last_model_mapped_radius"] = (
                    wall_pc / summary["model_mapped_radius_max_pc"] if valid_radii.any() else None
                )
                ax.axhline(wall_pc, color="#c4512d", ls="--", label=r"Selected $R_{\rm wall}(\theta_v)$")
                ax.legend()
            track_note = rf"LOS $\theta_v={radii_diag['target_theta_rad']:.3g}$ rad"
            ax.set(xlabel="Observer time (days)", ylabel=f"Model-mapped radius [pc] ({track_note})")
            ax.grid(alpha=0.2)
            ax.set_title(f"GRB {event}: selected {medium_label} track")
            fig.tight_layout()
            fig.savefig(out_dir / "radius_vs_observer_time.pdf")
            plt.close(fig)

    if regenerate_stages is None or 'effective_k_selected' in regenerate_stages:
        with issues.stage("effective_k_selected"):
            r_sel_uniform = _uniform_radius_grid(mapped_radii_cm)
            best_n, best_k_loc = _eval_density_and_k(ag_model, best["model"], r_sel_uniform, is_powerlaw)
            selected_keff = compute_effective_k(r_sel_uniform, best_n, best_k_loc)
            ek = dict(summary.get("effective_k_over_light_curve") or {})
            ek["selected"] = selected_keff
            summary["effective_k_over_light_curve"] = ek

    if regenerate_stages is None or 'walker_density_and_k' in regenerate_stages:
        with issues.stage('walker_density_and_k'):
            from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import plot_walker_density_and_k
            summary['effective_k_over_light_curve'] = plot_walker_density_and_k(
                out_dir, event, medium_label, None, params, ampy, ag_model,
                mapped_times, mapped_radii_cm, best['model'], is_powerlaw, 0, issues=issues,
            )

    if regenerate_anisotropy and variant in ("wall_free_q", "wall_free_q_log"):
        if regenerate_stages is None or 'anisotropy_profiles' in regenerate_stages:
            with issues.stage("anisotropy_profiles"):
                _plot_anisotropy_profiles(out_dir, event, ag_model, best["model"], mapped_radii_cm)

    if regenerate_stages is None or 'spectral_breaks' in regenerate_stages:
        with issues.stage("spectral_breaks"):
            summary["spectral_breaks"] = plot_spectral_breaks(
                out_dir, event, variant, medium_label, ampy, ag_model,
                late_chain=None, params=None, nsamps=0, issues=issues,
            )

    if regenerate_stages is None or 'light_curve' in regenerate_stages:
        with issues.stage("light_curve"):
            lcg = LightCurvePlot(
                ampy.mcmc.models.afg_model, best, ampy.obs,
                meta=ampy.mcmc.models.afg_kw, title=None, dual=False,
            )
            times = lcg.default_times(160)
            extinction = ampy.extinction_model(Rv=3.1) if ampy.extinction_model is not None else None
            fluxes = fast_model_fluxes(lcg, best, times, extinction)
            for band, flux in fluxes.items():
                if band not in OPTION_MAP:
                    continue
                lcg.ax.loglog(
                    times, np.asarray(flux, dtype=float),
                    color=OPTION_MAP[band]["color"], lw=1.4, ls="--", zorder=8,
                )
            lcg.plot_observation(best, excluded=True)
            lcg.ax.set_xlim(times.min(), times.max())
            lcg.ax.set_title(f"GRB {event}: 2.0.8 {medium_label}, highest saved sample")
            lcg.ax.figure.savefig(out_dir / "light_curve.pdf", bbox_inches="tight")
            plt.close(lcg.ax.figure)

    if regenerate_stages is None or 'residuals' in regenerate_stages:
        with issues.stage("residuals"):
            fig, axes = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True, gridspec_kw={"height_ratios": [1.1, 1]})
            for band in sorted(set(obs.bands[good])):
                mask = good & (obs.bands == band)
                label = "spectral index" if str(band) == "nan" else str(band)
                color = "#666666" if label == "spectral index" else OPTION_MAP.get(label, {}).get("color", None)
                for ax in axes:
                    ax.scatter(obs.times[mask], resid[mask], s=12, alpha=0.7, label=label, color=color)
            for ax in axes:
                ax.axhline(0, color="0.3", lw=1)
                ax.grid(alpha=0.2)
                ax.set_ylabel("Residual / quoted error")
            axes[0].set_title(f"GRB {event} ({variant}): included-point residuals")
            axes[1].set_ylim(-3.5, 3.5)
            axes[1].set_title("Central residuals (clipped to +/-3.5 sigma)")
            axes[1].set(xscale="log", xlabel="Observer time (days)")
            axes[0].legend(ncol=7, fontsize=6.5, loc="lower left")
            fig.tight_layout()
            fig.savefig(out_dir / "residuals.pdf")
            plt.close(fig)

    issues.save(out_dir, radii_diagnostics=radii_diag)
    summary["plot_issues_summary"] = issues.summary()
    with diag_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    return summary


def plot_breaks_for_completed_dir(case_dir: Path, result_dir: Path, out_dir: Path, freq_samples: int = 30) -> dict:
    """Generate spectral-break plots for an existing completed run directory (using chain.npz if present, else best_fit.json)."""
    if VegasAfterglow.__version__ != "2.0.8":
        raise RuntimeError(f"Expected VegasAfterglow==2.0.8, found {VegasAfterglow.__version__}")
    case_dir = case_dir.resolve()
    result_dir = result_dir.resolve()
    out_dir = out_dir.resolve()
    case_meta = json.loads((case_dir / "case.json").read_text(encoding="utf-8"))
    event = case_meta["event"]
    variant = case_meta["variant"]
    medium_label = _medium_label_for(variant)
    params = Parameters.from_toml(tomllib.loads((case_dir / "model.toml").read_text(encoding="utf-8")))
    model_kw = (
        {"request_anchor_seconds": case_meta["anchor_seconds"]}
        if case_meta["model_name"] == "StructuredSpheroidShellVegasDylanSpectrumModel"
        and case_meta.get("anchor_seconds") is not None
        else {}
    )
    ampy = Ampy(
        case_dir / "obs.csv",
        params,
        model_kw=model_kw,
        bandpass_integration=case_meta.get("bandpass_integration", "none"),
        bandpass_nodes=case_meta.get("bandpass_nodes", 16),
        bandpass_selective=case_meta.get("bandpass_selective", None),
        generic_filter_policy=case_meta.get("generic_filter_policy", None),
    )

    late_chain = None
    best_model_params = None
    chain_path = result_dir / "chain.npz"
    if chain_path.exists():
        with np.load(chain_path, allow_pickle=False) as data:
            chain = np.asarray(data["chain"], dtype=float)
            lnprob = np.asarray(data["lnprob"], dtype=float)
        if chain.ndim == 4:
            chain = chain[:, 0, :, :]
        if lnprob.ndim == 3:
            lnprob = lnprob[:, 0, :]
        late_start = max(0, len(chain) // 2)
        late_chain = chain[late_start:]
        late_prob = lnprob[late_start:]
        best_i = np.unravel_index(np.nanargmax(late_prob), late_prob.shape)
        best_model_params = params.samples_to_dict(late_chain[best_i])["model"]
    else:
        bf = json.loads((result_dir / "best_fit.json").read_text(encoding="utf-8"))
        best_model_params = bf["model"]

    ag_model = ampy.mcmc.models.afg_model(**best_model_params, **ampy.mcmc.models.afg_kw)
    info = plot_spectral_breaks(
        out_dir, event, variant, medium_label, ampy, ag_model,
        late_chain=late_chain, params=params, nsamps=freq_samples,
    )
    diag_path = out_dir / "fit_diagnostics.json"
    if diag_path.exists():
        diag = json.loads(diag_path.read_text(encoding="utf-8"))
        diag["spectral_breaks"] = info
        with diag_path.open("w", encoding="utf-8", newline="\n") as handle:
            json.dump(diag, handle, indent=2)
            handle.write("\n")
    return info


def _run_breaks_task(task: tuple[Path, Path, Path, int]) -> str:
    case_dir, res_dir, out_dir, freq_samples = task
    plot_breaks_for_completed_dir(case_dir, res_dir, out_dir, freq_samples=freq_samples)
    return f"{res_dir.parent.name}/{res_dir.name}"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, help="Single case directory.")
    parser.add_argument("--result-dir", type=Path, help="Single result directory containing chain.npz.")
    parser.add_argument("--out-dir", type=Path, help="Output plot directory (defaults to <result_dir>/plots).")
    parser.add_argument("--all", action="store_true", help="Plot all completed runs listed in --tasks-tsv with chain.npz.")
    parser.add_argument(
        "--all-completed",
        action="store_true",
        help="Scan --results-root for all completed runs (completed.json or chain.npz) across all campaign variants.",
    )
    parser.add_argument("--breaks-only", action="store_true", help="Generate only VegasAfterglow spectral-break plots.")
    parser.add_argument("--skip-existing", action="store_true", help="Skip runs that already have frequencies.pdf and frequencies_best_curve.csv.")
    parser.add_argument("--freq-samples", type=int, default=30, help="Posterior samples for break-frequency spread (default: 30).")
    parser.add_argument("--workers", type=int, default=1, help="Parallel worker processes for --all-completed --breaks-only.")
    parser.add_argument(
        "--results-root",
        type=Path,
        default=Path(_REPO_ROOT) / "results" / "sycamore_3model_vegas208",
        help="Root directory containing <EVENT>/<VARIANT>/ results.",
    )
    parser.add_argument(
        "--tasks-tsv",
        type=Path,
        default=Path(__file__).resolve().parent / "tasks.tsv",
        help="Path to tasks.tsv when --all is used.",
    )
    parser.add_argument("--walker-profiles", type=int, default=0, help="Terminal cold walkers to plot (0 = all).")
    args = parser.parse_args()

    if args.all_completed:
        jobs = []
        for comp_path in sorted(args.results_root.glob("*/*/completed.json")):
            res_dir = comp_path.parent
            variant = res_dir.name
            event = res_dir.parent.name
            case_dir = _resolve_case_dir(event, variant)
            if not (case_dir / "case.json").exists():
                continue
            out_dir = res_dir / "plots"
            if args.breaks_only and args.skip_existing and (out_dir / "frequencies.pdf").exists() and (out_dir / "frequencies_best_curve.csv").exists():
                continue
            jobs.append((case_dir, res_dir, out_dir, args.freq_samples))

        if args.breaks_only and args.workers > 1:
            from concurrent.futures import ProcessPoolExecutor
            import multiprocessing as mp

            with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context("spawn")) as pool:
                for done_idx, label in enumerate(pool.map(_run_breaks_task, jobs), 1):
                    print(f"[{done_idx}/{len(jobs)}] {label} DONE", flush=True)
            print(f"DONE {len(jobs)} completed runs.", flush=True)
            return

        count = 0
        for case_dir, res_dir, out_dir, _ in jobs:
            event = res_dir.parent.name
            variant = res_dir.name
            print(f"[{count + 1}/{len(jobs)}] {event}/{variant} -> {out_dir}", flush=True)
            if args.breaks_only:
                plot_breaks_for_completed_dir(case_dir, res_dir, out_dir, freq_samples=args.freq_samples)
            else:
                if not (res_dir / "chain.npz").exists():
                    continue
                plot_case(case_dir, res_dir, out_dir, walker_profiles=args.walker_profiles, freq_samples=args.freq_samples)
            count += 1
        print(f"DONE {count} completed runs.", flush=True)
        return

    if args.all:
        tasks_path = args.tasks_tsv.resolve()
        plotted = 0
        with tasks_path.open("r", encoding="utf-8") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            for row in reader:
                ev, var = row["event"], row["variant"]
                case_dir = Path(_REPO_ROOT) / row["case_dir"]
                res_dir = args.results_root / ev / var
                out_dir = res_dir / "plots"
                if args.breaks_only:
                    if not ((res_dir / "chain.npz").exists() or (res_dir / "best_fit.json").exists()):
                        continue
                    print(f"Spectral breaks {ev}/{var} -> {out_dir}", flush=True)
                    plot_breaks_for_completed_dir(case_dir, res_dir, out_dir, freq_samples=args.freq_samples)
                else:
                    if not (res_dir / "chain.npz").exists():
                        continue
                    print(f"Plotting {ev}/{var} -> {out_dir}", flush=True)
                    plot_case(case_dir, res_dir, out_dir, walker_profiles=args.walker_profiles, freq_samples=args.freq_samples)
                plotted += 1
        print(f"PLOTTED {plotted} completed Sycamore runs.", flush=True)
        return

    if args.case_dir is None or args.result_dir is None:
        parser.error("Provide --case-dir and --result-dir, or pass --all / --all-completed.")
    out_dir = args.out_dir if args.out_dir is not None else (args.result_dir / "plots")
    if args.breaks_only:
        summary = plot_breaks_for_completed_dir(args.case_dir, args.result_dir, out_dir, freq_samples=args.freq_samples)
    else:
        summary = plot_case(args.case_dir, args.result_dir, out_dir, walker_profiles=args.walker_profiles, freq_samples=args.freq_samples)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
