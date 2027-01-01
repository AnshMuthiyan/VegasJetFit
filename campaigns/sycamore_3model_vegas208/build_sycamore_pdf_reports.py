#!/usr/bin/env python3
"""Build 3 publication-style LaTeX/PDF reports (powerlaw, wall, wall_free_q) from Sycamore results."""

from __future__ import annotations

import argparse
import csv
from datetime import UTC, datetime
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tomllib

_REPO_ROOT = Path(__file__).resolve().parents[2]
if str(_REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(_REPO_ROOT))

from campaigns.sycamore_3model_vegas208.analyze_sycamore_campaign import (
    EVENTS,
    PC_CM,
    VARIANT_TITLES,
    VARIANT_X_PARAMS,
    VARIANTS,
    load_run_record,
    make_comparison_plots,
)


REPORT_FILENAMES = {
    "powerlaw": "sycamore_powerlaw_report",
    "wall": "sycamore_wall_q1_report",
    "wall_free_q": "sycamore_wall_free_q_report",
}

PARAMETER_META = {
    "E_j_core_52": (r"$\log_{10} E_{j,\mathrm{core},52}$", r"Core kinetic energy [$10^{52}$ erg]"),
    "Gamma_0_core_avg": (r"$\log_{10} \Gamma_{0,\mathrm{core}}$", "Core-averaged initial Lorentz factor"),
    "n017": (r"$\log_{10} n_{0,17}$", r"Power-law density at $10^{17}$ cm [$\mathrm{cm}^{-3}$]"),
    "k": (r"$k$", "Power-law CSM radial slope"),
    "R_bubble": (r"$\log_{10} R_{\rm bubble}$", "Polar 50\\%-contrast wall radius [cm]"),
    "q": (r"$q$", r"Wall axis ratio $R_{\rm polar}/R_{\rm eq}$"),
    "n_bubble": (r"$\log_{10} n_{\rm bubble}$", r"Outer wall plateau density [$\mathrm{cm}^{-3}$]"),
    "omega": (r"$\omega$", "Logistic wall width parameter"),
    "R_eq": (r"$R_{\rm eq}$", r"Equatorial wall radius $R_{\rm bubble}/q$ [cm]"),
    "k_eff": (r"$k_{\rm eff}$", "Effective density slope over light curve"),
    "eps_e": (r"$\log_{10} \epsilon_e$", "Electron energy fraction"),
    "eps_b": (r"$\log_{10} \epsilon_B$", "Magnetic energy fraction"),
    "p": (r"$p$", "Electron power-law index"),
    "theta_c": (r"$\log_{10} \theta_c$", "Jet core half-opening angle [rad]"),
    "theta_v": (r"$\log_{10} \theta_v$", "Viewing angle [rad]"),
    "s": (r"$s$", "Structured-jet angular profile index"),
    "ebv_source_frame": (r"$E(B-V)_{\rm sf}$", "Source-frame color excess [mag]"),
    "rv_milky_way": (r"$\log_{10} R_{V,\rm MW}$", "Milky-Way $R_V$ parameter"),
    "ebv_milky_way": (r"$E(B-V)_{\rm MW}$", "Milky-Way foreground color excess [mag]"),
    "hmf": (r"$h$", "Mean molecular/hydrogen mass factor"),
    "z": (r"$z$", "Cosmological redshift"),
    "dl28": (r"$d_L/10^{28}\,\mathrm{cm}$", "Luminosity distance"),
    "k_e": (r"$k_e$", "Jet angular energy index"),
    "k_g": (r"$k_g$", "Jet angular Lorentz-factor index"),
    "vegas_resolution_phi": (r"$N_\phi$", "Azimuthal angular grid resolution"),
    "vegas_resolution_theta": (r"$N_\theta$", "Polar angular grid resolution"),
    "vegas_resolution_t": (r"$N_t$", r"Time samples per $\log_{10}$ decade"),
    "slop": (r"$\sigma_{\rm slop}$", "Additional fractional model scatter"),
    "R_lc_min": (r"$R_{\rm lc,min}$", "Minimum traversed shock radius [cm]"),
    "R_lc_max": (r"$R_{\rm lc,max}$", "Maximum traversed shock radius [cm]"),
    "t_obs_min": (r"$t_{\rm obs,min}$", "First included observation time [days]"),
    "t_obs_max": (r"$t_{\rm obs,max}$", "Last included observation time [days]"),
    "nmap_per_pt": (r"$\mathrm{nmap}/N_{\rm pts}$", "Normalized fit statistic"),
}


def tex(value: object) -> str:
    """Escape plain text for LaTeX."""
    replacements = {
        "\\": r"\textbackslash{}",
        "&": r"\&",
        "%": r"\%",
        "_": r"\_",
        "#": r"\#",
        "{": r"\{",
        "}": r"\}",
        "~": r"\textasciitilde{}",
        "^": r"\textasciicircum{}",
    }
    return "".join(replacements.get(ch, ch) for ch in str(value))


def tex_path(rel_posix: str) -> str:
    return r"\detokenize{" + rel_posix + "}"


def fmt_num(val: float, digits: int = 3) -> str:
    if val is None or not math.isfinite(val):
        return "---"
    aval = abs(val)
    if aval != 0.0 and (aval >= 1.0e4 or aval < 1.0e-3):
        exp = int(math.floor(math.log10(aval)))
        mant = val / (10.0 ** exp)
        return rf"${mant:.2f}\!\times\!10^{{{exp}}}$"
    return f"{val:.{digits}f}"


def param_display(name: str, scale: str = "") -> tuple[str, str]:
    if name in PARAMETER_META:
        sym, desc = PARAMETER_META[name]
        if name == "q" and "LOG" in scale.upper():
            sym = r"$\log_{10} q$"
        return sym, desc
    if name.endswith("_offset"):
        band = name[: -len("_offset")]
        return tex(name), f"Calibration offset for {tex(band)} [mag]"
    if name.endswith("_host"):
        band = name[: -len("_host")]
        return tex(name), f"Host-galaxy flux contribution in {tex(band)} [mJy]"
    if name.startswith("slop"):
        return tex(name), "Additional fractional scatter parameter"
    return tex(name), tex(name.replace("_", " "))


def case_dir_for(repo_root: Path, event: str, variant: str) -> Path:
    if variant == "wall_free_q":
        return repo_root / "campaigns" / "sycamore_free_q_vegas208" / "cases" / event / "wall_free_q"
    return repo_root / "campaigns" / "sycamore_3model_vegas208" / "cases" / event / variant


def extract_priors_and_fixed(model_cfg: dict) -> tuple[list[tuple[str, str, str]], list[tuple[str, str, str]]]:
    fitted, fixed = [], []
    for section in ("model", "extinction", "absorption", "host", "offsets", "slop"):
        for entry in model_cfg.get(section, []):
            if not isinstance(entry, dict) or "name" not in entry:
                continue
            name = str(entry["name"])
            scale = str(entry.get("scale", "linear"))
            prior = entry.get("prior")
            if isinstance(prior, dict):
                if prior.get("type") == "uniform":
                    bounds = f"{float(prior['lower']):g} to {float(prior['upper']):g}"
                elif prior.get("type") == "gaussian":
                    bounds = f"Gaussian: $\\mu={float(prior['mu']):g},\\ \\sigma={float(prior['sigma']):g}$"
                else:
                    bounds = tex(prior.get("type", "prior"))
                fitted.append((name, scale, bounds))
            elif "value" in entry:
                fixed.append((name, scale, fmt_num(float(entry["value"]), 4)))
    return fitted, fixed


def common_prior_rows(repo_root: Path, events: list[str], variant: str) -> list[tuple[str, str, str, str]]:
    sigs: dict[str, set[tuple[str, str, str]]] = {}
    for ev in events:
        cfg = tomllib.loads((case_dir_for(repo_root, ev, variant) / "model.toml").read_text(encoding="utf-8"))
        fitted, _ = extract_priors_and_fixed(cfg)
        for name, scale, bounds in fitted:
            sigs.setdefault(name, set()).add((scale, bounds, ev))

    rows = []
    seen = len(events)
    for name, entries in sigs.items():
        vals = {(sc, b) for sc, b, _ in entries}
        if len(vals) == 1 and len(entries) == seen:
            sc, b = vals.pop()
            sym, _ = param_display(name, sc)
            rows.append((sym, sc, b, "common"))
    return rows


def load_correlations(corr_csv: Path) -> list[dict]:
    if not corr_csv.exists():
        return []
    with corr_csv.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def load_deltas(deltas_csv: Path) -> list[dict]:
    if not deltas_csv.exists():
        return []
    with deltas_csv.open("r", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def sort_corr_pages(pages_dir: Path, x_param: str) -> list[Path]:
    pat = re.compile(rf"corr_{re.escape(x_param)}_p(\d+)\.pdf$")
    matched = []
    for p in pages_dir.glob(f"corr_{x_param}_p*.pdf"):
        m = pat.fullmatch(p.name)
        if m:
            matched.append((int(m.group(1)), p))
    matched.sort(key=lambda pair: pair[0])
    return [p for _, p in matched]


def compact_table(
    headers: tuple[str, ...],
    rows: list[tuple[str, ...]],
    colspec: str,
    *,
    math_cols: set[int] | None = None,
    footer: tuple[str, ...] | None = None,
    footer_math_cols: set[int] | None = None,
) -> str:
    if not rows:
        return r"\emph{No rows available.}"
    math_cols = math_cols or set()
    footer_math_cols = footer_math_cols or set()
    head = " & ".join(headers) + r" \\ \midrule"
    body_lines = []
    for row in rows:
        cells = [
            cell if (i in math_cols or cell.startswith("$") or cell.startswith("\\")) else tex(cell)
            for i, cell in enumerate(row)
        ]
        body_lines.append(" & ".join(cells) + r" \\")
    foot_block = ""
    if footer is not None:
        fcells = [
            cell if (i in footer_math_cols or cell.startswith("$") or cell.startswith("\\")) else tex(cell)
            for i, cell in enumerate(footer)
        ]
        foot_block = "\n\\midrule\n" + " & ".join(fcells) + r" \\"
    return (
        "\\begin{center}\n"
        f"\\begin{{tabular}}{{{colspec}}}\n"
        "\\toprule\n"
        + head
        + "\n"
        + "\n".join(body_lines)
        + foot_block
        + "\n\\bottomrule\n\\end{tabular}\n\\end{center}\n"
    )


def _tex_cell(text: object, max_len: int = 220) -> str:
    flat = " ".join(str(text or "").split())
    if len(flat) > max_len:
        flat = flat[: max_len - 3].rstrip() + "..."
    return tex(flat)


def load_plot_issues(run_dir: Path, diag: dict | None = None) -> dict:
    """Load plots/plot_issues.json for a completed run, falling back to fit_diagnostics summary."""
    issue_path = run_dir / "plots" / "plot_issues.json"
    if issue_path.is_file():
        try:
            data = json.loads(issue_path.read_text(encoding="utf-8"))
            if isinstance(data, dict):
                return {
                    "status": str(data.get("status", "ok")),
                    "error_count": int(data.get("error_count", 0)),
                    "warning_count": int(data.get("warning_count", 0)),
                    "total_occurrences": int(data.get("total_occurrences", 0)),
                    "radii_diagnostics": data.get("radii_diagnostics"),
                    "issues": list(data.get("issues") or []),
                }
        except (OSError, ValueError):
            pass
    summ = (diag or {}).get("plot_issues_summary") or {}
    return {
        "status": str(summ.get("status", "ok")),
        "error_count": int(summ.get("error_count", 0)),
        "warning_count": int(summ.get("warning_count", 0)),
        "total_occurrences": int(summ.get("total_occurrences", 0)),
        "radii_diagnostics": (diag or {}).get("radii_diagnostics"),
        "issues": [],
    }


def render_report_issues_section(records: list[dict], link_fn) -> list[str]:
    """Render a report-wide Plotting and Solver Errors & Warnings table."""
    total = len(records)
    n_err_runs = sum(1 for r in records if int((r.get("plot_issues") or {}).get("error_count", 0)) > 0)
    n_warn_runs = sum(
        1
        for r in records
        if int((r.get("plot_issues") or {}).get("error_count", 0)) == 0
        and int((r.get("plot_issues") or {}).get("warning_count", 0)) > 0
    )
    n_clean = total - n_err_runs - n_warn_runs
    total_err = sum(int((r.get("plot_issues") or {}).get("error_count", 0)) for r in records)
    total_warn = sum(int((r.get("plot_issues") or {}).get("warning_count", 0)) for r in records)

    lines = [
        r"\subsection{Plotting and Solver Errors \& Warnings}",
        r"\label{sec:issues}",
        (
            rf"Captured from \texttt{{plots/plot\_issues.json}} across {total} run(s): "
            rf"\textbf{{{n_clean} clean}}, \textbf{{{n_warn_runs} with warnings}}, "
            rf"\textbf{{{n_err_runs} with errors}} ({total_err} error entry/entries, {total_warn} warning entry/entries)."
        ),
    ]
    rows: list[tuple[str, str, str, str, str]] = []
    for r in records:
        pi = r.get("plot_issues") or {}
        label = link_fn(r)
        for item in pi.get("issues") or []:
            sev = str(item.get("severity", "WARNING")).upper()
            sev_tex = r"\textbf{ERROR}" if sev == "ERROR" else "WARNING"
            stage = _tex_cell(item.get("stage", "---"), max_len=40)
            cnt = str(int(item.get("count", 1)))
            msg = _tex_cell(f"{item.get('code', '')}: {item.get('message', '')}".strip(": "), max_len=200)
            rows.append((label, sev_tex, stage, cnt, msg))
    if not rows:
        lines.append(
            r"\par\vspace{0.1cm}\noindent\emph{No plotting or solver errors or warnings were recorded for any run in this report.}"
        )
        return lines

    lines.extend([
        r"\begin{center}\scriptsize",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{longtable}{p{0.16\textwidth}l p{0.14\textwidth}r p{0.47\textwidth}}",
        r"\toprule",
        r"GRB / Variant & Sev. & Stage & Count & Message \\ \midrule",
        r"\endfirsthead",
        r"\toprule",
        r"GRB / Variant & Sev. & Stage & Count & Message \\ \midrule",
        r"\endhead",
    ])
    for label, sev_tex, stage, cnt, msg in rows:
        lines.append(f"{label} & {sev_tex} & {stage} & {cnt} & {msg} \\\\")
    lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])
    return lines


def render_burst_issues_block(rec: dict) -> list[str]:
    """Render a compact per-burst Errors & Warnings block underneath Quick Diagnostics."""
    pi = rec.get("plot_issues") or {}
    items = list(pi.get("issues") or [])
    if not items:
        return []
    lines = [
        r"\subsubsection{Recorded Plotting / Solver Errors \& Warnings}",
        r"\begin{center}\scriptsize",
        r"\setlength{\tabcolsep}{3.5pt}",
        r"\begin{longtable}{l p{0.18\textwidth}r p{0.61\textwidth}}",
        r"\toprule",
        r"Sev. & Stage & Count & Description \\ \midrule",
        r"\endfirsthead",
        r"\toprule",
        r"Sev. & Stage & Count & Description \\ \midrule",
        r"\endhead",
    ]
    for item in items:
        sev = str(item.get("severity", "WARNING")).upper()
        sev_tex = r"\textbf{ERROR}" if sev == "ERROR" else "WARNING"
        stage = _tex_cell(item.get("stage", "---"), max_len=45)
        cnt = str(int(item.get("count", 1)))
        desc = _tex_cell(f"{item.get('code', '')}: {item.get('message', '')}".strip(": "), max_len=240)
        lines.append(f"{sev_tex} & {stage} & {cnt} & {desc} \\\\")
    lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])
    return lines


def build_variant_tex(
    repo_root: Path,
    results_root: Path,
    analysis_root: Path,
    reports_dir: Path,
    variant: str,
    records: list[dict],
    deltas: list[dict],
) -> str:
    """Build complete LaTeX document string for one model variant."""
    for rec in records:
        rec["plot_issues"] = load_plot_issues(results_root / rec["event"] / variant, rec["diag"])
    generated_date = datetime.now(UTC).strftime("%Y-%m-%d")
    events = [r["event"] for r in records]
    first_case = case_dir_for(repo_root, events[0], variant)
    mcmc_cfg = tomllib.loads((first_case / "mcmc_settings.toml").read_text(encoding="utf-8"))["sampler"]
    first_comp = json.loads((results_root / events[0] / variant / "completed.json").read_text(encoding="utf-8"))
    model_name = first_comp["model_name"]
    ext_model = first_comp["source_extinction_model"]

    title_map = {
        "powerlaw": "Sycamore Campaign Report: Power-Law CSM (CCM89)",
        "wall": "Sycamore Campaign Report: Spherical Wall (q = 1, CCM89)",
        "wall_free_q": "Sycamore Campaign Report: Spheroidal Wall (Free q, CCM89)",
    }
    purpose_map = {
        "powerlaw": "Reference VegasAfterglow 2.0.8 power-law circumstellar medium fits across 10 benchmark GRBs using PowerlawJetVegasDylanSpectrumModel and CCM89 host dust.",
        "wall": "Fixed spherical (q = 1) Method B wind-bubble wall fits across 10 benchmark GRBs using StructuredSpheroidShellVegasDylanSpectrumModel with log10(n_bubble) in [-6, 10] and CCM89 host dust.",
        "wall_free_q": "Anisotropic spheroidal wind-bubble wall fits with q = R_polar/R_eq thawed linearly in [0.1, 10.0], seeded from converged Phase 1 VegasAfterglow 2.0.8 wall chains and run on Sycamore lowpri.",
    }
    coverage_note = (
        f"{len(records)}/10 bursts complete"
        + (" (4 remaining bursts in progress on Sycamore)" if (variant == "wall_free_q" and len(records) < 10) else "")
    )
    seed_note = (
        "Converged Phase 1 VegasAfterglow 2.0.8 wall 5-temp clouds + linear q draws"
        if variant == "wall_free_q"
        else "Matched 2.0.7-derived 5-temp bundles (080413B control / wall bundles)"
    )

    header_title = (
        rf"\shortstack[l]{{\tiny\texttt{{{tex(variant)}}}\\[-1pt]\scriptsize {generated_date} UTC}}"
    )

    lines = [
        r"\documentclass[10pt,letterpaper]{article}",
        r"\usepackage[margin=0.62in]{geometry}",
        r"\usepackage{graphicx}",
        r"\usepackage{booktabs}",
        r"\usepackage{longtable}",
        r"\usepackage{array}",
        r"\usepackage{amsmath,amssymb}",
        r"\usepackage{fancyhdr}",
        r"\usepackage[colorlinks=true,linkcolor=blue,urlcolor=blue,citecolor=blue]{hyperref}",
        r"\setlength{\headheight}{27pt}",
        r"\pagestyle{fancy}",
        r"\fancyhf{}",
        rf"\lhead{{{header_title}}}",
        r"\rhead{\nouppercase{\rightmark}}",
        r"\cfoot{\thepage}",
        r"\begin{document}",
        rf"\title{{{tex(title_map[variant])}}}",
        rf"\date{{Generated {generated_date} UTC}}",
        r"\maketitle",
        rf"\noindent\textbf{{Model variant:}} \texttt{{{tex(variant)}}} \quad\textbf{{Solver:}} VegasAfterglow 2.0.8 \quad\textbf{{Coverage:}} {tex(coverage_note)}\\",
        r"\begin{abstract}",
        tex(purpose_map[variant])
        + " This report places cross-model and overall population trends first, followed by complete per-burst diagnostics and parameter tables, and concludes with paginated 2x2 cross-event correlation plots.",
        r"\end{abstract}",
        r"\noindent\textbf{Sections:} "
        r"\hyperref[sec:setup]{1. Campaign Set-up} \quad "
        r"\hyperref[sec:issues]{Errors \& Warnings} \quad "
        r"\hyperref[sec:trends]{2. Overall Trends \& Cross-Model Comparison} \quad "
        r"\hyperref[sec:bursts]{3. Gamma-ray Bursts} \quad "
        r"\hyperref[sec:corr]{4. Cross-Event Correlation Plots}\\",
        r"\vspace{0.2cm}",
        r"\noindent\textbf{GRBs in this report:} "
        + r"\quad\allowbreak{} ".join(rf"\hyperref[grb:{ev}]{{GRB {tex(ev)}}}" for ev in events),
        r"\clearpage",
    ]

    # SECTION 1: Campaign Set-up and Run Index
    lines.extend([r"\section{Campaign Set-up and Purpose}", r"\label{sec:setup}"])
    setup_rows = [
        ("Model variant", variant),
        ("Afterglow class", model_name),
        ("Solver", "VegasAfterglow 2.0.8"),
        ("Source extinction law", ext_model),
        ("Completed bursts", coverage_note),
        ("Sampler", str(mcmc_cfg["name"])),
        ("Walkers", str(mcmc_cfg["num_walkers"])),
        ("Temperatures", str(mcmc_cfg["ntemps"])),
        ("Burn-in iterations", str(mcmc_cfg["burn_length"])),
        ("Production iterations", str(mcmc_cfg["run_length"])),
        ("Workers per job", str(first_comp.get("workers", mcmc_cfg["workers"]))),
        ("Checkpoint interval", str(mcmc_cfg["checkpoint_interval"])),
        ("Initialization", seed_note),
        ("Distance / Time axis rule", "All radius axes show cm & pc on opposite axes; all time axes show days & s on opposite axes."),
    ]
    lines.append(compact_table(("Item", "Value"), setup_rows, r"p{0.28\textwidth}p{0.66\textwidth}"))

    lines.append(r"\subsection{Common Fitted-Prior Bounds}")
    priors_tbl = common_prior_rows(repo_root, events, variant)
    lines.append(
        compact_table(
            ("Parameter", "Scale", "Bounds / prior", "Coverage"),
            priors_tbl,
            r"p{0.25\textwidth}p{0.12\textwidth}p{0.40\textwidth}p{0.14\textwidth}",
            math_cols={0, 2},
        )
    )

    lines.append(r"\subsection{Run Index}")
    run_rows = []
    total_hrs = 0.0
    for rec in records:
        ev = rec["event"]
        comp = json.loads((results_root / ev / variant / "completed.json").read_text(encoding="utf-8"))
        hrs = rec["wall_hours"]
        total_hrs += hrs
        keff_str = fmt_num(rec["qty"]["k_eff"]["selected"], 2)
        extra = ""
        if variant == "wall":
            extra = fmt_num(rec["qty"]["R_bubble"]["selected"] / PC_CM, 3) + " pc"
        elif variant == "wall_free_q":
            extra = f"q={rec['qty']['q']['selected']:.2f}, R={rec['qty']['R_bubble']['selected'] / PC_CM:.3f} pc"
        else:
            extra = f"log n017={rec['qty']['n017']['val']:.2f}"
        run_rows.append((
            rf"\hyperref[grb:{ev}]{{GRB {tex(ev)}}}",
            str(comp.get("host", "---")),
            str(comp.get("workers", "---")),
            f"{hrs:.2f} h",
            f"{rec['nmap']:.2f}",
            keff_str,
            extra,
        ))
    lines.append(
        compact_table(
            ("GRB", "Compute host", "CPUs", "Wall clock", "nmap", r"$k_{\rm eff}$", "Key medium summary"),
            run_rows,
            r"p{0.13\textwidth}p{0.16\textwidth}r r r r p{0.24\textwidth}",
            math_cols={0, 5},
            footer=(r"\textbf{Total wall-clock time}", "", "", rf"\textbf{{{total_hrs:.1f} h}}", "", "", ""),
            footer_math_cols={0, 3},
        )
    )
    lines.extend(
        render_report_issues_section(
            records,
            lambda r: rf"\hyperref[grb:{r['event']}]{{GRB {tex(r['event'])}}}",
        )
    )
    lines.append(r"\clearpage")

    # SECTION 2: Overall Trends & Cross-Model Comparison (AT THE BEGINNING)
    lines.extend([r"\section{Overall Trends and Cross-Model Comparison}", r"\label{sec:trends}"])
    lines.append(
        r"This section summarizes campaign-wide model comparisons (\texttt{nmap}, effective density slope $k_{\rm eff}$, "
        r"traversed forward-shock radius in cm/pc, and observer time span in days/s) alongside the global correlation matrices "
        rf"for \texttt{{{tex(variant)}}}."
    )

    # Cross-model table
    delta_table_rows = []
    for dr in deltas:
        ev = dr["event"]
        ev_cell = rf"\hyperref[grb:{ev}]{{{tex(ev)}}}" if ev in events else tex(ev)
        n_pl = f"{float(dr['nmap_powerlaw']):.1f}" if dr.get("nmap_powerlaw") else "---"
        n_wl = f"{float(dr['nmap_wall']):.1f}" if dr.get("nmap_wall") else "---"
        d_wp = f"{float(dr['dnmap_wall_minus_pl']):+.1f}" if dr.get("dnmap_wall_minus_pl") else "---"
        n_fq = f"{float(dr['nmap_free_q']):.1f}" if dr.get("nmap_free_q") else "---"
        d_fw = f"{float(dr['dnmap_freeq_minus_wall']):+.1f}" if dr.get("dnmap_freeq_minus_wall") else "---"
        k_pl = f"{float(dr['k_eff_powerlaw']):.2f}" if dr.get("k_eff_powerlaw") else "---"
        k_wl = f"{float(dr['k_eff_wall']):.2f}" if dr.get("k_eff_wall") else "---"
        k_fq = f"{float(dr['k_eff_free_q']):.2f}" if dr.get("k_eff_free_q") else "---"
        q_fq = f"{float(dr['q_selected_free_q']):.2f}" if dr.get("q_selected_free_q") else "---"
        delta_table_rows.append((ev_cell, n_pl, n_wl, d_wp, n_fq, d_fw, k_pl, k_wl, k_fq, q_fq))

    lines.append(r"\subsection{Cross-Model Fit Quality and Effective Slope Summary}")
    lines.append(
        compact_table(
            ("Event", "nmap(PL)", "nmap(Wall)", r"$\Delta$(W-PL)", "nmap(FreeQ)", r"$\Delta$(FQ-W)", r"$k_{\rm pl}$", r"$k_{\rm wall}$", r"$k_{\rm FQ}$", r"$q_{\rm FQ}$"),
            delta_table_rows,
            r"lrrrrrrrrr",
            math_cols={0},
        )
    )

    # Top correlations table for this variant
    corr_rows = load_correlations(analysis_root / variant / "correlations.csv")
    if corr_rows:
        lines.append(rf"\subsection{{Strongest Cross-Event Correlations in \texttt{{{tex(variant)}}} (N = {len(records)})}}")
        top_corr = []
        seen_pairs = set()
        for cr in corr_rows:
            pair = tuple(sorted((cr["x_param"], cr["y_param"])))
            if pair in seen_pairs:
                continue
            seen_pairs.add(pair)
            ps = float(cr["spearman_p"])
            sig = "**" if ps < 0.01 else ("*" if ps < 0.05 else "")
            top_corr.append((
                param_display(cr["x_param"])[0],
                param_display(cr["y_param"])[0],
                cr["n"],
                f"{float(cr['pearson_r']):+.3f} ({float(cr['pearson_p']):.2g})",
                f"{float(cr['spearman_rho']):+.3f} ({ps:.2g}){sig}",
            ))
            if len(top_corr) >= 14:
                break
        lines.append(
            compact_table(
                ("Medium/Wall param", "Correlated param", "N", "Pearson r (p)", r"Spearman $\rho$ (p)"),
                top_corr,
                r"llrrr",
                math_cols={0, 1},
            )
        )
    lines.append(r"\clearpage")

    # Overview figures (1 per page)
    overview_figs = [
        ("../model_comparison/nmap_comparison.pdf", r"Cross-model fit quality comparison (\texttt{nmap} = $-2\max\ln P$) across all bursts."),
        ("../model_comparison/effective_k_comparison.pdf", r"Effective CSM density slope $k_{\rm eff}$ ($n \propto r^{-k_{\rm eff}}$ over the observed light curve) across models."),
        ("../model_comparison/radius_comparison.pdf", r"Traversed blast-wave radius spans $[R_{\rm lc,min}, R_{\rm lc,max}]$, $R_{\rm bubble}$, and $R_{\rm eq}$ shown in cm and pc on opposite axes."),
        ("../model_comparison/time_vs_radius_comparison.pdf", "Observed light-curve time span (days and s on opposite axes) versus maximum shock radius (cm and pc on opposite axes)."),
        (f"../{variant}/correlation_heatmap_spearman.pdf", rf"{tex(VARIANT_TITLES[variant])}: Spearman rank correlation matrix across $N = {len(records)}$ events ($*p < 0.05$, $**p < 0.01$)."),
        (f"../{variant}/correlation_heatmap_pearson.pdf", rf"{tex(VARIANT_TITLES[variant])}: Pearson linear correlation matrix across $N = {len(records)}$ events ($*p < 0.05$, $**p < 0.01$)."),
    ]
    for rel_fig, caption in overview_figs:
        if not (reports_dir / rel_fig).exists():
            continue
        lines.extend([
            r"\begin{center}",
            rf"\includegraphics[width=0.96\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rel_fig)}}}",
            rf"\par\vspace{{0.25cm}}\small\textit{{{caption}}}",
            r"\end{center}",
            r"\clearpage",
        ])

    # SECTION 3: Per-Burst Sections (all figures + parameter tables for each burst)
    lines.extend([r"\section{Gamma-ray Bursts}", r"\label{sec:bursts}"])
    burst_figure_specs = [
        ("light_curve.pdf", "Observed photometry overlaid with the highest saved cold-chain posterior light curve."),
        ("residuals.pdf", "Normalized fit residuals (observed minus model divided by quoted error)."),
        ("frequencies.pdf", r"VegasAfterglow EATS-weighted characteristic break frequencies ($\nu_a$, $\nu_m$, $\nu_c$) and spectral index versus observer time (days bottom / s top)."),
        ("radius_vs_observer_time.pdf", "Selected line-of-sight blast-wave radius versus observer time over the data span."),
        ("walker_density_profiles.pdf", "Terminal cold-walker density profiles over the traversed light-curve radius range (cm bottom / pc top)."),
        ("walker_effective_k.pdf", r"Local density slope $k(r)$ and terminal-walker effective $k_{\rm eff}$ distribution."),
        ("anisotropy_density_profiles.pdf", "Anisotropic spheroidal wall density profiles along the pole, jet core edge, and equator (cm bottom / pc top)."),
        ("corner_medium.pdf", "Posterior corner plot for the CSM / wall medium parameters (title shows best +/- std)."),
        ("corner_core.pdf", "Posterior corner plot for the core jet and medium parameters (title shows best +/- std)."),
    ]

    for rec in records:
        ev = rec["event"]
        lines.extend([
            rf"\subsection{{GRB {tex(ev)}}}",
            rf"\label{{grb:{ev}}}",
            rf"\markright{{GRB {tex(ev)}}}",
        ])
        comp = json.loads((results_root / ev / variant / "completed.json").read_text(encoding="utf-8"))
        diag = rec["diag"]
        ek_sel = (diag.get("effective_k_over_light_curve") or {}).get("selected") or {}
        quick_rows = [
            ("Event / Variant", f"{ev} / {variant}"),
            ("Redshift z", f"{rec['qty']['z']['val']:.4f}"),
            ("Included data points", f"{rec['included_points']} ({diag.get('finite_error_points', rec['included_points'])} finite-error)"),
            ("Observer time range", f"{diag['observer_time_min_days']:.4g} to {diag['observer_time_max_days']:.4g} days ({diag['observer_time_min_days']*86400:.3g} to {diag['observer_time_max_days']*86400:.3g} s)"),
            ("LOS shock radius range", f"{rec['qty']['R_lc_min']['val']:.3e} to {rec['qty']['R_lc_max']['val']:.3e} cm ({rec['qty']['R_lc_min']['val']/PC_CM:.4f} to {rec['qty']['R_lc_max']['val']/PC_CM:.4f} pc)" if math.isfinite(rec['qty']['R_lc_min']['val']) and math.isfinite(rec['qty']['R_lc_max']['val']) else 'unavailable'),
            ("nmap / Runtime / Host", f"{rec['nmap']:.2f} / {rec['wall_hours']:.2f} h / {comp.get('host', '---')}"),
        ]
        if ek_sel:
            quick_rows.append((r"Selected $k_{\rm eff}$", f"{ek_sel['k_eff_loglog_fit']:+.3f} (OLS), {ek_sel['k_eff_endpoint']:+.3f} (endpoint)"))
        if "R_bubble" in rec["qty"]:
            rb_cm = rec["qty"]["R_bubble"]["selected"]
            quick_rows.append((r"Selected $R_{\rm bubble}$", f"{rb_cm:.3e} cm ({rb_cm/PC_CM:.4f} pc)"))
        if "q" in rec["qty"]:
            q_sel = rec["qty"]["q"]["selected"]
            req_cm = rec["qty"]["R_bubble"]["selected"] / q_sel
            quick_rows.append((r"Selected $q$ and $R_{\rm eq}$", f"q = {q_sel:.3f}, R_eq = {req_cm:.3e} cm ({req_cm/PC_CM:.4f} pc)"))
        pi = rec.get("plot_issues") or {}
        quick_rows.append((
            "Errors / Warnings",
            f"{int(pi.get('error_count', 0))} error(s), {int(pi.get('warning_count', 0))} warning(s)",
        ))
        lines.append(compact_table(("Diagnostic item", "Value"), quick_rows, r"p{0.28\textwidth}p{0.66\textwidth}", math_cols={0}))
        lines.extend(render_burst_issues_block(rec))
        lines.append(r"\clearpage")

        # All plots for this burst
        for fname, caption in burst_figure_specs:
            fig_path = results_root / ev / variant / "plots" / fname
            if not fig_path.exists():
                continue
            rel_fig = f"../../{ev}/{variant}/plots/{fname}"
            lines.extend([
                r"\begin{center}",
                rf"\includegraphics[width=0.96\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rel_fig)}}}",
                rf"\par\vspace{{0.25cm}}\small\textit{{GRB {tex(ev)}: {caption}}}",
                r"\end{center}",
                r"\clearpage",
            ])

        # Fitted & Fixed parameter tables (longtable so 35+ dim fits break smoothly across pages)
        lines.append(rf"\subsubsection{{Fitted Parameters (GRB {tex(ev)})}}")
        lines.extend([
            r"\begin{center}",
            r"\begin{longtable}{p{0.18\textwidth}p{0.28\textwidth}lrrrrr}",
            r"\toprule",
            r"Symbol & Physical quantity & Scale & Best & Median & $+68\%$ & $-68\%$ & STD \\ \midrule",
            r"\endfirsthead",
            r"\toprule",
            r"Symbol & Physical quantity & Scale & Best & Median & $+68\%$ & $-68\%$ & STD \\ \midrule",
            r"\endhead",
        ])
        with (results_root / ev / variant / "plots" / "posterior_parameters.csv").open("r", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                name = row["name"]
                scale = row["scale"].replace("ScaleType.", "").lower()
                sym, desc = param_display(name, row["scale"])
                best_v = float(row["selected_sample"])
                med_v = float(row["median"])
                q16_v = float(row["q16"])
                q84_v = float(row["q84"])
                std_v = float(row["std"])
                lines.append(
                    f"{sym} & {desc} & {tex(scale)} & {fmt_num(best_v)} & {fmt_num(med_v)} & "
                    f"+{fmt_num(q84_v - med_v)} & -{fmt_num(med_v - q16_v)} & {fmt_num(std_v)} \\\\"
                )
        lines.extend([r"\bottomrule", r"\end{longtable}", r"\end{center}"])

        cfg = tomllib.loads((case_dir_for(repo_root, ev, variant) / "model.toml").read_text(encoding="utf-8"))
        _, fixed_list = extract_priors_and_fixed(cfg)
        lines.append(rf"\subsubsection{{Fixed Parameters (GRB {tex(ev)})}}")
        fixed_rows = [
            (param_display(name, sc)[0], param_display(name, sc)[1], sc, val)
            for name, sc, val in fixed_list
        ]
        lines.append(
            compact_table(
                ("Symbol", "Physical quantity", "Scale", "Fixed value"),
                fixed_rows,
                r"p{0.18\textwidth}p{0.44\textwidth}p{0.14\textwidth}r",
                math_cols={0, 1, 3},
            )
        )
        lines.append(r"\clearpage")

    # SECTION 4: Cross-Event Parameter Correlation Plots (AT THE END OF THE PDF, 2x2 PER PAGE)
    lines.extend([r"\section{Cross-Event Parameter Correlation Plots}", r"\label{sec:corr}"])
    lines.append(
        rf"Each figure below displays cross-event correlations across the {len(records)} completed "
        rf"\texttt{{{tex(variant)}}} bursts (4 panels per page). Distance/radius axes display \textbf{{cm}} and \textbf{{pc}} "
        r"on opposite axes; time axes display \textbf{days} and \textbf{seconds} on opposite axes."
    )
    pages_dir = analysis_root / variant / "corr_pages"
    for xp in VARIANT_X_PARAMS[variant]:
        sym, desc = param_display(xp)
        lines.append(rf"\subsection{{Correlations for {sym} ({desc})}}")
        pages = sort_corr_pages(pages_dir, xp)
        for pidx, page_path in enumerate(pages, 1):
            rel_page = f"../{variant}/corr_pages/{page_path.name}"
            lines.extend([
                r"\begin{center}",
                rf"\includegraphics[width=0.98\textwidth,height=0.80\textheight,keepaspectratio]{{{tex_path(rel_page)}}}",
                rf"\par\vspace{{0.2cm}}\small\textit{{Cross-event correlations for {sym} (page {pidx}/{len(pages)}).}}",
                r"\end{center}",
                r"\clearpage",
            ])

    lines.append(r"\end{document}")
    return "\n".join(lines) + "\n"


def compile_pdflatex(tex_path: Path, pdflatex_exe: str) -> Path:
    """Compile a LaTeX file twice in its own directory so relative figure paths always work."""
    cwd = tex_path.parent
    for pass_idx in range(2):
        proc = subprocess.run(
            [pdflatex_exe, "-interaction=nonstopmode", "-halt-on-error", tex_path.name],
            cwd=cwd,
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0:
            log_path = tex_path.with_suffix(".log")
            tail = log_path.read_text(encoding="utf-8", errors="ignore")[-2500:] if log_path.exists() else proc.stdout[-2500:]
            raise RuntimeError(f"pdflatex pass {pass_idx + 1} failed for {tex_path.name}:\n{tail}")
    for ext in (".aux", ".log", ".out"):
        aux = tex_path.with_suffix(ext)
        if aux.exists():
            aux.unlink()
    pdf_path = tex_path.with_suffix(".pdf")
    if not pdf_path.exists() or pdf_path.stat().st_size == 0:
        raise RuntimeError(f"Expected PDF missing or empty: {pdf_path}")
    return pdf_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--results-root",
        type=Path,
        default=_REPO_ROOT / "results" / "sycamore_3model_vegas208",
        help="Results root directory containing <EVENT>/<VARIANT>/",
    )
    parser.add_argument("--no-compile", action="store_true", help="Write .tex files without running pdflatex.")
    args = parser.parse_args()

    pdflatex_exe = shutil.which("pdflatex")
    if not args.no_compile and pdflatex_exe is None:
        raise RuntimeError("pdflatex not found on PATH.")

    results_root = args.results_root.resolve()
    analysis_root = results_root / "analysis"
    reports_dir = analysis_root / "reports"
    reports_dir.mkdir(parents=True, exist_ok=True)

    by_event = {}
    by_variant = {v: [] for v in VARIANTS}
    for ev in EVENTS:
        for var in VARIANTS:
            rec = load_run_record(_REPO_ROOT, results_root, ev, var)
            if rec is None:
                continue
            by_event.setdefault(ev, {})[var] = rec
            by_variant[var].append(rec)

    deltas_csv = analysis_root / "model_comparison" / "model_deltas.csv"
    if not deltas_csv.exists():
        make_comparison_plots(by_event, analysis_root / "model_comparison")
    deltas = load_deltas(deltas_csv)

    for var in VARIANTS:
        recs = by_variant[var]
        if not recs:
            continue
        stem = REPORT_FILENAMES[var]
        tex_path_out = reports_dir / f"{stem}.tex"
        tex_source = build_variant_tex(_REPO_ROOT, results_root, analysis_root, reports_dir, var, recs, deltas)
        with tex_path_out.open("w", encoding="utf-8", newline="\n") as handle:
            handle.write(tex_source)
        print(f"WROTE {tex_path_out}", flush=True)
        if not args.no_compile:
            pdf_out = compile_pdflatex(tex_path_out, pdflatex_exe)
            print(f"COMPILED {pdf_out} ({pdf_out.stat().st_size / (1024*1024):.2f} MB)", flush=True)


if __name__ == "__main__":
    main()
