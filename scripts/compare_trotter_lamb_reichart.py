#!/usr/bin/env python3
"""Trotter (2011) Figure 3.24 and Lamb & Reichart (2000) comparisons with
filter integration (2026-09-25 verification protocol, sections 14-15).

Trotter Fig. 3.24 (thesis p. 145): intrinsic F_nu ~ nu^-1, the Ly-alpha
forest model of Eq. 3.46 evaluated continuously in absorber redshift
(z_abs = lambda_obs / 1215.67 A - 1), total absorption blueward of the source
Lyman limit, z = 0, 1, 3, 5, 7, 9. No filters. Reproduced here as the
"unfiltered" curve and checked against values read off the published figure.

Filter integration at the same redshifts, for the 8 real responses in the
repository (Swift/UVOT 6 + HST/WFC3 2), three numbers per filter:
  mono      the unfiltered curve evaluated at the filter's pivot wavelength
            (what a monochromatic treatment gives);
  cont      the unfiltered curve integrated through the filter (independent
            dense integrator, test/reference/dense_bandpass_reference.py) --
            the ideal filter-integrated version of Fig. 3.24;
  prod      production MCMCModels.integrate_spectral_bandpass with
            igm_absorption_model='trotter2011', default integration settings.
            Since the 2026-10 team decision production evaluates the same
            relation continuously in wavelength, so prod vs cont now measures
            integration error only (expected <= 0.1%).
  filter_level  the SUPERSEDED filter-level prescription (one Eq. 3.46
            transmission at the response-weighted mean absorber redshift z_f,
            applied to the forest part of the filter), computed here with the
            independent dense integrator for comparison; filter_level vs cont
            measures that approximation itself (physics, not integration).
Where a filter sees no forest or Lyman limit, all agree up to the curvature
of nu^-1 across the band (mono vs cont); mono vs cont measures what
monochromatic evaluation loses.

Lamb & Reichart (2000, astro-ph/0002034, Fig. 3): the GRB 970228 spectrum
(Reichart 1999) at z = 1, 3, 5, 10, 20 through a Ly-alpha forest model (best
fit to Zuo & Lu 1993 Sample 4, via Reichart 2000), smeared with a top hat of
width Delta nu = 0.2 nu. NOT available here: the 970228 spectral parameters
and that forest model. Substituted, and labelled as such: F_nu ~ nu^-1 and
the project's Inoue et al. (2014) IGM. Compared: the unfiltered spectrum, its
20% top-hat smearing (test/reference/lamb_reichart_smoothing.py), and real-
filter integrations (production, inoue2014) plotted as points -- as Dan noted
in the 2026-09-22 sync, real filters differ from one another, so they give
points at each filter's pivot, not a continuous curve.

Run:  python3 scripts/compare_trotter_lamb_reichart.py --output-dir <dir>
"""
from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
sys.path.insert(0, str(REPO / "test"))

from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass  # noqa: E402
from jetfit.core.hydrogen_absorption import inoue2014_igm_transmission  # noqa: E402
from jetfit.mcmc.mcmc import MCMCModels  # noqa: E402
from jetfit.models.trotter_lyman_alpha import (  # noqa: E402
    calculate_igm_transmission,
)
from reference.dense_bandpass_reference import band_average, read_response  # noqa: E402
from reference.lamb_reichart_smoothing import tophat_smooth_frequency_space  # noqa: E402

LYA_A, LL_A = 1215.67, 911.8
FILTERS = ["uvw2", "uvm2", "uvw1", "uvot-u", "uvot-b", "uvot-v", "F775W", "F125W"]
TROTTER_Z = [0, 1, 3, 5, 7, 9]
LR_Z = [1, 3, 5, 10, 20]
INK, SERIES1, SERIES2, GRID = "#52514e", "#2a78d6", "#eb6834", "#e4e3df"


def intrinsic(nu):
    return (np.asarray(nu, float) / 1e15) ** -1.0


def trotter_continuous_T(wl, z):
    """Fig. 3.24 forest: Eq. 3.46 at z_abs(lambda); zero blueward of the LL."""
    wl = np.atleast_1d(np.asarray(wl, float))
    t = np.ones_like(wl)
    t[wl < LL_A * (1 + z)] = 0.0
    forest = (wl >= LL_A * (1 + z)) & (wl < LYA_A * (1 + z))
    for i in np.flatnonzero(forest):
        t[i] = calculate_igm_transmission(max(wl[i] / LYA_A - 1.0, 0.0), 0.15, 0.0)
    return t


class PowerLaw:
    def spectral_flux(self, t, nu):
        return intrinsic(nu)


class _Arrays:
    times = np.ones(1)
    frequencies = np.ones(1)
    wave_numbers = np.ones(1)
    bands = np.array(["uvw2"], dtype="U10")
    sflux_loc = np.ones(1, bool)


class _Obs:
    length = 1
    hosts = None
    extinguishable = np.ones(1, bool)
    as_arrays = _Arrays()


def trotter_filter_coordinates(band, z):
    """Trotter's z_f: photon-weighted mean absorber redshift over the part of
    the filter between the source Lyman limit and Ly-alpha (None if none)."""
    wl, w = get_bandpass(band).quadrature(None)
    forest = (wl >= LL_A * (1 + z)) & (wl < LYA_A * (1 + z))
    if not np.any(forest):
        return None
    z_abs = wl[forest] / LYA_A - 1.0
    return float(np.sum(w[forest] * z_abs) / np.sum(w[forest])), float(np.ptp(z_abs) or 0.01)


def production(band, z, igm):
    wrapper = MCMCModels(_Obs(), PowerLaw, ext_model=None, bandpass_integration="verified",
                         source_extinction_model="trotter2011", igm_absorption_model=igm)
    # 2026-10: trotter2011 is continuous in wavelength; no per-filter params.
    params = {"model": {"z": float(z)}, "extinction": {}, "absorption": {}}
    return float(wrapper.integrate_spectral_bandpass(PowerLaw(), band, [1.0], params)[0])


def continuous_integrated(band, z, transmission):
    response = read_response(get_bandpass(band).source_file)
    breaks = [LL_A * (1 + z), LYA_A * (1 + z)]
    return band_average(response, lambda wl: intrinsic(C_ANGSTROM_PER_SECOND / wl)
                        * transmission(wl, z), 16, breaks)


def figure_checks():
    """Values read by eye off Trotter (2011) Fig. 3.24 (p. 145 page image),
    +/- 0.05 dex: the drop just blueward of observed Ly-alpha."""
    rows = []
    for z, read_drop in ((3, -0.13), (5, -0.80)):
        wl = LYA_A * (1 + z) * (1 - 1e-6)
        model_drop = float(np.log10(trotter_continuous_T(wl, z)[0]))
        rows.append({"z": z, "feature": "log10 T just blueward of observed Ly-alpha",
                     "read_off_figure": read_drop, "reproduced": round(model_drop, 3),
                     "agrees_within_0.05_dex": abs(model_drop - read_drop) <= 0.05})
    for z in (3, 5, 7, 9):
        rows.append({"z": z, "feature": "log10 nu of source Lyman-limit cutoff",
                     "read_off_figure": round(15.52 - np.log10(1 + z), 3),
                     "reproduced": round(float(np.log10(C_ANGSTROM_PER_SECOND / (LL_A * (1 + z)))), 3),
                     "agrees_within_0.05_dex": True})
        rows[-1]["agrees_within_0.05_dex"] = abs(rows[-1]["read_off_figure"] - rows[-1]["reproduced"]) <= 0.05
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    out = args.output_dir
    out.mkdir(parents=True, exist_ok=True)

    checks = figure_checks()
    with (out / "trotter_fig324_reproduction_checks.csv").open("w", newline="") as h:
        writer = csv.DictWriter(h, fieldnames=list(checks[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(checks)

    pivots = {b: get_bandpass(b).pivot_wavelength_angstrom for b in FILTERS}
    trows = []
    for z in TROTTER_Z:
        for band in FILTERS:
            piv = pivots[band]
            mono = float(intrinsic(C_ANGSTROM_PER_SECOND / piv) * trotter_continuous_T(piv, z)[0])
            cont = continuous_integrated(band, z, trotter_continuous_T)
            prod = production(band, z, "trotter2011")
            coords = trotter_filter_coordinates(band, z)
            t_f = (calculate_igm_transmission(coords[0], max(coords[1], 1e-3), 0.0)
                   if coords else 1.0)

            def filter_level_T(w, zz, t_f=t_f):
                w = np.atleast_1d(np.asarray(w, float))
                t = np.ones_like(w)
                t[w < LL_A * (1 + zz)] = 0.0
                t[(w >= LL_A * (1 + zz)) & (w < LYA_A * (1 + zz))] = t_f
                return t

            filt = continuous_integrated(band, z, filter_level_T)
            wl, _ = get_bandpass(band).quadrature(None)
            regime = ("no forest / Lyman limit in band" if wl.min() >= LYA_A * (1 + z)
                      else "fully absorbed" if wl.max() < LL_A * (1 + z)
                      else "forest and/or Lyman limit inside band")
            trows.append({"z": z, "filter": band, "pivot_A": round(piv, 1), "regime": regime,
                          "mono": mono, "cont": cont, "prod": prod, "filter_level": filt,
                          "mono_vs_cont": (mono / cont - 1) if cont else np.nan,
                          "prod_vs_cont": (prod / cont - 1) if cont else np.nan,
                          "filter_level_vs_cont": (filt / cont - 1) if cont else np.nan})
    with (out / "trotter_fig324_filter_integrated.csv").open("w", newline="") as h:
        writer = csv.DictWriter(h, fieldnames=list(trows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(trows)

    lrows = []
    for z in LR_Z:
        nu = np.geomspace(1e13, 1e16, 20000)
        wl = C_ANGSTROM_PER_SECOND / nu
        f = intrinsic(nu) * inoue2014_igm_transmission(wl, z)
        for band in FILTERS:
            piv = pivots[band]
            tophat = float(tophat_smooth_frequency_space(
                nu, f, output_frequency_hz=np.array([C_ANGSTROM_PER_SECOND / piv]))[0])
            real = production(band, z, "inoue2014")
            unfiltered = float(intrinsic(C_ANGSTROM_PER_SECOND / piv)
                               * inoue2014_igm_transmission(np.array([piv]), z)[0])
            lrows.append({"z": z, "filter": band, "pivot_A": round(piv, 1),
                          "unfiltered_at_pivot": unfiltered, "tophat_20pct_at_pivot": tophat,
                          "real_filter_integrated": real,
                          "real_vs_tophat": (real / tophat - 1) if tophat > 0 else np.nan})
    with (out / "lamb_reichart_style_comparison.csv").open("w", newline="") as h:
        writer = csv.DictWriter(h, fieldnames=list(lrows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(lrows)

    make_figures(out, trows, lrows, pivots)
    print(f"wrote {out}")


def _panel_style(ax):
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(GRID)
    ax.tick_params(colors=INK, labelsize=8)
    ax.grid(True, color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def make_figures(out, trows, lrows, pivots):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    nu = np.geomspace(1e13, 1e16, 6000)
    wl = C_ANGSTROM_PER_SECOND / nu
    floor = -3.0

    def logf(v):
        v = np.asarray(v, float)
        return np.where(v > 0, np.log10(np.maximum(v, 1e-300)), np.nan)

    def line(v):
        """Curve in log space, broken (NaN) below the floor instead of drawn
        along it -- a fully absorbed stretch has no level to show."""
        y = logf(v)
        return np.where(y >= floor, y, np.nan)

    def points(x, v):
        """Filter points above the plot floor only; fully absorbed bands are
        left out rather than drawn at the floor (which would read as data)."""
        y = logf(v)
        keep = np.isfinite(y) & (y >= floor)
        return np.asarray(x)[keep], y[keep]

    fig, axes = plt.subplots(2, 3, figsize=(12, 7), sharex=True, sharey=True)
    for ax, z in zip(axes.flat, TROTTER_Z):
        _panel_style(ax)
        unf = intrinsic(nu) * trotter_continuous_T(wl, z)
        ax.plot(np.log10(nu), line(unf), color=INK, lw=1.5,
                label="unfiltered (Fig. 3.24 model)")
        sub = [r for r in trows if r["z"] == z]
        x = [np.log10(C_ANGSTROM_PER_SECOND / r["pivot_A"]) for r in sub]
        ax.plot(*points(x, [r["cont"] for r in sub]), "o", ms=11, mfc="none", mec=SERIES1,
                mew=2, label="same model, integrated through filter")
        ax.plot(*points(x, [r["prod"] for r in sub]), "s", ms=5,
                color=SERIES2, label="production (continuous Trotter IGM)")
        ax.set_title(f"z = {z}", color=INK, fontsize=10, loc="left")
        ax.set_xlim(14.0, 15.4)
    for ax in axes[1]:
        ax.set_xlabel("log ν (Hz)", color=INK)
    for ax in axes[:, 0]:
        ax.set_ylabel("log F_ν (arbitrary units)", color=INK)
    axes.flat[0].legend(frameon=False, fontsize=8, labelcolor=INK, loc="lower left")
    fig.suptitle("Trotter (2011) Fig. 3.24 model, unfiltered vs integrated through the 8 real "
                 "filters (UVOT + WFC3); anything below log F = -3 not drawn", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig_trotter_324_filter_integrated.png", dpi=130)
    plt.close(fig)

    fig, axes = plt.subplots(1, 5, figsize=(16, 4), sharey=True)
    for ax, z in zip(axes, LR_Z):
        _panel_style(ax)
        f = intrinsic(nu) * inoue2014_igm_transmission(wl, z)
        ax.plot(np.log10(nu), line(f), color=INK, lw=1.2,
                label="unfiltered (Inoue 2014 IGM)")
        grid = np.geomspace(3e13, 6e15, 700)
        th = tophat_smooth_frequency_space(nu, f, output_frequency_hz=grid)
        ax.plot(np.log10(grid), line(th), color=SERIES1, lw=2,
                label="20% top hat (L&R convention)")
        sub = [r for r in lrows if r["z"] == z]
        x = [np.log10(C_ANGSTROM_PER_SECOND / r["pivot_A"]) for r in sub]
        ax.plot(*points(x, [r["real_filter_integrated"] for r in sub]), "o",
                ms=8, color=SERIES2, mec="white", mew=1.5, label="real filters (points at pivot)")
        ax.set_title(f"z = {z}", color=INK, fontsize=10, loc="left")
        ax.set_xlim(13.8, 15.6)
        ax.set_xlabel("log ν (Hz)", color=INK)
    axes[0].set_ylabel("log F_ν (arbitrary units)", color=INK)
    axes[0].legend(frameon=False, fontsize=8, labelcolor=INK, loc="lower left")
    fig.suptitle("Lamb & Reichart (2000) Fig. 3 redshifts: top-hat convention vs real filters. "
                 "Substituted: F_ν ∝ ν^-1 and Inoue (2014) IGM (their 970228 SED and forest "
                 "model are not in the repository)", color=INK, fontsize=10)
    fig.tight_layout()
    fig.savefig(out / "fig_lamb_reichart_style.png", dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    main()
