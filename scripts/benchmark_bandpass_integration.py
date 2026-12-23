#!/usr/bin/env python3
"""Where does bandpass-integration time go? (2026-09-25 verification
protocol, section 16.)

Times each component of MCMCModels.integrate_spectral_bandpass for a real
response curve, realistic attenuation (Trotter source dust + Inoue 2014 IGM)
and a number of observation times typical of one band in one event, under
the new default settings and the earlier ones. The intrinsic spectrum here is
the project's Granot & Sari (2002) SpectralFluxModel -- far cheaper than the
numerical afterglow models used in real fits -- so the absolute cost of
'spectral_flux' is NOT representative; the overhead of every other component
is. Compare with the team's real-fit measurement for 090424
(reports/2026_09_10_trotter_extinction_review/090424_bandpass_timing.json:
0.163 s monochromatic, 0.82 s 16 nodes, 9.3 s full curve, per likelihood).

Run:  python3 scripts/benchmark_bandpass_integration.py [--repeats 200]
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from jetfit.core import bandpass as bp  # noqa: E402
from jetfit.mcmc.mcmc import MCMCModels  # noqa: E402
from jetfit.models.base import SpectralFluxModel  # noqa: E402


class Afterglow:
    """Slow-cooling GS02 spectrum with nu_m in the optical."""

    def spectral_flux(self, t, nu):
        n = np.size(nu)
        return SpectralFluxModel(nu_m=np.full(n, 6e14), nu_c=np.full(n, 1e17),
                                 f_peak=np.ones(n), p=2.3, k=0.0).evaluate(
            np.asarray(nu, float), False, None)


class _Arrays:
    times = np.ones(1)
    frequencies = np.ones(1)
    wave_numbers = np.ones(1)
    bands = np.array(["uvw1"], dtype="U10")
    sflux_loc = np.ones(1, bool)


class _Obs:
    length = 1
    hosts = None
    extinguishable = np.ones(1, bool)
    as_arrays = _Arrays()


DUST = {"av_source_frame": 0.5, "c2": 1.0, "c4": 0.5, "delta_c2_c1": 0.0, "delta_c1": 0.0,
        "delta_c2_rv": 0.0, "delta_rv": 0.0, "delta_c2_bh": 0.0, "delta_bh": 0.0,
        "delta_x0": 0.0, "delta_gamma": 0.0}


def timed(fn, repeats):
    fn()                                    # warm up (and fill caches)
    start = time.perf_counter()
    for _ in range(repeats):
        fn()
    return 1e3 * (time.perf_counter() - start) / repeats


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--repeats", type=int, default=200)
    args = parser.parse_args()
    n = args.repeats
    afterglow = Afterglow()
    times = np.geomspace(1e3, 1e5, 13)      # ~13 points per band per event
    print("component timings, ms per call (this machine)\n")
    for band, z in (("uvw1", 0.544), ("uvw1", 2.5), ("F775W", 6.318)):
        params = {"model": {"z": z}, "extinction": DUST, "absorption": {}}
        response = bp.get_bandpass(band)
        rows = {}
        bp.get_bandpass.cache_clear()
        start = time.perf_counter()
        bp.get_bandpass(band)
        rows["get_bandpass, first call (file parse)"] = 1e3 * (time.perf_counter() - start)
        rows["get_bandpass, cached"] = timed(lambda: bp.get_bandpass(band), n)
        rows["photon_quadrature(None)"] = timed(lambda: response.photon_quadrature(None), n)
        rows["photon_quadrature(16) (response-quantile nodes)"] = timed(
            lambda: response.photon_quadrature(16), n)
        model = MCMCModels(_Obs(), Afterglow, ext_model=None, bandpass_integration="verified",
                           source_extinction_model="trotter2011", igm_absorption_model="inoue2014")
        wl, w = response.photon_quadrature(None)
        rows["attenuation on full grid (_node_extinction)"] = timed(
            lambda: model._node_extinction(1e4 / wl, params, band=band), n)
        rows["refinement (_refined_attenuation_quadrature)"] = timed(
            lambda: model._refined_attenuation_quadrature(response, wl, w, params, band), n)
        att = model._node_extinction(1e4 / wl, params, band=band)
        rows["quantile_nodes on transmitted weight (16)"] = timed(
            lambda: bp.quantile_nodes(wl, w * att, 16), n)
        nu16 = bp.C_ANGSTROM_PER_SECOND / response.photon_quadrature(16)[0]
        rows["spectral_flux, 18 nodes x 13 times (GS02; see note)"] = timed(
            lambda: afterglow.spectral_flux(np.repeat(times, 18), np.tile(np.resize(nu16, 18), 13)), n)
        rows["spectral_flux, full grid x 13 times (GS02; see note)"] = timed(
            lambda: afterglow.spectral_flux(np.repeat(times, wl.size),
                                            np.tile(bp.C_ANGSTROM_PER_SECOND / wl, 13)), n)
        for label, settings in (
            ("integrate_spectral_bandpass: NEW default (16, cubic, refine, transmitted)",
             dict(bandpass_refine=True, bandpass_interpolation="cubic",
                  bandpass_node_placement="transmitted")),
            ("integrate_spectral_bandpass: earlier default (16, linear, no refine, response)",
             dict(bandpass_refine=False, bandpass_interpolation="linear",
                  bandpass_node_placement="response")),
        ):
            for key, value in settings.items():
                setattr(model, key, value)
            rows[label] = timed(
                lambda: model.integrate_spectral_bandpass(afterglow, band, times, params), n)
        print(f"{band} at z={z}  (tabulated nodes: {wl.size})")
        width = max(len(k) for k in rows)
        for key, value in rows.items():
            print(f"  {key:<{width}}  {value:9.3f}")
        print()


if __name__ == "__main__":
    main()
