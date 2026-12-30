#!/usr/bin/env python3
"""Forensic audit helper: evaluate PRODUCTION ``integrate_spectral_bandpass``
of an arbitrary repository checkout for a list of cases.

Run it once against the uploaded tree and once against the modified tree
(separate processes, so each imports its own ``jetfit``); the JSON outputs are
compared with the dense reference by ``compare_worst_cases.py``.

Nothing here reimplements the integrator: the repository under ``--repo`` is
imported and its ``MCMCModels.integrate_spectral_bandpass`` is called.

Spectra:
  kinked_sa   the earlier adversarial audit's spectrum: F_nu ~ nu^(5/2) below a
              peak and nu^(-(p-1)/2) above it, with a HARD kink (p = 2.5)
  gs02:<family>  production SpectralFluxModel (smooth GS02), as in the
              convergence study
  gs02sharp:<family>  SpectralFluxModel.evaluate_sharp
Each spectrum can be passed to production with or without a ``sharp = True``
attribute (``declare``).

Bands: a bundled label (``uvw1`` ...) or ``white_like`` (the earlier audit's
synthetic 1600-8000 A band: (1 - x^2)^1.5 + 1e-6 on 20000 points).

Usage:
  python3 production_cases.py --repo <tree> --cases cases.json --out out.json
Environment variables are read by MCMCModels exactly as in production; run
under ``env -i`` (plus PYTHONPATH) to see the documented defaults.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

C_ANGSTROM = 2.99792458e18


def white_like():
    wl = np.linspace(1600.0, 8000.0, 20000)
    x = (wl - 4800.0) / 3200.0
    area = np.clip(1.0 - x ** 2, 0.0, None) ** 1.5 + 1.0e-6
    return wl, area


def kinked_sa(nu, peak_angstrom, p=2.5):
    nu_peak = C_ANGSTROM / peak_angstrom
    out = np.where(nu < nu_peak, (nu / nu_peak) ** 2.5, (nu / nu_peak) ** (-(p - 1.0) / 2.0))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, type=Path)
    ap.add_argument("--cases", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()
    sys.path.insert(0, str(args.repo.resolve()))

    import jetfit.mcmc.mcmc as mcmc_module
    from jetfit.core.bandpass import Bandpass, get_bandpass
    from jetfit.mcmc.mcmc import MCMCModels
    from jetfit.models.base import SpectralFluxModel
    from jetfit.models.trotter_lyman_alpha import filter_parameter_suffix

    class Spec:
        def __init__(self, kind, brk, p, declare):
            self.kind, self.brk, self.p = kind, brk, p
            if declare:
                self.sharp = True

        def spectral_flux(self, t, nu):
            nu = np.atleast_1d(np.asarray(nu, float))
            if self.kind == "kinked_sa":
                return kinked_sa(nu, self.brk, self.p)
            fam = self.kind.split(":", 1)[1]
            n = nu.size
            lo, hi = 1e9, 1e22
            nm, nc, na = {"powerlaw": (lo, hi, None), "cooling_break": (lo, self.brk, None),
                          "num_peak": (self.brk, hi, None), "fast_nuc_peak": (hi, self.brk, None),
                          "self_absorption": (lo, hi, self.brk)}[fam]
            kw = dict(nu_m=np.full(n, nm), nu_c=np.full(n, nc), f_peak=np.ones(n), p=self.p, k=0.0)
            if na is not None:
                kw["nu_a"] = np.full(n, na)
            model = SpectralFluxModel(**kw)
            return model.evaluate_sharp(nu) if self.kind.startswith("gs02sharp") else model.evaluate(nu, False, None)

    class _Arrays:
        times = np.ones(1); frequencies = np.ones(1); wave_numbers = np.ones(1)
        bands = np.array(["uvw2"], dtype="U10"); sflux_loc = np.ones(1, bool)

    class _Obs:
        length = 1; hosts = None; extinguishable = np.ones(1, bool); as_arrays = _Arrays()

    wl_w, a_w = white_like()
    white = Bandpass("white_like", wl_w, a_w, source_file=None)
    real_get = get_bandpass

    def patched(name):
        return white if name == "white_like" else real_get(name)

    mcmc_module.get_bandpass = patched

    def dust(av):
        return {"av_source_frame": av, "c2": 1.0, "c4": 0.5, "delta_c2_c1": 0.0, "delta_c1": 0.0,
                "delta_c2_rv": 0.0, "delta_rv": 0.0, "delta_c2_bh": 0.0, "delta_bh": 0.0,
                "delta_x0": 0.0, "delta_gamma": 0.0}

    cases = json.loads(args.cases.read_text())
    out = []
    for c in cases:
        igm, nhi, av, z = c.get("igm", "none"), c.get("nhi") or None, c.get("av", 0.0), c.get("z", 0.0)
        wrapper = MCMCModels(_Obs(), Spec, ext_model=None, bandpass_integration="verified",
                             bandpass_nodes=c["nodes"], source_extinction_model="trotter2011",
                             igm_absorption_model=igm,
                             host_hi_absorption_model="trotter2011" if nhi else "none")
        absorption = {}
        if nhi:
            absorption["nhi_host"] = nhi
        if igm == "trotter2011":
            s = filter_parameter_suffix(c["band"])
            absorption.update({f"z_f_{s}": max(z - 0.3, 0.05), f"delta_z_f_{s}": 0.3,
                               f"delta_igm_{s}": 0.0})
        params = {"model": {"z": z}, "extinction": c.get("dust_params") or (dust(av) if av else {}), "absorption": absorption}
        spec = Spec(c["spectrum"], c.get("brk", 0.0), c.get("p", 2.5), c.get("declare", False))
        value = float(wrapper.integrate_spectral_bandpass(spec, c["band"], [1.0], params)[0])
        settings = {k: getattr(wrapper, k, "n/a") for k in (
            "bandpass_nodes", "bandpass_refine", "bandpass_interpolation", "bandpass_node_placement")}
        out.append({**c, "value": value, "settings": {k: str(v) for k, v in settings.items()}})
    args.out.write_text(json.dumps(out, indent=1))
    print(f"{len(out)} cases evaluated with {args.repo}")


if __name__ == "__main__":
    main()
