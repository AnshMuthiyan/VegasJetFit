"""Evaluate production trotter2011-IGM band fluxes on the real event/band pairs.
mode=old: before_tree API (per-filter z_f, delta_z_f, delta_igm; z_f = photon-
weighted mean z_abs over the forest part of the response, delta_z_f its range).
mode=new: continuous model, no per-filter parameters.
Usage: python3 trotter_igm_old_vs_continuous.py <tree> old|new <dataset_transmission.csv> <out.json>
(tree on PYTHONPATH; the tree must contain run_configs/)."""
import csv, json, sys
import numpy as np
tree, mode, pairs_csv, out = sys.argv[1:5]
from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND, get_bandpass
from jetfit.mcmc.mcmc import MCMCModels
LYA, LL = 1215.67, 911.8
pos = np.load(f"{tree}/run_configs/bandpass_integration/090424_trotter/initial_positions_long.npz")
names = [str(n) for n in pos["parameter_names"]]
med = np.median(pos["positions"][0], axis=0)
dust = {k: float(med[names.index(k)]) for k in
        ["av_source_frame", "c2", "c4", "delta_c2_c1", "delta_c1", "delta_c2_rv", "delta_rv",
         "delta_c2_bh", "delta_bh", "delta_x0", "delta_gamma"]}
pairs = [(r["event"], r["band"], float(r["z"])) for r in csv.DictReader(open(pairs_csv))]
pairs += [("220101A (campaign labels)", "F775W", 4.61), ("220101A (campaign labels)", "F125W", 4.61)]
# synthetic high-z probes where the forest crosses the real filters
pairs += [("probe", b, z) for b, z in (("uvot-u", 1.85), ("uvot-b", 2.6), ("uvot-v", 3.4),
                                          ("F775W", 5.29), ("F775W", 6.3), ("F775W", 7.0), ("F125W", 8.5))]

class PL:
    def __init__(self, **kw): pass
    def spectral_flux(self, t, nu): return np.ones_like(np.asarray(t, float)) * (np.asarray(nu, float) / 1e15) ** -0.8

class A:
    def __init__(self, band, nu):
        self.times = np.ones(1); self.frequencies = np.array([nu]); self.wave_numbers = self.frequencies / (C_ANGSTROM_PER_SECOND / 1e4)
        self.bands = np.array([band], dtype="U10"); self.sflux_loc = np.ones(1, bool)
class O:
    def __init__(self, band, nu):
        self.as_arrays = A(band, nu); self.length = 1; self.extinguishable = np.ones(1, bool); self.hosts = None

rows = []
for event, band, z in pairs:
    resp = get_bandpass(band)
    q = getattr(resp, "quadrature", None) or resp.photon_quadrature
    wl, w = q(None)
    absorption = {}
    if mode == "old":
        from jetfit.models.trotter_lyman_alpha import filter_parameter_suffix
        f = (wl >= LL * (1 + z)) & (wl < LYA * (1 + z))
        s = filter_parameter_suffix(band)
        if np.any(f):
            za = wl[f] / LYA - 1
            z_f, dz = float(np.sum(w[f] * za) / np.sum(w[f])), max(float(np.ptp(za)), 1e-3)
        else:
            z_f, dz = 0.0, 1.0
        absorption = {f"z_f_{s}": z_f, f"delta_z_f_{s}": dz, f"delta_igm_{s}": 0.0}
    vals = {}
    for igm in ("none", "trotter2011"):
        m = MCMCModels(O(band, C_ANGSTROM_PER_SECOND / resp.pivot_wavelength_angstrom), PL, ext_model=None,
                       bandpass_integration="verified", source_extinction_model="trotter2011",
                       igm_absorption_model=igm)
        p = {"model": {"z": z}, "extinction": dust, "absorption": absorption if igm != "none" else {}}
        vals[igm] = float(m.integrate_spectral_bandpass(PL(), band, [1.0], p)[0])
    forest_overlap = bool(np.any((wl >= LL * (1 + z)) & (wl < LYA * (1 + z))))
    lya_straddle = bool(wl.min() < LYA * (1 + z) <= wl.max())
    rows.append({"event": event, "band": band, "z": z, "forest_overlap": forest_overlap,
                 "straddles_lya": lya_straddle, **vals})
json.dump(rows, open(out, "w"), indent=1)
print(len(rows), "rows")
