"""Dump every bundled response's quadrature in one tree (run once per tree, compare after).
Usage: response_equivalence_dump.py <out.npz> <synthetic_energy_counter_curve.xml>
(run with each tree on PYTHONPATH; then compare the two npz files key by key)."""
import sys, inspect
import numpy as np
import jetfit.core.bandpass as bp
out, bessell_xml = sys.argv[1], sys.argv[2]
d = {}
names = ["uvot-v", "uvot-b", "uvot-u", "uvw1", "uvm2", "uvw2", "F775W", "F125W"]
for n in names:
    r = bp.get_bandpass(n)
    q = getattr(r, "quadrature", None) or r.photon_quadrature
    cells = getattr(r, "quadrature_cells", None) or r.photon_cells
    w, wt = q(None); w16, wt16 = q(16); c = cells()
    d[f"{n}|wl"], d[f"{n}|w"], d[f"{n}|wl16"], d[f"{n}|w16"] = w, wt, w16, wt16
    d[f"{n}|lo"], d[f"{n}|hi"] = c[2], c[3]
    d[f"{n}|pivot"] = np.array(r.pivot_wavelength_angstrom)
    d[f"{n}|conv"] = np.array(getattr(r, "response_convention", "photon (implicit)"))
    d[f"{n}|basis"] = np.array(getattr(r, "convention_basis", "n/a"))
# synthetic energy-counter (Bessell-like) curve through each tree's Bessell path
sig = inspect.signature(bp.Bandpass.from_svo_votable).parameters
if "already_lambda_weighted" in sig:
    b = bp.Bandpass.from_svo_votable(bessell_xml, "syn-bessell", already_lambda_weighted=True)
else:
    b = bp.Bandpass.from_svo_votable(bessell_xml, "syn-bessell", response_convention="energy")
q = getattr(b, "quadrature", None) or b.photon_quadrature
w, wt = q(None)
d["bessell|wl"], d["bessell|w"], d["bessell|pivot"] = w, wt, np.array(b.pivot_wavelength_angstrom)
d["bessell|stored"] = np.asarray(b.effective_area_cm2)
np.savez(out, **d)
print("dumped", len(d))
