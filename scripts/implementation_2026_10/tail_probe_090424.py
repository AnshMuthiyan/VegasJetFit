"""GRB 090424: (a) uvot-v tail at z=0.544 -- integrated full curve vs the same curve with every
cell at x >= 3.3 um^-1 removed vs monochromatic; (b) diagnostic of the VegasAfterglow
spectral_flux dependence on the set of requested times (pre-existing; see the
implementation report).
Usage: python3 tail_probe_090424.py <run_configs/bandpass_integration/090424_trotter>
"""
import time, dataclasses
import numpy as np
from pathlib import Path
from jetfit.ampy import Ampy
import jetfit.mcmc.mcmc as mm
from jetfit.core.bandpass import get_bandpass
import sys
cfg=Path(sys.argv[1])
a=Ampy(cfg/"obs.csv", cfg/"model.toml", bandpass_integration="verified", bandpass_nodes=16)
models, params = a.mcmc.models, a.mcmc.params
seed=np.load(cfg/"initial_positions_long.npz")
arr=models.obs.as_arrays
idx=np.flatnonzero(arr.sflux_loc & (arr.bands=="uvot-v"))
full=get_bandpass("uvot-v"); z=0.544
keep=(1+z)*1e4/full.wavelength_angstrom < 3.3
# drop every cell whose blue edge reaches x>=3.3 (clip tail)
lo,_=full._cell_edges(); keep=(1+z)*1e4/lo < 3.3
clipped=dataclasses.replace(full, wavelength_angstrom=full.wavelength_angstrom[keep], effective_area_cm2=full.effective_area_cm2[keep])
rel_clip=[]; rel_mono=[]
for theta in seed["positions"][0][:20]:
    p=params.samples_to_dict(theta); afg=models.afg_model(**p["model"], **models.afg_kw)
    f_full=models.integrate_spectral_bandpass(afg,"uvot-v",arr.times[idx],p)
    orig=mm.get_bandpass; mm.get_bandpass=lambda n: clipped if str(n)=="uvot-v" else orig(n)
    try: f_clip=models.integrate_spectral_bandpass(afg,"uvot-v",arr.times[idx],p)
    finally: mm.get_bandpass=orig
    mono=models.model_extinction(afg.model(models.obs), p)[idx]
    rel_clip.append(np.max(np.abs(f_clip/f_full-1))); rel_mono.append(np.max(np.abs(mono/f_full-1)))
print("uvot-v rows", idx.size, "clipped cells", (~keep).sum(), "of", keep.size)
print("max |clipped/full-1| over 20 walkers:", max(rel_clip))
print("max |monochromatic/integrated-1| over 20 walkers:", max(rel_mono))
from jetfit.core.bandpass import C_ANGSTROM_PER_SECOND
print("catalogue nu:", np.unique(arr.frequencies[idx]), "pivot nu:", C_ANGSTROM_PER_SECOND/full.pivot_wavelength_angstrom)
theta=seed["positions"][0][0]; p=params.samples_to_dict(theta); afg=models.afg_model(**p["model"], **models.afg_kw)
f_full=models.integrate_spectral_bandpass(afg,"uvot-v",arr.times[idx],p)
mono=models.model_extinction(afg.model(models.obs), p)[idx]
nu=np.array([4e14,5.5e14,7e14,9e14])
for t,ff,mo in zip(arr.times[idx],f_full,mono):
    sl=np.log(afg.spectral_flux(np.full(4,t),nu)); print(f"t={t:9.1f} int={ff:.4e} mono={mo:.4e} ratio={mo/ff:.3f} local slopes={np.diff(sl)/np.diff(np.log(nu))}")
print("--- unextinguished: model(obs) vs spectral_flux(t, catalogue nu)")
m=afg.model(models.obs)[idx]; sf=afg.spectral_flux(arr.times[idx], arr.frequencies[idx])
for t,a1,b1 in zip(arr.times[idx], m, sf): print(f"t={t:.5f} model={a1:.5e} spectral_flux={b1:.5e} ratio={a1/b1:.4f}")
import inspect; print(type(afg).__name__, inspect.getsourcefile(type(afg)))
print("--- edge-of-time-grid test")
t=arr.times[idx]; nu=arr.frequencies[idx]
print("earliest row in whole obs:", arr.times.min(), " earliest V row:", t.min())
alone=afg.spectral_flux(t,nu)
T=np.concatenate([arr.times, t]); NU=np.concatenate([arr.frequencies, nu]); o=np.argsort(T,kind="stable"); F=np.empty_like(T); F[o]=afg.spectral_flux(T[o],NU[o]); withall=F[-t.size:]
early=afg.spectral_flux(np.concatenate([[arr.times.min()*0.5], t]), np.concatenate([[nu[0]], nu]))[1:]
print("model(obs)/spectral_flux(with all rows):", np.round(m/withall,4))
print("spectral_flux(V alone)/spectral_flux(with all rows):", np.round(alone/withall,4))
print("spectral_flux(V + one earlier time)/with all:", np.round(early/withall,4))
print("--- per band: spectral_flux on the band's own rows (what integration samples) vs model(obs)")
full_model=afg.model(models.obs)
worst_all=0
for theta in seed["positions"][0][:5]:
    p=params.samples_to_dict(theta); g=models.afg_model(**p["model"], **models.afg_kw); fm=g.model(models.obs)
    for b in ["uvw2","uvm2","uvw1","uvot-u","uvot-b","uvot-v"]:
        ii=np.flatnonzero(arr.sflux_loc&(arr.bands==b))
        r=g.spectral_flux(arr.times[ii],arr.frequencies[ii])/fm[ii]
        print(f"{b:7s} n={ii.size:3d} t0={arr.times[ii].min():.4f} max|ratio-1|={np.max(np.abs(r-1)):.3f} rows>1%: {(np.abs(r-1)>0.01).sum()}")
    break
