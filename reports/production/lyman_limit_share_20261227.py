"""S5 evidence (2026-12-27). Share of the integrated band flux that originates blueward of the SOURCE
Lyman limit (rest 911.8 A) under the recommended configuration (IGM inoue2014, host H I none),
at the same parameter points as scripts/production/e2e_validation.py. Run from the repository root:
    PYTHONPATH=. python -P reports/production/lyman_limit_share_20261227.py
Result 2026-12-27: 140506A uvw2 0.237, uvw1 0.069, uvm2 0.024; 160131A uvw1 0.119, uvm2 0.049;
090424 and 250129A UVOT 0.000. Fixed-parameter evaluation, not a fit."""
import os, sys, warnings, numpy as np
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.join(os.getcwd(), 'scripts/production'))
import e2e_validation as E
from jetfit.mcmc.parameters import Parameters
for ev, bands in (("140506A", ["uvw2","uvm2","uvw1"]), ("160131A", ["uvw1","uvm2"]), ("090424", ["uvw2","uvm2"]), ("250129A", ["uvot-u","uvot-b"])):
    obs, toml, seed, _ = E.EVENTS[ev]
    a = E.build(obs, toml, igm="inoue2014")
    m, p = a.mcmc.models, a.mcmc.params
    theta, src = E.load_theta(seed, p)
    params = p.samples_to_dict(theta)
    z = float(params['model']['z'])
    afg = m.afg_model(**params['model'], **m.afg_kw)
    times = m.obs.as_arrays.times; bnds = m.obs.as_arrays.bands; sf = m.obs.as_arrays.sflux_loc
    for b in bands:
        rows = sf & (bnds == b)
        if not rows.any(): continue
        t = np.atleast_1d(np.median(times[rows]))
        plan = m._band_plan(afg, b, t, params)
        plan_full = dict(plan); 
        samp = np.asarray(afg.spectral_flux(plan['eval_times'], plan['eval_frequencies']), float)
        m.bandpass_nodes_backup = m.bandpass_nodes
        # rebuild intrinsic on the full grid via _finish_band pieces
        tot = m._finish_band(plan, samp)[0]
        cut = plan['wavelength'] < 911.8 * (1 + z)
        plan2 = dict(plan); plan2['attenuation'] = np.where(cut, 0.0, plan['attenuation'])
        tot_cut = m._finish_band(plan2, samp)[0]
        print(f"{ev} z={z} {b} ({src}, t={t[0]:.4g} d): share of Inoue-attenuated band flux from lambda_rest<911.8 A = {1 - tot_cut/tot:.3f}")
