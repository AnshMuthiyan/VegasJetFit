#!/usr/bin/env python3
"""Refresh radius-dependent omega-sweep plots without refitting saved samples."""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import shutil
import sys
import tomllib

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ['OMP_NUM_THREADS'] = '1'
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.cache/matplotlib'))
import numpy as np
from jetfit.ampy import Ampy
from jetfit.mcmc.parameters import Parameters
from jetfit.models.powerlawVegas import powerlawVegasModel
from campaigns.spheroid_wall_vegas208.plot_vegas208_wall_fit import _uniform_radius_grid, compute_effective_k
from campaigns.sycamore_3model_vegas208.plot_sycamore_case import PlotIssueCollector
from campaigns.sycamore_3model_vegas208 import run_omega_sensitivity as sweep


def refresh(out_root):
    backup = ROOT / '.cache/los_remake/summary_before' / out_root.relative_to(ROOT / 'results')
    if not backup.exists():
        shutil.copytree(out_root, backup)
    with (backup / 'omega_sensitivity_summary.csv').open(encoding='utf-8', newline='') as f:
        rows = list(csv.DictReader(f))
    for row in rows:
        for key, value in list(row.items()):
            if key == 'is_best':
                row[key] = value == 'True'
            elif key not in ('event', 'variant', 'status'):
                row[key] = float(value)
    grid = sorted({r['omega'] for r in rows if not r['is_best']})
    colors = sweep.omega_color_map(grid)
    burst_meta = []
    for event, variant, campaign in sweep.BURST_SPECS:
        brows = [r for r in rows if r['event'] == event]
        if not brows:
            continue
        case = ROOT / 'campaigns' / campaign / 'cases' / event / variant
        result = ROOT / 'results' / campaign / event / variant
        bdir = out_root / event
        meta = json.loads((case / 'case.json').read_text(encoding='utf-8'))
        config = tomllib.loads((case / 'model.toml').read_text(encoding='utf-8'))
        params = Parameters.from_toml(config)
        with (result / 'plots/posterior_parameters.csv').open(encoding='utf-8', newline='') as f:
            post = {r['name']: float(r['selected_sample']) for r in csv.DictReader(f)}
        vector = np.asarray([post[p.name] for p in params.fitting])
        pdict = params.samples_to_dict(vector)
        mkw = {'request_anchor_seconds': meta['anchor_seconds']} if meta.get('anchor_seconds') is not None else {}
        issues = PlotIssueCollector(event, variant)
        old_issues = json.loads((backup / event / 'plot_issues.json').read_text(encoding='utf-8'))
        for issue in old_issues['issues']:
            if issue['code'] == 'radii_track_fallback':
                continue
            issues.add(issue['severity'], issue['stage'], issue['code'], issue['message'], count=issue['count'], details=issue.get('details'))
        with issues.stage('los_radius_refresh', fatal=True):
            ampy = Ampy(case / 'obs.csv', params, model_kw=mkw, bandpass_integration=meta.get('bandpass_integration', 'none'))
            ag = ampy.mcmc.models.afg_model(**pdict['model'], **ampy.mcmc.models.afg_kw)
            ot = ampy.obs.as_arrays.times
            ot = ot[np.isfinite(ot) & (ot > 0)]
            mt = np.geomspace(float(ot.min()), float(ot.max()), 160)
            radius, diag = powerlawVegasModel.radii(ag, mt, return_diagnostics=True)
            if not np.isfinite(radius).all():
                issues.add('WARNING', 'los_radius_refresh', 'LOSPartialRadiusTrack',
                           f"LOS radius coverage is {diag['finite_interpolated_points']}/{diag['requested_points']} times; no angular fallback.")
            r_grid = _uniform_radius_grid(radius)
            theta_v = float(pdict['model']['theta_v'])
            times = sweep._break_time_grid(ampy, ag, ntimes=120)
        density = {}
        cf_map = {}
        for row in brows:
            om = row['omega']
            model_params = dict(pdict['model'], omega=om)
            model = ampy.mcmc.models.afg_model(**model_params, **ampy.mcmc.models.afg_kw)
            curve = np.asarray(model.number_density_cm3(r_grid, theta=theta_v))
            density['best' if row['is_best'] else om] = curve
            keff = compute_effective_k(r_grid, curve)
            row['k_eff'] = keff['k_eff_loglog_fit'] if keff else float('nan')
            if not row['is_best']:
                with issues.stage(f'los_overlay_breaks_{sweep.omega_tag(om)}'):
                    cf_map[om] = model.critical_frequencies(times)
        best_row = next(r for r in brows if r['is_best'])
        rb = float(pdict['model']['R_bubble'])
        grid_vals = {p['name']: p['value'] for p in config.get('model', []) if p['name'].startswith('vegas_resolution_')}
        complete = diag['finite_interpolated_points'] == diag['requested_points']
        inside = bool(r_grid.size and r_grid.min() <= rb <= r_grid.max())
        bm = dict(event=event, variant=variant, campaign=campaign,
                  omega_best=best_row['omega'], r_bubble_cm=rb, r_bubble_pc=rb/sweep.PC_CM,
                  n_bubble=pdict['model']['n_bubble'],
                  r_min_pc=float(r_grid.min())/sweep.PC_CM if r_grid.size else float('nan'), r_max_pc=float(r_grid.max())/sweep.PC_CM if r_grid.size else float('nan'),
                  wall_in_range=True if inside else False if complete else None,
                  radius_coverage=f"{diag['finite_interpolated_points']}/{diag['requested_points']} LOS times",
                  nmap_best=best_row['nmap'], nmap_saved=json.loads((result/'completed.json').read_text())['nmap'],
                  included_points=int(ampy.obs.as_arrays.values.size),
                  grid_str=','.join(f"{grid_vals.get('vegas_resolution_'+name,0):g}" for name in ('phi','theta','t')))
        with issues.stage('los_overlay'):
            sweep._save_burst_overlay(bdir/'overlay.pdf', event, variant, best_row['omega'], rb,
                                     r_grid, density, times, cf_map, brows, grid, colors,
                                     coverage_note=bm['radius_coverage'])
        bm['plot_issues'] = issues.save(bdir, radii_diagnostics=diag)
        burst_meta.append(bm)
        print(out_root.name, event, 'LOS overlay refreshed', flush=True)
    with (out_root/'omega_sensitivity_summary.csv').open('w',encoding='utf-8',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)
    sweep._save_overview_plot(out_root/'overview_omega_sensitivity.pdf', rows, burst_meta, grid)
    reports = ROOT/'results/reports'
    sweep._write_latex_report(reports/f'{out_root.name}_report.tex',out_root,reports,burst_meta,rows,grid,out_root.name)
    (out_root/'los_refresh_manifest.json').write_text(json.dumps(dict(selection='line_of_sight_nearest_cell',burst_meta=burst_meta),indent=2),encoding='utf-8')


if __name__ == '__main__':
    for root in sorted((ROOT/'results').glob('omega_sensitivity_wall_q1*')):
        if root.is_dir() and (root/'omega_sensitivity_summary.csv').is_file():
            refresh(root)
