#!/usr/bin/env python3
"""Audit rebuilt LOS diagnostics, preserved exclusions, and published copies."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import argparse
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--refresh-best-wall-report', action='store_true')
    args=parser.parse_args()
    if args.refresh_best_wall_report:
        with (ROOT/'.cache/los_remake/final_wall_report.log').open('w',encoding='utf-8') as log:
            subprocess.run([sys.executable, 'campaigns/sycamore_3model_vegas208/build_best_category_reports.py',
                            '--categories', 'best_wall_fixed_q'], cwd=ROOT, stdout=log,stderr=subprocess.STDOUT,check=True)
            for script in ('build_by_burst_results.py','build_burst_inventory_html.py'):
                subprocess.run([sys.executable, 'campaigns/sycamore_3model_vegas208/'+script],
                               cwd=ROOT, stdout=log, stderr=subprocess.STDOUT, check=True)
    manifest = json.loads((ROOT/'results/reports/los_plot_remake_manifest.json').read_text(encoding='utf-8'))
    copies = json.loads((ROOT/'results/by_burst/manifest.json').read_text(encoding='utf-8'))
    by_source = {r['source_out_dir']: r for r in copies['runs']}
    failures, incomplete, missing_walkers, residual_changes = [], [], [], []
    protected = copied = files = 0
    for row in manifest['results']:
        result = ROOT/row['out_dir']
        plots = result/'plots'
        diag = json.loads((plots/'fit_diagnostics.json').read_text(encoding='utf-8'))
        rd = diag['radii_diagnostics']
        if not row['ok'] or rd.get('selection_mode') != 'line_of_sight_nearest_cell' or rd.get('angular_fallback_used'):
            failures.append([row['out_dir'], 'incorrect LOS selection or incomplete render'])
        if row['has_chain']:
            with (plots/'posterior_parameters.csv').open(encoding='utf-8', newline='') as f:
                theta_row = next(r for r in csv.DictReader(f) if r['name']=='theta_v')
            target = float(theta_row['selected_sample'])
            if 'LOG' in theta_row['scale'].upper():
                target = 10**target
        else:
            target = json.loads((result/'best_fit.json').read_text(encoding='utf-8'))['model']['theta_v']
        if not math.isclose(rd['target_theta_rad'], target, rel_tol=1e-10, abs_tol=1e-14):
            failures.append([row['out_dir'], 'LOS target differs from saved selected sample'])
        if rd['finite_interpolated_points'] < rd['requested_points']:
            incomplete.append(dict(run=row['out_dir'], finite=rd['finite_interpolated_points'], requested=rd['requested_points']))
        walkers = (diag.get('effective_k_over_light_curve') or {}).get('walkers') or {}
        if walkers.get('missing_samples'):
            missing_walkers.append(row['out_dir'])
            with (plots/'walker_effective_k.csv').open(encoding='utf-8',newline='') as f:
                if list(csv.DictReader(f)):
                    failures.append([row['out_dir'], 'missing walker samples but stale numeric walker CSV remains'])
        for name, expected in row.get('protected_anisotropy_sha256',{}).items():
            protected += 1
            if sha(plots/name) != expected:
                failures.append([row['out_dir'], 'excluded anisotropy changed: '+name])
        original = ROOT/'.cache/los_remake'/result.relative_to(ROOT/'results')/'before/fit_diagnostics.json'
        old = json.loads(original.read_text(encoding='utf-8'))
        for key in ('median_abs_residual_in_quoted_sigma','p90_abs_residual_in_quoted_sigma'):
            if key in old and not math.isclose(diag[key],old[key],rel_tol=1e-9,abs_tol=1e-10):
                residual_changes.append(dict(run=row['out_dir'],metric=key,before=old[key],after=diag[key],
                    input_points_before=old.get('included_points'), input_points_after=diag.get('included_points'),
                    native_binary_changed=old.get('native_sha256') != diag.get('native_sha256')))
        copy = by_source.get(row['out_dir'])
        if copy is None:
            failures.append([row['out_dir'],'missing by-burst copy'])
        for name in ('radius_vs_observer_time.pdf','walker_density_profiles.pdf','walker_effective_k.pdf','fit_diagnostics.json','plot_issues.json'):
            path = plots/name
            files += 1
            if not path.is_file() or not path.stat().st_size:
                failures.append([row['out_dir'],'missing output: '+name])
            elif copy:
                dest=ROOT/copy['dest_dir']/'plots'/name
                if not dest.exists() or sha(dest) != sha(path):
                    failures.append([row['out_dir'],'stale by-burst copy: '+name])
                else:
                    copied += 1
    summaries=json.loads((ROOT/'results/reports/los_summary_refresh_manifest.json').read_text(encoding='utf-8'))
    for item in summaries['results']:
        if not item['ok']:
            failures.append([item['name'],'downstream refresh failed'])
    payload=dict(runs=len(manifest['results']),checked_primary_outputs=files,matching_by_burst_outputs=copied,
                 unchanged_excluded_anisotropy_files=protected,incomplete_los_tracks=incomplete,
                 missing_original_walker_samples=missing_walkers,residual_metric_changes=residual_changes,
                 failures=failures)
    output=ROOT/'results/reports/los_plot_remake_validation.json'
    output.write_text(json.dumps(payload,indent=2),encoding='utf-8')
    print(json.dumps(payload,indent=2))
    return bool(failures)


if __name__=='__main__':
    raise SystemExit(main())
