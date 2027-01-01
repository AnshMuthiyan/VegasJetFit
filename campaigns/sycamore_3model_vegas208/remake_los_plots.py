#!/usr/bin/env python3
"""Rebuild saved campaign diagnostics with LOS radii and density profiles.

Use a reviewed JSON inventory with a ``runs`` list (out_dir, case_dir). Every
run is rendered in staging, backed up, and promoted only after validation.
The explicitly excluded anisotropy_density_profiles files are hash checked.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from contextlib import redirect_stdout, redirect_stderr
from datetime import datetime, UTC
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import shutil
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.cache/matplotlib'))


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rebuild(row):
    start = time.perf_counter()
    res = ROOT / row['out_dir']
    case = ROOT / row['case_dir']
    rel = res.relative_to(ROOT / 'results')
    workspace = ROOT / '.cache/los_remake' / rel
    workspace.mkdir(parents=True, exist_ok=True)
    old = res / 'plots'
    before = workspace / 'before'
    stage = workspace / ('stage_' + datetime.now(UTC).strftime('%Y%m%dT%H%M%S%f'))
    try:
        if not before.exists():
            shutil.copytree(old, before)
        if row.get('reuse_staged'):
            candidates = sorted(workspace.glob('stage_*/fit_diagnostics.json'), reverse=True)
            candidate = next((p for p in candidates if json.loads(p.read_text(encoding='utf-8')).get('radii_diagnostics', {}).get('selection_mode') == 'line_of_sight_nearest_cell'), None)
            if candidate is None:
                raise ValueError('No completed LOS staging output to promote')
            stage = candidate.parent
        else:
            shutil.copytree(old, stage)
        protected = {p.name: digest(p) for p in old.glob('anisotropy_density_profiles.*')}
        stages = set(row.get('only_stages', ('radius_vs_observer_time', 'walker_density_and_k', 'effective_k_selected')))
        if not row.get('only_stages'):
            stages.update(i['stage'] for i in row.get('theta_issues', []))
        # Saved best-fit plots may have different filenames but their radius,
        # density and effective-k stages must still all be regenerated.
        if 'free_q' in row['variant']:
            stages.add('light_curve')
        if row.get('reuse_staged'):
            summary = json.loads((stage / 'fit_diagnostics.json').read_text(encoding='utf-8'))
        else:
            with (workspace / 'rebuild.log').open('w', encoding='utf-8') as log, redirect_stdout(log), redirect_stderr(log):
                from campaigns.sycamore_3model_vegas208.plot_sycamore_case import plot_case, plot_case_from_best_fit
                if (res / 'chain.npz').exists():
                    summary = plot_case(case, res, stage, walker_profiles=0, regenerate_anisotropy=False, regenerate_stages=stages)
                else:
                    summary = plot_case_from_best_fit(case, res, stage, regenerate_anisotropy=False, regenerate_stages=stages)
        diag = summary['radii_diagnostics']
        if diag.get('selection_mode') != 'line_of_sight_nearest_cell':
            raise ValueError('Radius selection did not use the LOS')
        issues = json.loads((stage / 'plot_issues.json').read_text(encoding='utf-8'))
        # Keep findings from untouched stages; never erase a warning by merely
        # skipping the stage that produced it.
        refreshed = stages | {'model_load_and_predict', 'radii_track'}
        previous_issues = json.loads((old / 'plot_issues.json').read_text(encoding='utf-8')) if (old / 'plot_issues.json').exists() else {}
        from campaigns.sycamore_3model_vegas208.plot_sycamore_case import PlotIssueCollector
        collector = PlotIssueCollector(row['event'], row['variant'])
        for issue in issues['issues'] + [i for i in previous_issues.get('issues', []) if i['stage'] not in refreshed and i['stage'] != 'best_fit_replot']:
            collector.add(issue['severity'], issue['stage'], issue['code'], issue['message'], count=issue['count'], details=issue.get('details'))
        issues = collector.save(stage, radii_diagnostics=diag)
        old_summary = json.loads((old / 'fit_diagnostics.json').read_text(encoding='utf-8'))
        summary = {**old_summary, **summary}
        summary['plot_issues_summary'] = collector.summary()
        (stage / 'fit_diagnostics.json').write_text(json.dumps(summary, indent=2), encoding='utf-8')
        scientific_errors = [i for i in issues['issues'] if i['severity'] == 'ERROR']
        unexpected_errors = [i for i in scientific_errors if i['code'] not in ('EmptyRadiusTrack', 'NoValidWalkers')]
        if unexpected_errors:
            raise ValueError('Plot stages reported errors: ' + str(unexpected_errors))
        for name, sha in protected.items():
            if digest(stage / name) != sha or digest(old / name) != sha:
                raise ValueError(f'Protected anisotropy plot changed: {name}')
        # Keep chain/posterior corner plots byte-identical: angular selection
        # changes neither their input samples nor their intended meaning.
        changed = []
        for p in stage.iterdir():
            if not p.is_file() or p.name in protected or p.name.startswith('corner_') or p.name == 'posterior_parameters.csv':
                continue
            destination = old / p.name
            if not destination.exists() or digest(p) != digest(destination):
                shutil.copy2(p, destination)
                changed.append(p.name)
        copies = ROOT / 'results/by_burst/manifest.json'
        if copies.exists():
            for entry in json.loads(copies.read_text(encoding='utf-8'))['runs']:
                if entry['source_out_dir'] == row['out_dir']:
                    copy_dir = ROOT / entry['dest_dir'] / 'plots'
                    copy_dir.mkdir(parents=True, exist_ok=True)
                    for name in changed:
                        shutil.copy2(old/name, copy_dir/name)
        return dict(**row, ok=True, elapsed_seconds=time.perf_counter()-start,
                    regenerated_stages=sorted(stages),
                    changed_files=changed, radii_diagnostics=diag,
                    issues_summary=summary['plot_issues_summary'],
                    effective_k=summary.get('effective_k_over_light_curve'),
                    new_min_pc=summary['model_mapped_radius_min_pc'], new_max_pc=summary['model_mapped_radius_max_pc'],
                    scientific_status=('los_unavailable' if diag['finite_interpolated_points'] == 0 else 'partial_los' if diag['finite_interpolated_points'] < diag['requested_points'] else 'complete_los'),
                    scientific_errors=scientific_errors,
                    protected_anisotropy_sha256=protected)
    except Exception as exc:
        (workspace / 'failure.txt').write_text(traceback.format_exc(), encoding='utf-8')
        return dict(**row, ok=False, elapsed_seconds=time.perf_counter()-start,
                    error=f'{type(exc).__name__}: {exc}', log=str(workspace / 'rebuild.log'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--inventory', type=Path, default=ROOT / '.cache/los_inventory.json')
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--event')
    parser.add_argument('--variant')
    parser.add_argument('--limit', type=int)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--promote-staged', action='store_true', help='Publish completed staged LOS plots, including explicit missing-trajectory diagnostics.')
    args = parser.parse_args()
    inventory = json.loads(args.inventory.read_text(encoding='utf-8'))
    tasks = inventory['runs']
    report = ROOT / 'results/reports/los_plot_remake_manifest.json'
    report.parent.mkdir(parents=True, exist_ok=True)
    previous = json.loads(report.read_text(encoding='utf-8')).get('results', []) if report.exists() else []
    completed = {r['out_dir'] for r in previous if r['ok']} if args.resume else set()
    tasks = [r for r in tasks if r['out_dir'] not in completed
             and (not args.event or r['event'] == args.event)
             and (not args.variant or r['variant'] == args.variant)]
    if args.limit:
        tasks = tasks[:args.limit]
    if args.promote_staged:
        tasks = [dict(row, reuse_staged=True) for row in tasks]
    results = {r['out_dir']: r for r in previous}
    print(f'Rebuilding {len(tasks)} runs with {args.workers} workers', flush=True)
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=mp.get_context('spawn')) as pool:
        futures = [pool.submit(rebuild, r) for r in tasks]
        for number, future in enumerate(as_completed(futures), 1):
            result = future.result()
            results[result['out_dir']] = result
            report.write_text(json.dumps(dict(generated_utc=datetime.now(UTC).isoformat(),
                selection='theta_v, nearest angular grid cell; no angular fallback',
                excluded='anisotropy_density_profiles.*',
                inventory_count=max(len(inventory['runs']), len(results)), blocked=inventory.get('blocked', []),
                results=list(results.values())), indent=2), encoding='utf-8')
            print(f"[{number}/{len(tasks)}] {'OK' if result['ok'] else 'FAILED'} {result['out_dir']} ({result['elapsed_seconds']:.1f}s) "
                  + (str(result.get('issues_summary', '')) if result['ok'] else result['error']), flush=True)
    failures = [r for r in results.values() if not r['ok']]
    print(f'Manifest: {report}; successful={len(results)-len(failures)} failed={len(failures)}', flush=True)
    return int(bool(failures))


if __name__ == '__main__':
    raise SystemExit(main())
