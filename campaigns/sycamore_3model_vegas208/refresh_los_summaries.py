#!/usr/bin/env python3
"""Refresh downstream galleries, comparisons, reports, and by-burst copies."""
from __future__ import annotations

import argparse
from datetime import datetime, UTC
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
os.environ.setdefault('MPLCONFIGDIR', str(ROOT / '.cache/matplotlib'))
os.environ['OMP_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--galleries-only', action='store_true')
    parser.add_argument('--reports-only', action='store_true')
    parser.add_argument('--resume', action='store_true')
    args = parser.parse_args()
    work = ROOT / '.cache/los_remake'
    logs = work / 'summary_logs'
    logs.mkdir(parents=True, exist_ok=True)
    backup = work / 'summary_before'
    backup.mkdir(exist_ok=True)
    # Preserve existing reports and derived figures before regenerating them.
    candidates = [ROOT/'results/reports', ROOT/'results/best_category_analysis']
    candidates += list((ROOT/'results').glob('sycamore_*/analysis'))
    for source in candidates:
        dest = backup / source.relative_to(ROOT/'results')
        if source.is_dir() and not dest.exists():
            shutil.copytree(source, dest)
    results = []
    manifest = ROOT/'results/reports/los_summary_refresh_manifest.json'
    if args.resume and manifest.exists():
        results = json.loads(manifest.read_text(encoding='utf-8'))['results']
    done = {r['name'] for r in results if r['ok']}
    script_root = 'campaigns/sycamore_3model_vegas208/'
    jobs = []
    if not args.reports_only:
        groups = [
            ('sycamore_3model_vegas208','wall_free_q'),
            ('sycamore_3model_vegas208','wall_free_q_log'),
            ('sycamore_160131A_vegas208','wall_free_q_log'),
            ('sycamore_wave_v2_vegas208','wall_free_q_log'),
        ]
        for campaign, variant in groups:
            output = ROOT/'results'/campaign/'analysis'/f'{variant}_csm_visuals'
            jobs.append((campaign+'_'+variant+'_galleries', [script_root+'plot_free_q_csm_visuals.py',
                '--results-root', str(ROOT/'results'/campaign), '--variant', variant, '--out-dir', str(output)]))
    if not args.galleries_only:
        jobs += [
            ('baseline_analysis', [script_root+'analyze_sycamore_campaign.py']),
            ('baseline_reports', [script_root+'build_sycamore_pdf_reports.py']),
            ('campaign_reports', [script_root+'build_campaign_reports.py']),
            ('best_category_reports', [script_root+'build_best_category_reports.py']),
            ('by_burst_copies', [script_root+'build_by_burst_results.py']),
            ('inventory', [script_root+'build_burst_inventory_html.py']),
        ]
        # The refreshed omega report sources include the new LOS overlays.
        latex = shutil.which('pdflatex')
        for tex in sorted((ROOT/'results/reports').glob('omega_sensitivity_wall_q1*_report.tex')):
            jobs.append((tex.stem+'_compile', [latex, '-interaction=nonstopmode', '-halt-on-error', tex.name]))
    for name, command in jobs:
        if name in done:
            continue
        start = time.perf_counter()
        logpath = logs/(name+'.log')
        with logpath.open('w',encoding='utf-8') as log:
            cwd = ROOT/'results/reports' if name.endswith('_compile') else ROOT
            cmd = command if name.endswith('_compile') else [sys.executable, *command]
            result = subprocess.run(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT)
            if name.endswith('_compile') and result.returncode == 0:
                result = subprocess.run(cmd, cwd=cwd, stdout=log, stderr=subprocess.STDOUT)
        record = dict(name=name, ok=result.returncode==0, exit_code=result.returncode,
                      elapsed_seconds=time.perf_counter()-start, log=str(logpath))
        results = [r for r in results if r['name'] != name] + [record]
        manifest.write_text(json.dumps(dict(generated_utc=datetime.now(UTC).isoformat(), results=results),indent=2),encoding='utf-8')
        print(('OK ' if record['ok'] else 'FAILED ')+name+f" ({record['elapsed_seconds']:.1f}s)",flush=True)
        if not record['ok']:
            print(logpath.read_text(encoding='utf-8',errors='replace')[-5000:],flush=True)
    return int(any(not r['ok'] for r in results))


if __name__ == '__main__':
    raise SystemExit(main())
