#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""What-if runs: layer requests no mesher can meet, for every layer method with and without cut cells.

    tests/whatif/run.py [--build DIR] [--threads 16] [--work DIR] [--shapes naca_te,cube_rotated]
                        [--requests many_layers,ratio_3] [--methods legacyEnhanced] [--timeout 10]

A user who asks for more than a method can make should get a valid mesh, a plain message saying what was
asked and what was made, and should not wait much longer than for a request the method can meet. Each
request below is run through tests/layers_matrix/run.py (same shapes, same judging) and compared with the
sensible request (5 layers, ratio 1.3, first cell a fifth of the wall cell):

  sensible      5 layers, ratio 1.3, first cell 0.2 wall cells              (the reference for the times)
  many_layers   40 layers, ratio 1.3, first cell 0.2 wall cells             (a stack of thousands of cells)
  ratio_3       8 layers, ratio 3, first cell 0.05 wall cells               (growth no solver wants)
  thick_first   5 layers, ratio 1.3, first cell 1.5 wall cells              (first cell thicker than the cell)
  thin_first    15 layers, ratio 1.2, first cell 0.0005 wall cells          (very thin first cell)
  every_patch   the sensible request on every patch, far field included
  rows_50       sensible, with layerCellRows 50 (legacy enhanced and constraint planner only)

Per run: outcome, mesher time and its ratio to the sensible request's time, cells, stack made of asked,
and the mesher's own messages about what it could not do (lines with "fall", "cannot", "asked", "reduced").
Result: <work>/whatif.md and whatif.json.
"""
import argparse
import json
import re
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
REQUESTS = {
    'sensible': [],
    'many_layers': ['--layers', '40,1.3,0.2'],
    'ratio_3': ['--layers', '8,3,0.05'],
    'thick_first': ['--layers', '5,1.3,1.5'],
    'thin_first': ['--layers', '15,1.2,0.0005'],
    'every_patch': ['--every-patch'],
    'rows_50': ['--rows', '50', '--only', 'method=legacyEnhanced,constraintPlanner'],
}
SAYS = re.compile(r'(?i)(fall|cannot|could not|asked|reduced|not possible|too (thick|thin|many)|refus|give[s]? up|left (whole|unsplit)|stay whole)')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', default=str(REPO / 'build-of14'))
    ap.add_argument('--threads', type=int, default=16)
    ap.add_argument('--work', default=str(REPO / 'work' / 'whatif'))
    ap.add_argument('--shapes', default='naca_te,cube_rotated')
    ap.add_argument('--requests', default=','.join(REQUESTS))
    ap.add_argument('--timeout', type=int, default=10)
    ap.add_argument('--methods', default='', help='only these layer methods (comma-separated)')
    a = ap.parse_args()
    work = Path(a.work); work.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in a.requests.split(','):
        d = work / name
        cmd = [sys.executable, str(REPO / 'tests' / 'layers_matrix' / 'run.py'), '--build', a.build, '--threads', str(a.threads),
               '--work', str(d), '--timeout', str(a.timeout), '--stall', str(max(3, a.timeout // 2))]
        extra = list(REQUESTS[name])
        only = 'shape=' + a.shapes
        if '--only' in extra:
            i = extra.index('--only'); only = [only, extra[i + 1]]; del extra[i:i + 2]
        else:
            only = [only]
        if a.methods:
            only = [w for w in only if not w.startswith('method=')] + ['method=' + ','.join(
                m for m in a.methods.split(',') if not any(w.startswith('method=') and m not in w for w in only))]
        t0 = time.time()
        subprocess.run(cmd + extra + ['--only'] + only, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        rep = json.loads((d / 'report.json').read_text()) if (d / 'report.json').exists() else {'rows': []}
        for r in rep['rows']:
            log = d / ('%s__%s__%s' % (r['shape'], r['method'], r['cut'])) / 'log.cartesianMesh'
            said = []
            if log.exists():
                for line in log.read_text(errors='replace').splitlines():
                    if SAYS.search(line) and not re.match(r'^(CFMITCH|BL|REFINE|\[|  )', line) and len(line) < 400:
                        said.append(line.strip())
            rows.append({'request': name, 'shape': r['shape'], 'method': r['method'], 'cut': r['cut'], 'outcome': r['outcome'],
                         'detail': r.get('detail', ''), 'cells': r.get('cells'), 'meshSeconds': r.get('meshSeconds'),
                         'stackRatioMin': r.get('stackRatioMin'), 'passes': (re.search(r'qualityPasses=(\d+)', r.get('status') or '') or [None, None])[1],
                         'said': list(dict.fromkeys(said))[:6], 'nSaid': len(said)})
        print('%-12s %d runs, %.0f s' % (name, len(rep['rows']), time.time() - t0), flush=True)
    ref = {(r['shape'], r['method'], r['cut']): r['meshSeconds'] for r in rows if r['request'] == 'sensible'}
    for r in rows:
        b = ref.get((r['shape'], r['method'], r['cut']))
        r['timesSensible'] = round(r['meshSeconds'] / b, 1) if b and r['meshSeconds'] else None
    (work / 'whatif.json').write_text(json.dumps(rows, indent=1))
    out = ['| request | shape | method | cut | outcome | time [s] | x sensible | passes | cells | stack made/asked | messages |', '|---|---|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        out.append('| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d |' % (
            r['request'], r['shape'], r['method'], r['cut'], r['outcome'], r['meshSeconds'], r['timesSensible'], r['passes'], r['cells'],
            '%.2f' % r['stackRatioMin'] if r['stackRatioMin'] is not None else '-', r['nSaid']))
    (work / 'whatif.md').write_text('\n'.join(out) + '\n')
    slow = sorted([r for r in rows if r['timesSensible'] and r['timesSensible'] >= 3], key=lambda r: -r['timesSensible'])
    print('\nruns three or more times slower than the sensible request: %d' % len(slow))
    for r in slow[:25]:
        print('  %-12s %-13s %-18s cut %-3s %-9s %7.1f s  x%-5s passes %s cells %s' % (r['request'], r['shape'], r['method'], r['cut'], r['outcome'], r['meshSeconds'], r['timesSensible'], r['passes'], r['cells']))
    bad = [r for r in rows if r['outcome'] not in ('PASS', 'REFUSED')]
    print('runs that do not end with a valid mesh: %d' % len(bad))
    for r in bad[:40]:
        print('  %-12s %-13s %-18s cut %-3s %-9s %s' % (r['request'], r['shape'], r['method'], r['cut'], r['outcome'], (r['detail'] or '')[:60]))


if __name__ == '__main__':
    main()
