#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Count the cells across every gapFill gap of a meshed case and add the result
to <case>/run_summary.json (key "gapFill"). Does nothing when the meshDict has
no gapFill entries.

Uses meshDebug -gapCells (rays from each face of the first patch to the
second); faces whose count differs from cellsAcrossGap go to the face set
gapCellsOffTarget, which the GUI Debug tab lists.

    tools/summary/add_gapfill.py <case> [meshDebug executable]
"""
import json
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'schema'))
from foamdict import load  # noqa: E402


def main():
    case = Path(sys.argv[1]).resolve()
    exe = sys.argv[2] if len(sys.argv) > 2 else shutil.which('meshDebug')
    md = load(case / 'system' / 'meshDict')
    gaps = md.get('gapFill') or {}
    if not isinstance(gaps, dict) or not gaps:
        return 0
    if not exe:
        print('add_gapfill: meshDebug not found', file=sys.stderr)
        return 1
    results = {}
    for name, entry in gaps.items():
        if not isinstance(entry, dict):
            continue
        patches = entry.get('patches') or []
        if len(patches) != 2 or patches[0] == patches[1]:
            results[name] = {'error': 'The written check needs two distinct patch names.'}
            continue
        cells = int(entry.get('cellsAcrossGap', 6))
        out = case / ('gapcells_%s.json' % name)
        cmd = [exe, '-case', str(case), '-gapCells', str(out),
               '-gapPatches', '(%s)' % ' '.join(patches), '-target', str(cells), '-limit', '50']
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode or not out.exists():
            results[name] = {'error': (r.stdout + r.stderr)[-400:]}
            continue
        res = json.loads(out.read_text())
        hist = res.get('histogram', {})
        reached = res.get('reached', 0)
        res['onTarget'] = int(hist.get(str(cells), 0))
        res['onTargetFraction'] = res['onTarget'] / reached if reached else 0.0
        res['belowTarget'] = sum(n for k, n in hist.items() if int(k) < cells)
        results[name] = res
        print('gapFill %s reached %d/%d faces, %d below target, %d exactly at %d cells, histogram %s'
              % (name, reached, res['faces'], res['belowTarget'], res['onTarget'], cells, hist))
    path = case / 'run_summary.json'
    summary = json.loads(path.read_text()) if path.exists() else {}
    summary['gapFill'] = results
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(summary, indent=1) + '\n')
    tmp.replace(path)
    return 0


if __name__ == '__main__':
    sys.exit(main())
