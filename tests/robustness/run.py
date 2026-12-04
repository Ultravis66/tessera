#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run the edge-case geometries of cases.py through the mesher and say what came out.

    tests/robustness/run.py [--build DIR] [--threads N] [--paths snapped,cut,...] [--work DIR] [case ...]

Each case is meshed with the settings a new case gets in the GUI (cell size: a fortieth of the
geometry's diagonal, patch types from the names; boundary cells half of that, where the GUI
suggests a quarter, to keep the runs short), on each of
the mesher's paths:

    snapped         the default: cells snapped to the surface, no layers
    snapped_layers  the same with 3 boundary layers on the body
    cut             cut cells (cutCell enabled), no layers
    cut_layers      cut cells with 5 offset layers on the body
    cut_tri         cut cells with cutThinParts and recoverSharpEdges (not in the default set)
    cut_tri_layers  the same with 5 offset layers
    cut_planner_layers  cut cells with 3 sheet layers by the constraint planner (not in the default set)
    cut_legacy_layers   cut cells with 3 sheet layers by legacy enhanced (not in the default set)

The result of a run is its STATUS line (tests/tools/run_mesher.sh), the cell count, the time,
and how far the meshed volume is from the exact fluid volume where cases.py knows it: checkMesh
does not see a mesh that has lost part of its domain or filled a gap. A table goes to stdout
and to <work>/report.md; every run's files stay in <work>/<case>__<path>.

The wetted area of the body is compared too (the area of the mesh's 'body' patch against the
area of the body's triangles, or the area cases.py gives where parts of the surface are not
wetted): a plate thinner than a cell can vanish without the volume noticing.

A run counts as GOOD when the mesher finished, checkMesh passed, the volume is within 1 %
(2 % where the body is thin against the cells) and the body's area within 10 %; FAIL(n) /
CRASH / TIMEOUT / STALL are what run_mesher.sh reports; LOST means a mesh that passes
checkMesh with the wrong volume, AREA one with the wrong body area (a body missing, cut off or
doubled). --recheck judges the runs already on disk again without meshing.
"""
import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import cases as C     # noqa: E402

SYSTEM = REPO / 'tests' / 'regression' / 'cases' / 'naca0012_offset_layers' / 'system'
PATHS = ['snapped', 'snapped_layers', 'cut', 'cut_layers']
HEADER = 'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }\n'


def write_stl(path, solids):
    with open(path, 'w') as o:
        for name, tris in solids:
            o.write('solid %s\n' % name)
            for a, b, c in tris:
                n = np.cross(b - a, c - a)
                ln = np.linalg.norm(n)
                n = n / ln if ln > 0 else np.zeros(3)
                o.write(' facet normal %.9g %.9g %.9g\n  outer loop\n' % tuple(n))
                for p in (a, b, c):
                    o.write('   vertex %.17g %.17g %.17g\n' % tuple(p))
                o.write('  endloop\n endfacet\n')
            o.write('endsolid %s\n' % name)


def mesh_dict(case, path):
    pts = np.array([p for _, ts in case['solids'] for t in ts for p in t])
    diagonal = float(np.linalg.norm(pts.max(0) - pts.min(0)))
    # as the GUI suggests for a new case: a fortieth of the diagonal, at most a tenth of the narrowest extent
    h = float('%.3g' % min(diagonal / 40, float((pts.max(0) - pts.min(0)).min()) / 10))
    # (the GUI suggests a quarter; half keeps a run at about 100 000 cells and 20 seconds)
    hb = float('%.3g' % (h / 2))
    names = [n for n, _ in case['solids']]
    entries = ''.join('        %-8s { newName %s; type %s; }\n' % (n, n, 'wall' if n == 'body' else 'patch') for n in names)
    text = HEADER + 'surfaceFile "constant/geom.stl";\nmaxCellSize %g;\nboundaryCellSize %g;\n' % (h, hb)
    text += 'renameBoundary\n{\n    newPatchNames\n    {\n%s    }\n}\n' % entries
    if path.startswith('cut_tri'):
        text += 'cutCell { enabled true; cutThinParts yes; recoverSharpEdges yes; }\n'
    elif path.startswith('cut'):
        text += 'cutCell { enabled true; }\n'
    if path in ('cut_layers', 'cut_tri_layers'):
        text += ('boundaryLayers\n{\n    boundaryLayerArchitecture offsetLayers;\n    patchBoundaryLayers\n    {\n'
                 '        body { nLayers 5; thicknessRatio 1.2; maxFirstLayerThickness %g; }\n    }\n}\n' % (0.1 * hb))
    if path == 'snapped_layers':
        text += 'boundaryLayers\n{\n    patchBoundaryLayers\n    {\n        body { nLayers 3; thicknessRatio 1.2; }\n    }\n}\n'
    if path in ('cut_planner_layers', 'cut_legacy_layers'):
        text += ('boundaryLayers\n{\n    boundaryLayerArchitecture %s;\n    patchBoundaryLayers\n    {\n'
                 '        body { nLayers 3; thicknessRatio 1.2; }\n    }\n}\n'
                 % ('constraintPlanner' if path == 'cut_planner_layers' else 'legacyEnhanced'))
    return text, h, hb


def body_area(d):
    """The area of the mesh's body patch (None without a mesh)."""
    sys.path.insert(0, str(REPO / 'tools' / 'summary'))
    try:
        from layer_report import Mesh
        m = Mesh(str(d))
        return sum(float(m.fMag[q['start']:q['start'] + q['n']].sum()) for q in m.patches if q['name'] == 'body')
    except Exception:
        return None


def exact_area(case):
    if 'area' in case:
        return case['area']
    if case['volume'] is None:
        return None
    return float(sum(0.5 * np.linalg.norm(np.cross(b - a, c - a)) for n, ts in case['solids'] if n == 'body' for a, b, c in ts))


def run_one(name, path, args):
    case = C.CASES[name]()
    d = Path(args.work) / ('%s__%s' % (name, path))
    secs = 0.0
    if not args.recheck:
        if d.exists():
            shutil.rmtree(d)
        (d / 'constant').mkdir(parents=True)
        shutil.copytree(SYSTEM, d / 'system')
        write_stl(d / 'constant' / 'geom.stl', case['solids'])
        text, h, hb = mesh_dict(case, path)
        (d / 'system' / 'meshDict').write_text(text)
        t0 = time.time()
        subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(d), str(args.build), str(args.threads),
                        str(args.timeout), str(args.stall)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       env=dict(__import__('os').environ, EXTENDED='0', LAYER_REPORT='0'))
        secs = time.time() - t0
    status = (d / 'STATUS').read_text().strip() if (d / 'STATUS').exists() else 'NO STATUS'
    word = status.split()[0] if status else 'NO'
    cells = re.search(r'cells=(\d+)', status)
    vol = None
    log = d / 'log.checkMesh'
    if log.exists():
        m = re.search(r'Total volume = ([-\d.eE+]+)', log.read_text(errors='replace'))
        if m:
            vol = float(m.group(1).rstrip('.'))
    out = dict(case=name, path=path, status=word, cells=int(cells.group(1)) if cells else None, seconds=round(secs, 1),
               volume=vol, exact=case['volume'], expect=case['expect'], line=status[:200])
    err = None
    if vol is not None and case['volume']:
        err = vol / case['volume'] - 1
    out['volumeError'] = err
    tol = 0.02 if name in ('thin_plate', 'thin_plate_tilted', 'torus_thin', 'needle_triangles', 'flat_disc', 'many_spheres') else 0.01
    area, want = (body_area(d) if word == 'PASS' else None), exact_area(case)
    out['bodyArea'], out['exactArea'] = area, want
    aerr = (area / want - 1) if (area is not None and want) else None
    out['areaError'] = aerr
    if word == 'PASS':
        if err is not None and abs(err) > tol:
            out['verdict'] = 'LOST'
        elif aerr is not None and abs(aerr) > 0.10:
            out['verdict'] = 'AREA'
        else:
            out['verdict'] = 'GOOD'
    else:
        out['verdict'] = word
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('names', nargs='*')
    ap.add_argument('--build', default=str(REPO / 'build-of14'))
    ap.add_argument('--threads', type=int, default=3)
    ap.add_argument('--paths', default=','.join(PATHS))
    ap.add_argument('--work', default=str(REPO / 'work' / 'robustness'))
    ap.add_argument('--timeout', type=int, default=10, help='minutes per run')
    ap.add_argument('--stall', type=int, default=5, help='minutes without output')
    ap.add_argument('--recheck', action='store_true', help='judge the runs on disk again, without meshing')
    args = ap.parse_args()
    names = args.names or list(C.CASES)
    paths = [p for p in args.paths.split(',') if p]
    Path(args.work).mkdir(parents=True, exist_ok=True)
    rows = []
    for name in names:
        for path in paths:
            r = run_one(name, path, args)
            rows.append(r)
            ve = '' if r['volumeError'] is None else '%+.2f %%' % (100 * r['volumeError'])
            ae = '' if r['areaError'] is None else '  body area %+.1f %%' % (100 * r['areaError'])
            print('%-26s %-15s %-9s cells %-8s %6.1f s  volume %s%s' % (name, path, r['verdict'], r['cells'] or '-', r['seconds'], ve, ae), flush=True)
    (Path(args.work) / 'report.json').write_text(json.dumps(rows, indent=1))
    lines = ['| case | ' + ' | '.join(paths) + ' | what a good result is |', '|---|' + '---|' * (len(paths) + 1)]
    for name in names:
        cells = []
        for path in paths:
            r = next(x for x in rows if x['case'] == name and x['path'] == path)
            ve = '' if r['volumeError'] is None else ' V%+.1f%%' % (100 * r['volumeError'])
            ae = '' if r['areaError'] is None else ' A%+.0f%%' % (100 * r['areaError'])
            cells.append('%s%s%s' % (r['verdict'], ve, ae))
        lines.append('| %s | %s | %s |' % (name, ' | '.join(cells), C.CASES[name]()['expect']))
    good = sum(1 for r in rows if r['verdict'] == 'GOOD')
    lines.append('')
    lines.append('%d of %d runs GOOD' % (good, len(rows)))
    (Path(args.work) / 'report.md').write_text('\n'.join(lines) + '\n')
    print('\n%d of %d runs GOOD; table in %s' % (good, len(rows), Path(args.work) / 'report.md'))


if __name__ == '__main__':
    main()
