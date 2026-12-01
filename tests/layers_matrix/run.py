#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Layer-method matrix: compare the cut-cell settings for each method on a few hard shapes.

    tests/layers_matrix/run.py [--build DIR] [--threads 2] [--jobs 1] [--work DIR]
                               [--only shape=naca_te,slot method=offsetLayers cut=on]
                               [--with-rotor37 MESHDICT] [--rows N] [--compare tests/layers_matrix/baseline.json]
                               [--write-baseline FILE] [--recheck] [--timeout 10] [--stall 3]

  --build    the mesher build (default <repository>/build-of14; a worktree has none: pass one)
  --threads  mesher threads per run (default 2); --jobs runs at once (default 1: one mesher at a time)
  --work     where the runs go (default <repository>/work/layers_matrix); each run in <shape>__<method>__<cut>
  --only     filters, any of shape=a,b method=a,b cut=on,off (several words are ANDed)
  --with-rotor37  also a Rotor 37 sector row: the meshDict of a Rotor 37 case (its surface and edge file
             are read beside it, in constant/triSurface); cell sizes coarsened two-fold, the case's own
             layer request kept; not in the default set (each run may take the full time limit)
  --rows     boundaryLayers/layerCellRows for legacyEnhanced and constraintPlanner: the stack may take up to
             half of N rows of wall cells (default 1: the setting is not written; the baseline is for 1)
  --compare  a baseline (from --write-baseline): prints the rows whose outcome or numbers changed
  --recheck  judge the runs on disk again without meshing
  --timeout / --stall  minutes: the time limit of one run (10: the tip gap with offset layers takes three
             quality passes, about 8 minutes on 2 threads), and how long the log may stand still

Methods (meshDict boundaryLayers/boundaryLayerArchitecture): legacy, legacyEnhanced, constraintPlanner,
offsetLayers. Cut cells: off (no cutCell block) or on (cutCell { enabled yes; splitAtPatchJunctions yes;
cutThinParts yes; recoverSharpEdges yes; }). Offset layers always cuts. Its "off" row uses default cut
options and its "on" row adds the listed options. The report records the core and layer routes observed
in the log. The shapes are a NACA 0012 slab with a sharp trailing edge, a blade tip close under a wall,
a slot narrower than the stack, and a rotated cube (see shapes.py). Each shape asks for
the same layers on all its layered walls: 5 layers, ratio 1.3, first cell at most a fifth of the wall cell
(stack asked about 1.8 wall cells).

Per run (tests/tools/run_mesher.sh does the meshing, checkMesh and the layer report):
  outcome   PASS / FAIL (checkMesh failed; -NO-LAYERS or -LAYERS-UNSPLIT when run_mesher.sh says so) /
            STALL (time limit or log standing still: a hung untangling loop) / ERROR / CRASH /
            REFUSED (legacy with cut cells: the mesher refuses it on purpose; labelled, not failed)
  cells, worst non-orthogonality and skewness, failed checks
  layers    per layered patch (tools/summary/layer_report.py): layers made (median) of asked, first cell,
            stack made (median) of asked, share of the wall with layers; the table shows the worst patch
  stand-off tools/summary/wall_standoff.py on the shape's walls with tol = 0.2 x asked stack: area share of
            the wall with a point farther than tol off the surface, spots, the largest distance
  collapsed the mesher's BLCELLGEOM_AUDIT (legacy family): layer faces whose top lies on their base
            (zero-height layer cells), summed over the patches, last audit of the run
  wall area the mesh's wall (same patches) against the surface's: a closed gap or a lost part takes wall away
Results: <work>/report.md (table) and <work>/report.json (every number).

Examples (OpenFOAM 14 build, 2 threads: about 23 minutes for the 32 default runs, 36 more for the 8 Rotor 37 runs):
    tests/layers_matrix/run.py --build build-of14 --compare tests/layers_matrix/baseline.json
    tests/layers_matrix/run.py --build build-of14 --only shape=tip_gap,slot method=legacyEnhanced cut=on
    tests/layers_matrix/run.py --build build-of14 --with-rotor37 <rotor37 case>/system/meshDict --only shape=rotor37
A worse outcome than the baseline in any row makes --compare exit with 1. The numbers compared besides the
outcome: cells (0.5 %), stack made/asked (0.02), zero-height faces, stand-off area (0.05 points), wall area (1 %).
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / 'tools' / 'schema'))
import shapes as S        # noqa: E402
import geom               # noqa: E402  (shapes put tools/validation on the path)
from foamdict import dumps  # noqa: E402
from routing import classify_route  # noqa: E402

METHODS = ['legacy', 'legacyEnhanced', 'constraintPlanner', 'offsetLayers']
CUTS = ['off', 'on']
CUT_BLOCK = {'enabled': True, 'splitAtPatchJunctions': True, 'cutThinParts': True, 'recoverSharpEdges': True}
SYSTEM = REPO / 'tests' / 'regression' / 'cases' / 'naca0012_offset_layers' / 'system'
REFUSAL = 'cannot be combined with cut cells'
RANK = {'PASS': 0, 'REFUSED': 0, 'FAIL': 2, 'STALL': 3, 'ERROR': 4, 'CRASH': 4, 'NO': 5}


# ------------------------------------------------------------- case writing --
EVERY_PATCH = False          # --every-patch: the layer request as global entries as well
ROW_METHODS = ('legacyEnhanced', 'constraintPlanner')      # the methods that take boundaryLayers/layerCellRows


def write_case(d, shape, method, cut, rows=1):
    if d.exists():
        shutil.rmtree(d)
    (d / 'constant').mkdir(parents=True)
    shutil.copytree(SYSTEM, d / 'system')
    sh = S.SHAPES[shape]()
    ext = sh.get('format', 'fms')
    geom.write(sh['surface'], d / 'constant' / ('geometry.' + ext))
    md = {'surfaceFile': 'constant/geometry.' + ext}
    if ext == 'stl':
        # an STL carries no patch types: they go into renameBoundary
        md['renameBoundary'] = {'newPatchNames': {q['name']: {'newName': q['name'], 'type': q['type']}
                                                  for q in sh['surface'][3]}}
    md.update(sh['mesh'])
    entry = S.layer_entry(sh['wallCell'])
    md['boundaryLayers'] = {'boundaryLayerArchitecture': method,
                            'patchBoundaryLayers': {p: dict(entry) for p in sh['layered']}}
    if rows > 1 and method in ROW_METHODS:
        md['boundaryLayers']['layerCellRows'] = rows
    if EVERY_PATCH:
        # the request on every patch (inlets, outlets, symmetry planes too): the global entries
        md['boundaryLayers'].update(entry)
    if cut == 'on':
        md['cutCell'] = dict(CUT_BLOCK)
    (d / 'system' / 'meshDict').write_text(dumps(md))
    return sh


def _drop_block(text, name):
    """The dictionary text without the top-level entry `name { ... }`."""
    m = re.search(r'(?m)^%s\s*\{' % re.escape(name), text)
    if not m:
        return text
    depth, i = 0, m.end() - 1
    while i < len(text):
        depth += {'{': 1, '}': -1}.get(text[i], 0)
        if depth == 0:
            break
        i += 1
    return text[:m.start()] + text[i + 1:]


def write_rotor37(d, method, cut, src_dict, rows=1):
    """The Rotor 37 case's meshDict with cell sizes doubled, its edge refinement dropped, its layer request
    (patches, layers, first cell) kept under the method asked, and the cut-cell block of the matrix."""
    src = Path(src_dict).resolve().parent.parent
    if d.exists():
        shutil.rmtree(d)
    (d / 'constant').mkdir(parents=True)
    shutil.copytree(SYSTEM, d / 'system')
    shutil.copytree(src / 'constant' / 'triSurface', d / 'constant' / 'triSurface')
    text = Path(src_dict).read_text()
    layers = re.search(r'(?ms)^boundaryLayers\s*\{.*?patchBoundaryLayers\s*(\{.*?\n    \})', text).group(1)
    exact = 'exactFlatBoundaries' in text
    # the surface's other patches (hub, shroud, blades) would come out of an STL as type empty, which the
    # layer report skips: name them walls (the validation case sets their types after meshing)
    sf = re.search(r'surfaceFile\s+"?([^";\s]+)', text).group(1)
    if sf.lower().endswith('.stl'):
        solids = re.findall(r'(?m)^solid\s+(\S+)', (src / sf).read_text(errors='replace'))
        listed = set(re.findall(r'newName\s+(\S+);', text))
        walls = ''.join('        %s { newName %s; type wall; }\n' % (n, n) for n in dict.fromkeys(solids) if n not in listed)
        text = re.sub(r'(newPatchNames\s*\{\n)', lambda m: m.group(1) + walls, text, count=1)
    for b in ('boundaryLayers', 'cutCell', 'edgeMeshRefinement'):
        text = _drop_block(text, b)
    text = re.sub(r'(cellSize|maxCellSize)(\s+)([0-9.eE+-]+);', lambda m: '%s%s%g;' % (m.group(1), m.group(2), 2 * float(m.group(3))), text)
    more = '    layerCellRows %d;\n' % rows if rows > 1 and method in ROW_METHODS else ''
    text = text.rstrip() + '\n\nboundaryLayers\n{\n    boundaryLayerArchitecture %s;\n%s    patchBoundaryLayers\n    %s\n}\n' % (method, more, layers)
    if cut == 'on':
        text += ('cutCell\n{\n    enabled yes;\n    splitAtPatchJunctions yes;\n    cutThinParts yes;\n    recoverSharpEdges yes;\n%s}\n'
                 % ('    exactFlatBoundaries yes;\n' if exact else ''))
    (d / 'system' / 'meshDict').write_text(text)
    return rotor37_info(d)


def rotor37_info(d):
    """The layer request of a Rotor 37 run (the first patch entry of its meshDict)."""
    text = (d / 'system' / 'meshDict').read_text()
    first = float(re.search(r'maxFirstLayerThickness\s+([0-9.eE+-]+)', text).group(1))
    n = int(re.search(r'nLayers\s+(\d+)', text).group(1))
    ratio = float(re.search(r'thicknessRatio\s+([0-9.eE+-]+)', text).group(1))
    return {'standoff': 'blade', 'wallCell': 0.002, 'asked': {'nLayers': n, 'thicknessRatio': ratio, 'first': first,
                                                              'stack': S.asked_stack(first, n, ratio)}}


# --------------------------------------------------------------- measuring --
def audit(log):
    """Last BLCELLGEOM_AUDIT / BLVERTEX_AUDIT blocks of the mesher log: fully collapsed (zero-height) layer
    faces and coincident top vertices per patch."""
    out = {}
    for tag, key, rx in (('BLCELLGEOM_AUDIT', 'collapsed', r'^\s+(\S+): faces=(\d+) \| PLAIN .*?fullColl=(\d+)'),
                         ('BLVERTEX_AUDIT', 'coincident', r'^\s+(\S+): totalFaces=(\d+) .*?coincidentFaces=(\d+)')):
        blocks = [m.start() for m in re.finditer(tag, log)]
        if not blocks:
            continue
        per = {}
        for line in log[blocks[-1]:].splitlines()[1:]:
            m = re.match(rx, line)
            if not m:
                break
            per[m.group(1)] = {'faces': int(m.group(2)), key: int(m.group(3))}
        out[key] = sum(v[key] for v in per.values())
        out[key + 'PerPatch'] = {k: v for k, v in per.items() if v[key]}
        out[key + 'Audits'] = len(blocks)
    return out


def standoff(d, prefix, tol):
    try:
        p = subprocess.run([sys.executable, str(REPO / 'tools' / 'summary' / 'wall_standoff.py'), str(d), prefix,
                            '--tol', '%.6g' % tol, '--spots', '3'], capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return {'error': 'timeout'}
    (d / 'log.wallStandoff').write_text(p.stdout + p.stderr)
    t = p.stdout
    m = re.search(r'farthest point of the face\s+off the surface: median \S+, 99 % \S+, max ([\deE.+-]+) m; '
                  r'over tol: (\d+) faces, ([\d.]+) %', t)
    c = re.search(r'face centre\s+off the surface: median \S+, 99 % \S+, max ([\deE.+-]+) m; over tol: (\d+) faces, ([\d.]+) %', t)
    s = re.search(r'(\d+) spots where', t)
    a = re.search(r'(\d+) wall faces, area ([\deE.+-]+);', t)
    if not m:
        return {'error': (t + p.stderr).strip().splitlines()[-1][:200] if (t + p.stderr).strip() else 'no output'}
    out = {'tol': tol, 'pointMax': float(m.group(1)), 'pointFaces': int(m.group(2)), 'pointAreaPct': float(m.group(3)),
           'centreMax': float(c.group(1)) if c else None, 'centreAreaPct': float(c.group(3)) if c else None,
           'spots': int(s.group(1)) if s else 0}
    want = surface_area(d, prefix)
    if a and want:
        # the mesh's wall against the surface's: a closed gap or a lost part takes wall away
        out['wallArea'], out['surfaceArea'] = float(a.group(2)), want
        out['wallAreaRatio'] = float(a.group(2)) / want
    return out


def surface_area(d, prefix):
    """Area of the surface's patches whose names start with prefix (the geometry the case was meshed from)."""
    try:
        import numpy as np
        sys.path.insert(0, str(REPO / 'tools' / 'preprocess'))
        import surface as G
        sf = re.search(r'surfaceFile\s+"?([^";\s]+)', (d / 'system' / 'meshDict').read_text()).group(1)
        m = G.Model.load(d / sf)
        P, T, R = np.asarray(m.P, float), np.asarray(m.T, int), np.asarray(m.R, int)
        names = [q['name'] if isinstance(q, dict) else q[0] for q in m.patches]
        keep = np.array([names[i].startswith(prefix) for i in R])
        a = 0.5 * np.linalg.norm(np.cross(P[T[keep, 1]] - P[T[keep, 0]], P[T[keep, 2]] - P[T[keep, 0]]), axis=1)
        return float(a.sum())
    except Exception:
        return None


def judge(d, row, asked, prefix):
    status = (d / 'STATUS').read_text().strip() if (d / 'STATUS').exists() else 'NO STATUS'
    log = (d / 'log.cartesianMesh').read_text(errors='replace') if (d / 'log.cartesianMesh').exists() else ''
    row['status'] = status[:300]
    row.update(classify_route(log))
    word = status.split()[0] if status else 'NO'
    if word in ('TIMEOUT', 'STALLED'):
        outcome = 'STALL'
        bad = re.findall(r'Number of bad faces is (\d+)', log)
        row['lastBadFaces'] = int(bad[-1]) if bad else None
    elif word == 'ERROR':
        outcome = 'REFUSED' if REFUSAL in log else 'ERROR'
    elif word.startswith('FAIL') or word.startswith('PASS-'):
        outcome = 'FAIL'
    elif word in ('PASS', 'CRASH'):
        outcome = word
    else:
        outcome = word
    row['outcome'] = outcome
    row['detail'] = word
    for k, rx, f in (('cells', r'cells=(\d+)', int), ('maxNonOrtho', r'maxNonOrtho=([\d.eE+-]+)', float),
                     ('maxSkew', r'maxSkew=([\d.eE+-]+)', float), ('time', r'time=(\S+)', str)):
        m = re.search(rx, status)
        row[k] = f(m.group(1)) if m else None
    m = re.match(r'FAIL\((\d+)\)', word)
    row['failedChecks'] = int(m.group(1)) if m else (0 if word == 'PASS' else None)
    row.update(audit(log))
    if outcome == 'CRASH':
        # the first frame of the stack below the signal handler
        frames = [f for f in re.findall(r'(?m)^#\d+\s+(Foam::\S+?)\(', log) if not re.search(r'printStack|sigFpe|sigSegv|sigHandler', f)]
        row['crashIn'] = frames[0] if frames else None
    summ = {}
    if (d / 'run_summary.json').exists():
        try:
            summ = json.loads((d / 'run_summary.json').read_text())
        except ValueError:
            pass
    lr = summ.get('layerReport') or {}
    pats = {}
    for name, v in lr.items():
        pats[name] = {'layers': v.get('layersMedian'), 'first': v.get('firstLayer'), 'stack': v.get('stack'),
                      'coveragePct': v.get('areaWithLayersPct'), 'allLayersPct': v.get('areaWithAllLayersPct'),
                      'stackRatio': (v['stack'] / asked['stack']) if v.get('stack') else 0.0}
    row['layers'] = pats
    if pats:
        worst = min(pats, key=lambda k: pats[k]['stackRatio'])
        row['worstPatch'] = worst
        row['stackRatioMin'] = pats[worst]['stackRatio']
        row['coverageMin'] = min(p['coveragePct'] or 0.0 for p in pats.values())
    row['warnings'] = [('%s: %s' % (w.get('stage', ''), w.get('text', '')))[:240] for w in summ.get('warnings', [])][:6]
    if outcome in ('PASS', 'FAIL') and (d / 'constant' / 'polyMesh' / 'faces').exists():
        row['standoff'] = standoff(d, prefix, 0.2 * asked['stack'])
    return row


# ------------------------------------------------------------------ one run --
def run_one(key, args):
    shape, method, cut = key
    d = Path(args.work) / ('%s__%s__%s' % key)
    t0 = time.time()
    if shape == 'rotor37':
        info = rotor37_info(d) if args.recheck else write_rotor37(d, method, cut, args.with_rotor37, args.rows)
        asked, prefix, wall = info['asked'], info['standoff'], info['wallCell']
    else:
        sh = S.SHAPES[shape]() if args.recheck else write_case(d, shape, method, cut, args.rows)
        e = S.layer_entry(sh['wallCell'])
        asked = {'nLayers': e['nLayers'], 'thicknessRatio': e['thicknessRatio'], 'first': e['maxFirstLayerThickness'],
                 'stack': S.asked_stack(e['maxFirstLayerThickness'], e['nLayers'], e['thicknessRatio'])}
        prefix, wall = sh['standoff'], sh['wallCell']
    if not args.recheck:
        subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(d), str(args.build), str(args.threads),
                        str(args.timeout), str(args.stall)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
                       env=dict(os.environ, EXTENDED='0', CHECKS_SIDE_BY_SIDE='0'))
    row = {'shape': shape, 'method': method, 'cut': cut, 'asked': asked, 'wallCell': wall,
           'stackPerWallCell': asked['stack'] / wall}
    judge(d, row, asked, prefix)
    row['seconds'] = round(time.time() - t0, 1)
    # the mesher's own wall-clock time (also right for --recheck, where `seconds` is the time of the checks)
    m = re.search(r'Elapsed \(wall clock\) time .*: (\S+)', (d / 'log.time').read_text()) if (d / 'log.time').exists() else None
    row['meshSeconds'] = round(sum(float(x) * 60 ** i for i, x in enumerate(reversed(m.group(1).split(':')))), 1) if m else None
    m = re.search(r'(?:TIMEOUT|STALLED) after (\d+) min (\d+) s', row['status'])
    if row['meshSeconds'] is None and m:
        row['meshSeconds'] = 60.0 * int(m.group(1)) + int(m.group(2))
    return row


# ------------------------------------------------------------------ tables --
def cell(r):
    o = r['outcome']
    if o == 'REFUSED':
        return 'REFUSED (by design)'
    txt = {'FAIL': 'FAIL check(%s)' % (r.get('failedChecks') if r.get('failedChecks') is not None else r['detail'])}.get(o, o)
    if o == 'FAIL' and '-' in r['detail']:
        txt += ' ' + r['detail'].split('-', 1)[1]
    if o == 'STALL' and r.get('lastBadFaces') is not None:
        txt += ' (bad faces %d)' % r['lastBadFaces']
    if o == 'ERROR':
        m = re.search(r'FATAL ERROR:\s*(.*)', r['status'])
        txt += ' (%s)' % (m.group(1)[:48].strip() if m else r['status'][:48])
    if o == 'CRASH':
        m = re.search(r'signal (\d+)', r['status'])
        txt += ' (signal %s%s)' % (m.group(1) if m else '?', ' in ' + r['crashIn'] if r.get('crashIn') else '')
    bits = []
    if 'stackRatioMin' in r:
        bits.append('stack %.2f' % r['stackRatioMin'])
    if r.get('coverageMin') is not None and r['coverageMin'] < 95:
        bits.append('cover %.0f%%' % r['coverageMin'])
    so = r.get('standoff') or {}
    if 'pointAreaPct' in so:
        bits.append('off %.2f%%' % so['pointAreaPct'])
    if 'wallAreaRatio' in so and abs(so['wallAreaRatio'] - 1) > 0.02:
        bits.append('wall area %+.0f%%' % (100 * (so['wallAreaRatio'] - 1)))
    if r.get('collapsed'):
        bits.append('zero-h %d' % r['collapsed'])
    return txt + ('<br>' + ', '.join(bits) if bits else '')


def cut_label(method, cut):
    if method == 'offsetLayers' and cut == 'off':
        return 'implicit cut (defaults)'
    return 'cut ' + cut


def report(rows, work, title):
    keys = sorted({(r['shape']) for r in rows}, key=lambda s: (list(S.SHAPES) + ['rotor37']).index(s))
    cols = [(m, c) for m in METHODS for c in CUTS if any(r['method'] == m and r['cut'] == c for r in rows)]
    L = ['# %s' % title, '',
         'Each cell: outcome; stack = made/asked of the worst layered patch (median stack); cover = share of the '
         'worst patch with layers (shown under 95 %); off = wall area with a point farther than 0.2 x asked stack off '
         'the surface; wall area = mesh wall against the surface (shown when over 2 % off); zero-h = layer faces of '
         'zero height (BLCELLGEOM_AUDIT).', '',
         'Offset layers requires cut cells. Its implicit-cut column omits the cutCell block and uses '
         'default cut options. The cut-on column adds explicit cut options. A dash in the observed route '
         'columns means the log has no evidence that the route ran.', '',
         '| shape | ' + ' | '.join('%s %s' % (m, cut_label(m, c)) for m, c in cols) + ' |',
         '|---|' + '---|' * len(cols)]
    for s in keys:
        cells = []
        for m, c in cols:
            r = next((x for x in rows if x['shape'] == s and x['method'] == m and x['cut'] == c), None)
            cells.append(cell(r) if r else '')
        L.append('| %s | %s |' % (s, ' | '.join(cells)))
    L += ['', '| shape | method | cut setting | core observed | layers observed | outcome | '
              'cells | nonOrtho | skew | layers made/asked | first made/asked | stack made/asked | coverage % | '
              'off area % | spots | off max | wall/surface area | zero-h | mesher s |', '|' + '---|' * 19]
    for r in rows:
        a = r['asked']
        w = r['layers'].get(r.get('worstPatch')) if r.get('worstPatch') else None
        so = r.get('standoff') or {}
        L.append('| ' + ' | '.join(str(x) for x in (
            r['shape'], r['method'], cut_label(r['method'], r['cut']), r.get('coreRoute') or '-',
            r.get('layerRoute') or '-', r['detail'] if r['outcome'] != 'REFUSED' else 'REFUSED',
            r.get('cells') or '-', '%.1f' % r['maxNonOrtho'] if r.get('maxNonOrtho') is not None else '-',
            '%.2f' % r['maxSkew'] if r.get('maxSkew') is not None else '-',
            '%s/%d' % (w['layers'], a['nLayers']) if w else '-',
            '%.2g/%.2g' % (w['first'] or 0, a['first']) if w else '-',
            '%.3g/%.3g' % (w['stack'] or 0, a['stack']) if w else '-',
            '%.1f' % r['coverageMin'] if 'coverageMin' in r else '-',
            '%.2f' % so['pointAreaPct'] if 'pointAreaPct' in so else '-', so.get('spots', '-'),
            '%.2g' % so['pointMax'] if 'pointMax' in so else '-',
            '%.3f' % so['wallAreaRatio'] if 'wallAreaRatio' in so else '-', r.get('collapsed', '-'), r.get('meshSeconds', '-'))) + ' |')
    n = len(rows)
    tally = {}
    for r in rows:
        tally[r['outcome']] = tally.get(r['outcome'], 0) + 1
    L += ['', '%d runs: %s' % (n, ', '.join('%s %d' % kv for kv in sorted(tally.items())))]
    (Path(work) / 'report.md').write_text('\n'.join(L) + '\n')
    return '\n'.join(L)


def compare(rows, base_file):
    base = {(b['shape'], b['method'], b['cut']): b for b in json.loads(Path(base_file).read_text())['rows']}
    out, worse = [], 0
    for r in rows:
        k = (r['shape'], r['method'], r['cut'])
        b = base.get(k)
        if b is None:
            out.append('%-40s new row: %s' % ('/'.join(k), r['outcome']))
            continue
        diffs = []
        if r['outcome'] != b['outcome'] or r['detail'] != b['detail']:
            diffs.append('outcome %s -> %s' % (b['detail'], r['detail']))
            if RANK.get(r['outcome'], 5) > RANK.get(b['outcome'], 5):
                worse += 1
        if r.get('cells') and b.get('cells') and abs(r['cells'] / b['cells'] - 1) > 0.005:
            diffs.append('cells %d -> %d' % (b['cells'], r['cells']))
        for key, fmt, tol in (('stackRatioMin', '%.3f', 0.02), ('collapsed', '%s', 0)):
            x, y = b.get(key), r.get(key)
            if (x is None) != (y is None) or (x is not None and abs(x - y) > tol):
                diffs.append('%s %s -> %s' % (key, x if x is None else fmt % x, y if y is None else fmt % y))
        so_b, so_r = (b.get('standoff') or {}).get('pointAreaPct'), (r.get('standoff') or {}).get('pointAreaPct')
        if (so_b is None) != (so_r is None) or (so_b is not None and abs(so_b - so_r) > 0.05):
            diffs.append('stand-off %s -> %s %%' % (so_b, so_r))
        wa_b, wa_r = (b.get('standoff') or {}).get('wallAreaRatio'), (r.get('standoff') or {}).get('wallAreaRatio')
        if wa_b is not None and wa_r is not None and abs(wa_b - wa_r) > 0.01:
            diffs.append('wall area %.3f -> %.3f' % (wa_b, wa_r))
        if diffs:
            out.append('%-40s %s' % ('/'.join(k), '; '.join(diffs)))
    print('\nCompared with %s: %d rows changed, %d with a worse outcome' % (base_file, len(out), worse))
    for line in out:
        print('  ' + line)
    return worse


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--build', default=str(REPO / 'build-of14'))
    ap.add_argument('--threads', type=int, default=2)
    ap.add_argument('--jobs', type=int, default=1)
    ap.add_argument('--work', default=str(REPO / 'work' / 'layers_matrix'))
    ap.add_argument('--only', nargs='*', default=[], help='shape=a,b method=a,b cut=on,off')
    ap.add_argument('--with-rotor37', metavar='MESHDICT')
    ap.add_argument('--layers', metavar='N,RATIO,FIRST',
                    help='another layer request for every shape: number, ratio, first cell as a share of the wall '
                         'cell (default 5,1.3,0.2); for what-if runs, not comparable with the baseline')
    ap.add_argument('--every-patch', action='store_true', help='ask for the layers on every patch, not only the walls')
    ap.add_argument('--rows', type=int, default=1,
                    help='boundaryLayers/layerCellRows for legacyEnhanced and constraintPlanner (1: not written)')
    ap.add_argument('--compare', metavar='BASELINE')
    ap.add_argument('--write-baseline', metavar='FILE')
    ap.add_argument('--recheck', action='store_true')
    ap.add_argument('--timeout', type=int, default=10, help='minutes per run')
    ap.add_argument('--stall', type=int, default=3, help='minutes without log output')
    args = ap.parse_args()
    if not args.recheck and not (Path(args.build) / 'bin' / 'cartesianMesh').exists():
        ap.error('no mesher in %s (pass --build)' % args.build)
    if args.layers:
        n, ratio, first = args.layers.split(',')
        S.N_LAYERS, S.RATIO, S.FIRST_SHARE = int(n), float(ratio), float(first)
    if args.every_patch:
        global EVERY_PATCH
        EVERY_PATCH = True
    filt = {}
    for w in args.only:
        k, _, v = w.partition('=')
        if k not in ('shape', 'method', 'cut') or not v:
            ap.error('--only takes shape=..., method=..., cut=...')
        filt[k] = set(v.split(','))
    shapes = list(S.SHAPES) + (['rotor37'] if args.with_rotor37 else [])
    keys = [(s, m, c) for s in shapes for m in METHODS for c in CUTS
            if s in filt.get('shape', {s}) and m in filt.get('method', {m}) and c in filt.get('cut', {c})]
    if not keys:
        ap.error('--only leaves no runs')
    Path(args.work).mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    rows = []

    def one(k):
        r = run_one(k, args)
        so = r.get('standoff') or {}
        print('%-13s %-18s cut %-3s %-9s %-14s cells %-8s stack %-5s off %-6s zero-h %-6s %6.1f s' % (
            k[0], k[1], k[2], r['outcome'], r['detail'][:14], r.get('cells') or '-',
            '%.2f' % r['stackRatioMin'] if 'stackRatioMin' in r else '-',
            '%.2f%%' % so['pointAreaPct'] if 'pointAreaPct' in so else '-', r.get('collapsed', '-'), r['seconds']), flush=True)
        return r
    if args.jobs > 1:
        with ThreadPoolExecutor(args.jobs) as ex:
            rows = list(ex.map(one, keys))
    else:
        rows = [one(k) for k in keys]
    total = time.time() - t0
    build = Path(args.build).resolve()
    mesh_min = sum(r.get('meshSeconds') or 0 for r in rows) / 60
    title = 'Layer-method matrix (%s, %d threads, %d runs, mesher time %.0f min%s)' % (
        build.name, args.threads, len(rows), mesh_min, ', rechecked' if args.recheck else ', whole run %.0f min' % (total / 60))
    (Path(args.work) / 'report.json').write_text(json.dumps({'build': build.name, 'threads': args.threads,
                                                             'minutes': round(total / 60, 1), 'mesherMinutes': round(mesh_min, 1), 'rows': rows}, indent=1))
    text = report(rows, args.work, title)
    print('\n' + text.split('\n\n| shape | method')[0])
    print('\nTables in %s (report.md, report.json); %.1f min' % (args.work, total / 60))
    if args.write_baseline:
        keep = []
        for r in rows:
            r = dict(r)
            r.pop('warnings', None)
            keep.append(r)
        Path(args.write_baseline).write_text(json.dumps({'build': build.name, 'date': time.strftime('%Y-%m-%d'),
                                                         'threads': args.threads, 'mesherMinutes': round(mesh_min, 1),
                                                         'rows': keep}, indent=1) + '\n')
    if args.compare:
        sys.exit(1 if compare(rows, args.compare) else 0)


if __name__ == '__main__':
    main()
