#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/solver/flatten.py: a mesh one cell thick, flat or round, from a slab mesh with cut cells or snapped.

    python3 -B tests/tools/test_flatten.py [build prefix, default build-of14]

Meshes a thin slab with half a sphere's outline in it (seconds) and compares area and volume with the
exact ones, the patches, the quality of every cell, and what is refused."""
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
for d in ('tools/solver', 'tools/validation', 'tools/preprocess', 'tools/summary'):
    sys.path.insert(0, str(ROOT / d))
import flatten as F  # noqa: E402
import geom  # noqa: E402

FAILED = []


def check(ok, what):
    print(('ok    ' if ok else 'FAIL  ') + what)
    if not ok:
        FAILED.append(what)


def slab():
    th = np.linspace(np.pi, 0, 65)
    arc = [(0.5 * np.cos(t), 0.5 * np.sin(t)) for t in th]
    arc[0], arc[-1] = (-0.5, 0.0), (0.5, 0.0)
    poly = [(-3, 0)] + arc + [(5, 0), (5, 3), (-3, 3)]
    P, T, R, pt = geom.extrude(poly, ['axis'] + ['sphere'] * 64 + ['axis', 'outlet', 'top', 'inlet'], 1.0, h=0.05,
                               side='side', wall_names=('sphere',))
    k = [q['name'] for q in pt].index('side')
    R = R.copy()
    R[(R == k) & (P[T][:, :, 2] > 0.5).all(1)] = len(pt)
    pt[k] = dict(pt[k], name='back')
    pt.append({'name': 'front', 'type': 'patch'})
    x = np.array(arc)
    area = 8 * 3 - 0.5 * abs((x[:, 0] * np.roll(x[:, 1], -1) - np.roll(x[:, 0], -1) * x[:, 1]).sum())
    return (P, T, R, pt), area


def volume(made):
    m = Path(made) / 'constant' / 'polyMesh'
    P = F.SF.read_list(m / 'points', 'points')
    v = 0.0
    n = int((m / 'neighbour').read_text().split('nInternalFaces:')[1].split('"')[0])
    for i, f in enumerate(F.SF.read_list(m / 'faces', 'faces')):
        if i >= n:
            q = P[f]
            v += (np.cross(q[1:-1] - q[0], q[2:] - q[0]).sum(0) / 2) @ q.mean(0) / 3
    return v


def main():
    build = sys.argv[1] if len(sys.argv) > 1 else 'build-of14'
    surface, area = slab()
    with tempfile.TemporaryDirectory(dir=os.environ.get('TMPDIR')) as tmp:
        for kind, extra in (('cut', 'cutCell { enabled yes; }'),
                            ('snapped', 'boundaryLayers { patchBoundaryLayers { sphere { nLayers 3; thicknessRatio 1.2; } } }')):
            c = Path(tmp) / kind
            (c / 'constant').mkdir(parents=True)
            (c / 'system').mkdir()
            geom.write(surface, c / 'constant' / 'geom.fms')
            head = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'
            (c / 'system/controlDict').write_text(head % 'controlDict' + 'application cartesianMesh; startFrom startTime; startTime 0; '
                                                  'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1; '
                                                  'writeFormat binary;\n')
            for f in ('fvSchemes', 'fvSolution'):
                (c / 'system' / f).write_text(head % f)
            (c / 'system/meshDict').write_text(head % 'meshDict' + 'surfaceFile "constant/geom.fms";\nmaxCellSize 0.25;\n'
                                               'localRefinement { sphere { cellSize 0.0625; } }\n%s\n' % extra)
            r = subprocess.run(['bash', str(ROOT / 'tests/tools/run_mesher.sh'), str(c), build, '4', '5', '3'], cwd=ROOT,
                               capture_output=True, text=True)
            check((c / 'constant/polyMesh/faces').exists(), '%s: the slab has a mesh%s' % (kind, '' if not r.returncode else ' ' + r.stdout[-200:]))
            made = F.flatten(c, c / 'flat', 'back', 'flat', thickness=0.5)
            check(abs(volume(c / 'flat') / (0.5 * area) - 1) < 2e-3, '%s, flat: volume %.5f (exact %.5f)' % (kind, volume(c / 'flat'), 0.5 * area))
            check(made['patches']['sphere'] > 10 and made['patches']['axis'] > 10 and made['patches']['front'] == made['cells'],
                  '%s, flat: patches %s' % (kind, made['patches']))
            made = F.flatten(c, c / 'round', 'back', 'round', angle=4)
            whole = np.pi * 3 ** 2 * 8 - 4 / 3 * np.pi * 0.5 ** 3
            v = volume(c / 'round') / np.sin(np.radians(4)) * 2 * np.pi
            check(abs(v / whole - 1) < 3e-3, '%s, round: the whole body of revolution %.3f (exact %.3f)' % (kind, v, whole))
            check('axis' in made['droppedPatches'] and 'axis' not in made['patches'], '%s, round: no faces on the axis' % kind)
            for what in ('flat', 'round'):
                X, cells, border, frame, _, _ = F.cross_section(c / what, 'front')
                check(not F._skewness(X, cells, border), '%s, %s: no face skewed above %g' % (kind, what, F.SKEW))
            for args, words in ((dict(plane='nowhere'), 'no patch "nowhere"'), (dict(plane='sphere'), 'not planar'),
                                (dict(plane='back', kind='round', axis=(0, 0, 1)), 'does not lie in the plane'),
                                (dict(plane='back', kind='round', axis_point=(0, 1, 0)), 'both sides of the axis'),
                                (dict(plane='back', kind='round', angle=40), 'at most 10')):
                try:
                    F.flatten(c, c / 'no', **args)
                    check(False, 'refused: %s' % words)
                except F.FlattenError as e:
                    check(words in str(e), 'refused: %s' % e)
    print('%d failed' % len(FAILED))
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
