#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The potential-flow start of a body in a free stream, with the real solver: a cube in a box whose whole outside is a far field.

    tests/solver/startup/free_stream.py            (some seconds)

The air has to go round the cube at the start, not to stand still (potentialFoam holds the potential on a boundary with
freestreamPressure: 2 m/s round a wing in a stream of 68 m/s, 2026-12-31). On one core and on two; a channel with an inlet and an
outlet starts as before. Needs OpenFOAM ($OPENFOAM_BASHRC, else /opt/openfoam14)."""
import importlib.util
import itertools
import os
import re
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
spec = importlib.util.spec_from_file_location('transition_run', HERE.parents[1] / 'transition' / 'run.py')
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)
S, R, check = T.S, T.R, T.check
SPEED = 10.0


def box(d, channel=False):
    """A cube of 1 m in a box of 11 m: 26 blocks round it. channel: an inlet, an outlet and walls instead of the far field."""
    at, n = (-5.5, -0.5, 0.5, 5.5), (8, 4, 8)
    v = lambda i, j, k: i + 4 * j + 16 * k
    corner = ((0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1))
    blocks, faces = [], {}
    for b in itertools.product(range(3), repeat=3):
        if b == (1, 1, 1):
            continue
        blocks.append('hex (%s) (%d %d %d) simpleGrading (1 1 1)' % (
            ' '.join(str(v(*(p + q for p, q in zip(b, c)))) for c in corner), *(n[i] for i in b)))
        for axis, side in itertools.product(range(3), (0, 1)):
            to = list(b)
            to[axis] += 2 * side - 1
            name = 'body' if tuple(to) == (1, 1, 1) else None if 0 <= to[axis] <= 2 else 'farfield'
            if name == 'farfield' and channel:
                name = ('inlet', 'outlet')[side] if axis == 0 else 'sides'
            if name:
                on = [c for c in corner if c[axis] == side]
                on = [on[0], on[1], on[3], on[2]] if sum(abs(p - q) for p, q in zip(on[1], on[2])) == 2 else on
                faces.setdefault(name, []).append('(%s)' % ' '.join(str(v(*(p + q for p, q in zip(b, c)))) for c in on))
    for q in ('constant', 'system'):
        (d / q).mkdir(parents=True)
    head = 'FoamFile { format ascii; class dictionary; object %s; }\n'
    (d / 'system/blockMeshDict').write_text(head % 'blockMeshDict' + 'vertices (%s);\nblocks (%s);\nboundary (%s);\n' % (
        ' '.join('(%g %g %g)' % (at[i], at[j], at[k]) for k in range(4) for j in range(4) for i in range(4)), '\n'.join(blocks),
        '\n'.join('%s { type %s; faces (%s); }' % (k, 'wall' if k in ('body', 'sides') else 'patch', ' '.join(f)) for k, f in faces.items())))
    (d / 'system/controlDict').write_text(head % 'controlDict' + 'startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeInterval 1;\n')
    r = T.foam(d, 'blockMesh > log.blockMesh 2>&1')
    assert r.returncode == 0, (d / 'log.blockMesh').read_text()[-1500:]
    m = S.load(d)
    more = (('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.inlet.speed', SPEED)) if channel \
        else (('boundaries.farfield.role', 'farField'), ('boundaries.farfield.given', 'angle'), ('boundaries.farfield.speed', SPEED), ('boundaries.farfield.alpha', 5.0))
    for p, x in more + (('initial.potentialFlow', True), ('run.writeEvery', 4)):
        m = S.set_value(d, m, p, x)
    return m


def speeds(d, parts):
    """Speed at the start in every cell (the solver's own first files), from all parts of the mesh"""
    out = []
    for p in parts:
        raw = (p / '0/U').read_bytes()
        h = re.search(rb'internalField\s+nonuniform\s+List<vector>\s*(\d+)\s*\(', raw)
        if h is None:
            return np.zeros(1)
        n = int(h.group(1))
        v = np.frombuffer(raw, '<f8', 3 * n, h.end()) if b'format      binary' in raw[:600] else \
            np.array(re.sub(rb'[()]', b' ', raw[h.end():raw.index(b'boundaryField')].rsplit(b')', 1)[0]).split()[:3 * n], float)
        out.append(np.linalg.norm(v.reshape(-1, 3), axis=1))
    return np.concatenate(out)


def main():
    root = Path(tempfile.mkdtemp(prefix='free_stream_'))
    try:
        for cores in (1, 2):
            d, w = root / ('free%d' % cores), '%d core(s): ' % cores
            m = S.set_value(d, box(d), 'run.cores', cores)
            m, st, times = T.go(d, m, 4)
            log = (d / 'log.potentialFoam').read_text()
            check(w + 'runs from the potential flow', times == ['4'] and st.startswith('FINISHED'), '%s %s' % (st, times))
            check(w + 'solved on them, the velocity alone', 'nProcs : %d' % cores in log and '-writep' not in log)
            s = speeds(d, sorted(d.glob('processor[0-9]*')) if cores > 1 else [d])
            check(w + 'the stream goes past at its speed', abs(np.median(s) / SPEED - 1) < 0.03 and np.percentile(s, 2) > 0.8 * SPEED,
                  'median %.2f, 2 %% of the cells under %.2f' % (np.median(s), np.percentile(s, 2)))
            check(w + 'and faster beside the cube', 1.05 * SPEED < s.max() < 3 * SPEED, '%.2f' % s.max())
            check(w + 'nothing left of the potential made for it', not list(d.glob('0/Phi')) + list(d.glob('processor*/0/Phi')))
        d = root / 'channel'
        m = S.set_value(d, box(d, True), 'run.cores', 1)
        m, st, times = T.go(d, m, 4)
        log = (d / 'log.potentialFoam').read_text()
        s = speeds(d, [d])
        check('inlet and outlet: as before', times == ['4'] and '-writep' in log and abs(np.median(s) / SPEED - 1) < 0.05,
              '%s, median %.2f' % (st, np.median(s)))
    finally:
        if T.BAD and os.environ.get('KEEP'):
            print('kept', root)
        else:
            shutil.rmtree(root, ignore_errors=True)
    print('start in a free stream: ' + ('FAILED: ' + '; '.join(T.BAD) if T.BAD else 'all passed'))
    return 1 if T.BAD else 0


if __name__ == '__main__':
    sys.exit(main())
