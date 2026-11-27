#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The results view of a run whose mesh was made anew on the way: every saved time, each on its own mesh.

    tests/solver/remesh/results.py [case]

Default case: the flow-moved flap of tests/solver/remesh/body_flow.py (OpenFOAM 14), which was continued on new
meshes and keeps its earlier parts in before_<time> folders. Checked (no solver run):

  - the results view lists the times of the earlier parts with those of the case
  - each time is read on the mesh it was computed on: the flap's walls, carried back by the turning and travel the
    mover reported at that time, lie on the flap as it started (within the mesher's rounding of its sharp edges)
  - time 0 shows the flap where it started (the first mesh), not where the last mesh has it
  - a field is there at each time (the velocity), with as many values as that mesh has cells"""
import re
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'post'))
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import fields as F  # noqa: E402
import run as R  # noqa: E402
import setup as S  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    case = Path(sys.argv[1]) if len(sys.argv) > 1 else REPO / 'work' / 'solver_tests' / 'body_flap_remesh_of14'
    if not F.segments(case):
        sys.exit('%s has no earlier parts (before_<time> folders): run tests/solver/remesh/body_flow.py first' % case)
    from vtk.util.numpy_support import vtk_to_numpy
    times, _ = F.all_times(case)
    own = F.time_dirs(case)
    earlier = [t for t in times if t not in own]
    print('times %s; of the earlier parts %s; parts %s' % (' '.join(times), ' '.join(earlier), ', '.join(d.name for _, d in F.segments(case))))
    check(len(earlier) >= 2, 'the results view lists the times of the earlier parts too (%d of %d)' % (len(earlier), len(times)))

    # the flap as it started: a plate 0.3 x 0.04 x 0.6, turned 30 degrees about z (tests/solver/body_motion/solve.py)
    half = np.array([0.15, 0.02, 0.3])
    c30, s30 = np.cos(np.radians(30)), np.sin(np.radians(30))
    rz = np.array([[c30, -s30, 0], [s30, c30, 0], [0, 0, 1]])
    model = S.load(case)
    states = {round(t, 9): (np.array(c), np.array(q).reshape(3, 3)) for t, c, q in R.body_log_states(case)}
    ba = R.body_axes(case, model, [float(t) for t in times if float(t) > 0])
    c0 = np.array([float(x) for x in S.motion_in_global(dict(model['physics'], bodyState=None)).get('bodyCentre', [0, 0, 0])])
    worst = 0.0
    first_ok = None
    for i, t in enumerate(times):
        d = F._data(case, t)
        pts = vtk_to_numpy(d.patches['flap'].GetPoints().GetData()).astype(float)
        if float(t) == 0:
            r, c = np.eye(3), c0
        else:
            k = [float(x) for x in times if float(x) > 0].index(float(t))
            r = np.array(ba['axes'][k])                       # turned since the start (model's axes: the body is given in them)
            c = np.array(ba['about'][k])
        back = (pts - c) @ r                                  # carried back to the start
        b = back @ rz
        outside = np.linalg.norm(np.maximum(np.abs(b) - half, 0), axis=1)
        off = np.where(outside > 0, outside, np.abs(np.min(half - np.abs(b), axis=1)))
        n_cells = d.grid.GetNumberOfCells()
        u = d.grid.GetCellData().GetArray('U')
        has_u = u is not None and u.GetNumberOfTuples() == n_cells
        where = 'part ' + F.segment_of(case, t).name if F.segment_of(case, t) is not None else 'the case'
        angle = 0.0 if float(t) == 0 else ba['angle'][[float(x) for x in times if float(x) > 0].index(float(t))]
        print('        t %-6s from %-18s turned %6.1f deg: flap wall points off the starting flap, carried back: median %.1g m, max %.2g m; %d cells, U %s'
              % (t, where, angle, np.median(off), off.max(), n_cells, 'there' if has_u else 'MISSING'))
        worst = max(worst, float(np.median(off)))
        if float(t) == 0:
            first_ok = np.median(off) < 1e-4
        if not has_u:
            check(False, 'time %s: the velocity is read, one value per cell of its mesh' % t)
    check(worst < 1e-4, 'every time is read on the mesh it was computed on: the flap\'s walls, carried back by the motion reported then, lie on the starting flap (median within %.1g m)' % worst)
    check(bool(first_ok), 'time 0 shows the flap where it started (the first mesh, from %s)' % F.segment_of(case, '0').name)
    info = F.info(case, model, earlier[0])
    check(info['time'] == earlier[0] and any(f['id'] == 'U' for f in info['fields']), 'the view opens a time of an earlier part with its fields (%s: %s)'
          % (earlier[0], ', '.join(f['id'] for f in info['fields'][:5])))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
