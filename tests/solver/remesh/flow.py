#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prescribed motion of a body given by its walls with the mesh replaced on the way, run WITH a
flow: the flap of tests/solver/remesh/run.py (turning at 20 rpm, travelling at 0.5 m/s, the mesh
replaced at 0.1 s and 0.2 s) in a stream of 1 m/s of air.

    tests/solver/remesh/flow.py [--build DIR] [--cores N]

Needs the case tests/solver/remesh/run.py makes (it is copied). Checked: the solver finishes;
the mesh is replaced at both times; the flow survives each replacement (the continuity errors
and the Courant number in the steps after it stay of the size they had before); the force on
the flap goes on from about where it was; the moved mesh at the end passes its check."""
import argparse
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--cores', type=int, default=8)
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    version = v.group(1) if v else '13'
    os.environ['MESHER_OPENFOAM_VERSION'] = version
    print('OpenFOAM %s' % version)
    import setup as S
    import run as R

    src = REPO / 'work' / 'solver_tests' / ('remesh_flap_of' + version)
    if not (src / 'constant' / 'meshes' / '0.2' / 'polyMesh' / 'owner').exists():
        sys.exit('no case at %s: run tests/solver/remesh/run.py first' % src)
    case = src.parent / ('remesh_flap_flow_of' + version)
    shutil.rmtree(case, ignore_errors=True)
    top = lambda d, names: [n for n in names if Path(d) == src and (n.startswith('processor') or n.startswith('log.') or n in ('remeshing', 'postProcessing')   # noqa: E731
                                                                    or (re.fullmatch(r'[\d.]+', n) and n != '0'))]
    shutil.copytree(src, case, ignore=top)
    mdl = S.load(case)
    for path, value in [('run.cores', a.cores), ('run.writeInterval', 0.1), ('monitors.forcePatches', ['flap'])]:
        mdl = S.set_value(case, mdl, path, value)
    S.save(case, mdl)
    errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
    if not check(not errs, 'the setup is complete' + (': ' + '; '.join(errs)[:300] if errs else '')):
        return
    S.write(case, mdl)
    R.start(case, mdl, bashrc, fresh=True)
    t0 = time.time()
    while R.running(case) and time.time() - t0 < 3000:
        time.sleep(3)
    st, pr = R.status(case), R.progress(case)
    log = (case / R.LOG).read_text(errors='replace')
    if not check(st['state'] == 'FINISHED' and pr['steps'] >= 60, 'the solver finishes its 60 steps (%s, %d steps, %.0f s)' % (st['text'][:80], pr['steps'], time.time() - t0)):
        mm = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', log, re.S)
        print('        ' + (mm.group(1).replace('\n', ' | ')[:600] if mm else log[-600:].replace('\n', ' | ')))
        return
    check('Mapping to mesh time 0.1' in log and 'Mapping to mesh time 0.2' in log, 'the mesh is replaced at 0.1 s and at 0.2 s')
    # per time step: the last continuity error and the Courant number
    steps = re.split(r'\n(?=Time = [\d.eE+-]+s?\n)', log)
    rows = []
    for blk in steps:
        m = re.match(r'Time = ([\d.eE+-]+)', blk)
        if not m:
            continue
        cont = re.findall(r'time step continuity errors : sum local = ([\d.eE+-]+)', blk)
        co = re.search(r'Courant Number mean: [\d.eE+-]+ max: ([\d.eE+-]+)', blk)
        rows.append((float(m.group(1)), float(cont[-1]) if cont else np.nan, float(co.group(1)) if co else np.nan, 'Mapping to mesh time' in blk))
    rows = np.array([(t, c, k, mp) for t, c, k, mp in rows], float)
    if check(len(rows) >= 60 and np.isfinite(rows[:, 1]).sum() >= 55, 'the log gives the continuity error of each step (%d steps)' % len(rows)):
        usual = np.nanmedian(rows[10:, 1])
        after = []
        for tm in (0.1, 0.2):
            k = int(np.argmin(np.abs(rows[:, 0] - tm)))
            after.append(np.nanmax(rows[k:k + 4, 1]))
        check(max(after) < 50 * usual and np.nanmax(rows[5:, 2]) < 5,
              'the flow survives each replacement: continuity error in the steps after it %.2g and %.2g (usual %.2g); largest Courant number %.2f' % (after[0], after[1], usual, np.nanmax(rows[5:, 2])))
    mon = R.monitors(case, mdl)
    forces = mon.get('forces') or {}
    fx = None
    for key in ('Fx', 'fx', 'x'):
        if key in forces:
            fx = np.array(forces[key], float)
    tt = np.array(forces.get('t', forces.get('time', [])), float)
    if check(fx is not None and len(fx) >= 55 and len(tt) == len(fx), 'the force on the flap is recorded each step (%s)' % ', '.join(sorted(forces))[:80]):
        jumps = []
        for tm in (0.1, 0.2):
            k = int(np.argmin(np.abs(tt - tm)))
            before = np.mean(fx[max(k - 4, 0):k - 1])
            behind = np.mean(fx[k + 3:k + 7])
            jumps.append((before, behind))
        scale = np.abs(fx[20:]).mean()
        check(all(abs(b2 - b1) < 0.5 * scale for b1, b2 in jumps) and np.isfinite(fx).all(),
              'the force along the stream goes on from about where it was: %.3g -> %.3g N and %.3g -> %.3g N across the two replacements (its size %.3g N)'
              % (jumps[0][0], jumps[0][1], jumps[1][0], jumps[1][1], scale))
        spike = max(np.abs(fx[int(np.argmin(np.abs(tt - tm))):int(np.argmin(np.abs(tt - tm))) + 3]).max() for tm in (0.1, 0.2))
        print('        (largest force in the three steps after a replacement: %.3g N, against a usual %.3g N)' % (spike, scale))
    subprocess.run(['bash', '-c', 'source "%s" >/dev/null 2>&1; cd "%s" && checkMesh -latestTime > log.checkMesh.end 2>&1' % (bashrc, case)])
    cm = (case / 'log.checkMesh.end').read_text(errors='replace')
    check('Mesh OK' in cm, 'the moved mesh at the end passes its check')


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
