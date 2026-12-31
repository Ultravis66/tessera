#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Starting values with the real solver: a result on another mesh of the same domain ("Initialise from the result of"), and the
potential-flow start of a rotor.

    tests/solver/carry/run.py [values] [runs] [again] [profile] [back] [mesher] [rotor]        (all without an argument; about a minute)

values   OpenFOAM's pitzDaily on two meshes: every field comes over as the value of the nearest cell, the boundary
         conditions stay the case's own, the source stays byte for byte as it is; a source of another domain is refused
runs     the solver starts from it with the same turbulence model, with a transition model that has fields the source has
         not and with k-kL-omega (kt from k, omega in its own definition)
again    on two cores, and going on from there; a start on the same mesh as before
profile  a profile of the inlet is put in too when the flow comes from another result, on the same mesh and on another
back     a run taken back to an earlier saved state and on from there, on two cores and on one: that state stays byte for
         byte, the later ones go, the monitors and the residuals go on from it
rotor    a rotating frame starts from a potential flow solved on all cores to 1e-8, with the velocity alone taken
mesher   the centres and the count of the cells on a mesh of the mesher ($SOLVER_TEST_MESH) against OpenFOAM's

Needs OpenFOAM ($OPENFOAM_BASHRC, else /opt/openfoam14) and the add-ons built (tools/solver/openfoam/build.sh)."""
import hashlib
import importlib.util
import os
import re
import shutil
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve()
spec = importlib.util.spec_from_file_location('transition_run', HERE.parents[1] / 'transition' / 'run.py')
T = importlib.util.module_from_spec(spec)
spec.loader.exec_module(T)
S, R, check = T.S, T.R, T.check
import carry as C  # noqa: E402
import study  # noqa: E402

DICT = Path('/opt/openfoam%s/tutorials/resources/blockMesh/pitzDaily' % T.V)


def state(d):
    return {str(p.relative_to(d)): hashlib.md5(p.read_bytes()).hexdigest() for p in sorted(d.rglob('*')) if p.is_file()}


def case(root, name, finer=1.0, scale=None):
    d = root / name
    for q in ('constant', 'system'):
        (d / q).mkdir(parents=True)
    text = re.sub(r'\((\d+) (\d+) 1\)(\s*\n?\s*(?:simple|edge)Grading)',
                  lambda m: '(%d %d 1)%s' % (round(int(m.group(1)) * finer), round(int(m.group(2)) * finer), m.group(3)), DICT.read_text())
    (d / 'system/blockMeshDict').write_text(text)
    head = 'FoamFile { format ascii; class dictionary; object %s; }\n'
    (d / 'system/controlDict').write_text(head % 'controlDict' + 'startFrom startTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; writeInterval 1;\n')
    r = T.foam(d, 'blockMesh > log.blockMesh 2>&1' + (' && transformPoints "scale=(%g %g %g)" >> log.blockMesh 2>&1' % ((scale,) * 3) if scale else ''))
    assert r.returncode == 0, (d / 'log.blockMesh').read_text()[-800:]
    m = S.load(d)
    for p, v in (('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.inlet.speed', 10.0),
                 ('run.writeEvery', 4), ('run.cores', 1)):
        m = S.set_value(d, m, p, v)
    return d, m


def source(root):
    d, m = case(root, 'coarse')
    m, st, times = T.go(d, m, 40)
    check('the source runs', times[-1:] == ['40'], '%s %s' % (st, times))
    return d, times[-1]


def values(root):
    src, last = source(root)
    fine, m = case(root, 'fine', 1.5)
    n, k = S.counted_cells(src), S.counted_cells(fine)
    check('offered as another mesh', S.start_sources(fine) == [('coarse', last, False)], S.start_sources(fine))
    check('a case without a result is not offered', S.start_sources(src) == [], S.start_sources(src))
    before = state(src)
    a, b = C.centres(src), C.centres(fine)
    near = C.nearest(a, b)
    m = S.set_value(fine, m, 'initial.fromCase', 'coarse')
    S.write(fine, m)
    walls = {f: (fine / '0' / f).read_text().split('boundaryField', 1)[1] for f in ('U', 'k', 'omega', 'p')}
    C.carry(fine, src)
    for f in walls:
        got, old = study.internal_field(fine / '0' / f, k), study.internal_field(src / last / f, n)
        check('%s is the value of the nearest cell' % f, np.array_equal(got, old[near]) and float(np.ptp(got)) > 0, '%.4g to %.4g' % (got.min(), got.max()))
        check('%s keeps the boundary conditions' % f, (fine / '0' / f).read_bytes().split(b'boundaryField', 1)[1].decode() == walls[f])
    centres(fine, b)
    check('the source is as it was', state(src) == before)
    big, m = case(root, 'big', 1.2, 3)
    m = S.set_value(big, m, 'initial.fromCase', 'coarse')
    m, st, times = T.go(big, m, 4)
    check('another domain is refused in words', st.startswith('FAILED') and 'coarse' in st and 'another domain' in (big / 'log.carry').read_text(), st)


def centres(d, mine):
    r = T.foam(d, 'foamPostProcess -func writeCellCentres -time 0 > log.centres 2>&1')
    if not check_file(d / '0' / 'C'):
        return check('OpenFOAM gives the centres', False, r.returncode)
    true = study.internal_field(d / '0' / 'C', len(mine))
    v = T.foam(d, 'foamPostProcess -func writeCellVolumes -time 0 > log.volumes 2>&1')
    size = np.cbrt(study.internal_field(d / '0' / 'Vc', len(mine))) if v.returncode == 0 and check_file(d / '0' / 'Vc') else None
    off = np.linalg.norm(true - mine, axis=1)
    if size is None:
        return check('OpenFOAM gives the volumes', False)
    check('the centres are right to a part of a cell', float(np.percentile(off / size, 99.9)) < 0.25,
          '99.9 %% within %.2g of a cell size, largest %.2g' % (np.percentile(off / size, 99.9), (off / size).max()))


def check_file(f):
    return f.is_file() and f.stat().st_size > 0


def runs(root):
    src, last = source(root)
    n = S.counted_cells(src)
    speed = np.linalg.norm(study.internal_field(src / last / 'U', n), axis=1).mean()
    fine, m = case(root, 'fine', 1.5)
    k = S.counted_cells(fine)
    m = S.set_value(fine, m, 'initial.fromCase', 'coarse')
    for turb, fields in (('kOmegaSST', {'k': 'k'}), ('kOmegaSSTLM', {'k': 'k', 'gammaInt': None}),
                         ('kkLOmega', {'kt': 'k', 'omega': 'omega x 0.09', 'kl': None})):
        m = S.set_value(fine, m, 'physics.turbulence', turb)
        R.clear(fine)
        m, st, times = T.go(fine, m, 4)
        log = (fine / 'log.carry').read_text() if (fine / 'log.carry').is_file() else 'no log.carry'
        said = log.strip().splitlines()[-1]
        check('%s starts from the other mesh' % turb, times == ['4'], '%s %s' % (st, times))
        check('%s: fields taken' % turb, all(('%s from %s' % (f, s) in said) if s else ('%s from' % f not in said) for f, s in fields.items()), said)
        check('%s: said in the run log' % turb, 'starting from the flow of coarse, on another mesh' in (fine / R.LOG).read_text())
        now = np.linalg.norm(study.internal_field(fine / '4' / 'U', k), axis=1).mean()
        check('%s: the flow is there after four iterations' % turb, abs(now / speed - 1) < 0.25, '%.3g m/s against %.3g' % (now, speed))


def again(root):
    src, last = source(root)
    n = S.counted_cells(src)
    fine, m = case(root, 'fine', 1.5)
    m = S.set_value(fine, m, 'initial.fromCase', 'coarse')
    m = S.set_value(fine, m, 'run.cores', 2)
    m, st, times = T.go(fine, m, 4)
    check('split over two cores', times == ['4'], st)
    was = hashlib.md5((fine / '4' / 'U').read_bytes()).hexdigest()
    (fine / 'log.carry').unlink()
    m, st, times = T.go(fine, m, 8)
    check('going on does not take it over again', times == ['4', '8'] and not (fine / 'log.carry').exists()
          and was == hashlib.md5((fine / '4' / 'U').read_bytes()).hexdigest(), st)
    same, m = case(root, 'same')
    m = S.set_value(same, m, 'initial.fromCase', 'coarse')
    m = S.set_value(same, m, 'physics.turbulence', 'kkLOmega')
    check('the same mesh is offered first', S.start_sources(same)[0] == ('coarse', last, True), S.start_sources(same))
    m, st, times = T.go(same, m, 4)
    ratio = study.internal_field(same / '0' / 'omega', n) / study.internal_field(src / last / 'omega', n)
    check('the same mesh: starts, omega in the new definition', times == ['4'] and abs(float(ratio.mean()) / 0.09 - 1) < 1e-6
          and not (same / 'log.carry').is_file(), st)


def profile(root):
    src, last = source(root)
    n = S.counted_cells(src)
    for name, finer in (('sameProfile', 1.0), ('otherProfile', 1.5)):
        d, m = case(root, name, finer)
        m = S.set_value(d, m, 'initial.fromCase', 'coarse')
        m = S.set_value(d, m, 'run.cores', 2)
        m['extras'] = [{'id': 'x1', 'vary': 'boundaries.inlet.speed', 'space': {'kind': 'parabolic', 'shape': 'flat', 'across': [0, 1, 0]}}]
        m, st, times = T.go(d, m, 4)
        text = (d / '4' / 'U').read_bytes().split(b'boundaryField', 1)[1].split(b'outlet')[0]
        check('%s: the profile of the inlet is there' % name, times == ['4'] and b'nonuniform' in text and b'fixedValue' in text, '%s %s' % (st, text[:160]))
        if finer == 1.0:
            now, was = study.internal_field(d / '0' / 'U', n), study.internal_field(src / last / 'U', n)
            check('%s: the flow is the one of the source' % name, np.allclose(now, was, rtol=1e-6, atol=1e-8))


def back(root):
    for cores in (2, 1):
        d, m = case(root, 'back%d' % cores)
        for q, v in (('run.cores', cores), ('run.keepLast', 0)):
            try:
                m = S.set_value(d, m, q, v)
            except S.SetupError:
                pass
        for end in (4, 8, 12):
            m, st, times = T.go(d, m, end)
        w = '%d core(s): ' % cores
        check(w + 'three saved states to choose from', R.go_on_states(d, m) == ['4', '8', '12'], '%s %s' % (st, times))
        places = [d / '4', d / '8'] + ([p / t for p in d.glob('processor*') for t in ('4', '8')] if cores > 1 else [])
        was = [state(p) for p in places]
        check(w + 'to the latest: nothing goes', R.go_back(d, '12', m) == [] and R.go_on_states(d, m) == ['4', '8', '12'])
        try:
            R.go_back(d, '7', m)
            check(w + 'a state that is not there is refused', False)
        except R.RunError as e:
            check(w + 'a state that is not there is refused', '4, 8, 12' in str(e), e)
        check(w + 'back to 8: 12 goes', R.go_back(d, '8', m) == ['12'] and R.go_on_states(d, m) == ['4', '8'] and [state(p) for p in places] == was)
        gone = (d / 'postProcessing').is_dir() and [q.name for q in (d / 'postProcessing').rglob('*') if q.is_dir() and re.fullmatch(r'\d+', q.name)]
        check(w + 'no monitor files of the stretch left behind', not gone or max(map(int, gone)) < 8, gone)
        m, st, times = T.go(d, m, 16)
        check(w + 'goes on from there', times == ['4', '8', '12', '16'] and [state(p) for p in places] == was, '%s %s' % (st, times))
        steps = R.progress(d)['time']
        check(w + 'the residuals go on from there', steps == [float(i) for i in range(1, 17)], steps)
        if cores > 1:
            for p in d.glob('processor*'):
                shutil.rmtree(p / '4')
            R.go_back(d, '4', m)
            check(w + 'a state joined only: split anew', not list(d.glob('processor*')) and R.go_on_states(d, m) == ['4'])
            m, st, times = T.go(d, m, 8)
            check(w + 'and goes on', times == ['4', '8'] and state(d / '4') == was[0], '%s %s' % (st, times))


def mesher(root):
    if not (T.SRC / 'constant/polyMesh/owner').is_file():
        return print('skip the mesh of the mesher: %s is not there' % T.SRC)
    d, m = T.base(root, 'mesher')
    S.write(d, m)
    text = T.foam(d, 'checkMesh | grep "^ *cells:"').stdout.split()
    check('its cells counted', bool(text) and int(text[-1]) == S.counted_cells(d), text)
    centres(d, C.centres(d))


def rotor(root):
    if not (T.SRC / 'constant/polyMesh/owner').is_file():
        return print('skip the rotor: the mesh of the mesher %s is not there' % T.SRC)
    for cores in (2, 1):
        d, m = T.base(root, 'rotor%d' % cores)
        for p, v in (('physics.rotation', True), ('physics.rotationRpm', 60.0), ('initial.potentialFlow', True), ('run.cores', cores)):
            m = S.set_value(d, m, p, v)
        m, st, times = T.go(d, m, 4)
        log = (d / 'log.potentialFoam').read_text()
        last = [float(x) for x in re.findall(r'Solving for Phi.*Final residual = (\S+),', log)]
        check('%d core(s): the rotor starts from the potential flow' % cores, times == ['4'] and st.startswith('FINISHED'), '%s %s' % (st, times))
        check('%d core(s): solved on them, well down, without the pressure' % cores,
              ('nProcs : %d' % cores) in log and bool(last) and last[-1] < 1e-7 and '-writep' not in log, 'last residual %s' % last[-1:])
        at = d / ('processor0/0/' if cores > 1 else '0/')
        check('%d core(s): the velocity is the flow, the pressure the starting value' % cores,
              b'nonuniform' in (at / 'U').read_bytes()[:3000] and re.search(rb'internalField\s+uniform', (at / 'p').read_bytes()) is not None)


if __name__ == '__main__':
    which = sys.argv[1:] or ['values', 'runs', 'again', 'profile', 'back', 'mesher', 'rotor']
    root, t0 = Path(tempfile.mkdtemp(prefix='carry_')), time.time()
    try:
        for name in which:
            (root / name).mkdir()
            globals()[name](root / name)
    finally:
        if T.BAD and os.environ.get('KEEP'):
            print('kept', root)
        else:
            shutil.rmtree(root, ignore_errors=True)
    print('start from another mesh (%s): %s (%.0f s)' % (' '.join(which), 'FAILED: ' + '; '.join(T.BAD) if T.BAD else 'all passed', time.time() - t0))
    sys.exit(1 if T.BAD else 0)
