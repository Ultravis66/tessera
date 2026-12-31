#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Several solids and a fluid from one CAD file, with contact resistances: from the file to the temperatures.

    tests/parts/solids.py [--build DIR] [--kind snapped|cut] [--size M] [--threads N] [--cores N] [--work DIR]

A quarter of a pipe: water (radius 5 mm), a sleeve round it (to 7 mm) and a second sleeve in which 100 W per metre of
pipe are made (to 10 mm). Between the water and the inner sleeve lies a thin layer (0.5 mm of 0.5 W/mK), between the two
sleeves a contact resistance (2e-3 m2K/W). In the developed part of the pipe every step of the temperature is known:

    water, from its mean to the wall    q 11 / (48 pi k)          7.295 K
    the thin layer                      q (d/k) / (2 pi R1)       3.183 K
    the inner sleeve                    q ln(R2/R1) / (2 pi k)    5.355 K
    the contact                         q R / (2 pi R2)           4.547 K

Checked first, without the mesher: what the parts are found from (bodies that share faces, a body standing free in
another, a patch that lies on more than one pair of parts, triangles facing the wrong way). About two minutes on three cores."""
import argparse
import math
import os
import re
import shutil
import sys
import time
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/parts', 'tools/preprocess', 'tools/solver', 'tools/schema'):
    sys.path.insert(0, str(REPO / d))
import cad  # noqa: E402
import parts as P  # noqa: E402
import run as RUN  # noqa: E402
import setup as S  # noqa: E402
import surface as G  # noqa: E402
import volumes as V  # noqa: E402

FAILED = []
R1, R2, R3, L = 5.0, 7.0, 10.0, 200.0            # mm
Q, U, RHO, CP, K = 100.0, 0.01, 1000.0, 1000.0, 1.0
CONTACT, LAYER = 2e-3, (5e-4, 0.5)


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def empty():
    return G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])


def finding():
    print('the parts of a surface')
    # a box in a box, free, and a third body inside that one
    m = empty()
    m.op_add_box((0, 0, 0), (4, 4, 4), name='water_outer')
    m.op_add_box((1, 1, 1), (3, 3, 3), name='water_to_core')
    m.op_add_box((1.5, 1.5, 1.5), (2.5, 2.5, 2.5), name='core_to_pin')
    vol = sorted(round(b['volume'], 6) for b in V.find(m.P, m.T))
    check(vol == [1.0, 7.0, 56.0], 'bodies standing free in each other: volumes %s (exact 1, 7, 56)' % vol)
    _, found, notes = V.parts(m)
    check({n: (p['kind'], sorted(p['patches'])) for n, p in found.items()} == {
        'water': ('fluid', ['water_outer', 'water_to_core']), 'core': ('solid', ['core_to_pin', 'water_to_core']), 'part3': ('solid', ['core_to_pin'])}, 'each with the patches round it (%s)' % ', '.join(found))
    # the same with every other triangle turned: the volumes do not depend on it
    T = m.T.copy()
    T[::2, 1], T[::2, 2] = m.T[::2, 2], m.T[::2, 1]
    check(sorted(round(b['volume'], 6) for b in V.find(m.P, T)) == vol and V.mixed(T) and not V.mixed(m.T), 'also when half of the triangles face the wrong way')
    one = empty()
    one.op_add_box((0, 0, 0), (1, 1, 1), name='b')
    T = one.T.copy()
    T[::3, 1], T[::3, 2] = one.T[::3, 2], one.T[::3, 1]
    out = V.outward(one.P, T)
    A, B, C = (one.P[out[:, i]] for i in range(3))
    check(not V.mixed(out) and abs((A * np.cross(B, C)).sum() / 6 - 1) < 1e-12, 'and one body is turned the right way out')
    # an open surface closes nothing, and says so
    lid = empty()
    lid.op_add_box((0, 0, 0), (1, 1, 1), name='b')
    lid.T, lid.R = lid.T[1:], lid.R[1:]
    _, found, notes = V.parts(lid)
    check(not found and any('open edges' in n for n in notes), 'a surface with a hole closes no volume, and the note says so')


def step(f, layered=False):
    """The pipe as three bodies; layered: a chip on a plate in a stream of water, which wets both (a patch on several pairs)."""
    g = cad._module()
    g.initialize(interruptible=False)
    g.option.setNumber('General.Terminal', 0)
    o = g.model.occ
    if layered:
        w = o.addBox(0, 0, 0, 40, 20, 20)
        plate, chip = o.addBox(10, 5, 0, 20, 10, 2), o.addBox(15, 7, 2, 10, 6, 1)
        o.cut([(3, w)], [(3, plate), (3, chip)], removeTool=False)
    else:
        a = math.pi / 2
        w, m, c = (o.addCylinder(0, 0, 0, L, 0, 0, r, angle=a) for r in (R1, R2, R3))
        o.cut([(3, c)], [(3, m)], removeTool=False)
        o.cut([(3, m)], [(3, w)], removeTool=False)
    o.synchronize()
    g.write(str(f))
    g.finalize()


def pipe(proj, size, kind):
    """The CAD file as the pre-processor opens it, its faces named, and the parts found from it."""
    f = proj / 'pipe.step'
    step(f)
    m = G.Model.load(f)
    want = sorted(round(math.pi / 4 * L * x) for x in (R1**2, R2**2 - R1**2, R3**2 - R2**2))
    got = sorted(round(b['volume']) for b in V.find(m.P, m.T))
    shared = [p['name'] for p in m.patches if '_to_' in p['name']]
    check(all(abs(a / b - 1) < 0.02 for a, b in zip(got, want)) and len(shared) == 2,
          'the CAD file opens as three closed bodies, their volumes %s mm3 (exact %s), the faces they share as patches of their own (%s)' % (got, want, ', '.join(shared)))
    m.op_scale(0.001)
    for q in [q['name'] for q in m.patches if q['name'].endswith('_outer')]:
        m.op_split_by_angle(q, 30)
    c = m.P[m.T].mean(1)
    r = np.hypot(c[:, 1], c[:, 2])
    r1, r2, l = R1 / 1e3, R2 / 1e3, L / 1e3
    for i, n in enumerate([q['name'] for q in m.patches]):
        k = m.R == i
        if '_to_' in n:
            m.op_rename_patch(n, 'wet' if r[k].mean() < (r1 + r2) / 2 else 'joint')
            continue
        x, y, z = c[k].T
        body = 'water' if r[k].max() < r1 else 'inner' if r[k].max() < r2 else 'heater'
        what = 'start' if x.max() < 1e-6 else 'end' if x.min() > l - 1e-6 else 'symY' if abs(y).max() < 1e-6 else 'symZ' if abs(z).max() < 1e-6 else 'skin'
        new = {'waterstart': 'inlet', 'waterend': 'outlet'}.get(body + what, body + '_' + what)
        m.op_rename_patch(n, new)
        if 'sym' in what:
            m.op_set_type(new, 'symmetryPlane')
    m.write(proj / 'constant' / 'geometry.fms', feature_angle=30)
    (proj / 'system' / 'meshDict').write_text('surfaceFile "constant/geometry.fms";\nmaxCellSize %g;\n%s' % (size, 'cutCell { enabled 1; }\n' if kind == 'cut' else ''))
    found = P.find(proj, 'constant/geometry.fms')
    parts = {}
    for q in found['parts'].values():
        name = next(x.split('_')[0] for x in q['patches'] if x.split('_')[0] in ('water', 'inner', 'heater'))
        parts[name] = {'kind': q['kind'] if name == 'water' else 'solid', 'patches': q['patches']}
    check(len(parts) == 3 and parts.get('water', {}).get('kind') == 'fluid' and not found['split'], 'the three parts are found from the surface, the water as a fluid by its inlet')
    return parts


def setting(case, cores, iterations):
    m = S.load(case)
    for path, value in [
            ('physics.flow', 'compressible'), ('physics.densityLaw', 'constant'), ('physics.fluid', 'custom'), ('physics.rho', RHO),
            ('physics.turbulence', 'laminar'), ('physics.mu', 1e-3), ('physics.Cp', CP), ('physics.Pr', 1.0),
            ('boundaries.inlet.role', 'velocityInlet'), ('boundaries.inlet.speed', U), ('boundaries.inlet.T', 300.0), ('boundaries.outlet.role', 'pressureOutlet'),
            ('initial.T', 300.0), ('initial.U', [U, 0, 0]),
            ('solids.heater.rho', 1000.0), ('solids.heater.Cp', 1000.0), ('solids.heater.kappa', K), ('solids.heater.T', 320.0),
            ('solids.inner.rho', 1000.0), ('solids.inner.Cp', 1000.0), ('solids.inner.kappa', K), ('solids.inner.T', 310.0),
            ('px.regions.heater.source', 'power'), ('px.regions.heater.power', Q * L / 1e3 / 4),
            ('px.regions.heater.contact.joint_on_heater_joint.kind', 'resistance'), ('px.regions.heater.contact.joint_on_heater_joint.resistance', CONTACT),
            ('px.regions.inner.contact.wet_on_inner_wet.kind', 'layer'), ('px.regions.inner.contact.wet_on_inner_wet.thickness', LAYER[0]),
            ('px.regions.inner.contact.wet_on_inner_wet.conductivity', LAYER[1]),
            ('numerics.residualTarget', 1e-7), ('run.iterations', iterations), ('run.writeEvery', iterations), ('run.cores', cores)]:
        m = S.set_value(case, m, path, value)
    return m


def field(case, region, name, time_name):
    """Values and centres of the cells of a region, from the C and T written by the run (ascii or binary lists)."""
    f = case / time_name / region / name
    raw = f.read_bytes()
    m = re.search(rb'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', raw)
    n, wide = int(m.group(2)), 3 if m.group(1) == b'vector' else 1
    if re.search(rb'format\s+binary', raw[:1000]):
        a = np.frombuffer(raw, '<f8', n * wide, m.end())
    else:
        a = np.array(raw[m.end():raw.index(b'\n)', m.end())].replace(b'(', b' ').replace(b')', b' ').split(), float)
    return a.reshape(n, 3) if wide == 3 else a


def steps(case, bashrc):
    """The steps of the temperature over a slice of the pipe three quarters down it."""
    t = max((d.name for d in case.iterdir() if re.fullmatch(r'\d+', d.name) and d.name != '0'), key=int)
    import subprocess
    for region in ('fluid', 'inner', 'heater'):
        subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2"; foamPostProcess -time %s -region %s -funcs "(writeCellCentres writeCellVolumes)" > log.centres.%s 2>&1' % (t, region, region),
                        'bash', str(bashrc), str(case)])
    s, at, r1, r2 = Q / (RHO * U * math.pi * (R1 / 1e3)**2 * CP), 0.15, R1 / 1e3, R2 / 1e3
    out, data = {}, {}
    for region in ('fluid', 'inner', 'heater'):
        c, T = field(case, region, 'C', t), field(case, region, 'T', t)
        k = np.abs(c[:, 0] - at) < 0.006
        data[region] = (np.hypot(c[k, 1], c[k, 2]), T[k] - s * (c[k, 0] - at), k)
    r, T, k = data['fluid']
    w = field(case, 'fluid', 'U', t)[k, 0] * field(case, 'fluid', 'Vc', t)[k]
    bulk = (T * w).sum() / w.sum()

    def fit(columns, T, *where):
        a = np.linalg.lstsq(columns(r), T, rcond=None)[0]
        return [float((columns(np.array([x])) @ a)[0]) for x in where]
    wall, = fit(lambda r: np.c_[np.ones(len(r)), (r / r1)**2, (r / r1)**4], T, r1)
    r, T, _ = data['inner']
    inner1, inner2 = fit(lambda r: np.c_[np.ones(len(r)), np.log(r / r1)], T, r1, r2)
    r, T, _ = data['heater']
    outer, = fit(lambda r: np.c_[np.ones(len(r)), np.log(r / r2), (r / r2)**2 - 1], T, r2)
    out['water, mean to wall'] = wall - bulk, Q * 11 / (48 * math.pi * K)
    out['the thin layer'] = inner1 - wall, Q * LAYER[0] / LAYER[1] / (2 * math.pi * r1)
    out['the inner sleeve'] = inner2 - inner1, Q * math.log(R2 / R1) / (2 * math.pi * K)
    out['the contact'] = outer - inner2, Q * CONTACT / (2 * math.pi * r2)
    out['the rise of the water'] = bulk - 300, s * at
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', type=Path, default=REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build')
    ap.add_argument('--kind', choices=('snapped', 'cut'), default='snapped')
    ap.add_argument('--size', type=float, default=5e-4)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--cores', type=int, default=1)
    ap.add_argument('--work', type=Path)
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '13'
    print('OpenFOAM %s, mesher build %s, %s mesh' % (os.environ['MESHER_OPENFOAM_VERSION'], a.build, a.kind))
    proj = (a.work or REPO / 'work' / ('solids_test_%s_of%s' % (a.kind, os.environ['MESHER_OPENFOAM_VERSION']))).resolve()
    shutil.rmtree(proj, ignore_errors=True)
    (proj / 'constant').mkdir(parents=True)
    (proj / 'system').mkdir()
    finding()
    try:
        cad._module()
    except Exception as e:  # noqa: BLE001
        print('  no CAD reader here (%s): the rest needs one' % str(e)[:80])
        return

    print('a chip on a plate, both in the water')
    step(proj / 'chip.step', layered=True)
    m = G.Model.load(proj / 'chip.step')
    _, found, _ = V.parts(m)
    inter = {}
    for n, p in found.items():
        for q in p['patches']:
            inter.setdefault(q, []).append(n)
    pairs = sorted(len(w) for w in inter.values())
    check(len(found) == 3 and pairs.count(2) == 3, 'three parts and three interfaces: water-plate, water-chip, plate-chip (%s)' % ', '.join(q for q, w in inter.items() if len(w) == 2))

    print('the pipe')
    parts = pipe(proj, a.size, a.kind)
    d = P.define(proj, 'constant/geometry.fms', parts)
    kinds = {i['patch']: i['type'] for i in P.interfaces(d)}
    check(kinds == {'wet': 'heat', 'joint': 'solids'}, 'their interfaces: water on the inner sleeve, sleeve on sleeve (%s)' % kinds)
    t = time.time()
    st = P.mesh_all(proj, a.build, a.threads)
    check(st['ready'] and all(p['ok'] for p in st['parts']) and P.meshing(proj) is None, 'all parts are meshed in one go and pass: %s cells, %.0f s'
          % (' + '.join(str(p['cells']) for p in st['parts']), time.time() - t))
    stamp = [(P.part_case(proj, n) / 'STATUS').stat().st_mtime_ns for n in parts]
    P.mesh_all(proj, a.build, a.threads)
    check(stamp == [(P.part_case(proj, n) / 'STATUS').stat().st_mtime_ns for n in parts], 'and not meshed again when nothing has changed')
    r = P.assemble(proj, bashrc=bashrc)
    case = Path(r['case'])
    heater = {p['name']: p for p in S.read_patches(case, 'heater')}
    check(r['meshOK'] and sorted(r['solids']) == ['heater', 'inner'] and heater.get('joint_on_heater_joint', {}).get('neighbourRegion') == 'inner',
          'joined: two solid regions that touch, all passing the mesh check')

    print('the run')
    model = setting(case, a.cores, 1500)
    errs = [q['message'] for q in S.problems(case, model) if q['level'] == 'error']
    if not check(not errs, 'the set-up is accepted' + (': ' + '; '.join(errs)[:200] if errs else '')):
        return
    S.save(case, model)
    S.write(case, model)
    t = time.time()
    RUN.start(case, model, bashrc, fresh=True)
    while RUN.running(case) and time.time() - t < 600:
        time.sleep(0.5)
    st = RUN.status(case)
    if not check(st['state'] in ('CONVERGED', 'FINISHED'), 'the run ends by itself: %s, %.0f s' % (st['text'][:80], time.time() - t)):
        return
    # (ten cells of 0.5 mm across the water)
    room = 0.02 * max(1.0, a.size / 5e-4)
    for name, (x, y) in steps(case, bashrc).items():
        limit = room if name in ('water, mean to wall', 'the inner sleeve', 'the thin layer') else 0.02
        check(abs(x / y - 1) < limit, '%s: %.3f K, exact %.3f (%+.1f %%)' % (name, x, y, 100 * (x / y - 1)))


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
