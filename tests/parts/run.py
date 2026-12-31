#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Meshing part by part and joining the parts (tools/parts/parts.py). Meshes only: no solver runs.

    tests/parts/run.py [--build DIR] [--threads N] [--work DIR]

One geometry: a channel with a cylindrical region round a paddle (a part that could turn) and a
solid block standing in the stream. Three parts: outer (fluid: the channel, round the cylinder
and the block), rotor (fluid: inside the cylinder, round the paddle), block (solid).

Checked: each part is meshed by itself and passes; the joined case has one fluid mesh with a
cell zone per fluid part, the solid as a region, a couple at the cylinder and a couple between
the block and the fluid; all regions pass the mesh check; after one part is re-meshed with other
settings the other parts are untouched, the changed part is the only one that had to be meshed,
and the case can be joined again, with every point where it was in its part; a part that is not
meshed or is out of date stops the joining with the reason."""
import argparse
import json
import os
import re
import shutil
import sys
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parents[2]
for d in ('tools/parts', 'tools/preprocess', 'tools/solver', 'tools/summary'):
    sys.path.insert(0, str(REPO / d))
import surface as G  # noqa: E402
import parts as P  # noqa: E402
import setup as S  # noqa: E402
from layer_report import Mesh  # noqa: E402

FAILED = []
H = 0.06


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def main():
    ap = argparse.ArgumentParser()
    default = REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build'
    ap.add_argument('--build', type=Path, default=default)
    ap.add_argument('--threads', type=int, default=4)
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'parts_test')
    a = ap.parse_args()
    f = a.build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    v = re.search(r'openfoam[-_]?(\d+)', bashrc, re.I)
    os.environ['MESHER_OPENFOAM_VERSION'] = v.group(1) if v else '13'
    print('OpenFOAM %s, mesher build %s' % (os.environ['MESHER_OPENFOAM_VERSION'], a.build))
    proj = a.work.resolve()
    shutil.rmtree(proj, ignore_errors=True)
    (proj / 'constant').mkdir(parents=True)
    (proj / 'system').mkdir()
    m = G.Model(np.zeros((0, 3)), np.zeros((0, 3), int), np.zeros(0, int), [])
    m.op_add_box((-1.0, -0.6, -0.6), (2.0, 0.6, 0.6), faces=['inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'])
    m.op_add_cylinder((-0.25, 0, 0), (0.25, 0, 0), 0.4, name='ring', segments=96)
    m.op_add_box((-0.04, -0.22, -0.03), (0.04, 0.22, 0.03), name='paddle', type='wall')
    m.op_add_box((0.9, -0.2, -0.2), (1.3, 0.2, 0.2), name='blockWall', type='wall')
    m.write(proj / 'constant' / 'geometry.fms', feature_angle=30)
    (proj / 'system' / 'meshDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }\n'
        'surfaceFile "constant/geometry.fms";\nmaxCellSize %g;\n'
        'localRefinement\n{\n    ring { cellSize %g; }\n    paddle { cellSize %g; }\n    blockWall { cellSize %g; }\n}\n' % (H, H / 2, H / 2, H / 2))

    print('the parts')
    d = P.define(proj, 'constant/geometry.fms', {
        'outer': {'kind': 'fluid', 'patches': ['inlet', 'outlet', 'sides', 'ring', 'blockWall']},
        'rotor': {'kind': 'fluid', 'patches': ['ring', 'paddle']},
        'block': {'kind': 'solid', 'patches': ['blockWall'], 'mesh': {'maxCellSize': H / 2}}})
    inter = {i['patch']: i['type'] for i in P.interfaces(d)}
    check(inter == {'ring': 'couple', 'blockWall': 'heat'}, 'a patch named by two parts is an interface: %s' % inter)
    try:
        P.define(proj, 'constant/geometry.fms', {'outer': {'kind': 'fluid', 'patches': ['inlet', 'nothere']}})
        check(False, 'a patch that is not in the surface is refused')
    except P.PartsError as e:
        check('nothere' in str(e), 'a patch that is not in the surface is refused (%s)' % str(e)[:60])
    try:
        P.define(proj, 'constant/geometry.fms', {'outer': {'kind': 'fluid', 'patches': ['inlet', 'outlet', 'sides', 'ring']},
                                                 'block': {'kind': 'solid', 'patches': ['blockWall']},
                                                 'plate': {'kind': 'solid', 'patches': ['blockWall', 'paddle']}})
        got = [i for i in P.interfaces(P.load(proj)) if i['patch'] == 'blockWall']
        check(len(got) == 1 and got[0]['type'] == 'solids' and sorted(got[0]['parts']) == ['block', 'plate'], 'two solid parts may share a patch: %s' % got)
    except P.PartsError as e:
        check(False, 'two solid parts may share a patch (%s)' % str(e)[:90])
    P.define(proj, 'constant/geometry.fms', d['parts'])
    st = P.status(proj)
    check(all(p['state'] == 'not prepared' for p in st['parts']) and not st['ready'], 'nothing is prepared yet')
    try:
        P.assemble(proj, bashrc=bashrc)
        check(False, 'joining before the parts are meshed is refused')
    except P.PartsError as e:
        check('mesh it first' in str(e), 'joining before the parts are meshed is refused (%s)' % str(e)[:50])

    info = P.prepare(proj, 'rotor')
    md = (Path(info['case']) / 'system' / 'meshDict').read_text()
    check(sorted(info['patches']) == ['paddle', 'ring'] and 'blockWall' not in md and 'paddle' in md and 'rotor.fms' in md,
          'a part\'s case holds its own patches and the settings that concern them (rotor: %s)' % ', '.join(info['patches']))

    print('meshing one part at a time')
    for name in ('outer', 'rotor', 'block'):
        s = P.mesh(proj, name, a.build, a.threads, 20, 10)
        check(s['state'] == 'meshed' and s.get('ok'), '%s: %s' % (name, (s['status'] or 'no STATUS')[:70]))
    st = P.status(proj)
    if not check(st['ready'], 'all parts are meshed and pass'):
        return
    cells = {p['part']: p['cells'] for p in st['parts']}

    print('joined')
    r = P.assemble(proj, bashrc=bashrc)
    case = Path(r['case'])
    check(r['meshOK'] and r['regions']['fluid']['cells'] == cells['outer'] + cells['rotor'] and r['regions']['block']['cells'] == cells['block'],
          'one fluid mesh of %d cells (outer %d + rotor %d) and the solid region block of %d, all passing the mesh check'
          % (r['regions']['fluid']['cells'] or 0, cells['outer'], cells['rotor'], r['regions']['block']['cells'] or 0))
    import mesh_verdict as V
    check(V.launch_warning(case) is None and not r.get('warnings'), 'no warning before a run: every part passed its checks and they meet closely (%s)' % V.launch_warning(case))
    log = 'patch %s in region x with 4 faces\nmax openness/error/depth/angle = 1e-15/%s/2/3\nCell min/average/max projected volume fraction = 0/0.1/%s\n'
    said = [P.poorly_met(log % ('block_blockWall', e, v), P.interfaces(P.load(proj))) for e, v in ((600, 1900), (0.01, 1900), (600, 0.4))]
    check([len(q) for q in said] == [1, 0, 0] and 'outer and block' in said[0][0] and 'blockWall' in said[0][0], 'two meshes that do not meet closely are named (%s)' % said[0])
    check(sorted(r['zones']) == ['outer', 'rotor'], 'a cell zone for each fluid part (%s)' % ', '.join(r['zones']))
    fluid = {p['name']: p for p in S.read_patches(case)}
    solid = {p['name']: p for p in S.read_patches(case, 'block')}
    ring = [n for n, p in fluid.items() if p['type'] == 'nonConformalCyclic']
    check(len(ring) == 2 and all('ring' in n for n in ring), 'the cylinder is a couple between the two fluid parts (%s)' % ', '.join(ring))
    heat_f = [n for n, p in fluid.items() if p['type'].startswith('nonConformalMapped')]
    heat_s = [n for n, p in solid.items() if p['type'].startswith('nonConformalMapped')]
    check(len(heat_f) == 1 and len(heat_s) == 1 and fluid[heat_f[0]].get('neighbourRegion') == 'block',
          'the block\'s surface couples the fluid to the solid region (%s <-> %s)' % (', '.join(heat_f), ', '.join(heat_s)))
    check('outer_blockWall' in fluid and 'block_blockWall' in solid and 'outer_ring' in fluid and 'rotor_ring' in fluid,
          'each side of an interface keeps a patch of its own, named after its part')
    text = (case / 'system' / 'meshDict').read_text()
    check('assembledFrom' in text and (case / 'constant' / 'geometry.fms').exists() and (case / 'STATUS').read_text().startswith('PASS'),
          'the joined case says what it was made from and carries the geometry of all parts')
    try:
        mdl = S.load(case)
        ctx_regions = S.read_regions(case)
        check('block' in ctx_regions and S.read_cell_zones(case), 'the solver setup sees the solid region and the cell zones (%s; %s)'
              % (', '.join(ctx_regions), ', '.join(S.read_cell_zones(case))))
        check(bool(mdl), 'and loads the case')
    except Exception as e:  # noqa: BLE001
        check(False, 'the solver setup opens the joined case (%s)' % str(e)[:150])

    # what the solver setup writes for the joined case (files only; no run)
    try:
        mdl = S.load(case)
        for path, value in (('boundaries.inlet.role', 'velocityInlet'), ('boundaries.outlet.role', 'pressureOutlet'), ('boundaries.sides.role', 'wall'),
                            ('physics.flow', 'compressible'), ('physics.time', 'transient'), ('physics.turbulence', 'laminar'),
                            ('run.cores', 1)):
            mdl = S.set_value(case, mdl, path, value)
        errs = [q['message'] for q in S.problems(case, mdl) if q['level'] == 'error']
        files = S.generate(case, mdl) if not errs else {}

        def bc(name, patch):
            t = files.get(name, '')
            t = t[t.index('boundaryField'):] if 'boundaryField' in t else ''
            mm = re.search(r'\b%s\s*\{([^{}]*)\}' % re.escape(patch), t)
            return ' '.join(mm.group(1).split()) if mm else ''
        roles = {k: v.get('role') for k, v in mdl['boundaries'].items()}
        # the fluid runs as the region "fluid" (a wall that conducts heat between parts: tools/solver/setup.py FLUID_REGION)
        fl = '0/fluid/'
        check('0/fluid/U' in files and '0/U' not in files and 'regionSolvers' in files.get('system/controlDict', '')
              and re.search(r'\bfluid\s+fluid\s*;', files.get('system/controlDict', '')) is not None,
              'the fluid of the joined case runs as the region "fluid" (its fields in 0/fluid), so that it can be split for a parallel run')
        check(not errs and roles.get('outer_blockWall') == 'wall' and roles.get('outer_ring') == 'slidingInterface',
              'the setup takes the fluid\'s side of the block as a wall and the sides of the cylinder as a sliding interface' + (': ' + '; '.join(errs)[:120] if errs else ''))
        check('coupledTemperature' in bc(fl + 'T', heat_f[0]) and 'coupledTemperature' in bc('0/block/T', heat_s[0])
              and 'noSlip' in bc(fl + 'U', heat_f[0]) and 'zeroGradient' in bc(fl + 'T', 'outer_blockWall') and 'zeroGradient' in bc('0/block/T', 'block_blockWall'),
              'heat passes through the couple between the block and the fluid; what the other side does not cover is an insulated wall')
        check('nonConformalCyclic' in bc(fl + 'U', ring[0]) and 'nonConformalCyclic' in bc(fl + 'p', ring[1]) and 'constant/block/physicalProperties' in files,
              'the cylinder\'s couple and the solid\'s properties are written')
    except Exception as e:  # noqa: BLE001
        check(False, 'the solver setup writes the files of the joined case (%s)' % str(e)[:150])

    print('one part changed')
    stamps = {n: (P.part_case(proj, n) / 'constant' / 'polyMesh' / 'owner').stat().st_mtime_ns for n in ('outer', 'block')}
    mdf = P.part_case(proj, 'rotor') / 'system' / 'meshDict'
    mdf.write_text(re.sub(r'maxCellSize\s+[^;]+;', 'maxCellSize %g;' % (H * 0.75), mdf.read_text(), count=1))
    st = {p['part']: p['state'] for p in P.status(proj)['parts']}
    check(st == {'outer': 'meshed', 'rotor': 'stale', 'block': 'meshed'}, 'after its settings change only that part is out of date (%s)' % st)
    try:
        old = P.assemble(proj, bashrc=bashrc)
        check(any('rotor is older' in w for w in old.get('warnings', [])) and old['regions']['fluid']['cells'] == cells['outer'] + cells['rotor'],
              'joining with a part out of date goes through on its mesh and says so (%s)' % old.get('warnings'))
    except P.PartsError as e:
        check(False, 'joining with a part out of date goes through (%s)' % str(e)[:80])
    s = P.mesh(proj, 'rotor', a.build, a.threads, 20, 10)
    check(s['state'] == 'meshed' and s.get('ok') and s['cells'] != cells['rotor'], 'the rotor is meshed again by itself: %d cells (was %d)' % (s['cells'] or 0, cells['rotor']))
    check(all((P.part_case(proj, n) / 'constant' / 'polyMesh' / 'owner').stat().st_mtime_ns == t for n, t in stamps.items()),
          'the other parts\' meshes were not touched')
    # (in a case that asks for few digits: with them, two points of a thin layer far from the origin would be one)
    cd = P.part_case(proj, 'outer') / 'system' / 'controlDict'
    cd.write_text(cd.read_text().replace('writeFormat binary;', 'writeFormat ascii; writePrecision 6;'))
    r2 = P.assemble(proj, bashrc=bashrc)
    check(r2['meshOK'] and r2['regions']['fluid']['cells'] == cells['outer'] + s['cells'], 'and the case is joined again: %d fluid cells' % (r2['regions']['fluid']['cells'] or 0))
    whole, part = ({x.tobytes() for x in np.ascontiguousarray(Mesh(str(c)).P)} for c in (r2['case'], P.part_case(proj, 'outer')))
    check(part <= whole and (Path(r2['case']) / 'system' / 'controlDict').read_text() == cd.read_text(),
          'with every point of a part where it was, to the last digit, though its controlDict asks for 6 digits')
    print(json.dumps({'case': r2['case'], 'couples': r2['couples']}, default=str)[:300])


if __name__ == '__main__':
    main()
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
