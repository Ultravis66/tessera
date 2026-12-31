#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The flows that tools/solver/setup.py writes itself give the same files, byte for byte, as they did before.

    tests/solver/physics/same_files.py                        against the sums kept in same_files.json
    tests/solver/physics/same_files.py --against <tools/solver of another checkout>     file by file, with the differences
    tests/solver/physics/same_files.py --keep                 write same_files.json anew (after a change that is meant)

Every variant of tests/solver/run_matrix.py and some more (a sliding mesh, a body moved by its walls, stages, monitors,
recorded views), for OpenFOAM 14 and 13, on a small box written here: no OpenFOAM is needed. The form is compared
too (its sections and fields; the entries that tools/solver/physics adds to the Flow list are left out)."""
import argparse
import difflib
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
SUMS = HERE / 'same_files.json'
MODELS = os.path.join(tempfile.gettempdir(), 'mesher_same_files_models')   # a fixed place: the path stands in the files
HEAD = 'FoamFile { format ascii; class %s; location "constant/polyMesh"; object %s; }\n'


def box(case, n=4, zones=False, couple=False, solid=False):
    """A box of n^3 cells with the patches of run_matrix.py: inlet (z = 0), outlet (z = 1), orificeRegion (x = 0) and
    fixedWalls."""
    pm = Path(case) / 'constant' / 'polyMesh'
    pm.mkdir(parents=True, exist_ok=True)
    (Path(case) / 'system').mkdir(exist_ok=True)
    P = lambda i, j, k: i + (n + 1) * (j + (n + 1) * k)      # noqa: E731
    C = lambda i, j, k: i + n * (j + n * k)                  # noqa: E731
    points = ['(%g %g %g)' % (i / n, j / n, k / n) for k in range(n + 1) for j in range(n + 1) for i in range(n + 1)]
    inner, groups = [], {'inlet': [], 'outlet': [], 'orificeRegion': [], 'fixedWalls': []}
    quad = {'x': lambda i, j, k: [P(i, j, k), P(i, j + 1, k), P(i, j + 1, k + 1), P(i, j, k + 1)],
            'y': lambda i, j, k: [P(i, j, k), P(i, j, k + 1), P(i + 1, j, k + 1), P(i + 1, j, k)],
            'z': lambda i, j, k: [P(i, j, k), P(i + 1, j, k), P(i + 1, j + 1, k), P(i, j + 1, k)]}
    for k in range(n):
        for j in range(n):
            for i in range(n):
                me = C(i, j, k)
                for axis, (a, b, c) in (('x', (1, 0, 0)), ('y', (0, 1, 0)), ('z', (0, 0, 1))):
                    at = {'x': i, 'y': j, 'z': k}[axis]
                    if at == 0:
                        name = {'x': 'orificeRegion', 'y': 'fixedWalls', 'z': 'inlet'}[axis]
                        groups[name].append((quad[axis](i, j, k)[::-1], me))
                    if at < n - 1:
                        inner.append((quad[axis](i + a, j + b, k + c), me, C(i + a, j + b, k + c)))
                    else:
                        groups['outlet' if axis == 'z' else 'fixedWalls'].append((quad[axis](i + a, j + b, k + c), me))
    faces = [f for f, _, _ in inner] + [f for g in groups.values() for f, _ in g]
    owner = [o for _, o, _ in inner] + [o for g in groups.values() for _, o in g]
    lists = {'points': ('vectorField', points), 'faces': ('faceList', ['4(%s)' % ' '.join(map(str, f)) for f in faces]),
             'owner': ('labelList', owner), 'neighbour': ('labelList', [q for _, _, q in inner])}
    for name, (cls, rows) in lists.items():
        (pm / name).write_text(HEAD % (cls, name) + '\n%d\n(\n%s\n)\n' % (len(rows), '\n'.join(map(str, rows))))
    text, at = [], len(inner)
    for name, g in groups.items():
        text.append('    %s\n    {\n        type            %s;\n        nFaces          %d;\n        startFace       %d;\n    }\n'
                    % (name, 'patch' if name in ('inlet', 'outlet') else 'wall', len(g), at))
        at += len(g)
    if couple:
        for a, b in (('orificeRegion', 'fixedWalls'), ('fixedWalls', 'orificeRegion')):
            text.append('    nonConformalCyclic_on_%s\n    {\n        type            nonConformalCyclic;\n        nFaces          0;\n'
                        '        startFace       %d;\n        neighbourPatch  nonConformalCyclic_on_%s;\n        originalPatch   %s;\n    }\n' % (a, at, b, a))
    if solid:
        text = [t.replace('type            wall;', 'type            mappedWall;\n        neighbourRegion solid;') if 'orificeRegion' in t else t for t in text]
    (pm / 'boundary').write_text(HEAD % ('polyBoundaryMesh', 'boundary') + '\n%d\n(\n%s)\n' % (len(text), ''.join(text)))
    if zones:
        (pm / 'cellZones').write_text(HEAD % ('regIOobject', 'cellZones') + '\n1\n(\nrotor\n{\n    type cellZone;\n    cellLabels List<label> 2(0 1);\n}\n)\n')
    if solid:
        shutil.copytree(pm, Path(case) / 'constant' / 'solid' / 'polyMesh')
        b = Path(case) / 'constant' / 'solid' / 'polyMesh' / 'boundary'
        b.write_text(b.read_text().replace('neighbourRegion solid;', 'neighbourRegion region0;'))


def variants():
    """{name: (kind of box, [(path, value)])}"""
    sys.path.insert(0, str(REPO / 'tests' / 'solver'))
    import run_matrix as RM
    out = {}
    for name, v in RM.V.items():
        if name.startswith('cht_'):
            v = [(p.replace('fixedWalls_top', 'fixedWalls'), x) for p, x in v if 'region0_to_solid' not in p]
            if not any(p == 'physics.flow' for p, _ in v):
                v = [('physics.flow', 'compressible')] + v
            out[name] = ({'solid': True}, RM.base[:2] + v, RM.base[2:])
        else:
            out[name] = ({}, RM.base[:2] + v, RM.base[2:])
    tr = [('physics.time', 'transient')]
    turn = tr + [('physics.rotation', True), ('physics.rotationMethod', 'slidingMesh'), ('physics.rotationZone', 'rotor'), ('physics.rotationRpm', 60.0)]
    body = tr + [('physics.bodyMotion', True), ('physics.bodyPatches', ['orificeRegion']), ('physics.bodyInner', 0.1), ('physics.bodyOuter', 0.4), ('physics.bodyRemesh', False)]
    shut = [('boundaries.inlet.role', 'wall'), ('boundaries.outlet.role', 'wall')]
    more = {
        'sliding': ({'zones': True, 'couple': True}, turn),
        'sliding_rocks': ({'zones': True, 'couple': True}, turn + [('physics.rotationMotion', 'oscillating')]),
        'sliding_free': ({'zones': True, 'couple': True}, turn + [('physics.rotationMotion', 'free'), ('numerics.outerCorrectors', 2)]),
        'frame_zone': ({'zones': True}, [('physics.rotation', True), ('physics.rotationZone', 'rotor'), ('physics.rotationRpm', 60.0)]),
        'moved_walls': ({}, tr + [('physics.rotation', True), ('physics.rotationMethod', 'walls'), ('physics.rotationPatches', ['orificeRegion']),
                                  ('physics.rotationRpm', 60.0)]),
        # a body moved by the flow in a box without an opening: the level of the pressure is pinned, and the fluxes are corrected for
        # the moved mesh (a liquid with energy is refused here: OpenFOAM pins nothing in that correction, see physics/_moving.py)
        'body_closed_box': ({}, body + shut),
        'body_closed_liquid': ({}, [('physics.flow', 'compressible'), ('physics.densityLaw', 'constant')] + body + shut),
        'staged': ({}, [('run.staged', True), ('monitors.forcePatches', ['fixedWalls']), ('monitors.coefficients', True)]),
        'closed_box': ({}, tr + [('boundaries.inlet.role', 'wall'), ('boundaries.outlet.role', 'wall'), ('boundaries.outlet.motion', 'moving')]),
        'closed_box_gas': ({}, tr + [('physics.flow', 'compressible'), ('boundaries.inlet.role', 'wall'), ('boundaries.outlet.role', 'wall')]),
        'closed_box_vof': ({}, [('physics.flow', 'vof'), ('boundaries.inlet.role', 'wall'), ('boundaries.outlet.role', 'wall')]),
        'adjusted_vof': ({}, [('physics.flow', 'vof'), ('run.adjustTimeStep', True)]),
        'flow_and_back': ({}, [('physics.flow', 'compressible'), ('physics.flow', 'vof'), ('physics.flow', 'supersonic'), ('physics.flow', 'incompressible')]),
        'potential': ({}, [('initial.potentialFlow', True), ('numerics.accuracy', 'accurate')]),
    }
    for name, (kind, v) in more.items():
        out[name] = (kind, RM.base[:2] + v, RM.base[2:])
    return out


def dump(tools, out):
    """In a process of its own: the files and forms of every variant as the setup code in <tools> makes them."""
    sys.path.insert(0, str(tools))
    import setup as S
    S.physical_cores = lambda: 4                    # (asked of the system 3000 times otherwise)
    result = {}
    root = Path(tempfile.mkdtemp(prefix='same_files_'))
    try:
        kinds = {}
        for name, (kind, first, then) in variants().items():
            key = '_'.join(sorted(kind)) or 'box'
            case = root / key / 'case'
            if key not in kinds:
                box(case, **kind)
                kinds[key] = case
            m = S.defaults(case)
            m['run']['cores'] = 4
            try:
                for i, (p, v) in enumerate(first + then):
                    try:
                        m = S.set_value(case, m, p, v)
                    except S.SetupError as e:
                        if i < len(first) or 'no setting' not in str(e):
                            raise
                if name == 'staged':
                    m = S.stage_edit(case, m, 'add')
                for kindof in ('force', 'surface', 'volume', 'probe') if name == 'staged' else ():
                    m = S.monitor_edit(case, m, 'add', kind=kindof)
                files = S.generate(case, m)
            except S.SetupError as e:
                files = {'refused': str(e)}
            form = S.form(case, m)
            for f in form['sections'][0]['fields']:
                if f.get('path') == 'physics.flow':
                    f['options'] = [o for o in f['options'] if o[0] in ('incompressible', 'compressible', 'supersonic', 'vof')]
                    f.pop('help', None)
            for s in form['sections']:
                for f in s['fields']:
                    if f.get('path') == 'run.cores':
                        f.pop('max', None), f.pop('help', None)
            result[name] = dict(files, model=json.dumps(m, sort_keys=True, indent=1), form=json.dumps(form, sort_keys=True, indent=1))
    finally:
        shutil.rmtree(root, ignore_errors=True)
    Path(out).write_text(json.dumps(result).replace(str(root), '<case>'))


def made_by(tools, version):
    out = Path(tempfile.mkstemp(suffix='.json')[1])
    env = dict(os.environ, MESHER_OPENFOAM_VERSION=version, MESHER_OF_MODELS=MODELS, OPENFOAM_BASHRC='/opt/openfoam%s/etc/bashrc' % version)
    d = Path(MODELS) / ('lib-of' + version)
    d.mkdir(parents=True, exist_ok=True)
    for lib in ('shockFluidMRF', 'densityFluid', 'rotatingFrameWork', 'bodyFixedMotion', 'prescribedBodyMotion', 'placedBodyMotion', 'transitionModels'):
        (d / ('lib%s.so' % lib)).touch()            # (only looked for: a missing one is an error of the setup)
    try:
        r = subprocess.run([sys.executable, '-B', __file__, '--dump', str(tools), str(out)], env=env, capture_output=True, text=True)
        if r.returncode:
            sys.exit('the setup code of %s failed:\n%s' % (tools, r.stderr[-3000:]))
        if 'automatic values' in r.stderr:
            print('\n'.join(sorted({t for t in r.stderr.splitlines() if 'automatic values' in t})[:10]))
        return json.loads(out.read_text())
    finally:
        out.unlink(missing_ok=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--against', help='tools/solver of another checkout')
    ap.add_argument('--keep', action='store_true')
    ap.add_argument('--dump', nargs=2, metavar=('TOOLS', 'OUT'), help=argparse.SUPPRESS)
    a = ap.parse_args()
    if a.dump:
        return dump(*a.dump)
    bad, kept, count = [], {}, 0
    want = json.loads(SUMS.read_text()) if SUMS.exists() and not (a.against or a.keep) else {}
    for v in ('14', '13'):
        new = made_by(REPO / 'tools' / 'solver', v)
        if a.against:
            old = made_by(Path(a.against).resolve(), v)
            for name in new:
                for f in sorted(set(new[name]) | set(old[name])):
                    count += 1
                    if new[name].get(f) != old[name].get(f):
                        bad.append('OpenFOAM %s, %s: %s' % (v, name, f))
                        if len(bad) <= 6:
                            print('\n'.join(list(difflib.unified_diff((old[name].get(f) or '').splitlines(), (new[name].get(f) or '').splitlines(),
                                                                      'before', 'now', lineterm='', n=1))[:30]))
        sums = {name: {f: hashlib.sha256(t.encode()).hexdigest()[:12] for f, t in files.items() if f not in ('form', 'model')} for name, files in new.items()}
        kept[v] = sums
        for name, files in want.get(v, {}).items():
            for f in sorted(set(files) | set(sums.get(name, {}))):
                count += 1
                if files.get(f) != sums.get(name, {}).get(f):
                    bad.append('OpenFOAM %s, %s: %s' % (v, name, f))
                    if len(bad) <= 40 and f in new.get(name, {}):        # (only sums are kept: here is what was written now)
                        there = Path(tempfile.gettempdir()) / 'same_files_differ' / v / name / f
                        there.parent.mkdir(parents=True, exist_ok=True)
                        there.write_text(new[name][f])
                        bad[-1] += ' (as written now: %s)' % there
        print('OpenFOAM %s: %d set-ups, %d of them refused by the setup' % (v, len(new), sum('refused' in f for f in new.values())))
    if a.keep:
        SUMS.write_text(json.dumps(kept, indent=0, sort_keys=True) + '\n')
        print('kept in %s' % SUMS)
        return 0
    if not count:
        sys.exit('nothing to compare with: %s is missing' % SUMS)
    print('%d files compared, %d differ' % (count, len(bad)))
    for b in bad[:40]:
        print('  ' + b)
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
