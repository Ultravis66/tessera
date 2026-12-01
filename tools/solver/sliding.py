#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Sliding mesh: join a rotating region and the region around it into one case.

    tools/solver/sliding.py assemble --stator CASE --rotor CASE --out CASE
                            [--stator-patch NAME] [--rotor-patch NAME] [--zone rotating]
                            [--axis "x y z"] [--origin "x y z"] [--rpm N]
    tools/solver/sliding.py coverage CASE
    tools/solver/sliding.py periodic CASE --patches A B --angle DEG [--axis "x y z"] [--origin "x y z"]
                          [--allow-partial]

The two regions are meshed as two ordinary cases:

  rotor   the region that turns: a body of revolution about the axis (a cylinder, say) as a
          patch, with the rotating parts (blades, hub) inside it as walls;
  stator  everything else, with the same body of revolution as a patch around a hole.

`assemble` gives the rotor's cells a cell zone, merges the two meshes into a new case and joins
the two interface patches with OpenFOAM's non-conformal couple. The interface patches are found
by name (the one patch in each case whose name contains "interface") unless given. Rotor
patches whose names are also used in the stator are renamed rotor_<name>: the rotating and the
standing part of a wall need different motions. With --rpm the solver setup of the new case is
filled in (rotation as a sliding mesh, transient); the rest is set in the Solver tab or with
tools/solver/setup.py as for any case.

`coverage` reads, from a run's log, how much of each interface face the other side covers:
1 everywhere is a perfect fit; what is not covered acts as a wall without friction.

What fits (duct with a turning cylinder, uniform flow, 2026-11-24): the stator snapped; the
rotor snapped (coverage 1/1/1, the stream undisturbed to 0.05 %) or cut cells with offset layers
on its walls (coverage 0.92 at worst, 0.999995 on average). A cut-cell stator rounds the rim of
the hole (coverage down to 0 without the sharp-edge switches, 0.66 with them); a cut-cell rotor
without layers has a few interface faces split by the mesher's repair (coverage 0.37 there).
See docs/GUIDE.md, "Sliding mesh (a region that really turns)".

`periodic` joins the two periodic sides of a passage (a rotor sector, Rotor 37) by the same kind of couple
with a rotational transform: A and B are ordinary patches of one mesh, B turned by the angle about the axis
lands on A (Rotor 37: periodic_1 at +10 degrees, periodic_2 at -10, axis z, angle +20; -20 finds nothing to
couple). The sides may have different face subdivisions. Their transformed surfaces must cover each other.
Use --allow-partial only for a designed residual wall. The solver setup leaves this wall on the original
patches and makes it turn with the rotating frame."""
import argparse
import fcntl
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import setup as S  # noqa: E402

REPO = Path(__file__).resolve().parents[2]


class SlidingError(Exception):
    pass


def default_bashrc():
    rc = os.environ.get('OPENFOAM_BASHRC', '')
    if not rc:
        build = os.environ.get('MESHER_BUILD')
        build = Path(build) if build else (REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists()
                                           else REPO / 'build')
        f = build / 'openfoam_bashrc'
        rc = f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'
    return rc


def foam(case, bashrc, command, log):
    """Run an OpenFOAM tool in a case; its output goes to <case>/<log>."""
    r = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && %s > "$3" 2>&1' % command, 'bash',
                        str(bashrc), str(case), log])
    if r.returncode != 0:
        text = (Path(case) / log).read_text(errors='replace')
        m = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', text, re.S)
        raise SlidingError('%s failed (%s): %s' % (command.split()[0], Path(case) / log,
                                                   m.group(1).strip().replace('\n', ' | ')[:400] if m else text[-300:]))


def interface_patch(case, given, what):
    patches = S.read_patches(case)
    names = [p['name'] for p in patches]
    if not names:
        raise SlidingError('%s: %s has no mesh' % (what, case))
    if given:
        if given not in names:
            raise SlidingError('%s: no patch %s in %s (patches: %s)' % (what, given, case, ', '.join(names)))
        return given
    found = [n for n in names if 'interface' in n.lower()]
    if len(found) != 1:
        raise SlidingError('%s: name the interface patch (--%s-patch); %s has %s' % (
            what, what, case, 'several called interface: ' + ', '.join(found) if found else 'patches ' + ', '.join(names)))
    return found[0]


def rename_patches(case, renames):
    """Rename patches in constant/polyMesh/boundary (the entries' own names only)."""
    f = Path(case) / 'constant' / 'polyMesh' / 'boundary'
    text = f.read_text()
    for old, new in renames.items():
        text, n = re.subn(r'(^\s*)%s(\s*\n\s*\{)' % re.escape(old), r'\g<1>%s\g<2>' % new, text, count=1, flags=re.M)
        if n != 1:
            raise SlidingError('could not rename patch %s in %s' % (old, f))
    f.write_text(text)


def copy_mesh(src, dst):
    src, dst = Path(src), Path(dst)
    (dst / 'constant').mkdir(parents=True)
    shutil.copytree(src / 'constant' / 'polyMesh', dst / 'constant' / 'polyMesh')
    (dst / 'system').mkdir()
    for name in ('controlDict', 'fvSchemes', 'fvSolution'):
        if (src / 'system' / name).exists():
            shutil.copy(src / 'system' / name, dst / 'system' / name)
    if not (dst / 'system' / 'controlDict').exists():
        raise SlidingError('%s has no system/controlDict' % src)


def surface_of(case):
    """The surface file and cell size named in a case's meshDict (None, None without one)."""
    f = Path(case) / 'system' / 'meshDict'
    if not f.exists():
        return None, None
    text = S.strip_comments(f.read_text(errors='replace'))
    m = re.search(r'\bsurfaceFile\s+"?([^";\s]+)"?\s*;', text)
    h = re.search(r'\bmaxCellSize\s+([-+0-9.eE]+)\s*;', text)
    sf = Path(case) / m.group(1) if m else None
    return (sf if sf and sf.exists() else None), (float(h.group(1)) if h else None)


def describe(stator, rotor, out, renames, check):
    """What the GUI needs to open the assembled case: the geometry of both regions as one surface,
    a meshDict that names it (and says the case is assembled, which stops the mesher), and a STATUS
    line from checkMesh. Returns a note when the geometry could not be written."""
    sys.path.insert(0, str(REPO / 'tools' / 'preprocess'))
    import surface as G
    (sf, h), (rf, _) = surface_of(stator), surface_of(rotor)
    note = None
    try:
        if sf is None or rf is None:
            raise G.OpError('a surface file is missing')
        m = G.Model.load(sf)
        other = G.Model.load(rf)
        # the rotor's patches under the names they have in the merged mesh
        for q in other.patches:
            q['name'] = renames.get(q['name'], q['name'])
        tmp = out / 'constant' / '.rotor.fms'
        other.write(tmp)
        m.op_add_file(tmp)
        tmp.unlink()
        m.write(out / 'constant' / 'geometry.fms', feature_angle=30)
        surface = 'constant/geometry.fms'
    except Exception as e:                           # the case still runs without it
        surface, note = 'none', 'the geometry of the two regions could not be combined (%s): the case has no surface to show' % e
    (out / 'system' / 'meshDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object meshDict; }\n'
        '// This case was assembled from two meshed cases by tools/solver/sliding.py. It is not meshed\n'
        '// itself: to change the mesh, re-mesh the stator and rotor cases and assemble them again.\n'
        'surfaceFile "%s";\nmaxCellSize %g;\n'
        'assembledFrom\n{\n    tool    "tools/solver/sliding.py";\n    stator  "%s";\n    rotor   "%s";\n}\n'
        % (surface, h or 1.0, stator, rotor))
    cells = re.search(r'cells:\s+(\d+)', check)
    skew = re.search(r'Max skewness = ([-+0-9.eE]+)', check)
    northo = re.search(r'Mesh non-orthogonality Max:\s*([-+0-9.eE]+)', check)
    failed = re.search(r'Failed (\d+) mesh checks', check)
    (out / 'STATUS').write_text('%s cells=%s maxSkew=%s maxNonOrtho=%s assembled=slidingMesh\n' % (
        'PASS' if 'Mesh OK.' in check else 'FAIL(%s)' % (failed.group(1) if failed else '?'),
        cells.group(1) if cells else '?', skew.group(1) if skew else '?', northo.group(1) if northo else '?'))
    return note


def assemble(stator, rotor, out, stator_patch=None, rotor_patch=None, zone='rotating', bashrc=None,
             axis=None, origin=None, rpm=None):
    stator, rotor, out = Path(stator).resolve(), Path(rotor).resolve(), Path(out).resolve()
    bashrc = bashrc or default_bashrc()
    for c, what in ((stator, 'stator'), (rotor, 'rotor')):
        if not (c / 'constant' / 'polyMesh' / 'boundary').exists():
            raise SlidingError('the %s case %s has no mesh' % (what, c))
    if out.exists() and any(out.iterdir()):
        raise SlidingError('%s exists and is not empty: give a new folder' % out)
    if not re.fullmatch(r'[A-Za-z_]\w*', zone):
        raise SlidingError('the zone name must be letters, digits and _')
    sp = interface_patch(stator, stator_patch, 'stator')
    rp = interface_patch(rotor, rotor_patch, 'rotor')
    out.mkdir(parents=True, exist_ok=True)
    tmp = out / '.rotor'
    try:
        copy_mesh(stator, out)
        copy_mesh(rotor, tmp)
        # rotor patches that share a name with a stator patch would be merged into it
        used = {p['name'] for p in S.read_patches(stator)}
        renames = {}
        for p in S.read_patches(rotor):
            if p['name'] in used:
                new = 'rotor_' + p['name']
                while new in used or new in renames.values():
                    new += '_'
                renames[p['name']] = new
        if renames:
            rename_patches(tmp, renames)
            rp = renames.get(rp, rp)
        (tmp / 'system' / 'topoSetDict').write_text(
            'FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }\nactions\n(\n'
            '    { name %(z)sCells; type cellSet; action new; source boxToCell; box (-1e30 -1e30 -1e30) (1e30 1e30 1e30); }\n'
            '    { name %(z)s; type cellZoneSet; action new; source setToCellZone; set %(z)sCells; }\n);\n' % {'z': zone})
        foam(tmp, bashrc, 'topoSet', 'log.topoSet')
        foam(out, bashrc, "mergeMeshes -addCases '(\"%s\")'" % tmp, 'log.mergeMeshes')
        foam(out, bashrc, 'createNonConformalCouples %s %s' % (rp, sp), 'log.createNonConformalCouples')
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    # a mesh written to a time folder (mergeMeshes without overwrite) would not be the case's mesh
    if not (out / 'constant' / 'polyMesh' / 'cellZones').exists():
        raise SlidingError('the merged mesh has no cell zones: see %s' % (out / 'log.mergeMeshes'))
    subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && checkMesh > log.checkMesh 2>&1', 'bash', str(bashrc), str(out)])
    check = (out / 'log.checkMesh').read_text(errors='replace')
    cells = re.search(r'cells:\s+(\d+)', check)
    result = {
        'case': str(out), 'statorPatch': sp, 'rotorPatch': rp, 'zone': zone, 'renamed': renames,
        'cells': int(cells.group(1)) if cells else None, 'meshOK': 'Mesh OK.' in check,
        'zones': S.read_cell_zones(out), 'patches': [p['name'] for p in S.read_patches(out)],
    }
    if zone not in result['zones']:
        raise SlidingError('cell zone %s is missing from the merged mesh' % zone)
    note = describe(stator, rotor, out, renames, check)
    if note:
        result['note'] = note
    if rpm is not None:
        m = S.load(out)
        for path, value in (('physics.time', 'transient'), ('physics.rotation', True), ('physics.rotationMethod', 'slidingMesh'),
                            ('physics.rotationZone', zone), ('physics.rotationAxis', list(axis or [1.0, 0.0, 0.0])),
                            ('physics.rotationOrigin', list(origin or [0.0, 0.0, 0.0])), ('physics.rotationRpm', float(rpm))):
            m = S.set_value(out, m, path, value)
        S.save(out, m)
        result['setup'] = 'rotation as a sliding mesh, %g rpm' % float(rpm)
    return result


def coverage(case):
    """Coverage of the interface in a run's log: the last report, and the worst seen."""
    f = Path(case) / 'log.foamRun'
    if not f.exists():
        raise SlidingError('%s has no log.foamRun' % case)
    rows = re.findall(r'(Source|Target) min/average/max coverage = ([-+0-9.eE]+)/([-+0-9.eE]+)/([-+0-9.eE]+)', f.read_text(errors='replace'))
    if not rows:
        raise SlidingError('the log holds no coverage report (no sliding interface, or the run has not started)')
    out = {}
    for side in ('Source', 'Target'):
        v = [(float(a), float(b), float(c)) for s, a, b, c in rows if s == side]
        out[side.lower()] = {'last': v[-1], 'worstMin': min(x[0] for x in v), 'worstAverage': min(x[1] for x in v),
                             'worstMax': max(x[2] for x in v), 'reports': len(v)}
    out['fits'] = all(o['worstAverage'] > 0.999 and o['worstMin'] > 0.9 for o in (out['source'], out['target']))
    return out


COUPLES_DICT = '''FoamFile { format ascii; class dictionary; location "system"; object createNonConformalCouplesDict; }
// written by tools/solver/sliding.py periodic
fields no;
nonConformalCouples
{
    %(name)s
    {
        patches         (%(a)s %(b)s);
        transform       rotational;
        rotationAxis    (%(axis)s);
        rotationCentre  (%(origin)s);
        rotationAngle   %(angle)s;
    }
}
'''


def periodic_dict(a, b, angle, axis=(0.0, 0.0, 1.0), origin=(0.0, 0.0, 0.0), name='periodic'):
    """The createNonConformalCouplesDict that joins patch b, turned by `angle` degrees about the axis, to patch a."""
    if not re.fullmatch(r'[A-Za-z_]\w*', name):
        raise SlidingError('the couple name must be letters, digits and _')
    axis, origin = tuple(map(float, axis)), tuple(map(float, origin))
    if len(axis) != 3 or len(origin) != 3 or not all(map(math.isfinite, axis + origin)):
        raise SlidingError('the rotation axis and centre must each contain three finite numbers')
    axis_length = math.hypot(*axis)
    if not 0 < axis_length < math.inf:
        raise SlidingError('the rotation axis must have a finite nonzero length')
    if not 0 < abs(float(angle)) < 360:
        raise SlidingError('the angle must be between 0 and 360 degrees (either sign)')
    return COUPLES_DICT % {'name': name, 'a': a, 'b': b, 'axis': ' '.join('%.12g' % (x / axis_length) for x in axis),
                           'origin': ' '.join('%.12g' % x for x in origin), 'angle': '%.12g' % float(angle)}


NCC_TOLERANCE = 1e-6
NCC_REPORT_START = re.compile(r'^patchToPatch: Calculating couplings between[^\n]*$', re.M)
NCC_REPORT_PATCHES = re.compile(r'^ *source patch (\S+) with [^\n]+\n *target patch (\S+) with ', re.M)
NCC_COVERAGE_ROW = re.compile(
    r'^ *(Source|Target) min/average/max coverage = *([^/\s]+)/([^/\s]+)/([^/\s]+) *$', re.M)


def couple_coverage(text, patches=None):
    """Read min/area-weighted average/max from the last report for the named source and target."""
    if patches is not None:
        matching = [r for r in NCC_REPORT_START.split(text)[1:]
                    if (m := NCC_REPORT_PATCHES.search(r)) and m.groups() == patches]
        text = matching[-1] if matching else ''
    out = {}
    for side, *values in NCC_COVERAGE_ROW.findall(text):
        try:
            out[side.lower()] = tuple(map(float, values))
        except ValueError:
            out[side.lower()] = ()
    return out


def check_periodic_coverage(cov, a, b, angle, log, allow_partial):
    low = 0.5 if allow_partial else 1 - NCC_TOLERANCE
    high = 1 + NCC_TOLERANCE
    problems = []
    for side, patch in (('source', a), ('target', b)):
        values = cov.get(side, ())
        detail = '/'.join(format(v, '.8g') for v in values) or 'not reported'
        if len(values) != 3 or not all(math.isfinite(v) for v in values):
            problems.append(f'{side} patch {patch} has an invalid coverage report ({detail})')
            continue
        lo, average, hi = values
        if not 0 <= lo <= hi or not low <= average <= high or hi > high or (not allow_partial and lo < low):
            problems.append(f'{side} patch {patch} min/average/max coverage {detail}')
    if problems:
        requirement = ('an average of at least 0.5 and no overcoverage' if allow_partial else
                       f'full coverage within {NCC_TOLERANCE:g}')
        raise SlidingError(f'{a} and {b}: {", ".join(problems)}. Expected {requirement} '
                           f'after turning {b} by {angle:g} degrees onto {a} (see {log})')


def _staged_periodic(case, stage, a, b, angle, axis, origin, name, bashrc, allow_partial):
    patches = {p['name']: p for p in S.read_patches(case)}
    for n in (a, b):
        if n not in patches:
            raise SlidingError('no patch %s in %s (patches: %s)' % (n, case, ', '.join(patches)))
        if not patches[n]['faces']:
            raise SlidingError(f'{case}: patch {n} has no faces')
    if a == b:
        raise SlidingError('a periodic couple requires two different patches')
    if any(p['type'] == 'nonConformalCyclic' and p.get('originalPatch') in (a, b) for p in patches.values()):
        raise SlidingError('%s and %s are joined already' % (a, b))

    mesh_paths = ('constant/polyMesh', 'constant/fvMesh')
    for folder in ('constant', 'system'):
        (stage / folder).mkdir()
        for f in (case / folder).iterdir():
            dst = stage / folder / f.name
            if f.relative_to(case).as_posix() in mesh_paths:
                shutil.copytree(f, dst)
            elif folder == 'system' and f.name == 'controlDict':
                shutil.copy2(f, dst)
            elif folder != 'system' or f.name != 'createNonConformalCouplesDict':
                dst.symlink_to(f.resolve())
    (stage / 'system' / 'createNonConformalCouplesDict').write_text(periodic_dict(a, b, angle, axis, origin, name))
    # The solver setup applies the desired boundary condition to the original patches.
    S.set_patch_types(stage, {n: (patches[n]['type'], 'patch') for n in (a, b) if patches[n]['type'] != 'patch'})
    log = case / 'log.createNonConformalCouples'
    # OpenFOAM uses writePrecision for log output too. Roundoff at low precision can hide uncovered area.
    foam(stage, bashrc, 'foamDictionary system/controlDict -entry writePrecision -set 16', 'log.foamDictionary')
    foam(stage, bashrc, 'createNonConformalCouples', str(log))
    cov = couple_coverage(log.read_text(errors='replace'), (a, b))
    check_periodic_coverage(cov, a, b, float(angle), log, allow_partial)
    made = {p.get('originalPatch'): p['name'] for p in S.read_patches(stage)
            if p['type'] == 'nonConformalCyclic' and p.get('originalPatch') in (a, b)}
    if made != {a: f'{name}_on_{a}', b: f'{name}_on_{b}'}:
        raise SlidingError(f'createNonConformalCouples did not write both sides of {name} (see {log})')

    # Publish the accepted mesh only after validation. Keep the previous paths until every move succeeds.
    files = ('constant/fvMesh', 'constant/polyMesh', 'system/createNonConformalCouplesDict')
    backup = stage / 'original'
    backup.mkdir()
    installed = []
    saved = []
    try:
        for path in files:
            src, dst = stage / path, case / path
            if dst.exists() or dst.is_symlink():
                dst.rename(backup / dst.name)
                saved.append(dst)
            src.rename(dst)
            installed.append(path)
    except BaseException:
        for path in reversed(installed):
            (case / path).rename(stage / path)
        for dst in reversed(saved):
            (backup / dst.name).rename(dst)
        raise
    return {'couple': name, 'patches': list(made.values()), 'coverage': cov, 'log': str(log)}


def periodic(case, a, b, angle, axis=(0.0, 0.0, 1.0), origin=(0.0, 0.0, 0.0), name='periodic', bashrc=None,
             *, allow_partial=False):
    """Join two sides of a passage only when the OpenFOAM coverage passes."""
    case = Path(case).resolve()
    bashrc = Path(bashrc or default_bashrc()).resolve()
    if not case.is_dir():
        raise SlidingError(f'{case} is not a case directory')
    fd = os.open(case, os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        with tempfile.TemporaryDirectory(prefix='.periodic-', dir=case) as directory:
            return _staged_periodic(case, Path(directory), a, b, angle, axis, origin, name, bashrc, allow_partial)
    finally:
        os.close(fd)


def vector(text):
    v = [float(x) for x in text.replace(',', ' ').split()]
    if len(v) != 3:
        raise argparse.ArgumentTypeError('give three numbers')
    return v


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    a = sub.add_parser('assemble', help='join a rotor case and a stator case into one sliding-mesh case')
    a.add_argument('--stator', required=True)
    a.add_argument('--rotor', required=True)
    a.add_argument('--out', required=True)
    a.add_argument('--stator-patch')
    a.add_argument('--rotor-patch')
    a.add_argument('--zone', default='rotating')
    a.add_argument('--axis', type=vector)
    a.add_argument('--origin', type=vector)
    a.add_argument('--rpm', type=float)
    a.add_argument('--bashrc', help='OpenFOAM etc/bashrc (default: that of the mesher build in use)')
    c = sub.add_parser('coverage', help='how well the two sides of the interface fit, from a run\'s log')
    c.add_argument('case')
    q = sub.add_parser('periodic', help='join the two periodic sides of a passage (rotational transform)')
    q.add_argument('case')
    q.add_argument('--patches', nargs=2, required=True, metavar=('A', 'B'))
    q.add_argument('--angle', type=float, required=True, help='degrees: B turned by this about the axis lands on A')
    q.add_argument('--axis', type=vector, default=[0.0, 0.0, 1.0])
    q.add_argument('--origin', type=vector, default=[0.0, 0.0, 0.0])
    q.add_argument('--name', default='periodic')
    q.add_argument('--allow-partial', action='store_true', help='allow a designed residual wall on the original patches')
    q.add_argument('--bashrc', help='OpenFOAM etc/bashrc (default: that of the mesher build in use)')
    args = ap.parse_args()
    try:
        if args.cmd == 'periodic':
            r = periodic(args.case, args.patches[0], args.patches[1], args.angle, args.axis, args.origin, args.name, args.bashrc,
                         allow_partial=args.allow_partial)
            print('%s: couple %s (%s)' % (args.case, r['couple'], ', '.join(r['patches'])))
            for side, v in sorted(r['coverage'].items()):
                print('  %s side coverage min/average/max %.4g/%.6g/%.4g' % ((side,) + v))
            if args.allow_partial:
                print('  residual area stays on %s and %s as a wall' % tuple(args.patches))
        elif args.cmd == 'assemble':
            r = assemble(args.stator, args.rotor, args.out, args.stator_patch, args.rotor_patch, args.zone, args.bashrc,
                         args.axis, args.origin, args.rpm)
            print('%s: %s cells, checkMesh %s' % (r['case'], r['cells'], 'OK' if r['meshOK'] else 'FAILED (log.checkMesh)'))
            print('  interface: %s (rotor) coupled to %s (stator); cell zone %s' % (r['rotorPatch'], r['statorPatch'], r['zone']))
            for old, new in r['renamed'].items():
                print('  rotor patch %s is called %s' % (old, new))
            if 'setup' in r:
                print('  solver setup: ' + r['setup'])
            if 'note' in r:
                print('  note: ' + r['note'])
            print('  next: set the walls inside the rotating region to "turns with the rotating region", then run (transient).')
        else:
            r = coverage(args.case)
            for side in ('source', 'target'):
                o = r[side]
                print('%s side: last min/average/max %.4g/%.6g/%.4g; over %d reports the lowest minimum %.4g, lowest average %.6g'
                      % ((side,) + o['last'] + (o['reports'], o['worstMin'], o['worstAverage'])))
            print('the interface fits' if r['fits'] else
                  'the two sides do NOT fit everywhere: uncovered faces act as walls without friction. Mesh the stator with '
                  'the snapped mesher and the rotor snapped or with cut cells and offset layers, and check that both use the '
                  'same interface surface.')
    except (SlidingError, S.SetupError, OSError) as e:
        sys.exit('error: %s' % e)


if __name__ == '__main__':
    main()
