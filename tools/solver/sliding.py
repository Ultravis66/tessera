#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Sliding mesh: join a rotating region and the region around it into one case.

    tools/solver/sliding.py assemble --stator CASE --rotor CASE --out CASE
                            [--stator-patch NAME] [--rotor-patch NAME] [--zone rotating]
                            [--axis "x y z"] [--origin "x y z"] [--rpm N]
    tools/solver/sliding.py coverage CASE
    tools/solver/sliding.py periodic CASE --patches A B --angle DEG [--axis "x y z"] [--origin "x y z"]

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
couple). The sides need not match face for face. What one side does not cover of the other stays on the
original patches: in a rotating frame the solver setup makes it a wall that turns with the frame."""
import argparse
import os
import re
import shutil
import subprocess
import sys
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
    if S.mag(axis) == 0:
        raise SlidingError('the rotation axis has zero length')
    if not 0 < abs(float(angle)) < 360:
        raise SlidingError('the angle must be between 0 and 360 degrees (either sign)')
    return COUPLES_DICT % {'name': name, 'a': a, 'b': b, 'axis': ' '.join('%.12g' % x for x in S.unit(axis)),
                           'origin': ' '.join('%.12g' % float(x) for x in origin), 'angle': '%.12g' % float(angle)}


def couple_coverage(text):
    """{'source': (min, average, max), 'target': (...)} from the log of createNonConformalCouples (the last report)."""
    out = {}
    for side, a, b, c in re.findall(r'(Source|Target) min/average/max coverage = ([-+0-9.eE]+)/([-+0-9.eE]+)/([-+0-9.eE]+)', text):
        out[side.lower()] = (float(a), float(b), float(c))
    return out


def periodic(case, a, b, angle, axis=(0.0, 0.0, 1.0), origin=(0.0, 0.0, 0.0), name='periodic', bashrc=None):
    """Join the periodic sides a and b of the case's mesh (in place). -> {'couple', 'patches', 'coverage', 'log'}."""
    case = Path(case)
    bashrc = bashrc or default_bashrc()
    patches = {p['name']: p for p in S.read_patches(case)}
    for n in (a, b):
        if n not in patches:
            raise SlidingError('no patch %s in %s (patches: %s)' % (n, case, ', '.join(patches)))
    if any(p['type'] == 'nonConformalCyclic' and p.get('originalPatch') in (a, b) for p in patches.values()):
        raise SlidingError('%s and %s are joined already' % (a, b))
    # the couple is made on plain patches (a wall type is put back by the solver setup where it is wanted)
    S.set_patch_types(case, {n: (patches[n]['type'], 'patch') for n in (a, b) if patches[n]['type'] != 'patch'})
    (case / 'system' / 'createNonConformalCouplesDict').write_text(periodic_dict(a, b, angle, axis, origin, name))
    foam(case, bashrc, 'createNonConformalCouples', 'log.createNonConformalCouples')
    text = (case / 'log.createNonConformalCouples').read_text(errors='replace')
    cov = couple_coverage(text)
    made = [p for p in S.read_patches(case) if p['type'] == 'nonConformalCyclic']
    if not made:
        raise SlidingError('createNonConformalCouples made no couple in constant/polyMesh (see %s)' % (case / 'log.createNonConformalCouples'))
    if not cov or min(v[1] for v in cov.values()) < 0.5:
        raise SlidingError('the two sides hardly overlap (average coverage %s): is the angle\'s sign right? %s turned by %s '
                           'degrees about the axis must land on %s' % (
                               '/'.join('%.3g' % v[1] for v in cov.values()) or 'not reported', b, angle, a))
    return {'couple': name, 'patches': [p['name'] for p in made], 'coverage': cov,
            'log': str(case / 'log.createNonConformalCouples')}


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
    q.add_argument('--bashrc', help='OpenFOAM etc/bashrc (default: that of the mesher build in use)')
    args = ap.parse_args()
    try:
        if args.cmd == 'periodic':
            r = periodic(args.case, args.patches[0], args.patches[1], args.angle, args.axis, args.origin, args.name, args.bashrc)
            print('%s: couple %s (%s)' % (args.case, r['couple'], ', '.join(r['patches'])))
            for side, v in sorted(r['coverage'].items()):
                print('  %s side coverage min/average/max %.4g/%.6g/%.4g' % ((side,) + v))
            print('  what is not covered stays on %s and %s (a wall turning with the frame in a rotating-frame setup)' % tuple(args.patches))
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
    except (SlidingError, S.SetupError) as e:
        sys.exit('error: %s' % e)


if __name__ == '__main__':
    main()
