#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Conjugate heat transfer: give a meshed fluid case a solid wall to conduct heat in.

    tools/solver/cht.py add-solid --case CASE --out CASE --patches "wall1 wall2" --thickness 0.01
                        [--layers 10] [--material steel] [--region solid]

The solid is made from the fluid's own wall faces: each face of the chosen wall patches is
extruded outwards by the thickness, in `layers` cells of equal height (OpenFOAM's
extrudeToRegionMesh). The two meshes therefore meet face to face, one solid face on every
fluid wall face: a conformal interface, with nothing to interpolate. The fluid keeps whatever
boundary layers the mesher gave that wall; the solid gets none, because heat conduction has no
boundary layer to resolve: its cells are as wide as the fluid's wall faces and equally thick.

What this covers: solids that are a wall of given thickness over a part of the fluid's
boundary (a plate, a pipe or duct wall, a shell, a slab under a channel). A solid body of
another shape (a block standing in the flow with its own sides) is not made this way.

The result is a new case: the fluid stays the case's own mesh, the solid is a region beside it
(constant/<region>), and the wall patches become <fluid>_to_<region>_<patch>, coupled to the
solid. The solver setup of the new case then has a section for the solid (material, starting
temperature, the heat condition of its outer surfaces) and runs both together."""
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


class ChtError(Exception):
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
    r = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && %s > "$3" 2>&1' % command, 'bash',
                        str(bashrc), str(case), log])
    if r.returncode != 0:
        text = (Path(case) / log).read_text(errors='replace')
        m = re.search(r'FOAM FATAL[^\n]*\n(.*?)\n\s*\n', text, re.S)
        raise ChtError('%s failed (%s): %s' % (command.split()[0], Path(case) / log,
                                               m.group(1).strip().replace('\n', ' | ')[:400] if m else text[-300:]))


def add_solid(case, out, patches, thickness, layers=10, region='solid', material='steel', bashrc=None):
    case, out = Path(case).resolve(), Path(out).resolve()
    bashrc = bashrc or default_bashrc()
    have = {p['name']: p for p in S.read_patches(case)}
    if not have:
        raise ChtError('%s has no mesh' % case)
    if S.read_regions(case):
        raise ChtError('%s already has a solid region; start from the fluid case' % case)
    patches = [patches] if isinstance(patches, str) else list(patches)
    if not patches:
        raise ChtError('choose the wall patches the solid lies behind')
    for p in patches:
        if p not in have:
            raise ChtError('no patch %s (patches: %s)' % (p, ', '.join(have)))
        if have[p]['type'] != 'wall':
            raise ChtError('%s is a %s patch: a solid lies behind a wall' % (p, have[p]['type']))
    thickness, layers = float(thickness), int(layers)
    if thickness <= 0 or not 1 <= layers <= 1000:
        raise ChtError('the solid needs a thickness above zero and 1 to 1000 cells across it')
    if not re.fullmatch(r'[A-Za-z_]\w*', region) or region == 'region0':
        raise ChtError('the region name must be letters, digits and _')
    if material not in S.SOLIDS:
        raise ChtError('unknown material %s (%s)' % (material, ', '.join(S.SOLIDS)))
    if out.exists() and any(out.iterdir()):
        raise ChtError('%s exists and is not empty: give a new folder' % out)

    (out / 'constant').mkdir(parents=True, exist_ok=True)
    shutil.copytree(case / 'constant' / 'polyMesh', out / 'constant' / 'polyMesh')
    shutil.copytree(case / 'system', out / 'system')
    for name in ('STATUS', 'log.checkMesh', 'run_summary.json'):
        if (case / name).exists():
            shutil.copy(case / name, out / name)
    md = out / 'system' / 'meshDict'
    if md.exists():
        text = md.read_text(errors='replace')
        m = re.search(r'\bsurfaceFile\s+"?([^";\s]+)"?\s*;', S.strip_comments(text))
        if m and (case / m.group(1)).is_file():
            (out / m.group(1)).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(case / m.group(1), out / m.group(1))
        md.write_text(text.rstrip() + '\n\n// A solid region was added to this case by tools/solver/cht.py: the mesh is not made here any more.\n'
                      '// To change it, re-mesh the fluid case and add the solid again.\n'
                      'assembledFrom\n{\n    tool    "tools/solver/cht.py";\n    fluid   "%s";\n}\n' % case)
    (out / 'system' / 'extrudeToRegionMeshDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object extrudeToRegionMeshDict; }\n'
        '// the solid behind the walls: one column of cells on every wall face, all of the same height\n'
        'region          %s;\npatches         (%s);\nadaptMesh       yes;\n'
        'extrudeModel\n{\n    type            linearNormal;\n    nLayers         %d;\n    expansionRatio  1;\n    thickness       %.12g;\n}\n'
        % (region, ' '.join(patches), layers, thickness))
    try:
        foam(out, bashrc, 'extrudeToRegionMesh', 'log.extrudeToRegionMesh')
    except ChtError:
        shutil.rmtree(out, ignore_errors=True)
        raise
    if region not in S.read_regions(out):
        raise ChtError('the solid region was not made: see %s' % (out / 'log.extrudeToRegionMesh'))
    subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && checkMesh -region "$3" > log.checkMesh.$3 2>&1', 'bash',
                    str(bashrc), str(out), region])
    check = (out / ('log.checkMesh.' + region)).read_text(errors='replace')
    coupled = [p['name'] for p in S.read_patches(out) if p.get('neighbourRegion') == region]
    faces = sum(p['faces'] for p in S.read_patches(out) if p.get('neighbourRegion') == region)
    solid_faces = sum(p['faces'] for p in S.read_patches(out, region) if S.is_coupled(p))

    # the solver setup: what was set for the walls carries over to their new names; heat needs the energy equation
    old = S.load(case) if S.is_saved(case) else None
    m = S.load(out)
    if old:
        for key in ('physics', 'initial', 'numerics', 'run', 'monitors'):
            m[key] = S.merge(m[key], old.get(key, {}))
        for name, b in old.get('boundaries', {}).items():
            new = name if name in m['boundaries'] else next((c for c in coupled if c.endswith('_' + name)), None)
            if new and not (new != name and b.get('role') != 'wall'):
                m['boundaries'][new] = S.merge(m['boundaries'].get(new, {}), b)
    for c in coupled:
        m['boundaries'].setdefault(c, {})['role'] = 'wall'
    if m['physics']['flow'] == 'incompressible':
        m = S.set_value(out, m, 'physics.flow', 'compressible')
        if m['physics'].get('fluid') == 'water' or float(m['physics'].get('rho', 1)) > 100:
            m = S.set_value(out, m, 'physics.densityLaw', 'constant')       # a liquid: its pressure stays a gauge level
    m = S.set_value(out, m, 'solids.%s.material' % region, material)
    S.save(out, m)
    return {'case': str(out), 'region': region, 'cells': S.region_cells(out, region), 'layers': layers, 'thickness': thickness,
            'meshOK': 'Mesh OK.' in check, 'coupled': coupled, 'fluidFaces': faces, 'solidFaces': solid_faces,
            'conformal': faces == solid_faces and faces > 0, 'solidPatches': [p['name'] for p in S.read_patches(out, region)],
            'flow': m['physics']['flow'], 'densityLaw': m['physics'].get('densityLaw', 'perfectGas')}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    a = sub.add_parser('add-solid', help='a new case with a solid wall behind the chosen wall patches')
    a.add_argument('--case', required=True)
    a.add_argument('--out', required=True)
    a.add_argument('--patches', required=True, help='wall patches, separated by spaces')
    a.add_argument('--thickness', required=True, type=float, help='thickness of the solid, m')
    a.add_argument('--layers', type=int, default=10, help='cells across the solid (all of the same height)')
    a.add_argument('--material', default='steel', choices=list(S.SOLIDS))
    a.add_argument('--region', default='solid')
    a.add_argument('--bashrc')
    args = ap.parse_args()
    try:
        r = add_solid(args.case, args.out, args.patches.split(), args.thickness, args.layers, args.region, args.material, args.bashrc)
    except (ChtError, S.SetupError) as e:
        sys.exit('error: %s' % e)
    print('%s: solid region "%s", %d cells (%d across %g m), checkMesh %s' % (
        r['case'], r['region'], r['cells'], r['layers'], r['thickness'], 'OK' if r['meshOK'] else 'FAILED (log.checkMesh.%s)' % r['region']))
    print('  interface: %d fluid wall faces, %d solid faces: %s' % (
        r['fluidFaces'], r['solidFaces'], 'face to face (conformal)' if r['conformal'] else 'NOT matching'))
    print('  fluid walls now coupled to the solid: ' + ', '.join(r['coupled']))
    print('  outer surfaces of the solid: ' + ', '.join(p for p in r['solidPatches'] if not p.startswith(r['region'] + '_to_')))
    print('  flow type: %s%s' % (r['flow'], ', constant density' if r['densityLaw'] == 'constant' else ''))


if __name__ == '__main__':
    main()
