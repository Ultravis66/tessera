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
sys.path.insert(1, str(Path(__file__).resolve().parents[1] / 'summary'))
import setup as S  # noqa: E402
from mesh_verdict import carry_checks  # noqa: E402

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


def check_region(case, region, bashrc):
    """checkMesh of a region's mesh -> its text (also in log.checkMesh.<region>)."""
    subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && checkMesh -region "$3" > log.checkMesh.$3 2>&1', 'bash',
                    str(bashrc), str(case), region])
    return (Path(case) / ('log.checkMesh.' + region)).read_text(errors='replace')


def failures(text):
    """How bad a checkMesh result is: (checks failed, cells of negative volume)."""
    n, v = re.search(r'Failed (\d+) mesh checks', text), re.search(r'Number of negative volume cells: (\d+)', text)
    return (int(n.group(1)) if n else 0 if 'Mesh OK.' in text else 99, int(v.group(1)) if v else 0)


def smooth_columns(case, parent, region, layers, thickness, bashrc):
    """Set the columns of an extruded solid straight again when they cross. extrudeToRegionMesh sends each column along the
    normal of its wall point; where a wall has faces much smaller than the solid is thick (the slivers a cut mesh leaves along
    an edge), the normals of neighbouring points differ by a few degrees and the columns run into each other. Here the normals
    are averaged over the faces, the large ones counting most, and round after round over the neighbours until the mesh passes;
    a point on a flat end (the end of a pipe) stays in its plane. The wall itself and the cells' order are not touched.
    -> the rounds it took, or None when the mesh is as it was."""
    import numpy as np
    from layer_report import Mesh
    from physics.regions import twin
    M = Mesh(str(twin(case, region)))
    base = next((q for q in M.patches if q['name'] in [p['name'] for p in S.read_patches(case, region) if S.is_coupled(p)]), None)
    if base is None or len(M.P) % (layers + 1):
        return None
    nb = len(M.P) // (layers + 1)
    B, columns = M.P[:nb].copy(), M.P[nb:].reshape(nb, layers, 3).copy()
    step = np.arange(1, layers + 1)[None, :, None] / layers
    if np.abs(columns - (B[:, None] + (columns[:, -1:] - B[:, None]) * step)).max() > 1e-6 * thickness:
        return None                                     # (points in another order than extrudeToRegionMesh writes them)
    faces = [M.face_points(f) for f in range(base['start'], base['start'] + base['n'])]
    if max(int(f.max()) for f in faces) >= nb:
        return None
    at, size = np.concatenate(faces), np.array([len(f) for f in faces])
    of = np.repeat(np.arange(len(faces)), size)
    area = M.fArea[base['start']:base['start'] + base['n']]
    out_ = columns[:, -1] - B
    if (area * np.stack([np.bincount(of, out_[at, k], len(faces)) for k in range(3)], 1)).sum() < 0:
        area = -area
    big = np.linalg.norm(area, axis=1)
    # the flat patches of the parent mesh a point of the rim lies in: its column stays in that plane
    rim = []
    pm = Mesh(str(twin(case, parent) if parent else case))
    for q in pm.patches:
        A = pm.fArea[q['start']:q['start'] + q['n']]
        a = np.linalg.norm(A, axis=1)
        if q['n'] and np.linalg.norm(A.sum(0)) > 0.999 * a.sum():
            mine = next((x for x in M.patches if x['name'] == q['name'] and x['n']), None)
            if mine:
                pts = np.unique(np.concatenate([M.face_points(f) for f in range(mine['start'], mine['start'] + mine['n'])]))
                rim.append((pts[pts < nb], A.sum(0) / np.linalg.norm(A.sum(0))))

    def flat(n):
        for _ in range(3 if len(rim) > 1 else 1):
            for pts, m in rim:
                n[pts] -= np.outer(n[pts] @ m, m)
        return n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]

    to_points = lambda F: np.stack([np.bincount(at, F[of, k], nb) for k in range(3)], 1)                  # noqa: E731
    f = Path(case) / 'constant' / region / 'polyMesh' / 'points'
    before = f.read_bytes()
    best, best_bytes, best_rounds = failures(check_region(case, region, bashrc)), before, None
    n, done = flat(to_points(area)), 0
    for rounds in (1, 3, 8, 20, 50, 120):
        while done < rounds:
            F = np.stack([np.bincount(of, n[at, k], len(faces)) for k in range(3)], 1) / size[:, None]
            n, done = flat(to_points(F * big[:, None])), done + 1
        P = np.concatenate([B, (B[:, None] + n[:, None] * thickness * step).reshape(-1, 3)])
        f.write_text('FoamFile\n{\n    format      ascii;\n    class       vectorField;\n    location    "constant/%s/polyMesh";\n    object      points;\n}\n\n%d\n(\n%s\n)\n'
                     % (region, len(P), '\n'.join('(%.17g %.17g %.17g)' % tuple(p) for p in P)))
        now = failures(check_region(case, region, bashrc))
        if now < best:
            best, best_bytes, best_rounds = now, f.read_bytes(), rounds
        if now == (0, 0):
            break
    if f.read_bytes() != best_bytes:
        f.write_bytes(best_bytes)
        check_region(case, region, bashrc)
    return best_rounds


def add_solid(case, out, patches, thickness, layers=10, region='solid', material='steel', bashrc=None):
    case, out = Path(case).resolve(), Path(out).resolve()
    bashrc = bashrc or default_bashrc()
    patches = [patches] if isinstance(patches, str) else list(patches)
    if not patches:
        raise ChtError('choose the wall patches adjacent to the solid')
    # "steel:wall_top": the outer surface of a solid that is there already, for a further layer on it
    behind = {p.partition(':')[0] if ':' in p else None for p in patches}
    if len(behind) > 1:
        raise ChtError('a solid must be adjacent to walls of a single region: the fluid or one solid (add the solids sequentially)')
    behind = behind.pop()
    patches = [p.rpartition(':')[2] for p in patches]
    regions = S.read_regions(case)
    if behind and behind not in regions:
        raise ChtError('no region %s (%s)' % (behind, ', '.join(regions) or 'none'))
    if region in regions:
        raise ChtError('a region named %s exists already: choose another name for the new solid' % region)
    have = {p['name']: p for p in S.read_patches(case, behind)}
    if not have:
        raise ChtError('%s has no mesh' % case)
    if S.named_fluid(case):
        raise ChtError('this case was assembled from parts: add the solid as an additional part')
    for p in patches:
        if p not in have:
            raise ChtError('no patch %s (patches: %s)' % (p, ', '.join(have)))
        if have[p]['type'] != 'wall' and not (behind and have[p]['type'] == 'patch'):
            raise ChtError('%s is a %s patch: a solid must be adjacent to a wall' % (p, have[p]['type']))
    thickness, layers = float(thickness), int(layers)
    if thickness <= 0 or not 1 <= layers <= 1000:
        raise ChtError('the solid needs a thickness above zero and 1 to 1000 cells across its thickness')
    if not re.fullmatch(r'[A-Za-z_]\w*', region) or region == 'region0':
        raise ChtError('the region name must be letters, digits and _')
    if material not in S.SOLIDS:
        raise ChtError('unknown material %s (%s)' % (material, ', '.join(S.SOLIDS)))
    if out.exists() and any(out.iterdir()):
        raise ChtError('%s exists and is not empty: choose a new folder' % out)

    (out / 'constant').mkdir(parents=True, exist_ok=True)
    for r in [''] + regions:
        shutil.copytree(case / 'constant' / r / 'polyMesh', out / 'constant' / r / 'polyMesh')
    shutil.copytree(case / 'system', out / 'system')
    for name in ['STATUS', 'log.checkMesh', 'run_summary.json'] + ['log.checkMesh.' + r for r in regions]:
        if (case / name).exists():
            shutil.copy(case / name, out / name)
    md = out / 'system' / 'meshDict'
    if md.exists():
        text = md.read_text(errors='replace')
        m = re.search(r'\bsurfaceFile\s+"?([^";\s]+)"?\s*;', S.strip_comments(text))
        if m and (case / m.group(1)).is_file():
            (out / m.group(1)).parent.mkdir(parents=True, exist_ok=True)
            shutil.copy(case / m.group(1), out / m.group(1))
        if 'tools/solver/cht.py' not in text:
            md.write_text(text.rstrip() + '\n\n// A solid region was added to this case by tools/solver/cht.py: the mesh is not made here any more.\n'
                          '// To change it, re-mesh the fluid case and add the solid again.\n'
                          'assembledFrom\n{\n    tool    "tools/solver/cht.py";\n    fluid   "%s";\n}\n' % case)
    where = out / 'system' / (behind or '')
    where.mkdir(exist_ok=True)
    if behind:
        for f in ('fvSchemes', 'fvSolution'):       # (read with the mesh, whatever stands in them; the setup writes them anew)
            if not (where / f).exists() and (out / 'system' / f).exists():
                shutil.copy(out / 'system' / f, where / f)
    (where / 'extrudeToRegionMeshDict').write_text(
        'FoamFile { version 2.0; format ascii; class dictionary; object extrudeToRegionMeshDict; }\n'
        '// the solid behind the walls: one column of cells on every wall face, all of the same height\n'
        'region          %s;\npatches         (%s);\nadaptMesh       yes;\n'
        'extrudeModel\n{\n    type            linearNormal;\n    nLayers         %d;\n    expansionRatio  1;\n    thickness       %.12g;\n}\n'
        % (region, ' '.join(patches), layers, thickness))
    try:
        foam(out, bashrc, 'extrudeToRegionMesh' + (' -region ' + behind if behind else ''), 'log.extrudeToRegionMesh')
    except ChtError:
        shutil.rmtree(out, ignore_errors=True)
        raise
    if region not in S.read_regions(out):
        raise ChtError('the solid region was not created: see %s' % (out / 'log.extrudeToRegionMesh'))
    # the fluid mesh is the same one, with the wall renamed: its checks still hold
    carry_checks(case, out)
    check = check_region(out, region, bashrc)
    if 'Mesh OK.' not in check:
        smooth_columns(out, behind, region, layers, thickness, bashrc)
        check = (out / ('log.checkMesh.' + region)).read_text(errors='replace')
    coupled = [p['name'] for p in S.read_patches(out, behind) if p.get('neighbourRegion') == region]
    faces = sum(p['faces'] for p in S.read_patches(out, behind) if p.get('neighbourRegion') == region)
    solid_faces = sum(p['faces'] for p in S.read_patches(out, region) if S.is_coupled(p))

    # the solver setup: what was set for the walls carries over to their new names; heat needs the energy equation
    old = S.load(case) if S.is_saved(case) else None
    m = S.load(out)
    if old:
        for key in ('physics', 'initial', 'numerics', 'run', 'monitors'):
            m[key] = S.merge(m[key], old.get(key, {}))
        for key in ('solids', 'px'):
            if old.get(key):
                m[key] = S.merge(m.get(key) or {}, old[key])
        for name, b in old.get('boundaries', {}).items():
            new = name if name in m['boundaries'] else next((c for c in coupled if c.endswith('_' + name)), None)
            if new and not (new != name and b.get('role') != 'wall'):
                m['boundaries'][new] = S.merge(m['boundaries'].get(new, {}), b)
    for c in coupled if not behind else ():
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
