#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Several regions from one mesh: some of its cells become a region of their own (a solid in the flow, a second fluid, a layer
of another material), face to face with the rest.

    tools/solver/regions_mesh.py split --case CASE --out CASE --region "heater zone=heaterCells" --region "core cylinder 0 0 0  0 0 1  0.01"

A region is a cell zone the mesh has, or the cells whose centres lie in a shape:

    NAME zone=ZONE                         NAME box  x y z  x y z          (two corners)
    NAME sphere  x y z  radius             NAME cylinder  x y z  x y z  radius     (the two ends of the axis)

What no region takes stays the case's own mesh. The border runs along the faces of the cells that are there: where the mesh
does not follow the shape it is a staircase. For a border that follows the surface, mesh the parts one by one and join them
(tools/parts/parts.py), or add a layer behind a wall (tools/solver/cht.py).

The result is a new case; kinds and materials of the regions are set in its Solver tab."""
import argparse
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
for p in (HERE, HERE.parent / 'summary'):
    if str(p) not in sys.path:
        sys.path.insert(0, str(p))
import setup as S  # noqa: E402
import cht  # noqa: E402

MAIN = 'mainRegion'                         # the rest of the mesh while the mesh is taken apart
SHAPES = {'box': 6, 'sphere': 4, 'cylinder': 7}
ZONES = 'FoamFile { format ascii; class regIOobject; location "constant/polyMesh"; object cellZones; }\n'


class RegionsError(Exception):
    pass


def read_spec(text):
    """'core cylinder 0 0 0 0 0 1 0.01' -> {'name', 'shape', 'numbers'}; 'heater zone=x' -> {'name', 'zone'}"""
    w = str(text).replace(',', ' ').split()
    if len(w) == 2 and w[1].startswith('zone='):
        return {'name': w[0], 'zone': w[1][5:]}
    if len(w) < 3 or w[1] not in SHAPES:
        raise RegionsError('"%s": specify NAME zone=ZONE, or NAME box|sphere|cylinder and its dimensions' % text)
    return {'name': w[0], 'shape': w[1], 'numbers': w[2:]}


def zone_cells(case, zone):
    """The cells of a cell zone, by their numbers."""
    import numpy as np
    raw = (Path(case) / 'constant' / 'polyMesh' / 'cellZones').read_bytes()
    m = re.search(rb'\b' + re.escape(zone.encode()) + rb'\s*\{(?:\s*type\s+cellZone\s*;)?\s*cellLabels\s+List<label>\s*(\d+)\s*\(', raw)
    if not m:
        raise RegionsError('no cell zone %s in the mesh' % zone)
    n, at = int(m.group(1)), m.end()
    if re.search(rb'format\s+binary', raw[:raw.index(b'}')]):
        wide = 8 if re.search(rb'label=64', raw[:raw.index(b'}')]) else 4
        return np.frombuffer(raw, '<i%d' % wide, n, at).astype(int)
    return np.array(raw[at:raw.index(b')', at)].split(), int)


def shape_cells(centres, shape, numbers):
    import numpy as np
    try:
        x = [float(q) for q in numbers]
    except (TypeError, ValueError):
        raise RegionsError('%s: the dimensions of the shape are not numeric' % shape)
    if len(x) != SHAPES.get(shape, 0):
        raise RegionsError('a %s needs %d numbers' % (shape, SHAPES.get(shape, 0)))
    if shape == 'box':
        a, b = np.minimum(x[:3], x[3:]), np.maximum(x[:3], x[3:])
        return np.nonzero(((centres >= a) & (centres <= b)).all(1))[0]
    if shape == 'sphere':
        return np.nonzero(np.linalg.norm(centres - x[:3], axis=1) <= x[3])[0]
    a, axis = np.array(x[:3]), np.array(x[3:6]) - np.array(x[:3])
    length = np.linalg.norm(axis)
    if length == 0:
        raise RegionsError('the two ends of the cylinder are the same point')
    d = centres - a
    along = d @ axis / length
    return np.nonzero((along >= 0) & (along <= length) & (np.linalg.norm(d - np.outer(along, axis / length), axis=1) <= x[6]))[0]


def split(case, out, regions, bashrc=None):
    import numpy as np
    from layer_report import Mesh
    case, out = Path(case).resolve(), Path(out).resolve()
    bashrc = bashrc or cht.default_bashrc()
    if not S.read_patches(case):
        raise RegionsError('%s has no mesh' % case)
    if S.read_regions(case):
        raise RegionsError('%s has several regions already: start from the case with a single region' % case)
    if any(q['type'].startswith('nonConformal') for q in S.read_patches(case)):
        raise RegionsError('this mesh was assembled from non-conformal parts: define the region as a separate part there')
    if not regions:
        raise RegionsError('name at least one region')
    if out.exists() and any(out.iterdir()):
        raise RegionsError('%s exists and is not empty: choose a new folder' % out)
    mesh = Mesh(str(case))
    place, names, taken = np.zeros(mesh.nCells, int), [MAIN], []
    for i, r in enumerate(regions, 1):
        name = str(r.get('name') or '').strip()
        if not re.fullmatch(r'[A-Za-z_]\w*', name) or name in names or name in ('region0', 'fluid', MAIN):
            raise RegionsError('"%s": a region needs a unique name of letters, digits and _ (not region0 or fluid)' % name)
        cells = zone_cells(case, r['zone']) if r.get('zone') else shape_cells(mesh.cCentre, r.get('shape'), r.get('numbers') or [])
        cells = cells[place[cells] == 0]
        if not len(cells):
            raise RegionsError('%s contains no cells (or only cells of the preceding regions)' % name)
        place[cells] = i
        names.append(name)
        taken.append(len(cells))
    if not (place == 0).any():
        raise RegionsError('the regions contain every cell: omit one of them, it remains as the main mesh of the case')
    # is the border smooth, or a staircase? the share of its area whose faces turn away from their neighbours is not worth
    # the search: the person is told where the border comes from (a shape) and looks at it
    (out / 'constant').mkdir(parents=True, exist_ok=True)
    shutil.copytree(case / 'constant' / 'polyMesh', out / 'constant' / 'polyMesh')
    shutil.copytree(case / 'system', out / 'system')
    for f in ('geometry.fms', 'geometry.stl'):
        if (case / 'constant' / f).is_file():
            shutil.copy(case / 'constant' / f, out / 'constant' / f)
    for f in ('cellZones', 'cellZones.gz', 'faceZones', 'pointZones'):
        (out / 'constant' / 'polyMesh' / f).unlink(missing_ok=True)
    shutil.rmtree(out / 'constant' / 'polyMesh' / 'sets', ignore_errors=True)
    (out / 'constant' / 'polyMesh' / 'cellZones').write_text(ZONES + '\n%d\n(\n%s)\n' % (len(names), ''.join(
        '%s\n{\n    type cellZone;\n    cellLabels List<label> %d\n(\n%s\n)\n;\n}\n' % (n, (place == i).sum(), '\n'.join(map(str, np.nonzero(place == i)[0])))
        for i, n in enumerate(names))))
    try:
        new = '14' in str(bashrc) or int(S.openfoam_version()) >= 14
        cht.foam(out, bashrc, 'splitMeshRegions %s -noFields' % ('-cellZones all' if new else '-cellZonesOnly'), 'log.splitMeshRegions')
    except cht.ChtError as e:
        shutil.rmtree(out, ignore_errors=True)
        raise RegionsError(str(e))
    here = out / 'constant' / 'polyMesh'
    main = out / 'constant' / MAIN / 'polyMesh'
    if not (main / 'boundary').exists():
        raise RegionsError('the mesh was not split into regions: see %s' % (out / 'log.splitMeshRegions'))
    shutil.rmtree(here)
    shutil.move(str(main), str(here))
    shutil.rmtree(out / 'constant' / MAIN, ignore_errors=True)
    shutil.rmtree(out / 'system' / MAIN, ignore_errors=True)
    for junk in [out / 'constant' / 'cellToRegion', out / '0' / 'cellToRegion'] + list(out.glob('constant/polyMesh/cellToRegion')):
        junk.unlink(missing_ok=True)
    for r in [None] + names[1:]:
        # (the rest is the case's own mesh again, which OpenFOAM calls region0; the walls keep the name given to them)
        b = out / 'constant' / (r or '') / 'polyMesh' / 'boundary'
        text = b.read_text(errors='replace')
        text = re.sub(r'(\bneighbourRegion\s+)%s(\s*;)' % MAIN, r'\1region0\2', text)
        b.write_text(re.sub(r'\b(\w+_to_%s|%s_to_\w+)\b' % (MAIN, MAIN), lambda m: m.group(1).replace(MAIN, 'main'), text))
        for f in ('fvSchemes', 'fvSolution'):
            (out / 'system' / (r or '')).mkdir(exist_ok=True)
            if not (out / 'system' / (r or '') / f).exists() and (out / 'system' / f).exists():
                shutil.copy(out / 'system' / f, out / 'system' / (r or '') / f)
    checks = {}
    for r in [None] + names[1:]:
        log = 'log.checkMesh' + ('.' + r if r else '')
        subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && checkMesh %s > %s 2>&1' % ('-region ' + shlex.quote(r) if r else '', shlex.quote(log)), 'bash', str(bashrc), str(out)])
        text = (out / log).read_text(errors='replace')
        c = re.search(r'\n\s*cells:\s+(\d+)', text)
        checks[r or 'main'] = {'cells': int(c.group(1)) if c else None, 'meshOK': 'Mesh OK.' in text}
    text = (out / 'log.checkMesh').read_text(errors='replace')
    g = lambda p: (re.findall(p, text) or ['?'])[0]          # noqa: E731
    (out / 'STATUS').write_text('%s cells=%s maxSkew=%s maxNonOrtho=%s regions=%s\n' % (
        'PASS' if all(c['meshOK'] for c in checks.values()) else 'FAIL', checks['main']['cells'], g(r'Max skewness = ([-+0-9.eE]+)'),
        g(r'Mesh non-orthogonality Max:\s*([-+0-9.eE]+)'), ','.join(names[1:])))
    md = out / 'system' / 'meshDict'
    if md.exists():
        md.write_text(md.read_text(errors='replace').rstrip() + '\n\n// The mesh of this case was taken apart into regions by tools/solver/regions_mesh.py: it is not made here any more.\n'
                      'assembledFrom\n{\n    tool    "tools/solver/regions_mesh.py";\n    fluid   "%s";\n}\n' % case)
    # the setup: what was set for the patches that are left; heat needs the energy equation
    old = S.load(case) if S.is_saved(case) else None
    (out / 'system' / 'solverSetup.json').unlink(missing_ok=True)
    m = S.load(out)
    if old:
        for key in ('physics', 'initial', 'numerics', 'run', 'px'):
            m[key] = S.merge(m.get(key) or {}, old.get(key) or {})
        for name, b in old.get('boundaries', {}).items():
            if name in m['boundaries']:
                m['boundaries'][name] = S.merge(m['boundaries'][name], b)
    for q in S.read_patches(out):
        if S.is_coupled(q):
            m['boundaries'].setdefault(q['name'], {})['role'] = 'wall'
    if m['physics']['flow'] == 'incompressible':
        m = S.set_value(out, m, 'physics.flow', 'compressible')
        if float(m['physics'].get('rho', 1)) > 100:
            m = S.set_value(out, m, 'physics.densityLaw', 'constant')
    S.save(out, m)
    return {'case': str(out), 'regions': names[1:], 'cells': checks, 'meshOK': all(c['meshOK'] for c in checks.values()),
            'fromShapes': [n for n, r in zip(names[1:], regions) if not r.get('zone')]}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    a = sub.add_parser('split')
    a.add_argument('--case', required=True)
    a.add_argument('--out', required=True)
    a.add_argument('--region', action='append', required=True)
    a.add_argument('--bashrc')
    args = ap.parse_args()
    try:
        r = split(args.case, args.out, [read_spec(x) for x in args.region], args.bashrc)
    except (RegionsError, S.SetupError) as e:
        sys.exit('error: %s' % e)
    print('%s: %s' % (r['case'], ', '.join('%s %s cells%s' % (k, v['cells'], '' if v['meshOK'] else ' (checkMesh FAILED)') for k, v in r['cells'].items())))


if __name__ == '__main__':
    main()
