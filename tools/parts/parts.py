#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Meshing a geometry part by part, and joining the parts.

A project is a folder with one geometry (a surface file with named patches), a meshDict with the
settings the parts share, and parts.json, which says which patches bound which part:

    {
      "surface": "constant/geometry.fms",
      "parts": {
        "outer": {"kind": "fluid", "patches": ["inlet", "outlet", "sides", "ring", "blockWall"]},
        "rotor": {"kind": "fluid", "patches": ["ring", "paddle"], "mesh": {"maxCellSize": 0.01}},
        "block": {"kind": "solid", "patches": ["blockWall"], "material": "steel"}
      }
    }

The patches of a part must close its volume (the mesher fills the inside of the outermost closed
surface and leaves out the closed bodies in it). A patch named by two parts is an interface
between them; nothing else has to be said: between two fluid parts it becomes a non-conformal
couple (the parts may be meshed with different cell sizes and one of them may turn: a sliding
mesh), between a fluid and a solid part a wall that conducts heat, the solid being a region of
its own, and between two solid parts a joint that conducts heat (a contact resistance or a thin
layer in it is set in the Solver tab). The meshes on the two sides need not match.

The parts can be found from the surface (find): one for every closed volume it makes. A CAD file
with several bodies that touch is read so that this works (tools/preprocess/cad.py).

Each part is an ordinary case under <project>/parts/<name>: it can be opened, set up and meshed
like any case, by itself, in the GUI or with the tools. That is the point: one part can be
re-meshed without touching the others.

    parts.py define   <project> --surface FILE --part NAME:fluid|solid:patch,patch[,...] [--part ...]
    parts.py status   <project>
    parts.py prepare  <project> [part ...]          write the part cases (surface, meshDict)
    parts.py mesh     <project> <part> [--build DIR] [--threads N]
    parts.py mesh-all <project> [--build DIR] [--threads N]     every part that is not up to date, one after the other
    parts.py assemble <project> [--out DIR]
    parts.py find     <project> --surface FILE

As a module: find, define, status, prepare, mesh, mesh_all, assemble.

The assembled case holds the fluid parts as one mesh with a cell zone per part, the solid parts
as regions, the interfaces as couples (OpenFOAM's mergeMeshes and createNonConformalCouples), and
the geometry of all parts as one surface for the GUI. It is set up and run in the Solver tab like
any case: a part that turns is the rotating zone of a sliding mesh.
"""
import argparse
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
for sub in ('tools/solver', 'tools/preprocess', 'tools/schema', 'tools/summary'):
    if str(REPO / sub) not in sys.path:
        sys.path.insert(0, str(REPO / sub))
import setup as S  # noqa: E402
import sliding  # noqa: E402
import foamdict  # noqa: E402
import mesh_verdict as verdict  # noqa: E402

PARTS_FILE = 'parts.json'
MESHING_FILE = 'meshing.json'      # in <project>/parts while the parts are meshed one after the other
KINDS = ('fluid', 'solid')
# entries of a meshDict that are keyed by patch name: (path of the dictionary that holds them)
PATCH_KEYED = (('localRefinement',), ('boundaryLayers', 'patchBoundaryLayers'), ('renameBoundary', 'newPatchNames'),
               ('surfaceMeshRefinement',))
HEAD = 'FoamFile { version 2.0; format ascii; class dictionary; object %s; }\n'


class PartsError(Exception):
    pass


# ------------------------------------------------------------------ the project --
def load(project):
    f = Path(project) / PARTS_FILE
    if not f.exists():
        raise PartsError('%s has no %s: define the parts first' % (project, PARTS_FILE))
    try:
        d = json.loads(f.read_text())
    except ValueError as e:
        raise PartsError('%s: %s' % (f, e))
    return check(Path(project), d)


def save(project, d):
    f = Path(project) / PARTS_FILE
    tmp = f.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(d, indent=1) + '\n')
    tmp.replace(f)


def surface_patches(project, d):
    import surface as G
    f = Path(project) / d['surface']
    if not f.exists():
        raise PartsError('the surface %s is not there' % f)
    return [p['name'] for p in G.Model.load(f).patches]


def check(project, d):
    """The parts as given, checked: known kinds, patches that exist, no patch in more than two parts."""
    if not isinstance(d.get('parts'), dict) or not d['parts']:
        raise PartsError('no parts are defined')
    names = surface_patches(project, d)
    used = {}
    for name, part in d['parts'].items():
        if not re.fullmatch(r'[A-Za-z_]\w*', name):
            raise PartsError('part name "%s": letters, digits and _ only (it becomes a cell zone or a region)' % name)
        part.setdefault('kind', 'fluid')
        if part['kind'] not in KINDS:
            raise PartsError('part %s: kind must be fluid or solid' % name)
        if part['kind'] == 'solid' and name == 'fluid':
            raise PartsError('a solid part cannot be named "fluid": that is the name the joined fluid parts run under')
        if not part.get('patches'):
            raise PartsError('part %s has no patches' % name)
        for p in part['patches']:
            if p not in names:
                raise PartsError('part %s names the patch %s, which is not in the surface (it has: %s)' % (name, p, ', '.join(names)))
            used.setdefault(p, []).append(name)
    for p, who in used.items():
        if len(who) > 2:
            raise PartsError('the patch %s is named by %s: an interface lies between two parts' % (p, ', '.join(who)))
    if not any(part['kind'] == 'fluid' for part in d['parts'].values()):
        raise PartsError('at least one part must be fluid')
    return d


def interfaces(d):
    """[{'patch', 'parts': (a, b), 'type': 'couple' | 'heat' | 'solids'}] for every patch two parts name."""
    used = {}
    for name, part in d['parts'].items():
        for p in part['patches']:
            used.setdefault(p, []).append(name)
    out = []
    for p, who in used.items():
        if len(who) != 2:
            continue
        kinds = sorted(d['parts'][w]['kind'] for w in who)
        out.append({'patch': p, 'parts': tuple(who), 'type': {('fluid', 'fluid'): 'couple', ('fluid', 'solid'): 'heat'}.get(tuple(kinds), 'solids')})
    return out


def find(project, surface):
    """{'parts': {name: {'kind', 'patches'}}, 'patches', 'notes', 'split'}: a part for every closed volume of the surface.
    split: some patches had to be taken apart; define() writes that surface when parts name such a patch."""
    import surface as G
    import volumes
    f = Path(surface) if os.path.isabs(str(surface)) else Path(project) / surface
    if not f.is_file():
        raise PartsError('the surface %s is not there' % f)
    before = G.Model.load(f)
    m, parts, notes = volumes.parts(before)
    names = [p['name'] for p in m.patches]
    return {'parts': parts, 'patches': names, 'notes': notes, 'split': names != [p['name'] for p in before.patches], 'model': m}


def define(project, surface, parts):
    """Write parts.json. parts: {name: {'kind', 'patches', optional 'mesh': {meshDict entries}, 'material'}}."""
    project = Path(project)
    wanted = {q for p in parts.values() for q in p.get('patches') or []}
    if wanted - set(surface_patches(project, {'surface': str(surface)})):
        # the parts were found from the surface and a patch taken apart for it: that surface is written beside the given one
        got = find(project, surface)
        if got['split'] and wanted <= set(got['patches']):
            f = Path(surface) if os.path.isabs(str(surface)) else project / surface
            surface = f.with_name(f.stem + '_parts.fms')
            got['model'].write(surface, feature_angle=30)
    d = {'surface': str(surface), 'parts': parts}
    if os.path.isabs(d['surface']):
        try:
            d['surface'] = str(Path(d['surface']).resolve().relative_to(project.resolve()))
        except ValueError:
            raise PartsError('the surface must lie inside the project folder')
    check(project, d)
    save(project, d)
    return d


def part_case(project, name):
    return Path(project) / 'parts' / name


# ------------------------------------------------------------------ one part --
def _without(d, path, keep):
    node = d
    for key in path[:-1]:
        node = node.get(key) if isinstance(node, dict) else None
        if not isinstance(node, dict):
            return
    table = node.get(path[-1])
    if isinstance(table, dict):
        for key in [k for k in table if k not in keep and not any(ch in k for ch in '.*|()[]"')]:
            del table[key]
        if not table:
            del node[path[-1]]


def _merge(a, b):
    for k, v in b.items():
        if isinstance(v, dict) and isinstance(a.get(k), dict):
            _merge(a[k], v)
        else:
            a[k] = v


def prepare(project, name, force=False):
    """Write the case of one part: its surface (the part's patches out of the project's surface) and,
    the first time or with force, its meshDict (the project's, without the entries of other parts'
    patches, with the part's own entries). A meshDict that is there stays: it may have been edited."""
    import surface as G
    project = Path(project)
    d = load(project)
    if name not in d['parts']:
        raise PartsError('no part named %s (parts: %s)' % (name, ', '.join(d['parts'])))
    part = d['parts'][name]
    case = part_case(project, name)
    (case / 'constant').mkdir(parents=True, exist_ok=True)
    (case / 'system').mkdir(exist_ok=True)
    m = G.Model.load(project / d['surface'])
    ids = [i for i, p in enumerate(m.patches) if p['name'] in part['patches']]
    keep = [i in set(ids) for i in m.R.tolist()]
    import numpy as np
    keep = np.array(keep, bool)
    m.T, m.R = m.T[keep], m.R[keep]
    m._drop_empty_patches()
    m._drop_unused_points()
    import volumes
    if volumes.mixed(m.T):                       # patches shared with other parts may face the other way
        m.T = volumes.outward(m.P, m.T)
    shared = {i['patch']: i for i in interfaces(d) if name in i['parts']}
    for p in m.patches:
        if p['name'] in shared:
            # a couple between fluids is an open boundary of each; a wall towards a solid is a wall
            p['type'] = 'patch' if shared[p['name']]['type'] == 'couple' else 'wall'
    surf = case / 'constant' / (name + '.fms')
    # (written only when it differs: a part whose surface is as it was does not go out of date)
    fresh = surf.with_name(name + '.new.fms')
    m.write(fresh, feature_angle=30)
    if surf.exists() and surf.read_bytes() == fresh.read_bytes():
        fresh.unlink()
    else:
        fresh.replace(surf)
    md = case / 'system' / 'meshDict'
    if force or not md.exists():
        base = project / 'system' / 'meshDict'
        cfg = foamdict.load(base) if base.exists() else {}
        cfg.pop('assembledFrom', None)
        for path in PATCH_KEYED:
            _without(cfg, path, set(part['patches']))
        if 'maxCellSize' not in cfg:
            lo, hi = m.P.min(0), m.P.max(0)
            cfg['maxCellSize'] = float('%.3g' % (float(np.linalg.norm(hi - lo)) / 40.0))
        _merge(cfg, part.get('mesh') or {})
        cfg['surfaceFile'] = 'constant/%s.fms' % name
        md.write_text(foamdict.dumps(cfg))
    for f, body in (('controlDict', 'application cartesianMesh; startFrom latestTime; startTime 0; stopAt endTime; endTime 1; deltaT 1; '
                                    'writeControl timeStep; writeInterval 1; writeFormat binary;\n'),
                    ('fvSchemes', 'gradSchemes { default Gauss linear; } divSchemes { default none; } laplacianSchemes { default Gauss linear corrected; }\n'
                                  'interpolationSchemes { default linear; } snGradSchemes { default corrected; }\n'),
                    ('fvSolution', '')):
        if not (case / 'system' / f).exists():
            src = project / 'system' / f
            (case / 'system' / f).write_text(src.read_text() if src.exists() and f != 'controlDict' else HEAD % f + body)
    return {'part': name, 'case': str(case), 'surface': str(surf), 'patches': [p['name'] for p in m.patches], 'triangles': int(len(m.T))}


def state(project, name):
    """Where a part stands: not prepared, not meshed, meshed (with its STATUS), or stale: the surface or
    the settings changed after it was meshed."""
    case = part_case(project, name)
    out = {'part': name, 'case': str(case), 'state': 'not prepared', 'status': None, 'cells': None, 'hasMesh': False}
    if not (case / 'system' / 'meshDict').exists():
        return out
    out['state'] = 'not meshed'
    st = case / 'STATUS'
    if st.exists() and (case / 'constant' / 'polyMesh' / 'owner').exists():
        out['status'] = st.read_text().strip()
        # (a run of the mesher that was stopped or crashed leaves no finished mesh)
        out['hasMesh'] = out['status'].startswith(('PASS', 'REVIEW', 'FAIL'))
        m = re.search(r'cells=(\d+)', out['status'])
        out['cells'] = int(m.group(1)) if m else None
        # out of date: the surface or the settings are newer than the mesh (however it was meshed: here or in the GUI)
        inputs = [f for f in (case / 'constant' / (name + '.fms'), case / 'system' / 'meshDict') if f.exists()]
        out['state'] = 'stale' if any(f.stat().st_mtime_ns > st.stat().st_mtime_ns for f in inputs) else 'meshed'
        out['ok'] = out['status'].startswith('PASS')
    return out


def status(project):
    d = load(project)
    parts = []
    for name, part in d['parts'].items():
        s = state(project, name)
        s.update(kind=part['kind'], patches=part['patches'])
        parts.append(s)
    return {'project': str(Path(project).resolve()), 'surface': d['surface'], 'parts': parts, 'interfaces': interfaces(d),
            'ready': all(p['hasMesh'] for p in parts), 'meshing': meshing(project)}


def mesh(project, name, build=None, threads=8, timeout_min=60, stall_min=20):
    """Mesh one part (and only that one). Blocks until the mesher and its checks are done."""
    project = Path(project)
    info = prepare(project, name)
    case = Path(info['case'])
    build = Path(build) if build else (REPO / 'build-of14' if (REPO / 'build-of14' / 'bin' / 'cartesianMesh').exists() else REPO / 'build')
    subprocess.run([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(case), str(build), str(threads), str(timeout_min), str(stall_min)],
                   stdout=subprocess.DEVNULL, stderr=subprocess.STDOUT, env=dict(os.environ, EXTENDED=os.environ.get('EXTENDED', '0')))
    return state(project, name)


def meshing(project):
    """What mesh_all is doing: {'part', 'todo', 'done'}, or None when it is not at work."""
    f = Path(project) / 'parts' / MESHING_FILE
    try:
        d = json.loads(f.read_text())
        os.kill(int(d['pid']), 0)
        return {k: d.get(k) for k in ('part', 'todo', 'done')}
    except (OSError, ValueError, KeyError):
        return None


def stop_meshing(project):
    """End mesh_all: the part at work is stopped, the ones after it are not begun."""
    now = meshing(project)
    if now:
        (Path(project) / 'parts' / 'STOP').write_text('')
        if now.get('part'):
            (part_case(project, now['part']) / 'STOP').write_text('')
    return now


def mesh_all(project, build=None, threads=8, again=False):
    """Mesh every part that has no mesh or an old one (again: all of them), one after the other. Blocks."""
    project = Path(project)
    if meshing(project):
        raise PartsError('the parts are being meshed already')
    d = load(project)
    todo = [n for n in d['parts'] if again or state(project, n)['state'] != 'meshed']
    folder = project / 'parts'
    folder.mkdir(exist_ok=True)
    f, stop, done = folder / MESHING_FILE, folder / 'STOP', []
    stop.unlink(missing_ok=True)
    try:
        while todo and not stop.exists():
            name = todo.pop(0)
            f.write_text(json.dumps({'pid': os.getpid(), 'part': name, 'todo': todo, 'done': done}))
            mesh(project, name, build, threads)
            done.append(name)
    finally:
        f.unlink(missing_ok=True)
        stop.unlink(missing_ok=True)
    return status(project)


# ------------------------------------------------------------------ joining --
def _zone(case, bashrc, zone):
    (case / 'system' / 'topoSetDict').write_text(
        HEAD % 'topoSetDict' + 'actions\n(\n'
        '    { name %(z)sCells; type cellSet; action new; source boxToCell; box (-1e30 -1e30 -1e30) (1e30 1e30 1e30); }\n'
        '    { name %(z)s; type cellZoneSet; action new; source setToCellZone; set %(z)sCells; }\n);\n' % {'z': zone})
    sliding.foam(case, bashrc, 'topoSet', 'log.topoSet')


def poorly_met(log, shared):
    """Interfaces whose two meshes lie so far apart, against the size of their cells, that a run may diverge there: sentences.
    log: what createNonConformalCouples said. It gives the volume between the two surfaces over that of the cells
    (up to 0.01 on the cases that are checked, 100 to 2000 on one that diverged at such a place)."""
    if max([float(x) for x in re.findall(r'projected volume fraction = \S+?/\S+?/([\d.eE+-]+)', log)] or [0.0]) < 1:
        return []
    out = []
    for i in shared:
        m = re.search(r'patch \S*%s\b.*?max openness/error/depth/angle = \S+?/([\d.eE+-]+)/' % re.escape(i['patch']), log, re.S)
        if m and float(m.group(1)) > 1:
            out.append('the meshes of %s and %s do not meet closely along %s, and the run may diverge there: give both parts the same, finer cell size along it'
                       % (i['parts'][0], i['parts'][1], i['patch']))
    return out


def assemble(project, out=None, bashrc=None):
    """Join the meshed parts into one case (see the module text). Every part must have a mesh; one that did not pass its
    checks, or is older than its surface or settings, is joined all the same and named in the result's 'warnings'."""
    import surface as G
    project = Path(project).resolve()
    d = load(project)
    st = status(project)
    warnings = []
    for p in st['parts']:
        if not p['hasMesh']:
            raise PartsError('part %s is %s: mesh it first' % (p['part'], p['state']))
        if p['state'] == 'stale':
            warnings.append('the mesh of part %s is older than its surface or settings' % p['part'])
        if not p.get('ok'):
            warnings.append('the mesh of part %s did not pass its checks (%s)' % (p['part'], (p['status'] or '').split(' ')[0]))
    out = Path(out).resolve() if out else project / 'assembled'
    if out.exists() and any(out.iterdir()):
        ours = (out / '.assembledFromParts').exists()
        results = [t for t in out.iterdir() if t.is_dir() and re.fullmatch(r'[0-9.eE+-]+', t.name) and float(t.name) != 0] if ours else []
        if not ours or results or list(out.glob('processor*')):
            raise PartsError('%s exists%s: give another folder' % (out, ' and holds results' if ours else ' and was not made by this tool'))
        shutil.rmtree(out)
    bashrc = bashrc or sliding.default_bashrc()
    shared = interfaces(d)
    fluids = [n for n, p in d['parts'].items() if p['kind'] == 'fluid']
    solids = [n for n, p in d['parts'].items() if p['kind'] == 'solid']
    inter = {i['patch'] for i in shared}
    out.mkdir(parents=True, exist_ok=True)
    (out / '.assembledFromParts').write_text(str(project) + '\n')
    tmp_root = out / '.parts'
    names = {}                                   # (part, patch) -> its name in the assembled case
    faces = {}                                   # (part, patch) -> how many faces it has

    def bring(part, target):
        """The part's mesh into `target`, its shared patches named <part>_<patch>, one cell zone named after it."""
        sliding.copy_mesh(part_case(project, part), target)
        ren = {}
        for q in S.read_patches(target):
            names[(part, q['name'])] = q['name']
            faces[(part, q['name'])] = int(q['faces'])
            if q['name'] in inter:
                ren[q['name']] = '%s_%s' % (part, q['name'])
                names[(part, q['name'])] = ren[q['name']]
        if ren:
            sliding.rename_patches(target, ren)
        _zone(target, bashrc, part)

    try:
        bring(fluids[0], out)
        for part in fluids[1:]:
            t = tmp_root / part
            bring(part, t)
            with sliding.all_digits(out):
                sliding.foam(out, bashrc, "mergeMeshes -addCases '(\"%s\")'" % t, 'log.mergeMeshes.%s' % part)
        for part in solids:
            t = tmp_root / part
            bring(part, t)
            (out / 'constant' / part).mkdir(parents=True, exist_ok=True)
            shutil.move(str(t / 'constant' / 'polyMesh'), str(out / 'constant' / part / 'polyMesh'))
            (out / 'system' / part).mkdir(parents=True, exist_ok=True)
            for f in ('fvSchemes', 'fvSolution'):
                shutil.copy(out / 'system' / f, out / 'system' / part / f)
        # the couples: between fluid parts inside the one fluid mesh, between a fluid and a solid part and between two solids across regions
        couples = []
        for i in shared:
            # a solid first; but the side with much finer cells second: OpenFOAM lays what the two surfaces differ by into the cells of the first
            a, b = i['parts']
            if d['parts'][a]['kind'] != 'solid' and d['parts'][b]['kind'] == 'solid':
                a, b = b, a
            if faces[(a, i['patch'])] > 2 * faces[(b, i['patch'])]:
                a, b = b, a
            if i['type'] == 'couple':
                couples.append('    %s\n    {\n        patches         (%s %s);\n    }\n' % (i['patch'], names[(a, i['patch'])], names[(b, i['patch'])]))
            else:                                # across regions: a solid with the fluid, or two solids that touch
                region = [q if d['parts'][q]['kind'] == 'solid' else getattr(S, 'DEFAULT_REGION', 'region0') for q in (a, b)]
                couples.append('    %s\n    {\n        owner     { region %s; patch %s; }\n        neighbour { region %s; patch %s; }\n    }\n'
                               % (i['patch'], region[0], names[(a, i['patch'])], region[1], names[(b, i['patch'])]))
        if couples:
            (out / 'system' / 'createNonConformalCouplesDict').write_text(
                HEAD % 'createNonConformalCouplesDict' + '// written by tools/parts/parts.py: one couple for every patch two parts share\n'
                'fields          no;\n\nnonConformalCouples\n{\n' + ''.join(couples) + '}\n')
            with sliding.all_digits(out):
                sliding.foam(out, bashrc, 'createNonConformalCouples', 'log.createNonConformalCouples')
            warnings += poorly_met((out / 'log.createNonConformalCouples').read_text(errors='replace'), shared)
    finally:
        shutil.rmtree(tmp_root, ignore_errors=True)
    # checks
    regions = {}
    for region in [None] + solids:
        log = 'log.checkMesh' + ('.' + region if region else '')
        subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; cd "$2" && checkMesh %s > %s 2>&1' % ('-region ' + shlex.quote(region) if region else '', shlex.quote(log)),
                        'bash', str(bashrc), str(out)])
        text = (out / log).read_text(errors='replace')
        c = re.search(r'cells:\s+(\d+)', text)
        regions[region or 'fluid'] = {'cells': int(c.group(1)) if c else None, 'meshOK': 'Mesh OK.' in text}
    zones = S.read_cell_zones(out)
    for part in fluids:
        if part not in zones:
            raise PartsError('the cell zone of part %s is missing from the joined mesh: see %s' % (part, out / 'log.mergeMeshes.*'))
    # for the GUI: the geometry of all parts as one surface, a meshDict that names it and says the case is assembled
    note = None
    try:
        whole = G.Model.load(project / d['surface'])
        whole.write(out / 'constant' / 'geometry.fms', feature_angle=30)
        surface = 'constant/geometry.fms'
    except Exception as e:                           # the case runs without it
        surface, note = 'none', 'the geometry could not be written (%s): the case has no surface to show' % e
    size = 1.0
    try:
        size = float(foamdict.load(project / 'system' / 'meshDict').get('maxCellSize', 1.0))
    except Exception:
        pass
    (out / 'system' / 'meshDict').write_text(
        HEAD % 'meshDict' + '// This case was joined from parts meshed one by one (tools/parts/parts.py). It is not meshed itself:\n'
        '// to change the mesh, re-mesh the part concerned and assemble again.\n'
        'surfaceFile "%s";\nmaxCellSize %g;\nassembledFrom\n{\n    tool    "tools/parts/parts.py";\n    project "%s";\n    parts   (%s);\n}\n'
        % (surface, size, project, ' '.join(d['parts'])))
    main = regions['fluid']
    text = (out / 'log.checkMesh').read_text(errors='replace')
    skew = re.search(r'Max skewness = ([-+0-9.eE]+)', text)
    northo = re.search(r'Mesh non-orthogonality Max:\s*([-+0-9.eE]+)', text)
    failed = re.search(r'Failed (\d+) mesh checks', text)
    ok = all(r['meshOK'] for r in regions.values())
    (out / 'STATUS').write_text('%s cells=%s maxSkew=%s maxNonOrtho=%s assembled=parts\n' % (
        'PASS' if ok else 'FAIL(%s)' % (failed.group(1) if failed else '?'), main['cells'] or '?',
        skew.group(1) if skew else '?', northo.group(1) if northo else '?'))
    (out / verdict.JOINED).write_text(json.dumps({'warnings': warnings, 'mesh': verdict.sizes(out)}))
    result = {'case': str(out), 'regions': regions, 'meshOK': ok, 'zones': [z for z in zones if z in d['parts']],
              'couples': [{'patch': i['patch'], 'between': list(i['parts']), 'type': i['type'],
                           'names': [names[(i['parts'][0], i['patch'])], names[(i['parts'][1], i['patch'])]]} for i in shared],
              'patches': [p['name'] for p in S.read_patches(out)], 'solids': solids}
    if note:
        result['note'] = note
    if warnings:
        result['warnings'] = warnings
    return result


# ------------------------------------------------------------------ command line --
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    a = sub.add_parser('define')
    a.add_argument('project', type=Path)
    a.add_argument('--surface', required=True)
    a.add_argument('--part', action='append', required=True, help='NAME:fluid|solid:patch,patch,...')
    for name in ('status', 'assemble'):
        a = sub.add_parser(name)
        a.add_argument('project', type=Path)
        if name == 'assemble':
            a.add_argument('--out', type=Path)
    a = sub.add_parser('prepare')
    a.add_argument('project', type=Path)
    a.add_argument('parts', nargs='*')
    a.add_argument('--force', action='store_true', help='write the meshDict again from the project')
    a = sub.add_parser('mesh')
    a.add_argument('project', type=Path)
    a.add_argument('part')
    a.add_argument('--build', type=Path)
    a.add_argument('--threads', type=int, default=8)
    a = sub.add_parser('mesh-all')
    a.add_argument('project', type=Path)
    a.add_argument('--build', type=Path)
    a.add_argument('--threads', type=int, default=8)
    a.add_argument('--again', action='store_true', help='also the parts that are up to date')
    a = sub.add_parser('find')
    a.add_argument('project', type=Path)
    a.add_argument('--surface', required=True)
    args = ap.parse_args()
    try:
        if args.cmd == 'find':
            r = find(args.project, args.surface)
            r.pop('model')
        elif args.cmd == 'mesh-all':
            r = mesh_all(args.project, args.build, args.threads, args.again)
        elif args.cmd == 'define':
            parts = {}
            for spec in args.part:
                name, kind, patches = spec.split(':')
                parts[name] = {'kind': kind, 'patches': [p for p in patches.split(',') if p]}
            r = define(args.project, args.surface, parts)
        elif args.cmd == 'status':
            r = status(args.project)
        elif args.cmd == 'prepare':
            r = [prepare(args.project, n, args.force) for n in (args.parts or list(load(args.project)['parts']))]
        elif args.cmd == 'mesh':
            r = mesh(args.project, args.part, args.build, args.threads)
        else:
            r = assemble(args.project, args.out)
    except (PartsError, sliding.SlidingError, S.SetupError) as e:
        sys.exit('parts: %s' % e)
    print(json.dumps(r, indent=1, default=str))


if __name__ == '__main__':
    main()
