#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Steps on a finished mesh, and meshes that do not come from the mesher.

A step takes the mesh of a case and makes another one: one cell thick (flatten.py), scaled, turned, mirrored,
refined in a region, with a thin wall or a fan in it, joined to another mesh, ... The first step may also make the
mesh itself: from a file of another program, or from blocks (blockMesh).

A step makes a new case beside the first one, or changes the mesh of the case itself; then the mesh from before is
kept and can be put back. All steps of a case are recorded in system/meshSteps.json, so that a case that started
from a surface can be meshed again after a setting has changed and gets the same steps again (rebuild).

The work is done in <case>/.meshstep and moved into place when it has succeeded: a step that fails leaves the case
as it was. Every new mesh gets checkMesh and the mesher's verdict (STATUS, run_summary.json), like a mesh of the
mesher itself.

    meshsteps.py --run <case> --build <build> [--threads n]      the job as start() begins it (reads .meshJob.json)
    meshsteps.py --check <case> --build <build>                  checkMesh and verdict for the mesh of a case
"""
import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import time
from collections import OrderedDict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
for _d in (REPO / 'tools' / 'summary', HERE):
    if str(_d) not in sys.path:
        sys.path.insert(0, str(_d))
from crash_hints import AS_ROOT, CODE_AS_ROOT  # noqa: E402

RECORD = 'system/meshSteps.json'
JOB = '.meshJob.json'
WORK = '.meshstep'
BEFORE = '.meshBefore'                  # the meshes from before a step made in the case itself, newest = highest number
KEEP_BEFORE = 3
LOG = 'log.meshSteps'
SKEW_LIMIT = 3.8                        # the mesher's hard limit; also for a mesh from elsewhere
SURFACES = ('.stl', '.fms', '.ftr', '.obj', '.vtk', '.emesh')
VERDICT_FILES = ('STATUS', 'run_summary.json', 'log.checkMesh', 'log.checkMesh.all', 'log.meshFaceTets', '.meshAcceptance.json',
                 'faceTetFailures.csv', 'boundaryEdgeFailures.csv', 'boundaryPointFailures.csv', 'squashedFaces.csv')

HEADER = 'FoamFile\n{\n    format      ascii;\n    class       dictionary;\n    object      %s;\n}\n\n'
CONTROL = (HEADER % 'controlDict') + ('application     foamRun;\nsolver          incompressibleFluid;\nstartFrom       startTime;\nstartTime       0;\n'
                                      'stopAt          endTime;\nendTime         1;\ndeltaT          1;\nwriteControl    timeStep;\nwriteInterval   1;\n'
                                      'writeFormat     binary;\nwritePrecision  12;\ntimeFormat      general;\ntimePrecision   8;\n')
SCHEMES = (HEADER % 'fvSchemes') + ('ddtSchemes { default steadyState; }\ngradSchemes { default Gauss linear; }\ndivSchemes { default none; }\n'
                                    'laplacianSchemes { default Gauss linear corrected; }\ninterpolationSchemes { default linear; }\nsnGradSchemes { default corrected; }\n')
SOLUTION = (HEADER % 'fvSolution') + 'solvers {}\n'
NO_MESHER = (HEADER % 'meshDict') + ('// The mesh of this case does not come from the mesher (tools/solver/meshsteps.py): %s\n'
                                     'surfaceFile "none";\nmaxCellSize 1;\nassembledFrom\n{\n    tool    "tools/solver/meshsteps.py";\n}\n')


class StepError(Exception):
    pass


# ------------------------------------------------------------------ small things

def num(x):
    return '%.12g' % float(x)


def vec(v):
    return '(%s)' % ' '.join(num(x) for x in v)


def word(name, what='name'):
    name = str(name or '').strip()
    if not re.fullmatch(r'[A-Za-z_][A-Za-z0-9_.-]*', name):
        raise StepError('%s: "%s" is not a valid name: start with a letter, followed by letters, digits, _ . -' % (what, name))
    return name


def has_mesh(case):
    pm = Path(case) / 'constant' / 'polyMesh'
    return any((pm / f).exists() for f in ('faces', 'faces.gz'))


def patches_of(case):
    from flatten import _patches
    pm = Path(case) / 'constant' / 'polyMesh'
    if not (pm / 'boundary').exists():
        return []
    return [{'name': n, 'type': t, 'faces': c} for n, t, _, c in _patches(pm)]


def zones_of(case, kind='cell'):
    """The names of the cell or face zones of a mesh."""
    f = Path(case) / 'constant' / 'polyMesh' / (kind + 'Zones')
    if not f.exists():
        return []
    text = f.read_bytes().decode('latin-1')
    return re.findall(r'(?m)^\s*"?([A-Za-z_][\w.:-]*)"?\s*\n\s*\{\s*\n(?:\s*type\s+\w+;\s*\n)?\s*%sLabels' % kind, text)


def bounds_of(case):
    import numpy as np
    from surface_fidelity import read_list
    P = np.asarray(read_list(Path(case) / 'constant' / 'polyMesh' / 'points', 'points'), float)
    return P.min(0).tolist(), P.max(0).tolist()


def flat_patches(case):
    """[{name, planar, normal, type}] of the patches that are one flat plane (candidates for a side plane), largest first."""
    import setup
    size = {p['name']: p for p in patches_of(case)}
    out = []
    for name, q in setup._planes(case).items():
        if q and q['planar'] > 0.98 and name in size:
            out.append({'name': name, 'normal': q['normal'], 'type': size[name]['type'], 'faces': size[name]['faces']})
    return sorted(out, key=lambda q: -q['faces'])


def axis_patch(case):
    """The line of a patch named axis (the slab of a round body): a point on it, its direction and the plane it stands in."""
    import numpy as np
    from flatten import _patches
    from surface_fidelity import read_faces_flat, read_list
    pm = Path(case) / 'constant' / 'polyMesh'
    q = next((q for q in _patches(pm) if q[0].lower() == 'axis' and q[3]), None)
    if q is None:
        return None
    off, lab = read_faces_flat(pm / 'faces')
    P = np.asarray(read_list(pm / 'points', 'points'), float)[np.unique(lab[off[q[2]]:off[q[2] + q[3]]])]
    return {'lo': P.min(0).tolist(), 'hi': P.max(0).tolist()}


def record(case):
    f = Path(case) / RECORD
    try:
        r = json.loads(f.read_text())
        return r if isinstance(r, dict) and isinstance(r.get('steps'), list) else None
    except (OSError, ValueError):
        return None


def save_record(case, r):
    f = Path(case) / RECORD
    tmp = f.with_suffix('.json.tmp')
    tmp.write_text(json.dumps(r, indent=1) + '\n')
    tmp.replace(f)


def from_mesher(case):
    """Does the case have a surface and settings the mesher can mesh (not put together by another tool)?"""
    f = Path(case) / 'system' / 'meshDict'
    if not f.exists():
        return False
    text = f.read_text(errors='replace')
    return not re.search(r'^\s*assembledFrom\b', text, re.M) and bool(re.search(r'^\s*surfaceFile\b', text, re.M))


def has_results(case):
    return any(d.is_dir() and re.fullmatch(r'\d+(\.\d+)?([eE][+-]?\d+)?', d.name) and float(d.name) > 0 for d in Path(case).iterdir()) \
        or any(Path(case).glob('processor*'))


# ------------------------------------------------------------------ the form of a step

def F(path, label, kind, value, help='', unit='', options=None, when=None, **more):                  # noqa: A002
    d = {'path': path, 'label': label, 'type': kind, 'value': value, 'help': help, 'unit': unit}
    if options is not None:
        d['options'] = options
    if when:
        d['when'] = when                 # {field: value or [values]}: shown (and read) only then
    d.update(more)
    return d


def visible(field, values):
    for k, v in (field.get('when') or {}).items():
        if values.get(k) not in (v if isinstance(v, list) else [v]):
            return False
    return True


def read_values(fields, given):
    """The values of a form as the page sent them, checked against its fields; what is missing takes the default."""
    given = given or {}
    out = {}
    for f in fields:
        k = f['path']
        if not k:
            continue
        v = given.get(k, f['value'])
        t, label = f['type'], f['label']
        if not visible(f, out):
            out[k] = v
            continue
        try:
            if t in ('number', 'int'):
                if v in (None, ''):
                    if f.get('optional'):
                        out[k] = None
                        continue
                    raise ValueError
                v = float(v)
                if not math.isfinite(v):
                    raise ValueError
                if t == 'int':
                    v = int(round(v))
                if f.get('above') is not None and not v > f['above']:
                    raise StepError('%s must be above %g' % (label, f['above']))
                if f.get('min') is not None and v < f['min']:
                    raise StepError('%s must be at least %g' % (label, f['min']))
                if f.get('max') is not None and v > f['max']:
                    raise StepError('%s must be at most %g' % (label, f['max']))
            elif t == 'vector':
                v = [float(x) for x in (v if isinstance(v, (list, tuple)) else re.split(r'[\s,;]+', str(v).strip(' ()')))]
                if len(v) != 3 or not all(math.isfinite(x) for x in v):
                    raise ValueError
                if f.get('direction') and not any(v):
                    raise StepError('%s: the direction must not be 0 0 0' % label)
            elif t == 'bool':
                v = v if isinstance(v, bool) else str(v).lower() in ('1', 'true', 'yes', 'on')
            elif t == 'choice':
                v = str(v)
                allowed = [o[0] if isinstance(o, (list, tuple)) else o for o in f.get('options') or []]
                if allowed and v not in allowed:
                    raise StepError('%s: "%s" is not one of %s' % (label, v, ', '.join(map(str, allowed))))
                if not v and not f.get('optional'):
                    raise StepError('%s: choose one' % label)
            elif t == 'patches':
                v = [str(x) for x in (v if isinstance(v, (list, tuple)) else [v]) if str(x)]
                allowed = [o[0] if isinstance(o, (list, tuple)) else o for o in f.get('options') or []]
                bad = [x for x in v if x not in allowed]
                if bad:
                    raise StepError('%s: no %s available' % (label, ', '.join(bad)))
                if not v and not f.get('optional'):
                    raise StepError('%s: select at least one' % label)
            else:
                v = str(v if v is not None else '')
                if t != 'code':
                    v = v.strip()
                if not v and not f.get('optional'):
                    raise StepError('%s: a value is required' % label)
                if t == 'name':
                    v = word(v, label)
        except (TypeError, ValueError):
            raise StepError('%s: "%s" is not %s' % (label, v, {'vector': 'three numbers', 'int': 'an integer'}.get(t, 'a number')))
        out[k] = v
    return out


# ------------------------------------------------------------------ the work folder of a job

class Work:
    """The folder a job works in: a small OpenFOAM case holding only the mesh."""

    def __init__(self, folder, case, build, log, threads=4):
        self.case, self.build, self.log, self.threads = Path(case), Path(build), log, threads
        self.dir = Path(folder)
        (self.dir / 'constant').mkdir(parents=True, exist_ok=True)
        (self.dir / 'system').mkdir(exist_ok=True)
        for name, text in (('controlDict', CONTROL), ('fvSchemes', SCHEMES), ('fvSolution', SOLUTION)):
            (self.dir / 'system' / name).write_text(text)
        self.mesh_in = None              # a case whose mesh is this one's, read only, not copied yet
        self.notes = []

    @property
    def bashrc(self):
        f = self.build / 'openfoam_bashrc'
        return f.read_text().strip() if f.exists() else '/opt/openfoam14/etc/bashrc'

    @property
    def version(self):
        m = re.search(r'openfoam(\d+)', self.bashrc)
        return int(m.group(1)) if m else 14

    def say(self, text):
        self.log.write(text.rstrip() + '\n')
        self.log.flush()

    def note(self, text):
        self.notes.append(text)
        self.say('Note: ' + text)

    def source(self):
        """The case to read the present mesh from (without copying it)."""
        return self.mesh_in or self.dir

    def own(self):
        """Make sure that the mesh is in this folder, to be changed here."""
        if self.mesh_in:
            src = Path(self.mesh_in)
            self.drop()
            for pm in [src / 'constant' / 'polyMesh', *src.glob('constant/*/polyMesh')]:
                if pm.is_dir():
                    shutil.copytree(pm, self.dir / pm.relative_to(src), ignore=shutil.ignore_patterns('sets'))
            self.mesh_in = None

    def drop(self):
        for pm in [self.dir / 'constant' / 'polyMesh', *self.dir.glob('constant/*/polyMesh')]:
            shutil.rmtree(pm, ignore_errors=True)

    def dict(self, name, text):
        (self.dir / 'system' / name).write_text(HEADER % name + text)

    def foam(self, argv, what=None, quiet=False):
        """Run an OpenFOAM program in the folder; its output goes to the log. -> output; StepError with its own words."""
        argv = [str(x) for x in argv]
        self.say('\n> ' + ' '.join(argv))
        r = subprocess.run(['bash', '-c', '. "$0" >/dev/null 2>&1; exec "$@"', self.bashrc] + argv, cwd=str(self.dir), stdin=subprocess.DEVNULL,
                           stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        out = r.stdout.decode('utf-8', 'replace')
        if not quiet or r.returncode:
            self.say(out)
        if r.returncode or 'FOAM FATAL' in out:
            raise StepError('%s: %s' % (what or argv[0], fatal(out) or 'ended with code %d; see %s' % (r.returncode, LOG)))
        self.collect_times()
        return out

    def collect_times(self):
        """A program that writes its mesh into a time folder: that mesh becomes the one of constant."""
        times = [d for d in self.dir.iterdir() if d.is_dir() and re.fullmatch(r'\d+(\.\d+)?([eE][+-]?\d+)?', d.name)]
        for d in sorted(times, key=lambda d: float(d.name)):
            if (d / 'polyMesh').is_dir():
                pm = self.dir / 'constant' / 'polyMesh'
                pm.mkdir(exist_ok=True)
                for f in (d / 'polyMesh').iterdir():
                    if f.is_file():
                        os.replace(f, pm / f.name)
            shutil.rmtree(d)


def fatal(text):
    """OpenFOAM's own words of the last fatal error."""
    at = text.rfind('FOAM FATAL')
    if at < 0:
        return ''
    lines = []
    for x in text[at:].splitlines()[1:14]:
        if x.strip().startswith('From function') or x.startswith(('FOAM aborting', 'FOAM exiting')) or x.strip().startswith('From '):
            break
        lines.append(x.strip())
    said = ' '.join(x for x in lines if x)[:900]
    return CODE_AS_ROOT if AS_ROOT.search(said) else said


# ------------------------------------------------------------------ shapes that steps share

def region_fields(info, where, patches=True, whole=False):
    """The fields that say where: a box, a ball, a cylinder, ..."""
    lo, hi = info['bounds'] if info.get('bounds') else ([0, 0, 0], [1, 1, 1])
    mid = [round((a + b) / 2, 9) for a, b in zip(lo, hi)]
    size = max(b - a for a, b in zip(lo, hi))
    opts = [['box', 'Box'], ['sphere', 'Sphere'], ['cylinder', 'Cylinder']]
    if info.get('cellZones'):
        opts.append(['zone', 'A cell zone of the mesh'])
    if patches:
        opts.append(['patches', 'Cells on patches'])
    if whole:
        opts.append(['all', 'The whole mesh'])
    return [
        F('where', where, 'choice', 'box', options=opts),
        F('min', 'Minimum corner', 'vector', [round(a + (m - a) / 2, 9) for a, m in zip(lo, mid)], unit='m', when={'where': 'box'}),
        F('max', 'Maximum corner', 'vector', [round(b - (b - m) / 2, 9) for b, m in zip(hi, mid)], unit='m', when={'where': 'box'},
          help='A cell is selected if its centre lies inside the box.'),
        F('centre', 'Centre', 'vector', mid, unit='m', when={'where': 'sphere'}),
        F('point1', 'Axis start point', 'vector', mid, unit='m', when={'where': 'cylinder'}),
        F('point2', 'Axis end point', 'vector', [mid[0] + size / 4, mid[1], mid[2]], unit='m', when={'where': 'cylinder'}),
        F('radius', 'Radius', 'number', float('%.3g' % (size / 8)), unit='m', above=0, when={'where': ['sphere', 'cylinder']}),
        F('zone', 'Cell zone', 'choice', (info.get('cellZones') or [''])[0], options=info.get('cellZones') or [], when={'where': 'zone'}),
        F('patches', 'Patches', 'patches', [], options=[p['name'] for p in info['patches']], when={'where': 'patches'},
          help='The cell layer adjacent to these patches.'),
    ]


def zone_generator(a, kind='cell'):
    """The entries of an OpenFOAM zone generator for the values of region_fields."""
    w = a['where']
    head = 'zoneType %s; ' % kind
    if w == 'box':
        lo, hi = [min(p) for p in zip(a['min'], a['max'])], [max(p) for p in zip(a['min'], a['max'])]
        return 'type box; %sbox %s %s;' % (head, vec(lo), vec(hi))
    if w == 'sphere':
        return 'type sphere; %scentre %s; radius %s;' % (head, vec(a['centre']), num(a['radius']))
    if w == 'cylinder':
        if a['point1'] == a['point2']:
            raise StepError('the two end points of the axis coincide')
        return 'type cylinder; %spoint1 %s; point2 %s; radius %s;' % (head, vec(a['point1']), vec(a['point2']), num(a['radius']))
    if w == 'patches':
        return 'type patchCells; patches (%s);' % ' '.join(a['patches'])
    raise StepError('no such region: %s' % w)


def make_zone(w, name, body):
    w.dict('createZonesDict', '%s\n{\n    %s\n}\n' % (name, body))
    out = w.foam(['createZones'])
    return out


def zone_size(w, name, kind='cell'):
    """How many cells or faces a zone has (its list in constant/polyMesh)."""
    f = w.dir / 'constant' / 'polyMesh' / (kind + 'Zones')
    if not f.exists():
        return 0
    text = f.read_bytes().decode('latin-1')
    m = re.search(r'(?m)^\s*"?%s"?\s*\n\s*\{(.*?)Labels\s+List<label>\s*(\d+)' % re.escape(name), text, re.S)
    return int(m.group(2)) if m else 0


# ------------------------------------------------------------------ the steps

STEPS = OrderedDict()


def step(id, title, group, help, creates=False):                                                      # noqa: A002
    def wrap(cls):
        cls.id, cls.title, cls.group, cls.help, cls.creates = id, title, group, help, creates
        STEPS[id] = cls
        return cls
    return wrap


class Step:
    creates = False

    @staticmethod
    def fields(info):
        return []

    @staticmethod
    def check(info, a):
        """Say no before the job starts, in words."""

    @staticmethod
    def said(a):
        return ''

    @staticmethod
    def run(w, a):
        raise NotImplementedError


@step('flatten', 'Extract 2D mesh', 'Shape',
      'Creates a mesh one cell thick from an existing slab mesh: planar (a wing section, a cylinder in a channel) or axisymmetric (a sphere, a '
      'pipe, a nozzle: a thin wedge represents the full 360 degrees). Works with cut-cell and snapped meshes, including their layers. The mesh of '
      'this case is not changed.')
class Flatten(Step):
    @staticmethod
    def fields(info):
        flat = info.get('flat') or []
        names = [q['name'] for q in flat] or [p['name'] for p in info['patches']]
        first = next((q for word_ in ('back', 'front', 'symm', 'side', 'plane') for q in names if q.lower().startswith(word_)), names[0] if names else '')
        lo, hi = info['bounds'] if info.get('bounds') else ([0, 0, 0], [1, 1, 1])
        n = next((q['normal'] for q in flat if q['name'] == first), [0, 0, 1])
        k = max(range(3), key=lambda i: abs(n[i]))
        length = max((hi[i] - lo[i] for i in range(3) if i != k), default=1.0)
        axis = [1.0, 0.0, 0.0] if k != 0 else [0.0, 1.0, 0.0]
        # the axis lies in the plane: its point has the plane's own place along the normal, and the edge nearest to 0 across
        point = [0.0, 0.0, 0.0]
        point[k] = lo[k] if n[k] > 0 else hi[k]
        a = info.get('axis')
        if a:                                   # the slab has a patch "axis": the mesh is turned about it
            size = [y - x for x, y in zip(a['lo'], a['hi'])]
            size[k] = 0.0
            along = max(range(3), key=lambda i: size[i])
            axis = [float(i == along) for i in range(3)]
            point = [float('%.12g' % (0.0 if i == along and a['lo'][i] <= 0 <= a['hi'][i] else point[i] if i == k else a['lo'][i])) for i in range(3)]
        return [
            F('plane', 'Planar side patch', 'choice', first, options=names, pick='patch',
              help='The side of the slab whose cells form the 2D mesh. Click it in the 3D view, or select it here. It must be a single plane.'),
            F('kind', 'Geometry', 'choice', 'round' if a else 'flat', options=[['flat', 'Planar'], ['round', 'Axisymmetric (wedge)']],
              help='Planar: the flow does not vary across the thickness (patches front and back of type empty). Axisymmetric: the section is rotated about an '
                   'axis to form a wedge (patches front and back of type wedge). An edge on the axis creates no patch.'),
            F('thickness', 'Thickness', 'number', float('%.2g' % (length / 100)), unit='m', above=0, when={'kind': 'flat'},
              help='Depth of the single cell layer. Forces, mass flow and heat flow rates are for this depth: with 1 m they are per metre. Typical: between one cell size and 1 m.'),
            F('axisPoint', 'Axis point', 'vector', point, unit='m', when={'kind': 'round'}),
            F('axis', 'Axis direction', 'vector', axis, direction=True, when={'kind': 'round'}, help='The axis must lie in the side plane.'),
            F('angle', 'Wedge angle', 'number', 2.0, unit='degrees', above=0, max=10, when={'kind': 'round'},
              help='Total angle, half of it to each side of the plane. Typical: 2 to 5 degrees. Forces and mass flow are for this wedge: the full 360 degrees have 360/angle times as much.'),
        ]

    @staticmethod
    def said(a):
        return 'flat, %s m thick' % num(a['thickness']) if a['kind'] == 'flat' else 'axisymmetric, wedge of %s degrees' % num(a['angle'])

    @staticmethod
    def run(w, a):
        import flatten
        out = w.dir.parent / (w.dir.name + '-flat')
        shutil.rmtree(out, ignore_errors=True)
        try:
            r = flatten.flatten(w.source(), out, a['plane'], a['kind'], a['thickness'] if a['kind'] == 'flat' else None,
                                a['axisPoint'], a['axis'], a['angle'])
        except flatten.FlattenError as e:
            raise StepError(str(e))
        w.mesh_in = None
        w.drop()
        shutil.move(str(out / 'constant' / 'polyMesh'), str(w.dir / 'constant' / 'polyMesh'))
        shutil.rmtree(out, ignore_errors=True)
        w.say('One cell thick: %d cells, patches %s' % (r['cells'], ', '.join('%s (%d faces)' % q for q in r['patches'].items())))
        if r.get('droppedPatches'):
            w.note('omitted, as they have no faces in the 2D mesh: %s' % ', '.join(r['droppedPatches']))
        return {k: r[k] for k in ('cells', 'patches', 'droppedPatches', 'joinedCells', 'removedPoints') if k in r}


@step('transform', 'Scale, rotate, translate', 'Shape', 'Scales, rotates and translates the mesh, in this order. For a file made in millimetres: scale 0.001.')
class Transform(Step):
    @staticmethod
    def fields(info):
        return [F('scale', 'Scale factor', 'number', 1.0, above=0, help='1: size unchanged; 0.001 converts millimetres to metres.'),
                F('angle', 'Rotation angle', 'number', 0.0, unit='degrees', help='About the axis below, by the right-hand rule. 0: no rotation.'),
                F('axis', 'Rotation axis', 'vector', [0.0, 0.0, 1.0], direction=True),
                F('about', 'Axis point', 'vector', [0.0, 0.0, 0.0], unit='m', help='A point on the axis, in the scaled mesh.'),
                F('move', 'Translation', 'vector', [0.0, 0.0, 0.0], unit='m')]

    @staticmethod
    def check(info, a):
        if a['scale'] == 1 and a['angle'] == 0 and not any(a['move']):
            raise StepError('nothing to do: scale factor 1, angle 0, translation 0 0 0')

    @staticmethod
    def said(a):
        return ', '.join(x for x in ('scaled by %s' % num(a['scale']) if a['scale'] != 1 else '', 'rotated by %s degrees' % num(a['angle']) if a['angle'] else '',
                                     'translated by %s m' % vec(a['move']) if any(a['move']) else '') if x)

    @staticmethod
    def run(w, a):
        w.own()
        t = []
        if a['scale'] != 1:
            t.append('scale=(%s %s %s)' % ((num(a['scale']),) * 3))
        if a['angle']:
            p = a['about']
            if any(p):
                t.append('translate=' + vec([-x for x in p]))
            t.append('Ra=%s %s' % (vec(a['axis']), num(a['angle'])))
            if any(p):
                t.append('translate=' + vec(p))
        if any(a['move']):
            t.append('translate=' + vec(a['move']))
        w.foam(['transformPoints', ', '.join(t)])


@step('mirror', 'Mirror', 'Shape', 'Adds the mirror image of the mesh about a plane: a full body from its half model. Patches in the plane become internal faces.')
class Mirror(Step):
    @staticmethod
    def fields(info):
        flat = info.get('flat') or []
        lo, hi = info['bounds'] if info.get('bounds') else ([0, 0, 0], [1, 1, 1])
        q = next((q for q in flat if 'symm' in q['type'] or 'symm' in q['name'].lower()), flat[0] if flat else None)
        n = q['normal'] if q else [0.0, 1.0, 0.0]
        # the corner of the mesh's box that the plane goes through (the mesh lies on the side the normal points to)
        p = [round(lo[i] if n[i] >= 0 else hi[i], 12) if abs(n[i]) > 1e-9 else 0.0 for i in range(3)]
        return [F('point', 'Plane point', 'vector', p, unit='m'), F('normal', 'Plane normal', 'vector', n, direction=True)]

    @staticmethod
    def said(a):
        return 'in the plane through %s, normal %s' % (vec(a['point']), vec(a['normal']))

    @staticmethod
    def run(w, a):
        w.own()
        w.dict('mirrorMeshDict', 'planeType pointAndNormal;\npointAndNormalDict\n{\n    point %s;\n    normal %s;\n}\nplaneTolerance 1e-3;\n'
               % (vec(a['point']), vec(a['normal'])))
        w.foam(['mirrorMesh'])


@step('refine', 'Refine a region', 'Cells', 'Halves the cells in a region of the finished mesh, in all or selected directions. The adjacent cells get hanging nodes. '
                                            'Specifying a smaller cell size for the region in the mesher settings and remeshing is normally preferable; this step is for '
                                            'imported meshes and quick tests.')
class Refine(Step):
    @staticmethod
    def fields(info):
        d = [['xyz', 'All three']]
        s = info.get('slice')
        if s:
            d = [['plane', 'In the plane of the 2D mesh']]
        d += [['xy', 'x and y'], ['xz', 'x and z'], ['yz', 'y and z'], ['x', 'x only'], ['y', 'y only'], ['z', 'z only']]
        return region_fields(info, 'Region', whole=True) + [
            F('directions', 'Refinement directions', 'choice', d[0][0], options=d,
              help='A 2D mesh must stay one cell thick: it is refined in its own plane only.'),
            F('times', 'Refinement levels', 'int', 1, min=1, max=4, help='Each level halves the cell size: 1 gives up to 8 times as many cells there, 2 up to 64 times.')]

    @staticmethod
    def said(a):
        return '%s, %d time%s' % ({'box': 'a box', 'sphere': 'a ball', 'cylinder': 'a cylinder', 'zone': 'zone ' + a['zone'], 'all': 'the whole mesh'}.get(
            a['where'], 'cells on ' + ', '.join(a['patches'])), a['times'], '' if a['times'] == 1 else 's')

    @staticmethod
    def run(w, a):
        import slices
        w.own()
        e1, e2, e3 = [1, 0, 0], [0, 1, 0], [0, 0, 1]
        dirs = {'xyz': 'e1 e2 e3', 'xy': 'e1 e2', 'xz': 'e1 e3', 'yz': 'e2 e3', 'x': 'e1', 'y': 'e2', 'z': 'e3', 'plane': 'e1 e2'}[a['directions']]
        s = slices.info(w.dir)
        if a['directions'] == 'plane':
            if not s:
                raise StepError('this is no 2D mesh (no patches of type empty or wedge)')
            e1, e2, e3 = s['along'], s['across'], s['normal']
        if s and a['directions'] != 'plane':
            picked = {'e1': e1, 'e2': e2, 'e3': e3}
            if any(abs(sum(x * y for x, y in zip(picked[d], s['normal']))) > 1e-3 for d in dirs.split()):
                raise StepError('a 2D mesh must stay one cell thick: choose "In the plane of the 2D mesh"')
        for i in range(a['times']):
            zone = 'refine%d' % (i + 1)
            if a['where'] == 'zone':
                body = 'zone %s;' % a['zone']
            elif a['where'] == 'all':
                body = ''
            else:
                body = 'zone\n{\n    %s\n}' % zone_generator(a)
            w.dict('refineMeshDict', 'hexRef8 false;\ncoordinates\n{\n    type global;\n    e1 %s;\n    e2 %s;\n    e3 %s;\n    directions (%s);\n}\n'
                   'useHexTopology true;\ngeometricCut true;\nwriteMesh false;\n%s\n' % (vec(e1), vec(e2), vec(e3), dirs, body))
            w.foam(['refineMesh'] + (['-all', '-dict', 'system/refineMeshDict'] if a['where'] == 'all' else []))
            w.say('%s: level %d of %d completed' % (zone, i + 1, a['times']))


@step('wallLayer', 'Split wall-adjacent cells', 'Cells', 'Splits the first cell layer on the selected walls in two, parallel to the wall: a thinner first cell without remeshing.')
class WallLayer(Step):
    @staticmethod
    def fields(info):
        walls = [p['name'] for p in info['patches'] if p['type'] == 'wall'] or [p['name'] for p in info['patches']]
        return [F('patches', 'Walls', 'patches', walls[:1], options=[p['name'] for p in info['patches']]),
                F('fraction', 'New first-cell height', 'number', 0.5, unit='of the original height', above=0, max=0.95, help='0.5 halves the first cell; 0.3 leaves 30 % of its height at the wall.'),
                F('times', 'Number of splits', 'int', 1, min=1, max=6)]

    @staticmethod
    def said(a):
        return '%s, %d time%s' % (', '.join(a['patches']), a['times'], '' if a['times'] == 1 else 's')

    @staticmethod
    def run(w, a):
        w.own()
        for _ in range(a['times']):
            w.foam(['refineWallLayer', '(%s)' % ' '.join(a['patches']), num(a['fraction'])])


@step('renumber', 'Renumber the cells', 'Cells', 'Reorders the cells to reduce the matrix bandwidth. The mesh geometry is unchanged; the solver runs slightly faster. The mesher does this automatically; useful for an imported mesh.')
class Renumber(Step):
    @staticmethod
    def run(w, a):
        w.own()
        w.foam(['renumberMesh', '-constant', '-noFields'])


@step('dual', 'Convert to polyhedra', 'Cells', 'Creates the dual mesh: every point becomes a cell. A tetrahedral mesh is reduced to about a fifth of its cells, which are better suited to the flow solver.')
class Dual(Step):
    @staticmethod
    def fields(info):
        return [F('angle', 'Feature angle', 'number', 30.0, unit='degrees', min=0, max=180, help='Boundary edges with a larger angle than this are preserved. Typical: 20 to 45 degrees.'),
                F('concave', 'Split cells at concave edges', 'bool', True, help='A cell at a concave edge is split into several cells so that they remain convex.')]

    @staticmethod
    def said(a):
        return 'edges above %s degrees preserved' % num(a['angle'])

    @staticmethod
    def run(w, a):
        w.own()
        w.foam(['polyDualMesh', num(a['angle'])] + (['-concaveMultiCells'] if a['concave'] else []))


@step('extrude', 'Extrude a patch', 'Cells', 'Extrudes a patch outwards in layers of cells: an outlet extension, a duct upstream of an inlet. The patch moves to the new end; the sides become a new patch.')
class Extrude(Step):
    @staticmethod
    def fields(info):
        names = [p['name'] for p in info['patches'] if p['type'] not in ('empty', 'wedge')]
        lo, hi = info['bounds'] if info.get('bounds') else ([0, 0, 0], [1, 1, 1])
        L = max(b - a for a, b in zip(lo, hi))
        return [F('patch', 'Patch', 'choice', next((n for n in names if re.search('out', n, re.I)), names[0] if names else ''), options=names, pick='patch'),
                F('way', 'Direction', 'choice', 'normal', options=[['normal', 'Normal to each face'], ['direction', 'Specified direction']]),
                F('direction', 'Direction', 'vector', [1.0, 0.0, 0.0], direction=True, when={'way': 'direction'}),
                F('length', 'Extrusion length', 'number', float('%.2g' % (L / 5)), unit='m', above=0),
                F('layers', 'Number of cells', 'int', 10, min=1, max=2000),
                F('ratio', 'Growth ratio', 'number', 1.0, above=0, max=3, help='1: uniform length. 1.1: each cell is 10 % longer than the previous one.'),
                F('keep', 'Result', 'choice', 'add', options=[['add', 'Add the cells to this mesh'], ['only', 'Create a mesh of the new cells only']],
                  help='New cells only: a mesh generated from the faces of the patch, for example a straight duct with the cell distribution of an inlet.')]

    @staticmethod
    def said(a):
        return '%s by %s m in %d cells%s' % (a['patch'], num(a['length']), a['layers'], '' if a['keep'] == 'add' else ', alone')

    @staticmethod
    def run(w, a):
        w.own()
        model = 'linearNormal' if a['way'] == 'normal' else 'linearDirection'
        src = w.dir
        head = 'constructFrom %s;\nsourceCase "%s";\nsourcePatches (%s);\nexposedPatchName %s;\n' % (
            'mesh' if a['keep'] == 'add' else 'patch', src, a['patch'], a['patch'])
        w.dict('extrudeMeshDict', head + 'flipNormals false;\nextrudeModel\n{\n    type %s;\n    nLayers %d;\n    expansionRatio %s;\n%s    thickness %s;\n}\nmergeFaces false;\nmergeTol 0;\n'
               % (model, a['layers'], num(a['ratio']), '    direction %s;\n' % vec(a['direction']) if model == 'linearDirection' else '', num(a['length'])))
        w.foam(['extrudeMesh'])


def same_name_rows(text):
    """'a, b -> c' lines: [(names, new name)]"""
    rows = []
    for line in text.splitlines():
        line = line.split('#')[0].strip()
        if not line:
            continue
        m = re.fullmatch(r'(.+?)\s*(?:->|=|→)\s*(\S+)', line)
        if not m:
            raise StepError('"%s": enter the old names, an arrow and the new name: wall1, wall2 -> body' % line)
        rows.append(([x for x in re.split(r'[\s,]+', m.group(1)) if x], word(m.group(2), 'patch name')))
    return rows


@step('patches', 'Rename and merge patches', 'Patches', 'Renames patches, merges several into one, or changes their type (wall, open boundary, symmetry plane). Useful after an import.')
class Patches(Step):
    @staticmethod
    def fields(info):
        return [F('rows', 'Old names -> new name', 'code', '\n'.join('%s -> %s' % (p['name'], p['name']) for p in info['patches']), rows=min(14, 2 + len(info['patches'])),
                  help='One line per new patch. Several old names, separated by commas, are merged: side1, side2 -> walls. A patch without a line is not changed.'),
                F('walls', 'Walls', 'patches', [p['name'] for p in info['patches'] if p['type'] == 'wall'], optional=True, options=[p['name'] for p in info['patches']],
                  help='Select the (old) patches that are walls. The others are open boundaries (inlet, outlet) unless they are of a special type (symmetry, empty, wedge, cyclic), which stays.')]

    @staticmethod
    def check(info, a):
        have = {p['name'] for p in info['patches']}
        seen = set()
        for olds, new in same_name_rows(a['rows']):
            for o in olds:
                if o not in have:
                    raise StepError('the mesh has no patch "%s"' % o)
                if o in seen:
                    raise StepError('"%s" appears in two lines' % o)
                seen.add(o)

    @staticmethod
    def said(a):
        return '; '.join('%s: %s' % (n, ', '.join(o)) for o, n in same_name_rows(a['rows']) if o != [n])[:200] or 'types only'

    @staticmethod
    def run(w, a):
        w.own()
        old = {p['name']: p['type'] for p in patches_of(w.dir)}
        rows = same_name_rows(a['rows'])
        new_type = {}
        for name, t in old.items():
            new_type[name] = 'wall' if name in a['walls'] else ('patch' if t in ('wall', 'patch') else t)
        joined = [(o, n) for o, n in rows if len(o) > 1]
        if joined:
            text = 'pointSync false;\npatches\n{\n'
            for olds, new in joined:
                text += '    __%s\n    {\n        patchInfo { type %s; }\n        constructFrom patches;\n        patches (%s);\n    }\n' % (new, new_type[olds[0]], ' '.join(olds))
            w.dict('createPatchDict', text + '}\n')
            w.foam(['createPatch'])
        names = {'__' + n: n for _, n in joined}
        names.update({o[0]: n for o, n in rows if len(o) == 1})
        left = [names.get(p['name'], p['name']) for p in patches_of(w.dir) if p['faces'] or p['name'] not in old]
        twice = {n for n in left if left.count(n) > 1}
        if twice:
            raise StepError('two patches would be called %s: enter them in one line to merge them' % ', '.join(sorted(twice)))
        rename_patches(w.dir / 'constant' / 'polyMesh' / 'boundary', names, new_type)


def rename_patches(boundary, names, types):
    """New names and types in a polyMesh/boundary file (text, whatever the format of the mesh)."""
    text = boundary.read_bytes().decode('latin-1')
    at = text.index('(')

    def one(m):
        old = m.group(2).strip('"')
        body = m.group(3)
        if old in types:
            body = re.sub(r'(\btype\s+)\w+(\s*;)', lambda q: q.group(1) + types[old] + q.group(2), body, count=1)
            if types[old] in ('patch', 'wall'):
                body = re.sub(r'\n\s*physicalType[^;]*;', '', body)
                body = re.sub(r'(\binGroups\s+List<word>\s*\d+\()\w+(\)\s*;)', lambda q: q.group(1) + types[old] + q.group(2), body)
        return m.group(1) + names.get(old, old) + '\n    {' + body + '}'
    boundary.write_bytes((text[:at] + re.sub(r'(\n\s*)([^\s{}();]+)\s*\{([^{}]*)\}', one, text[at:])).encode('latin-1'))


@step('autoPatch', 'Split patches at edges', 'Patches', 'Splits the boundary into patches at feature edges: for an imported mesh with a single boundary patch. All patches get new names (auto0, '
                                                        'auto1, ...); rename them afterwards.')
class AutoPatch(Step):
    @staticmethod
    def fields(info):
        return [F('angle', 'Feature angle', 'number', 40.0, unit='degrees', min=1, max=180, help='Typical: 30 to 60 degrees. A lower angle gives more patches.')]

    @staticmethod
    def said(a):
        return 'at edges above %s degrees' % num(a['angle'])

    @staticmethod
    def run(w, a):
        w.own()
        w.foam(['autoPatch', num(a['angle'])])
        drop_empty_patches(w)
        rows = [p for p in patches_of(w.dir) if p['faces']]
        if len(rows) > 200:
            w.note('%d patches: use a larger angle' % len(rows))


@step('zone', 'Make a zone', 'Regions', 'Creates a named cell or face zone: a rotating region, a porous medium, a heat source, a measurement plane.')
class Zone(Step):
    @staticmethod
    def fields(info):
        lo, hi = info['bounds'] if info.get('bounds') else ([0, 0, 0], [1, 1, 1])
        mid = [round((a + b) / 2, 9) for a, b in zip(lo, hi)]
        return [F('name', 'Name', 'name', 'zone1'),
                F('kind', 'Zone type', 'choice', 'cell', options=[['cell', 'Cells in a region'], ['plane', 'Faces on a plane']])] + [
            dict(f, when=dict(f.get('when') or {}, kind='cell')) for f in region_fields(info, 'Region')] + [
            F('point', 'Plane point', 'vector', mid, unit='m', when={'kind': 'plane'}),
            F('normal', 'Plane normal', 'vector', [1.0, 0.0, 0.0], direction=True, when={'kind': 'plane'}),
            F('closest', 'Only the connected part at the point', 'bool', False, when={'kind': 'plane'}, help='If the plane intersects several channels: only the one that contains the point.')]

    @staticmethod
    def check(info, a):
        if a['name'] in (info.get('cellZones') or []) + (info.get('faceZones') or []):
            raise StepError('a zone "%s" exists already' % a['name'])

    @staticmethod
    def said(a):
        return a['name']

    @staticmethod
    def run(w, a):
        w.own()
        if a['kind'] == 'plane':
            make_zone(w, a['name'], plane_zone(a, a['closest']))
            n, what = zone_size(w, a['name'], 'face'), 'faces'
        else:
            make_zone(w, a['name'], 'type set; %s' % a['zone'] if a['where'] == 'zone' else zone_generator(a))
            n, what = zone_size(w, a['name']), 'cells'
        if not n:
            raise StepError('there are no %s at that location' % what)
        w.say('Zone %s: %d %s' % (a['name'], n, what))
        return {'zone': a['name'], what: n}


def plane_zone(a, closest):
    return 'type plane; point %s; normal %s;%s' % (vec(a['point']), vec(a['normal']), ' include closest;' if closest else ' include all;')


@step('baffle', 'Baffle or fan', 'Regions', 'Inserts a zero-thickness wall (baffle) into the finished mesh (a guide vane, a baffle plate), or a fan disc or porous screen with a pressure '
                                               'jump. It follows the cell faces nearest to the specified location: on a mesh that is not aligned with it, the surface is stepped.')
class Baffle(Step):
    @staticmethod
    def fields(info):
        lo, hi = info['bounds'] if info.get('bounds') else ([0, 0, 0], [1, 1, 1])
        mid = [round((a + b) / 2, 9) for a, b in zip(lo, hi)]
        L = max(b - a for a, b in zip(lo, hi))
        opts = [['plane', 'Infinite plane'], ['disc', 'A disc'], ['plate', 'A rectangle'], ['file', 'A surface file']]
        if info.get('faceZones'):
            opts.append(['zone', 'A face zone of the mesh'])
        return [F('kind', 'Type', 'choice', 'wall', options=[['wall', 'Baffle (zero-thickness wall)'], ['jump', 'Fan or porous screen']],
                  help='Fan or porous screen: permeable; its pressure jump is specified on the Simulation page (fan curve or resistance).'),
                F('name', 'Name', 'name', 'baffle'),
                F('where', 'Location', 'choice', 'plane', options=opts),
                F('point', 'Plane point', 'vector', mid, unit='m', when={'where': ['plane', 'disc']}, help='For a disc: its centre.'),
                F('normal', 'Normal', 'vector', [1.0, 0.0, 0.0], direction=True, when={'where': ['plane', 'disc']}, help='For a fan: the flow direction.'),
                F('radius', 'Radius', 'number', float('%.2g' % (L / 10)), unit='m', above=0, when={'where': 'disc'}),
                F('corner', 'Corner point', 'vector', mid, unit='m', when={'where': 'plate'}),
                F('side1', 'First edge vector', 'vector', [0.0, float('%.2g' % (L / 10)), 0.0], unit='m', direction=True, when={'where': 'plate'}),
                F('side2', 'Second edge vector', 'vector', [0.0, 0.0, float('%.2g' % (L / 10))], unit='m', direction=True, when={'where': 'plate'}),
                F('file', 'Surface file', 'file', '', ext=['.stl', '.obj'], when={'where': 'file'}),
                F('zone', 'Face zone', 'choice', (info.get('faceZones') or [''])[0], options=info.get('faceZones') or [], when={'where': 'zone'})]

    @staticmethod
    def said(a):
        return '%s "%s"' % ('baffle' if a['kind'] == 'wall' else 'fan or screen', a['name'])

    @staticmethod
    def check(info, a):
        if a['name'] in [p['name'] for p in info['patches']]:
            raise StepError('a patch "%s" exists already' % a['name'])
        if a['where'] == 'file' and not Path(a['file']).is_file():
            raise StepError('no such file: %s' % a['file'])

    @staticmethod
    def run(w, a):
        w.own()
        zone = a['name'] + 'Faces'
        if a['where'] == 'zone':
            zone = a['zone']
        else:
            if a['where'] == 'plane':
                body = plane_zone(a, False)
            elif a['where'] == 'disc':
                body = 'type surface; surface disk; origin %s; normal %s; radius %s;' % (vec(a['point']), vec(a['normal']), num(a['radius']))
                body += ' ' + 'centre %s;' % vec(a['point'])
            else:
                geo = w.dir / 'constant' / 'geometry'
                geo.mkdir(exist_ok=True)
                if a['where'] == 'file':
                    f = geo / ('baffle' + Path(a['file']).suffix.lower())
                    shutil.copy2(a['file'], f)
                else:
                    c, s, t = a['corner'], a['side1'], a['side2']
                    p = [c, [x + y for x, y in zip(c, s)], [x + y + z for x, y, z in zip(c, s, t)], [x + y for x, y in zip(c, t)]]
                    f = geo / 'baffle.obj'
                    f.write_text(''.join('v %s %s %s\n' % tuple(num(x) for x in q) for q in p) + 'f 1 2 3\nf 1 3 4\n')
                body = 'type surface; surface triSurface; file "%s";' % f.name
            make_zone(w, zone, body)
            n = zone_size(w, zone, 'face')
            if not n:
                raise StepError('no mesh faces at that location')
            w.say('%s: %d faces of the mesh' % (a['name'], n))
        nm = a['name']
        if a['kind'] == 'wall':
            pair = 'owner { name %s; type wall; }\n        neighbour { name %s_back; type wall; }' % (nm, nm)
        else:
            pair = ('owner { name %s; type cyclic; neighbourPatch %s_behind; transformType none; }\n        neighbour { name %s_behind; type cyclic; neighbourPatch %s; transformType none; }'
                    % (nm, nm, nm, nm))
        w.dict('createBafflesDict', 'internalFacesOnly true;\nfields false;\nbaffles\n{\n    %s\n    {\n        type faceZone;\n        zoneName %s;\n        %s\n    }\n}\n' % (nm, zone, pair))
        w.foam(['createBaffles'])
        if a['kind'] == 'wall':
            w.foam(['splitBaffles'])           # the two sides get points of their own, so that every boundary edge has two faces
        got = {p['name']: p['faces'] for p in patches_of(w.dir)}
        if not got.get(nm):
            raise StepError('no faces of the mesh became "%s"' % nm)
        return {'patches': {k: v for k, v in got.items() if k.startswith(nm)}}


@step('merge', 'Add another mesh', 'Regions', 'Adds the mesh of another case to this one and joins the two at their common surface: conformally, or through a non-conformal interface.')
class Merge(Step):
    @staticmethod
    def fields(info):
        names = [p['name'] for p in info['patches']]
        return [F('other', 'Other case', 'case', '', help='A case with a finished mesh. It is copied; the other case is not changed.'),
                F('join', 'Connection', 'choice', 'couple', options=[['couple', 'Non-conformal interface'], ['stitch', 'Conformal (matching faces)'], ['none', 'None (not connected)']]),
                F('mine', 'Patch of this mesh', 'choice', next((n for n in names if re.search('out', n, re.I)), names[0] if names else ''), options=names, when={'join': ['couple', 'stitch']}, pick='patch'),
                F('theirs', 'Patch of the other mesh', 'text', '', when={'join': ['couple', 'stitch']}, optionsFrom='other', help='If both meshes have a patch of this name, the other one is called <name>_2.')]

    @staticmethod
    def check(info, a):
        o = Path(a['other'])
        if not has_mesh(o):
            raise StepError('the other case has no mesh: %s' % o)
        if a['join'] != 'none' and a['theirs'] not in [p['name'] for p in patches_of(o)]:
            raise StepError('the other mesh has no patch "%s"; it has: %s' % (a['theirs'], ', '.join(p['name'] for p in patches_of(o))))

    @staticmethod
    def said(a):
        return '%s%s' % (Path(a['other']).name, {'couple': ', coupled', 'stitch': ', stitched', 'none': ''}[a['join']])

    @staticmethod
    def run(w, a):
        w.own()
        other = Work(w.dir / 'other', w.case, w.build, w.log)
        other.mesh_in = Path(a['other'])
        other.own()
        theirs = a['theirs']
        # patches of the same name and type become one, but not the two that are to be joined, nor two of unlike types
        mine_t = {p['name']: p['type'] for p in patches_of(w.dir)}
        names = {}
        for p in patches_of(other.dir):
            n = p['name']
            if n in mine_t and (mine_t[n] != p['type'] or (a['join'] != 'none' and n in (a['mine'], theirs))):
                names[n] = n + '_2'
        rename_patches(other.dir / 'constant' / 'polyMesh' / 'boundary', names, {})
        theirs = names.get(theirs, theirs)
        w.foam(['mergeMeshes', '-addCases', '("other")'])
        shutil.rmtree(other.dir)
        if a['join'] == 'stitch':
            w.foam(['stitchMesh', '((%s %s))' % (a['mine'], theirs)])
        elif a['join'] == 'couple':
            w.foam(['createNonConformalCouples', a['mine'], theirs])
        drop_empty_patches(w)


def drop_empty_patches(w):
    """Leave patches without faces out of the mesh (what a joined pair leaves behind)."""
    if any(not p['faces'] and p['type'] in ('patch', 'wall') for p in patches_of(w.dir)) and not any('onConformal' in p['type'] for p in patches_of(w.dir)):
        w.dict('createPatchDict', 'pointSync false;\npatches {}\n')
        w.foam(['createPatch'], quiet=True)


@step('keep', 'Keep only a region', 'Regions', 'Reduces the mesh to the cells of a region. The new boundary faces become a separate patch.')
class Keep(Step):
    @staticmethod
    def fields(info):
        return region_fields(info, 'Region to keep', patches=False) + [
            F('patch', 'Name of the new boundary patch', 'name', 'cut'),
            F('cutType', 'Patch type', 'choice', 'patch', options=[['patch', 'Open (inlet, outlet)'], ['wall', 'A wall']])]

    @staticmethod
    def said(a):
        return {'box': 'a box', 'sphere': 'a ball', 'cylinder': 'a cylinder', 'zone': 'zone ' + a['zone']}[a['where']]

    @staticmethod
    def run(w, a):
        w.own()
        zone = a['zone']
        if a['where'] != 'zone':
            zone = 'keepCells'
            make_zone(w, zone, zone_generator(a))
        if not zone_size(w, zone):
            raise StepError('there are no cells in that region')
        w.foam(['subsetMesh', '-cellZone', zone, '-noFields'])
        rename_patches(w.dir / 'constant' / 'polyMesh' / 'boundary', {'oldInternalFaces': a['patch']}, {'oldInternalFaces': a['cutType']})
        drop_empty_patches(w)


@step('split', 'Split into regions', 'Regions', 'Creates a separate mesh region from every cell zone: a solid adjacent to the fluid (conjugate heat transfer), or two immiscible '
                                                'fluids. Where two regions touch, both get a coupled wall.')
class Split(Step):
    @staticmethod
    def fields(info):
        z = info.get('cellZones') or []
        return [F('fluid', 'Fluid region', 'choice', 'rest', options=[['rest', 'Cells outside all zones']] + [[n, 'Zone ' + n] for n in z],
                  help='The fluid remains the main mesh of the case; every other zone becomes a solid region.'),
                F('solids', 'Solid zones', 'patches', z, options=z)]

    @staticmethod
    def check(info, a):
        if not info.get('cellZones'):
            raise StepError('the mesh has no cell zones: create one first ("Make a zone")')
        if a['fluid'] in a['solids']:
            raise StepError('zone %s is selected both as a solid and as the fluid' % a['fluid'])

    @staticmethod
    def said(a):
        return 'solid: ' + ', '.join(a['solids'])

    @staticmethod
    def run(w, a):
        w.own()
        zones = a['solids'] + ([] if a['fluid'] == 'rest' else [a['fluid']])
        fluid = 'fluid' if a['fluid'] == 'rest' else a['fluid']
        w.foam(['splitMeshRegions', '-cellZones', '(%s)' % ' '.join(zones), '-defaultRegion', 'fluid', '-noFields'])
        c = w.dir / 'constant'
        if not (c / fluid / 'polyMesh').is_dir():
            raise StepError('there are no cells left for the fluid')
        # the fluid's mesh is the case's own, as in a case put together for heat transfer (tools/solver/cht.py)
        shutil.rmtree(c / 'polyMesh', ignore_errors=True)
        shutil.move(str(c / fluid / 'polyMesh'), str(c / 'polyMesh'))
        shutil.rmtree(c / fluid, ignore_errors=True)
        got = {}
        for d in [c] + [c / s for s in a['solids']]:
            b = d / 'polyMesh' / 'boundary'
            if not b.exists():
                continue
            text = b.read_bytes().decode('latin-1')
            text = re.sub(r'(neighbourRegion\s+)%s(\s*;)' % re.escape(fluid), r'\1region0\2', text)
            b.write_bytes(text.encode('latin-1'))
            got[d.name if d != c else 'fluid'] = len(re.findall(r'nFaces', text))
        return {'regions': got}


# ------------------------------------------------------------------ meshes from elsewhere

IMPORTS = OrderedDict([
    ('fluent', dict(label='ANSYS Fluent (.msh, .cas)', ext=['.msh', '.cas'], note='ASCII files. 2D and 3D, also with polyhedra. Zone names become patch names.')),
    ('gmsh', dict(label='Gmsh (.msh)', ext=['.msh'], prog='gmshToFoam', note='Save as version 2 ASCII from Gmsh, and give the surfaces physical names: they become the patches.')),
    ('ansys', dict(label='ANSYS Mechanical, ICEM (.ans, .cdb)', ext=['.ans', '.in', '.cdb'], prog='ansysToFoam', scale=True)),
    ('unv', dict(label='I-DEAS universal, Salome (.unv)', ext=['.unv'], prog='ideasUnvToFoam')),
    ('cfx4', dict(label='CFX 4 (.geo)', ext=['.geo', '.geom'], prog='cfx4ToFoam', scale=True)),
    ('star4', dict(label='STAR-CD, pro-STAR 4 (.cel .vrt .bnd)', ext=['.cel', '.vrt', '.bnd'], prog='star4ToFoam', scale=True, prefix=True, note='The three files of one name, in one folder. Select any of them.')),
    ('star3', dict(label='STAR-CD 3 (.cel .vrt .bnd)', ext=['.cel', '.vrt', '.bnd'], prog='star3ToFoam', scale=True, prefix=True, note='The files of one name, in one folder. Choose any of them.')),
    ('gambit', dict(label='Gambit neutral (.neu)', ext=['.neu'], prog='gambitToFoam', scale=True)),
    ('netgen', dict(label='Netgen neutral (.mesh)', ext=['.mesh', '.neutral'], prog='netgenNeutralToFoam')),
    ('tetgen', dict(label='TetGen (.node .ele .face)', ext=['.node', '.ele', '.face'], prog='tetgenToFoam', prefix=True, note='The files of one name, in one folder. Choose any of them.')),
    ('plot3d', dict(label='PLOT3D grid (.x, .xyz, .p3d)', ext=['.x', '.xyz', '.p3d', '.grd', '.fmt'], prog='plot3dToFoam', scale=True, plot3d=True, note='ASCII. The boundary is imported as one patch: split it at its edges afterwards ("Split patches at edges").')),
    ('kiva', dict(label='KIVA (otape17)', ext=[], prog='kivaToFoam')),
    ('dat', dict(label='Tecplot-like points (.dat)', ext=['.dat'], prog='datToFoam')),
    ('mshVki', dict(label='Adventure tetrahedra (.msh)', ext=['.msh'], prog='mshToFoam')),
    ('samm', dict(label='STAR-CD SAMM', ext=[], prog='sammToFoam', scale=True, prefix=True)),
    ('smap', dict(label='SMAP', ext=[], prog='smapToFoam')),
    ('vtk', dict(label='VTK unstructured grid (.vtk)', ext=['.vtk'], prog='vtkUnstructuredToFoam', note='Legacy ASCII .vtk. Only volume meshes of tetrahedra, pyramids, prisms and hexahedra.')),
    ('foam', dict(label='OpenFOAM (a polyMesh folder or a case)', ext=[], note='A case folder, or a folder with points, faces, owner, neighbour and boundary.')),
])
MESH_TYPES = sorted({e for v in IMPORTS.values() for e in v['ext']} | {'.gz'})


def guess_format(file):
    p = Path(file)
    if p.is_dir():
        return 'foam'
    ext = p.suffix.lower()
    if ext == '.msh':
        try:
            with open(p, 'rb') as f:
                head = f.read(400)
        except OSError:
            head = b''
        return 'gmsh' if b'$MeshFormat' in head or b'$NOD' in head or b'$PhysicalNames' in head or b'$Comments' in head else ('fluent' if head.lstrip()[:1] == b'(' else 'mshVki')
    if ext in ('.vrt', '.cel', '.bnd'):
        try:                                               # (version 4 begins with a line that names the file's kind)
            return 'star4' if 'PROSTAR' in p.read_text(errors='replace')[:200].upper() else 'star3'
        except OSError:
            return 'star4'
    for k, v in IMPORTS.items():
        if ext in v['ext']:
            return k
    return ''


@step('import', 'Import a mesh file', 'New mesh', 'Imports the mesh of another program: Fluent, Gmsh, STAR, ANSYS, Salome and others that OpenFOAM can convert.', creates=True)
class Import(Step):
    @staticmethod
    def fields(info):
        return [F('file', 'Mesh file', 'file', '', ext=MESH_TYPES, folderToo=True, help='The format is detected from the file name and its first lines.'),
                F('format', 'Format', 'choice', 'auto', options=[['auto', 'Detect automatically']] + [[k, v['label']] for k, v in IMPORTS.items()]),
                F('scale', 'Scale factor', 'number', 1.0, above=0, help='0.001 for a file in millimetres. OpenFOAM works in metres.'),
                F('flat2d', '2D file: thickness', 'number', None, unit='m', optional=True, above=0, help='Only for a flat (2D) Fluent or PLOT3D file: the depth of the single cell layer. Empty: OpenFOAM\'s default.')]

    @staticmethod
    def check(info, a):
        p = Path(a['file']).expanduser()
        if not p.exists():
            raise StepError('no such file: %s' % a['file'])
        f = a['format'] if a['format'] != 'auto' else guess_format(p)
        if not f:
            raise StepError('the format of %s cannot be detected from its name: select it' % p.name)
        if p.is_dir() and f != 'foam':
            raise StepError('%s is a folder; select the mesh file in it' % p)

    @staticmethod
    def said(a):
        return Path(a['file']).name

    @staticmethod
    def run(w, a):
        import gzip
        p = Path(a['file']).expanduser().resolve()
        fmt = a['format'] if a['format'] != 'auto' else guess_format(p)
        spec = IMPORTS[fmt]
        w.say('Format: %s' % spec['label'])
        done_scale = False
        if fmt == 'foam':
            pm = next((d for d in (p, p / 'polyMesh', p / 'constant' / 'polyMesh') if (d / 'owner').exists() or (d / 'owner.gz').exists()), None)
            if pm is None:
                raise StepError('no OpenFOAM mesh in %s' % p)
            shutil.copytree(pm, w.dir / 'constant' / 'polyMesh', ignore=shutil.ignore_patterns('sets'))
        else:
            # a file name with blanks or odd letters stops some converters: they get a plain copy
            tmp = w.dir / 'import'
            tmp.mkdir(exist_ok=True)
            stem = 'mesh'
            if spec.get('prefix'):
                for f in p.parent.iterdir():
                    if f.is_file() and f.stem == p.stem:
                        shutil.copy2(f, tmp / (stem + f.suffix))
                name = 'import/' + stem
            elif p.suffix.lower() == '.gz':
                with gzip.open(p, 'rb') as i, open(tmp / (stem + Path(p.stem).suffix), 'wb') as o:
                    shutil.copyfileobj(i, o)
                name = 'import/' + stem + Path(p.stem).suffix
            else:
                shutil.copy2(p, tmp / (stem + p.suffix))
                name = 'import/' + stem + p.suffix
            if fmt == 'fluent':
                done_scale = Import.fluent(w, a, name, p)
            elif fmt == 'kiva':
                w.foam(['kivaToFoam', '-file', name])
            else:
                argv = [spec['prog']]
                if spec.get('scale') and (a['scale'] != 1 or fmt == 'star4'):
                    argv += ['-scale', num(a['scale'])]
                    done_scale = True
                if spec.get('plot3d'):
                    argv += ['-noBlank']
                    if a['flat2d']:
                        argv += ['-2D', num(a['flat2d'])]
                w.foam(argv + [name], 'the file could not be read as %s' % spec['label'])
            shutil.rmtree(tmp)
        if a['scale'] != 1 and not done_scale:
            w.foam(['transformPoints', 'scale=(%s %s %s)' % ((num(a['scale']),) * 3)])
        if not has_mesh(w.dir):
            raise StepError('the converter wrote no mesh; see %s' % LOG)
        got = patches_of(w.dir)
        w.say('Patches: ' + ', '.join('%s (%s, %d faces)' % (q['name'], q['type'], q['faces']) for q in got))
        if any(q['name'].startswith('default') and q['faces'] for q in got):
            w.note('some boundary faces have no name in the file: they are in the patch "%s"' % next(q['name'] for q in got if q['name'].startswith('default') and q['faces']))
        return {'format': fmt, 'patches': {q['name']: q['faces'] for q in got}}

    @staticmethod
    def fluent(w, a, name, p):
        with open(w.dir / name, 'rb') as f:
            head = f.read(200000).decode('latin-1')
        if re.search(r'\((?:20|30)\d\d ', head):
            raise StepError('this is a binary Fluent file; write it as ASCII from Fluent (File, Write, Case, without "Write binary files")')
        flat = re.search(r'\(\s*2\s+2\s*\)', head)
        s = ['-scale', num(a['scale'])] if a['scale'] != 1 else []
        if flat:
            w.foam(['fluentMeshToFoam'] + s + (['-2D', num(a['flat2d'])] if a['flat2d'] else []) + ['-writeZones', name], 'the file could not be read as a Fluent mesh')
            return True
        try:
            w.foam(['fluent3DMeshToFoam'] + s + [name], 'the file could not be read as a Fluent mesh')
        except StepError as first:
            w.say('Trying the legacy converter')
            try:
                w.drop()
                w.foam(['fluentMeshToFoam'] + s + ['-writeZones', name])
            except StepError:
                raise first
        return True


def grid_line(text, what):
    """'0 20 1 0.5 (1)' ... : a line of places with the cells between them: x0 n[:growth] x1 n[:growth] x2"""
    t = text.replace(',', ' ').split()
    if len(t) < 3 or len(t) % 2 == 0:
        raise StepError('%s: enter a coordinate, a number of cells, a coordinate, ...: 0 20 1 (growth ratio after a colon: 0 20:1.1 1)' % what)
    try:
        at = [float(x) for x in t[::2]]
        cells = []
        for q in t[1::2]:
            n, _, g = q.partition(':')
            cells.append((int(n), float(g) if g else 1.0))
    except ValueError:
        raise StepError('%s: "%s" cannot be read; enter for example 0 20 1 or 0 20:1.1 1 10 2' % (what, text))
    if any(b <= x for x, b in zip(at, at[1:])):
        raise StepError('%s: the coordinates must increase' % what)
    if any(n < 1 or not g > 0 for n, g in cells):
        raise StepError('%s: every segment needs at least one cell and a growth ratio above 0' % what)
    return at, cells


def block_text(a):
    """The blockMeshDict of a grid of boxes: places and cells along x, y, z, boxes left out, six side names."""
    X, Y, Z = (grid_line(a[k], k) for k in ('x', 'y', 'z'))
    nx, ny, nz = len(X[1]), len(Y[1]), len(Z[1])
    out = set()
    for row in re.findall(r'(\d+)\s+(\d+)\s+(\d+)', a.get('out') or ''):
        i, j, k = (int(q) - 1 for q in row)
        if not (0 <= i < nx and 0 <= j < ny and 0 <= k < nz):
            raise StepError('block %s does not exist: there are %d x %d x %d blocks, counted from 1' % (' '.join(row), nx, ny, nz))
        out.add((i, j, k))
    if len(out) == nx * ny * nz:
        raise StepError('every block is omitted')

    def v(i, j, k):
        return i + (nx + 1) * (j + (ny + 1) * k)
    names = {k: a[k] for k in ('xMin', 'xMax', 'yMin', 'yMax', 'zMin', 'zMax')}
    faces = OrderedDict()
    blocks = []

    def expansion(n, g):
        return g ** (n - 1) if n > 1 else 1.0
    for k in range(nz):
        for j in range(ny):
            for i in range(nx):
                if (i, j, k) in out:
                    continue
                c = (v(i, j, k), v(i + 1, j, k), v(i + 1, j + 1, k), v(i, j + 1, k), v(i, j, k + 1), v(i + 1, j, k + 1), v(i + 1, j + 1, k + 1), v(i, j + 1, k + 1))
                blocks.append('    hex (%s) (%d %d %d) simpleGrading (%s %s %s)' % (' '.join(map(str, c)), X[1][i][0], Y[1][j][0], Z[1][k][0],
                              num(expansion(*X[1][i])), num(expansion(*Y[1][j])), num(expansion(*Z[1][k]))))
                for d, side, q in (((-1, 0, 0), 'xMin', (0, 4, 7, 3)), ((1, 0, 0), 'xMax', (1, 2, 6, 5)), ((0, -1, 0), 'yMin', (0, 1, 5, 4)),
                                   ((0, 1, 0), 'yMax', (3, 7, 6, 2)), ((0, 0, -1), 'zMin', (0, 3, 2, 1)), ((0, 0, 1), 'zMax', (4, 5, 6, 7))):
                    n = (i + d[0], j + d[1], k + d[2])
                    outside = not (0 <= n[0] < nx and 0 <= n[1] < ny and 0 <= n[2] < nz)
                    if outside or n in out:
                        faces.setdefault(names[side] if outside else a['inner'], []).append('(%s)' % ' '.join(str(c[m]) for m in q))
    walls = set(re.split(r'[\s,]+', a.get('wallNames') or ''))
    empties = set(re.split(r'[\s,]+', a.get('emptyNames') or ''))
    text = 'convertToMeters 1;\n\nvertices\n(\n'
    text += ''.join('    (%s %s %s)\n' % (num(x), num(y), num(z)) for z in Z[0] for y in Y[0] for x in X[0])
    text += ');\n\nblocks\n(\n%s\n);\n\nboundary\n(\n' % '\n'.join(blocks)
    for name, fs in faces.items():
        text += '    %s\n    {\n        type %s;\n        faces (%s);\n    }\n' % (word(name, 'patch name'), 'wall' if name in walls else 'empty' if name in empties else 'patch', ' '.join(fs))
    return text + ');\n'


BLOCK_EXAMPLE = '''convertToMeters 1;

vertices
(
    (0 0 0)
    (1 0 0)
    (1 1 0)
    (0 1 0)
    (0 0 0.1)
    (1 0 0.1)
    (1 1 0.1)
    (0 1 0.1)
);

blocks
(
    hex (0 1 2 3 4 5 6 7) (20 20 1) simpleGrading (1 1 1)
);

boundary
(
    lid   { type wall; faces ((3 7 6 2)); }
    walls { type wall; faces ((0 4 7 3) (2 6 5 1) (1 5 4 0)); }
    frontAndBack { type empty; faces ((0 3 2 1) (4 5 6 7)); }
);
'''


@step('blocks', 'Block mesh', 'New mesh', 'Structured mesh of straight blocks (OpenFOAM\'s blockMesh): a box or a grid of blocks from a few values, or a user-defined block description as text.', creates=True)
class Blocks(Step):
    @staticmethod
    def fields(info):
        g = {'how': 'grid'}
        return [F('how', 'Input', 'choice', 'grid', options=[['grid', 'Grid of blocks'], ['text', 'As text (blockMeshDict)']]),
                F('x', 'Along x', 'text', '0 40 1', unit='m', when=g, help='A coordinate, the number of cells to the next coordinate, the next coordinate, and so on: "0 20 1 40 3" is 20 cells from 0 to 1 '
                                                                             'm and 40 from 1 to 3 m. Growth ratio after a colon: "0 20:1.1 1" (each cell 10 % longer than the previous one).'),
                F('y', 'Along y', 'text', '0 40 1', unit='m', when=g),
                F('z', 'Along z', 'text', '0 1 0.1', unit='m', when=g, help='One cell, for a 2D case: give the two z sides a name that is listed under "Empty".'),
                F('out', 'Omitted blocks', 'text', '', when=g, optional=True, help='Indices of blocks without cells, counted from 1 along x, y and z: "1 1 1; 2 1 1". A backward-facing step: x "0 20 1 40 3", y "0 10 0.5 10 1", omitted "1 1 1".')] + [
            F(k, 'Side at ' + t, 'name', d, when=g) for k, t, d in (('xMin', 'lowest x', 'inlet'), ('xMax', 'highest x', 'outlet'), ('yMin', 'lowest y', 'walls'),
                                                                    ('yMax', 'highest y', 'walls'), ('zMin', 'lowest z', 'frontAndBack'), ('zMax', 'highest z', 'frontAndBack'))] + [
            F('inner', 'Sides of omitted blocks', 'name', 'walls', when=g),
            F('wallNames', 'Walls', 'text', 'walls', optional=True, when=g, help='The names above that are walls.'),
            F('emptyNames', 'Empty', 'text', 'frontAndBack', optional=True, when=g, help='The names above that are the two sides of a 2D case (one cell thick).'),
            F('text', 'blockMeshDict', 'code', BLOCK_EXAMPLE, rows=22, when={'how': 'text'}, help='Curved edges, projection onto surfaces and so on: as in the OpenFOAM user guide.')]

    @staticmethod
    def check(info, a):
        if a['how'] == 'grid':
            block_text(a)

    @staticmethod
    def said(a):
        return 'x %s, y %s, z %s' % (a['x'], a['y'], a['z']) if a['how'] == 'grid' else 'user-defined description'

    @staticmethod
    def run(w, a):
        text = block_text(a) if a['how'] == 'grid' else re.sub(r'(?s)^\s*(/\*.*?\*/)?\s*FoamFile\s*\{.*?\}', '', a['text'])
        w.dict('blockMeshDict', text)
        w.foam(['blockMesh'])
        shutil.copy2(w.dir / 'system' / 'blockMeshDict', w.case / 'system' / 'blockMeshDict')


# ------------------------------------------------------------------ what the page asks

def info(case):
    """What the forms of the steps need to know of a mesh."""
    out = {'case': str(case) if case else None, 'patches': [], 'cellZones': [], 'faceZones': [], 'bounds': None, 'flat': [], 'slice': None, 'axis': None}
    if case and has_mesh(case):
        import slices
        out['patches'] = patches_of(case)
        out['cellZones'], out['faceZones'] = zones_of(case), zones_of(case, 'face')
        for k, f in (('bounds', bounds_of), ('flat', flat_patches), ('slice', slices.info), ('axis', axis_patch)):
            try:
                out[k] = f(case)
            except Exception:                        # noqa: BLE001  (a form without a suggestion is better than none)
                pass
    return out


def step_form(case, step_id):
    if step_id not in STEPS:
        raise StepError('no such step: %s' % step_id)
    s = STEPS[step_id]
    i = info(case)
    if not s.creates and not i['patches']:
        raise StepError('this case has no mesh yet')
    return {'id': s.id, 'title': s.title, 'help': s.help, 'group': s.group, 'creates': s.creates, 'fields': s.fields(i), 'mesh': {k: i[k] for k in ('bounds', 'slice')}}


def catalogue():
    return [{'id': s.id, 'title': s.title, 'group': s.group, 'help': s.help, 'creates': s.creates} for s in STEPS.values()]


def state(case):
    """The steps the mesh of this case went through, and what can be undone or opened."""
    r = record(case)
    out = {'steps': [], 'from': None, 'fromExists': False, 'undo': None, 'remake': None, 'inPlace': not has_results(case), 'slice': None, 'error': None}
    if r:
        for s in r['steps']:
            cls = STEPS.get(s['id'])
            try:
                said = cls.said(s['args']) if cls else ''
            except Exception:                        # noqa: BLE001
                said = ''
            out['steps'].append({'id': s['id'], 'title': cls.title if cls else s['id'], 'said': said, 'args': s['args'], 'notes': s.get('notes') or []})
        out['from'] = r.get('from')
        out['fromExists'] = bool(r.get('from')) and (Path(r['from']) / 'system').is_dir()
        out['remake'] = 'mesh' if r.get('base') == 'mesher' else 'steps' if r['steps'] and STEPS.get(r['steps'][0]['id'], Step).creates else None
    kept = kept_meshes(case)
    if kept:
        out['undo'] = json.loads((kept[-1] / 'step.json').read_text()).get('title')
    if has_mesh(case):
        try:
            import slices
            out['slice'] = slices.info(case)
        except Exception:                            # noqa: BLE001
            pass
    f = Path(case) / LOG
    if f.exists():
        m = re.search(r'(?m)^Stopped: (.*)', f.read_text(errors='replace'))
        out['error'] = m.group(1) if m else None
    return out


def kept_meshes(case):
    d = Path(case) / BEFORE
    return sorted((x for x in d.iterdir() if x.is_dir() and x.name.isdigit()), key=lambda x: int(x.name)) if d.is_dir() else []


def prepare(case, step_id, values):
    """The step's values, checked: StepError says what is wrong before anything starts."""
    if step_id not in STEPS:
        raise StepError('no such step: %s' % step_id)
    s = STEPS[step_id]
    i = info(None if s.creates else case)
    if not s.creates and not i['patches']:
        raise StepError('this case has no mesh yet')
    a = read_values(s.fields(i), values)
    s.check(i, a)
    return a


def new_case_beside(src, dst):
    """The set-up of a case (settings, surface, simulation set-up) in a new folder: no mesh, no results."""
    src, dst = Path(src), Path(dst)
    dst.mkdir(parents=True)
    shutil.copytree(src / 'system', dst / 'system')
    for f in ('meshDict.before',):
        (dst / 'system' / f).unlink(missing_ok=True)
    c = src / 'constant'
    if c.is_dir():
        for e in c.iterdir():
            if e.name in ('triSurface', 'geometry') and e.is_dir():
                shutil.copytree(e, dst / 'constant' / e.name)
            elif e.is_file():
                (dst / 'constant').mkdir(exist_ok=True)
                shutil.copy2(e, dst / 'constant' / e.name)
    for g in src.iterdir():
        if g.is_file() and g.suffix.lower() in SURFACES:
            shutil.copy2(g, dst / g.name)
    (dst / (dst.name + '.foam')).touch()


def blank_case(dst, why):
    """A case for a mesh that does not come from the mesher."""
    dst = Path(dst)
    (dst / 'system').mkdir(parents=True)
    (dst / 'constant').mkdir()
    for name, text in (('controlDict', CONTROL), ('fvSchemes', SCHEMES), ('fvSolution', SOLUTION), ('meshDict', NO_MESHER % why)):
        (dst / 'system' / name).write_text(text)
    (dst / (dst.name + '.foam')).touch()


def start(case, build, step_id, values, dst=None, threads=8):
    """Do one step: in a new case dst, or (dst None) in the case itself. case None: a new mesh from a creating step."""
    a = prepare(case, step_id, values)
    s = STEPS[step_id]
    new = {'id': step_id, 'args': a}
    if s.creates:
        if dst is None:
            raise StepError('give the new case a name')
        blank_case(dst, '%s, %s' % (s.title, s.said(a)))
        save_record(dst, {'version': 1, 'base': None, 'from': None, 'steps': [new]})
        return launch(dst, build, {'mode': 'all'}, threads)
    case = Path(case).resolve()
    old = record(case)
    r = {'version': 1, 'base': old['base'] if old else ('mesher' if from_mesher(case) else None),
         'from': old.get('from') if old else str(case), 'steps': (old['steps'] if old else []) + [new]}
    if dst is None:
        if has_results(case):
            raise StepError('this case has results, and they belong to its present mesh: make a new case for the changed mesh')
        return launch(case, build, {'mode': 'step', 'meshFrom': str(case), 'record': r, 'keep': s.title}, threads)
    dst = Path(dst).resolve()
    new_case_beside(case, dst)
    if old:
        r['from'] = str(case)
    if old is None and r['base'] is None:
        text = NO_MESHER % ('from %s' % case)
        (dst / 'system' / 'meshDict').write_text(text)
    save_record(dst, r)
    return launch(dst, build, {'mode': 'step', 'meshFrom': str(case)}, threads)


def rebuild(case, build, threads=8, extended=False):
    """Mesh the case again with its present settings and take the same steps again."""
    r = record(case)
    if not r:
        raise StepError('no mesh steps are recorded for this case')
    if r.get('base') != 'mesher' and not (r['steps'] and STEPS[r['steps'][0]['id']].creates):
        raise StepError('the first mesh of this case came from %s and cannot be generated here: change that case and repeat the steps' % (r.get('from') or 'another case'))
    return launch(case, build, {'mode': 'all'}, threads)


def launch(case, build, job, threads):
    case = Path(case).resolve()
    (case / JOB).write_text(json.dumps(job))
    for f in ('STATUS', 'STOP', '.checking'):
        if f != 'STATUS' or job['mode'] == 'all':
            (case / f).unlink(missing_ok=True)
    out = open(case / 'log.run_mesher', 'w')
    p = subprocess.Popen([sys.executable, '-B', str(Path(__file__).resolve()), '--run', str(case), '--build', str(build), '--threads', str(threads)],
                         stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=True)
    (case / 'run.pid').write_text(str(p.pid))
    return {'case': str(case), 'pid': p.pid}


def undo(case):
    """Put back the mesh from before the last step made in the case itself."""
    case = Path(case)
    kept = kept_meshes(case)
    if not kept:
        raise StepError('there is nothing to undo here')
    if has_results(case):
        raise StepError('this case has results, and they belong to its present mesh: remove them first (Clear, in the Run list), or make a new case')
    d = kept[-1]
    what = json.loads((d / 'step.json').read_text())
    clear_mesh(case)
    for pm in d.glob('constant/**/polyMesh'):
        to = case / pm.relative_to(d)
        to.parent.mkdir(parents=True, exist_ok=True)
        shutil.move(str(pm), str(to))
    for f in VERDICT_FILES:
        if (d / f).exists():
            os.replace(d / f, case / f)
    if what.get('record'):
        save_record(case, what['record'])
    else:
        (case / RECORD).unlink(missing_ok=True)
    shutil.rmtree(d)
    if not kept[:-1]:
        shutil.rmtree(case / BEFORE, ignore_errors=True)
    return {'undone': what.get('title')}


def clear_mesh(case):
    for pm in [case / 'constant' / 'polyMesh', *case.glob('constant/*/polyMesh')]:
        shutil.rmtree(pm, ignore_errors=True)
    for f in VERDICT_FILES:
        (case / f).unlink(missing_ok=True)


# ------------------------------------------------------------------ the job itself

def run_job(case, build, threads):
    case, build = Path(case).resolve(), Path(build).resolve()
    job = json.loads((case / JOB).read_text())
    r = job.get('record') or record(case)
    folder = case / WORK
    shutil.rmtree(folder, ignore_errors=True)
    t0 = time.time()
    with open(case / LOG, 'w') as log:
        w = Work(folder / 'mesh', case, build, log, threads)
        base_status, base_summary = '', {}
        try:
            steps = r['steps']
            if job['mode'] == 'all':
                if r.get('base') == 'mesher':
                    base_status, base_summary = mesh_base(w, case, folder / 'base', threads)
                todo = steps
            else:
                src = Path(job['meshFrom'])
                w.mesh_in = src
                base_status = (src / 'STATUS').read_text().strip() if (src / 'STATUS').exists() else ''
                base_summary = load_json(src / 'run_summary.json')
                todo = steps[-1:]
            for s in todo:
                stop_asked(case)
                cls = STEPS[s['id']]
                w.notes = []
                w.say('\n=== %s: %s' % (cls.title, cls.said(s['args'])))
                s['result'] = cls.run(w, s['args']) or {}
                s['notes'] = w.notes
            w.own()
            if not has_mesh(w.dir):
                raise StepError('no mesh was generated')
            install(case, w, job, r)
        except (StepError, OSError, ValueError, KeyError, IndexError) as e:
            why = str(e) if isinstance(e, StepError) else '%s: %s' % (type(e).__name__, e)
            why = ' '.join(why.split())
            stopped = why.startswith('stopped by the user')
            w.say('\nStopped: ' + why)
            if job['mode'] == 'all' or not (case / 'STATUS').exists():
                (case / 'STATUS').write_text(('STOPPED by the user\n' if stopped else 'ERROR mesh step: %s\n' % why[:300]))
            shutil.rmtree(folder, ignore_errors=True)
            (case / JOB).unlink(missing_ok=True)
            (case / 'STOP').unlink(missing_ok=True)
            return 2
        shutil.rmtree(folder, ignore_errors=True)
        (case / '.checking').touch()
        try:
            w.say('\n=== checkMesh')
            status = check_mesh(case, build, base_status, base_summary, time.time() - t0, r)
            w.say(status)
        finally:
            (case / '.checking').unlink(missing_ok=True)
            (case / JOB).unlink(missing_ok=True)
            (case / 'STOP').unlink(missing_ok=True)
        w.say('Finished in %.1f s' % (time.time() - t0))
    return 0 if status.startswith('PASS') else 1


def stop_asked(case):
    if (Path(case) / 'STOP').exists():
        raise StepError('stopped by the user')


def load_json(f):
    try:
        v = json.loads(Path(f).read_text())
        return v if isinstance(v, dict) else {}
    except (OSError, ValueError):
        return {}


def mesh_base(w, case, base, threads):
    """Mesh the case's surface with its present settings, in a folder of its own; its log is the case's log meanwhile."""
    w.say('=== The mesher: %s' % case)
    new_case_beside(case, base)
    (base / RECORD).unlink(missing_ok=True)
    live = case / 'log.cartesianMesh'
    live.unlink(missing_ok=True)
    live.symlink_to(base / 'log.cartesianMesh')
    p = subprocess.Popen([str(REPO / 'tests' / 'tools' / 'run_mesher.sh'), str(base), str(w.build), str(threads), '240', '30'],
                         stdout=w.log, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL)
    while p.poll() is None:
        if (case / 'STOP').exists():
            (base / 'STOP').touch()
        time.sleep(0.5)
    live.unlink(missing_ok=True)
    if (base / 'log.cartesianMesh').exists():
        shutil.copy2(base / 'log.cartesianMesh', live)
    status = (base / 'STATUS').read_text().strip() if (base / 'STATUS').exists() else 'ERROR the mesher wrote no STATUS'
    w.say('The mesher: ' + status)
    if status.startswith('STOPPED'):
        raise StepError('stopped by the user')
    if not has_mesh(base) or not status.startswith(('PASS', 'FAIL', 'REVIEW')):
        raise StepError('the mesher generated no mesh: ' + status[:200])
    w.mesh_in = base
    return status, load_json(base / 'run_summary.json')


def install(case, w, job, r):
    """The finished mesh into the case; the one from before is kept when a step changed the case itself."""
    if job.get('keep'):
        kept = kept_meshes(case)
        d = case / BEFORE / str(int(kept[-1].name) + 1 if kept else 1)
        d.mkdir(parents=True)
        (d / 'step.json').write_text(json.dumps({'title': job['keep'], 'record': record(case), 'when': time.strftime('%Y-%m-%d %H:%M')}))
        for pm in [case / 'constant' / 'polyMesh', *case.glob('constant/*/polyMesh')]:
            if pm.is_dir():
                to = d / pm.relative_to(case)
                to.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(pm), str(to))
        for f in VERDICT_FILES:
            if (case / f).exists():
                shutil.copy2(case / f, d / f)
        for old in kept[:max(0, len(kept) + 1 - KEEP_BEFORE)]:
            shutil.rmtree(old)
    clear_mesh(case)
    for pm in [w.dir / 'constant' / 'polyMesh', *w.dir.glob('constant/*/polyMesh')]:
        if pm.is_dir():
            to = case / pm.relative_to(w.dir)
            to.parent.mkdir(parents=True, exist_ok=True)
            shutil.move(str(pm), str(to))
    save_record(case, r)


# what the mesher found out about its walls and gaps holds for a mesh made from it as well
CARRIED = ('wallDamagedFaces', 'wallPredictedInvalid', 'wallMissingPatch', 'wallHoles', 'wallUnmeasuredPoints', 'maxAcceptableSkewness', 'sealedGaps', 'sealedPassages',
           'sealedGapList', 'sealedGapArea')


def check_mesh(case, build, base_status='', base_summary=None, seconds=0.0, rec=None):
    """checkMesh and the mesher's verdict for the mesh of a case, as tests/tools/run_mesher.sh gives them. -> the STATUS line."""
    import add_checkmesh
    case, build = Path(case), Path(build)
    base_summary = base_summary or {}
    f = build / 'openfoam_bashrc'
    bashrc = f.read_text().strip() if f.exists() else '/opt/openfoam14/etc/bashrc'
    for name in ('.meshAcceptance.json', 'run_summary.json', 'log.meshFaceTets', 'log.checkMesh', 'log.checkMesh.all'):
        (case / name).unlink(missing_ok=True)
    summary = {k: base_summary[k] for k in CARRIED if k in base_summary}
    summary.update({k: v for k, v in base_summary.items() if k.startswith('snapped')})
    summary['maxAcceptableSkewness'] = min(float(summary.get('maxAcceptableSkewness') or SKEW_LIMIT), 4.0)
    summary['madeBy'] = 'mesh steps'
    if rec:
        summary['meshSteps'] = [{'id': s['id'], 'title': STEPS[s['id']].title, 'said': STEPS[s['id']].said(s['args'])} for s in rec['steps'] if s['id'] in STEPS]
    (case / 'run_summary.json').write_text(json.dumps(summary, indent=1))

    def foam(argv, log):
        with open(case / log, 'w') as o:
            code = subprocess.run(['bash', '-c', '. "$0" >/dev/null 2>&1; export LD_LIBRARY_PATH="$1/lib:$LD_LIBRARY_PATH"; shift; exec "$@"', bashrc, str(build)] + argv,
                                  cwd=str(case), stdout=o, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL).returncode
            if code and log == 'log.checkMesh':
                o.write('checkMesh exited with code %d\n' % code)
        return code
    code = foam(['checkMesh', '-constant', '-writeSurfaces', '-surfaceFormat', 'vtk'], 'log.checkMesh')
    text = (case / 'log.checkMesh').read_text(errors='replace')
    c = add_checkmesh.parse(text)
    cells, skew = c['cells'] or 0, c['maxSkew']
    if code:
        result = 'FAIL(checkMesh-exit-%d)' % code
    elif c['ok']:
        result = 'PASS'
    else:
        result = 'FAIL(%s)' % (c['failedChecks'] or 'incomplete')
    from mesh_verdict import skew_only_failure
    if result == 'PASS' or (result == 'FAIL(1)' and skew_only_failure(text)):
        native = foam([str(build / 'bin' / 'meshFaceTets')], 'log.meshFaceTets')
        v = subprocess.run([sys.executable, '-B', str(REPO / 'tools' / 'summary' / 'mesh_verdict.py'), result, str(cells), str(skew if skew is not None else 'nan'),
                            str(native), '0', 'cartesian2DMesh'], cwd=str(case), stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
        said = v.stdout.strip() if v.returncode == 0 and v.stdout.strip() else 'REVIEW(incomplete)'
        if said == 'REVIEW(boundary-edges)' and only_jump_edges(case):
            said = 'PASS'
        if result == 'PASS':
            result = said
    m = re.search(r'(\d+)(?= highly skew faces)', text)
    status = '%s cells=%d maxSkew=%s skewFaces=%s maxNonOrtho=%s severe70=%d time=%.1f' % (
        result, cells, skew, m.group(1) if m else 0, c['maxNonOrtho'], c['severeNonOrtho'], seconds)
    # the regions beside the main mesh (split into regions): checked too, the worst counts
    for pm in sorted(case.glob('constant/*/polyMesh')):
        region = pm.parent.name
        bad = foam(['checkMesh', '-constant', '-region', region], 'log.checkMesh.' + region)
        q = add_checkmesh.parse((case / ('log.checkMesh.' + region)).read_text(errors='replace'))
        status += ' %s=%d' % (region, q['cells'] or 0)
        if (bad or not q['ok']) and result.startswith('PASS'):
            result = 'FAIL(region-%s)' % region
            status = result + status[4:]
    (case / 'STATUS').write_text(status + '\n')
    if 'layerReport' in base_summary and not base_summary.get('madeBy'):
        subprocess.run([sys.executable, '-B', str(REPO / 'tools' / 'summary' / 'layer_report.py'), '.', '--into', 'run_summary.json'], cwd=str(case),
                       stdout=open(case / 'log.layerReport', 'w'), stderr=subprocess.STDOUT)
    subprocess.run([sys.executable, '-B', str(REPO / 'tools' / 'summary' / 'add_checkmesh.py'), '.'], cwd=str(case), stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    s = load_json(case / 'run_summary.json')
    warnings = [q for q in s.get('warnings') or []]
    if base_status and not base_status.startswith('PASS'):
        warnings.insert(0, {'stage': 'Mesh steps', 'text': 'The source mesh of this mesh had the verdict %s.' % base_status.split()[0]})
    for q in (rec or {}).get('steps', []):
        warnings += [{'stage': STEPS[q['id']].title, 'text': n} for n in q.get('notes') or []]
    s['warnings'] = warnings
    (case / 'run_summary.json').write_text(json.dumps(s, indent=1) + '\n')
    return status


def only_jump_edges(case):
    """The two sides of a fan or screen inside the mesh share their points, so four boundary faces meet along its edges.
    When the check found nothing but such edges, they are written off and the mesh passes."""
    import csv
    pairs = {p['name'] for p in patches_of(case) if p['type'] == 'cyclic'}
    f = case / '.meshAcceptance.json'
    try:
        a = json.loads(f.read_text())
        with open(case / 'boundaryEdgeFailures.csv') as rows:
            for q in csv.DictReader(rows):
                if q['faces'] != '4' or q['balance'] != '0' or not pairs & {q['firstPatch'], q['lastPatch']}:
                    return False
        a['boundaryEdges'] = dict(a['boundaryEdges'], defects=0, shared=0, jumpEdges=a['boundaryEdges']['defects'])
        a['boundaryPoints'] = dict(a['boundaryPoints'], atBadEdges=0)
        if a['boundaryPoints']['defects'] or 'meshFiles' not in a:
            return False
    except (OSError, ValueError, KeyError):
        return False
    a['verdict'] = 'PASS'
    f.write_text(json.dumps(a, allow_nan=False))
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run')
    ap.add_argument('--check')
    ap.add_argument('--build', required=True)
    ap.add_argument('--threads', type=int, default=8)
    a = ap.parse_args()
    if a.check:
        s = check_mesh(Path(a.check).resolve(), Path(a.build).resolve())
        print(s)
        return 0 if s.startswith('PASS') else 1
    return run_job(a.run, a.build, a.threads)


if __name__ == '__main__':
    sys.exit(main())
