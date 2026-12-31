#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Package finished validation runs for publication: a repository tree, one download per case, a manifest.

    tools/validation/package.py --root <results> --out <folder> [options]       build (or rebuild) the package
    tools/validation/package.py verify <zip> --scratch <folder> [--checkmesh]   open a download as a visitor would
    tools/validation/package.py scan <folder>                                   the privacy scan alone

From a results root written by tools/validation/runner.py (<root>/<case>/<variant>/ with result.json, the
OpenFOAM case, the mesh and the last saved time) it writes

    <out>/repo/                       the repository: README.md, COPYING, cases/<case>/ (README.md, definition.py,
                                      images/, reference_data/ when the case has measured data, geometry/,
                                      variants/<variant>/ with the dictionaries, rebuild.sh)
    <out>/downloads/<case>.zip        the finished mesh and results of the chosen variants, ready for ParaView or
                                      the GUI's Results view (<case>-<variant>.zip each when a case would exceed
                                      --split-mb)
    <out>/MANIFEST.md                 every generated file with its size; sha256 of the downloads
    <out>/TODO.md                     what could not be done (pictures, skipped cases)

Which cases: those whose runs are finished. A case is skipped while any of its variant folders has no result.json
or something in it changed in the last --settle-minutes, or, with --finished-markers <dir>, while <dir>/<case>
does not exist (the validation queue's own markers). --cases / --skip narrow the list.

Which variants get a download: per case the best passing variant of each mesher path (snapped, snapped with
layers, snapped with offset layers, offset layers, cut cells, 2D; best = smallest largest error against the reference, as RESULTS.md), plus
the variants a case lists in PUBLISH = [...] in its definition, plus --select <json> ({"case": ["v", ...]} replaces
the choice for that case, {"case": {"add": [...], "drop": [...]}} changes it) and --variant case/variant (replaces).
ERROR and BADMESH variants are never packaged; MISS and INFO variants are in every table, with a download only
when selected.

--standalone <case> writes the tree of one case as a repository of its own (for the big cases).
Every run ends with the privacy scan: a generated text file that holds a local absolute path, a host name or an
e-mail address fails the run (exit status 3). Copied logs and dictionaries are cleaned before the scan.
"""
import argparse
import copy
import datetime
import fnmatch
import getpass
import gzip
import hashlib
import json
import math
import re
import shutil
import socket
import subprocess
import sys
import tempfile
import time
import zipfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
for _sub in ('tools/validation', 'tools/post', 'tools/solver', 'tools/summary', 'tools/schema'):
    sys.path.insert(0, str(REPO / _sub))

TIME_DIR = re.compile(r'^\d+(\.\d+)?([eE][+-]?\d+)?$')
PATHS = ('2D', 'snapped', 'snapped with layers', 'snapped with offset layers', 'offset layers', 'cut cells')
NEVER = ('ERROR', 'BADMESH')

# What a picture shows, per case: the field, the plane (normal, a point on it: None takes the domain's centre
# along that axis), the picture's horizontal direction u, the region of the overview and of the detail with the
# cells drawn (u0 u1 v0 v1 in metres; None: the whole cut / the walls with a margin).
PICTURES = {
    'cylinder_re40': {'field': 'U:x', 'normal': [0, 0, 1], 'point': [0, 0, 0.5137], 'u': [1, 0, 0],
                      'view': [-2.0, 6.0, -2.0, 2.0], 'detail': [-0.64, -0.34, -0.15, 0.15]},
    'cylinder_re100': {'field': 'U:x', 'normal': [0, 0, 1], 'point': [0, 0, 0.5137], 'u': [1, 0, 0],
                       'view': [-2.0, 8.0, -2.5, 2.5], 'detail': [-0.75, 0.75, -0.6, 0.6]},
    'flat_plate': {'field': 'U', 'normal': [0, 0, 1], 'point': [0, 0, 0.0411], 'u': [1, 0, 0],
                   'view': [-0.1, 1.2, 0.0, 0.2], 'detail': [0.74, 0.86, 0.0, 0.03]},
    'pipe_laminar': {'field': 'U', 'normal': [1, 0, 0], 'point': [0.35, 0, 0], 'u': [0, 1, 0],
                     'view': [-0.0105, 0.0105, -0.0105, 0.0105], 'detail': [0.004, 0.0103, -0.002, 0.004]},
    'pipe_turbulent': {'field': 'U', 'normal': [1, 0, 0], 'point': [None, 0, 0], 'u': [0, 1, 0]},
    'nozzle_shock': {'field': 'Ma', 'normal': [0, 0, 1], 'point': [0, 0, 0.0013], 'u': [1, 0, 0],
                     'view': [-0.4, 0.8, -0.18, 0.18], 'detail': [-0.06, 0.06, 0.06, 0.13]},
    'nozzle_subsonic': {'field': 'Ma', 'normal': [0, 0, 1], 'point': [0, 0, 0.0013], 'u': [1, 0, 0],
                        'view': [-0.4, 0.8, -0.18, 0.18], 'detail': [-0.06, 0.06, 0.06, 0.13]},
    'ramp_mach2': {'field': 'Ma', 'normal': [0, 0, 1], 'point': [0, 0, None], 'u': [1, 0, 0],
                   'view': [0.0, 3.0, 0.0, 2.0], 'detail': [0.85, 1.25, 0.0, 0.2]},
    'sphere_mach3': {'field': 'Ma', 'normal': [0, 0, 1], 'point': [0, 0, 0.0071], 'u': [1, 0, 0],
                     'view': [-1.5, 1.5, 0.0, 2.0], 'detail': [-0.75, -0.3, 0.0, 0.3]},
    'sphere_re100': {'field': 'U:x', 'normal': [0, 0, 1], 'point': [0, 0, 0.0071], 'u': [1, 0, 0],
                     'view': [-1.5, 3.0, -1.5, 1.5], 'detail': [-0.65, 0.2, 0.0, 0.6]},
    'naca0012_sweep': {'field': 'p', 'normal': [0, 0, 1], 'point': [0, 0, None], 'u': [1, 0, 0]},
    'naca0012_re1000': {'field': 'U', 'normal': [0, 0, 1], 'point': [0, 0, None], 'u': [1, 0, 0]},
}
FIELD_NAMES = {'U': 'Velocity magnitude', 'U:x': 'Velocity along the flow (x)', 'Ma': 'Mach number', 'p': 'Pressure',
               'T': 'Temperature'}

# a mesh-only controlDict (the one the runner meshes with)
MESH_CONTROL = '''FoamFile { format ascii; class dictionary; object controlDict; }
application cartesianMesh; startFrom latestTime; startTime 0; stopAt endTime; endTime 1;
deltaT 1; writeControl timeStep; writeInterval 1; writeFormat ascii; writePrecision 8;
writeCompression off; timeFormat general; timePrecision 8; runTimeModifiable true;
'''


# -------------------------------------------------------------------- the cases --
def runner():
    import runner as R          # imported late: it imports VTK and the solver setup
    return R


CASES_DIR = [REPO / 'tests' / 'validation' / 'cases']      # --cases-dir changes it (the tests use made-up cases)


def load_case(name):
    import importlib.util
    runner()                    # the case modules import geom from tools/validation
    spec = importlib.util.spec_from_file_location('vcase_' + name, CASES_DIR[0] / (name + '.py'))
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def merge(a, b):
    out = copy.deepcopy(a)
    for k, v in (b or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def mesher_path(mod, variant):
    """The mesher path of a variant, from its definition: 2D, snapped, snapped with layers, snapped with
    offset layers (cutCell/enabled given as no), offset layers (on cut cells), cut cells."""
    if variant.get('twoD'):
        return '2D'
    md = merge(getattr(mod, 'BASE_MESH', {}), variant.get('mesh', {}))
    if (md.get('cutCell') or {}).get('enabled'):
        return 'cut cells'
    bl = md.get('boundaryLayers') or {}
    layers = [p.get('nLayers', 0) for p in (bl.get('patchBoundaryLayers') or {}).values()] + [bl.get('nLayers', 0)]
    if max(layers + [0]) <= 0:
        return 'snapped'
    if bl.get('boundaryLayerArchitecture') != 'offsetLayers':
        return 'snapped with layers'
    return 'offset layers' if (md.get('cutCell') or {}).get('enabled') is None else 'snapped with offset layers'


def worst_error(r):
    errs = [abs(c['error']) for c in r.get('comparison') or [] if c.get('error') is not None]
    return max(errs) if errs else math.inf


def case_state(root, name, markers, settle_minutes, mod):
    """None when the case's runs are finished, else why it is skipped."""
    d = Path(root) / name
    if markers is not None and not (Path(markers) / name).exists():
        return 'still queued or running (no finished marker in the queue\'s marker folder)'
    defined = {v['name'] for v in mod.VARIANTS}
    for v in d.iterdir():
        if v.is_dir() and v.name in defined and not (v / 'result.json').exists():
            return 'variant %s is being written (no result.json yet)' % v.name
    newest = 0.0
    for p in d.rglob('*'):
        try:
            newest = max(newest, p.stat().st_mtime)
        except OSError:
            pass
    if settle_minutes and time.time() - newest < settle_minutes * 60:
        return 'files changed %.0f minutes ago (under --settle-minutes %g)' % ((time.time() - newest) / 60, settle_minutes)
    if not any((d / v / 'result.json').exists() for v in defined):
        return 'no results'
    return None


def load_rows(root, name, mod):
    """The saved results of the variants the case defines, as the case defines them now (runner.as_defined)."""
    R = runner()
    rows = []
    for v in mod.VARIANTS:
        f = Path(root) / name / v['name'] / 'result.json'
        if not f.exists():
            continue
        r = R.as_defined(mod, v, json.loads(f.read_text()))
        r = dict(r, variant=v['name'], path=mesher_path(mod, v), folder=str(f.parent), definition=v)
        rows.append(r)
    return rows


def default_choice(mod, rows):
    """Best PASS of each mesher path (fewest cells on a tie), plus the case's PUBLISH list."""
    out = []
    for path in PATHS:
        cands = [r for r in rows if r['path'] == path and r.get('status') == 'PASS']
        if cands:
            best = min(cands, key=lambda r: (worst_error(r), r.get('cells') or 0))
            out.append(best['variant'])
    for v in getattr(mod, 'PUBLISH', []) or []:
        if v not in out:
            out.append(v)
    return out


def choose(name, mod, rows, selection, explicit):
    chosen = default_choice(mod, rows)
    why = {v: 'best passing variant of its mesher path' for v in chosen}
    for v in getattr(mod, 'PUBLISH', []) or []:
        why[v] = 'singled out by the case (PUBLISH)'
    sel = selection.get(name)
    if isinstance(sel, list):
        chosen, why = list(sel), {v: 'selected (selection file)' for v in sel}
    elif isinstance(sel, dict):
        for v in sel.get('add', []):
            if v not in chosen:
                chosen.append(v)
                why[v] = 'selected (selection file)'
        chosen = [v for v in chosen if v not in sel.get('drop', [])]
    if explicit.get(name):
        chosen, why = list(explicit[name]), {v: 'selected (command line)' for v in explicit[name]}
    by = {r['variant']: r for r in rows}
    out, notes = [], []
    for v in chosen:
        r = by.get(v)
        if r is None:
            notes.append('%s/%s: selected but has no saved result; not packaged' % (name, v))
        elif r.get('status') in NEVER:
            notes.append('%s/%s: status %s is never packaged' % (name, v, r.get('status')))
        else:
            out.append(v)
    return out, why, notes


# ------------------------------------------------------------------ privacy --
class Cleaner:
    """Replaces local absolute paths, the host name and the user's home in copied text."""

    def __init__(self, extra_paths=()):
        self.host = socket.gethostname()
        self.home = str(Path.home())
        lits = [str(Path(p).resolve()) for p in extra_paths if p] + [str(REPO)]
        self.lits = sorted(set(lits), key=len, reverse=True)

    def text(self, s, here=None):
        if here:
            s = s.replace(str(here), '.')
        # the add-on libraries of the solver setup: by name (found through LD_LIBRARY_PATH; see rebuild.sh)
        s = re.sub(r'"[^"\s]*/lib-of\$WM_PROJECT_VERSION/(lib\w+\.so)"', r'"\1"', s)
        s = re.sub(r'(Exec\s*:\s*)\S*/(\w+)', r'\1\2', s)
        s = re.sub(r'(Command being timed:\s*")\S*/(\w+)', r'\1\2', s)
        s = re.sub(r'(Host\s*:\s*)"[^"]*"', r'\1"<host>"', s)
        for lit in self.lits:
            s = s.replace(lit, '<local>')
        if self.host and len(self.host) > 2:
            s = s.replace(self.host, '<host>')
        s = re.sub(r'(?<![\w<.])(?:/root|/home/[^/\s"\']+|/mnt/[a-z]|/tmp|/Users/[^/\s"\']+)(?=[/\s"\';,)]|$)[^\s"\';,)]*', '<local>', s)  # privacy-scan: allow
        s = re.sub(r'[A-Za-z]:\\\\?Users\\\\?[^\s"\']*', '<local>', s)  # privacy-scan: allow
        return s


def scan_patterns():
    host = socket.gethostname()
    pats = [('local path', re.compile(rb'(?<![\w<])(/root/|/home/|/mnt/[a-z]/|/tmp/|/Users/)')),  # privacy-scan: allow
            ('Windows user path', re.compile(rb'[A-Za-z]:\\\\?Users\\\\?', re.I)),  # privacy-scan: allow
            ('WSL path', re.compile(rb'\\\\wsl(\$|\.localhost)', re.I)),
            ('host name', re.compile(rb'DESKTOP-[A-Z0-9]{5,}|LAPTOP-[A-Z0-9]{5,}')),  # privacy-scan: allow
            ('host line', re.compile(rb'Host\s*:\s*"(?!<host>)[^"]+"'))]
    if host and len(host) > 2:
        pats.append(('host name', re.compile(re.escape(host.encode()))))
    user = getpass.getuser()
    if user and len(user) > 3 and user.lower() not in ('root', 'user', 'admin', 'ubuntu', 'runner'):
        pats.append(('user name', re.compile(rb'\b' + re.escape(user.encode()) + rb'\b')))
    email = re.compile(rb'[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+(\.[A-Za-z0-9-]+)*\.[A-Za-z]{2,}')
    return pats, email


def is_text(data):
    """Plain text: no NUL byte near the start and not an OpenFOAM file written in binary (whose numbers can be
    free of NUL bytes for a long way: a nearly uniform temperature field)."""
    head = data[:4096]
    return b'\0' not in data[:8192] and not re.search(rb'format\s+binary\s*;', head)


# A line of a text file that holds this marker is left out of the scan: the scanner's own patterns and the
# made-up leaks its tests plant. Every such line is visible in the source (grep for the marker).
ALLOW_MARK = b'privacy-scan: ' + b'allow'


def scan_bytes(label, data, pats, email, hits, literals=(), allowed_emails=()):
    text = is_text(data)
    if text:
        if ALLOW_MARK in data:
            data = b'\n'.join(l for l in data.split(b'\n') if ALLOW_MARK not in l)
        probe = data
    else:                                           # binary files: only the text header (an OpenFOAM file's FoamFile)
        probe = data[:4096]
        k = probe.find(b'internalField')
        probe = probe[:k] if k > 0 else probe
    for what, rx in pats:
        m = rx.search(probe)
        if m:
            hits.append('%s: %s %r' % (label, what, probe[max(0, m.start() - 20):m.end() + 30][:90]))
    for lit in literals:
        if lit and lit.encode() in probe:
            hits.append('%s: local folder name %r' % (label, lit))
    if text:
        allowed = {a.lower().encode() if isinstance(a, str) else a.lower() for a in allowed_emails}
        for m in email.finditer(data):
            if m.group(0).lower() not in allowed:
                hits.append('%s: e-mail address %r' % (label, m.group(0)[:60]))


def scan(folder, literals=(), allowed_emails=(), extra_patterns=()):
    """Every file below folder (and every member of every zip): local paths, host names, e-mail addresses.
    allowed_emails: addresses that may appear (the release export allows the original author's address in the
    copyright headers); extra_patterns: more (name, bytes regex) pairs to look for."""
    pats, email = scan_patterns()
    pats = pats + list(extra_patterns)
    hits = []
    folder = Path(folder)
    for p in sorted(folder.rglob('*')):
        if not p.is_file():
            continue
        rel = p.relative_to(folder)
        if p.suffix == '.zip':
            with zipfile.ZipFile(p) as z:
                for info in z.infolist():
                    if not info.is_dir():
                        scan_bytes('%s:%s' % (rel, info.filename), z.read(info), pats, email, hits, literals, allowed_emails)
        elif p.suffix == '.png':
            continue
        else:
            scan_bytes(str(rel), p.read_bytes(), pats, email, hits, literals, allowed_emails)
    return hits


# ------------------------------------------------------------------ copying --
def copy_clean(src, dst, cleaner, here=None):
    """Copy one file; a text file is cleaned of local paths and host names on the way."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    data = src.read_bytes()
    if is_text(data) and len(data) < 50_000_000:
        try:
            s = data.decode('utf-8')
        except UnicodeDecodeError:
            s = None
        if s is not None:
            dst.write_text(cleaner.text(s, here))
            return
    dst.write_bytes(data)


def clean_json(src, dst, cleaner, here, drop=()):
    d = json.loads(src.read_text())
    for k in drop:
        d.pop(k, None)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(cleaner.text(json.dumps(d, indent=1), here))


def log_head_tail(src, dst, cleaner, here, limit=1_000_000, head=150, tail=400):
    """A solver log as it is when small, else its first and last lines (the setup and the end of the run)."""
    lines = src.read_text(errors='replace').splitlines(True)
    if src.stat().st_size > limit and len(lines) > head + tail:
        cut = len(lines) - head - tail
        lines = lines[:head] + ['\n... %d lines of iterations left out (the run\'s first %d and last %d lines are kept) ...\n\n'
                                % (cut, head, tail)] + lines[-tail:]
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text(cleaner.text(''.join(lines), here))


DICTS = ('system', 'constant', '0')


def copy_dictionaries(src, dst, cleaner):
    """The small files that define a variant: system/, constant/ without the mesh and geometry, 0/."""
    for top in DICTS:
        base = src / top
        if not base.is_dir():
            continue
        for p in sorted(base.rglob('*')):
            if not p.is_file():
                continue
            rel = p.relative_to(src)
            if rel.parts[:2] == ('constant', 'polyMesh') or p.name == 'geometry.fms' or p.suffix in ('.vtk', '.vtp'):
                continue
            copy_clean(p, dst / rel, cleaner, src)


def stage_variant(src, dst, r, cleaner):
    """The download of one variant: the case with the mesh and the final time, cleaned and trimmed."""
    if dst.exists():
        shutil.rmtree(dst)
    dst.mkdir(parents=True)
    copy_dictionaries(src, dst, cleaner)
    pm = src / 'constant' / 'polyMesh'
    # the mesh and the fields are copied as they are (the privacy scan reads their headers afterwards)
    for p in sorted(pm.rglob('*')):
        if p.is_file() and p.name not in ('cellProc',):
            (dst / p.relative_to(src)).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(p, dst / p.relative_to(src))
    if (src / 'constant' / 'geometry.fms').exists():
        copy_clean(src / 'constant' / 'geometry.fms', dst / 'constant' / 'geometry.fms', cleaner, src)
    t = str(r.get('time') or '')
    if t and (src / t).is_dir():
        for p in sorted((src / t).rglob('*')):
            if p.is_file():
                (dst / p.relative_to(src)).parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(p, dst / p.relative_to(src))
    for p in sorted((src / 'postProcessing').rglob('*')) if (src / 'postProcessing').is_dir() else []:
        rel = p.relative_to(src)
        if p.is_file() and p.stat().st_size < 5_000_000 and 'checkMesh' not in rel.parts and p.suffix not in ('.vtk', '.vtp'):
            copy_clean(p, dst / rel, cleaner, src)
    for name in ('STATUS', 'log.cartesianMesh', 'log.checkMesh', 'log.layerReport', 'log.potentialFoam'):
        if (src / name).is_file():
            copy_clean(src / name, dst / name, cleaner, src)
    if (src / 'log.foamRun').is_file():
        log_head_tail(src / 'log.foamRun', dst / 'log.foamRun', cleaner, src)
    if (src / 'run_summary.json').is_file():
        clean_json(src / 'run_summary.json', dst / 'run_summary.json', cleaner, src, drop=('case',))
    clean_json(src / 'result.json', dst / 'result.json', cleaner, src, drop=('trace',))
    (dst / (dst.name + '.foam')).write_text('')
    return dst


def tree_size(d):
    return sum(p.stat().st_size for p in Path(d).rglob('*') if p.is_file())


def packaged_size(src, r):
    """Bytes a variant's download holds before compression (the mesh, the final time, the small files)."""
    n = tree_size(src / 'constant') + tree_size(src / 'system') + tree_size(src / '0')
    t = str(r.get('time') or '')
    if t and (src / t).is_dir():
        n += tree_size(src / t)
    return n + min((src / 'log.foamRun').stat().st_size if (src / 'log.foamRun').exists() else 0, 1_000_000)


def write_zip(zpath, members):
    """members: [(folder on disk, name inside the zip)]; the files in a fixed order, deflated."""
    zpath.parent.mkdir(parents=True, exist_ok=True)
    tmp = zpath.with_suffix('.zip.part')
    with zipfile.ZipFile(tmp, 'w', zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as z:
        for folder, arc in members:
            folder = Path(folder)
            if folder.is_file():
                z.write(folder, arc)
                continue
            for p in sorted(folder.rglob('*')):
                if p.is_file():
                    z.write(p, str(Path(arc) / p.relative_to(folder)))
    tmp.replace(zpath)


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def mb(n):
    return '%.1f MB' % (n / 1e6) if n < 1e9 else '%.2f GB' % (n / 1e9)


# ----------------------------------------------------------------- pictures --
def _plane_basis(spec):
    import numpy as np
    n = np.asarray(spec.get('normal', [0, 0, 1]), float)
    n /= np.linalg.norm(n)
    u = np.asarray(spec.get('u', [1, 0, 0]), float)
    u -= (u @ n) * n
    u /= np.linalg.norm(u)
    return n, u, np.cross(n, u)


def default_spec(case_name, data, model):
    spec = dict(PICTURES.get(case_name, {}))
    import numpy as np
    b = np.array(data.grid.GetBounds()).reshape(3, 2)
    if 'normal' not in spec:
        ext = b[:, 1] - b[:, 0]
        k = int(np.argmin(ext)) if ext.min() < 0.3 * sorted(ext)[1] else 2
        spec['normal'] = [1.0 if i == k else 0.0 for i in range(3)]
        spec['u'] = [1.0 if i == (0 if k != 0 else 1) else 0.0 for i in range(3)]
    if 'field' not in spec:
        flow = ((model or {}).get('physics') or {}).get('flow')
        spec['field'] = 'Ma' if flow in ('compressible', 'supersonic') else 'U'
    point = list(spec.get('point') or [None, None, None])
    centre = b.mean(axis=1)
    # a point left open: the domain's centre, a little off it so the plane does not run along cell faces
    spec['origin'] = [centre[i] + 0.0137 * (b[i, 1] - b[i, 0]) if point[i] is None else point[i] for i in range(3)]
    return spec


def field_picture(case_dir, out_png, case_name, title):
    """Two panels: the field on the plane, and a detail with the cells drawn. Returns a caption, or raises."""
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.tri import Triangulation
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    import fields as FIELDS
    import setup as SETUP
    from layer_report import Mesh
    from mesh_slice import cut_polys

    case_dir = Path(case_dir)
    r = json.loads((case_dir / 'result.json').read_text())
    t = str(r['time'])
    model = SETUP.load(case_dir)
    data = FIELDS.Data(case_dir, t)
    phys = FIELDS.Physics(model, case_dir)
    spec = default_spec(case_name, data, model)
    n, u, v = _plane_basis(spec)
    o = np.asarray(spec['origin'], float)
    cut = vtk.vtkCutter()
    cut.SetInputData(data.grid)
    cut.SetCutFunction(FIELDS.plane_of(o, n))
    cut.Update()
    tri = vtk.vtkTriangleFilter()
    tri.SetInputData(cut.GetOutput())
    tri.Update()
    pd = tri.GetOutput()
    if pd.GetNumberOfCells() == 0:
        raise RuntimeError('the plane misses the mesh')
    P = vtk_to_numpy(pd.GetPoints().GetData()).astype(float)
    T = vtk_to_numpy(pd.GetPolys().GetData()).reshape(-1, 4)[:, 1:]
    fid = spec['field']
    vp = FIELDS.values(pd.GetPointData(), fid, phys)
    vc = FIELDS.values(pd.GetCellData(), fid, phys)
    U, V = P @ u, P @ v
    trig = Triangulation(U, V, T)
    full = [U.min(), U.max(), V.min(), V.max()]
    view = spec.get('view') or full
    # the detail: the walls with a margin, unless the case gives it
    m = Mesh(str(case_dir))
    walls = [q for q in m.patches if q['type'] == 'wall']
    if spec.get('detail'):
        det = spec['detail']
    else:
        idx = np.concatenate([np.arange(q['start'], q['start'] + q['n']) for q in walls]) if walls else np.arange(m.nFaces)
        c = m.fCentre[idx]
        cu, cv = c @ u, c @ v
        pad = 0.3 * max(cu.max() - cu.min(), cv.max() - cv.min(), 1e-9)
        det = [cu.min() - pad, cu.max() + pad, cv.min() - pad, cv.max() + pad]
    du, dv = det[1] - det[0], det[3] - det[2]
    size = max(du, dv)
    fc = m.fCentre
    near = ((np.abs((fc - o) @ n) < size) & (fc @ u > det[0] - 0.3 * size) & (fc @ u < det[1] + 0.3 * size)
            & (fc @ v > det[2] - 0.3 * size) & (fc @ v < det[3] + 0.3 * size))
    wall = np.zeros(m.nFaces, bool)
    for q in walls:
        wall[q['start']:q['start'] + q['n']] = True
    ids = np.where(near)[0]
    box = [det[0] - (o @ u), det[1] - (o @ u), det[2] - (o @ v), det[3] - (o @ v)]
    inner = cut_polys(m.P, [m.face_points(f) for f in ids if not wall[f]], o, n, u, v, box)
    wsegs = cut_polys(m.P, [m.face_points(f) for f in ids if wall[f]], o, n, u, v, box)
    shift = np.array([o @ u, o @ v])
    inner = [(np.add(a, shift), np.add(b, shift)) for a, b in inner]
    wsegs = [(np.add(a, shift), np.add(b, shift)) for a, b in wsegs]

    sel = (U >= view[0]) & (U <= view[1]) & (V >= view[2]) & (V <= view[3])
    lo, hi = (np.nanpercentile(vp[sel], [0.5, 99.5]) if sel.any() else (np.nanmin(vp), np.nanmax(vp)))
    if fid == 'U:x':
        hi = max(hi, -lo) if lo < 0 else hi
    label = FIELD_NAMES.get(fid, fid)
    unit = {'Ma': '-', 'U': 'm/s', 'U:x': 'm/s', 'p': 'Pa', 'T': 'K'}.get(fid, '')
    aspect = (view[1] - view[0]) / max(view[3] - view[2], 1e-12)
    w1 = min(max(aspect, 0.8), 3.2)
    fig, axs = plt.subplots(1, 2, figsize=(3.6 * w1 + 5.0, 4.4), gridspec_kw={'width_ratios': [w1, 1.15]},
                            constrained_layout=True)
    a = axs[0]
    pc = a.tripcolor(trig, vp, shading='gouraud', cmap='viridis', vmin=lo, vmax=hi, rasterized=True)
    if fid == 'U:x' and lo < 0:
        a.tricontour(trig, vp, levels=[0.0], colors='white', linewidths=0.8)
    a.set_xlim(view[0], view[1])
    a.set_ylim(view[2], view[3])
    a.set_aspect('equal')
    a.add_patch(plt.Rectangle((det[0], det[2]), du, dv, fill=False, ec='white', lw=1.0, ls='--'))
    a.set_title('%s%s; dashed: detail' % (label, ' (white: zero)' if fid == 'U:x' and lo < 0 else ''), fontsize=9)
    a.set_xlabel('%s (m)' % 'xyz'[int(np.argmax(np.abs(u)))], fontsize=8)
    a.set_ylabel('%s (m)' % 'xyz'[int(np.argmax(np.abs(v)))], fontsize=8)
    b = axs[1]
    b.tripcolor(trig, facecolors=vc, cmap='viridis', vmin=lo, vmax=hi, rasterized=True)
    b.add_collection(LineCollection(inner, colors='0.15', linewidths=0.35))
    b.add_collection(LineCollection(wsegs, colors='#d03b3b', linewidths=1.3))
    b.set_xlim(det[0], det[1])
    b.set_ylim(det[2], det[3])
    b.set_aspect('equal')
    b.set_title('detail: cells cut by the plane; red: wall', fontsize=9)
    b.set_xlabel(a.get_xlabel(), fontsize=8)
    for ax_ in axs:
        ax_.tick_params(labelsize=7)
    fig.colorbar(pc, ax=list(axs), shrink=0.85, label='%s (%s)' % (label, unit))
    fig.suptitle(title, fontsize=9)
    fig.savefig(out_png, dpi=110)
    plt.close(fig)
    axis = 'xyz'[int(np.argmax(np.abs(n)))]
    return '%s on the plane %s = %.4g m, final saved time %s; right: detail with the cells.' % (label, axis, o @ n, t), data.grid.GetNumberOfCells()


STATUS_STYLE = {'PASS': ('#0ca30c', 'o', 'within the tolerance'), 'MISS': ('#d03b3b', 'X', 'outside the tolerance'),
                'INFO': ('#7a7a74', 'D', 'run without a verdict (INFO)')}


def comparison_chart(mod, rows, chosen, out_png):
    """Each compared quantity: every variant's deviation from the reference (%), with the tolerance band."""
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    exp = dict(getattr(mod, 'EXPECTED', {}))
    shown = [r for r in rows if r.get('comparison')]
    if not shown or not exp:
        return False
    qs = list(exp.keys())
    names = [r['variant'] for r in shown]
    fig, axs = plt.subplots(1, len(qs), figsize=(3.4 * len(qs) + 1.8, 0.3 * len(names) + 1.7), sharey=True, squeeze=False)
    y = np.arange(len(names))[::-1]
    for k, q in enumerate(qs):
        a = axs[0][k]
        ref, tol, unit = exp[q]
        a.axvspan(-100 * tol, 100 * tol, color='#e1e0d9', zorder=0)
        a.axvline(0.0, color='#5e5d59', lw=1.0, zorder=1)
        for i, r in zip(y, shown):
            c = {c['quantity']: c for c in r['comparison']}.get(q) or {}
            if c.get('error') is None:
                continue
            key = 'INFO' if r.get('status') == 'INFO' else ('PASS' if c.get('ok') else 'MISS')
            col, mk, _ = STATUS_STYLE[key]
            a.scatter([100 * c['error']], [i], s=46, c=col, marker=mk, zorder=3, edgecolors='white', linewidths=0.8)
        lim = max([100 * tol * 1.6] + [abs(100 * c['error']) * 1.1 for r in shown for c in r['comparison']
                                       if c['quantity'] == q and c.get('error') is not None and math.isfinite(c['error'])])
        a.set_xlim(-lim, lim)
        a.set_xlabel('deviation from the reference (%)', fontsize=8)
        a.set_title('%s: reference %s %s\ntolerance +-%g %% (grey)' % (q, runner().fmtv(ref) if ref is not None else '-',
                                                                     '' if unit == '-' else unit, 100 * tol), fontsize=9)
        a.grid(axis='x', color='#e1e0d9', lw=0.6)
        a.tick_params(labelsize=8)
        for sp in ('top', 'right'):
            a.spines[sp].set_visible(False)
    axs[0][0].set_yticks(y)
    axs[0][0].set_yticklabels([('%s [download]' % nm) if nm in chosen else nm for nm in names], fontsize=8)
    handles = [plt.Line2D([], [], ls='', marker=mk, color=col, markersize=7, label=lab) for col, mk, lab in STATUS_STYLE.values()]
    fig.legend(handles=handles, loc='lower center', ncol=3, frameon=False, fontsize=8)
    fig.suptitle('%s: every run against the reference' % mod.TITLE, fontsize=10)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out_png, dpi=110, bbox_inches='tight')
    plt.close(fig)
    return True


# ------------------------------------------------------------------ reports --
def versions(folder):
    """OpenFOAM version and build tag from a run's logs."""
    out = {}
    for log in ('log.foamRun', 'log.cartesianMesh'):
        p = Path(folder) / log
        if p.exists():
            with open(p, errors='replace') as f:
                head = ''.join(f.readline() for _ in range(25))
            m = re.search(r'Build\s*:\s*(\S+)', head)
            if m:
                out[log] = m.group(1)
            m = re.search(r'Version:\s*(\S+)', head)
            if m:
                out['version'] = m.group(1)
    return out


def cell_value(c, mark=True):
    R = runner()
    if not c or c.get('value') is None:
        return '–'
    if c.get('error') is None:
        return R.fmtv(c['value'])
    return '%s (%+.1f %%)%s' % (R.fmtv(c['value']), 100 * c['error'], '' if (c['ok'] or not mark) else ' ✗')


def first_line(s, n=200):
    s = (s or '').strip().splitlines()
    return (s[0] if s else '')[:n]


def case_readme(name, mod, rows, chosen, why, downloads, pictures, files_note, cleaner, standalone=False):
    R = runner()
    qs = list(getattr(mod, 'EXPECTED', {}).keys())
    exp = mod.EXPECTED
    L = ['# %s' % mod.TITLE, '']
    L += [cleaner.text(mod.ABOUT.strip()), '']
    L += ['**Reference:** ' + cleaner.text(mod.REFERENCE.strip()), '']
    if (Path(files_note.get('reference_data') or '')).name:
        L += ['**Measured reference data:** in [reference_data/](reference_data/), with their source statement '
              '([SOURCES.txt](reference_data/SOURCES.txt)); they stay under the terms of their source.', '']
    # downloads
    L += ['## Download and view', '']
    if downloads:
        L += ['| Download | Variants inside | Size |', '|---|---|---|']
        for d in downloads:
            L.append('| [%s](%s) | %s | %s |' % (d['file'], d['url'], ', '.join(d['variants']), mb(d['size'])))
        L += ['', 'Each download is a zip with the finished OpenFOAM case of each variant: the mesh, the final saved time, '
              'the dictionaries, the logs (the solver log shortened to its start and end when long) and `result.json`. '
              'Unzip it and open `<variant>/<variant>.foam` in ParaView (double click, or File > Open, then Apply); '
              '`VIEW.md` in the zip explains this, the project\'s GUI Results view and OpenFOAM\'s own tools.', '']
        L += ['Why these variants: ' + '; '.join('%s: %s' % (v, why.get(v, 'selected')) for v in chosen) + '.', '']
    else:
        L += ['No download for this case: no variant passed or was selected.', '']
    # results table
    L += ['## Results', '']
    head = '| Variant | Mesher path | Cells | Status | ' + ' | '.join('%s (%s)' % (q, exp[q][2]) for q in qs) + ' |'
    L += [head, '|' + '---|' * (4 + len(qs))]
    L.append('| *reference* | | | | ' + ' | '.join('%s ±%g %%' % (R.fmtv(exp[q][0]), 100 * exp[q][1]) for q in qs) + ' |')
    for r in rows:
        comp = {c['quantity']: c for c in r.get('comparison') or []}
        info = r.get('status') == 'INFO'
        st = r.get('status', '?')
        L.append('| %s%s | %s | %s | %s | %s |' % (
            r['variant'], ' **(download)**' if r['variant'] in chosen else '', r['path'], r.get('cells') or '–', st,
            ' | '.join(cell_value(comp.get(q), not info) for q in qs)))
        sc = r.get('secondComparison')
        if sc:
            c2 = {c['quantity']: c for c in sc.get('rows') or []}
            L.append('| %s against the %s | | | | %s |' % (r['variant'], sc['label'], ' | '.join(cell_value(c2.get(q), False) for q in qs)))
    L += ['', 'Values with their deviation from the reference; ✗ outside the tolerance. PASS: every compared quantity '
          'within its tolerance; MISS: at least one outside; INFO: run and shown with its numbers but without a verdict '
          '(the reason is below). ERROR and BADMESH (a mesh that failed checkMesh) are never counted as results.', '']
    # pictures
    if pictures:
        L += ['## Pictures', '']
        for p in pictures:
            L += ['![%s](%s)' % (p['alt'], p['file']), '', '*%s*' % p['caption'], '']
    # notes
    L += ['## Notes on each run', '']
    for r in rows:
        bits = []
        if r.get('note'):
            bits.append(cleaner.text(r['note']))
        if r.get('status') == 'INFO':
            bits.append('**No verdict:** ' + cleaner.text(r.get('verdictReason', '')))
        if r.get('status') == 'MISS':
            off = [c['quantity'] for c in r.get('comparison') or [] if not c.get('ok')]
            bits.append('**Miss:** outside the tolerance: ' + ', '.join(off))
        if r.get('status') in NEVER:
            bits.append('**%s:** %s' % (r['status'], cleaner.text(first_line(r.get('error')))))
        if 'converged' in r:
            bits.append('residual target %s after %s steps' % ('reached' if r['converged'] else 'not reached', r.get('steps')))
        if r.get('mesh'):
            bits.append('mesh: ' + r['mesh'].split(' time=')[0])
        if r.get('started'):
            bits.append('run %s' % r['started'][:10])
        L.append('* **%s**: %s' % (r['variant'], ' · '.join(bits)))
    if getattr(mod, 'NOTES', '').strip():
        L += ['', '### What the case\'s notes say', '', cleaner.text(mod.NOTES.strip())]
    missing = [v['name'] for v in mod.VARIANTS if v['name'] not in {r['variant'] for r in rows}]
    if missing:
        L += ['', 'Defined in the case but without a result in this set of runs (added later or not run): ' + ', '.join(missing) + '.']
    # rebuild
    L += ['', '## Rebuild it yourself', '',
          '`variants/<variant>/` holds what the run was made from: `system/meshDict` (mesher settings), '
          '`system/solverSetup.json` (the solver setup the dictionaries were written from), the OpenFOAM dictionaries '
          'in `system/` and `constant/`, the initial fields `0/`, and `result.json`; the geometry is in `geometry/` '
          '(gzip-compressed; `definition.py` makes it as well). With a checkout of the mesher project and its mesher built:', '',
          '```', './rebuild.sh <variant> --project <mesher checkout> --build <mesher build folder> [--threads 4]   # the mesh',
          './rebuild.sh <variant> --project <mesher checkout> --build <mesher build folder> --solve --cores 4      # and the flow',
          '```', '',
          'or the whole chain from the case definition (geometry, mesh, setup, solve, comparison), in the project checkout:',
          '`python3 tools/validation/runner.py %s <variant> --root <folder> --cores 4` (with `definition.py` copied to '
          '`tests/validation/cases/%s.py` if that checkout has another version of it).' % (name, name), '']
    if files_note.get('staged'):
        L += ['Variants run in stages (%s): `rebuild.sh --solve` runs only the last stage\'s settings; use the runner '
              'for those.' % ', '.join(files_note['staged']), '']
    return '\n'.join(L) + '\n'


VIEW_MD = '''# How to view these results

Each folder in this zip is one finished OpenFOAM case (one variant of the case "{title}"):
`constant/polyMesh` is the mesh, `{example_time}/` (the highest number) is the final solution, `0/` the start,
`system/` and `constant/` the settings, `result.json` the numbers compared with the reference.
Fields are OpenFOAM binary (uncompressed) and the mesh ASCII: ParaView and OpenFOAM read them as they are.
They were written by OpenFOAM {of_version}.

| Variant | Cells | Status | Final time folder |
|---|---|---|---|
{rows}

## 1. ParaView (5.6 or newer; nothing else needed)

1. Unzip, then open `<variant>/<variant>.foam` (double click where ParaView is the program for .foam files, or
   File > Open). In the Properties panel keep "internalMesh" ticked, tick the fields you want and press Apply.
2. Go to the last time (the "Last Frame" button) and colour by `p`, `U` or `T`.
3. For a picture like the one in the README: Filters > Slice, normal {normal}, then colour the slice.
   Show the cells with the representation "Surface With Edges".
4. Mach number (compressible cases): Filters > Calculator, `mag(U)/sqrt(1.4*287*T)` (air, as in these runs).
5. Pressure in the incompressible cases is stored divided by the density (m2/s2): multiply by the density in
   `constant/physicalProperties` for pascals.

The two ParaView readers both work: the built-in "OpenFOAMReader" (the `.foam` file) and, with OpenFOAM installed,
`paraFoam` (below). Choose "Decompose polyhedra: off" to see the cells as the mesher made them.

## 2. The mesher project's GUI (Results tab)

With a checkout of the mesher project (Python 3 and the system VTK, `python3-vtk9`; no other installation):
start `gui/run_gui.sh`, open http://localhost:8765, click **Browse…**, go to the unzipped folder and click the
variant. The Results tab draws surfaces, plane cuts, iso-surfaces, streamlines and line plots, with the derived
quantities (Mach number, pressure coefficient, total pressure, pressure in Pa) worked out from
`system/solverSetup.json`.

## 3. OpenFOAM's own tools (OpenFOAM 13 or 14, from openfoam.org)

```
source /opt/openfoam14/etc/bashrc      # where your OpenFOAM is installed
cd <variant>
checkMesh                              # the mesh check that decided the mesh passed
foamPostProcess -latestTime -func "mag(U)"
paraFoam -builtin                      # ParaView with this case loaded
```

`system/controlDict` names the project's compiled add-ons for the runs that used them (for example
`libdensityFluid.so`). They are only needed to run the solver again; a tool that cannot load one prints a warning
and goes on. To re-run, see the README of the case in the repository (`rebuild.sh`).
'''


def view_md(mod, staged):
    rows = []
    ex_time, ofv, normal = '', '14', 'z'
    for name, r, folder in staged:
        rows.append('| %s | %s | %s | %s |' % (name, r.get('cells') or '–', r.get('status'), r.get('time')))
        ex_time = ex_time or str(r.get('time'))
        ofv = versions(folder).get('version', ofv)
    spec = PICTURES.get(mod.__name__.replace('vcase_', ''), {})
    if spec.get('normal'):
        normal = 'xyz'[[abs(x) for x in spec['normal']].index(max(abs(x) for x in spec['normal']))]
    return VIEW_MD.format(title=mod.TITLE, example_time=ex_time, of_version=ofv, rows='\n'.join(rows), normal=normal)


REBUILD_SH = r'''#!/bin/bash
# Rebuild one variant of this case with the mesher project's tools: the mesh, and with --solve the flow.
#
#   ./rebuild.sh <variant> --project <mesher checkout> --build <mesher build folder> [--threads N] [--out DIR]
#                [--solve [--cores N] [--addons DIR]]
#
# --project   a checkout of the mesher project (tests/tools/run_mesher.sh runs the mesher and checkMesh)
# --build     the mesher's build folder (bin/cartesianMesh; its openfoam_bashrc names the OpenFOAM it was built for)
# --threads   threads for the mesher (default 4)
# --out       where the case is made (default run/<variant> beside this script; an existing folder is replaced)
# --solve     also run the solver with the published dictionaries (decomposePar, foamRun, reconstructPar)
# --cores     processes for the solver (default 4)
# --addons    the folder the project's OpenFOAM add-ons were built into (tools/solver/openfoam/build.sh <folder>);
#             default <project>/work/of_models. Needed only by the variants whose controlDict names one.
set -e
HERE=$(cd "$(dirname "$0")" && pwd)
VARIANT=$1; shift || true
PROJECT=""; BUILD=""; THREADS=4; OUT=""; SOLVE=0; CORES=4; ADDONS=""
while [ $# -gt 0 ]; do
    case "$1" in
        --project) PROJECT=$2; shift 2 ;;
        --build) BUILD=$2; shift 2 ;;
        --threads) THREADS=$2; shift 2 ;;
        --out) OUT=$2; shift 2 ;;
        --solve) SOLVE=1; shift ;;
        --cores) CORES=$2; shift 2 ;;
        --addons) ADDONS=$2; shift 2 ;;
        *) echo "unknown argument $1"; exit 2 ;;
    esac
done
SRC="$HERE/variants/$VARIANT"
if [ -z "$VARIANT" ] || [ ! -d "$SRC" ]; then
    echo "usage: ./rebuild.sh <variant> --project <mesher checkout> --build <mesher build folder> [--solve]"
    echo "variants: $(ls "$HERE/variants" | tr '\n' ' ')"; exit 2
fi
[ -x "$PROJECT/tests/tools/run_mesher.sh" ] || { echo "--project: no tests/tools/run_mesher.sh in '$PROJECT'"; exit 2; }
[ -x "$BUILD/bin/cartesianMesh" ] || { echo "--build: no bin/cartesianMesh in '$BUILD'"; exit 2; }
PROJECT=$(cd "$PROJECT" && pwd); BUILD=$(cd "$BUILD" && pwd)
OUT=${OUT:-$HERE/run/$VARIANT}
rm -rf "$OUT"; mkdir -p "$OUT"; OUT=$(cd "$OUT" && pwd)
cp -r "$SRC/system" "$SRC/constant" "$SRC/0" "$OUT/"
GEOM=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["geometry"])' "$SRC/variant.json")
gunzip -c "$HERE/geometry/$GEOM" > "$OUT/constant/geometry.fms"
TWOD=$(python3 -c 'import json,sys; print(1 if json.load(open(sys.argv[1])).get("twoD") else 0)' "$SRC/variant.json")
CELLS=$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1])).get("cells"))' "$SRC/result.json")
# the mesher runs with a mesh-only controlDict; the solver's comes back afterwards
mv "$OUT/system/controlDict" "$OUT/system/controlDict.solver"
cat > "$OUT/system/controlDict" <<'EOF'
__MESH_CONTROL__EOF
echo "meshing $VARIANT in $OUT ($THREADS threads)"
if [ "$TWOD" = 1 ]; then export MESHER_EXE=cartesian2DMesh; fi
EXTENDED=0 "$PROJECT/tests/tools/run_mesher.sh" "$OUT" "$BUILD" "$THREADS" 60 10 > /dev/null 2>&1 || true
mv "$OUT/system/controlDict.solver" "$OUT/system/controlDict"
STATUS=$(cat "$OUT/STATUS" 2>/dev/null || echo "NO STATUS")
echo "mesher: $STATUS"
GOT=$(echo "$STATUS" | sed -n 's/.*cells=\([0-9]*\).*/\1/p')
echo "cells: $GOT (published: $CELLS)"
case "$STATUS" in PASS*) ;; *) echo "the mesh did not pass checkMesh; not solved"; exit 1 ;; esac
[ "$SOLVE" = 1 ] || exit 0
BASHRC=$(cat "$BUILD/openfoam_bashrc" 2>/dev/null || echo /opt/openfoam13/etc/bashrc)
ADDONS=${ADDONS:-$PROJECT/work/of_models}
cd "$OUT"
bash -c '
source "$0" > /dev/null 2>&1
export LD_LIBRARY_PATH="$1/lib-of$WM_PROJECT_VERSION:$LD_LIBRARY_PATH"
CORES=$2
POT=$(python3 -c "import json; print(1 if json.load(open(\"system/solverSetup.json\")).get(\"initial\", {}).get(\"potentialFlow\") else 0)")
sed -i "s/^\(\s*numberOfSubdomains\s\+\)[0-9]\+;/\1$CORES;/" system/decomposeParDict
if [ "$CORES" -gt 1 ]; then
    decomposePar -force > log.decomposePar 2>&1
    MPI="mpirun -np $CORES"; [ "$(id -u)" = 0 ] && MPI="mpirun --allow-run-as-root -np $CORES"
    [ "$POT" = 1 ] && $MPI potentialFoam -writep -parallel > log.potentialFoam 2>&1
    $MPI foamRun -parallel > log.foamRun 2>&1
    reconstructPar -latestTime > log.reconstructPar 2>&1
else
    [ "$POT" = 1 ] && potentialFoam -writep > log.potentialFoam 2>&1
    foamRun > log.foamRun 2>&1
fi
' "$BASHRC" "$ADDONS" "$CORES"
echo "solved; the latest time folder holds the result (compare with result.json)"
'''


def rebuild_script():
    return REBUILD_SH.replace('__MESH_CONTROL__', MESH_CONTROL)


# --------------------------------------------------------------------- build --
def write_case(out, name, mod, rows, chosen, why, opts, cleaner, case_root, todo, standalone=False):
    """The repository folder of one case and its downloads; returns the summary for the top README."""
    cdir = case_root
    if cdir.exists():
        shutil.rmtree(cdir)
    (cdir / 'images').mkdir(parents=True)
    files_note = {'staged': []}
    src_def = CASES_DIR[0] / (name + '.py')
    copy_clean(src_def, cdir / 'definition.py', cleaner)
    data_dir = CASES_DIR[0].parent / 'data' / name
    if data_dir.is_dir():
        for p in sorted(data_dir.rglob('*')):
            if p.is_file():
                copy_clean(p, cdir / 'reference_data' / p.relative_to(data_dir), cleaner)
        files_note['reference_data'] = 'reference_data'
    # the small files of every variant with a result (ERROR and BADMESH ones too would rebuild nothing useful)
    geoms = {}
    for r in rows:
        if r.get('status') in NEVER:
            continue
        src = Path(r['folder'])
        vdir = cdir / 'variants' / r['variant']
        copy_dictionaries(src, vdir, cleaner)
        clean_json(src / 'result.json', vdir / 'result.json', cleaner, src, drop=('trace',))
        g = src / 'constant' / 'geometry.fms'
        gname = None
        if g.exists():
            h = sha256(g)[:12]
            gname = 'geometry_%s.fms.gz' % h
            if h not in geoms:
                (cdir / 'geometry').mkdir(exist_ok=True)
                with open(g, 'rb') as f, gzip.GzipFile(cdir / 'geometry' / gname, 'wb', mtime=0) as z:
                    z.write(cleaner.text(f.read().decode('utf-8', 'replace'), src).encode())
                geoms[h] = gname
        info = {'variant': r['variant'], 'meshPath': r['path'], 'twoD': bool(r['definition'].get('twoD')),
                'geometry': gname, 'cells': r.get('cells'), 'status': r.get('status'),
                'stages': bool(r['definition'].get('stages')), 'note': cleaner.text(r.get('note', ''))}
        if info['stages']:
            files_note['staged'].append(r['variant'])
        (vdir / 'variant.json').write_text(json.dumps(info, indent=1) + '\n')
    rb = cdir / 'rebuild.sh'
    rb.write_text(rebuild_script())
    rb.chmod(0o755)
    if hasattr(mod, 'after_mesh'):
        todo.append('%s: the case changes the mesh after the mesher (after_mesh); rebuild.sh does not do that, use runner.py' % name)
    # downloads
    by = {r['variant']: r for r in rows}
    sizes = {v: packaged_size(Path(by[v]['folder']), by[v]) for v in chosen}
    too_big = [v for v in chosen if sizes[v] > opts.max_zip_mb * 1e6]
    for v in too_big:
        todo.append('%s/%s: %s before compression, over --max-zip-mb; no download' % (name, v, mb(sizes[v])))
    chosen_ok = [v for v in chosen if v not in too_big]
    split = sum(sizes[v] for v in chosen_ok) > opts.split_mb * 1e6
    groups = [[v] for v in chosen_ok] if split else ([chosen_ok] if chosen_ok else [])
    downloads, pictures = [], []
    stage_root = out / '.stage' / name
    staged = []
    for v in chosen_ok:
        staged.append((v, by[v], stage_variant(Path(by[v]['folder']), stage_root / name / v, by[v], cleaner)))
    # pictures from the staged (cleaned) copies: they are read the way a visitor's tools read them
    if not opts.no_pictures:
        for v, r, d in staged:
            png = cdir / 'images' / ('%s_field.png' % v)
            try:
                caption, ncells = field_picture(d, png, name, '%s, variant %s (%s, %s cells, %s)' % (
                    mod.TITLE, v, r['path'], r.get('cells'), r.get('status')))
                if r.get('cells') and ncells != r['cells']:
                    todo.append('%s/%s: the reader gives %d cells, result.json says %s' % (name, v, ncells, r['cells']))
                pictures.append({'file': 'images/%s_field.png' % v, 'alt': '%s %s' % (name, v), 'caption': '%s: %s' % (v, caption)})
            except Exception as e:      # noqa: BLE001  (a picture that fails is listed, not fatal)
                todo.append('%s/%s: field picture not made: %s' % (name, v, str(e)[:200]))
        try:
            if comparison_chart(mod, rows, chosen_ok, cdir / 'images' / 'comparison.png'):
                pictures.insert(0, {'file': 'images/comparison.png', 'alt': '%s comparison' % name,
                                    'caption': 'Every run of this case against the reference: grey band the tolerance, '
                                               'line the reference value; "[download]" marks the variants in the download.'})
        except Exception as e:          # noqa: BLE001
            todo.append('%s: comparison chart not made: %s' % (name, str(e)[:200]))
    for g in groups:
        fname = ('%s.zip' % name) if not split else ('%s-%s.zip' % (name, g[0]))
        zpath = out / 'downloads' / fname
        members = []
        vm = stage_root / ('VIEW_%s.md' % '_'.join(g))
        vm.write_text(view_md(mod, [s for s in staged if s[0] in g]))
        members.append((vm, '%s/VIEW.md' % name))
        for v in g:
            members.append((stage_root / name / v, '%s/%s' % (name, v)))
        if not opts.no_zips:
            write_zip(zpath, members)
            size = zpath.stat().st_size
        else:
            size = sum(sizes[v] for v in g)
        url = '%s/%s' % (opts.release_base.rstrip('/'), fname) if opts.release_base else '<release>/%s' % fname
        downloads.append({'file': fname, 'variants': g, 'size': size, 'url': url, 'path': zpath})
    if split:
        files_note['split'] = True
    readme = case_readme(name, mod, rows, chosen_ok, why, downloads, pictures, files_note, cleaner, standalone)
    if split:
        readme = readme.replace('## Download and view\n\n', '## Download and view\n\nThe chosen variants together would be over %d MB, '
                                'so each has a download of its own.\n\n' % opts.split_mb, 1)
    (cdir / 'README.md').write_text(readme)
    if not opts.keep_stage:
        shutil.rmtree(stage_root, ignore_errors=True)
    n = {s: sum(1 for r in rows if r.get('status') == s) for s in ('PASS', 'MISS', 'INFO', 'ERROR', 'BADMESH')}
    good = [r for r in rows if r.get('comparison') and r.get('status') == 'PASS']
    best = ''
    if good:
        r = min(good, key=worst_error)
        best = '%s: ' % r['variant'] + ', '.join('%s %+.1f %%' % (c['quantity'], 100 * c['error']) for c in r['comparison'] if c['error'] is not None)
    vers = {}
    for r in rows:
        if r.get('status') not in NEVER:
            vers = versions(r['folder']) or vers
    dates = sorted(r['started'][:10] for r in rows if r.get('started'))
    return {'name': name, 'title': mod.TITLE, 'counts': n, 'variants': len(rows), 'best': best, 'downloads': downloads,
            'versions': vers, 'dates': (dates[0], dates[-1]) if dates else None, 'chosen': chosen_ok,
            'reference_data': bool(files_note.get('reference_data'))}


TOP_README = '''# {title}

Validation cases of the cfMesh-based mesher project (a fork of cfMesh with a GUI and solver setup tools for
OpenFOAM 13 and 14): small, well-documented flows with a known answer, meshed by the mesher and solved with
OpenFOAM, compared with the reference. Every case folder has its own README with the reference and its source,
a table of all runs (passes and misses), pictures, and how to rebuild it; every case has one download with the
finished mesh and results.

## The cases

| Case | Runs | Pass | Miss | Info | Error | Best result | Download |
|---|---|---|---|---|---|---|---|
{rows}

Pass: every compared quantity within the tolerance the case sets. Miss: at least one outside (they are shown;
the case notes say why). Info: run and shown without a verdict, for want of an independent reference.
Error: the run did not finish (no result).

## Download and view

1. Download the case's zip from the table above (the release assets of this repository; sizes in the table).
2. Unzip. Each variant is a complete OpenFOAM case: `constant/polyMesh` (the mesh), the final time folder (the
   solution), `<variant>.foam`.
3. Open `<variant>/<variant>.foam` in [ParaView](https://www.paraview.org) and press Apply. `VIEW.md` in the zip
   also explains the mesher project's GUI (Results tab) and OpenFOAM's own tools (`checkMesh`, `paraFoam`).

## How these results were made

* Mesher: this project's `cartesianMesh` (and `cartesian2DMesh` for the 2D variants), built against OpenFOAM
  {of_version}{code_revision}.
* Solver: OpenFOAM {of_version} (build {of_build}), `foamRun` with the dictionaries written by the project's solver
  setup (`system/solverSetup.json` in each variant is their source); the density-based variants use the project's
  compiled add-on solver.
* Runs: {dates}, by `tools/validation/runner.py` of the project (each case's `definition.py` is the case as it was
  run: geometry, mesh settings, solver settings, the comparison).

## Licence

The mesher project is free software under the GNU General Public License, version 3 (GPL-3.0, see `COPYING`); the
scripts and dictionaries in this repository are part of it.{data_note}
{licence_todo}
'''


def top_readme(summaries, opts, cleaner):
    rows = []
    vers, dates = {}, []
    for s in summaries:
        n = s['counts']
        dl = ', '.join('[%s](%s) (%s)' % (d['file'], d['url'], mb(d['size'])) for d in s['downloads']) or '–'
        link = 'cases/%s/README.md' % s['name']
        rows.append('| [%s](%s) | %d | %d | %d | %d | %d | %s | %s |' % (s['title'], link, s['variants'], n['PASS'], n['MISS'],
                                                                   n['INFO'], n['ERROR'] + n['BADMESH'], s['best'] or '–', dl))
        vers = s['versions'] or vers
        if s['dates']:
            dates += list(s['dates'])
    dates = sorted(dates)
    data_note = ''
    if any(s['reference_data'] for s in summaries):
        data_note = (' Measured reference data copied from their archives (for example NASA\'s) are in the cases\' '
                     '`reference_data/` folders with their source statement (`SOURCES.txt`) and stay under the terms of '
                     'their source.')
    return TOP_README.format(
        title=opts.title, rows='\n'.join(rows),
        of_version=vers.get('version', '?'), of_build=vers.get('log.foamRun', vers.get('log.cartesianMesh', '?')),
        code_revision=(' (project revision %s)' % opts.code_revision) if opts.code_revision else '',
        dates=('%s to %s' % (dates[0], dates[-1])) if dates else '?', data_note=data_note,
        licence_todo=opts.licence_note or '')


def manifest(out, todo, skipped, summaries):
    L = ['# Manifest', '', 'Generated %s by tools/validation/package.py.' % datetime.date.today().isoformat(), '']
    L += ['## Downloads', '', '| File | Size | sha256 |', '|---|---|---|']
    for p in sorted((out / 'downloads').glob('*.zip')):
        L.append('| downloads/%s | %s | `%s` |' % (p.name, mb(p.stat().st_size), sha256(p)))
    repo = out / 'repo'
    total = tree_size(repo)
    L += ['', '## Repository tree (%s in %d files)' % (mb(total), sum(1 for p in repo.rglob('*') if p.is_file())), '',
          '| File | Size |', '|---|---|']
    for p in sorted(repo.rglob('*')):
        if p.is_file():
            L.append('| repo/%s | %d |' % (p.relative_to(repo), p.stat().st_size))
    (out / 'MANIFEST.md').write_text('\n'.join(L) + '\n')
    T = ['# Not done', '']
    T += ['## Cases skipped', ''] + (['* %s: %s' % s for s in skipped] or ['* none'])
    T += ['', '## Open points', ''] + (['* ' + t for t in todo] or ['* none'])
    (out / 'TODO.md').write_text('\n'.join(T) + '\n')


def build(opts):
    R = runner()
    root, out = Path(opts.root).resolve(), Path(opts.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    cleaner = Cleaner([root, out, opts.build] + list(opts.private or []))
    selection = json.loads(Path(opts.select).read_text()) if opts.select else {}
    selection = {k: ({kk: vv for kk, vv in v.items() if not kk.startswith('_')} if isinstance(v, dict) else v)
                 for k, v in selection.items() if not k.startswith('_')}
    explicit = {}
    for cv in opts.variant or []:
        c, v = cv.split('/', 1)
        explicit.setdefault(c, []).append(v)
    CASES_DIR[0] = Path(opts.cases_dir).resolve() if opts.cases_dir else CASES_DIR[0]
    names = sorted(p.name for p in root.iterdir() if p.is_dir() and (CASES_DIR[0] / (p.name + '.py')).exists())
    if opts.standalone:
        names = [n for n in names if n == opts.standalone]
    if opts.cases:
        names = [n for n in names if any(fnmatch.fnmatch(n, c) for c in opts.cases)]
    names = [n for n in names if not any(fnmatch.fnmatch(n, c) for c in (opts.skip or []))]
    skipped = [(p.name, 'no case definition in tests/validation/cases') for p in root.iterdir()
               if p.is_dir() and not (CASES_DIR[0] / (p.name + '.py')).exists()]
    todo, summaries = [], []
    repo = out / 'repo'
    if repo.exists():
        shutil.rmtree(repo)
    if (out / 'downloads').exists():
        shutil.rmtree(out / 'downloads')
    (repo).mkdir(parents=True)
    for name in names:
        mod = load_case(name)
        why = case_state(root, name, opts.finished_markers, opts.settle_minutes, mod)
        if why:
            skipped.append((name, why))
            print('skip %-18s %s' % (name, why))
            continue
        rows = load_rows(root, name, mod)
        chosen, reasons, notes = choose(name, mod, rows, selection, explicit)
        todo += notes
        case_root = repo if opts.standalone else repo / 'cases' / name
        t0 = time.time()
        s = write_case(out, name, mod, rows, chosen, reasons, opts, cleaner, case_root, todo, standalone=bool(opts.standalone))
        summaries.append(s)
        print('case %-18s %2d runs, download: %s (%.0f s)' % (name, len(rows), ', '.join(
            '%s %s [%s]' % (d['file'], mb(d['size']), ' '.join(d['variants'])) for d in s['downloads']) or 'none', time.time() - t0))
    if opts.standalone and summaries:
        s = summaries[0]
        text = (repo / 'README.md').read_text()
        extra = ('\n## About this repository\n\nOne validation case of the cfMesh-based mesher project, with its download '
                 '(release asset). The mesher project is under GPL-3.0 (`COPYING`).%s\n' % (('\n' + opts.licence_note) if opts.licence_note else ''))
        (repo / 'README.md').write_text(text + extra)
    elif summaries:
        (repo / 'README.md').write_text(top_readme(summaries, opts, cleaner))
    if (REPO / 'COPYING').exists():
        shutil.copy(REPO / 'COPYING', repo / 'COPYING')
    shutil.rmtree(out / '.stage', ignore_errors=True) if not opts.keep_stage else None
    if not opts.release_base:
        todo.append('no --release-base: the download links in the READMEs are placeholders (<release>/<file>)')
    if not opts.licence_note:
        todo.append('no --licence-note: the READMEs say nothing about the licence of the computed meshes and results')
    if not opts.code_revision:
        todo.append('no --code-revision: the READMEs do not name the project revision the runs were made with')
    manifest(out, todo, skipped, summaries)
    hits = scan(out, literals=[str(root), str(out)])
    if hits:
        print('PRIVACY SCAN FAILED: %d findings' % len(hits))
        for h in hits[:40]:
            print('  ' + h)
        return 3
    print('privacy scan: clean (%d cases, %s in the repository tree, %s of downloads)' % (
        len(summaries), mb(tree_size(repo)), mb(sum(p.stat().st_size for p in (out / 'downloads').glob('*.zip')) if (out / 'downloads').exists() else 0)))
    print('skipped: ' + ('; '.join('%s (%s)' % s for s in skipped) or 'none'))
    return 0


# -------------------------------------------------------------------- verify --
def verify(opts):
    """Unzip a download into a scratch folder and load every variant with the project's results reader."""
    import fields as FIELDS
    scratch = Path(opts.scratch).resolve()
    scratch.mkdir(parents=True, exist_ok=True)
    # Keep previous extractions and user files. A fresh directory also prevents
    # a second archive from passing on the strength of a previous result.
    scratch = Path(tempfile.mkdtemp(prefix='verify-', dir=scratch))
    print(f'Extracting to {scratch}')
    with zipfile.ZipFile(opts.zip) as z:
        z.extractall(scratch)
    results = sorted(scratch.glob('*/*/result.json'))
    if not results:
        print('FAIL no case variants with result.json in the archive')
        return 1
    ok = True
    for res in results:
        d = res.parent
        r = json.loads(res.read_text())
        t = str(r['time'])
        line = '%s/%s: ' % (d.parent.name, d.name)
        try:
            data = FIELDS.Data(d, t)
            n = data.grid.GetNumberOfCells()
            arrays = sorted(data.arrays())
            good = n == r.get('cells') and (d / (d.name + '.foam')).exists()
            line += 'cells %d (result.json %s), time %s, fields %s' % (n, r.get('cells'), t, ' '.join(arrays))
        except Exception as e:      # noqa: BLE001
            good, line = False, line + 'NOT READ: %s' % e
        if opts.checkmesh:
            bashrc = opts.bashrc
            p = subprocess.run(['bash', '-c', 'source "$1" >/dev/null 2>&1; checkMesh -constant', 'verify', bashrc], cwd=str(d),
                               capture_output=True, text=True)
            passed = p.returncode == 0 and 'Mesh OK.' in p.stdout
            line += '; checkMesh %s' % ('Mesh OK' if passed else 'FAILED')
            (d / 'log.checkMesh.verify').write_text(p.stdout + p.stderr)
            good = good and passed
        print(('OK   ' if good else 'FAIL ') + line)
        ok = ok and good
    return 0 if ok else 1


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'verify':
        ap = argparse.ArgumentParser(prog='package.py verify')
        ap.add_argument('verify')
        ap.add_argument('zip')
        ap.add_argument('--scratch', required=True)
        ap.add_argument('--checkmesh', action='store_true', help='also run checkMesh on each variant (one core)')
        ap.add_argument('--bashrc', default='/opt/openfoam14/etc/bashrc')
        return verify(ap.parse_args())
    if len(sys.argv) > 1 and sys.argv[1] == 'scan':
        ap = argparse.ArgumentParser(prog='package.py scan')
        ap.add_argument('scan')
        ap.add_argument('folder')
        a = ap.parse_args()
        hits = scan(a.folder)
        for h in hits:
            print(h)
        print('privacy scan: %s' % ('%d findings' % len(hits) if hits else 'clean'))
        return 3 if hits else 0
    ap = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    ap.add_argument('--root', required=True, help='results root written by tools/validation/runner.py')
    ap.add_argument('--out', required=True, help='output folder: repo/, downloads/, MANIFEST.md, TODO.md')
    ap.add_argument('--cases', nargs='*', help='only these cases (shell patterns)')
    ap.add_argument('--skip', nargs='*', help='leave these cases out (shell patterns)')
    ap.add_argument('--finished-markers', help='folder with one file per finished case (the validation queue\'s markers)')
    ap.add_argument('--settle-minutes', type=float, default=30, help='skip a case changed more recently (default 30)')
    ap.add_argument('--select', help='selection file (JSON): {"case": [variants]} or {"case": {"add": [...], "drop": [...]}}')
    ap.add_argument('--variant', action='append', help='case/variant to package (replaces the choice for that case); repeatable')
    ap.add_argument('--split-mb', type=float, default=500, help='one zip per variant when a case\'s download would exceed this (default 500)')
    ap.add_argument('--max-zip-mb', type=float, default=1900, help='no download for a variant larger than this (default 1900)')
    ap.add_argument('--standalone', help='write one case as a repository of its own')
    ap.add_argument('--release-base', default='', help='URL the downloads are published under (release assets)')
    ap.add_argument('--title', default='Mesher validation: small cases')
    ap.add_argument('--code-revision', default='', help='the project revision the runs were made with, for the README')
    ap.add_argument('--licence-note', default='', help='a sentence on the licence of the computed data, for the README')
    ap.add_argument('--cases-dir', help='folder of the case definitions (default tests/validation/cases)')
    ap.add_argument('--build', default='', help='the mesher build folder used (its path is cleaned from logs)')
    ap.add_argument('--private', nargs='*', help='further local paths to clean from copied files')
    ap.add_argument('--no-zips', action='store_true', help='write the repository tree only')
    ap.add_argument('--no-pictures', action='store_true')
    ap.add_argument('--keep-stage', action='store_true', help='keep the unzipped copies in <out>/.stage')
    return build(ap.parse_args())


if __name__ == '__main__':
    sys.exit(main())
