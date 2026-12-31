#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""MCP server for the mesher: lets an AI assistant (Claude, GPT/Codex) inspect,
explain, change and run mesh cases through tools instead of reading logs.

Transport: MCP over stdio (newline-delimited JSON-RPC 2.0), no dependencies.

Register:
    claude mcp add mesher -- python3 /path/to/tools/mesher_mcp/server.py
    # Codex (~/.codex/config.toml):
    #   [mcp_servers.mesher]
    #   command = "python3"
    #   args = ["/path/to/tools/mesher_mcp/server.py"]

Configuration (environment):
    MESHER_WORK_ROOT   cases are read and created only below these folders
                       (os.pathsep-separated; default <repo>/cases plus the
                       folders listed in ~/.config/mesher-gui/case_roots.json)
    MESHER_BUILD       build prefix with bin/cartesianMesh
                       (default <repo>/build, made by ./build.sh)

Rules: no mesh and no geometry file is edited in place, nothing is deleted.
apply_change copies the case to a new timestamped folder; runs go through
tests/tools/run_mesher.sh; new_case and prep_apply make new files and cases only.
The one thing changed in place is a case's flow-solver setup (solver_set: the
settings file system/solverSetup.json the Solve tab edits too; solver_write: the
OpenFOAM files written from it), at write access only.
"""
import datetime
import difflib
import fcntl
import json
import re
import os
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import uuid
import threading
from contextlib import contextmanager
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'schema'))
from foamdict import dumps, load  # noqa: E402
from validate import Schema, validate  # noqa: E402

ROOTS_CONFIG = Path.home() / '.config' / 'mesher-gui' / 'case_roots.json'
# the list of case folders is kept in ROOTS_CONFIG unless the folders were given explicitly
# (MESHER_WORK_ROOT, --work-root): then additions last only as long as the server runs
ROOTS_FROM_CONFIG = not os.environ.get('MESHER_WORK_ROOT')
_roots_config_mtime = None


def _config_roots():
    try:
        paths = json.loads(ROOTS_CONFIG.read_text())
        if not isinstance(paths, list):
            return []
        return [Path(x).expanduser().resolve() for x in paths if isinstance(x, str) and x]
    except (OSError, ValueError):
        return []


def _case_roots():
    """Folders cases may live in. The first is the default work root (new
    cases, caches); a root may itself be a case folder."""
    global _roots_config_mtime
    env = os.environ.get('MESHER_WORK_ROOT')
    roots = [Path(x).expanduser().resolve() for x in env.split(os.pathsep) if x] if env else [(REPO / 'cases').resolve()]
    if not env:
        roots += _config_roots()
        _roots_config_mtime = ROOTS_CONFIG.stat().st_mtime if ROOTS_CONFIG.exists() else None
    out = []
    for r in roots:
        if r not in out:
            out.append(r)
    return out


WORK_ROOTS = _case_roots()
WORK_ROOT = WORK_ROOTS[0]


def sync_case_roots():
    """Follow ROOTS_CONFIG while the server runs: a folder added to or taken out of the
    file (by hand, or by another GUI) appears or goes without a restart."""
    global _roots_config_mtime
    if not ROOTS_FROM_CONFIG:
        return
    m = ROOTS_CONFIG.stat().st_mtime if ROOTS_CONFIG.exists() else None
    if m == _roots_config_mtime:
        return
    _roots_config_mtime = m
    listed = _config_roots()
    WORK_ROOTS[1:] = [r for r in listed if r != WORK_ROOTS[0]]


def _save_case_roots():
    global _roots_config_mtime
    if not ROOTS_FROM_CONFIG:
        return False
    ROOTS_CONFIG.parent.mkdir(parents=True, exist_ok=True)
    tmp = ROOTS_CONFIG.with_suffix('.json.tmp')
    tmp.write_text(json.dumps([str(r) for r in WORK_ROOTS[1:]], indent=1) + '\n')
    os.replace(tmp, ROOTS_CONFIG)
    _roots_config_mtime = ROOTS_CONFIG.stat().st_mtime
    return True


def add_case_root(path):
    """Add a folder to the case folders (kept for the next start when the list lives in
    ROOTS_CONFIG). Returns (folder, kept)."""
    sync_case_roots()
    r = Path(path).expanduser().resolve()
    if not r.is_dir():
        raise ToolError('not a folder: %s' % r)
    if r not in WORK_ROOTS:
        WORK_ROOTS.append(r)
    return r, _save_case_roots()


def remove_case_root(path):
    sync_case_roots()
    r = Path(path).expanduser().resolve()
    if r == WORK_ROOTS[0]:
        raise ToolError('the default case folder stays in the list')
    if r in WORK_ROOTS:
        WORK_ROOTS.remove(r)
    return r, _save_case_roots()


def root_of(p, roots=None):
    for r in (WORK_ROOTS if roots is None else roots):
        if p == r or r in p.parents:
            return r
    return None
def _default_build():
    """The build runs use unless MESHER_BUILD says otherwise: the one for
    OpenFOAM 14 (build-of14) when it has been made, else build/ (OpenFOAM 13)."""
    of14 = REPO / 'build-of14'
    return of14 if (of14 / 'bin' / 'cartesianMesh').exists() else REPO / 'build'


BUILD = Path(os.environ.get('MESHER_BUILD', str(_default_build())))
PROPOSALS = WORK_ROOT / '.mesher_proposals'


def builds():
    """The mesher builds a run can use: the default one and, when present,
    the builds ./build.sh makes for other OpenFOAM versions (build-of<N>)."""
    out, seen = [], set()
    for b in [BUILD, REPO / 'build'] + sorted(REPO.glob('build-of*')):
        b = b.resolve()
        if b in seen or not (b / 'bin' / 'cartesianMesh').exists():
            continue
        seen.add(b)
        rc = (b / 'openfoam_bashrc').read_text().strip() if (b / 'openfoam_bashrc').exists() else ''
        m = re.search(r'openfoam[-_]?(\d+)', rc, re.I)
        out.append({'path': str(b), 'openfoam': m.group(1) if m else None,
                    'default': b == BUILD.resolve()})
    return out
RUN_MESHER = REPO / 'tests' / 'tools' / 'run_mesher.sh'
PROTOCOL_VERSIONS = ['2025-06-18', '2025-03-26', '2024-11-05']

_schema = None
_schema_time = None


def schema():
    """The settings schema, read again when its file changes (so new help
    text or settings show without restarting the GUI server)."""
    global _schema, _schema_time
    from validate import SCHEMA
    t = Path(SCHEMA).stat().st_mtime_ns
    if _schema is None or t != _schema_time:
        _schema, _schema_time = Schema(), t
    return _schema


class ToolError(Exception):
    pass


# ---------------------------------------------------------------- helpers ----

def is_case(p):
    """A case: one of the mesher (system/meshDict) or any other of OpenFOAM (system/controlDict)."""
    s = Path(p) / 'system'
    return (s / 'meshDict').exists() or (s / 'controlDict').exists()


# ------------------------------------------------------- when an AI calls ----
# The rules for an assistant hold wherever it runs: as a program of its own that started this server (Claude Code, Codex:
# MESHER_AI=1 in its environment) and inside the GUI's own process, where the user's clicks arrive too (a model used with a
# key: gui/server.py calls the tools under as_ai()).
_CALLER = threading.local()


@contextmanager
def as_ai():
    before = getattr(_CALLER, 'ai', False)
    _CALLER.ai = True
    try:
        yield
    finally:
        _CALLER.ai = before


def by_ai():
    return os.environ.get('MESHER_AI') == '1' or getattr(_CALLER, 'ai', False)


def assistant_home():
    """Where the assistant's own scripts, their files and its notes are (abilities.py)."""
    return WORK_ROOT / '.assistant'


# OpenFOAM dictionaries can carry code, commands and libraries, which the solver and the mesher would run with the rights of
# the user. An assistant's scripts are locked in (abilities.py), so it must not get code to run through a setting or a case.
_MARKS = ('#', '{', '}', '$', '`', '\n', '\r', '/*', '//')
_MAY_RUN = r'#[[:space:]]*[A-Za-z]|%s|codeInclude|systemCall|libs|\.assistant/' % '[^[:alnum:]_]*'.join('coded')   # (a first look, by grep)
_RUNS = re.compile(rb'#\s*(?:calc|codeStream)|(?<![\w.])coded\w*\s*;|\bcodeInclude\b|\bsystemCall\b|\.assistant/')
# OpenFOAM's directives that bring nothing from outside the file and OpenFOAM's own folders; in a text file any other one
# counts as code too (what a later version adds), #include by the file it names
_DIRECTIVE = re.compile(rb'#\s*([A-Za-z]\w*)')
_HARMLESS = {b'if', b'ifeq', b'else', b'endif', b'remove', b'neg', b'inputMode', b'inputSyntax', b'includeEtc', b'includeFunc',
             b'includeModel', b'includeFvModel', b'includeFvConstraint', b'include', b'includeIfPresent'}
_INCLUDE = re.compile(rb'#\s*include(?:IfPresent)?\s+"([^"]*)"')
_LIBS = re.compile(rb'\blibs\s*\(([^)]*)\)')


def no_code(value, where=''):
    """Refuse a value from an assistant that could be more than a value in an OpenFOAM file."""
    if not by_ai():
        return
    if isinstance(value, dict):
        for k, v in value.items():
            no_code(k, where)
            no_code(v, '%s/%s' % (where, k) if where else str(k))
    elif isinstance(value, (list, tuple)):
        for v in value:
            no_code(v, where)
    elif isinstance(value, str):
        bad = [x for x in _MARKS if x in value]
        if bad or value.count('"') % 2 or re.search(r'\blibs\b', value):
            raise ToolError('%s: %r is not allowed here from an assistant (%s): a setting takes a value, not OpenFOAM code'
                            % (where or 'value', value[:60], ' '.join(repr(x) for x in bad) or 'quotes, libs'))
        # (OpenFOAM makes a word of a text by leaving characters out: "co ded" is coded)
        if re.search(r'^coded$|coded(Fixed|Mixed|Function|Source|Fv|Point)|codeStream|systemCall', re.sub(r'[\s"\'/;]', '', value)):
            raise ToolError('%s: %r stands for code of its own, which an assistant may not set' % (where or 'value', value[:60]))
        if 'chemkin' in where and value and (value.startswith('/proc/') or '.assistant' in Path(value).resolve().parts):
            # (OpenFOAM makes dictionaries of it when the run starts, after the look at the case files)
            raise ToolError('%s: a mechanism file from the assistant\'s own folder is not used; name a file of the user' % where)


def _own_code(text):
    """Does an OpenFOAM file bring code of its own? Libraries by their name and those of Tessera's add-ons are not that, nor is
    what OpenFOAM itself keeps for including."""
    text = re.sub(rb'/\*.*?\*/|//[^\n]*', b' ', text, flags=re.S)
    if b'\0' not in text and any(x not in _HARMLESS for x in _DIRECTIVE.findall(text)) or _RUNS.search(text) \
            or _RUNS.search(re.sub(rb'"([^"\n]*)"', lambda m: re.sub(rb'[\s\'/;{}]', b'', m[1]), text)) or any(not x.startswith((b'$FOAM_TUTORIALS/', b'$FOAM_ETC/')) or b'..' in x for x in _INCLUDE.findall(text)):
        return True
    own = str(Path(_solver()[0].addon_path('x.so')).parent).encode() + b'/'
    return any(b'/' in x and (not x.startswith(own) or b'..' in x) for q in _LIBS.findall(text) for x in re.findall(rb'[^\s"]+', q))


PLAIN_NAME = re.compile(r'[\w.:+@%=,()-]+')            # a name that means nothing to a dictionary or a shell


def no_code_in_case(p, *parts):
    """An assistant may not start a case that brings its own code: the user can, after a look at it."""
    if not by_ai():
        return
    there = [x for x in parts if (p / x).exists()]
    if not there:
        return
    r = subprocess.run(['grep', '-rlaE', '--exclude-dir=polyMesh', '--exclude-dir=fvMesh', '--exclude-dir=triSurface', _MAY_RUN, *there],
                       cwd=p, capture_output=True, text=True)
    if r.returncode not in (0, 1):
        raise ToolError('the case files could not be checked for code: %s' % r.stderr.strip()[:200])
    bad = [f for f in r.stdout.split('\n') if f and _own_code((p / f).read_bytes())]
    # the patch table of the mesh: OpenFOAM reads it as a dictionary, and its names go into files and commands
    for b in [p / 'constant' / 'polyMesh' / 'boundary', *(p / 'constant').glob('*/polyMesh/boundary')]:
        if b.is_file():
            text = b.read_bytes()
            if _own_code(text) or any(not PLAIN_NAME.fullmatch(n.decode(errors='replace')) for n in re.findall(rb'(?m)^\s*(\S+)\s*\n\s*\{', text)):
                bad.append(str(b.relative_to(p)))
    if bad:
        raise ToolError('this case contains code or includes of its own (%s), which an assistant may not start: ask the user to '
                        'look at it and start it' % ', '.join(sorted(bad)[:5]))


def case_dir(case, *, extra_root=None):
    roots = WORK_ROOTS if extra_root is None or extra_root in WORK_ROOTS else [*WORK_ROOTS, extra_root]
    p = Path(case)
    if not p.is_absolute():
        # relative: below the work root, or a case folder's name ('rotor37_mesh/...')
        cands = [WORK_ROOT / p] + [r.parent / p for r in roots[1:] if p.parts and p.parts[0] == r.name]
        p = next((c for c in cands if is_case(c)), cands[0])
    p = p.resolve()
    if by_ai() and any(x == '.assistant' for x in p.parts):
        # (what a script wrote is not a case: the solver would run whatever stands in its files)
        raise ToolError('the assistant\'s own folder holds no cases; make one with new_case')
    if root_of(p, roots) is None:
        raise ToolError('case must be inside one of the case folders: %s'
                        % ', '.join(map(str, roots)))
    if not is_case(p):
        raise ToolError('no case in %s: neither system/meshDict nor system/controlDict' % p)
    return p


_summary_path = str(REPO / 'tools' / 'summary')
if _summary_path not in sys.path:
    sys.path.insert(0, _summary_path)


def mesh_status(p):
    # Shared by the GUI, case list and progress endpoint.
    from mesh_verdict import mesh_status as verified
    return verified(p)


def read_summary(p):
    try:
        value = json.loads((p / 'run_summary.json').read_text())
        return value if isinstance(value, dict) else None
    except (FileNotFoundError, ValueError):
        return None


def schema_entry(path, key):
    s = schema()
    e = s.entry(path, key)
    return e


def flatten(d, path='/'):
    """{'/boundaryLayers/nLayers': 5, ...} with schema paths for named dicts."""
    s = schema()
    out = {}
    for k, v in d.items():
        here = (path.rstrip('/') + '/' + k)
        if isinstance(v, dict):
            out.update(flatten(v, here))
        else:
            out[here] = v
    return out


def annotate(d, path='/'):
    s = schema()
    out = {}
    for k, v in d.items():
        if path in s.named:
            out[k] = annotate(v, path + '/<name>') if isinstance(v, dict) else v
            continue
        e = s.entry(path, k)
        if isinstance(v, dict):
            node = {'_about': e.get('summary') if e else 'not read by the mesher'}
            node.update(annotate(v, s.child_path(path, k)))
            out[k] = node
        else:
            item = {'value': v}
            if e is None:
                item['note'] = 'not read by the mesher (dead or misspelt key)'
            else:
                for f in ('tier', 'units', 'summary', 'default'):
                    if f in e and e[f] != 'TODO':
                        item[f] = e[f]
            out[k] = item
    return out


def set_path(d, dotted, value):
    """Set 'boundaryLayers/patchBoundaryLayers/zone0/nLayers' (or
    'boundaryLayers.nLayers'); value None removes the key."""
    # '/' separates levels; dots only when there is no '/' (patch names and
    # regular expressions such as "orificeRegion.*" contain dots)
    parts = [x for x in (dotted.split('/') if '/' in dotted else dotted.split('.')) if x]
    node = d
    for part in parts[:-1]:
        node = node.setdefault(part, {})
        if not isinstance(node, dict):
            raise ToolError('%s is not a dictionary' % part)
    if value is None:
        node.pop(parts[-1], None)
    else:
        node[parts[-1]] = value


def summary_line(p):
    s = read_summary(p) or {}
    status = mesh_status(p)
    reg = (s.get('checkMesh') or {}).get('regular') or {}
    # older runs: no summary, but the STATUS line has key=value fields
    fields = dict(x.split('=', 1) for x in (status or '').split() if '=' in x)
    num = lambda v: float(v) if v not in (None, '') else None
    return {
        'case': str(p),
        'status': status.split()[0] if status else 'running' if is_running(p) else 'not run',
        'cells': reg.get('cells') or (int(fields['cells']) if fields.get('cells', '').isdigit() else None),
        'maxSkew': reg.get('maxSkew') or num(fields.get('maxSkew')),
        'clockTime_s': s.get('clockTime_s'),
        'modified': max((f.stat().st_mtime for f in (p / 'STATUS', p / 'system' / 'meshDict')
                         if f.exists()), default=0),
    }


def is_running(p):
    """True while the run started in case p is alive (reaps a finished child,
    which would otherwise stay as a zombie and look alive)."""
    try:
        pid = int((p / 'run.pid').read_text())
    except (FileNotFoundError, ValueError):
        return False
    if pid <= 0:
        return False
    try:
        done, _ = os.waitpid(pid, os.WNOHANG)
        if done == pid:
            return False
    except ChildProcessError:
        pass   # not our child (started by an earlier server)
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False


@contextmanager
def case_operation(folder):
    """Serialize case installation and app-started jobs across GUI and MCP processes."""
    fd = os.open(folder, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)


# ------------------------------------------------------------------ tools ----

def t_list_cases(args):
    roots = [Path(args['under']).resolve()] if args.get('under') else WORK_ROOTS
    out, seen = [], set()
    for under in roots:
        if root_of(under) is None:
            raise ToolError('must be inside one of the case folders')
        found = [f for name in ('meshDict', 'controlDict') for f in
                 ([under / 'system' / name] if (under / 'system' / name).exists() else []) +
                 sorted(under.glob('*/system/' + name)) + sorted(under.glob('*/*/system/' + name))]
        for md in found:
            c = md.parent.parent
            if any(q.startswith('.') for q in c.relative_to(under).parts):
                continue                                # (.solver/test: the copy a test of the files works in)
            if 'processor' in str(md) or '/runs/' in str(md) or '.mesher_gui_cache' in str(md) or c in seen:
                continue
            seen.add(c)
            out.append(summary_line(c))
    return out[:int(args.get('limit', 200))]


def t_get_settings(args):
    p = case_dir(args['case'])
    return annotate(load(p / 'system' / 'meshDict'))


def t_explain_setting(args):
    key = args['key'].split('/')[-1]
    hits = [e for e in schema().entries if e['key'] == key]
    if args.get('path'):
        hits = [e for e in hits if e['path'] == args['path']] or hits
    if not hits:
        return {'key': key, 'known': False,
                'note': 'The mesher does not read this key (dead or misspelt).'}
    return [{k: v for k, v in e.items() if k != 'readAt'} | {'readAt': e['readAt'][:3]}
            for e in hits]


def t_validate(args):
    p = case_dir(args['case'])
    return validate(load(p / 'system' / 'meshDict'), schema())


def t_propose_change(args):
    p = case_dir(args['case'])
    edits = args.get('edits') or {}
    if not edits:
        raise ToolError('edits is empty')
    no_code(edits)
    before = load(p / 'system' / 'meshDict')
    after = json.loads(json.dumps(before))
    for k, v in edits.items():
        set_path(after, k, v)
    findings = validate(after, schema())
    old_findings = {(f['setting'], f['message']) for f in validate(before, schema())}
    new_problems = [f for f in findings if f['level'] in ('error', 'warning')
                    and (f['setting'], f['message']) not in old_findings]
    diff = ''.join(difflib.unified_diff(
        dumps(before).splitlines(True), dumps(after).splitlines(True),
        'meshDict (current)', 'meshDict (proposed)'))
    pid = datetime.datetime.now().strftime('%Y%m%dT%H%M%S') + '_' + uuid.uuid4().hex[:6]
    PROPOSALS.mkdir(parents=True, exist_ok=True)
    (PROPOSALS / (pid + '.json')).write_text(json.dumps(
        {'case': str(p), 'edits': edits, 'reason': args.get('reason', ''),
         'meshDict': after}, indent=1))
    return {'proposal': pid, 'diff': diff, 'newProblems': new_problems,
            'note': 'Nothing written yet. apply_change creates a new case folder.'}


def t_apply_change(args):
    if not re.fullmatch(r'\w+', str(args['proposal'])):
        raise ToolError('proposal: the id that propose_change returned')
    f = PROPOSALS / (args['proposal'] + '.json')
    if not f.exists():
        raise ToolError('unknown proposal %s' % args['proposal'])
    prop = json.loads(f.read_text())
    src = case_dir(prop['case'])
    stamp = datetime.datetime.now().strftime('%Y%m%dT%H%M%S')
    name = args.get('name') or (src.name.replace(' ', '_') + '_' + stamp)
    # next to the source when that stays inside a case folder, else in the work root
    parent = src.parent if root_of(src.parent) is not None and src != root_of(src) else WORK_ROOT
    if args.get('folder') and not by_ai():
        # a folder of the user's choosing (it joins the case folders)
        parent = Path(str(args['folder'])).expanduser()
        if not parent.is_dir():
            raise ToolError('no such folder: %s' % parent)
        parent = parent.resolve()
        if (parent / 'system' / 'meshDict').exists():
            raise ToolError('%s is itself a case: choose the folder above it' % parent)
        if root_of(parent / name) is None:
            add_case_root(str(parent))
    dst = (parent / name).resolve()
    if root_of(dst) is None:
        raise ToolError('target must be inside a case folder')
    if dst.exists():
        raise ToolError('%s exists; choose another name' % dst)
    dst.mkdir()
    shutil.copytree(src / 'system', dst / 'system')
    # inputs only: surfaces and anything the meshDict points at, not results
    if (src / 'constant' / 'triSurface').exists():
        shutil.copytree(src / 'constant' / 'triSurface', dst / 'constant' / 'triSurface')
    # Regression cases also place the input surface directly in constant.
    # Carry just those geometry inputs, never a previous mesh or solution.
    if (src / 'constant').is_dir():
        for g in (src / 'constant').iterdir():
            if g.is_file() and g.suffix.lower() in ('.stl', '.fms', '.ftr', '.obj', '.emesh'):
                (dst / 'constant').mkdir(exist_ok=True)
                shutil.copy2(g, dst / 'constant' / g.name)
    for g in src.iterdir():
        if g.is_file() and g.suffix.lower() in ('.stl', '.fms', '.ftr', '.obj', '.vtk', '.emesh'):
            shutil.copy2(g, dst / g.name)
    (dst / 'system' / 'meshDict.before').write_text((src / 'system' / 'meshDict').read_text())
    (dst / 'system' / 'meshDict').write_text(dumps(prop['meshDict']))
    # A case browser may open this folder while the change is being saved.
    # Publish the record only after the entire JSON file is on disk.
    pending = dst / '.CHANGE.json.tmp'
    pending.write_text(json.dumps(
        {'from': str(src), 'edits': prop['edits'], 'reason': prop['reason'],
         'proposal': args['proposal'], 'created': stamp}, indent=1))
    (dst / (dst.name + '.foam')).touch()
    pending.replace(dst / 'CHANGE.json')
    return {'case': str(dst), 'note': 'Original kept as system/meshDict.before.'}


MESHERS = {'cartesianMesh': '3D', 'cartesian2DMesh': '2D'}


def case_mesher(p):
    """The mesher a case is meshed with: the application of its system/controlDict (cartesianMesh, or
    cartesian2DMesh for a 2D case)."""
    f = Path(p) / 'system' / 'controlDict'
    m = re.search(r'^\s*application\s+(\w+)\s*;', f.read_text(errors='replace'), re.M) if f.exists() else None
    return m.group(1) if m and m.group(1) in MESHERS else 'cartesianMesh'


def set_case_mesher(p, mesher):
    """Remember the mesher in the case's system/controlDict (its application)."""
    f = Path(p) / 'system' / 'controlDict'
    text = f.read_text(errors='replace')
    if re.search(r'^\s*application\s+\w+\s*;', text, re.M):
        text = re.sub(r'^(\s*application\s+)\w+(\s*;)', lambda m: m.group(1) + mesher + m.group(2), text, count=1, flags=re.M)
    else:
        text = text.rstrip() + '\napplication     %s;\n' % mesher
    f.write_text(text)


def twod_surface_problem(p):
    """Why the case's surface cannot be meshed by the 2D mesher, or None. The 2D mesher takes a ribbon: the
    outline in the x-y plane extruded along z, every point at the smallest or the largest z, every triangle
    standing upright (its normal in the x-y plane). Given anything else it only warns and makes a mesh without
    cells or a wrong one."""
    md = Path(p) / 'system' / 'meshDict'
    m = re.search(r'^\s*surfaceFile\s+"?([^";\s]+)', md.read_text(errors='replace'), re.M) if md.exists() else None
    if not m:
        return 'the case has no surfaceFile in its meshDict'
    sys.path.insert(0, str(REPO / 'tools' / 'preprocess'))
    import numpy as np
    import surface as G
    try:
        g = G.Model.load(Path(p) / m.group(1))
    except Exception as e:                           # noqa: BLE001
        return 'the surface %s cannot be read (%s)' % (m.group(1), str(e)[:120])
    P, T = np.asarray(g.P, float), np.asarray(g.T, int)
    if not len(T):
        return 'the surface has no triangles'
    z0, z1 = P[:, 2].min(), P[:, 2].max()
    size = float(np.linalg.norm(P.max(0) - P.min(0)))
    tol = 1e-6 * max(size, 1e-30)
    if z1 - z0 <= tol:
        return 'the surface is flat in z: the 2D mesher takes the outline extruded along z (a ribbon of some thickness)'
    off = (np.abs(P[:, 2] - z0) > tol) & (np.abs(P[:, 2] - z1) > tol)
    n = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    a = np.linalg.norm(n, axis=1)
    lying = np.abs(n[:, 2]) > 1e-6 * np.maximum(a, 1e-300)
    if off.any() or lying.any():
        return ('the surface is not a 2D ribbon: %d of %d points are between z = %.6g and %.6g, and %d of %d triangles do not stand upright '
                '(the 2D mesher takes the outline in the x-y plane extruded along z, with no end faces)' % (int(off.sum()), len(P), z0, z1, int(lying.sum()), len(T)))
    return None


def solver_run():
    """tools/solver/run.py: the flow run of a case."""
    if str(REPO / 'tools' / 'solver') not in sys.path:
        sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import run
    return run


def t_run_mesh(args):
    p = case_dir(args['case'])
    with case_operation(p.parent):
        return _run_mesh(p, args)


def _run_mesh(p, args):
    if args.get('overwrite') and by_ai():
        raise ToolError('an AI assistant may not overwrite an existing mesh; '
                        'apply a change to get a new case folder, or ask the user to re-run it')
    no_code_in_case(p, 'system')
    if is_running(p):
        raise ToolError('a run is already in progress in %s' % p)
    if (p / '.solver' / 'pid').exists() and solver_run().running(p):
        raise ToolError('the solver is running on this case, and a new mesh would change its files under it: stop the run first (Simulation page)')
    if (p / 'system' / 'meshSteps.json').exists():
        # the mesh went through steps after the mesher (made 2D, mirrored, ...): mesh it and take the same steps again
        sys.path.insert(0, str(REPO / 'tools' / 'solver'))
        import meshsteps
        if (p / 'constant' / 'polyMesh').exists() and not args.get('overwrite'):
            raise ToolError('case already has a mesh; apply a change to get a new case folder, or pass overwrite=true')
        solver_run().mesh_replaced(p)
        try:
            r = meshsteps.rebuild(p, Path(args['build']).resolve() if args.get('build') else BUILD, int(args.get('threads', 16)))
        except meshsteps.StepError as e:
            raise ToolError(str(e))
        return dict(r, note='poll run_status')
    md = p / 'system' / 'meshDict'
    if md.exists() and re.search(r'^\s*assembledFrom\b', md.read_text(errors='replace'), re.M):
        raise ToolError('this case was assembled from other meshed cases (a sliding mesh, or a solid added for heat transfer) '
                        'and is not meshed itself: re-mesh the cases it was made from and assemble it again')
    if md.exists():
        lines = md.read_text(errors='replace').splitlines()
        for i, line in enumerate(lines[:-1]):
            m = re.match(r'^\s*([A-Za-z_][\w.:-]*(?:\s+[A-Za-z_][\w.:-]*)+)\s*$', line)
            if m and lines[i + 1].strip() == '{':
                raise ToolError('system/meshDict, line %d: the block "%s" has spaces in its name, which the mesher cannot read. '
                                'Give every patch a block of its own (%s).' % (i + 1, m.group(1), ', '.join(m.group(1).split())))
    if (p / 'constant' / 'polyMesh').exists() and not args.get('overwrite'):
        raise ToolError('case already has a mesh; apply a change to get a new case '
                        'folder, or pass overwrite=true')
    env = dict(os.environ)
    if args.get('extended'):
        env['EXTENDED'] = '1'
    mesher = args.get('mesher') or case_mesher(p)
    if mesher not in MESHERS:
        raise ToolError('unknown mesher %s: cartesianMesh (3D) or cartesian2DMesh (2D)' % mesher)
    if mesher == 'cartesian2DMesh':
        why = twod_surface_problem(p)
        if why:
            raise ToolError('the 2D mesher cannot mesh this case: ' + why)
    if mesher != case_mesher(p):
        set_case_mesher(p, mesher)
    if mesher != 'cartesianMesh':
        env['MESHER_EXE'] = mesher
    build = BUILD
    if args.get('build'):
        known = {b['path'] for b in builds()}
        if str(Path(args['build']).resolve()) not in known:
            raise ToolError('unknown build %s; available: %s' % (args['build'], ', '.join(sorted(known))))
        build = Path(args['build']).resolve()
    if not (build / 'bin' / mesher).exists():
        raise ToolError('the build %s has no %s' % (build, mesher))
    cmd = [str(RUN_MESHER), str(p), str(build), str(int(args.get('threads', 16))),
           str(int(args.get('timeoutMin', 120))), str(int(args.get('stallMin', 30)))]
    solver_run().mesh_replaced(p)
    log = open(p / 'log.run_mesher', 'w')
    proc = subprocess.Popen(cmd, env=env, stdout=log, stderr=subprocess.STDOUT,
                            start_new_session=True)
    (p / 'run.pid').write_text(str(proc.pid))
    return {'case': str(p), 'pid': proc.pid, 'note': 'poll run_status'}


def t_layer_coverage(args):
    """Layer coverage by wall area (tools/summary/layer_coverage.py), cached
    with the mesh. The mesher's own coverage line counts points and reads
    high; this follows the stack of layer cells above every wall face."""
    p = case_dir(args['case'])
    d = load(p / 'system' / 'meshDict')
    bl = d.get('boundaryLayers') if isinstance(d.get('boundaryLayers'), dict) else {}
    # per-patch counts are given under the surface's patch names; the mesh
    # carries the names after renameBoundary
    renamed = {}
    rb = d.get('renameBoundary') if isinstance(d.get('renameBoundary'), dict) else {}
    for old, v in (rb.get('newPatchNames') or {}).items():
        if isinstance(v, dict) and isinstance(v.get('newName'), str):
            renamed[old] = v['newName']
    per = {}
    for name, v in (bl.get('patchBoundaryLayers') or {}).items():
        if isinstance(v, dict) and isinstance(v.get('nLayers'), int):
            per[renamed.get(name, name)] = v['nLayers']
    n = bl.get('nLayers') if isinstance(bl.get('nLayers'), int) else 0
    n = n or max(list(per.values()) + [0])
    if not n:
        raise ToolError('the case requests no boundary layers (boundaryLayers nLayers)')
    cache, _ = cache_case(p)
    key = '%d|%s' % (n, ','.join('%s=%d' % kv for kv in sorted(per.items())))
    f = cache / 'layer_coverage.json'
    if f.exists():
        saved = json.loads(f.read_text())
        if saved.get('key') == key:
            return saved['result']
    cmd = [sys.executable, str(REPO / 'tools' / 'summary' / 'layer_coverage.py'), str(p),
           '--layers', str(n), '--json']
    if per:
        cmd += ['--layers-for', ','.join('%s=%d' % kv for kv in sorted(per.items()))]
    r = subprocess.run(cmd, capture_output=True, text=True, timeout=1800)
    if r.returncode != 0:
        raise ToolError('layer_coverage failed: %s' % r.stderr.strip()[-400:])
    result = {'requestedLayers': n, 'patches': json.loads(r.stdout),
              'note': 'fractions of wall area; areaWithAll = area carrying every requested layer'}
    f.write_text(json.dumps({'key': key, 'result': result}))
    return result


def mesher_processes(p):
    """(pid, resident memory in kB) of the cartesianMesh and checkMesh processes working in case p."""
    want = str(Path(p).resolve())
    out = []
    for d in Path('/proc').iterdir():
        if not d.name.isdigit():
            continue
        try:
            if (d / 'comm').read_text().strip() in ('cartesianMesh', 'cartesian2DMesh', 'checkMesh', 'meshFaceTets') and os.readlink(d / 'cwd') == want:
                rss = int(re.search(r'VmRSS:\s+(\d+)', (d / 'status').read_text()).group(1))
                out.append((int(d.name), rss))
        except (OSError, AttributeError, ValueError):
            continue
    return out


def memory_total_kb():
    try:
        return int(re.search(r'MemTotal:\s+(\d+)', Path('/proc/meminfo').read_text()).group(1))
    except (OSError, AttributeError):
        return 0


def t_stop_mesh(args):
    """Stop the run in a case now. The runner, if it is alive, records STATUS; a run started
    by hand gets its STATUS written here."""
    p = case_dir(args['case'])
    procs = mesher_processes(p)
    runner = is_running(p)
    if not procs and not runner:
        raise ToolError('no mesher is running in %s' % p)
    (p / 'STOP').write_text('stop requested %s\n' % time.strftime('%Y-%m-%d %H:%M:%S'))
    for pid, _ in procs:
        try:
            os.kill(pid, signal.SIGTERM)
        except OSError:
            pass

    # The runner (tests/tools/run_mesher.sh) sees the STOP file, records STATUS and removes
    # the file. A mesher started without the runner has nobody to do that: if the file is
    # still there after a while, record the stop here.
    def settle():
        for _ in range(30):
            time.sleep(0.5)
            if not (p / 'STOP').exists():
                return
        (p / 'STATUS').write_text('STOPPED by the user\n')
        try:
            (p / 'STOP').unlink()
        except OSError:
            pass
    import threading
    threading.Thread(target=settle, daemon=True).start()
    return {'case': str(p), 'stopped': len(procs), 'note': 'the mesher was told to stop; the mesh of this run is not usable'}


def t_run_status(args):
    p = case_dir(args['case'])
    out = {'case': str(p)}
    out['running'] = is_running(p)
    # the mesher itself has finished and written the mesh; the mesh checks are still running
    if out['running'] and (p / '.checking').exists():
        out['checking'] = True
    procs = mesher_processes(p)
    if procs:
        out['memoryGB'] = round(sum(r for _, r in procs) / 1048576.0, 2)
        out['memoryTotalGB'] = round(memory_total_kb() / 1048576.0, 1)
        log_file = p / 'log.cartesianMesh'
        if log_file.exists():
            out['silentSec'] = int(max(0, time.time() - log_file.stat().st_mtime))
    status = mesh_status(p)
    if status:
        out['status'] = status
    s = read_summary(p)
    if s and s.get('passes'):
        last = s['passes'][-1]
        out['pass'] = last['pass']
        out['lastStep'] = last['steps'][-1]['name'] if last['steps'] else None
        if 'quality' in last:
            out['lastPassQuality'] = last['quality']
    steps_log = p / 'log.meshSteps'
    if steps_log.exists() and not out['running']:
        why = re.search(r'(?m)^Stopped: (.*)', steps_log.read_text(errors='replace'))
        if why:
            out['reason'] = why.group(1)
            return out
    log = p / 'log.cartesianMesh'
    if log.exists():
        lines = log.read_text(errors='replace').splitlines()
        out['logTail'] = lines[-5:]
        # why a run broke off: the mesher's own words (the last fatal error, up to where it names its source)
        if not out['running']:
            at = [i for i, x in enumerate(lines) if 'FOAM FATAL' in x]
            if at:
                why = []
                for x in lines[at[-1] + 1:at[-1] + 40]:
                    if x.strip().startswith('From function') or x.startswith('FOAM aborting') or x.startswith('FOAM exiting'):
                        break
                    why.append(x)
                out['reason'] = '\n'.join(why).strip()[:2000]
    return out


def t_quality_report(args):
    p = case_dir(args['case'])
    s = read_summary(p)
    if s is None:
        raise ToolError('no run_summary.json yet (not run, or run with an older build)')
    gaps = s.get('sealedGapList')
    if isinstance(gaps, list) and len(gaps) > 20:       # up to 500 in the file: those with flow first, then by area
        s['sealedGapList'] = gaps[:20]
        s['sealedGapListNote'] = 'the first 20 of %d; the others are in run_summary.json' % len(gaps)
    return s


def _geo_case(args):
    return case_dir(args['case'])


def t_geometry_summary(args):
    """Patches, sizes, surface health, sharp edges and patch junctions."""
    import geometry
    return geometry.summary(_geo_case(args), float(args.get('featureAngle', 30)))


def t_geometry_gaps(args):
    """Narrow gaps between patches and how many cells fit across."""
    import geometry
    return geometry.gaps(_geo_case(args), args.get('a'), args.get('b'), int(args.get('top', 5)))


def t_geometry_measure(args):
    """Distance between two points/patches."""
    import geometry
    return geometry.measure(_geo_case(args), args['a'], args['b'])


def t_geometry_at(args):
    """What is near a point."""
    import geometry
    return geometry.at(_geo_case(args), args['point'], args.get('radius'))


VIEWER_ACTIONS = ('highlight', 'marker', 'camera', 'clear', 'proposeShape', 'getCamera', 'layers', 'picture', 'slice')
LAYER_KINDS = ('patches', 'slice', 'iso', 'streamlines', 'vectors')
PICTURE_KEYS = ('style', 'colours', 'background', 'scale', 'width', 'height', 'fill', 'look', 'view', 'camera',
                'repeat', 'frame', 'save', 'tab', 'hide', 'flat', 'time')
SLICE_COLOURS = ('faces', 'skewness', 'nonOrtho', 'faceTets', 'logVolume', 'plain')


def _viewer_slice(args):
    """The Mesh tab's slice as its panel sets it (checked here, carried out by the browser)."""
    a = {'action': 'slice'}
    if args.get('hide'):
        a['hide'] = True
        return a
    num3 = lambda v: isinstance(v, list) and len(v) == 3 and all(isinstance(x, (int, float)) for x in v)
    if args.get('axis') is not None:
        if args['axis'] not in ('x', 'y', 'z'):
            raise ToolError('axis is x, y or z (or give normal: [nx, ny, nz])')
        a['axis'] = args['axis']
    elif args.get('normal') is not None:
        if not num3(args['normal']) or not any(args['normal']):
            raise ToolError('normal is three numbers, not all zero')
        a['normal'] = [float(x) for x in args['normal']]
    else:
        raise ToolError('give axis (x, y, z) or normal [nx, ny, nz]')
    if args.get('at') is not None:
        if not num3(args['at']):
            raise ToolError('at is a point [x, y, z] on the plane')
        a['at'] = [float(x) for x in args['at']]
    elif isinstance(args.get('position'), (int, float)):
        a['position'] = float(args['position'])
    else:
        raise ToolError('give at (a point on the plane) or position (its distance from the origin along the normal)')
    mode = args.get('mode', 'cells')
    if mode not in ('cells', 'crinkle', 'section', 'cut'):
        raise ToolError('mode is cells (whole cells cut by the plane) or section')
    a['mode'] = 'section' if mode in ('section', 'cut') else 'crinkle'
    if args.get('colour') is not None:
        if args['colour'] not in SLICE_COLOURS:
            raise ToolError('colour is one of %s' % ', '.join(SLICE_COLOURS))
        a['colour'] = args['colour']
    if args.get('clip') is not None:
        a['clip'] = bool(args['clip'])
    return a


def t_viewer(args):
    """Show something in the GUI's 3D viewer (the user sees it with the reply)."""
    import geometry
    act = args.get('action')
    if act not in VIEWER_ACTIONS:
        raise ToolError('action must be one of %s' % ', '.join(VIEWER_ACTIONS))
    if act == 'getCamera':
        cam = geometry.viewer_camera(WORK_ROOT)
        return {'camera': cam} if cam else {'note': 'the viewer has not reported its camera yet (it does when the view is moved, and with each chat message)'}
    if act == 'layers':
        layers = args.get('layers')
        if not isinstance(layers, list) or not layers or not all(isinstance(q, dict) for q in layers):
            raise ToolError('layers is a list of {kind, field, ...}')
        for q in layers:
            if q.get('kind', 'patches') not in LAYER_KINDS:
                raise ToolError('a layer kind is one of %s' % ', '.join(LAYER_KINDS))
        a = {'action': 'layers', 'layers': layers}
        for k in ('replace', 'cmap', 'levels'):
            if k in args:
                a[k] = args[k]
        geometry.push_viewer_action(WORK_ROOT, a)
        return {'queued': 'layers', 'note': 'the Results tab shows them with this reply (in the order of the viewer calls)'}
    if act == 'picture':
        a = {'action': 'picture'}
        a.update({k: args[k] for k in PICTURE_KEYS if k in args})
        if a.get('look') is not None and a['look'] not in ('+x', '-x', '+y', '-y', '+z', '-z'):
            raise ToolError('look is one of +x, -x, +y, -y, +z, -z')
        if a.get('repeat') is not None and a['repeat'] != 'wheel' and not isinstance(a['repeat'], (int, float)):
            raise ToolError("repeat is a number of copies of the sector or 'wheel'")
        if a.get('hide') is not None and not (isinstance(a['hide'], list) and all(isinstance(x, str) for x in a['hide'])):
            raise ToolError('hide is a list of patch names')
        geometry.push_viewer_action(WORK_ROOT, a)
        if a.get('save'):
            form_tools.ASKED[Path(str(a['save'])).stem] = time.time()
        return {'queued': 'picture', 'note': 'the page makes it now' + (
            ('; saved as <case>/pictures/%s.png (look_at_picture shows it to you)' % a['save']) if a.get('save') else '')}
    if act == 'slice':
        a = _viewer_slice(args)
        geometry.push_viewer_action(WORK_ROOT, a)
        return {'queued': 'slice', 'note': 'the Mesh tab shows it with this reply (in the order of the viewer calls)'}
    a = {k: v for k, v in args.items() if k in ('action', 'patches', 'points', 'labels', 'at',
                                                 'shape', 'note', 'position', 'target', 'up', 'fov',
                                                 'look', 'view')}
    if act == 'camera':
        look = args.get('look')
        if look is not None and look not in ('+x', '-x', '+y', '-y', '+z', '-z'):
            raise ToolError('look is one of +x, -x, +y, -y, +z, -z (the direction the camera looks along)')
        for k in ('at', 'position', 'target', 'up'):
            v = args.get(k)
            if v is not None and not (isinstance(v, list) and len(v) == 3 and all(isinstance(x, (int, float)) for x in v)):
                raise ToolError('%s is [x, y, z]' % k)
    if act == 'proposeShape':
        sh = args.get('shape') or {}
        if sh.get('dict') not in ('objectRefinements', 'anisotropicSources') or not sh.get('name') \
                or not isinstance(sh.get('fields'), dict):
            raise ToolError('shape needs dict (objectRefinements or anisotropicSources), name and '
                            'fields (type box/cone/sphere/... with its parameters, e.g. centre, '
                            'lengthX/Y/Z, cellSize)')
    geometry.push_viewer_action(WORK_ROOT, a)
    return {'queued': act, 'note': 'shown in the GUI with this reply' + (
        '; the shape is a pending edit the user reviews and applies' if act == 'proposeShape' else '')}


def t_locate(args):
    p = case_dir(args['case'])
    s = read_summary(p) or {}
    out = []
    for ps in s.get('passes', []):
        q = ps.get('quality')
        if q and q.get('aboveTarget'):
            out.append({'pass': ps['pass'], 'kind': 'skewness', 'value': q['maxSkew'],
                        'at': q['worstAt'], 'kept': ps['kept']})
    return out or {'note': 'no located problems recorded (all passes met the target)'}


def t_compare_runs(args):
    a, b = case_dir(args['a']), case_dir(args['b'])
    fa, fb = flatten(load(a / 'system' / 'meshDict')), flatten(load(b / 'system' / 'meshDict'))
    settings = {k: {'a': fa.get(k), 'b': fb.get(k)}
                for k in sorted(set(fa) | set(fb)) if fa.get(k) != fb.get(k)}

    def metrics(p):
        s = read_summary(p) or {}
        cm = s.get('checkMesh') or {}
        return {'status': s.get('status'), 'clockTime_s': s.get('clockTime_s'),
                'regular': cm.get('regular'), 'extended': cm.get('extended'),
                'keptPass': s.get('keptPass')}
    return {'settingsDiff': settings, 'a': metrics(a), 'b': metrics(b)}


# --------------------------------------------------------------- debugging ----
# The mesh tools run in a cache case under <work root>/.mesher_gui_cache/<case>
# whose mesh files (and checkMesh sets) are individual links, so nothing they
# write can land in the real case.

def cache_case(p):
    import re as _re
    name = _re.sub(r'[^A-Za-z0-9_.-]', '_', str(p).strip('/'))
    cache = WORK_ROOT / '.mesher_gui_cache' / name
    mesh = p / 'constant' / 'polyMesh'
    if not (mesh / 'owner').exists():
        raise ToolError('case has no mesh')
    stamp = str(os.path.getmtime(mesh / 'owner'))
    if (cache / 'STAMP').exists() and (cache / 'STAMP').read_text() == stamp:
        return cache, False
    if cache.exists():
        shutil.rmtree(cache)
    (cache / 'system').mkdir(parents=True)
    (cache / 'constant' / 'polyMesh').mkdir(parents=True)
    shutil.copy(p / 'system' / 'controlDict', cache / 'system' / 'controlDict')
    for f in ('boundary', 'faces', 'owner', 'neighbour', 'points'):
        os.symlink(mesh / f, cache / 'constant' / 'polyMesh' / f)
    if (mesh / 'sets').is_dir():
        (cache / 'constant' / 'polyMesh' / 'sets').mkdir()
        for f in (mesh / 'sets').iterdir():
            os.symlink(f, cache / 'constant' / 'polyMesh' / 'sets' / f.name)
    (cache / '0').mkdir()
    (cache / (cache.name + '.foam')).touch()
    (cache / 'STAMP').write_text(stamp)
    return cache, True


def run_tool(cache, args, log):
    exe = BUILD / 'bin' / args[0]
    if not exe.exists():
        raise ToolError('%s is not built in %s' % (args[0], BUILD))
    bashrc = (BUILD / 'openfoam_bashrc').read_text().strip() if (BUILD / 'openfoam_bashrc').exists() \
        else '/opt/openfoam13/etc/bashrc'
    cmd = 'source "' + bashrc + '" >/dev/null 2>&1; "%s" -case "%s" %s > "%s" 2>&1' % (
        exe, cache, ' '.join("'%s'" % a for a in args[1:]), log)
    r = subprocess.run(['bash', '-c', cmd])
    if r.returncode != 0:
        tail = Path(log).read_text(errors='replace').splitlines()[-6:] if Path(log).exists() else []
        raise ToolError('%s failed: %s' % (args[0], ' | '.join(tail)))


def t_debug_catalog(args):
    p = case_dir(args['case'])
    cache, _ = cache_case(p)
    threshold = float(args.get('skewThreshold', 3.5))
    out = cache / ('catalog_%g.json' % threshold)
    if not out.exists():
        run_tool(cache, ['meshDebug', '-catalog', str(out), '-skew', str(threshold),
                         '-limit', str(int(args.get('limit', 300)))], cache / 'log.catalog')
    d = json.loads(out.read_text())
    if args.get('summaryOnly'):
        for e in d['entries']:
            e['items'] = e['items'][:5]
    return d


def t_debug_probe(args):
    p = case_dir(args['case'])
    cache, _ = cache_case(p)
    cells = [int(x) for x in (args.get('cells') or [])]
    faces = [int(x) for x in (args.get('faces') or [])]
    if not cells and not faces:
        raise ToolError('give cells or faces')
    out = cache / ('probe_%s.json' % uuid.uuid4().hex[:8])
    run_tool(cache, ['meshDebug', '-probe', str(out), '-rings', str(int(args.get('rings', 1))),
                     '-cells', '(%s)' % ' '.join(map(str, cells)),
                     '-faces', '(%s)' % ' '.join(map(str, faces))], cache / 'log.probe')
    d = json.loads(out.read_text())
    out.unlink()
    return d


def pins_file(p):
    return p / 'debug' / 'pins.json'


def t_debug_pins(args):
    """List the user's pinned problem elements, with their neighbourhoods."""
    p = case_dir(args['case'])
    f = pins_file(p)
    pins = json.loads(f.read_text()) if f.exists() else []
    if args.get('withGeometry'):
        for pin in pins:
            try:
                pin['probe'] = t_debug_probe({'case': str(p), 'cells': pin.get('cells', []),
                                              'faces': pin.get('faces', []),
                                              'rings': pin.get('rings', 1)})
            except ToolError as e:
                pin['probe'] = {'error': str(e)}
    return pins


def t_debug_pin(args):
    """Add (or with remove=true, delete) a pin: elements plus a note."""
    p = case_dir(args['case'])
    f = pins_file(p)
    pins = json.loads(f.read_text()) if f.exists() else []
    if args.get('remove'):
        pins = [x for x in pins if x.get('id') != args['remove']]
    else:
        pins.append({'id': uuid.uuid4().hex[:8], 'created': datetime.datetime.now().isoformat(timespec='seconds'),
                     'cells': [int(x) for x in args.get('cells') or []],
                     'faces': [int(x) for x in args.get('faces') or []],
                     'rings': int(args.get('rings', 1)), 'check': args.get('check', ''),
                     'note': args.get('note', ''), 'at': args.get('at')})
    f.parent.mkdir(exist_ok=True)
    f.write_text(json.dumps(pins, indent=1))
    return pins


HELP_FILES = {
    'guide': 'docs/GUIDE.md',
    'gui': 'gui/README.md',
    'settings': 'docs/MESHDICT.md',
    'settings_reference': 'docs/MESHDICT_REFERENCE.md',
    'architecture': 'docs/ARCHITECTURE.md',
    'assistant_and_tools': 'docs/GUI_AI_SPEC.md',
}


def t_app_help(args):
    """The app's documentation: how the GUI, settings, quality loop and tools work."""
    topic = args.get('topic', 'guide')
    if topic not in HELP_FILES:
        return {'topics': sorted(HELP_FILES), 'note': 'pick one of these topics'}
    text = (REPO / HELP_FILES[topic]).read_text(errors='replace')
    q = (args.get('search') or '').lower()
    if q:   # only the sections that mention the search words
        parts = re.split(r'(?m)^(?=#{1,3} )', text)
        text = '\n'.join(s for s in parts if all(w in s.lower() for w in q.split())) or \
            'no section mentions "%s"' % q
    return {'topic': topic, 'text': text[:15000]}


CASE = {'case': {'type': 'string', 'description': 'case folder (absolute, or relative to the work root)'}}


def _parts():
    sys.path.insert(0, str(REPO / 'tools' / 'parts'))
    import parts as P
    return P


def t_parts(a):
    """Meshing part by part (tools/parts/parts.py): the case is the project that holds the whole geometry."""
    P = _parts()
    project = case_dir(a['case'])
    action = a.get('action', 'status')
    try:
        if action == 'define':
            import foamdict
            md = foamdict.load(project / 'system' / 'meshDict')
            surface = str(md.get('surfaceFile', '')).strip('"')
            parts = {}
            for part in a.get('parts') or []:
                parts[part['name']] = {k: part[k] for k in ('kind', 'patches', 'mesh', 'material') if k in part}
            P.define(project, surface, parts)
            return P.status(project)
        if action == 'status':
            return P.status(project)
        if action == 'find':
            import foamdict
            got = P.find(project, str(foamdict.load(project / 'system' / 'meshDict').get('surfaceFile', '')).strip('"'))
            return {k: got[k] for k in ('parts', 'notes')}
        if action == 'mesh_all':
            return P.mesh_all(project, BUILD, int(a.get('threads', 8)), bool(a.get('force')))
        if action == 'prepare':
            return P.prepare(project, a['part'], bool(a.get('force')))
        if action == 'assemble':
            return P.assemble(project, bashrc=(BUILD / 'openfoam_bashrc').read_text().strip() if (BUILD / 'openfoam_bashrc').exists() else None)
    except (P.PartsError, KeyError) as e:
        raise ToolError(str(e))
    raise ToolError('action: find, define, status, prepare, mesh_all or assemble')


def t_remesh(a):
    """Prescribed motion of a body given by its walls: where it is when the mesh is replaced, and the meshes for those times."""
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import remesh as RM
    import setup as S_
    d = case_dir(a['case'])
    try:
        if a.get('action', 'places') == 'meshes':
            made = RM.make_meshes(d, BUILD, int(a.get('threads', 4)), bool(a.get('force')), say=lambda x: None)
            return {'made': made, 'plan': RM.plan(d)}
        return RM.plan(d)
    except (RM.RemeshError, S_.SetupError) as e:
        raise ToolError(str(e))


def t_export_mesh(a):
    """Write the mesh of a case in another solver's format, into <case>/export/<format>/."""
    sys.path.insert(0, str(REPO / 'tools' / 'export'))
    import export_mesh as X
    if not a.get('format'):
        return {'formats': [dict(name=k, **v) for k, v in X.FORMATS.items()]}
    d = case_dir(a['case'])
    try:
        return X.export(d, a['format'])
    except X.ExportError as e:
        raise ToolError(str(e))


# ------------------------------------------------------------ new cases ----
# A case from a geometry file, as the GUI's New case dialog makes it (gui/server.py /api/newcase
# calls new_case). Kept here so that the assistant's new_case tool makes exactly the same case.

GEOMETRY_TYPES = ('.stl', '.fms', '.ftr', '.obj', '.vtk')

FOAM_HEADER = '''FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    location    "system";
    object      %s;
}

'''

BLANK_CONTROL = FOAM_HEADER % 'controlDict' + '''application     cartesianMesh;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         1;
deltaT          1;
writeControl    timeStep;
writeInterval   1;
purgeWrite      0;
writeFormat     binary;
writePrecision  17;
writeCompression off;
timeFormat      general;
timePrecision   6;
runTimeModifiable true;
'''

BLANK_SCHEMES = FOAM_HEADER % 'fvSchemes' + '''ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
'''

BLANK_SOLUTION = FOAM_HEADER % 'fvSolution'


def geometry_info(path):
    """Bounding box and patch (region) names of a surface file."""
    import numpy as np
    import vtk
    from geometry import read_fms
    from vtk.util.numpy_support import vtk_to_numpy
    suffix = path.suffix.lower()
    names = []
    if suffix == '.fms':
        names, pts, _ = read_fms(path)
    else:
        reader = {'.stl': vtk.vtkSTLReader, '.obj': vtk.vtkOBJReader,
                  '.vtk': vtk.vtkPolyDataReader}.get(suffix)
        if reader is None:
            return {'bounds': None, 'patches': []}
        r = reader()
        r.SetFileName(str(path))
        r.Update()
        pts = vtk_to_numpy(r.GetOutput().GetPoints().GetData())
        if suffix == '.stl':
            with open(path, 'rb') as f:
                head = f.read(5)
            if head.lower() == b'solid':     # ASCII STL: solid names are the patches
                with open(path, errors='replace') as f:
                    names = [l.split(None, 1)[1].strip() if len(l.split()) > 1 else 'patch%d' % i
                             for i, l in enumerate(x for x in f if x.lstrip().startswith('solid'))]
    # the names as the mesher makes words of them (a space, a quote, / ; { } left out): "outer wall" is the patch outerwall
    names = [re.sub(r'[\s"\'/;{}]', '', n) or 'patch%d' % i for i, n in enumerate(names)]
    odd = [n for n in names if n[0] == '#' or '$' in n or by_ai() and not PLAIN_NAME.fullmatch(n)]
    if odd:
        raise ValueError('it has a patch named %s: rename it in the Pre-processor (letters, digits, _ - .)' % ', '.join(map(repr, odd[:3])))
    lo, hi = pts.min(0), pts.max(0)
    return {'bounds': [lo.tolist(), hi.tolist()], 'diagonal': float(np.linalg.norm(hi - lo)),
            'patches': names}


def round3(x):
    return float('%.3g' % x)


def _replacement_identity(case, replace):
    if case.is_symlink():
        raise ToolError('%s is a symbolic link; choose another name' % case.name)
    try:
        entry = case.stat()
    except FileNotFoundError:
        return None
    if not case.is_dir() or not (case / 'system' / 'meshDict').is_file():
        raise ToolError('%s is not a mesher case folder; choose another name' % case.name)
    if not replace:
        raise ToolError('%s exists already; choose another name' % case.name)
    return entry.st_dev, entry.st_ino


def _case_activity(case):
    """The activity that prevents a case from being moved during replacement."""
    if is_running(case):
        return 'meshed'
    if (case / '.solver' / 'pid').is_file() and _solver()[1].running(case):
        return 'solved'
    for proc in Path('/proc').iterdir():
        if not proc.name.isdigit():
            continue
        try:
            program = (proc / 'comm').read_text().strip()
            if program in (*MESHERS, 'blockMesh', 'snappyHexMesh', 'checkMesh', 'meshRepair', 'run_mesher.sh'):
                activity = 'meshed'
            elif program in ('foamRun', 'foamMultiRun') or program.endswith('Foam'):
                activity = 'solved'
            else:
                continue
            cwd = Path(os.readlink(proc / 'cwd'))
            args = os.fsdecode((proc / 'cmdline').read_bytes()).rstrip('\x00').split('\x00')
            target = cwd
            if '-case' in args[:-1]:
                target = (cwd / args[args.index('-case') + 1]).resolve()
            if target == case or case in target.parents:
                return activity
        except OSError:
            continue
    return None


def _install_case(staged, case, previous, replacing):
    if not replacing:
        staged.rename(case)
        return

    # Keep the older backup reversible until the replacement is visible.
    older = case.parent / ('.previous-case-' + uuid.uuid4().hex)
    saved_older = moved_case = False
    try:
        if previous.exists():
            previous.rename(older)
            saved_older = True
        case.rename(previous)
        moved_case = True
        staged.rename(case)
    except OSError:
        try:
            if moved_case:
                previous.rename(case)
            if saved_older:
                older.rename(previous)
        except OSError as e:
            raise ToolError('could not restore %s and %s; check those folders and %s: %s'
                            % (case, previous, older, e)) from e
        raise
    if saved_older:
        shutil.rmtree(older, ignore_errors=True)


def new_case(body, *, patch_types=None):
    """Create a case from a geometry file: an upload or a file on this machine,
    with blank settings (cell sizes from the geometry's size) or the settings
    of an existing case."""
    name = re.sub(r'[^A-Za-z0-9_.-]', '_', (body.get('name') or '').strip())
    if not name or name.startswith('.'):
        raise ToolError('give the case a name (letters, digits, _ - .)')
    # where: a folder of the user's choosing (a project folder; it joins the case folders, so that its cases are
    # listed), else the default case folder
    assistant = by_ai()
    custom_root = body.get('folder') and not assistant
    root = WORK_ROOT
    if custom_root:
        root = Path(str(body['folder'])).expanduser()
        if not root.is_dir():
            raise ToolError('no such folder: %s (make it first, or choose another)' % root)
        root = root.resolve()
        if (root / 'system' / 'meshDict').exists():
            raise ToolError('%s is itself a case: choose the folder above it' % root)
    case = root / name
    previous = root / (name + '_previous')
    replace = body.get('replace') is True and not assistant
    identity = _replacement_identity(case, replace)
    uploads = WORK_ROOT / '.uploads'
    if body.get('upload'):
        src = (uploads / body['upload']).resolve()
        if uploads not in src.parents or not src.is_file():
            raise ToolError('upload not found; send the file again')
    elif body.get('path'):
        src = Path(body['path']).expanduser().resolve()
        if not src.is_file():
            raise ToolError('no such file: %s' % src)
    else:
        raise ToolError('choose a geometry file')
    if src.suffix.lower() not in GEOMETRY_TYPES:
        raise ToolError('geometry must be one of %s' % ', '.join(GEOMETRY_TYPES))
    template = body.get('template') or 'blank'
    tcase = case_dir(template, extra_root=root) if template != 'blank' else None
    try:
        root.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix='.new-case-', dir=root) as temporary:
            staged = Path(temporary) / name
            # (its name goes into meshDict: a space there ends the mesher, and what a dictionary or a shell would read as
            # more than a name must not get in; each becomes _)
            geom = staged / 'constant' / 'triSurface' / re.sub(r'[^\w.+-]', '_', src.name)
            geom.parent.mkdir(parents=True)
            shutil.copy2(src, geom)
            try:
                if geom.stat().st_size == 0:
                    raise ValueError('empty surface file')
                info = geometry_info(geom)
            except (AttributeError, IndexError, ValueError) as e:
                raise ToolError('could not read geometry %s: %s' % (src.name, e)) from e
            _write_new_case(staged, geom, info, tcase, patch_types)
            with case_operation(root):
                if _replacement_identity(case, replace) != identity:
                    raise ToolError('%s changed while preparing the new case; try again' % name)
                if identity is not None:
                    _replacement_identity(previous, True)
                    for path in (case, previous):
                        activity = _case_activity(path) if path.exists() else None
                        if activity:
                            raise ToolError('%s is being %s right now: stop the run before replacing the case'
                                            % (path.name, activity))
                if custom_root:
                    add_case_root(str(root))
                _install_case(staged, case, previous, identity is not None)
    except OSError as e:
        raise ToolError('could not create case %s: %s' % (case, e)) from e
    if body.get('upload'):
        if src.parent == uploads:
            try:
                src.unlink()
            except OSError:
                pass
        else:
            shutil.rmtree(src.parent, ignore_errors=True)
    return {'case': str(case), 'geometry': info, 'template': template}


def _write_new_case(case, geom, info, template, patch_types):
    surface_line = 'surfaceFile     "constant/triSurface/%s";' % geom.name
    if template is None:
        (case / 'system').mkdir()
        (case / 'system' / 'controlDict').write_text(BLANK_CONTROL)
        (case / 'system' / 'fvSchemes').write_text(BLANK_SCHEMES)
        (case / 'system' / 'fvSolution').write_text(BLANK_SOLUTION)
        # a fortieth of the diagonal, but no more than a tenth of the narrowest extent: in a
        # duct 100 times longer than wide the diagonal alone gives cells 2.5 times its width
        # (no cells at all, or a mesh of 80 cells that passes checkMesh)
        h = 1.0
        if info.get('diagonal'):
            h = info['diagonal'] / 40
            if info.get('bounds'):
                ext = sorted(b - a for a, b in zip(*info['bounds']))
                narrow = ext[0]
                # a slab between two symmetry planes (a wing section in a disk): its thickness is no size for the
                # cells, which are cut by the planes (the next extent is: 2026-12-10, a 1/32-chord slab gave cells
                # of 3 mm and 0.8 mm at the walls, 100 million of them)
                if patch_types and any(k in ('symmetryPlane', 'symmetry', 'empty') for k in patch_types.values()) \
                        and len(ext) > 1 and narrow < ext[1] / 20:
                    narrow = ext[1]
                if narrow > 0:
                    h = min(h, narrow / 10)
            h = round3(h)
        # without renameBoundary cfMesh writes every patch as type 'empty' (2-D);
        # start from a type guessed from the name, changeable in Settings -> Patches
        def ptype(n):
            n = n.lower()
            if re.search(r'inlet|outlet|farfield|far_field|freestream|atmosphere|opening|open', n):
                return 'patch'
            if 'symm' in n:
                return 'symmetryPlane'
            return 'wall'
        if info['patches']:
            entries = ''.join('        %-20s { newName %s; type %s; }\n' % (n, n, ptype(n))
                              for n in info['patches'])
            rename = 'renameBoundary\n{\n    newPatchNames\n    {\n%s    }\n}\n' % entries
        else:
            rename = 'renameBoundary\n{\n    defaultName walls;\n    defaultType wall;\n}\n'
        (case / 'system' / 'meshDict').write_text(FOAM_HEADER % 'meshDict' + '''%s

// Suggested from the geometry's size (diagonal %.4g; at least ten cells across its narrowest extent); refine in the Settings tab.
maxCellSize      %g;
boundaryCellSize %g;

// Boundary layers: Settings tab -> Boundary layers -> patchBoundaryLayers, per patch.

// Patch types guessed from the names (patch: inlet/outlet/farfield; wall: the rest)
%s''' % (surface_line, info.get('diagonal') or 0, h, round3(h / 4), rename))
    else:
        shutil.copytree(template / 'system', case / 'system')
        md = case / 'system' / 'meshDict'
        text = md.read_text()
        text, n = re.subn(r'(?m)^\s*surfaceFile\s+[^;]*;', lambda _: surface_line, text, count=1)
        if not n:
            text = text.replace('}\n', '}\n\n' + surface_line + '\n', 1)
        md.write_text(text)
    if patch_types:
        md = case / 'system' / 'meshDict'
        text = md.read_text()
        for name, kind in patch_types.items():
            escaped = re.escape(name)
            text = re.sub(r'(?m)^(\s*%s\s*\{\s*newName\s+%s;\s*type\s+)\w+(;\s*\})' % (escaped, escaped),
                          lambda m: m[1] + kind + m[2], text)
        md.write_text(text)
    (case / (case.name + '.foam')).touch()


def t_new_case(a):
    """A NEW case from a geometry file (the GUI's New case): the file is copied into
    <work root>/<name>/constant/triSurface, the original is not touched."""
    if not a.get('file'):
        raise ToolError('give the geometry file (file)')
    r = new_case({'name': a.get('name'), 'path': str(geometry_file(a['file'])), 'template': a.get('template') or 'blank'})
    _browser_refresh('cases', r['case'])
    r['next'] = ('check the cell sizes and patch types (get_settings, propose_change / apply_change, or the Settings tab), '
                 'then run_mesh')
    return r


def wall_method(p):
    """How a case meshes its walls: 'snapped' or 'cut cells', each with or without offset layers (or 'assembled')."""
    try:
        md = load(Path(p) / 'system' / 'meshDict')
    except Exception:                                # noqa: BLE001
        return None
    if md.get('assembledFrom'):
        return 'assembled from other cases'
    import layer_plan
    path = 'cut cells' if layer_plan.uses_cut_cells(md) else 'snapped'
    return path + (', offset layers' if layer_plan.uses_offset_layers(md) else '')


def _browser_refresh(what, case):
    """Tell the GUI, with the chat reply, that something the user may have open has changed
    (what: 'solve' for a case's solver setup or run, 'cases' for a new case). Goes through the
    3D-view action queue; the model cannot queue this itself (not a viewer action)."""
    try:
        import geometry
        geometry.push_viewer_action(WORK_ROOT, {'action': 'refresh', 'what': what, 'case': str(case)})
    except OSError:
        pass


# ----------------------------------------------------------------- solver ----
# The solver setup of a case, through the setup tool's own API (tools/solver/setup.py: load,
# set_value, save, problems, form, write) and the runner (tools/solver/run.py), in the order the
# Solve tab's endpoints (gui/solve.py) use them. The setup is kept in system/solverSetup.json,
# which the tab reads; OpenFOAM files are written only by solver_write.

def _solver():
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import setup as S_
    import run as R_
    return S_, R_


def _solver_case(a):
    p = case_dir(a.get('case') or '')
    if not (p / 'constant' / 'polyMesh' / 'boundary').exists():
        raise ToolError('%s has no mesh yet: mesh it first (run_mesh)' % p)
    return p


def _bashrc():
    f = BUILD / 'openfoam_bashrc'
    return f.read_text().strip() if f.exists() else '/opt/openfoam13/etc/bashrc'


def _problems(probs):
    return [{'level': x['level'], 'where': x['where'], 'message': x['message']} for x in probs]


def _choices(f):
    return [o[0] if isinstance(o, (list, tuple)) else o for o in f.get('options') or []]


def _field_short(f):
    d = {'path': f['path'], 'label': f['label'], 'value': f['value']}
    if f.get('unit'):
        d['unit'] = f['unit']
    if f.get('type') in ('choice', 'patches'):
        d['choices'] = _choices(f)
    return d


def _field_full(f):
    return {k: v for k, v in f.items() if k != 'when'}


def _form_values(form):
    out = {}
    for s in form['sections']:
        for f in s['fields']:
            out[f['path']] = f['value']
    for b in form['boundaries']:
        out['boundaries.%s.role' % b['patch']] = b['role']
        for f in b['fields']:
            out[f['path']] = f['value']
    return out


def t_solver_get(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    try:
        form = S_.form(p, S_.load(p))
    except S_.SetupError as e:
        raise ToolError(str(e))
    sec = a.get('section')
    out = {'case': str(p), 'mesh': wall_method(p), 'saved': form['summary'].get('saved'),
           'solver': form['summary'].get('solver'), 'cells': form['summary'].get('cells'),
           'ready': form['ready'], 'problems': _problems(form['problems'])}
    ids = [s['id'] for s in form['sections']] + ['boundaries']
    if not sec:
        out['sections'] = [{'id': s['id'], 'title': s['title'], 'fields': [_field_short(f) for f in s['fields']]}
                           for s in form['sections']]
        out['boundaries'] = [{'patch': b['patch'], 'meshType': b['meshType'], 'role': b['role'],
                              'values': {f['path'].rsplit('.', 1)[1]: f['value'] for f in b['fields']}}
                             for b in form['boundaries']]
        out['roles'] = [r[0] for r in form['roles']]
        out['note'] = ('values only; section=<id> (%s, or a patch name) gives the help and choices of its '
                       'fields; boundary values are set as boundaries.<patch>.<key>' % ', '.join(ids))
        return out
    for s in form['sections']:
        if s['id'] == sec:
            out['section'] = {'id': s['id'], 'title': s['title'], 'fields': [_field_full(f) for f in s['fields']]}
            return out
    bs = [b for b in form['boundaries'] if sec in ('boundaries', b['patch'])]
    if bs:
        out['boundaries'] = [{k: v for k, v in b.items() if k != 'colour'} | {'fields': [_field_full(f) for f in b['fields']]}
                             for b in bs]
        out['roles'] = form['roles']
        return out
    raise ToolError('no section %s; sections: %s, or a patch name' % (sec, ', '.join(ids)))


def t_solver_explain(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    path = a.get('path') or ''
    model = S_.load(p)
    form = S_.form(p, model)
    if path.startswith('boundaries.') and path.endswith('.role'):
        return {'path': path, 'label': 'Boundary condition of the patch',
                'value': next((b['role'] for b in form['boundaries'] if 'boundaries.%s.role' % b['patch'] == path), None),
                'choices': form['roles'],
                'help': 'The kind of boundary. Patches whose type the mesh fixes (cyclic, empty, wedge, symmetry planes) '
                        'keep the condition of their type. Writing the case files sets the mesh patch type each '
                        'condition needs (wall for a wall, patch for inlets and outlets).'}
    f = S_._find_field(p, model, path)
    if f is None:
        raise ToolError('no setting %s in this case (it may not apply to the current choices); '
                        'solver_get lists the paths' % path)
    return _field_full(f)


def t_solver_problems(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    probs = _problems(S_.problems(p, S_.load(p)))
    return {'case': str(p), 'ready': not any(x['level'] == 'error' for x in probs), 'problems': probs}


def t_solver_set(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    values = a.get('values')
    if not isinstance(values, dict) or not values:
        raise ToolError('values: an object of path -> value, e.g. {"physics.turbulence": "laminar"}')
    no_code(values)
    f = p / S_.SETUP_FILE
    saved = f.read_text() if f.exists() else None
    before = _form_values(S_.form(p, S_.load(p)))
    # as the Solve tab does for each change (gui/solve.py, route set): load, set_value, save
    try:
        for path, value in values.items():
            try:
                S_.save(p, S_.set_value(p, S_.load(p), path, value))
            except S_.SetupError as e:
                raise ToolError('%s: %s (nothing was changed)' % (path, e))
    except Exception:
        # all or nothing: the setup goes back to what it was
        if saved is None:
            f.unlink(missing_ok=True)
        else:
            f.write_text(saved)
        raise
    form = S_.form(p, S_.load(p))
    after = _form_values(form)
    _browser_refresh('solve', p)
    return {'case': str(p),
            'changed': [{'path': k, 'from': before[k], 'to': after[k]} for k in after if k in before and before[k] != after[k]],
            'appeared': [{'path': k, 'value': after[k]} for k in after if k not in before],
            'disappeared': [k for k in before if k not in after],
            'problems': _problems(form['problems']), 'ready': form['ready'],
            'note': 'saved in the setup (%s); the OpenFOAM files are written by solver_write' % S_.SETUP_FILE}


def t_solver_write(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    model = S_.load(p)
    errs = [x for x in S_.problems(p, model) if x['level'] == 'error']
    if errs:
        raise ToolError('the setup has errors, nothing written: ' + '; '.join('%s: %s' % (x['where'], x['message']) for x in errs))
    if R_.running(p):
        raise ToolError('the solver is running on this case; stop it first (solver_stop)')
    try:
        r = S_.write(p, model)
    except S_.SetupError as e:
        raise ToolError(str(e))
    _browser_refresh('solve', p)
    return {'case': str(p), 'written': [x['file'] for x in r['files'] if x['state'] != 'same'],
            'unchanged': sum(1 for x in r['files'] if x['state'] == 'same'),
            'patchTypes': {k: '%s -> %s' % tuple(v) for k, v in r['patchTypes'].items()},
            'removed': r['remove'], 'manual': r['manual']}


def _unwritten(S_, p, model):
    """Case files that differ from what the setup writes (field files a tool filled, such as a
    potential-flow start, do not count), and patch types still to change."""
    r = S_.review(p, model)
    out = []
    for x in r['files']:
        if x['state'] == 'new':
            out.append(x['file'])
        elif x['state'] == 'changed':
            if x['file'].startswith('0/') and 'nonuniform' in (p / x['file']).read_text(errors='replace'):
                continue
            out.append(x['file'])
    return out + ['patch type of %s' % k for k in r['patchTypes']]


def t_solver_start(a):
    p = _solver_case(a)
    with case_operation(p.parent):
        return _start_solver(p)


def _start_solver(p):
    S_, R_ = _solver()
    if R_.running(p):
        raise ToolError('the solver is already running on this case')
    model = S_.load(p)
    errs = [x for x in S_.problems(p, model) if x['level'] == 'error']
    if errs:
        raise ToolError('the setup has errors: ' + '; '.join('%s: %s' % (x['where'], x['message']) for x in errs))
    try:
        todo = _unwritten(S_, p, model)
    except S_.SetupError as e:
        raise ToolError(str(e))
    if todo:
        raise ToolError('the case files are not written as the setup stands (%s): solver_write first'
                        % ', '.join(todo[:8]) + (' and %d more' % (len(todo) - 8) if len(todo) > 8 else ''))
    no_code_in_case(p, 'system', 'constant', '0')
    from mesh_verdict import launch_warning
    mesh = launch_warning(p)
    try:
        st = R_.start(p, model, _bashrc(), mesh=mesh)
    except (R_.RunError, S_.SetupError) as e:
        raise ToolError(str(e))
    _browser_refresh('solve', p)
    return {'case': str(p), 'state': st['state'], 'cores': int(model['run']['cores']),
            'continuing': bool([t for t in st.get('times', []) if float(t) != 0]),
            'warnings': (["The mesh did not pass its checks (%s). %s" % (mesh['verdict'], mesh['text'])] if mesh else [])
                        + [x['message'] for x in S_.problems(p, model) if x.get('risk')],
            'note': 'started in the background; follow it with solver_status. Tell the user the warnings, if any'}


def t_solver_stop(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    how = a.get('how') or 'save'
    if how not in ('save', 'abort'):
        raise ToolError('how: save (write the current state, then stop) or abort (stop now, unsaved)')
    try:
        text = R_.stop(p, _bashrc(), how)
    except R_.RunError as e:
        raise ToolError(str(e))
    _browser_refresh('solve', p)
    return {'case': str(p), 'done': text}


def _last(series):
    for v in reversed(series or []):
        if v is not None:
            return v
    return None


def _first(series):
    for v in series or []:
        if v is not None:
            return v
    return None


def _sig(v):
    return float('%.4g' % v) if isinstance(v, (int, float)) and not isinstance(v, bool) else v


def t_solver_status(a):
    S_, R_ = _solver()
    p = _solver_case(a)
    model = S_.load(p)
    if (p / '.solver').is_dir():
        st = R_.status(p)
    else:
        # never run from the GUI: run.status would make the case's .solver folder (a read tool writes nothing)
        times = R_.time_dirs(p)
        st = {'running': False, 'state': 'NONE', 'text': 'not run yet', 'times': times, 'latest': times[-1] if times else None}
    out = {'case': str(p), 'running': st['running'], 'state': st['state'], 'text': st['text'],
           'latestTime': st.get('latest'), 'savedTimes': len(st.get('times') or []), 'cores': st.get('cores')}
    if st.get('started'):
        out['startedSecondsAgo'] = int(time.time() - st['started'])
    pr = R_.progress(p)
    out['steps'] = pr['steps']
    if pr['steps']:
        out['time'] = pr['time'][-1]
        out['computeSeconds'] = _sig(pr['clock'])
        out['residuals'] = {k: {'first': _sig(_first(v)), 'last': _sig(_last(v))} for k, v in pr['residuals'].items()}
        for k, key in (('continuity', 'continuity'), ('courant', 'maxCourant'), ('deltaT', 'deltaT'), ('cfl', 'cflAutomatic')):
            v = _last(pr.get(k))
            if v is not None:
                out[key] = _sig(v)
        out['logTail'] = [x for x in pr['tail'].split('\n') if x.strip()][-6:]
    try:
        mon = R_.monitors(p, model, max_points=None)
    except Exception as e:                           # noqa: BLE001  (a file half written)
        mon, out['monitorsError'] = {}, str(e)[:200]
    last = {}
    f = mon.get('forces')
    if f and f.get('time'):
        last['forces'] = {k: _sig(f[k][-1]) for k in ('drag', 'lift', 'Cd', 'Cl', 'Fx', 'Fy', 'Fz', 'Mx', 'My', 'Mz')}
        last['forces']['at'] = f['time'][-1]
    for group, key in (('flows', 'massFlow'), ('pressures', 'p'), ('temperatures', 'T'), ('heat', 'Q')):
        g = mon.get(group) or {}
        if g:
            last[group] = {n: _sig(v[key][-1]) for n, v in g.items() if v.get(key)}
    if mon.get('balance'):
        last['massBalance'] = {k: _sig(v) for k, v in mon['balance'].items()}
    if last:
        out['monitors'] = last
    run = model['run']
    if model['physics'].get('time') in ('steady', 'pseudo'):
        d = p / '.solver'
        from automatic import steady_test
        window, band = steady_test(p, model)
        stop = {'on': bool(run.get('steadyStop', True)), 'window': window, 'bandPercent': band}
        if (d / 'steady').exists():
            stop['reached'] = (d / 'steady').read_text().strip()
        elif stop['on'] and mon:
            fixed = ('velocityInlet', 'massFlowInlet', 'farField')
            flow_is_result = not any(b.get('role') in fixed for b in (model.get('boundaries') or {}).values())
            try:
                # (the gentle start's rotation ramp is not judged, as by the run's watcher)
                s = R_.steady_state(mon, stop['window'], stop['bandPercent'], flow_is_result, R_.steady_since(None, model))
                stop['now'] = {'steady': s['steady'], 'text': s.get('text', '')}
            except Exception:                        # noqa: BLE001
                pass
        if (d / 'pseudoRamp').exists():
            stop['pseudoRamp'] = (d / 'pseudoRamp').read_text().strip()
        out['steadyStop'] = stop
    # a run in stages (staged start, sweep): the stage running and one row per finished stage
    if st.get('stages'):
        if st.get('stage'):
            out['stage'] = {k: st['stage'].get(k) for k in ('number', 'total', 'label', 'start')}
        rec = st.get('stageRecord') or {}
        out['stageRows'] = [{k: r.get(k) for k in ('index', 'label', 'rpm', 'target', 'value', 'iterations', 'time', 'converged',
                                                  'failed', 'stopped', 'massFlow', 'performance', 'performanceError') if k in r}
                            for r in rec.get('rows', [])]
        out['stageRecordFile'] = '.solver/stages.json'
    return out


def t_solver_periodic_check(a):
    """The periodic sides of a sector: the name pairs that suggest them and, for the pair asked, the angle and order
    measured on the mesh (nothing is changed)."""
    p = _solver_case(a)
    sys.path.insert(0, str(REPO / 'gui'))
    _solver()
    import solve as SV_
    try:
        return SV_.periodic_measure(p, a.get('a') or '', a.get('b') or '', a.get('axis'), a.get('origin'))
    except SV_.SolveError as e:
        raise ToolError(str(e))


def t_solver_periodic_join(a):
    """Join the two periodic sides of a sector (as the Solver tab's "Periodic sides" dialog does)."""
    p = _solver_case(a)
    sys.path.insert(0, str(REPO / 'gui'))
    _solver()
    import solve as SV_
    if not a.get('a') or not a.get('b'):
        raise ToolError('a and b: the two periodic sides (solver_periodic_check suggests them)')
    with case_operation(p.parent):
        try:
            r = SV_.periodic_join(p, {k: a.get(k) for k in ('a', 'b', 'angle', 'axis', 'origin', 'allowPartial')}, _bashrc())
        except SV_.SolveError as e:
            raise ToolError(str(e))
    _browser_refresh('solve', p)
    q = r['periodic']
    m = q['measure']
    return {'case': str(p), 'couple': q['couple'], 'patches': q['patches'], 'turned': '%s turned by %g degrees about (%s) lands on %s'
            % (m['patches'][1], m['angle'], ' '.join('%g' % x for x in m['axis']), m['patches'][0]),
            'sectors': m['sectors'], 'coverage': {k: {'min': v[0], 'average': v[1], 'max': v[2]} for k, v in q['coverage'].items()},
            'mismatch': m['mismatch'], 'ready': r['ready'], 'problems': _problems(r['problems']),
            'note': 'the mesh now has the couple; %s and %s keep what the other side does not cover (role slidingInterface). '
                    'Write the files (solver_write) before the run.' % tuple(m['patches'])}


# ------------------------------------------------------- pre-processing ----
# The pre-processor tab's operations (gui/prep.py over tools/preprocess/surface.py) on a session
# of the tool's own: the geometry file is read, the listed operations applied in order, and (by
# prep_apply) the result written where the tab's export writes it. The user's file and the
# surface open in the tab are never changed.

def _prep():
    if str(REPO / 'gui') not in sys.path:
        sys.path.append(str(REPO / 'gui'))           # (appended: gui/ has a server.py of its own)
    import prep as PP
    return PP


def geometry_file(path):
    """A geometry file to read (anywhere on this machine, as the GUI's Open and New case take it;
    relative to the work root). Only read, never written."""
    f = Path(str(path)).expanduser()
    if not f.is_absolute():
        f = WORK_ROOT / f
    f = f.resolve()
    if f.suffix.lower() not in GEOMETRY_TYPES:
        raise ToolError('geometry must be one of %s' % ', '.join(GEOMETRY_TYPES))
    if not f.is_file():
        raise ToolError('no such file: %s' % f)
    return f


def _prep_run(a):
    PP = _prep()
    ops = a.get('ops') or []
    if not isinstance(ops, list):
        raise ToolError('ops: a list of {op, ...arguments}')
    src = None
    if a.get('case'):
        p = case_dir(a['case'])
        src = p / str(load(p / 'system' / 'meshDict').get('surfaceFile', '')).strip('"')
    elif a.get('file'):
        src = geometry_file(a['file'])
    elif not (ops and isinstance(ops[0], dict) and ops[0].get('op') in getattr(PP, 'NEW_SHAPE_OPS', ())):
        # (a new geometry may start from a shape: add_airfoil, add_box, add_sphere, add_cylinder)
        raise ToolError('give a geometry file (file) or a case (its surface), or start with a shape (add_airfoil, add_box, ...)')
    st = PP.new_session()
    if src is not None:
        try:
            PP.open_file(src, st)
        except PP.PrepError as e:
            raise ToolError(str(e))
    for i, o in enumerate(ops):
        if not isinstance(o, dict) or not o.get('op'):
            raise ToolError('operation %d: give op and its arguments' % (i + 1))
        args = dict(o['args']) if isinstance(o.get('args'), dict) else {k: v for k, v in o.items() if k != 'op'}
        if o['op'] == 'add_file':
            args['path'] = str(geometry_file(args.get('path', '')))
        try:
            PP.apply(o['op'], args, st)
        except PP.PrepError as e:
            raise ToolError('operation %d (%s): %s; nothing written' % (i + 1, o['op'], e))
    return PP, st


def _prep_state(PP, st, limit=150):
    s = PP.state(st)
    out = {k: s[k] for k in ('source', 'points', 'triangles', 'bounds', 'diagonal', 'checks')}
    out['patches'] = [{'name': q['name'], 'type': q['type'], 'triangles': q['triangles'], 'area': _sig(q['area'])}
                      for q in s['patches'][:limit]]
    if len(s['patches']) > limit:
        out['morePatches'] = len(s['patches']) - limit
    out['done'] = s['history'][1:]
    return out


def t_prep_inspect(a):
    PP, st = _prep_run(a)
    out = _prep_state(PP, st)
    if a.get('ops'):
        out['note'] = 'preview only: nothing written (prep_apply writes the result)'
    return out


def t_prep_apply(a):
    PP = _prep()
    body = {'name': a.get('name'), 'format': a.get('format') or 'fms', 'featureAngle': a.get('featureAngle'),
            'newCase': bool(a.get('newCase')), 'template': a.get('template') or 'blank'}
    try:
        name, target = PP.export_target(body, WORK_ROOT)
    except PP.PrepError as e:
        raise ToolError(str(e))
    # an assistant never replaces a file or a case: both are checked before anything is done
    if target.exists():
        raise ToolError('%s exists already; choose another name' % target)
    if body['newCase'] and (WORK_ROOT / name).exists():
        raise ToolError('a case %s exists already; choose another name' % (WORK_ROOT / name))
    if body['newCase'] and body['template'] != 'blank':
        case_dir(body['template'])
    PP, st = _prep_run(a)
    try:
        r = PP.export(body, WORK_ROOT, new_case, st)
    except PP.PrepError as e:
        raise ToolError(str(e))
    out = _prep_state(PP, st)
    out.update(file=r['file'], checks=r['checks'])
    if r.get('case'):
        out['case'] = r['case']
        _browser_refresh('cases', r['case'])
        out['next'] = 'check cell sizes and patch types of the new case, then run_mesh'
    return out


def _guarded(fn):
    """The setup, runner and pre-processor errors as tool errors (the reason goes back to the model)."""
    import functools

    @functools.wraps(fn)
    def w(a):
        try:
            return fn(a)
        except ToolError:
            raise
        except Exception as e:                       # noqa: BLE001
            if type(e).__name__ in ('SetupError', 'RunError', 'PrepError', 'OpError'):
                raise ToolError(str(e))
            raise
    return w


TOOLS = {
    'export_mesh': (t_export_mesh, 'Export the finished mesh of a case for another solver: fluent (ANSYS Fluent .msh, '
                    'also read by STAR-CCM+), star (pro-STAR files for STAR-CCM+), su2 (SU2; cells SU2 does not know are '
                    'split into pyramids and tetrahedra), vtk, ensight. Files go to <case>/export/<format>/. '
                    'Without a format: the list of formats.',
                    {'case': {'type': 'string'}, 'format': {'type': 'string'}}, []),
    'list_cases': (t_list_cases, 'List mesh cases with their last status, cell count and skewness.',
                   {'under': {'type': 'string'}, 'limit': {'type': 'integer'}}, []),
    'get_settings': (t_get_settings, "A case's meshDict, each setting annotated with its "
                     "tier (basic/advanced/experimental), units and meaning.", CASE, ['case']),
    'explain_setting': (t_explain_setting, 'What a meshDict setting does: type, units, '
                        'default, range, choices, where the code reads it.',
                        {'key': {'type': 'string'}, 'path': {'type': 'string'}}, ['key']),
    'validate': (t_validate, 'Check a meshDict: dead keys, types, ranges, settings that do '
                 'not apply, experimental settings in use.', CASE, ['case']),
    'propose_change': (t_propose_change, 'Propose meshDict edits (key path -> value, null '
                       'removes). Returns a diff and new problems; writes nothing.',
                       CASE | {'edits': {'type': 'object'}, 'reason': {'type': 'string'}},
                       ['case', 'edits']),
    'apply_change': (t_apply_change, 'Create a NEW case folder with a proposed change '
                     '(the original is never modified).',
                     {'proposal': {'type': 'string'}, 'name': {'type': 'string'}}, ['proposal']),
    'run_mesh': (t_run_mesh, 'Start the mesher on a case (watchdog-supervised, background). '
                 'Poll run_status.',
                 CASE | {'threads': {'type': 'integer'}, 'timeoutMin': {'type': 'integer'},
                         'stallMin': {'type': 'integer'}, 'extended': {'type': 'boolean'},
                         'overwrite': {'type': 'boolean'},
                         'mesher': {'type': 'string', 'enum': ['cartesianMesh', 'cartesian2DMesh'],
                                    'description': 'cartesianMesh (3D, the default) or cartesian2DMesh (2D, experimental: '
                                                   'the surface must be a ribbon, the outline extruded along z); '
                                                   'kept in the case (its controlDict); default: what the case has'},
                         'build': {'type': 'string', 'description': 'build folder (default: the '
                                   'configured one); another OpenFOAM version\'s build-of<N>'}},
                 ['case']),
    'remesh': (t_remesh, 'A body that moves as prescribed, any distance (solver setup: physics.rotation true, '
               'physics.rotationMethod "walls", physics.rotationPatches, rotationOrigin/Axis/Rpm or Amplitude/Frequency, '
               'rotationTravel [m/s], physics.remeshInterval [s]): the mesh round the body moves with it and is replaced at '
               'every interval by a mesh made beforehand with the body where it is then (OpenFOAM has no overset meshes; '
               'this is its way). action "places": the times and the body\'s angle and travel at each, and which meshes '
               'exist. action "meshes": moves the body\'s walls in the case\'s surface and runs the mesher once per time '
               '(force: also for those that exist); the setup refuses to write the case until they exist.',
               {'case': {'type': 'string'}, 'action': {'type': 'string', 'enum': ['places', 'meshes']},
                'threads': {'type': 'integer'}, 'force': {'type': 'boolean'}}, ['case']),
    'parts': (t_parts, 'Mesh a geometry part by part. The case is the project: its surface holds all patches. '
              'action "find": a part for every closed volume of the surface, with its patches and a guess of fluid or solid (check the guess), to pass to "define". "define" with parts [{name, kind: fluid|solid, patches: [...], mesh: {meshDict entries}}]: the patches of '
              'a part must close its volume; a patch named by two parts is the interface between them (fluid/fluid: a '
              'non-conformal couple, also for a part that turns; fluid/solid and solid/solid: heat passes, with a contact resistance or a thin layer if the setup gives one). "mesh_all": '
              'meshes every part that has no mesh or an old one (force: all of them) and returns when done. "prepare" with '
              'part: writes that part as a case of its own under <case>/parts/<part> and returns its folder; mesh it with '
              'run_mesh on that folder (only that part is meshed). "status": each part not prepared / not meshed / meshed / '
              'stale. "assemble": joins the meshed parts into <case>/assembled (one fluid mesh with a cell zone per part, '
              'solid parts as regions, the couples made).',
              CASE | {'action': {'type': 'string'}, 'part': {'type': 'string'}, 'force': {'type': 'boolean'}, 'threads': {'type': 'integer'},
                      'parts': {'type': 'array', 'items': {'type': 'object'}}}, ['case']),
    'run_status': (t_run_status, 'Progress of a run: running or finished, current pass and '
                   'step, STATUS line, last log lines, memory in use.', CASE, ['case']),
    'stop_mesh': (t_stop_mesh, 'Stop the mesher run of a case now (its mesh is then not usable).',
                  CASE, ['case']),
    'quality_report': (t_quality_report, 'The run summary: steps and times, quality per pass, '
                       'layer coverage per patch, checkMesh regular and extended.', CASE, ['case']),
    'layer_coverage': (t_layer_coverage, 'Boundary-layer coverage by wall AREA per wall patch: '
                       'fraction with at least one layer and with all requested layers, mean '
                       'layer count, first-cell height, stack thickness. Use this, not the '
                       'point-based coverage in the run summary.', CASE, ['case']),
    'locate': (t_locate, 'Where the worst problems are (coordinates per pass).', CASE, ['case']),
    'compare_runs': (t_compare_runs, 'Settings that differ between two cases and their '
                     'metrics side by side.',
                     {'a': {'type': 'string'}, 'b': {'type': 'string'}}, ['a', 'b']),
    'debug_catalog': (t_debug_catalog, 'Every failed mesh check (checkMesh problem sets, face-tet '
                      'failures, skewness above a threshold): counts and the worst elements '
                      'with ids and locations.',
                      CASE | {'skewThreshold': {'type': 'number'}, 'limit': {'type': 'integer'},
                              'summaryOnly': {'type': 'boolean'}}, ['case']),
    'debug_probe': (t_debug_probe, 'Exact geometry around cells/faces (with rings of '
                    'neighbours): points, faces with owner/neighbour/patch, OpenFOAM skewness, '
                    'non-orthogonality and face-tet result, cell centres and volumes.',
                    CASE | {'cells': {'type': 'array', 'items': {'type': 'integer'}},
                            'faces': {'type': 'array', 'items': {'type': 'integer'}},
                            'rings': {'type': 'integer'}}, ['case']),
    'debug_pins': (t_debug_pins, 'The problem elements the user pinned in the GUI Debug tab, '
                   'with their notes (withGeometry adds each neighbourhood).',
                   CASE | {'withGeometry': {'type': 'boolean'}}, ['case']),
    'app_help': (t_app_help, 'The documentation. Topic guide (read this first): plain-language '
                 'notes on how the mesher works, which wall method to choose (snapped, cut cells, '
                 'offset layers), boundary layers and y+, domain and boundaries, what has been '
                 'validated with numbers, known limits, troubleshooting, glossary. Other topics: '
                 'gui, settings, settings_reference, architecture, assistant_and_tools. '
                 'Optional search words return only the sections that mention them.',
                 {'topic': {'type': 'string'}, 'search': {'type': 'string'}}, []),
    'geometry_summary': (t_geometry_summary, 'The input surface of a case: patches (triangles, area, '
                         'bounding box, edge lengths, target wall cell size), open/non-manifold edges, '
                         'sharp edges per patch and patch junctions with their turn angles.',
                         CASE | {'featureAngle': {'type': 'number'}}, ['case']),
    'geometry_gaps': (t_geometry_gaps, 'Narrow gaps between two patches (a, b), from one patch (a) to '
                      'all others, or the narrowest over all pairs: gap widths where the patches face '
                      'each other, locations, and how many target-size cells fit across.',
                      CASE | {'a': {'type': 'string'}, 'b': {'type': 'string'},
                              'top': {'type': 'integer'}}, ['case']),
    'geometry_measure': (t_geometry_measure, 'Distance between a and b, each a point [x,y,z] or a '
                         'patch name; returns the closest points.',
                         CASE | {'a': {}, 'b': {}}, ['case', 'a', 'b']),
    'geometry_at': (t_geometry_at, 'What is near a point [x,y,z]: patches within radius (default 3 '
                    'target cells) with distance, closest point and normal, and the nearest sharp '
                    'edge or patch junction.',
                    CASE | {'point': {'type': 'array', 'items': {'type': 'number'}},
                            'radius': {'type': 'number'}}, ['case', 'point']),
    'viewer': (t_viewer, "Show things in the user's 3D view with your reply: action highlight "
               "(patches: names), marker (points: [[x,y,z],...], labels), camera (at: [x,y,z], fly "
               "there; or exactly: position, target, up [x,y,z] and fov; or look: +x|-x|+y|-y|+z|-z, "
               "the whole view seen along that direction; or view: the name of a saved view of the "
               "case, see results_view), getCamera (the camera when the user last wrote: position, "
               "target, up, fov), clear, or proposeShape (shape: {dict: objectRefinements|anisotropicSources, "
               "name, fields: {type: box|cone|sphere|..., centre, lengthX, ..., cellSize}}) - a "
               "refinement shape the user sees, can drag, and applies or rejects as a pending edit. "
               "Results tab: layers (layers: [{kind: patches|slice|iso|streamlines|vectors, field (a field id of "
               "results_info or the Results tab, e.g. p, or turbo:MaRel / turbo:loss once the turbomachinery setup is "
               "kept), patches, axis x|y|z with at (a coordinate) or pos (0-1), normal, of and value (iso), seed (a "
               "patch, or 'tipgap': leakage paths over a blade tip), count, opacity, meshLines (slice: the cell edges), range [lo, hi]}], replace "
               "(default true), cmap (viridis, coolwarm, ...), levels); picture (the picture style and a PNG into "
               "<case>/pictures/ as the Picture dialog: style true, colours grey|pastel, background white|dark, "
               "width and height (px) or scale 1-4, fill (frame tightly, default true), look, view (a saved view), "
               "camera {position, target, up}, repeat (copies of the sector round the axis, or 'wheel'), frame "
               "(frame the view on screen), tab (mesher|results), hide (mesh patches left out, in the mesher tab: e.g. "
               "shroud, inlet, outlet, periodic_1, periodic_2 for the blades and hub), flat (colours unlit, exactly as in "
               "the scale), time (the solution time on the picture, default false), save (the file name)); a layer may "
               "carry its own cmap (e.g. plasma, magma_r reversed): each coloured quantity gets its own scale. Mesh tab: "
               "slice (axis x|y|z or normal [nx,ny,nz]; at [x,y,z] a point on the plane or position (distance along the "
               "normal); mode cells|section; colour faces|skewness|nonOrtho|faceTets|logVolume|plain (in the picture style "
               "the cells are grey with thin edges unless a quality is chosen); clip (cut the surfaces away on the far "
               "side); hide true takes the slice away). Actions run in order after your reply.",
               {'action': {'type': 'string'}, 'patches': {'type': 'array', 'items': {'type': 'string'}},
                'points': {'type': 'array'}, 'labels': {'type': 'array', 'items': {'type': 'string'}},
                'at': {'type': 'array', 'items': {'type': 'number'}}, 'shape': {'type': 'object'},
                'position': {'type': ['array', 'number'], 'items': {'type': 'number'}},
                'target': {'type': 'array', 'items': {'type': 'number'}},
                'up': {'type': 'array', 'items': {'type': 'number'}}, 'fov': {'type': 'number'},
                'look': {'type': 'string'}, 'view': {'type': 'string'},
                'layers': {'type': 'array', 'items': {'type': 'object'}}, 'replace': {'type': 'boolean'},
                'cmap': {'type': 'string'}, 'levels': {'type': 'integer'},
                'style': {'type': 'boolean'}, 'colours': {'type': 'string'}, 'background': {'type': 'string'},
                'scale': {'type': 'number'}, 'width': {'type': 'integer'}, 'height': {'type': 'integer'},
                'fill': {'type': 'boolean'}, 'camera': {'type': 'object'}, 'repeat': {'type': ['integer', 'string']}, 'frame': {'type': 'boolean'},
                'save': {'type': 'string'}, 'tab': {'type': 'string'},
                'hide': {'type': ['array', 'boolean'], 'items': {'type': 'string'}}, 'flat': {'type': 'boolean'},
                'time': {'type': 'boolean'}, 'axis': {'type': 'string'}, 'normal': {'type': 'array', 'items': {'type': 'number'}},
                'mode': {'type': 'string'}, 'colour': {'type': 'string'}, 'clip': {'type': 'boolean'},
                'note': {'type': 'string'}}, ['action']),
    'new_case': (t_new_case, "Start a NEW case from a geometry file, as the GUI's New case does (only after the user "
                 "agreed): file (.stl .fms .ftr .obj .vtk; copied into the case, the original is not touched), name (the "
                 "case becomes <work root>/<name>), template: blank (cell sizes from the geometry's size, patch types "
                 "guessed from the names) or a case whose settings to copy.",
                 {'file': {'type': 'string'}, 'name': {'type': 'string'}, 'template': {'type': 'string'}}, ['file', 'name']),
    'prep_inspect': (_guarded(t_prep_inspect), 'Pre-processing (the Pre-processor tab), look only: reads a geometry file (file) '
                     "or a case's surface (case): patches (name, type, triangles, area), size, checks (open and non-manifold "
                     'edges, collapsed and repeated triangles). With ops: the result of applying them, as a preview '
                     '(nothing written). ops: [{op, ...arguments}] in order, op one of: scale {factor}, translate {vector}, '
                     'rotate {axis: x|y|z|[x,y,z], angle (deg), origin}, mirror {axis, position, keep}, rename_patch {patch, '
                     'name}, set_type {patch, type: wall|patch|symmetryPlane|symmetry|cyclic|wedge|empty}, merge_patches '
                     '{patches, name}, delete_patch {patch}, split_by_angle {patch, angle}, split_in_region {patch, p0, p1, radius, inner_radius, name, type}, split_thin {patch, thickness, name, type: the part thinner than that}, split_bodies {patches}, flip_patch '
                     '{patch}, pattern {patches, count, vector | axis and angle, origin, separate}, boolean {operation: '
                     'union|difference|intersection, a: [patches], b: [patches], name}, add_file {path, prefix, type}, add_box '
                     '{min, max, name, faces: 6 names (xMin xMax yMin yMax zMin zMax; a name repeated: those faces are one patch), type}, add_sphere {centre, radius, name, type}, add_cylinder {p0, p1, '
                     'radius, name, ends: 2 names, type}, add_airfoil {code (NACA 4 digits, e.g. "0012"), chord, z0, z1 '
                     '(span between two planes), alpha (deg, nose up about pivot x chord), pivot, origin, points, blunt, '
                     'names: [upper, lower, base, tip], type} (with nothing open it starts a new geometry), weld '
                     '{tolerance}, fill_holes {max_size, name}, cut_plane {axis, position, keep: +|-, cap, name, type}.',
                     {'file': {'type': 'string'}, 'case': {'type': 'string'},
                      'ops': {'type': 'array', 'items': {'type': 'object'}}}, []),
    'prep_apply': (_guarded(t_prep_apply), 'Pre-processing with a result (only after the user agreed): file or case and ops as '
                   'in prep_inspect, the result written as <work root>/.preprocess/<name>.fms (format: fms or stl), where the '
                   "Pre-processor tab's export puts it, and with newCase a NEW case <work root>/<name> made from it (template: "
                   'blank or a case whose settings to copy). The original file is never changed; an existing file or case is '
                   'never replaced.',
                   {'file': {'type': 'string'}, 'case': {'type': 'string'},
                    'ops': {'type': 'array', 'items': {'type': 'object'}}, 'name': {'type': 'string'},
                    'format': {'type': 'string', 'enum': ['fms', 'stl']}, 'featureAngle': {'type': 'number'},
                    'newCase': {'type': 'boolean'}, 'template': {'type': 'string'}}, ['name']),
    'solver_get': (_guarded(t_solver_get), 'The flow-solver setup of a meshed case as the Solve tab shows it: sections '
                   '(physics, fluid, initial, numerics, run, monitors, scenes: the views set up in the Results tab to be '
                   'recorded during the run, with their interval and disk estimate, ...) with each field\'s path, label, value, unit and '
                   "choices; each patch's boundary condition (role) and values; the problems (errors stop the case files "
                   "being written); how the case's walls were meshed. section=<id or patch name>: those fields with help "
                   'and choice labels.',
                   CASE | {'section': {'type': 'string'}}, ['case']),
    'solver_explain': (_guarded(t_solver_explain), 'Help for one solver setting of a case (path as solver_get gives it, e.g. '
                       'physics.turbulence, boundaries.inlet.U, boundaries.inlet.role): help, unit, limits, choices with '
                       'their meaning.', CASE | {'path': {'type': 'string'}}, ['case', 'path']),
    'solver_problems': (_guarded(t_solver_problems), 'What stops the solver setup of a case from being written (errors) and '
                        'what deserves a second look (warnings).', CASE, ['case']),
    'solver_status': (_guarded(t_solver_status), 'The flow run of a case: running or not, state, steps, computing time, first '
                      'and last residual per field, Courant number, last monitored values (forces and coefficients, mass '
                      'flows and balance, pressures, temperatures, heat), the steady stop (a steady run ends when the '
                      'monitored values settle), last log lines; for a run in stages the stage running (stage) and one row per '
                      'finished stage or sweep point (stageRows: rpm, value, iterations, result time, converged, mass flow, '
                      'performance), as recorded in .solver/stages.json.', CASE, ['case']),
    'solver_periodic_check': (_guarded(t_solver_periodic_check), 'The periodic sides of a sector (a rotor passage) of a case, '
                              'changing nothing: the patches that can be one, the pairs their names suggest, the axis of the '
                              'Rotation section, and for the pair a, b (default: the first suggested) the angle and the order '
                              'measured on the mesh (which side turned by how much about the axis lands on the other, sectors in '
                              'a turn, areas and radii of both sides, mismatch notes). axis/origin: three numbers to use another axis.',
                              CASE | {'a': {'type': 'string'}, 'b': {'type': 'string'}, 'axis': {'type': 'array', 'items': {'type': 'number'}},
                                      'origin': {'type': 'array', 'items': {'type': 'number'}}}, ['case']),
    'solver_periodic_join': (_guarded(t_solver_periodic_join), 'Join the two periodic sides a and b of a sector by a rotational '
                             'non-conformal couple (only after the user agreed; it changes the mesh of the case): the angle and the '
                             'order are measured on the mesh (a given angle is checked against it), about the axis of the Rotation '
                             'section unless axis/origin are given; the coverage is checked (each side covered by the other on '
                             'average to 99.9 %, allowPartial: 50 %). Afterwards the couple\'s patches periodic_on_<a>/<b> and '
                             'nonConformalError_on_<a>/<b> are set by the mesh and a, b keep role slidingInterface for what is not '
                             'covered. Refused while the solver runs. Then solver_write.',
                             CASE | {'a': {'type': 'string'}, 'b': {'type': 'string'}, 'angle': {'type': 'number'},
                                     'axis': {'type': 'array', 'items': {'type': 'number'}},
                                     'origin': {'type': 'array', 'items': {'type': 'number'}}, 'allowPartial': {'type': 'boolean'}},
                             ['case', 'a', 'b']),
    'solver_set': (_guarded(t_solver_set), 'Change solver settings of a case in place (only after the user agreed): values '
                   '{path: value, ...}, paths from solver_get; a patch\'s condition is boundaries.<patch>.role (role periodic with '
                   'boundaries.<patch>.partner marks the two periodic sides of a sector; solver_periodic_join joins them); a recorded '
                   'view\'s interval scenes.<name>.every (steps | time), .steps, .interval, .record. A steady run in stages: '
                   'run.stageList [{speed: % of physics.rotationRpm, value: number or "" (keeps the one before), iterations, '
                   'steady: may end sooner when steady}, ...] (switches run.staged on), run.stageTarget "<patch>.<key>" (the one '
                   'boundary value the stages and the sweep set, such as the outlet\'s back pressure), run.sweep true with '
                   'run.sweepValues [numbers] (in order), run.sweepIterations, run.sweepSteady; solver_start then goes through '
                   'all of them, each from the result of the one before. Applied in '
                   'order, all or nothing; an invalid value is refused with the reason. Returns what changed (with knock-on '
                   'changes), fields that appeared or disappeared, the problems afterwards. Saved in the setup the Solve tab '
                   'shows; no OpenFOAM file is written (solver_write).',
                   CASE | {'values': {'type': 'object'}}, ['case', 'values']),
    'solver_write': (_guarded(t_solver_write), 'Write the OpenFOAM case files (0/, constant/, system/) from the setup, as the '
                     "Solve tab's Write does; mesh patch types are set to suit the conditions. Refused while the setup has "
                     'errors (it says which) or the solver runs. Files the user took over by hand are left alone.',
                     CASE, ['case']),
    'solver_start': (_guarded(t_solver_start), 'Start the flow solver on a case in the background (only after the user agreed). '
                     'It uses the number of cores set in the setup (run.cores) for the whole run: say so and check it first. '
                     'Continues from the latest saved results if there are any. Refused while a run is going, while the setup '
                     'has errors, or when the case files do not match the setup (solver_write first). Follow with '
                     'solver_status.', CASE, ['case']),
    'solver_stop': (_guarded(t_solver_stop), 'Stop the flow run of a case: how "save" (default: writes the current state, '
                    'then stops) or "abort" (stops at once, unsaved).',
                    CASE | {'how': {'type': 'string', 'enum': ['save', 'abort']}}, ['case']),
    'debug_pin': (t_debug_pin, 'Pin elements with a note (or remove=<pin id>).',
                  CASE | {'cells': {'type': 'array', 'items': {'type': 'integer'}},
                          'faces': {'type': 'array', 'items': {'type': 'integer'}},
                          'rings': {'type': 'integer'}, 'check': {'type': 'string'},
                          'note': {'type': 'string'}, 'at': {'type': 'array'},
                          'remove': {'type': 'string'}}, ['case']),
}


# ------------------------------------------------------------- protocol ----

# Access levels. MESHER_ACCESS=read: look, explain and preview changes only
# (propose_change and prep_inspect write nothing). MESHER_ACCESS=write (default for
# direct MCP use): also create cases (apply_change, new_case, prep_apply), run the
# mesher, pin, change and write a case's solver setup and start or stop its flow run.
# MESHER_ACCESS=full (only the GUI's assistant, when the user chose it): also the abilities of abilities.py: scripts of its own
# in a locked room, reading web pages, GitHub (each time with the user's yes on the page), notes, waiting for long runs.
# MESHER_AI=1 marks an AI client: it may never overwrite an existing mesh (a human decision).
READ_TOOLS = {'layer_coverage',
              'list_cases', 'get_settings', 'explain_setting', 'validate', 'propose_change',
              'run_status', 'quality_report', 'locate', 'compare_runs', 'debug_catalog',
              'debug_probe', 'debug_pins', 'app_help', 'geometry_summary', 'geometry_gaps',
              'geometry_measure', 'geometry_at', 'viewer',
              'prep_inspect', 'solver_get', 'solver_explain', 'solver_problems', 'solver_status',
              'solver_periodic_check'}

# the Results tab's turbomachinery views (results_tools.py)
sys.path.insert(0, str(Path(__file__).resolve().parent))
import results_tools  # noqa: E402
_rt_tools, _rt_read = results_tools.bind(sys.modules[__name__])
TOOLS.update(_rt_tools)
READ_TOOLS |= _rt_read
# the lists of a solver setup, and looking at pictures (form_tools.py)
import form_tools  # noqa: E402
_ft_tools, _ft_read = form_tools.bind(sys.modules[__name__])
TOOLS.update(_ft_tools)
READ_TOOLS |= _ft_read
# scripts, web, GitHub, notes, waiting (abilities.py)
import abilities  # noqa: E402
_ab_tools, FULL_TOOLS = abilities.bind(sys.modules[__name__])
TOOLS.update(_ab_tools)
ACCESS = ('read', 'write', 'full')


def allowed_tools(access=None):
    access = access or os.environ.get('MESHER_ACCESS', 'write')
    return [n for n in TOOLS if n in READ_TOOLS or access == 'full' or (access == 'write' and n not in FULL_TOOLS)]


def tool_list(access=None):
    names = allowed_tools(access)
    return [{'name': n, 'description': d,
             'inputSchema': {'type': 'object', 'properties': props, 'required': req}}
            for n, (_, d, props, req) in TOOLS.items() if n in names]


def handle(msg):
    method, mid = msg.get('method'), msg.get('id')
    params = msg.get('params') or {}
    if mid is None:
        return None  # notification (e.g. notifications/initialized)
    if method == 'initialize':
        asked = params.get('protocolVersion')
        version = asked if asked in PROTOCOL_VERSIONS else PROTOCOL_VERSIONS[0]
        result = {'protocolVersion': version, 'capabilities': {'tools': {}},
                  'serverInfo': {'name': 'mesher', 'version': '0.1'},
                  'instructions': 'cfMesh-based mesher. Start with list_cases or '
                                  'quality_report; change settings with propose_change '
                                  'then apply_change (always a new case folder). '
                                  'Geometry preparation: prep_inspect, prep_apply, new_case. '
                                  'Flow solver: solver_get and solver_problems first, then '
                                  'solver_set, solver_write, solver_start, solver_status. '
                                  'Periodic sides of a sector: solver_periodic_check, '
                                  'then solver_periodic_join.'}
    elif method == 'ping':
        result = {}
    elif method == 'tools/list':
        result = {'tools': tool_list()}
    elif method == 'tools/call':
        name, args = params.get('name'), params.get('arguments') or {}
        if name not in allowed_tools():
            return {'jsonrpc': '2.0', 'id': mid,
                    'error': {'code': -32602, 'message': 'tool %s is not available '
                              '(unknown, or not allowed at this access level)' % name}}
        try:
            value = TOOLS[name][0](args)
            image = value.pop(form_tools.IMAGE, None) if isinstance(value, dict) else None
            result = {'content': [{'type': 'text', 'text': json.dumps(value, indent=1, default=str)}],
                      'isError': False}
            if image:
                result['content'].append({'type': 'image', 'data': image['data'], 'mimeType': image['mime']})
        except (ToolError, KeyError, OSError, ValueError) as e:
            result = {'content': [{'type': 'text', 'text': 'error: %s' % e}], 'isError': True}
    else:
        return {'jsonrpc': '2.0', 'id': mid,
                'error': {'code': -32601, 'message': 'method not found: %s' % method}}
    return {'jsonrpc': '2.0', 'id': mid, 'result': result}


def main():
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except json.JSONDecodeError:
            continue
        reply = handle(msg)
        if reply is not None:
            sys.stdout.write(json.dumps(reply) + '\n')
            sys.stdout.flush()


if __name__ == '__main__':
    main()
