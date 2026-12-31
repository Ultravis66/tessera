# SPDX-License-Identifier: GPL-3.0-or-later
"""The files of a case, so that nothing a person has made gets lost.

    what the setup wrote        .solver/written.json     {file: checksum}: what the setup writes over or takes away
    what was there before       .solver/before/<time>/   a copy of every file replaced or removed, with list.json
    a case as it is             foreign(), describe()    set up by hand or by a tutorial, not by the form
    test the files              dry_run()                one small time step in a copy (.solver/test)

Every place that writes files of a case goes through put(); nothing is written outside the case folder. A file or folder
of the case that is a link to somewhere else is made the case's own first (own_path), the place it led to stays as it is.

    casefiles.py mark <case>    after setFields, potentialFoam or a mapped start changed the fields in 0/: those the
                                setup wrote are still its own (the run script calls this)
"""
import hashlib
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.append(str(Path(__file__).resolve().parent))
from crash_hints import AS_ROOT, CODE_AS_ROOT  # noqa: E402

FOLDERS = ('0', 'constant', 'system')
OURS = 'Written by the solver setup of the mesher GUI'      # in the head of every file the setup writes
KEEP = 20                       # sets kept that hold nothing but the setup's own files; one with a person's file stays
BIG = 5000000                   # bytes: a field file the setup's own run made this large is not copied
SHOWN = 2000000                 # bytes: a larger file is shown from its start, and not edited


class FilesError(Exception):
    pass


# --------------------------------------------------------------------- paths --
def check_name(name):
    """The name of a file below 0/, constant/ or system/, cleaned; anything else is refused."""
    name = str(name or '').replace('\\', '/').strip()
    parts = name.split('/')
    if len(parts) < 2 or parts[0] not in FOLDERS or any(p in ('', '.', '..') or p != p.strip() for p in parts) \
            or re.search(r'[\x00-\x1f:*?"<>|]', name):
        raise FilesError('not a file below 0/, constant/ or system/: %s' % (name or '(no name)'))
    return name


def inside(case, path):
    """Does the path, links followed, lie in the case folder?"""
    root = Path(case).resolve()
    p = Path(path).resolve()
    return p == root or root in p.parents


def is_mesh(name):
    return 'polyMesh' in name.split('/')


def readable(case, name):
    """The path of a file to show."""
    name = check_name(name)
    p = Path(case) / name
    if not inside(case, p):
        raise FilesError('%s is a link to a file outside the case' % name)
    return p


def own_path(case, name):
    """The path of a file about to be written. Where it, or a folder on the way, is a link out of the case, the link is
    replaced: a folder by one of the case holding links to what was in it, a file by a copy."""
    root, p = Path(case).resolve(), Path(case)
    parts = check_name(name).split('/')
    for i, part in enumerate(parts):
        p = p / part
        if not p.is_symlink() or inside(root, p):
            continue
        there = p.resolve()
        tmp = p.with_name(p.name + '.own')
        if there.is_dir():
            tmp.mkdir()
            for c in there.iterdir():
                (tmp / c.name).symlink_to(c)
        elif there.is_file():
            shutil.copy2(there, tmp)
        p.unlink()
        if tmp.exists():
            tmp.rename(p)
        elif i < len(parts) - 1:
            p.mkdir()
    p.parent.mkdir(parents=True, exist_ok=True)
    if not inside(root, p):
        raise FilesError('not inside the case: %s' % name)
    return p


def _write(p, data):
    """Whole or not at all: a full disk or a stopped program leaves the old file."""
    tmp = p.with_name('.%s.part' % p.name)
    try:
        tmp.write_bytes(data)
        if p.exists():
            shutil.copymode(p, tmp)
        os.replace(tmp, p)
    finally:
        if tmp.exists():
            tmp.unlink()


# --------------------------------------------------------- what the setup wrote --
def _record_file(case):
    return Path(case) / '.solver' / 'written.json'


def record(case):
    """{file: checksum} of what the setup wrote, or None for a case written before this list was kept."""
    try:
        return json.loads(_record_file(case).read_text())['files']
    except (OSError, ValueError, KeyError):
        return None


def _save_record(case, files):
    f = _record_file(case)
    f.parent.mkdir(exist_ok=True)
    _write(f, (json.dumps({'files': files}, indent=0, sort_keys=True) + '\n').encode())


def checksum(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def has_our_head(path):
    try:
        with open(path, 'rb') as f:
            return OURS.encode() in f.read(600)
    except OSError:
        return False


def written_by_setup(case, name, known=None):
    """Did the setup write this file at some time? Only such a file is ever taken away by it."""
    known = record(case) if known is None else known
    return name in known if known is not None else has_our_head(Path(case) / name)


def untouched(case, name, known=None):
    """Is the file still just as the setup wrote it? (Without a record nobody can tell: no.)"""
    known = record(case) if known is None else known
    p = Path(case) / name
    return bool(known and name in known and p.is_file() and checksum(p) == known[name])


def mark(case, folder='0/'):
    """The fields the setup wrote were changed by its own run (setFields, potentialFoam): still its own."""
    known = record(case)
    if known is None:
        return
    for name in known:
        p = Path(case) / name
        if name.startswith(folder) and p.is_file():
            known[name] = checksum(p)
    _save_record(case, known)


def forget(case, name):
    """The file is a person's now."""
    known = record(case)
    if known is not None and known.pop(name, None):
        _save_record(case, known)


class machine_edit:
    """with machine_edit(case, 'system/controlDict'): ... an entry changed by the GUI (stopAt) leaves a file the setup's.
    Of a person's file a copy is kept first."""

    def __init__(self, case, name, why='Run'):
        self.case, self.name, self.why = case, name, why

    def __enter__(self):
        self.ours = untouched(self.case, self.name)
        if not self.ours:
            keep_once(self.case, self.name, self.why)

    def __exit__(self, *a):
        p = Path(self.case) / self.name
        if self.ours and p.is_file():
            known = record(self.case) or {}
            known[self.name] = checksum(p)
            _save_record(self.case, known)


# --------------------------------------------------------- what was there before --
def _before(case):
    return Path(case) / '.solver' / 'before'


def sets(case):
    """The kept sets, the newest first: [{id, time, why, files: [{name, what, person, size, note?}], new: [...], keep}]."""
    out = []
    root = _before(case)
    # (several in one second: 20261229-023812, -2 ... -10)
    age = lambda d: [int(w) if w.isdigit() else 0 for w in (d.name + '-1').split('-')[:3]]     # noqa: E731
    for d in sorted((q for q in root.iterdir() if not q.name.startswith('.')), key=age, reverse=True) if root.is_dir() else []:
        try:
            out.append(dict(json.loads((d / 'list.json').read_text()), id=d.name))
        except (OSError, ValueError):
            continue
    return out


def keep_before(case, replaced=(), removed=(), new=(), why='', keep=None):
    """Copies of the files that are about to be replaced or removed. new: the files that were not there (taken away again
    when the whole set is put back); keep: the case was in the mode "Keep as it is". -> the set's id, or None."""
    case = Path(case)
    known = record(case)
    todo = [(n, 'replaced') for n in replaced] + [(n, 'removed') for n in removed]
    todo = [(n, what) for n, what in todo if (case / n).is_file()]
    if not todo:
        return None
    root = _before(case)
    root.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime('%Y%m%d-%H%M%S')
    # (more in the same second are numbered on from the highest: the name of one cleared meanwhile would count as old)
    same = [int((q.name.split('-') + ['1'])[2]) for q in root.glob(stamp + '*')]
    d = root / ('%s-%d' % (stamp, max(same) + 1) if same else stamp)
    # the same contents kept earlier: a second name for that copy, no space
    have = {}
    for s in reversed(sets(case)):
        for f in s['files']:
            if f.get('sum') and (root / s['id'] / f['name']).is_file():
                have[f['sum']] = root / s['id'] / f['name']
    part = root / ('.part-' + d.name)
    part.mkdir()
    rows = []
    try:
        for name, what in todo:
            src, dst = case / name, part / name
            size, total = src.stat().st_size, checksum(src)
            ours = bool(known and known.get(name) == total)
            row = {'name': name, 'what': what, 'person': not ours, 'size': size, 'sum': total}
            if ours and size > BIG:
                row['note'] = 'not kept: %.0f MB of field data generated by the run' % (size / 1e6)
                row.pop('sum')
            else:
                dst.parent.mkdir(parents=True, exist_ok=True)
                try:
                    os.link(have[total], dst)
                except (KeyError, OSError):
                    shutil.copy2(src, dst)
                have[total] = dst
            rows.append(row)
        (part / 'list.json').write_text(json.dumps({'time': time.strftime('%Y-%m-%d %H:%M:%S'), 'why': why, 'files': rows,
                                                    'new': [q for q in new if not (case / q).exists()], 'keep': bool(keep)}, indent=1))
        part.rename(d)
    except Exception:
        shutil.rmtree(part, ignore_errors=True)         # (only the half-made copies: the case's own files are untouched)
        raise
    # the oldest sets with nothing but the setup's own files go; what a person made is never thrown away
    plain = [s['id'] for s in sets(case) if not any(f['person'] for f in s['files']) and not s.get('keep')]
    for old in plain[KEEP:]:
        shutil.rmtree(root / old)
    return d.name


# what the program itself changes in a file while a case runs (start, stop, continue, more cores)
RUN_ENTRIES = ('stopAt', 'startFrom', 'numberOfSubdomains', 'maxCo')


def keep_once(case, name, why):
    """A copy before the program changes one of its entries (RUN_ENTRIES) in a person's file; none when the last copy
    differs from the file in nothing but those entries (else every start and stop would add one)."""
    def rest(p):
        return re.sub(r'(?m)^[ \t]*(?:%s)\s+[^;{}]*;[ \t]*\n?' % '|'.join(RUN_ENTRIES), '', p.read_text(errors='surrogateescape')).rstrip()

    p = Path(case) / name
    if not p.is_file():
        return None
    for s in sets(case):
        if name in [f['name'] for f in s['files']]:
            last = _before(case) / s['id'] / name
            if last.is_file() and rest(last) == rest(p):
                return None
            break
    return keep_before(case, [name], why=why)


def put(case, files, remove=(), why='', keep=None, extra=()):
    """Write the files {name: text} and take away those in remove. What this changes is kept first; if that fails (a full
    disk) nothing is written. extra: other files the caller is going to change. -> the id of the set kept, or None."""
    case = Path(case)
    paths = {}
    for name in files:
        paths[name] = own_path(case, name)
    for name in list(remove) + list(extra):
        if (case / name).is_file() or (case / name).is_symlink():
            own_path(case, name)
    changed = [n for n, p in paths.items() if p.is_file() and p.read_bytes() != files[n].encode()]
    kept = keep_before(case, changed + [n for n in extra if n not in changed], remove, [n for n, p in paths.items() if not p.exists()], why, keep)
    known = record(case)
    if known is None:
        # the first time this list is made for the case: what the setup wrote earlier shows its head
        known = {n: '' for n in listing_names(case) if has_our_head(case / n)}
    for name in remove:
        if (case / name).is_file():
            (case / name).unlink()
        known.pop(name, None)
    for name, text in files.items():
        _write(paths[name], text.encode())
        known[name] = hashlib.sha256(text.encode()).hexdigest()
    _save_record(case, known)
    return kept


def put_back(case, stamp, name=None):
    """Put one file of a kept set back, or the whole set: then the files that were new at that time go as well. What is
    there now is kept first. -> {files, removed, keep, kept}."""
    case = Path(case)
    s = next((q for q in sets(case) if q['id'] == stamp), None)
    if s is None:
        raise FilesError('no files kept under %s' % stamp)
    root = _before(case) / stamp
    rows = [f for f in s['files'] if name in (None, f['name'])]
    if not rows:
        raise FilesError('%s is not in this set' % name)
    rows = [f for f in rows if (root / f['name']).is_file()]
    if not rows:
        raise FilesError('no backup copy of %s exists' % (name or 'these files'))
    data = {f['name']: (root / f['name']).read_bytes() for f in rows}
    known = record(case) or {}
    gone = [n for n in s.get('new') or [] if name is None and n in known and (case / n).is_file()]
    kept = keep_before(case, [n for n in data if (case / n).is_file() and (case / n).read_bytes() != data[n]], gone,
                       [n for n in data if not (case / n).exists()], 'Restored the files of ' + s['time'])
    for n in gone:
        own_path(case, n).unlink()
        known.pop(n, None)
    for n, b in data.items():
        _write(own_path(case, n) if n.split('/')[0] in FOLDERS else case / n, b)
        known.pop(n, None)
    _save_record(case, known)
    return {'files': sorted(data), 'removed': gone, 'keep': bool(s.get('keep')) and name is None, 'kept': kept}


# --------------------------------------------------------------------- the tree --
def listing_names(case):
    """All files below 0/, constant/ and system/, without the mesh and the GUI's own setup file."""
    case, out = Path(case), []
    for top in FOLDERS:
        for d, folders, names in os.walk(case / top, followlinks=False):
            rel = Path(d).relative_to(case).as_posix()
            folders[:] = sorted(f for f in folders if f not in ('polyMesh', 'meshes', 'extendedFeatureEdgeMesh', 'fvMesh') and not f.startswith('.'))
            for n in sorted(names):
                if not n.startswith('.') and rel + '/' + n not in ('system/solverSetup.json',):
                    out.append(rel + '/' + n)
    return out


def is_text(path):
    with open(path, 'rb') as f:
        return b'\0' not in f.read(SHOWN)              # (a binary field starts as text: its data may come late)


def tree(case, generated=None, manual=()):
    """The files of the case for the page: [{name, size, state}] with state 'same' (as the setup writes it), 'changed'
    (another text than the setup would write), 'missing' (the setup would write it), 'manual' (a person's version) or
    'other' (nothing to do with the setup). generated None: a case kept as it is."""
    case = Path(case)
    rows, seen = [], set()
    for name in listing_names(case):
        p = case / name
        try:
            size, link = p.stat().st_size, not inside(case, p)
        except OSError:
            rows.append({'name': name, 'size': 0, 'state': 'other', 'note': 'a broken link'})
            continue
        if generated is None or name not in generated:
            state = 'manual' if name in manual and generated is not None else 'other'
        else:
            state = 'same' if size == len(generated[name].encode()) and p.read_bytes() == generated[name].encode() else 'changed'
        row = {'name': name, 'size': size, 'state': state}
        if link:
            row['note'] = 'a link to a file outside the case'
        rows.append(row)
        seen.add(name)
    for name in generated or {}:
        if name not in seen:
            rows.append({'name': name, 'size': 0, 'state': 'missing'})
    return sorted(rows, key=lambda r: (FOLDERS.index(r['name'].split('/')[0]), r['name'].count('/'), r['name']))


def read(case, name):
    """{name, text, size, whole, edit}: a file to show."""
    p = readable(case, name)
    if not p.is_file():
        raise FilesError('%s does not exist' % name)
    size = p.stat().st_size
    if not is_text(p):
        return {'name': name, 'text': '', 'size': size, 'whole': False, 'edit': False, 'note': 'not a text file (for example a binary field)'}
    with open(p, 'rb') as f:
        data = f.read(SHOWN)
    whole = size <= SHOWN
    try:
        text, edit = data.decode('utf-8'), whole
    except UnicodeDecodeError:
        text, edit = data.decode('latin-1'), False      # (saving would change the characters it could not read)
    note = None if edit else 'only the beginning is shown (%.0f MB): it cannot be edited here' % (size / 1e6) if not whole else 'not in UTF-8: it cannot be edited here'
    return {'name': name, 'text': text, 'size': size, 'whole': whole, 'edit': edit, 'note': note}


def read_kept(case, stamp, name):
    """The same for a kept copy."""
    s = next((q for q in sets(case) if q['id'] == stamp), None)
    if s is None or name not in [f['name'] for f in s['files']]:
        raise FilesError('no copy of %s in this backup' % name)
    p = _before(case) / stamp / name
    if not p.is_file():
        raise FilesError('no backup copy of %s exists' % name)
    if not is_text(p) or p.stat().st_size > SHOWN:
        return {'name': name, 'text': '', 'size': p.stat().st_size, 'note': 'too large or not a text file'}
    return {'name': name, 'text': p.read_text(errors='replace'), 'size': p.stat().st_size}


def save(case, name, text, new=False):
    """A person's edit: the old text is kept, the file written, and from now on it is theirs."""
    name = check_name(name)
    if is_mesh(name) or name == 'system/solverSetup.json':
        raise FilesError('%s cannot be edited here' % name)
    p = Path(case) / name
    if p.is_dir():
        raise FilesError('%s is a folder' % name)
    if new and p.exists():
        raise FilesError('%s exists already' % name)
    p = own_path(case, name)
    keep_before(case, [name] if p.is_file() and p.read_bytes() != text.encode() else [], why='Edited: ' + name)
    _write(p, text.encode())
    forget(case, name)
    return p


def delete(case, name):
    """Take a file away (a copy is kept)."""
    name = check_name(name)
    if is_mesh(name) or name == 'system/solverSetup.json' or not (Path(case) / name).is_file():
        raise FilesError('%s cannot be removed here' % name)
    p = own_path(case, name)                            # (a folder that is a link: the file outside the case stays)
    kept = keep_before(case, removed=[name], why='Removed: ' + name)
    p.unlink()
    forget(case, name)
    return kept


# --------------------------------------------------------------- what a case is --
def strip_comments(text):
    text = re.sub(r'/\*.*?\*/', ' ', text, flags=re.S)
    return re.sub(r'//[^\n]*', '', text)


def _text(case, name):
    p = Path(case) / name
    try:
        return strip_comments(p.read_text(errors='replace')) if p.is_file() else ''
    except OSError:
        return ''


def entry(text, key):
    m = re.search(r'(?:^|[\s;{}])%s\s+([^;{}]+);' % re.escape(key), text)
    return m.group(1).strip().strip('"') if m else None


PHYSICS_FILES = ('physicalProperties', 'thermophysicalProperties', 'transportProperties', 'phaseProperties', 'momentumTransport',
                 'turbulenceProperties', 'combustionProperties', 'thermophysicalTransport')


def foreign(case):
    """Was this case set up by somebody else than the form? It has fields or physical properties without the form's head,
    and no saved setup. (controlDict and fvSchemes do not count: every case the mesher makes has them.)"""
    return not (Path(case) / 'system' / 'solverSetup.json').exists() and not_ours(case)


def not_ours(case):
    """Are there fields or physical properties in the case that the setup did not write?"""
    case = Path(case)
    found = []
    for name in listing_names(case):
        top, _, rest = name.partition('/')
        if top == '0' or (top == 'constant' and rest.split('/')[-1].split('.')[0] in PHYSICS_FILES):
            found.append(name)
    return any(not has_our_head(case / n) for n in found)


def script_program(case):
    """The solver program (icoFoam, mhdFoam) that the case's own script runs, or ''."""
    for name in ('Allrun', 'Allrun.pre'):
        p = Path(case) / name
        if p.is_file():
            m = re.search(r'^\s*(?:runApplication|runParallel)?\s*((?!foam|potentialFoam)\w+Foam)\s*(?:$|[&|>#])', p.read_text(errors='replace'), re.M)
            if m:
                return m.group(1)
    return ''


NO_PROGRAM = 'system/controlDict names no solver: this case is for mesh generation only. To run a flow on it, add the entry solver (for example: solver incompressibleFluid;) and the files it needs'


def describe(case):
    """What the files say the case is: {solver, program, regions, phases, fields, turbulence, time, set_fields, script}."""
    case = Path(case)
    control = _text(case, 'system/controlDict')
    solver, application = entry(control, 'solver'), entry(control, 'application')
    m = re.search(r'\bregionSolvers\s*\{([^{}]*)\}', control)
    regions = dict(re.findall(r'([\w.]+)\s+(\w+)\s*;', m.group(1))) if m else {}
    if regions:
        program = 'foamMultiRun'
    elif application or solver:
        program = application or 'foamRun'
    else:
        program = script_program(case)                  # (an older program with a name of its own, or a case for a mesh only)
    m = re.search(r'\bphases\s*\(([^()]*)\)', _text(case, 'constant/phaseProperties'))
    phases = m.group(1).split() if m else []
    fields, start = [], case / '0'
    for n in listing_names(case):
        if n.startswith('0/'):
            q = n[2:]
            q = q[:-3] if q.endswith('.gz') else q
            if not q.endswith(('.orig', '.bak', '~')) and q not in fields:
                fields.append(q)
    turbulence = []
    for n in listing_names(case):
        if n.split('/')[-1].split('.')[0] in ('momentumTransport', 'turbulenceProperties') and n.startswith('constant/'):
            t = _text(case, n)
            kind = entry(t, 'simulationType')
            model = entry(t, 'model') or entry(t, 'RASModel') or entry(t, 'LESModel')
            word = 'laminar' if kind == 'laminar' else ' '.join(q for q in (kind, model) if q)
            where = n[len('constant/'):].rsplit('/', 1)[0] if n.count('/') > 1 else n.split('.', 1)[1] if '.' in n.split('/')[-1] else ''
            if word:
                turbulence.append(word + (' (%s)' % where if where else ''))
    schemes = _text(case, 'system/fvSchemes') or next((_text(case, 'system/%s/fvSchemes' % r) for r in regions), '')
    m = re.search(r'\bddtSchemes\s*\{[^{}]*?default\s+(\w+)', schemes)
    return {'solver': solver, 'program': program, 'regions': regions, 'phases': phases, 'fields': fields, 'turbulence': turbulence,
            'steady': bool(m and m.group(1) == 'steadyState'), 'scheme': m.group(1) if m else None,
            'endTime': entry(control, 'endTime'), 'deltaT': entry(control, 'deltaT'),
            'setFields': (case / 'system' / 'setFieldsDict').is_file(), 'blockMesh': (case / 'system' / 'blockMeshDict').is_file(),
            'hasStart': start.is_dir() and bool(fields), 'cores': _cores(case),
            'script': next((n for n in ('Allrun', 'Allrun.pre', 'Allmesh') if (case / n).is_file()), None)}


def pressure_in_pascal(case):
    """Is the pressure of the case's files in Pa (True) or divided by the density (False)? None: no pressure file."""
    case = Path(case)
    times = sorted((d for d in case.iterdir() if d.is_dir() and re.fullmatch(r'\d+(\.\d+)?([eE][+-]?\d+)?', d.name)), key=lambda d: float(d.name))
    for d in times[::-1]:
        for p in [d / 'p', d / 'p_rgh'] + sorted(d.glob('*/p')):
            if p.is_file():
                with open(p, 'rb') as f:
                    m = re.search(rb'dimensions\s+\[([^\]]*)\]', f.read(4000))
                if m:
                    text = m.group(1).decode(errors='replace').split()
                    return text[0] in ('1', 'pressure')
    return None


def _cores(case):
    n = entry(_text(case, 'system/decomposeParDict'), 'numberOfSubdomains')
    return int(n) if n and n.isdigit() else None


def any_mesh(case):
    """Has the case a mesh, its own or a region's?"""
    c = Path(case) / 'constant'
    return (c / 'polyMesh' / 'faces').exists() or any(True for _ in c.glob('*/polyMesh/faces'))


# ------------------------------------------------------------- look at the text --
def lint(text):
    """What can be seen in a dictionary's text without OpenFOAM: [(line, message)]. Brackets that do not match, and a line
    that seems to miss its ; (OpenFOAM reads 'tolerance 1e-8' and the next line as one entry, and says nothing)."""
    if re.search(r'\bformat\s+binary\s*;', text[:3000]):
        return []                                       # (its data hold any character)
    clean = re.sub(r'/\*.*?\*/', lambda m: re.sub(r'[^\n]', ' ', m.group(0)), text, flags=re.S)
    clean = re.sub(r'#\{.*?#\}', lambda m: re.sub(r'[^\n]', ' ', m.group(0)), clean, flags=re.S)       # (code)
    clean = re.sub(r'//[^\n]*', '', clean)
    clean = re.sub(r'"[^"\n]*"', lambda m: '"' + 'q' * (len(m.group(0)) - 2) + '"', clean)
    out, stack, pair = [], [], {'}': '{', ')': '(', ']': '['}
    lines = clean.split('\n')
    for i, line in enumerate(lines, 1):
        inside_list = bool(stack) and stack[-1][0] != '{'
        m = re.match(r'^\s*([A-Za-z_]\w*)\s+([^\s;{}()\[\]]+)\s*$', line)
        if m and not inside_list and m.group(1) not in ('List', 'nonuniform', 'uniform'):
            after = next((q for q in lines[i:] if q.strip()), '')
            if re.match(r'^\s*[A-Za-z_"(|)\w]+\s+[^\s;{}][^{}]*;\s*$', after):
                out.append((i, 'possibly a missing ; at the end of this line: OpenFOAM reads the next line as part of it'))
        for ch in line:
            if ch in '{([':
                stack.append((ch, i))
            elif ch in '})]':
                if stack and stack[-1][0] == pair[ch]:
                    stack.pop()
                else:
                    out.append((i, '%s has no matching opening bracket%s' % (ch, ': the %s of line %d is still open' % stack[-1] if stack else '')))
                    return sorted(out)                  # (what follows from the first one says nothing more)
    out += [(i, '%s is never closed' % ch) for ch, i in stack[:3]]
    return sorted(out)


# --------------------------------------------------------------- test the files --
STEP = 0.01                     # the second try takes this share of the case's time step. Not the first: with a far smaller step than
                                # its own the bubbleColumn of OpenFOAM 13, a sound case, ends in a division by zero


def _test_dir(case):
    return Path(case) / '.solver' / 'test'


def prepare_test(case, files=None):
    """A copy of the case in .solver/test with the mesh linked. files: {name: text} put over the copies (what the setup
    would write). A case that has results is tested from its time 0. -> the folder."""
    case = Path(case).resolve()
    d = _test_dir(case)
    if d.is_symlink() or not inside(case, d):
        raise FilesError('.solver/test is a link: not used')
    if d.exists():
        shutil.rmtree(d)
    d.mkdir(parents=True)

    def leave(folder, names):
        return [n for n in names if n in ('polyMesh', 'meshes') or n.startswith('.')]
    for top in FOLDERS:
        if (case / top).is_dir():
            shutil.copytree(case / top, d / top, symlinks=False, ignore=leave, ignore_dangling_symlinks=True)
    for mesh in [q for q in (case / 'constant').glob('*/polyMesh')] + [case / 'constant' / 'polyMesh', case / 'constant' / 'meshes'] + \
            list((case / '0').glob('**/polyMesh')):
        if mesh.is_dir():
            to = d / mesh.relative_to(case)
            to.parent.mkdir(parents=True, exist_ok=True)
            # (every file linked, not the folder: a test that writes a mesh then writes its own)
            shutil.copytree(mesh, to, copy_function=lambda a, b: os.symlink(a, b))
    for name, text in (files or {}).items():
        p = d / name
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.is_symlink():
            p.unlink()
        p.write_text(text)
    control = d / 'system' / 'controlDict'
    if not control.is_file():
        raise FilesError('system/controlDict is missing')
    text = control.read_text(errors='replace')
    clean = strip_comments(text)
    steady = describe(d)['steady']
    try:
        dt = float(entry(clean, 'deltaT') or 1)
    except ValueError:
        dt = 1e-6                                       # (a macro or a unit: any small step will do)
    dt = 1.0 if steady else dt
    # (an entry given again replaces the earlier one; the number of lines before stays, so messages point to the right place)
    end = ('\n// for the test\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime %g;\ndeltaT %g;\n'
           'adjustTimeStep no;\nwriteControl timeStep;\nwriteInterval 1;\npurgeWrite 0;\n')
    control.write_text(text + end % (dt, dt))
    if not steady:
        (d / 'controlDict.small').write_text(text + end % (dt * STEP, dt * STEP))
    return d


def test_script(d, program, prepare=()):
    """The commands of the test, each with its log."""
    lines = ['#!/bin/bash', 'cd "%s" || exit 1' % d, 'source "$1" > /dev/null 2>&1']
    for command in prepare:
        log = 'log.' + command.split()[0]
        lines.append('%s > %s 2>&1 || { echo %s > failed; exit 1; }' % (command, log, log))
    # a first step that ends in a floating point error is tried once more, a small one
    lines += ['%s > log.%s 2>&1 && { touch passed; exit 0; }' % (program, program),
              'if grep -q "sigFpe::sigHandler" log.%s && [ -f controlDict.small ]; then' % program,
              '    cp controlDict.small system/controlDict',
              '    %s > log.small 2>&1 && { touch passed small; exit 0; }' % program,
              'fi', 'echo log.%s > failed' % program]
    (d / 'test.sh').write_text('\n'.join(lines) + '\n')


def start_test(case, bashrc, files=None, prepare=(), limit=600):
    """Start the test in the background. -> test_state()"""
    case = Path(case)
    if test_state(case)['running']:
        raise FilesError('a test of these files is running already')
    d = prepare_test(case, files)
    program = describe(d)['program'] or script_program(case)
    if not program:
        raise FilesError(NO_PROGRAM)
    if not re.fullmatch(r'\w+', program):
        raise FilesError('system/controlDict names no program that can be run: %s' % program)
    test_script(d, program, prepare)
    p = subprocess.Popen(['setsid', 'timeout', '-k', '5', str(int(limit)), 'bash', str(d / 'test.sh'), str(bashrc)], stdin=subprocess.DEVNULL,
                         stdout=open(d / 'test.out', 'w'), stderr=subprocess.STDOUT)
    _RUNNING[str(case)] = p
    (d / 'test.json').write_text(json.dumps({'pid': p.pid, 'started': time.time(), 'limit': limit, 'program': program}))
    return test_state(case)


_RUNNING = {}


def _alive(pid):
    try:
        return Path('/proc/%d/stat' % pid).read_text().rsplit(')', 1)[1].split()[0] != 'Z' and \
            b'test.sh' in Path('/proc/%d/cmdline' % pid).read_bytes()
    except (OSError, IndexError):
        return False


def test_state(case, clean=True):
    """{running, seconds} while the test runs; when it has ended {running: False, passed, seconds, messages}, and the copy
    is taken away but for its logs."""
    d = _test_dir(case)
    try:
        info = json.loads((d / 'test.json').read_text())
    except (OSError, ValueError):
        return {'running': False, 'done': False}
    p = _RUNNING.get(str(case))
    if (p is not None and p.pid == info['pid'] and p.poll() is None) or (p is None and _alive(info['pid'])):
        return {'running': True, 'done': False, 'seconds': time.time() - info['started']}
    if 'result' in info:
        return info['result']
    seconds = time.time() - info['started']
    passed = (d / 'passed').is_file()
    failed = (d / 'failed').read_text().strip() if (d / 'failed').is_file() else ''
    messages = []
    small = (d / 'small').is_file()
    for log in sorted(d.glob('log.*'), key=lambda f: f.stat().st_mtime):
        if small != (log.name == 'log.small') and log.name in ('log.small', 'log.' + info['program']):
            continue                                    # (the try that says nothing new)
        messages += messages_of(log.read_text(errors='replace'), d, fatal_only=False)
    if small:
        messages.append({'level': 'warning', 'file': 'system/controlDict', 'line': None, 'valid': [], 'message':
                         'the first time step ends in a floating-point error; with a time step %g times smaller it succeeds: start the run with a smaller deltaT' % (1 / STEP)})
    if not passed and not any(m['level'] == 'error' for m in messages):
        log = d / (failed or 'log.' + info['program'])
        tail = [q for q in log.read_text(errors='replace').splitlines() if q.strip() and not q.startswith('#')][-3:] if log.is_file() else []
        messages.append({'level': 'error', 'file': None, 'line': None, 'valid': [], 'message':
                         'the test reached its time limit of %d s before the first time step was completed' % info['limit'] if not failed else
                         '%s stopped without an error message. Last output: %s' % (failed[4:], ' / '.join(tail) or 'nothing')})
    for name in listing_names(d):                       # what OpenFOAM reads without a word
        p = d / name
        if p.stat().st_size < SHOWN and is_text(p):
            for line, text in lint(p.read_text(errors='replace')):
                if not any(m['file'] == name and m['line'] and abs(m['line'] - line) < 2 for m in messages):
                    messages.append({'level': 'warning', 'file': name, 'line': line, 'message': text, 'valid': []})
    result = {'running': False, 'done': True, 'passed': passed and not any(m['level'] == 'error' for m in messages), 'seconds': seconds,
              'program': info['program'], 'messages': messages}
    info['result'] = result
    (d / 'test.json').write_text(json.dumps(info))
    if clean:
        for q in list(d.iterdir()):
            if q.is_dir() and not q.is_symlink():
                shutil.rmtree(q)
    _RUNNING.pop(str(case), None)
    return result


def stop_test(case):
    """End the test that this program started."""
    try:
        pid = json.loads((_test_dir(case) / 'test.json').read_text())['pid']
    except (OSError, ValueError, KeyError):
        return False
    if not _alive(pid):
        return False
    os.killpg(pid, signal.SIGTERM)                      # (its own session: only what the test started)
    return True


# ------------------------------------------------------------ OpenFOAM's messages --
def _place(text, root):
    """(file of the case, first line, last line, entry) a message speaks of:
    file: /case/0/U!boundaryField/inlet from line 30 to 35.  (/case/0/U/boundaryField/inlet in older versions)"""
    m = re.search(r'file:?\s+"?([^\s"]+?)"?\s+(?:at|from) line (\d+)(?:\s+to (?:line )?(\d+))?', text)
    if m:
        path, lines = m.group(1), (int(m.group(2)), int(m.group(3) or m.group(2)))
    else:
        m = re.search(r'"?(%s/[^\s"]+)"?' % re.escape(str(root)), text)
        if not m:
            return None, None, None, ''
        path, lines = m.group(1).rstrip('.,:;'), (None, None)
    path, _, inner = path.partition('!')
    for base in (str(root) + '/', str(Path(root).resolve()) + '/'):
        if path.startswith(base):
            rest = path[len(base):].split('/')
            for i in range(len(rest), 0, -1):
                if (Path(root) / '/'.join(rest[:i])).is_file():
                    return ('/'.join(rest[:i]),) + lines + (inner or '/'.join(rest[i:]),)
            return ('/'.join(rest),) + lines + (inner,)
    return None, None, None, ''                         # (a file of OpenFOAM's own source: no help to anybody)


def _valid(text):
    """The names OpenFOAM lists as valid: 'Valid patchField types are :', a number and the names in brackets."""
    m = re.search(r'\b[Vv]alid\b(?!/)[^\n]*\n\s*(?:\d+\s*)?\(\s*\n?(.*?)\n?\s*\)\s*(?:\n|\Z)', text, re.S)
    return [q for q in re.findall(r'[^\s"()]+', m.group(1)) if len(q) < 80][:400] if m else []


def _find_word(root, word):
    """(file, line) of the only place in the case's files where the word stands as a value, or (None, None)."""
    found = []
    for name in listing_names(root):
        p = Path(root) / name
        if p.stat().st_size < SHOWN and is_text(p):
            for i, line in enumerate(p.read_text(errors='replace').splitlines(), 1):
                if re.search(r'(?<![\w.])%s(?![\w.])' % re.escape(word), line.split('//')[0]):
                    found.append((name, i))
    return found[0] if len(found) == 1 else (None, None)


def messages_of(log, root, fatal_only=True):
    """The errors and warnings in the output of an OpenFOAM program: [{level, file, line, message, valid}]."""
    out, seen = [], set()
    for m in re.finditer(r'--> FOAM (FATAL IO ERROR|FATAL ERROR|IOWarning|Warning)\b[^\n]*\n', log):
        level = 'error' if 'FATAL' in m.group(1) else 'warning'
        if fatal_only and level != 'error':
            continue
        block = log[m.end():]
        block = re.split(r'\n--> FOAM|\nFOAM (?:exiting|aborting)' + ('' if level == 'error' else r'|\n\s*\n'), block)[0]
        # (a warning gives its place in OpenFOAM's source first, an error last)
        text = re.sub(r'^\s*From [^\n]*\n\s*in file [^\n]*at line \d+\.?', '', block)
        text = re.split(r'\n\s*From (?:function )?', text)[0]
        name, first, last, inner = _place(text, root)
        valid = _valid(text)
        words = re.split(r'\n[^\n]*\b[Vv]alid\b(?!/)[^\n]*\n', '\n' + text)[0]
        words = re.sub(r'\n\s*file:?\s[^\n]*', '', words)
        words = re.sub(r'\s+', ' ', words.replace(str(root) + '/', '')).strip()
        if not words or 'dlopen error' in words or 'could not load' in words:
            continue                                    # (the error that follows says it better)
        unknown = re.search(r'[Uu]nknown .*?\b(?:type|scheme|method|solver|model|function|name)(?:\s+type)?\s+"?([\w.:<>]+)"?', words)
        if name and first:
            first = _line_of(Path(root) / name, first, last, unknown.group(1) if unknown else None)
        elif not name and unknown:
            name, first = _find_word(root, unknown.group(1))
        if inner:
            words += ' (in %s)' % inner.replace('/', ', ')
        if re.search(r'stream failure|unexpected end|premature|[Uu]nbalanced|end of file', words):
            words = 'unexpected end of file or entry: usually a missing } or ; further up. OpenFOAM: ' + words
        if AS_ROOT.search(words):
            words = CODE_AS_ROOT
        if words == 'solvers table is empty':           # (OpenFOAM 13 for a solver it does not have)
            solver = entry(_text(root, 'system/controlDict'), 'solver') or '?'
            words, (name, first) = 'OpenFOAM has no solver called %s' % solver, _find_word(root, solver)
        row = {'level': level, 'file': name, 'line': first, 'message': words[:600], 'valid': valid}
        if unknown:
            row['word'] = unknown.group(1)              # (the page can put a valid name in its place)
        if (level, words) not in seen:
            seen.add((level, words))
            out.append(row)
    if re.search(r'sigFpe::sigHandler|Floating point exception(?! trapping)', log) and not any(r['level'] == 'error' for r in out):
        out.append({'level': 'error', 'file': None, 'line': None, 'valid': [],
                    'message': 'the first time step ended in a floating-point error: a division by zero, usually an initial value or a property '
                               'that is 0 (k, epsilon, omega, a density or a diameter)'})
    return out


def _line_of(path, first, last, word):
    """The line in first..last that holds the word the message complains of; else the first."""
    try:
        lines = path.read_text(errors='replace').splitlines()
    except OSError:
        return first
    for i in range(max(1, first), min(last, len(lines)) + 1) if word else []:
        if re.search(r'(?<![\w.])%s(?![\w.])' % re.escape(word), lines[i - 1]):
            return i
    return max(1, min(first, len(lines)))


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'mark':
        mark(sys.argv[2])
    else:
        sys.exit(__doc__)
