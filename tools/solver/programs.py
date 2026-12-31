#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Run any program of OpenFOAM on a case, from the page: the list of programs with what they are for (from their
sources), a form made from a program's own -help, its dictionary with the templates and examples that come with
OpenFOAM, a copy of what it changes with "Put back", its log, and the check of the mesh when it changed the mesh.

    catalogue(build)                  all programs, by group
    describe(build, name, case)       the form of one program, its dictionary, the examples that use it
    start(case, build, name, ...)     runs it in the background
    state(case)                       what runs, or how the last one ended and what it changed
    put_back(case)                    the files as they were before the last program
Kept in the case: .program/ (the job and how it ended), .programBefore/<n>/ (only the files a program changed or
removed), log.program (the log).
"""
import argparse
import functools
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import meshsteps  # noqa: E402
from crash_hints import AS_ROOT, CODE_AS_ROOT  # noqa: E402
from meshsteps import F, StepError  # noqa: E402

FOLDER, BEFORE, LOG = '.program', '.programBefore', 'log.program'
KEEP = 5                               # copies kept
OWN = {FOLDER, BEFORE, '.meshBefore', '.meshstep', '.uploads', LOG, 'run.pid', 'STOP', '.checking'}

GROUPS = [('utilities/mesh/generation', 'Mesh generation'), ('utilities/mesh/manipulation', 'Mesh manipulation'), ('utilities/mesh/conversion', 'Mesh import and export'),
          ('utilities/mesh', 'Mesh, other'), ('utilities/preProcessing', 'Pre-processing'), ('utilities/postProcessing', 'Post-processing'), ('utilities/surface', 'Surface files'),
          ('utilities/parallelProcessing', 'Parallel runs'), ('utilities/thermophysical', 'Thermophysics and combustion'), ('utilities/miscellaneous', 'Tools'),
          ('utilities/deprecated', 'Legacy tools'), ('utilities', 'Tools'), ('solvers', 'Solvers'), ('legacy', 'Stand-alone solvers'), ('modules', 'Solvers')]
# these only read the case (or write a folder of their own): no copy is kept
READERS = {'checkMesh', 'foamListTimes', 'patchSummary', 'foamToVTK', 'foamToEnsight', 'foamToEnsightParts', 'foamToGMV', 'foamToSurface', 'foamUnits', 'foamToC', 'pdfPlot',
           'foamDataToFluent', 'foamMeshToFluent', 'foamToStarMesh', 'adiabaticFlameT', 'equilibriumCO', 'equilibriumFlameT', 'mixtureAdiabaticFlameT', 'engineCompRatio', 'noise'}
# a mesh step does the same with a form of its own, on a copy
STEP_FOR = {'transformPoints': 'transform', 'mirrorMesh': 'mirror', 'refineMesh': 'refine', 'refineWallLayer': 'wallLayer', 'renumberMesh': 'renumber', 'polyDualMesh': 'dual',
            'extrudeMesh': 'extrude', 'autoPatch': 'autoPatch', 'createZones': 'zone', 'createBaffles': 'baffle', 'mergeMeshes': 'merge', 'stitchMesh': 'merge',
            'subsetMesh': 'keep', 'splitMeshRegions': 'split', 'blockMesh': 'blocks', 'fluentMeshToFoam': 'import', 'fluent3DMeshToFoam': 'import', 'gmshToFoam': 'import'}
HIDDEN = {'case', 'fileHandler', 'hostRoots', 'roots', 'libs', 'srcDoc', 'doc', 'help', 'parallel', 'noFunctionObjects'}


def bashrc_of(build):
    f = Path(build) / 'openfoam_bashrc'
    return Path(f.read_text().strip() if f.exists() else '/opt/openfoam14/etc/bashrc')


@functools.lru_cache(maxsize=4)
def _environment(bashrc, build):
    """The environment of this OpenFOAM, read once (reading its bashrc takes a good part of a second)."""
    r = subprocess.run(['bash', '-c', '. "$0" >/dev/null 2>&1; export LD_LIBRARY_PATH="$1/lib:$LD_LIBRARY_PATH"; env -0', bashrc, build], stdout=subprocess.PIPE, stdin=subprocess.DEVNULL)
    return dict(q.split('=', 1) for q in r.stdout.decode(errors='surrogateescape').split('\0') if '=' in q)


def shell(build, argv, cwd, **kw):
    # (through env: the program is looked for on OpenFOAM's own path)
    env = dict(_environment(str(bashrc_of(build)), str(build)), PWD=str(cwd))
    return dict(args=['env'] + argv, cwd=str(cwd), stdin=subprocess.DEVNULL, env=env, **kw)


@functools.lru_cache(maxsize=4)
def _programs(bashrc):
    """{name: {group, about, source}} of the programs that are there."""
    r = subprocess.run(['bash', '-c', '. "$0" >/dev/null 2>&1; echo "$FOAM_APPBIN"; echo "$WM_PROJECT_DIR"', bashrc], stdout=subprocess.PIPE, text=True, stdin=subprocess.DEVNULL)
    lines = (r.stdout.split('\n') + ['', ''])[:2]
    if not lines[0] or not Path(lines[0]).is_dir():
        raise StepError('the programs of OpenFOAM were not found (%s)' % bashrc)
    app = Path(lines[1]) / 'applications'
    source = {}
    for root, dirs, files in os.walk(app):
        dirs[:] = [d for d in dirs if d not in ('lnInclude', 'Make', 'test')]
        for f in files:
            if f.endswith('.C'):
                source.setdefault(f[:-2], Path(root) / f)
    out = {}
    for e in sorted(Path(lines[0]).iterdir(), key=lambda e: e.name.lower()):
        if not os.access(e, os.X_OK) or e.is_dir():
            continue
        f, about, group = source.get(e.name), '', 'Other'
        if f:
            text = f.read_text(errors='replace')
            m = re.search(r'(?ms)^Description\s*\n(.*?)(?:^\S|\\\*---)', text)
            about = ' '.join(re.split(r'\n\s*\n', m.group(1).strip('\n'))[0].split()) if m else ''
            rel = str(f.relative_to(app))
            group = next((label for k, label in GROUPS if rel.startswith(k + '/')), 'Other')
        out[e.name] = {'name': e.name, 'group': group, 'about': about, 'source': str(f) if f else None}
    return out, lines[1]


def catalogue(build):
    progs, _ = _programs(str(bashrc_of(build)))
    order = {label: i for i, (_, label) in enumerate(GROUPS)}
    return sorted(({k: p[k] for k in ('name', 'group', 'about')} for p in progs.values()), key=lambda p: (order.get(p['group'], 99), p['name'].lower()))


def _known(build, name):
    progs, root = _programs(str(bashrc_of(build)))
    if name not in progs:
        raise StepError('this OpenFOAM has no program "%s"' % name)
    return progs[name], Path(root)


@functools.lru_cache(maxsize=400)
def _help(build, name):
    try:
        r = subprocess.run(**shell(build, [name, '-help'], '/tmp', stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace', timeout=20))
    except subprocess.TimeoutExpired:
        raise StepError('%s gave no help text' % name)
    return r.stdout


def parse_help(text):
    """-> ([names of the arguments], [{name, value, help}], description)"""
    m = re.search(r'(?m)^Usage: \S+(.*)$', text)
    args = re.findall(r'<([^>]+)>', m.group(1).replace('[OPTIONS]', '')) if m else []
    options, tail, on = [], [], False
    for line in text[m.end():].splitlines() if m else []:
        q = re.match(r"^  -(\S+)(?: (<.*?>|'.*?'))?(?:\s{2,}(.*)|\s*)$", line)
        if line.startswith('options:'):
            on = True
        elif on and q:
            options.append({'name': q.group(1), 'value': (q.group(2) or '').strip("<>'") or None, 'help': (q.group(3) or '').strip()})
        elif on and options and re.match(r'^ {8,}\S', line):
            options[-1]['help'] = (options[-1]['help'] + ' ' + line.strip()).strip()
        elif line.startswith('Using: OpenFOAM'):
            break
        elif options:
            on = False
            tail.append(line)
    return args, options, '\n'.join(tail).strip()


def dictionaries(p, name):
    """Names of the dictionaries a program reads, the most likely one first (from its source)."""
    if not p['source']:
        return []
    d = Path(p['source']).parent
    text = '\n'.join(f.read_text(errors='replace') for f in sorted(d.glob('*.[CH]'))[:60])
    text = re.sub(r'//.*', '', text)
    found = [q for q in re.findall(r'"([A-Za-z0-9]+Dict)"', text) if q not in ('subDict',)]
    first = [q for q in found if re.search(r'systemDict\(\s*"%s"|systemDictIO\(\s*"%s"' % (q, q), text)]
    rank = {}
    for q in found:
        rank.setdefault(q, (q.lower() != name.lower() + 'dict', q not in first, len(rank)))
    return sorted(rank, key=rank.get)


@functools.lru_cache(maxsize=2)
def _tutorial_files(root):
    """{file name: [paths]} of the dictionaries in the examples, and [(case folder, text that names its programs)]."""
    files, cases = {}, []
    for d, dirs, names in os.walk(Path(root) / 'tutorials'):
        dirs.sort()
        for n in names:
            if n.endswith('Dict') or n.endswith('Dict.orig'):
                files.setdefault(n, []).append(os.path.join(d, n))
        if 'system' in dirs:
            text = ''
            for f in ('Allrun', 'system/controlDict'):
                try:
                    text += Path(d, f).read_text(errors='replace') + '\n'
                except OSError:
                    pass
            cases.append((d, text))
    return files, cases


def templates(root, dict_name):
    out = []
    for f in (root / 'etc/caseDicts/annotated' / dict_name, *(root / 'etc/caseDicts').glob('*/**/' + dict_name)):
        if f.is_file() and str(f) not in [q['path'] for q in out]:
            out.append({'path': str(f), 'label': 'OpenFOAM template with all comments'})
    tut = _tutorial_files(str(root))[0].get(dict_name, [])
    base = str(root / 'tutorials') + '/'
    return out + [{'path': f, 'label': 'Example: ' + re.sub(r'/(system|constant)/[^/]*$', '', f[len(base):])} for f in tut[:60]]


def examples(root, name):
    base = str(root / 'tutorials') + '/'
    word = re.compile(r'(?<![\w/.-])%s(?![\w.-])' % re.escape(name))
    return [d[len(base):] for d, text in _tutorial_files(str(root))[1] if word.search(text)][:60]


def describe(build, name, case=None):
    if name == 'Allrun':
        text = (Path(case) / 'Allrun').read_text(errors='replace') if case and (Path(case) / 'Allrun').is_file() else None
        if text is None:
            raise StepError('this case has no script Allrun')
        return {'name': name, 'about': 'The script supplied with this example: it runs the required programs sequentially.', 'help': text, 'fields': [], 'dict': None,
                'examples': [], 'step': None, 'reads': False, 'size': size_of(case)}
    p, root = _known(build, name)
    text = _help(str(build), name)
    args, options, more = parse_help(text)
    fields = []
    for i, a in enumerate(args):
        low = a.lower()
        if 'case' in low:
            fields.append(F('arg%d' % i, a, 'case', '', help='Another case.'))
        elif 'file' in low or 'dictionary' in low:
            fields.append(F('arg%d' % i, a, 'file', '', upload=False, help='A path, relative to the case folder, for example system/controlDict.'))
        else:
            fields.append(F('arg%d' % i, a, 'text', ''))
    for o in options:
        if o['name'] in HIDDEN:
            continue
        if o['value']:
            fields.append(F('opt_' + o['name'], '-' + o['name'], 'text', '', help='%s: %s' % (o['value'], o['help']), about=o['help'], unit=o['value'] if len(o['value']) < 16 else None))
        else:
            fields.append(F('opt_' + o['name'], '-' + o['name'], 'bool', False, help=o['help'], about=o['help']))
    if any(o['name'] == 'parallel' for o in options) and case and (Path(case) / 'processor1').is_dir():
        fields.append(F('parallel', 'Run in parallel', 'bool', False, help='The case is decomposed: run on all subdomains in parallel.'))
    d = None
    names = dictionaries(p, name)
    if names:
        dn = names[0]
        there = next((q for q in ('system/' + dn, 'constant/' + dn) if case and (Path(case) / q).is_file()), None)
        ts = templates(root, dn)
        where = there or next(('constant/' + dn for q in ts if '/constant/' + dn in q['path']), 'system/' + dn)
        d = {'name': dn, 'path': where, 'there': bool(there), 'others': names[1:], 'templates': ts,
             'text': (Path(case) / there).read_text(errors='replace') if there else ''}
    about = more or p['about']
    return {'name': name, 'about': about, 'help': text.strip(), 'fields': fields, 'dict': d, 'examples': examples(root, name), 'step': STEP_FOR.get(name),
            'reads': name in READERS, 'size': size_of(case) if case else 0, 'legacy': p['group'] == 'Stand-alone solvers'}


def template_text(build, path):
    _, root = _programs(str(bashrc_of(build)))
    f = Path(path).resolve()
    if not any((Path(root) / q).resolve() in f.parents for q in ('etc', 'tutorials')) or not f.is_file():
        raise StepError('template not found')
    return f.read_text(errors='replace')


def test_dict(build, case, path, text):
    """Does OpenFOAM read this text? -> None, or what it says."""
    f = Path(case) / Path(path).parent / ('.test_' + Path(path).name)
    f.parent.mkdir(parents=True, exist_ok=True)
    try:
        f.write_text(text)
        try:
            r = subprocess.run(**shell(build, ['foamDictionary', '-expand', str(f)], case, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace', timeout=60))
        except subprocess.TimeoutExpired:
            return 'reading it timed out after one minute'
        if r.returncode == 0:
            return None
        m = re.search(r'(?s)FOAM FATAL (?:IO )?ERROR.*?\n(.*?)(?:\n\s*From function|\n\s*FOAM exiting|\Z)', r.stdout)
        said = ' '.join((m.group(1) if m else r.stdout[-500:]).replace('.test_', '').split())
        if AS_ROOT.search(said):
            return CODE_AS_ROOT
        line = re.search(r'at line (\d+)', r.stdout)
        return said[:400] + (' (line %s)' % line.group(1) if line and 'line' not in said else '')
    finally:
        f.unlink(missing_ok=True)


# ---- files before and after ------------------------------------------------------------------------------------------
def scan(case):
    out = {}
    for d, dirs, files in os.walk(case):
        if Path(d) == Path(case):
            dirs[:] = [q for q in dirs if q not in OWN]
            files = [q for q in files if q not in OWN]
        for n in files:
            f = os.path.join(d, n)
            try:
                s = os.lstat(f)
            except OSError:
                continue
            out[os.path.relpath(f, case)] = (s.st_mtime_ns, s.st_size, s.st_ino)
    return out


def size_of(case):
    return sum(v[1] for v in scan(case).values())


def copies(case):
    d = Path(case) / BEFORE
    return sorted((q for q in d.iterdir() if q.is_dir() and q.name.isdigit()), key=lambda q: int(q.name)) if d.is_dir() else []


def running(case):
    return meshsteps.load_json(Path(case) / FOLDER / 'job.json') if (Path(case) / FOLDER / 'running').exists() and alive(case) else None


def alive(case):
    try:
        pid = int((Path(case) / FOLDER / 'running').read_text())
        done, _ = os.waitpid(pid, os.WNOHANG)
        return done != pid
    except ChildProcessError:
        try:
            os.kill(pid, 0)
            return True
        except OSError:
            return False
    except (OSError, ValueError):
        return False


def arguments(build, name, values):
    """The command line, from the values of the form."""
    if name == 'Allrun':
        return ['./Allrun']
    args, options, _ = parse_help(_help(str(build), name))
    argv = [name]
    for o in options:
        v = values.get('opt_' + o['name'])
        if o['name'] in HIDDEN or v in (None, '', False, 'false'):
            continue
        argv.append('-' + o['name'])
        if o['value']:
            argv.append(str(v).strip())
    for i, a in enumerate(args):
        v = str(values.get('arg%d' % i) or '').strip()
        if not v:
            raise StepError('give "%s"' % a)
        argv.append(v)
    return argv


def start(case, build, name, values, dict_path=None, dict_text=None, keep=True):
    case = Path(case).resolve()
    if name != 'Allrun':
        _known(build, name)
    argv = arguments(build, name, values or {})
    if values and values.get('parallel') in (True, 'true'):
        n = len([q for q in case.glob('processor[0-9]*') if q.is_dir()])
        if n < 2:
            raise StepError('the case is not decomposed: run decomposePar first')
        argv = ['mpirun', '-np', str(n), '--oversubscribe', '--allow-run-as-root'] + argv + ['-parallel']
    if dict_path and str(dict_text or '').strip():
        if not re.fullmatch(r'(system|constant)/[A-Za-z0-9_.-]+', dict_path):
            raise StepError('the dictionary belongs in system or constant')
        if not str(dict_text or '').strip():
            raise StepError('%s is empty: start from a template or an example' % dict_path)
        if not re.search(r'(?m)^\s*FoamFile', dict_text):                   # (without its header the programs do not read it)
            dict_text = meshsteps.HEADER % Path(dict_path).name + dict_text
        bad = test_dict(build, case, dict_path, dict_text)
        if bad:
            raise StepError('OpenFOAM cannot read %s: %s' % (dict_path, bad))
    if keep:
        need, free = size_of(case), shutil.disk_usage(case).free
        if need > 0.8 * free:
            raise StepError('a copy of the case (%.1f GB) does not fit on the disk: switch the copy off, or free disk space first' % (need / 1e9))
    d = case / FOLDER
    d.mkdir(exist_ok=True)
    (d / 'result.json').unlink(missing_ok=True)
    (case / 'STOP').unlink(missing_ok=True)
    (d / 'job.json').write_text(json.dumps({'name': name, 'argv': argv, 'keep': bool(keep), 'dict': dict_path if str(dict_text or '').strip() else None, 'text': dict_text, 'started': time.time()}))
    out = open(d / 'log.runner', 'w')
    p = subprocess.Popen([sys.executable, '-B', str(Path(__file__).resolve()), '--run', str(case), '--build', str(build)],
                         stdout=out, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=True)
    (d / 'running').write_text(str(p.pid))
    (case / 'run.pid').write_text(str(p.pid))
    return {'case': str(case), 'name': name, 'command': ' '.join(argv)}


def crashed(text):
    m = re.search(r'(?s)--> FOAM FATAL (?:IO )?ERROR.*?\n(.*?)(?:\n\s*From |\n\s*FOAM exiting|\Z)', text)
    if not m:
        return None
    said = ' '.join(m.group(1).split())[:400]
    return CODE_AS_ROOT if AS_ROOT.search(said) else said


def run_job(case, build):
    case, d = Path(case).resolve(), Path(case).resolve() / FOLDER
    job = json.loads((d / 'job.json').read_text())
    t0 = time.time()
    was = scan(case)
    copy = None
    if job['keep']:
        old = copies(case)
        copy = case / BEFORE / str(int(old[-1].name) + 1 if old else 1)
        for f in was:
            to = copy / 'files' / f
            to.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(case / f, to, follow_symlinks=False)
    if job.get('dict'):
        (case / job['dict']).parent.mkdir(exist_ok=True)
        (case / job['dict']).write_text(job['text'])
    stopped = False
    with open(case / LOG, 'w') as log:
        log.write('%s\n\n' % ' '.join(job['argv']))
        log.flush()
        env = dict(os.environ)
        p = subprocess.Popen(**shell(build, job['argv'], case, stdout=log, stderr=subprocess.STDOUT, start_new_session=True))
        while p.poll() is None:
            if (case / 'STOP').exists():
                stopped = True
                os.killpg(p.pid, signal.SIGTERM)
                try:
                    p.wait(10)
                except subprocess.TimeoutExpired:
                    os.killpg(p.pid, signal.SIGKILL)
            time.sleep(0.2)
    (case / 'STOP').unlink(missing_ok=True)
    now = scan(case)
    changed = sorted(f for f in was if f in now and now[f] != was[f])
    removed = sorted(f for f in was if f not in now)
    new = sorted(f for f in now if f not in was)
    text = (case / LOG).read_text(errors='replace')
    r = {'name': job['name'], 'command': ' '.join(job['argv']), 'code': p.returncode, 'stopped': stopped, 'seconds': round(time.time() - t0, 1), 'error': crashed(text),
         'changed': changed[:400], 'removed': removed[:400], 'new': new[:400], 'counts': [len(changed), len(removed), len(new)], 'mesh': None}
    if not r['error'] and p.returncode and not stopped:
        r['error'] = 'it ended with code %d' % p.returncode
        # a script keeps the word of its programs in their own logs
        for f in sorted((f for f in changed + new if Path(f).name.startswith('log.')), key=lambda f: now[f][0]):
            why = crashed((case / f).read_text(errors='replace'))
            if why:
                r['error'] = '%s: %s' % (f, why)
                break
    mesh = [f for f in changed + removed + new if re.match(r'constant/(\w+/)?polyMesh/(points|faces|owner|neighbour|boundary)', f)]
    if mesh and meshsteps.has_mesh(case):
        (case / '.checking').touch()
        try:
            r['mesh'] = meshsteps.check_mesh(case, build, seconds=time.time() - t0)
        finally:
            (case / '.checking').unlink(missing_ok=True)
    if copy:
        # (once more: the check of the mesh wrote files too, and they go back with the rest)
        now = scan(case)
        changed = sorted(f for f in was if f in now and now[f] != was[f])
        removed = sorted(f for f in was if f not in now)
        new = sorted(f for f in now if f not in was)
        for f in was:
            if f in now and now[f] == was[f]:
                (copy / 'files' / f).unlink(missing_ok=True)
        for q, dirs, files in os.walk(copy, topdown=False):
            if not os.listdir(q) and Path(q) != copy:
                os.rmdir(q)
        if changed or removed or new:
            (copy / 'what.json').write_text(json.dumps({'name': job['name'], 'changed': changed, 'removed': removed, 'new': new, 'when': time.strftime('%Y-%m-%d %H:%M')}))
            for old in copies(case)[:-KEEP]:
                shutil.rmtree(old)
        else:
            shutil.rmtree(copy)
    (d / 'result.json').write_text(json.dumps(r))
    (d / 'running').unlink(missing_ok=True)
    return 0


def state(case):
    case = Path(case)
    run = running(case)
    out = {'running': {'name': run['name'], 'seconds': round(time.time() - run['started'])} if run else None, 'last': None, 'log': '', 'undo': None, 'allrun': (case / 'Allrun').is_file()}
    if not run and (case / FOLDER / 'running').exists():
        (case / FOLDER / 'running').unlink(missing_ok=True)
    if not run:
        out['last'] = meshsteps.load_json(case / FOLDER / 'result.json') or None
    f = case / LOG
    if f.exists():
        with open(f, 'rb') as q:
            q.seek(max(0, f.stat().st_size - 60000))
            out['log'] = q.read().decode(errors='replace')
    c = [q for q in copies(case) if (q / 'what.json').exists()]
    if c:
        w = json.loads((c[-1] / 'what.json').read_text())
        out['undo'] = {'name': w['name'], 'when': w['when'], 'counts': [len(w['changed']), len(w['removed']), len(w['new'])]}
    return out


def put_back(case):
    """The files as they were before the last program that changed something."""
    case = Path(case)
    c = [q for q in copies(case) if (q / 'what.json').exists()]
    if not c:
        raise StepError('there is nothing to restore')
    w = json.loads((c[-1] / 'what.json').read_text())
    for f in w['new']:
        (case / f).unlink(missing_ok=True)
        for q in (case / f).parents:                           # folders that are empty now
            if q == case or case not in q.parents or not q.is_dir() or any(q.iterdir()):
                break
            q.rmdir()
    for f in w['changed'] + w['removed']:
        (case / f).parent.mkdir(parents=True, exist_ok=True)
        os.replace(c[-1] / 'files' / f, case / f)
    shutil.rmtree(c[-1])
    if not copies(case):
        shutil.rmtree(case / BEFORE, ignore_errors=True)
    (case / FOLDER / 'result.json').unlink(missing_ok=True)
    return {'back': w['name'], 'files': len(w['changed']) + len(w['removed']), 'taken': len(w['new'])}


def copy_example(build, example, dst):
    """A new case from an example of OpenFOAM."""
    _, root = _programs(str(bashrc_of(build)))
    base = (Path(root) / 'tutorials').resolve()
    src = (base / str(example)).resolve()
    if base not in src.parents or not (src / 'system').is_dir():
        raise StepError('example not found: %s' % example)
    shutil.copytree(src, dst, symlinks=False)
    dst = Path(dst)
    if not (dst / 'system' / 'meshDict').exists():               # (the page opens folders with a meshDict: this one says that the mesher has nothing to do here)
        (dst / 'system' / 'meshDict').write_text(meshsteps.NO_MESHER % ('the example %s of OpenFOAM' % example))
    (dst / (dst.name + '.foam')).touch()
    return {'case': str(dst), 'allrun': (Path(dst) / 'Allrun').is_file()}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run', required=True)
    ap.add_argument('--build', required=True)
    a = ap.parse_args()
    try:
        return run_job(a.run, a.build)
    except Exception as e:                                    # noqa: BLE001  (the page must hear of it)
        d = Path(a.run) / FOLDER
        (d / 'result.json').write_text(json.dumps({'name': json.loads((d / 'job.json').read_text())['name'], 'error': '%s: %s' % (type(e).__name__, e), 'code': -1,
                                                   'changed': [], 'removed': [], 'new': [], 'counts': [0, 0, 0], 'mesh': None, 'seconds': 0, 'stopped': False, 'command': ''}))
        (d / 'running').unlink(missing_ok=True)
        raise


if __name__ == '__main__':
    sys.exit(main())
