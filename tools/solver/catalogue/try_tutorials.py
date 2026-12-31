#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Tries the models of the catalogue inside OpenFOAM's own tutorials.

    python3 -B try_tutorials.py 14 catalogue14.json uses14.json --report tries_tutorials14.json [-j 2] [--only name] [--skip tries14.json]

try_models.py puts a model into a box of 125 cells; a model of drops, films, flames or phases has nothing to do there.
The tutorials are cases in which it works. For each model that stands in a tutorial (uses14.json, written by
make_catalogue.py --uses) the smallest such case is set up, all entries of the model but its name are taken out, and one
step is run: OpenFOAM names what is missing, that entry comes back with the tutorial's own value, until the case runs.
What came back is what the model needs. watch_reads.C, loaded in front of OpenFOAM, notes every entry the model looks for,
the optional ones too. The report has the form of that of try_models.py, which puts both into the catalogue (--tutorials).
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parents[1] / 'schema'))
import foamtext as FT                         # noqa: E402
from try_models import asked_of, env_of, reads_of, try_kinds, watcher                  # noqa: E402

# programs that a tutorial's Allrun starts and the set-up does without: the solvers, everything in parallel
FAKES = 'foamRun foamMultiRun decomposePar reconstructPar redistributePar gnuplot paraFoam foamPostProcess foamToVTK foamCreateVideo foamCorrectVrt gmshToFoam wmake icoFoam rhoCentralFoam dsmcFoam mdFoam mdEquilibrationFoam electrostaticFoam magneticFoam shallowWaterFoam financialFoam laplacianFoam scalarTransportFoam PDRFoam adjointShapeOptimisationFoam'.split()
MPIRUN = '''#!/bin/bash
# one process in place of many
while [ $# -gt 0 ]; do case "$1" in -np|-n) shift 2;; -*) shift;; *) break;; esac; done
a=(); for x in "$@"; do [ "$x" = "-parallel" ] || a+=("$x"); done
exec "${a[@]}"
'''
KEEP = {'type', 'libs', 'model', 'simulationType'}


def plain_name(k):
    return k.replace('"', '').strip('(')


def resolve(text, path):
    """The names of a dictionary as the text has them, for a path as make_catalogue.py wrote it (quotes and brackets lost)."""
    out = []
    for n in path:
        try:
            names = [k for k, _ in FT.keys(text, out)]
        except Exception:                              # noqa: BLE001
            return None
        hit = next((k for k in names if k == n), None) or next((k for k in names if plain_name(k) == plain_name(n)), None)
        if hit is None:
            return None
        out.append(hit)
    return out


class Tutorials:
    def __init__(self, version, root, work, limit):
        self.v, self.root, self.work, self.limit = version, root, Path(work).resolve(), limit
        self.work.mkdir(parents=True, exist_ok=True)
        self.env = env_of(root)
        self.so = watcher(version, root, self.work)
        f = self.work / 'fakes'
        f.mkdir(exist_ok=True)
        for n in FAKES:
            (f / n).write_text('#!/bin/sh\nexit 0\n')
        (f / 'mpirun').write_text(MPIRUN)
        for q in f.iterdir():
            q.chmod(0o755)
        self.kinds = False
        self.hosts, self.locks, self.lock = {}, {}, threading.Lock()

    def sh(self, cmd, cwd, timeout, env=None):
        try:
            p = subprocess.Popen(['nice', '-n', '10', 'bash', '-c', cmd], cwd=str(cwd), env=env or self.env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, start_new_session=True)
            out, _ = p.communicate(timeout=timeout)
            return p.returncode, out.decode(errors='replace')
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, 9)
            p.communicate()
            return 124, 'TIMEOUT'

    def host(self, case):
        with self.lock:
            lk = self.locks.setdefault(case, threading.Lock())
        with lk:
            if case not in self.hosts:
                try:
                    self.hosts[case] = self.prepare(case)
                except Exception as x:                 # noqa: BLE001
                    self.hosts[case] = {'state': 'not', 'why': repr(x)[:300]}
            return self.hosts[case]

    def prepare(self, case):
        src, d = Path(self.root) / 'tutorials' / case, self.work / 'host' / case.replace('/', '__')
        known = d / 'prepared.json'
        if known.exists():
            return json.loads(known.read_text())
        shutil.rmtree(d, ignore_errors=True)
        shutil.copytree(src, d, symlinks=False)
        cd = d / 'system/controlDict'
        if not cd.exists():
            return {'state': 'not', 'why': 'no controlDict'}
        t = cd.read_text()
        cmd = FT.get(t, ['application'])
        cmd = 'foamRun' if FT.get(t, ['solver']) else 'foamMultiRun' if FT.get(t, ['regionSolvers']) else cmd
        if not cmd:
            return {'state': 'not', 'why': 'no solver named'}
        env = dict(self.env, PATH='%s:%s' % (self.work / 'fakes', self.env['PATH']))
        t0 = time.time()
        if (d / 'Allrun').exists():
            rc, log = self.sh('sh ./Allrun', d, self.limit * 6, env)
        else:
            rc, log = self.sh('blockMesh' + ('; setFields' if (d / 'system/setFieldsDict').exists() else ''), d, self.limit * 6, env)
        if rc == 124:
            return {'state': 'not', 'why': 'its set-up takes too long'}
        for q in ('0.orig',):
            if (d / q).is_dir() and not (d / '0').is_dir():
                shutil.copytree(d / q, d / '0')
        if not list(d.glob('constant/polyMesh/faces*')) and not list(d.glob('constant/*/polyMesh/faces*')):
            return {'state': 'not', 'why': 'no mesh: ' + log[-200:]}
        t = cd.read_text()
        t = FT.remove(t, ['functions']) if FT.get(t, ['functions']) is not None else t
        g = lambda k, dflt: FT.get(t, [k]) or dflt     # noqa: E731
        start, dt = float(re.sub(r'\[.*', '', g('startTime', '0'))) if re.fullmatch(r'[-\d.e]+', g('startTime', '0')) else 0.0, g('deltaT', '1')
        dt = float(dt) if re.fullmatch(r'[-+\d.eE]+', dt) else 1e-5
        for k, v in (('startFrom', 'startTime'), ('startTime', '%g' % start), ('stopAt', 'endTime'), ('endTime', repr(start + dt)), ('deltaT', repr(dt)), ('writeControl', 'timeStep'), ('writeInterval', '1'), ('purgeWrite', '0'),
                     ('adjustTimeStep', 'no'), ('runTimeModifiable', 'no'), ('timePrecision', '12')):
            t = FT.set_value(t, [k], v)
        cd.write_text(t)
        for f in list(d.glob('system/functions')) + list(d.glob('system/*/functions')):
            f.rename(str(f) + '.kept')
        out = {'dir': str(d), 'cmd': cmd, 'solver': FT.get(t, ['solver']) or 'multi', 'setup': round(time.time() - t0, 1)}
        t0 = time.time()
        rc, log, reads = self.run(out, {})
        out.update(state='runs' if rc == 0 else 'not', seconds=round(time.time() - t0, 1))
        if rc:
            i = log.find('FOAM FATAL')
            out['why'] = re.sub(r'\s+', ' ', log[i:i + 300] if i >= 0 else log[-200:])
        known.write_text(json.dumps(out))
        return out

    def run(self, h, files, watch=False):
        """One step of the prepared case with some files replaced. -> return code, log, reads."""
        src = Path(h['dir'])
        d = Path(tempfile.mkdtemp(prefix='run_', dir=str(self.work)))
        try:
            shutil.copytree(src, d, copy_function=os.link, dirs_exist_ok=True)
            for n, text in files.items():
                f = d / n
                if f.exists():
                    f.unlink()
                f.parent.mkdir(parents=True, exist_ok=True)
                f.write_text(text)
            env = dict(self.env)
            # (only the solver gets the watching library: the shell has no use for it)
            rc, log = self.sh(('WATCH_READS=%s LD_PRELOAD=%s ' % (d / 'reads.txt', self.so) if watch else '') + 'exec ' + h['cmd'], d, self.limit, env)
            return rc, log, reads_of(d / 'reads.txt', d) if watch else {}
        finally:
            shutil.rmtree(d, ignore_errors=True)

    def learn(self, table, e, use):
        """What the model needs in the place it has in this tutorial."""
        case, file, path = use
        h = self.host(case)
        if h['state'] != 'runs':
            return None
        rel = file[len(case) + 1:]
        f = Path(h['dir']) / rel
        kept = Path(str(f) + '.kept')
        if table == 'functionObject':
            f = kept if kept.exists() else Path(self.root) / 'tutorials' / file
        if not f.exists():
            return None
        text = f.read_text(errors='replace')
        p = resolve(text, path)
        if p is None:
            return None
        if table == 'functionObject':                   # alone: the others of the tutorial may take long
            body = FT.get(text, p)
            if rel.endswith('controlDict'):
                text = FT.set_value(Path(h['dir'], rel).read_text(), p, body)
            else:
                text = 'FoamFile { format ascii; class dictionary; object functions; }\n%s\n%s\n' % (p[-1], body)
                p = p[-1:]
        kinds = FT.keys(text, p)
        rows = [(k, FT.get(text, p + [k]) or '') for k, kind in kinds if kind in ('value', 'dict') and k != 'FoamFile']
        if any(kind not in ('value', 'dict') for k, kind in kinds) and p:
            return None                                # (#include or $name; in it: what they bring in is not seen)
        sel = next((k for k, v in rows if v.split() and v.split()[0].strip('"') == e['name']), None)
        if sel is None:
            return None
        # the entries in a dictionary named after the model stand as well beside its name, where the page writes them: moved
        # there when OpenFOAM reads them there too
        own = next((k for k, v in rows if k in (e['name'], e['name'] + 'Coeffs') and v.lstrip().startswith('{')), None)
        if own:
            inner = [(k, FT.get(text, p + [own, k]) or '', kind) for k, kind in FT.keys(text, p + [own])]
            if all(kind in ('value', 'dict') for _, _, kind in inner):
                flat = FT.remove(text, p + [own])
                for k, v, _ in inner:
                    if k not in dict(rows):
                        flat = FT.set_value(flat, p + [k], v)
                if self.run(h, {rel: flat})[0] == 0:
                    text, rows = flat, [(k, v) for k, v in rows if k != own] + [(k, v) for k, v, _ in inner if k not in dict(rows)]
        have = {k: v for k, v in rows}
        needed = {k['name'] for k in e['keywords'] if k.get('required') in ('yes', 'one of') and not k.get('within')}
        # entries of other things that share the dictionary stay (the form of the model does not speak of them)
        ours = {k['name'] for k in e['keywords']}
        fixed = {k for k in have if k == sel or k in KEEP or not p and k not in ours}
        text0 = text

        def put(keys):
            t = text0
            for k in have:
                if k not in keys and k not in fixed:
                    t = FT.remove(t, p + [k])
            return {rel: t}

        rc, log, full = self.run(h, {rel: text0}, True)
        if rc:
            return None
        base = rel + ('!' + '/'.join(q.replace('"', '') for q in p) if p else '')
        if table == 'functionObject':                   # (OpenFOAM copies the function objects of controlDict into a dictionary of their own)
            base = 'system/functions!' + p[-1]
        keys, tries, asked = [k for k in have if k in needed and k not in fixed], 0, {}

        def note(reads):
            asked_of(reads, base, asked)

        note(full)
        if not asked.get(sel):
            return None                                # (it stands in the case, but this run does not use it)
        while tries < 14:
            tries += 1
            rc, log, reads = self.run(h, put(keys), True)
            note(reads)
            if rc == 0:
                break
            i = log.find('FOAM FATAL')
            msg = re.sub(r'\s+', ' ', log[i:i + 1500]) if i >= 0 else ''
            m = re.search(r"[kK]eyword '?(\S+?)'? is undefined in dictionary \"?([^\" ]*)|Essential entry '(\w+)' missing|[kK]eyword '?(\w+)'? not found", msg)
            key = next((x for x in (m.group(1), m.group(3), m.group(4)) if x), None) if m else None
            if key not in have or key in keys:
                # (named in other words, or one of several: the first of the rest whose name the message has, else all)
                rest = [k for k in have if k not in keys and k not in fixed]
                key = next((k for k in rest if re.search(r'(?<!\w)%s(?!\w)' % re.escape(k), msg)), None)
                if key is None:
                    if not rest:
                        return None
                    keys += rest
                    continue
            keys.append(key)
        if rc:
            return None
        # what of these can be left out after all
        needs = []
        for k in list(keys):
            rc, log, reads = self.run(h, put([q for q in keys if q != k]), False)
            if rc:
                needs.append(k)
            else:
                keys.remove(k)
        kinds = None
        if self.kinds:
            def once(values):
                q = put(keys)[rel]
                for k, v in values.items():
                    q = FT.set_value(q, p + [k], v)
                rc, log, _ = self.run(h, {rel: q})
                i = log.find('FOAM FATAL')
                return rc, re.sub(r'\s+', ' ', log[i:i + 1500]) if i >= 0 else ''
            kinds = try_kinds(e, set(keys) | fixed, once, lambda k, n: have[k['name']] if k['name'] in have else {'field<scalar>': 'uniform 0.5', 'field<vector>': 'uniform (1 0 0)', 'Function1<scalar>': '1', 'Function1<vector>': '(1 0 0)', 'field<Type>': 'uniform 0.5'}.get(k.get('type'), '1'))
        return {'state': 'runs', 'needs': needs, **({'kinds': kinds} if kinds else {}), 'given': {k: have[k] for k in needs}, 'with': h['solver'], 'in': case, 'at': '%s %s' % (rel, '/'.join(p)), 'asked': asked, 'values': {k: v for k, v in have.items() if len(v) < 400}}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('version')
    ap.add_argument('catalogue')
    ap.add_argument('uses')
    ap.add_argument('--root')
    ap.add_argument('--work')
    ap.add_argument('--report', required=True)
    ap.add_argument('-j', type=int, default=2)
    ap.add_argument('--limit', type=int, default=20, help='seconds one step of a tutorial may take')
    ap.add_argument('--only', default='')
    ap.add_argument('--tables', default='')
    ap.add_argument('--skip', nargs='*', default=[], help='reports of tries: the models that ran there are left out')
    ap.add_argument('--kinds', action='store_true', help='as in try_models.py')
    a = ap.parse_args()
    cat, uses = json.loads(Path(a.catalogue).read_text()), json.loads(Path(a.uses).read_text())
    T = Tutorials(a.version, a.root or '/opt/openfoam' + a.version, a.work or tempfile.mkdtemp(prefix='try_tutorials_'), a.limit)
    T.kinds = a.kinds
    entries = [(t, e) for t, q in cat['tables'].items() for e in q['entries'] if (not a.only or re.fullmatch(a.only, e['name'])) and (not a.tables or t in a.tables.split(','))]
    ran = {(t, n) for f in a.skip for t, n, r in json.loads(Path(f).read_text()) if r['state'] == 'runs'}
    entries = [(t, e) for t, e in entries if (t, e['name']) not in ran]
    cases = {}
    for t, e in entries:
        for u in uses.get('%s %s' % (t, e['name']), []):
            if u[0] and u[1].startswith(u[0] + '/'):
                cases[u[0]] = cases.get(u[0], 0) + 1
    print('%d tutorials to set up' % len(cases), flush=True)
    with ThreadPoolExecutor(a.j) as ex:
        for c, h in zip(sorted(cases), ex.map(T.host, sorted(cases))):
            print('  %-70s %s %s %s' % (c, h['state'], h.get('seconds', ''), h.get('why', '')[:160]), flush=True)
    done = []

    def one(item):
        t, e = item
        us = [u for u in uses.get('%s %s' % (t, e['name']), []) if u[0] and u[1].startswith(u[0] + '/') and T.hosts.get(u[0], {}).get('state') == 'runs']
        us.sort(key=lambda u: T.hosts[u[0]].get('seconds', 99))
        seen, r = set(), None
        for u in us:
            at = '/'.join(u[2] or [])
            if (u[1], at) in seen or t == 'functionObject' and (not at or at.startswith('#')):      # (named in an #includeFunc: no dictionary to read)
                continue
            seen.add((u[1], at))
            try:
                r = T.learn(t, e, u)
            except Exception as x:                     # noqa: BLE001
                r = None
                print('  !! %s %s in %s: %r' % (t, e['name'], u[0], x), flush=True)
            if r or len(seen) >= 4:
                break
        if us:
            print('  %-28s %-40s %s' % (t, e['name'], '%s needs %s' % (r['in'], r['needs']) if r else 'not (%d tried)' % len(seen)), flush=True)
        if r:
            done.append([t, e['name'], r])
            Path(a.report).write_text(json.dumps(done, indent=0))
    with ThreadPoolExecutor(a.j) as ex:
        list(ex.map(one, entries))
    print('%d models ran in a tutorial' % len(done))


if __name__ == '__main__':
    main()
