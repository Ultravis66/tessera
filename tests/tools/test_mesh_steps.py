#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Mesh steps, meshes one cell thick in the solver setup, fans and inlet profiles, and running a program of OpenFOAM
with put-back: small block meshes, under a minute. Needs OpenFOAM and a built mesher:

    test_mesh_steps.py [<build folder>]        (else $MESHER_BUILD, else ./build)
"""
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / 'tools' / 'solver'), str(REPO / 'tools' / 'mesher_mcp'), str(REPO / 'tools' / 'summary')]
import jumps  # noqa: E402
import meshsteps  # noqa: E402
import programs  # noqa: E402
import setup  # noqa: E402
import slices  # noqa: E402

BUILD = Path(sys.argv[1] if len(sys.argv) > 1 else os.environ.get('MESHER_BUILD') or REPO / 'build').resolve()
bad = 0


def check(name, ok, detail=''):
    global bad
    bad += not ok
    print('  %s %s%s' % ('ok  ' if ok else 'FAIL', name, '' if ok else '  ' + str(detail)))


def wait(pid):
    os.waitpid(pid, 0)


def step(case, sid, dst, **values):
    r = meshsteps.start(case, BUILD, sid, values, dst, 2)
    wait(r['pid'])
    s = Path(r['case']) / 'STATUS'
    return Path(r['case']), s.read_text().strip() if s.exists() else 'no STATUS: ' + (Path(r['case']) / 'log.run_mesher').read_text()[-400:]


def defaults(sid, case=None):
    return {f['path']: f['value'] for f in meshsteps.step_form(case, sid)['fields']}


def run(case, name, **kw):
    programs.start(case, BUILD, name, kw.pop('values', {}), **kw)
    t = time.time()
    while programs.running(case) and time.time() - t < 60:
        time.sleep(0.1)
    return programs.state(case)


def files(case):
    return {f: v[1] for f, v in programs.scan(case).items() if not f.endswith('.foam')}


def content(case):
    return {f: (case / f).read_bytes() for f in programs.scan(case)}


# ---- without any program: the text of a help page, a slice, a pair with a pressure step
args, options, about = programs.parse_help('''
Usage: mapThings [OPTIONS] <sourceCase> <field name>
options:
  -case <dir>       specify alternate case directory, default is the cwd
  -libs '("lib1.so" ... "libN.so")'
                    pre-load libraries
  -consistent       source and target
                    are the same
  -mapMethod <word>
                    specify the mapping method
  -help             print the usage

Maps things.

Using: OpenFOAM-14 (see https://openfoam.org)
''')
check('a help text becomes a form', args == ['sourceCase', 'field name'] and [o['name'] for o in options] == ['case', 'libs', 'consistent', 'mapMethod', 'help']
      and options[2]['help'] == 'source and target are the same' and options[3]['value'] == 'word' and about == 'Maps things.', (args, options, about))
check('a fan curve is read from pairs', jumps.table('0 50; 0.2 10\n0.1,40') == [(0.0, 50.0), (0.1, 40.0), (0.2, 10.0)], jumps.table('0 50; 0.2 10\n0.1,40'))

if not (BUILD / 'bin').is_dir():
    print('mesh steps: no mesher build at %s: the rest is SKIPPED' % BUILD)
    sys.exit(1 if bad else 0)

tmp = Path(tempfile.mkdtemp(prefix='mesh_steps_'))
try:
    # a block 2 x 1 x 0.5 m: the slab of half a round channel about the x axis
    grid = defaults('blocks')
    b, s = step(None, 'blocks', tmp / 'box', **dict(grid, how='text', text='''vertices ((0 0 0) (2 0 0) (2 1 0) (0 1 0) (0 0 0.5) (2 0 0.5) (2 1 0.5) (0 1 0.5));
blocks (hex (0 1 2 3 4 5 6 7) (20 10 4) simpleGrading (1 1 1));
boundary
(
    axis { type symmetryPlane; faces ((0 1 5 4)); }
    wall { type wall; faces ((3 7 6 2)); }
    inlet { type patch; faces ((0 4 7 3)); }
    outlet { type patch; faces ((1 2 6 5)); }
    back { type symmetryPlane; faces ((0 3 2 1)); }
    front { type symmetryPlane; faces ((4 5 6 7)); }
);''' if 'text' in grid else ''))
    check('a mesh from blocks', s.startswith('PASS cells=800'), s)
    form = defaults('flatten', b)
    check('make it 2D proposes a round mesh about the patch "axis"', form['kind'] == 'round' and form['axis'] == [1.0, 0.0, 0.0] and form['axisPoint'][1] == 0, form)
    w, s = step(b, 'flatten', tmp / 'wedge', **dict(form, angle=4))
    check('round: one cell thick', s.startswith('PASS cells=200'), s)
    f, s = step(b, 'flatten', tmp / 'flat', **dict(form, kind='flat', thickness=0.1))
    check('flat: one cell thick', s.startswith('PASS cells=200'), s)
    check('the 3D mesh is as it was', len(meshsteps.patches_of(b)) == 6 and meshsteps.info(b)['slice'] is None)
    sl = slices.info(w)
    check('the angle of the wedge is measured', sl['kind'] == 'round' and abs(sl['angle'] - 4) < 1e-6 and abs(sl['circle'] - 90) < 1e-4, sl)
    check('the thickness of the flat mesh is measured', abs(slices.info(f)['thickness'] - 0.1) < 1e-9, slices.info(f))

    # ---- the solver setup of the wedge
    m = setup.load(w)
    for path, value in (('physics.time', 'steady'), ('physics.turbulence', 'laminar'), ('monitors.forcePatches', ['wall']), ('monitors.coefficients', True),
                        ('boundaries.inlet.profile', 'laminar'), ('boundaries.inlet.speed', 0.2)):
        m = setup.set_value(w, m, path, value) or m
    ctx = setup.Context(w, m) if hasattr(setup, 'Context') else None
    form = setup.form(w, m)
    mon = next(q for q in form['sections'] if q['id'] == 'monitors')['fields']
    check('the page says what a wedge stands for', any('wedge of 4 degrees' in str(q['value']) for q in mon), mon)
    text = json.dumps({str(k): str(v) for k, v in setup.generate(w, m).items()})
    check('a developed inlet is written', 'flowRateInletVelocity' in text and 'laminarBL' in text and 'meanVelocity' in text)

    # ---- a fan in the wedge
    j, s = step(w, 'baffle', tmp / 'fan', **dict(defaults('baffle', w), kind='jump', name='disc', where='plane', point=[1, 0.5, 0], normal=[1, 0, 0]))
    check('a pair for a fan, and the mesh passes', s.startswith('PASS') and {p['name']: p['type'] for p in meshsteps.patches_of(j)}.get('disc_behind') == 'cyclic', s)
    m = setup.load(j)
    m = setup.set_value(j, m, 'physics.turbulence', 'laminar') or m
    m = setup.set_value(j, m, 'boundaries.disc.jump', 'fan') or m
    m = setup.set_value(j, m, 'boundaries.disc.fanRise', 5.0) or m
    text = json.dumps({str(k): str(v) for k, v in setup.generate(j, m).items()})
    check('the fan is written on both sides', text.count('fanPressureJump') == 2, text.count('fanPressureJump'))

    # ---- a step in the case itself, and back
    was = (f / 'constant/polyMesh/points').read_bytes()
    _, s = step(f, 'transform', None, **dict(defaults('transform', f), scale=2))
    check('scaled in the case itself', s.startswith('PASS') and abs(slices.info(f)['thickness'] - 0.2) < 1e-9, s)
    meshsteps.undo(f)
    check('undo puts the mesh back', (f / 'constant/polyMesh/points').read_bytes() == was)

    # ---- programs
    names = [p['name'] for p in programs.catalogue(BUILD)]
    check('the programs are listed', len(names) > 100 and 'setFields' in names and 'dsmcFoam' in names, len(names))
    d = programs.describe(BUILD, 'createPatch', f)
    check('a program knows its dictionary and has a template', d['dict'] and d['dict']['path'] == 'system/createPatchDict' and d['dict']['templates'], d['dict'])
    check('a dictionary with a mistake is found out', 'line' in (programs.test_dict(BUILD, f, 'system/xDict', 'a 1;\nb { c') or ''), programs.test_dict(BUILD, f, 'system/xDict', 'a 1;\nb { c'))
    check('and a good one passes', programs.test_dict(BUILD, f, 'system/xDict', 'a 1;\nb { c 2; }\n') is None)
    was = content(f)
    r = run(f, 'transformPoints', values={'arg0': 'scale=(3 3 3)'})
    check('a program that changes the mesh: it is checked', r['last']['error'] is None and (r['last']['mesh'] or '').startswith('PASS') and 'constant/polyMesh/points' in r['last']['changed'], r['last'])
    programs.put_back(f)
    now = content(f)
    check('put back: every file as it was', now == was, [k for k in set(now) | set(was) if now.get(k) != was.get(k)])
    r = run(f, 'gambitToFoam', values={'arg0': 'nothing.neu'})
    check('a program that fails says why', bool(r['last']['error']), r['last'])
    try:
        programs.start(f, BUILD, 'transformPoints', {})
        check('a missing argument is refused', False)
    except meshsteps.StepError:
        check('a missing argument is refused', True)
finally:
    shutil.rmtree(tmp, ignore_errors=True)
print('mesh steps: %s' % ('all checks passed' if not bad else '%d FAILED' % bad))
sys.exit(1 if bad else 0)
