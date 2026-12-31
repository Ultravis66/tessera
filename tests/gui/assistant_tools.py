#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""The assistant's pre-processing and solver tools, driven the way the GUI's chat drives them.

    tests/gui/assistant_tools.py [--build DIR] [--no-run]

No AI service is called. The tools are called through gui/server.py run_ai_tool (the function the
chat calls for every tool use, with the access level of the assistant settings), and the tool list
is read through the stdio MCP server (what Claude Code and Codex start). Cases are made under
work/assistant_tools/ (the work root of this test; nothing outside it is written).

Checked:
  - access: at read level every write tool is refused with the chat's message; the stdio server
    lists exactly the expected tools at read, write and full level and refuses a write tool at read
  - new_case: a case from a geometry file, the original untouched, the same name refused
  - prep_inspect: patches and checks of a file and of a case's surface; with operations a preview; a new geometry
    from shapes alone (a NACA airfoil in a disk), refused when the first operation makes no shape
    that writes nothing; the surface open in the Pre-processor tab is not touched
  - prep_apply: the result in <work root>/.preprocess/<name>.fms (where the tab's export puts it),
    the original untouched, an existing name refused, a failing operation writes nothing, newCase
    makes a case with the patch types set by the operations
  - solver_get: the form's sections, fields and boundaries, the mesh method, a section in full
  - solver_set: a value changed and on disk where the Solve tab reads it, knock-on changes
    reported, an invalid value refused with the setup's own message and nothing changed (all or
    nothing), a case outside the work roots refused; the browser is told to reload the Solve tab
  - solver_write: refused while the setup has errors (naming them), writes without
  - solver_start / solver_status / solver_stop: refused before the files are written; a tiny
    single-core laminar steady run to its end (a few seconds), a second start refused while it runs,
    status with residuals and the steady-stop state; then transient, stopped by solver_stop with its
    state saved (--no-run skips both runs)
Meshes with two threads, runs the solver on one core."""
import argparse
import hashlib
import importlib.util
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
FAILED = []

EXPECTED_READ = {
    'list_cases', 'get_settings', 'explain_setting', 'validate', 'propose_change', 'run_status', 'quality_report',
    'layer_coverage', 'locate', 'compare_runs', 'debug_catalog', 'debug_probe', 'debug_pins', 'app_help',
    'geometry_summary', 'geometry_gaps', 'geometry_measure', 'geometry_at', 'viewer',
    'prep_inspect', 'solver_get', 'solver_explain', 'solver_problems', 'solver_status',
    'solver_periodic_check',
    'results_info', 'results_performance', 'results_aero_point', 'solver_study_status', 'results_propeller_point',
    'look_at_picture'}
EXPECTED_WRITE = EXPECTED_READ | {
    'results_turbo_set', 'results_blade_to_blade', 'results_meridional', 'results_profiles', 'results_speedline',
    'results_view', 'results_section', 'results_tip_leakage', 'results_planes',
    'results_aero_surface', 'results_aero_polar', 'solver_study_start', 'solver_study_stop',
    'results_propeller_history', 'results_propeller_curve', 'results_video', 'solver_snapshot_add',
    'export_mesh', 'apply_change', 'run_mesh', 'remesh', 'parts', 'stop_mesh', 'debug_pin',
    'new_case', 'prep_apply', 'solver_set', 'solver_write', 'solver_start', 'solver_stop',
    'solver_periodic_join', 'solver_rows'}
EXPECTED_FULL = EXPECTED_WRITE | {'script_run', 'script_status', 'web_read', 'github', 'notes', 'wait_for'}


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def sha(f):
    return hashlib.sha256(Path(f).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--build', type=Path, default=REPO / 'build-of14')
    ap.add_argument('--work', type=Path, default=REPO / 'work' / 'assistant_tools')
    ap.add_argument('--no-run', action='store_true', help='skip the solver run (files only)')
    a = ap.parse_args()
    build, work = a.build.resolve(), a.work.resolve()
    if not (build / 'bin' / 'cartesianMesh').exists():
        sys.exit('no mesher in %s (give --build)' % build)
    # a clean work root; HOME inside it, because the GUI module tidies its settings folder on import
    if work.exists():
        shutil.rmtree(work)
    (work / 'home').mkdir(parents=True)
    os.environ.update(MESHER_WORK_ROOT=str(work), MESHER_BUILD=str(build), HOME=str(work / 'home'))
    os.environ.setdefault('MESHER_OF_MODELS', str(REPO / 'work' / 'of_models'))
    spec = importlib.util.spec_from_file_location('gui_server', REPO / 'gui' / 'server.py')
    gui = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(gui)
    mcp, geometry, prep, solve = gui.mcp, gui.geometry, gui.prep, gui.solve
    sys.path.insert(0, str(REPO / 'tools' / 'preprocess'))
    from surface import Model

    def tool(name, args, access='write'):
        text, err = gui.run_ai_tool(name, args, access)
        return (text if err else json.loads(text)), err

    # ---- a geometry file outside the work root's cases: a channel, ASCII STL with named solids
    src_dir = work / 'geometry'
    import numpy as np
    m = Model(np.zeros((0, 3)), np.zeros((0, 3), np.int64), np.zeros(0, np.int64), [])
    m.apply('add_box', min=[0, 0, 0], max=[0.2, 0.05, 0.05], name='wall',
            faces=['inlet', 'outlet', 'wall', 'wall', 'wall', 'wall'])
    stl = src_dir / 'channel.stl'
    m.write(stl)
    orig = sha(stl)

    print('access')
    for name in sorted(EXPECTED_WRITE - EXPECTED_READ):
        text, err = gui.run_ai_tool(name, {'case': 'channel'}, 'read')
        if not check(err and text == 'error: %s is not allowed at this access level (read)' % name,
                     'read level: %s refused with the chat\'s message' % name):
            print('        ' + str(text)[:200])
    check(set(mcp.allowed_tools('read')) == EXPECTED_READ, 'read-level tool table: exactly the expected names')
    check(set(mcp.allowed_tools('write')) == EXPECTED_WRITE, 'write-level tool table: exactly the expected names')
    check(set(mcp.allowed_tools('full')) == EXPECTED_FULL, 'full-level tool table: exactly the expected names')

    print('new_case')
    r, err = tool('new_case', {'file': str(stl), 'name': 'channel'})
    case = work / 'channel'
    check(not err and Path(r['case']) == case and (case / 'constant' / 'triSurface' / 'channel.stl').exists()
          and (case / 'system' / 'meshDict').exists(), 'a case from a geometry file: %s' % (r if err else r['case']))
    check(sha(stl) == orig, 'the geometry file itself is untouched')
    check(sorted(r.get('geometry', {}).get('patches', [])) == ['inlet', 'outlet', 'wall'] if not err else False,
          'its patches are read from the file (%s)' % (None if err else r['geometry']['patches']))
    acts = geometry.pop_viewer_actions(mcp.WORK_ROOT)
    check({'action': 'refresh', 'what': 'cases', 'case': str(case)} in acts, 'the browser is told to refresh its case list')
    r, err = tool('new_case', {'file': str(stl), 'name': 'channel'})
    check(err and 'exists already' in r, 'the same name again: refused (%s)' % r[:80] if err else 'the same name again: refused')
    r, err = tool('new_case', {'file': '/etc/hostname', 'name': 'other'})
    check(err and 'geometry must be one of' in r and not (work / 'other').exists(), 'a file that is not geometry: refused')

    print('prep_inspect')
    r, err = tool('prep_inspect', {'file': str(stl)}, 'read')
    names = sorted(p['name'] for p in r['patches']) if not err else []
    check(not err and names == ['inlet', 'outlet', 'wall'] and r['checks']['openEdges'] == 0,
          'read level: patches and checks of a file (%s, %s)' % (names, None if err else r['checks']))
    r, err = tool('prep_inspect', {'case': 'channel'}, 'read')
    check(not err and r['triangles'] == 12, "a case's surface (%s triangles)" % (None if err else r['triangles']))
    r, err = tool('prep_inspect', {'file': str(stl), 'ops': [{'op': 'scale', 'factor': 1000},
                                                           {'op': 'rename_patch', 'patch': 'wall', 'name': 'duct'}]}, 'read')
    check(not err and abs(r['bounds'][1][0] - 200) < 1e-9 and 'duct' in [p['name'] for p in r['patches']]
          and len(r['done']) == 2, 'operations as a preview: scaled and renamed (%s)' % (r if err else r['done']))
    r, err = tool('prep_inspect', {'ops': [{'op': 'add_airfoil', 'code': '0012', 'chord': 1, 'z0': 0, 'z1': 0.1},
                                           {'op': 'add_cylinder', 'p0': [0.25, 0, 0], 'p1': [0.25, 0, 0.1], 'radius': 20,
                                            'name': 'farfield', 'ends': ['side1', 'side2']}]}, 'read')
    check(not err and sorted(p['name'] for p in r['patches']) == ['farfield', 'lower', 'side1', 'side2', 'tip', 'upper'],
          'a new geometry from shapes alone: an airfoil and a disk (%s)' % (r if err else [p['name'] for p in r['patches']]))
    r, err = tool('prep_inspect', {'ops': [{'op': 'scale', 'factor': 2}]}, 'read')
    check(err, 'without a file or a case the first operation must make a shape (%s)' % r)
    check(not (work / '.preprocess').exists() and sha(stl) == orig, 'the preview wrote nothing')
    check(prep.STATE['model'] is None, 'the surface open in the Pre-processor tab is not touched (none open)')

    print('prep_apply')
    ops = [{'op': 'scale', 'factor': 1000}, {'op': 'rename_patch', 'args': {'patch': 'wall', 'name': 'duct'}},
           {'op': 'set_type', 'patch': 'outlet', 'type': 'patch'}]
    r, err = tool('prep_apply', {'file': str(stl), 'ops': ops, 'name': 'channel_mm'})
    out = work / '.preprocess' / 'channel_mm.fms'
    check(not err and Path(r['file']) == out and out.exists(), 'the result where the tab\'s export puts it: %s' % (r if err else r['file']))
    if out.exists():
        back = Model.load(out)
        check(abs(back.P[:, 0].max() - 200) < 1e-6 and 'duct' in [p['name'] for p in back.patches],
              'the written surface carries the operations (scaled, renamed)')
    check(sha(stl) == orig, 'the original file is untouched')
    r, err = tool('prep_apply', {'file': str(stl), 'ops': ops, 'name': 'channel_mm'})
    check(err and 'exists already' in r, 'the same name again: refused, the file is not replaced')
    r, err = tool('prep_apply', {'file': str(stl), 'ops': [{'op': 'nonsense'}], 'name': 'bad'})
    check(err and 'operation 1 (nonsense)' in r and not (work / '.preprocess' / 'bad.fms').exists(),
          'a failing operation: refused, nothing written (%s)' % (r[:90] if err else r))
    r, err = tool('prep_apply', {'case': 'channel', 'name': 'channel_prep', 'newCase': True,
                                 'ops': [{'op': 'rename_patch', 'patch': 'wall', 'name': 'duct'},
                                         {'op': 'set_type', 'patch': 'duct', 'type': 'wall'}]})
    md = (work / 'channel_prep' / 'system' / 'meshDict')
    check(not err and r.get('case') == str(work / 'channel_prep') and md.exists()
          and 'duct' in md.read_text() and (work / 'channel_prep' / 'constant' / 'triSurface' / 'channel_prep.fms').exists(),
          'newCase: a case made from the result (%s)' % (r if err else r.get('case')))
    check(prep.STATE['model'] is None, 'the Pre-processor tab\'s surface is still not touched')
    geometry.pop_viewer_actions(mcp.WORK_ROOT)
    # the tab's own endpoints (gui/server.py api_prep_post) after the session refactor of gui/prep.py, and the
    # assistant beside a surface open in the tab
    s = gui.api_prep_post('open', {'path': str(stl)})
    s = gui.api_prep_post('op', {'op': 'scale', 'args': {'factor': 10}})
    s = gui.api_prep_post('undo', {})
    check(s['loaded'] and abs(s['bounds'][1][0] - 0.2) < 1e-12 and s['history'] == ['open channel.stl'],
          'the tab: open, an operation and its undo (%s)' % s['history'])
    tab_model, tab_history = prep.STATE['model'], list(prep.STATE['history'])
    tool('prep_inspect', {'file': str(stl), 'ops': [{'op': 'scale', 'factor': 3}]}, 'read')
    tool('prep_apply', {'file': str(stl), 'ops': [{'op': 'scale', 'factor': 3}], 'name': 'channel_x3'})
    check(prep.STATE['model'] is tab_model and prep.STATE['history'] == tab_history
          and abs(prep.STATE['model'].P[:, 0].max() - 0.2) < 1e-12,
          'the assistant\'s operations leave the surface open in the tab as it was')
    s = gui.api_prep_post('export', {'name': 'tab_export'})
    check(Path(s['file']) == work / '.preprocess' / 'tab_export.fms' and Path(s['file']).exists(),
          'the tab\'s export writes to the same place (%s)' % s['file'])

    print('mesh (two threads)')
    # small enough for a quick solver run: no finer cells at the walls (a few thousand cells)
    import re
    text = (case / 'system' / 'meshDict').read_text()
    size = re.search(r'^maxCellSize\s+([\d.eE+-]+);', text, re.M).group(1)
    (case / 'system' / 'meshDict').write_text(re.sub(r'(?m)^boundaryCellSize\s+[^;]+;', 'boundaryCellSize %s;' % size, text))
    mcp.t_run_mesh({'case': str(case), 'threads': 2, 'build': str(build), 'timeoutMin': 10, 'stallMin': 5})
    t0 = time.time()
    while mcp.is_running(case) and time.time() - t0 < 600:
        time.sleep(1)
    status = (case / 'STATUS').read_text().strip() if (case / 'STATUS').exists() else 'no STATUS'
    if not check(status.startswith('PASS'), 'the channel is meshed (%s)' % status[:80]):
        return work, False

    print('solver_get / solver_explain / solver_problems')
    r, err = tool('solver_get', {'case': 'channel'}, 'read')
    fields = {f['path']: f for s in r.get('sections', []) for f in s['fields']} if not err else {}
    check(not err and 'physics.turbulence' in fields and 'run.cores' in fields and 'choices' in fields['physics.turbulence'],
          'read level: the form\'s sections and fields (%d fields)' % len(fields))
    roles = {b['patch']: b['role'] for b in r.get('boundaries', [])} if not err else {}
    check(roles == {'inlet': 'velocityInlet', 'outlet': 'pressureOutlet', 'wall': 'wall'},
          'the boundaries with their conditions (%s)' % roles)
    check(not err and r['mesh'] == 'snapped' and isinstance(r['problems'], list), 'the mesh method (%s) and the problems' % (None if err else r['mesh']))
    r, err = tool('solver_status', {'case': 'channel'}, 'read')
    check(not err and not r['running'] and r['state'] == 'NONE' and not (case / '.solver').exists(),
          'solver_status before any run: not run, and no read tool so far wrote into the case (%s)' % (r if err else r['text']))
    form = solve.state(case)       # (the tab's own state makes the case's .solver folder)
    tab = {f['path']: f['value'] for s in form['sections'] for f in s['fields']}
    check(all(tab[k] == fields[k]['value'] for k in tab) and set(tab) == set(fields),
          'the same fields and values as the Solve tab\'s state')
    r, err = tool('solver_get', {'case': 'channel', 'section': 'physics'}, 'read')
    check(not err and r['section']['id'] == 'physics' and any(f.get('help') for f in r['section']['fields']),
          'one section in full, with help')
    r, err = tool('solver_get', {'case': 'channel', 'section': 'inlet'}, 'read')
    check(not err and r['boundaries'][0]['patch'] == 'inlet' and r['boundaries'][0]['fields'], 'one patch in full')
    r, err = tool('solver_explain', {'case': 'channel', 'path': 'physics.turbulence'}, 'read')
    check(not err and r.get('help') and r.get('options'), 'solver_explain: help and choices of a field')
    r, err = tool('solver_problems', {'case': 'channel'}, 'read')
    check(not err and 'ready' in r, 'solver_problems (%s)' % (r if err else r['problems']))

    print('solver_set')
    setup_file = case / 'system' / 'solverSetup.json'
    r, err = tool('solver_set', {'case': 'channel', 'values': {'physics.turbulence': 'laminar', 'physics.fluid': 'water',
                                                               'run.cores': 1, 'run.iterations': 2000}})
    changed = {c['path']: c['to'] for c in r.get('changed', [])} if not err else {}
    # (one core may be what the setup had already: then it is no change)
    check(not err and changed.get('physics.turbulence') == 'laminar' and changed.get('run.cores', 1) == 1
          and json.loads(setup_file.read_text())['run']['cores'] == 1,
          'values changed: %s' % (r if err else sorted(changed)))
    check('physics.rho' in changed, 'knock-on changes are reported (the fluid\'s properties: rho %s)' % changed.get('physics.rho'))
    saved = json.loads(setup_file.read_text()) if setup_file.exists() else {}
    tab = {f['path']: f['value'] for s in solve.state(case)['sections'] for f in s['fields']}
    check(saved.get('physics', {}).get('turbulence') == 'laminar' and tab.get('physics.turbulence') == 'laminar',
          'on disk in system/solverSetup.json, and the Solve tab\'s state shows it')
    acts = geometry.pop_viewer_actions(mcp.WORK_ROOT)
    check({'action': 'refresh', 'what': 'solve', 'case': str(case)} in acts, 'the browser is told to reload the Solve tab')
    before = setup_file.read_text()
    S_ = sys.modules['setup']
    try:
        S_.set_value(case, S_.load(case), 'physics.turbulence', 'bogus')
        want = None
    except S_.SetupError as e:
        want = str(e)
    r, err = tool('solver_set', {'case': 'channel', 'values': {'run.cores': 2, 'physics.turbulence': 'bogus'}})
    check(err and want and want in r and setup_file.read_text() == before,
          'an invalid value: refused with the setup\'s message (%s), the valid one before it not kept' % (r[:100] if err else r))
    r, err = tool('solver_set', {'case': '/etc', 'values': {'run.cores': 1}})
    check(err and 'inside one of the case folders' in r, 'a case outside the work roots: refused')
    r, err = tool('solver_set', {'case': 'channel', 'values': {'physics.nothing': 1}})
    check(err and 'no setting physics.nothing' in r, 'an unknown path: refused')

    print('solver_write')
    r, err = tool('solver_set', {'case': 'channel', 'values': {'boundaries.outlet.role': 'unassigned'}})
    check(not err and not r['ready'] and any(p['where'] == 'boundaries.outlet' for p in r['problems']),
          'a patch without a condition: the problems afterwards say so')
    r, err = tool('solver_write', {'case': 'channel'})
    check(err and 'boundaries.outlet' in r and not (case / '0' / 'U').exists(), 'solver_write with an error: refused, naming it, nothing written')
    r, err = tool('solver_set', {'case': 'channel', 'values': {'boundaries.outlet.role': 'pressureOutlet'}})
    check(not err and r['ready'], 'the condition back: ready')
    r, err = tool('solver_start', {'case': 'channel'})
    check(err and 'solver_write first' in r, 'solver_start before the files are written: refused (%s)' % (r[:90] if err else r))
    r, err = tool('solver_write', {'case': 'channel'})
    check(not err and '0/U' in r['written'] and (case / '0' / 'U').exists() and (case / 'system' / 'controlDict').exists(),
          'solver_write: the case files written (%s)' % (r if err else ', '.join(r['written'])))

    if a.no_run:
        print('solver run skipped (--no-run)')
        return work, True
    print('solver_start / solver_status / solver_stop (one core)')
    sys.path.insert(0, str(REPO / 'tools' / 'solver'))
    import run as R_

    def wait(seconds, until):
        t0, st = time.time(), {}
        while time.time() - t0 < seconds:
            st, e = tool('solver_status', {'case': 'channel'}, 'read')
            if e or until(st):
                break
            time.sleep(0.5)
        return st

    try:
        # 1. steady: runs to its end (this channel converges in about a hundred iterations, a few seconds)
        r, err = tool('solver_start', {'case': 'channel'})
        check(not err and r['cores'] == 1 and r['state'] == 'RUNNING', 'started on one core (%s)' % r)
        r2, err2 = tool('solver_start', {'case': 'channel'})
        check(err2 and 'already running' in r2, 'a second start while it runs: refused (%s)' % str(r2)[:80])
        st = wait(90, lambda s: not s.get('running'))
        check(st.get('state') in ('CONVERGED', 'FINISHED') and st.get('steps', 0) >= 1
              and {'U', 'p'} <= set(st.get('residuals', {})),
              'steady run to its end; solver_status: %s, %s steps, residuals %s' % (st.get('text'), st.get('steps'), st.get('residuals')))
        check(st.get('steadyStop', {}).get('on') is True, 'solver_status: the steady-stop state (%s)' % st.get('steadyStop'))
        # 2. transient (does not converge by itself): stopped by solver_stop. The steady results are cleared
        # here by the test, as the Solve tab's Start fresh would (the assistant's tools do not delete results).
        R_.clear(case)
        r, err = tool('solver_set', {'case': 'channel', 'values': {'physics.time': 'transient', 'run.endTime': 100,
                                                                   'run.deltaT': 0.001, 'run.adjustTimeStep': False,
                                                                   'run.writeInterval': 100}})
        check(not err and r['ready'] and any(x['path'] == 'run.deltaT' for x in r['appeared']),
              'transient: the time-step fields appear (%s)' % (r if err else [x['path'] for x in r['appeared']]))
        tool('solver_write', {'case': 'channel'})
        r, err = tool('solver_start', {'case': 'channel'})
        check(not err, 'transient run started (%s)' % r)
        # stopped a second or two after the start: OpenFOAM ignores a change to controlDict within 10 s of the
        # stamp it read (fileModificationSkew), so before tools/solver/run.py moved the stamp on, this run went on
        st = wait(60, lambda s: s.get('steps', 0) >= 5 or not s.get('running'))
        check(st.get('running') and st.get('steps', 0) >= 5, 'running: %s steps' % st.get('steps'))
        r, err = tool('solver_stop', {'case': 'channel'})
        check(not err and 'stops' in r['done'], 'solver_stop: %s' % r)
        st = wait(60, lambda s: not s.get('running'))
        check(not st.get('running') and st.get('state') == 'STOPPED' and float(st.get('latestTime') or 0) > 0,
              'stopped with its state saved (%s, latest time %s)' % (st.get('text'), st.get('latestTime')))
        r, err = tool('solver_stop', {'case': 'channel'})
        check(err and 'not running' in r, 'solver_stop when nothing runs: refused')
    finally:
        t0 = time.time()
        while R_.running(case) and time.time() - t0 < 30:
            time.sleep(1)
        if R_.running(case):                          # never leave it running
            R_.stop(case, mcp._bashrc(), 'abort')
            check(False, 'the solver had to be aborted by the test')
    return work, True


def mcp_protocol(work):
    """The tool list through the stdio server, as Claude Code or Codex sees it."""
    print('MCP server (stdio)')
    for access, want in (('read', EXPECTED_READ), ('write', EXPECTED_WRITE), ('full', EXPECTED_FULL)):
        env = dict(os.environ, MESHER_WORK_ROOT=str(work), MESHER_ACCESS=access, MESHER_AI='1')
        msgs = [{'jsonrpc': '2.0', 'id': 1, 'method': 'initialize', 'params': {'protocolVersion': '2025-06-18'}},
                {'jsonrpc': '2.0', 'method': 'notifications/initialized'},
                {'jsonrpc': '2.0', 'id': 2, 'method': 'tools/list'},
                {'jsonrpc': '2.0', 'id': 3, 'method': 'tools/call', 'params': {'name': 'solver_set', 'arguments': {'case': 'channel', 'values': {'run.cores': 1}}}},
                {'jsonrpc': '2.0', 'id': 4, 'method': 'tools/call', 'params': {'name': 'solver_problems', 'arguments': {'case': 'channel'}}}]
        p = subprocess.run([sys.executable, str(REPO / 'tools' / 'mesher_mcp' / 'server.py')], env=env, text=True,
                           input=''.join(json.dumps(x) + '\n' for x in msgs), capture_output=True, timeout=120)
        replies = {r['id']: r for r in map(json.loads, p.stdout.splitlines())}
        names = {t['name'] for t in replies.get(2, {}).get('result', {}).get('tools', [])}
        check(names == want, '%s level: exactly the expected %d tools (missing %s, extra %s)'
              % (access, len(want), sorted(want - names), sorted(names - want)))
        if access == 'read':
            check('error' in replies.get(3, {}) and 'not allowed' in replies[3]['error']['message'],
                  'read level: a solver_set call is refused by the server')
        ok = replies.get(4, {}).get('result', {})
        check(ok.get('isError') is False and '"ready"' in ok['content'][0]['text'],
              '%s level: solver_problems answers through the protocol' % access)


if __name__ == '__main__':
    work, meshed = main()
    if meshed:
        mcp_protocol(work)
    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)
