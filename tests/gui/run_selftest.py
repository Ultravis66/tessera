#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Browser self-tests of the GUI: a headless Chromium-family browser loads the page with ?selftest=<name>, the
page runs tests/gui/selftest/<name>.js and reports its checks to the test server as it makes them; this script
reads them there, prints them and ends the browser the moment the test is done.

    GUI_TEST_CASES=<folder of cases> tests/gui/run_selftest.py [name ...]

That is all it needs: the browser is found (Edge or Chrome; GUI_TEST_BROWSER names another), a test server is
started on a free port for the cases (or --url names one that runs: MESHER_SELFTEST_DIR=tests/gui/selftest
MESHER_WORK_ROOT=<cases> python3 gui/server.py --port 8766), and the folder for its files is chosen
(GUI_TEST_OUT, with GUI_TEST_OUT_WIN its Windows spelling, name another).

Made to come through what has broken it: every test gets a browser profile of its own and a throw-away copy
of its case; browsers, profiles and copies that an earlier run left (it was killed, the machine lost power)
are removed first; the Windows tools are called by their full path; the browser and the server are tried
before the first test; a test that hangs is stopped at --limit seconds, or after --stall seconds without a new
line, and reported with the lines it had sent; the browser's own dialogs are answered by the test helper;
--hold-solver pauses running foamRun processes for the duration and a guardian lets them go on even if this
script is killed. tests/gui/check_runner.py drills all of that.

Names: browse, cht, cht_results, export, files, guide, handover, layers, mesher, monitor_page, notes, odd_cases, parts, pick_parts, prep_all, prep_bodies, prep_domain, prep_open, solid_features, remesh, results, results_line, results_movie, results_scene, results_vortices, settings, setup, sliding, sliding_join, solver, solver_monitor, warnings.
results_scene opens a copy (scene_gui) of the dam break that tests/solver/movies/run.py records; remesh needs
the flap of tests/solver/remesh/run.py; they are skipped when those are not in GUI_TEST_CASES. The tests that
work on several cases by name run on the cases themselves (IN_PLACE), as every test does with --in-place.
"""
import argparse
import html
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from pathlib import Path

NAMES = ['mesher', 'browse', 'guide', 'notes', 'export', 'settings', 'layers', 'pick_parts', 'wall_views', 'solver', 'solver_monitor', 'monitor_page', 'files', 'odd_cases', 'results', 'results_vortices', 'results_movie', 'results_scene', 'results_line', 'handover', 'prep_bodies', 'prep_open', 'prep_all', 'prep_domain', 'solid_features', 'setup', 'sliding', 'sliding_join', 'cht', 'cht_results', 'warnings', 'parts', 'remesh']
# tests that open a case of their own (unless --case is given)
CASE_OF = {'setup': 'wing_disk', 'files': 'bubble', 'results_scene': 'scene_gui', 'remesh': 'remesh_gui', 'parts': 'parts_project', 'warnings': 'warn_layers', 'sliding': 'sliding_demo', 'sliding_join': 'sliding_stator', 'cht': 'cht_fluid', 'cht_results': 'cht_result'}
# cases the tests make: removed before the test when GUI_TEST_CASES names the server's case folder
MADE = {'sliding_join': 'sliding_joined_selftest', 'cht': 'cht_joined_selftest'}


# tests that work on several cases by name (a project and its parts, cases that are joined): on the cases themselves
IN_PLACE = {'parts', 'sliding', 'sliding_join', 'cht', 'cht_results', 'warnings', 'remesh', 'results_scene', 'results_movie'}
SCRATCH = 'selftest_copy_'
WINDRIVE = Path('/mnt') / 'c'          # where WSL shows the Windows system drive
WIN = WINDRIVE / 'Windows' / 'System32'
POWERSHELL = next((str(q) for q in (WIN / 'WindowsPowerShell' / 'v1.0' / 'powershell.exe',) if q.exists()), None)


def windows_browser(browser):
    return str(browser).startswith('/mnt/') and POWERSHELL is not None


def powershell(script, timeout=60):
    """A PowerShell command of the Windows side, by its full path (after a restart of the machine the Windows
    folders are not always on the PATH of a WSL shell, and a clean-up that cannot find its tool cleans nothing)."""
    try:
        r = subprocess.run([POWERSHELL, '-NoProfile', '-Command', script], capture_output=True, text=True, timeout=timeout, cwd=str(WINDRIVE))
        return r.stdout
    except (OSError, subprocess.TimeoutExpired):
        return ''


def browsers_on(marker, windows):
    """Process ids of the headless browsers whose command line holds marker (a profile folder of this suite)."""
    pids = []
    if windows:
        ps = ("Get-CimInstance Win32_Process | Where-Object { $_.Name -match 'msedge|chrome' -and $_.CommandLine -like '*%s*' } "
              "| ForEach-Object { $_.ProcessId }" % marker.replace("'", "''"))
        pids = [int(x) for x in re.findall(r'^\s*(\d+)\s*$', powershell(ps), re.M)]
    else:
        for d in os.listdir('/proc'):
            if not d.isdigit() or int(d) == os.getpid():
                continue
            try:
                with open('/proc/%s/cmdline' % d, 'rb') as f:
                    cmd = f.read().replace(b'\0', b' ').decode('utf-8', 'replace')
            except OSError:
                continue
            if marker in cmd and '--headless' in cmd:
                pids.append(int(d))
    return pids


def stop_browsers(marker, windows):
    """Stop the browsers running on a profile folder of this suite, by their exact process ids, and look again:
    -> (number stopped, number still there)."""
    pids = browsers_on(marker, windows)
    if not pids:
        return 0, 0
    if windows:
        powershell('foreach ($p in %s) { Stop-Process -Id $p -Force -ErrorAction SilentlyContinue }' % ','.join(str(x) for x in pids))
    else:
        for q in pids:
            try:
                os.kill(q, 9)
            except OSError:
                pass
    for _ in range(10):
        left = browsers_on(marker, windows)
        if not left:
            break
        time.sleep(0.5)
    return len(pids), len(left)


def stop_leftover_browsers(profile):
    """(kept for scripts that call it) Stop the browsers on a profile folder. -> number stopped"""
    return stop_browsers(profile, '\\' in profile)[0]


def fetch(url, timeout=10):
    import urllib.request
    with urllib.request.urlopen(url, timeout=timeout) as r:
        return r.read()


def server_state(url):
    """-> None (no answer), False (a server, but not in test mode), True (ready for tests)."""
    try:
        info = json.loads(fetch(url.rstrip('/') + '/api/info'))
    except Exception:
        return None
    return bool(info.get('selftest'))


def start_server(cases):
    """A GUI server of our own in test mode on a free port. -> (process, url)"""
    import socket
    with socket.socket() as so:
        so.bind(('127.0.0.1', 0))
        port = so.getsockname()[1]
    repo = Path(__file__).resolve().parents[2]
    env = dict(os.environ, MESHER_SELFTEST_DIR=str(Path(__file__).resolve().parent / 'selftest'), MESHER_WORK_ROOT=str(cases))
    log = open(os.path.join(tempfile.gettempdir(), 'gui_selftest_server_%d.log' % port), 'w')
    p = subprocess.Popen([sys.executable, str(repo / 'gui' / 'server.py'), '--port', str(port)], env=env, stdout=log, stderr=subprocess.STDOUT, cwd=str(repo))
    url = 'http://localhost:%d/' % port
    for _ in range(60):
        if p.poll() is not None:
            sys.exit('the test server did not start (see %s)' % log.name)
        if server_state(url):
            return p, url
        time.sleep(0.5)
    p.kill()
    sys.exit('the test server did not answer within 30 s (see %s)' % log.name)


def find_browser():
    b = os.environ.get('GUI_TEST_BROWSER')
    if b:
        return b if Path(b).exists() else None
    for c in (WINDRIVE / 'Program Files (x86)' / 'Microsoft' / 'Edge' / 'Application' / 'msedge.exe',
              WINDRIVE / 'Program Files' / 'Microsoft' / 'Edge' / 'Application' / 'msedge.exe',
              WINDRIVE / 'Program Files' / 'Google' / 'Chrome' / 'Application' / 'chrome.exe',
              '/usr/bin/chromium', '/usr/bin/chromium-browser', '/usr/bin/google-chrome'):
        if Path(c).exists():
            return str(c)
    return None


def out_folders(browser):
    """Where profiles, pages and pictures go: (path for us, the same as the browser spells it, separator)."""
    if os.environ.get('GUI_TEST_OUT'):
        out = Path(os.environ['GUI_TEST_OUT'])
        win = os.environ.get('GUI_TEST_OUT_WIN')
        return out, win or str(out), '\\' if win else '/'
    if windows_browser(browser):
        # a Windows browser needs a folder Windows can write to: the user's temporary folder
        temp = powershell('$env:TEMP').strip()
        if temp:
            r = subprocess.run(['wslpath', temp], capture_output=True, text=True)
            if r.returncode == 0 and r.stdout.strip():
                return Path(r.stdout.strip()) / 'mesher-gui-test', temp + '\\mesher-gui-test', '\\'
    out = Path(tempfile.gettempdir()) / 'mesher-gui-test'
    return out, str(out), '/'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('names', nargs='*', default=NAMES)
    ap.add_argument('--url', default=None, help='the test server (default: http://localhost:8766/ if one answers there, else one is started on GUI_TEST_CASES)')
    ap.add_argument('--case', default=None, help='default: elbow_90degree (sliding: sliding_demo)')
    ap.add_argument('--limit', type=int, default=420, help='seconds one test may take')
    ap.add_argument('--stall', type=int, default=180, help='seconds one test may go without a new line of its report')
    ap.add_argument('--picture', action='store_true', help='also take a screenshot of each test\'s end state (a second, short browser run)')
    ap.add_argument('--hold-solver', action='store_true', help='pause running foamRun processes while the tests run (they fight the browser for the cores)')
    ap.add_argument('--in-place', action='store_true', help='run on the cases themselves, not on throw-away copies')
    ap.add_argument('--keep', action='store_true', help='keep the throw-away copies (to look at what a test left)')
    ap.add_argument('--budget', type=int, default=0, help='(no longer used: a test ends when its page says so)')
    args = ap.parse_args()
    browser = find_browser()
    if not browser:
        sys.exit('no browser: set GUI_TEST_BROWSER to a Chromium-family browser (chrome, chromium, msedge)')
    windows = windows_browser(browser)
    out, out_for_browser, sep = out_folders(browser)
    out.mkdir(parents=True, exist_ok=True)
    marker = out_for_browser + sep                       # every profile of this suite lies under it
    held_file = out / 'held_solver.pids'                 # solver processes this script has paused

    def resume(pids):
        for q in pids:
            try:
                with open('/proc/%d/comm' % q) as f:
                    if f.read().strip() != 'foamRun':
                        continue
                os.kill(q, 18)                           # SIGCONT
            except OSError:
                pass
    state = {'server': None, 'held': [], 'profile': None}

    def cleanup():
        n, left = stop_browsers(marker, windows)
        if state['profile'] is not None:
            import shutil
            shutil.rmtree(state['profile'], ignore_errors=True)
            state['profile'] = None
        if state['held']:
            resume(state['held'])
            state['held'] = []
            held_file.unlink(missing_ok=True)
        if state['server'] is not None:
            state['server'].terminate()
            state['server'] = None
        return n, left

    import atexit
    import signal
    atexit.register(cleanup)

    def on_stop(signum, frame):                      # stopped from outside: the browser, the server and the hold go with us
        cleanup()
        os._exit(128 + signum)
    signal.signal(signal.SIGTERM, on_stop)
    signal.signal(signal.SIGINT, on_stop)
    signal.signal(signal.SIGHUP, on_stop)

    # ---- before any test: what an earlier run left behind (it may have been killed, or the machine lost power)
    n, left = stop_browsers(marker, windows)
    if n:
        print('(stopped %d browser process(es) left by an earlier run%s)' % (n, '; %d would not stop' % left if left else ''))
    if held_file.exists():
        # an earlier run paused the solver and was killed before it could let it go on
        try:
            old = [int(x) for x in held_file.read_text().split()]
        except ValueError:
            old = []
        resume(old)
        held_file.unlink(missing_ok=True)
        if old:
            print('(let %d solver process(es) go on that an earlier, killed run had paused)' % len(old))
    import shutil
    if os.environ.get('GUI_TEST_CASES'):
        for d in Path(os.environ['GUI_TEST_CASES']).glob(SCRATCH + '*'):
            shutil.rmtree(d, ignore_errors=True)
    for d in out.glob('run-*'):
        shutil.rmtree(d, ignore_errors=True)
    for d in ('profile', 'profile_before_poweroff'):     # the shared profile of earlier versions of this runner
        shutil.rmtree(out / d, ignore_errors=True)
    if windows and POWERSHELL is None:
        sys.exit('a Windows browser is used from WSL, but PowerShell was not found under %s: browsers could not be stopped' % WIN)

    # ---- the server
    url = args.url or 'http://localhost:8766/'
    st = server_state(url)
    if st is None and not args.url and os.environ.get('GUI_TEST_CASES'):
        state['server'], url = start_server(os.environ['GUI_TEST_CASES'])
        print('(started a test server on %s for %s)' % (url, os.environ['GUI_TEST_CASES']))
    elif st is None:
        sys.exit('no server answers at %s. Start one in test mode (see the top of this file), or set GUI_TEST_CASES to a folder of cases and this script starts one.' % url)
    elif st is False:
        sys.exit('the server at %s is not in test mode (MESHER_SELFTEST_DIR is not set): it does not serve the tests' % url)

    # ---- a guardian of its own: if this script is killed outright (no clean-up runs), the solver it paused goes
    # on within seconds and the test server it started is stopped
    srv = str(state['server'].pid) if state['server'] is not None else ''
    subprocess.Popen(['sh', '-c', 'while kill -0 %d 2>/dev/null; do sleep 2; done; '
                      'if [ -f "%s" ]; then for p in $(cat "%s"); do [ "$(cat /proc/$p/comm 2>/dev/null)" = foamRun ] && kill -CONT $p; done; rm -f "%s"; fi; %s'
                      % (os.getpid(), held_file, held_file, held_file, ('kill %s 2>/dev/null' % srv) if srv else 'true')],
                     start_new_session=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, stdin=subprocess.DEVNULL)

    # ---- the browser: does it start at all, on a profile of its own?
    def launch(profile, extra, target):
        return subprocess.Popen([browser, '--headless=new', '--disable-gpu', '--no-first-run', '--no-default-browser-check', '--hide-scrollbars',
                                 '--disable-background-networking', '--disable-extensions', '--user-data-dir=' + profile, '--window-size=1600,1000'] + extra + [target],
                                stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, cwd=str(WINDRIVE) if windows else None)

    def profile_for(tag):
        name = 'run-%d-%d-%s' % (int(time.time()), os.getpid(), tag)
        state['profile'] = out / name
        return out_for_browser + sep + name

    # (a Windows browser reaches a server inside WSL through localhost, and that way opens a moment after the
    # server has started: the page is asked for up to five times before the browser is said not to work)
    t0 = time.time()
    dom, tries = '', 0
    while tries < 5 and 'workRoot' not in dom:
        tries += 1
        pf = profile_for('preflight%d' % tries)
        try:
            pr = launch(pf, ['--dump-dom'], url.rstrip('/') + '/api/info')
            dom = pr.communicate(timeout=90)[0].decode('utf-8', 'replace')
        except subprocess.TimeoutExpired:
            dom = ''
        stop_browsers(pf, windows)
        shutil.rmtree(state['profile'], ignore_errors=True)
        if 'workRoot' not in dom:
            time.sleep(4)
    if 'workRoot' not in dom:
        cleanup()
        sys.exit('the browser did not show the test server\'s page in %d tries over %.0f s (%d bytes the last time): %s at %s' % (tries, time.time() - t0, len(dom), browser, url))
    print('(browser and server answer: %.1f s%s)' % (time.time() - t0, '' if tries == 1 else ', at try %d' % tries))

    if args.hold_solver:
        r = subprocess.run(['pgrep', '-x', 'foamRun'], capture_output=True, text=True)
        state['held'] = [int(x) for x in r.stdout.split()]
        if state['held']:
            held_file.write_text(' '.join(str(x) for x in state['held']))
        for q in state['held']:
            try:
                os.kill(q, 19)                           # SIGSTOP
            except OSError:
                pass
        if state['held']:
            print('(holding %d solver processes while the tests run)' % len(state['held']))

    failed = 0
    for name in args.names:
        if name in MADE and os.environ.get('GUI_TEST_CASES'):
            made = Path(os.environ['GUI_TEST_CASES']) / MADE[name]
            if (made / 'system' / 'meshDict').exists() and 'assembledFrom' in (made / 'system' / 'meshDict').read_text(errors='replace'):
                import shutil
                shutil.rmtree(made)
        if name == 'prep_domain' and os.environ.get('GUI_TEST_CASES'):
            # the case this test exports
            import shutil
            shutil.rmtree(Path(os.environ['GUI_TEST_CASES']) / 'prep_all_case', ignore_errors=True)
            shutil.rmtree(Path(os.environ['GUI_TEST_CASES']) / 'prep_all_case_previous', ignore_errors=True)
            # a project folder of the test's own, which the test makes its case in
            shutil.rmtree(Path(os.environ['GUI_TEST_CASES']) / (SCRATCH + 'project'), ignore_errors=True)
            (Path(os.environ['GUI_TEST_CASES']) / (SCRATCH + 'project')).mkdir()
        if name == 'remesh' and os.environ.get('GUI_TEST_CASES') and not args.case:
            # the flap of tests/solver/remesh/run.py with the second of its two meshes removed
            import shutil
            root = Path(os.environ['GUI_TEST_CASES'])
            src = next((q for q in (root / 'remesh_flap_of14', root / 'remesh_flap_of13') if (q / 'constant' / 'meshes' / '0.2').exists()), None)
            if src is None:
                print('== remesh  skipped: its case is made by tests/solver/remesh/run.py')
                continue
            shutil.rmtree(root / 'remesh_gui', ignore_errors=True)
            shutil.copytree(src, root / 'remesh_gui', ignore=shutil.ignore_patterns('processor*', 'remeshing'))
            shutil.rmtree(root / 'remesh_gui' / 'constant' / 'meshes' / '0.2')
        if name == 'results_scene' and os.environ.get('GUI_TEST_CASES') and not args.case:
            # the dam break with a view recorded during the run (tests/solver/movies/run.py), as a case of its own
            import shutil
            root = Path(os.environ['GUI_TEST_CASES'])
            repo = Path(__file__).resolve().parents[2]
            src = next((q for q in (root / 'movies_dambreak_of14', root / 'movies_dambreak_of13', repo / 'work' / 'solver_tests' / 'movies' / 'of14' / 'dambreak')
                        if (q / 'postProcessing' / 'scene_dam_1').is_dir()), None)
            if src is None:
                print('== results_scene  skipped: its case is made by tests/solver/movies/run.py')
                continue
            shutil.rmtree(root / 'scene_gui', ignore_errors=True)
            shutil.copytree(src, root / 'scene_gui', ignore=shutil.ignore_patterns('processor*', 'images', '.solver'))
            md = root / 'scene_gui' / 'system' / 'meshDict'
            if not md.exists():
                # (the GUI lists a folder as a case by its meshDict; this mesh was made by blockMesh)
                md.write_text('FoamFile { format ascii; class dictionary; object meshDict; }\nmaxCellSize 0.005;\nsurfaceFile "none.stl";\n')
        run = 'r%d_%d_%s' % (int(time.time()), os.getpid(), name)
        case = args.case or CASE_OF.get(name, 'elbow_90degree')
        # A test changes the case it works on (settings, solver set-up, a run). It gets a copy of its own, thrown
        # away afterwards: a test that is stopped half way then leaves nothing behind for the next run to trip
        # over. (Not for the tests that work on a group of cases by name, nor for very large cases.)
        scratch = None
        root = Path(os.environ['GUI_TEST_CASES']) if os.environ.get('GUI_TEST_CASES') else None
        if root is not None and not args.in_place and name not in IN_PLACE and (root / case / 'system').is_dir():
            size = sum(f.stat().st_size for f in (root / case).rglob('*') if f.is_file() and 'processor' not in f.parts[len(root.parts) + 1:][0:1])
            if size < 600e6:
                scratch = root / (SCRATCH + name)
                shutil.rmtree(scratch, ignore_errors=True)
                shutil.copytree(root / case, scratch, ignore=shutil.ignore_patterns('processor*'), symlinks=True)
                case = scratch.name
        target = '%s?case=%s&selftest=%s&selftestRun=%s' % (url, case, name, run)
        pf = profile_for(name)
        t0 = time.time()
        proc = launch(pf, [], target)
        rep, lines, last_change, why = {}, 0, time.time(), None
        while True:
            time.sleep(1.0)
            try:
                rep = json.loads(fetch(url.rstrip('/') + '/api/selftest/report?run=' + run, 20)) or rep
            except Exception:
                pass                                     # a busy server: asked again in a second
            n_now = len(rep.get('log') or []) + len(rep.get('errors') or [])
            if n_now != lines:
                lines, last_change = n_now, time.time()
            if rep.get('done'):
                break
            if time.time() - t0 > args.limit:
                why = 'stopped at its time limit of %d s' % args.limit
                break
            if time.time() - last_change > args.stall and time.time() - t0 > args.stall:
                why = 'stopped: no new line of its report for %d s' % args.stall
                break
            if proc.poll() is not None and not windows:
                why = 'the browser ended by itself (exit %s)' % proc.returncode
                break
        took = time.time() - t0
        stopped, left = stop_browsers(pf, windows)
        try:
            proc.kill()
        except OSError:
            pass
        shutil.rmtree(state['profile'], ignore_errors=True)
        state['profile'] = None
        if scratch is not None and not args.keep:
            shutil.rmtree(scratch, ignore_errors=True)
        (out / (name + '.json')).write_text(json.dumps(rep, indent=1))
        print('== %s  (%.0f s%s)' % (name, took, '' if why is None else '; ' + why))
        for line in rep.get('log') or []:
            print('   ' + line)
        for e in rep.get('errors') or []:
            print('   SCRIPT ERROR ' + e)
        if left:
            print('   WARNING: %d browser process(es) of this test would not stop' % left)
        if why is not None:
            print('   NOT FINISHED: %s%s' % (why, '; it had got as far as the lines above' if lines else '; the page sent no report at all (it did not load the test, or the test server is not this version)'))
            failed += 1
            continue
        nfail = sum(1 for l in rep['log'] if l.startswith('FAIL'))
        shot = ''
        if args.picture:
            # the end state cannot be photographed in the run itself (no debugging port is opened): the page is
            # loaded once more for a few seconds of its own time, without the test
            pf = profile_for(name + '-picture')
            pic = out_for_browser + sep + name + '.png'
            try:
                launch(pf, ['--virtual-time-budget=15000', '--screenshot=' + pic], '%s?case=%s' % (url, args.case or CASE_OF.get(name, 'elbow_90degree'))).communicate(timeout=120)
                shot = '; picture of the case as it opens: %s' % (out / (name + '.png'))
            except subprocess.TimeoutExpired:
                shot = '; no picture (the browser did not finish it)'
            stop_browsers(pf, windows)
            shutil.rmtree(state['profile'], ignore_errors=True)
            state['profile'] = None
        print('   -> %d checks, %d failed, %d script errors%s' % (
            sum(1 for l in rep['log'] if l[:4] in ('ok  ', 'FAIL')), nfail, len(rep['errors']), shot))
        failed += 1 if (nfail or rep['errors']) else 0
    cleanup()
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
