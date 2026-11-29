#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Browser self-tests of the GUI: a headless Chromium-family browser loads the page with
?selftest=<name>, the page runs tests/gui/selftest/<name>.js and writes a report into the
DOM; this script prints it and saves a screenshot.

    GUI_TEST_BROWSER=/path/to/browser tests/gui/run_selftest.py [--url URL] [--case CASE] [name ...]

The server must have been started in test mode, on a folder with meshed and solved cases:

    MESHER_SELFTEST_DIR=tests/gui/selftest MESHER_WORK_ROOT=<cases> python3 gui/server.py --port 8766

Names: mesher, browse, guide, notes, settings, layers, solver, solver_monitor, results, results_vortices, results_movie, results_scene, results_line, handover, prep_bodies, sliding, sliding_join, cht, cht_results (default: all).
results_scene opens a copy (scene_gui) of the dam break that tests/solver/movies/run.py records (movies_dambreak_of14 or
_of13 in GUI_TEST_CASES, else work/solver_tests/movies/of14/dambreak); it is skipped when there is none.
GUI_TEST_CASES, when set to the server's case folder, lets the runner remove the cases that sliding_join and cht
make (sliding_joined_selftest, cht_joined_selftest) before those tests.
GUI_TEST_OUT is where the browser profile, the dumped pages and the screenshots go; when the
browser is a Windows program started from WSL it must be a folder Windows can write to, and
GUI_TEST_OUT_WIN its Windows spelling.
"""
import argparse
import html
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

NAMES = ['mesher', 'browse', 'guide', 'notes', 'export', 'settings', 'layers', 'solver', 'solver_monitor', 'results', 'results_vortices', 'results_movie', 'results_scene', 'results_line', 'handover', 'prep_bodies', 'prep_open', 'prep_all', 'prep_domain', 'setup', 'sliding', 'sliding_join', 'cht', 'cht_results', 'warnings', 'parts', 'remesh']
# tests that open a case of their own (unless --case is given)
CASE_OF = {'setup': 'wing_disk', 'results_scene': 'scene_gui', 'remesh': 'remesh_gui', 'parts': 'parts_project', 'warnings': 'warn_layers', 'sliding': 'sliding_demo', 'sliding_join': 'sliding_stator', 'cht': 'cht_fluid', 'cht_results': 'cht_result'}
# cases the tests make: removed before the test when GUI_TEST_CASES names the server's case folder
MADE = {'sliding_join': 'sliding_joined_selftest', 'cht': 'cht_joined_selftest'}


def stop_leftover_browsers(profile):
    """Stop browsers still running on this suite's profile folder (a run killed from outside leaves the headless
    browser alive, and while it holds the profile every later run's browser fails at once: "no report" for every
    test). A Windows browser run from WSL is found with PowerShell by its command line and stopped by its exact
    process id; a Linux one through /proc. -> number stopped"""
    stopped = 0
    if os.path.exists('/proc'):
        for d in os.listdir('/proc'):
            if not d.isdigit() or int(d) == os.getpid():
                continue
            try:
                with open('/proc/%s/cmdline' % d, 'rb') as f:
                    cmd = f.read().replace(b'\0', b' ').decode('utf-8', 'replace')
            except OSError:
                continue
            if '--user-data-dir=' + profile in cmd and '--headless' in cmd:
                try:
                    os.kill(int(d), 9)
                    stopped += 1
                except OSError:
                    pass
    if '\\' in profile:
        ps = ('Get-CimInstance Win32_Process -Filter "Name=\'msedge.exe\'" | Where-Object { $_.CommandLine -like \'*%s*\' } '
              '| Where-Object { $_.CommandLine -notlike \'*--type=*\' } | ForEach-Object { $_.ProcessId }' % profile.replace("'", "''"))
        try:
            r = subprocess.run(['powershell.exe', '-NoProfile', '-Command', ps], capture_output=True, text=True, timeout=60)
            for pid in re.findall(r'^\s*(\d+)\s*$', r.stdout, re.M):
                subprocess.run(['taskkill.exe', '/PID', pid, '/T', '/F'], capture_output=True, timeout=60)
                stopped += 1
        except (OSError, subprocess.TimeoutExpired):
            pass
    return stopped


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('names', nargs='*', default=NAMES)
    ap.add_argument('--url', default='http://localhost:8766/')
    ap.add_argument('--case', default=None, help='default: elbow_90degree (sliding: sliding_demo)')
    ap.add_argument('--budget', type=int, default=240000, help='virtual milliseconds the page may use')
    args = ap.parse_args()
    browser = os.environ.get('GUI_TEST_BROWSER')
    if not browser or not Path(browser).exists():
        sys.exit('set GUI_TEST_BROWSER to a Chromium-family browser (chrome, chromium, msedge)')
    out = Path(os.environ.get('GUI_TEST_OUT') or tempfile.mkdtemp(prefix='gui-selftest-'))
    out.mkdir(parents=True, exist_ok=True)
    out_for_browser = os.environ.get('GUI_TEST_OUT_WIN') or str(out)
    sep = '\\' if os.environ.get('GUI_TEST_OUT_WIN') else '/'
    profile = out_for_browser + sep + 'profile'
    n = stop_leftover_browsers(profile)
    if n:
        print('(stopped %d browser(s) left running on the test profile by an earlier run)' % n)
    import signal

    def on_stop(signum, frame):                      # killed from outside (a timeout): take the browser with us
        stop_leftover_browsers(profile)
        sys.exit(128 + signum)
    signal.signal(signal.SIGTERM, on_stop)
    signal.signal(signal.SIGINT, on_stop)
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
        url = '%s?case=%s&selftest=%s' % (args.url, args.case or CASE_OF.get(name, 'elbow_90degree'), name)
        shot = out_for_browser + sep + name + '.png'
        cmd = [browser, '--headless=new', '--disable-gpu', '--no-first-run', '--hide-scrollbars',
               '--user-data-dir=' + out_for_browser + sep + 'profile', '--window-size=1600,1000',
               '--virtual-time-budget=%d' % args.budget, '--screenshot=' + shot, '--dump-dom', url]
        try:
            r = subprocess.run(cmd, capture_output=True, timeout=600)
        except subprocess.TimeoutExpired:
            print('%s: the browser did not finish' % name)
            stop_leftover_browsers(profile)
            failed += 1
            continue
        dom = r.stdout.decode('utf-8', 'replace')
        (out / (name + '.html')).write_text(dom)
        title = re.search(r'<title>(.*?)</title>', dom, re.S)
        m = re.search(r'<pre id="selftestReport"[^>]*>(.*?)</pre>', dom, re.S)
        print('== %s  (page title: %s)' % (name, html.unescape(title.group(1)) if title else '?'))
        if not m:
            print('   no report: the test did not finish (or did not load)')
            failed += 1
            continue
        rep = json.loads(html.unescape(m.group(1)))
        for line in rep['log']:
            print('   ' + line)
        for e in rep['errors']:
            print('   SCRIPT ERROR ' + e)
        bad = sum(1 for l in rep['log'] if l.startswith('FAIL')) + len(rep['errors'])
        print('   -> %d checks, %d failed, %d script errors; screenshot %s' % (
            sum(1 for l in rep['log'] if l[:4] in ('ok  ', 'FAIL')), sum(1 for l in rep['log'] if l.startswith('FAIL')),
            len(rep['errors']), out / (name + '.png')))
        failed += 1 if bad else 0
    sys.exit(1 if failed else 0)


if __name__ == '__main__':
    main()
