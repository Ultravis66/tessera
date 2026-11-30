#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Drills for the browser self-test runner (run_selftest.py): that it comes through what has broken it before.

    GUI_TEST_CASES=<folder with elbow_90degree> tests/gui/check_runner.py

1. a normal test passes, quickly, and leaves no browser, no profile folder and no copy of a case behind;
2. the browser's own dialogs (confirm, alert, prompt) do not stop a test;
3. a test that never ends is stopped, said to be unfinished with the lines it had reported, and cleaned up after;
4. the runner is killed outright in the middle of a test, with the solver paused: its guardian lets the solver go
   on within seconds; the next run stops the browsers left over and passes (as after a power loss, too);
5. a server that is not in test mode, and no server at all, are said plainly.

Exit 1 on a failure. It pauses running foamRun processes for some seconds in drill 4 (and lets them go on)."""
import os
import re
import signal
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import run_selftest as R  # noqa: E402

FAILED = []


def check(ok, what):
    print(('  ok    ' if ok else '  FAIL  ') + what, flush=True)
    if not ok:
        FAILED.append(what)
    return ok


def runner(*args, timeout=400):
    r = subprocess.run([sys.executable, str(HERE / 'run_selftest.py')] + list(args), capture_output=True, text=True, timeout=timeout)
    return r.returncode, r.stdout + r.stderr


def leftovers():
    browser = R.find_browser()
    out, out_b, sep = R.out_folders(browser)
    cases = Path(os.environ['GUI_TEST_CASES'])
    return (len(R.browsers_on(out_b + sep, R.windows_browser(browser))), len(list(out.glob('run-*'))), len(list(cases.glob(R.SCRATCH + '*'))))


def servers():
    """GUI servers running (their process ids)."""
    out = []
    for d in os.listdir('/proc'):
        if d.isdigit():
            try:
                with open('/proc/%s/cmdline' % d, 'rb') as f:
                    if b'gui/server.py' in f.read():
                        out.append(int(d))
            except OSError:
                pass
    return sorted(out)


def solver_states():
    r = subprocess.run(['pgrep', '-x', 'foamRun'], capture_output=True, text=True)
    out = []
    for q in r.stdout.split():
        try:
            out.append(open('/proc/%s/stat' % q).read().rsplit(')', 1)[1].split()[0])
        except OSError:
            pass
    return out


def main():
    if not os.environ.get('GUI_TEST_CASES'):
        sys.exit('set GUI_TEST_CASES to a folder that holds the case elbow_90degree')
    print('1. a normal test')
    t0 = time.time()
    code, text = runner('mesher')
    took = time.time() - t0
    check(code == 0 and re.search(r'-> \d+ checks, 0 failed, 0 script errors', text) is not None, 'mesher passes (exit %d)' % code)
    check(took < 120, 'in %.0f s (preflight, server start and test)' % took)
    check(leftovers() == (0, 0, 0), 'no browser, profile folder or case copy left: %s' % (leftovers(),))

    print('2. dialogs of the browser')
    code, text = runner('drill_dialog')
    check(code == 0 and 'the page asked: Drill: go on?' in text and 'the dialogs were answered' in text, 'confirm, alert and prompt are answered and the test ends (exit %d)' % code)

    code, text = runner('drill_broken')
    check(code == 1 and 'did not load' in text and 'NOT FINISHED' not in text, 'a test script with a mistake in it is reported at once, not waited for (exit %d)' % code)

    print('3. a test that never ends')
    t0 = time.time()
    code, text = runner('--stall', '15', '--limit', '60', 'drill_hang')
    took = time.time() - t0
    check(code == 1 and 'NOT FINISHED' in text and 'reached the point where it hangs' in text, 'it is stopped and reported as not finished, with the line it had sent (exit %d)' % code)
    check(took < 90, 'after %.0f s (stall limit 15 s)' % took)
    check(leftovers() == (0, 0, 0), 'nothing left behind: %s' % (leftovers(),))

    print('4. the runner killed in the middle of a test, the solver paused')
    before = solver_states()
    servers0 = servers()
    p = subprocess.Popen([sys.executable, str(HERE / 'run_selftest.py'), '--hold-solver', '--stall', '300', 'drill_hang'], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    # until the test itself is under way: its browser runs and its case copy is there (before that the runner
    # tries the browser against the new server, which can take half a minute)
    for _ in range(180):
        time.sleep(1)
        lo = leftovers()
        if lo[0] > 0 and lo[2] > 0 and (not before or all(s == 'T' for s in solver_states())):
            break
    time.sleep(3)
    left = leftovers()
    held = solver_states()
    os.kill(p.pid, signal.SIGKILL)
    p.wait()
    time.sleep(1)
    check(left[0] > 0, 'while it ran: %d browser process(es), %d profile folder(s), %d case copy' % left)
    if before:
        check(all(s == 'T' for s in held), 'the %d solver processes were paused' % len(before))
        time.sleep(6)
        check(all(s != 'T' for s in solver_states()), 'within seconds of the kill the runner\'s guardian has let them go on: %s' % ''.join(sorted(set(solver_states()))))
    else:
        print('        (no solver is running: the pause is not exercised)')
    check(leftovers()[0] > 0, 'after the kill the browser is still there: %d process(es)' % leftovers()[0])
    check(servers() == servers0, 'the test server the killed run had started is gone (its guardian stopped it)')
    code, text = runner('mesher')
    check(code == 0 and 'left by an earlier run' in text, 'the next run stops what was left and passes (exit %d)' % code)
    if before:
        check(all(s != 'T' for s in solver_states()), 'the solver runs: %s' % ''.join(sorted(set(solver_states()))))
    check(leftovers() == (0, 0, 0), 'nothing left behind: %s' % (leftovers(),))

    print('5. the server')
    code, text = runner('--url', 'http://localhost:1/', 'mesher', timeout=120)
    check(code != 0 and 'no server answers' in text, 'no server at the address given: said so (%s)' % text.strip().splitlines()[-1][:90])
    import socket
    with socket.socket() as so:
        so.bind(('127.0.0.1', 0))
        port = so.getsockname()[1]
    env = {k: v for k, v in os.environ.items() if k != 'MESHER_SELFTEST_DIR'}
    env['MESHER_WORK_ROOT'] = os.environ['GUI_TEST_CASES']
    srv = subprocess.Popen([sys.executable, str(HERE.parents[1] / 'gui' / 'server.py'), '--port', str(port)], env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        for _ in range(40):
            if R.server_state('http://localhost:%d/' % port) is not None:
                break
            time.sleep(0.5)
        code, text = runner('--url', 'http://localhost:%d/' % port, 'mesher', timeout=120)
        check(code != 0 and 'not in test mode' in text, 'a server that is not in test mode: said so')
    finally:
        srv.terminate()

    print('%d checks failed' % len(FAILED) if FAILED else 'all checks passed')
    sys.exit(1 if FAILED else 0)


if __name__ == '__main__':
    main()
