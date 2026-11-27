#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""File-level check of tools/release/export.py: the export of this checkout into a temporary folder.

    tests/release/export_check.py [--keep]

Checks: the export succeeds; no excluded path is in the tree and every other tracked file is; {{NAME}} is filled
in; the tree is a git repository with exactly one commit whose author and committer are the export's identity, with
no remote; the privacy scan passed (MANIFEST); a second run replaces its own folder and a foreign folder is refused;
a planted local path, e-mail address and session link (in a copy of this checkout's tracked files) make the export
fail with nothing committed; the metadata scan finds a machine account and a session link in a commit. No network.
Exits 1 on a failure.
"""
import argparse
import importlib.util
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
TOOL = REPO / 'tools' / 'release' / 'export.py'
spec = importlib.util.spec_from_file_location('export', TOOL)
E = importlib.util.module_from_spec(spec)
spec.loader.exec_module(E)

FAIL = []


def check(cond, what):
    print('  %-4s %s' % ('ok' if cond else 'FAIL', what))
    if not cond:
        FAIL.append(what)


def export(*args):
    return subprocess.run([sys.executable, str(TOOL)] + [str(a) for a in args], capture_output=True, text=True)


def git(cwd, *args):
    return subprocess.run(['git'] + list(args), cwd=cwd, capture_output=True, text=True,
                          env=E.git_env()).stdout.strip()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--keep', action='store_true', help='keep the temporary folder')
    a = ap.parse_args()
    tmp = Path(tempfile.mkdtemp(prefix='export-check-'))
    try:
        out = tmp / 'pub' / 'tree'
        print('export of this checkout')
        r = export('--out', out, '--name', 'ExportCheckName', '--validation-url', 'https://example.org/validation')
        check(r.returncode == 0, 'the export succeeds (exit %d)%s' % (r.returncode, '' if r.returncode == 0 else
                                                                     ': ' + (r.stdout + r.stderr)[-800:]))
        if r.returncode != 0:
            raise SystemExit
        tracked = E.tracked_files(REPO)
        excluded = [f for f in tracked if E.excluded_by(f)]
        kept = [f for f in tracked if not E.excluded_by(f) and ((REPO / f).is_file() or (REPO / f).is_symlink())]
        check(len(excluded) >= 4, 'the exclude list matches files (%d)' % len(excluded))
        check(not any((out / f).exists() for f in excluded), 'no excluded file is in the tree')
        for must in ('CLAUDE.md', 'AGENTS.md', 'docs/reports'):
            check(not (out / must).exists(), '%s is not in the tree' % must)
        check(all((out / f).exists() or (out / f).is_symlink() for f in kept), 'every other tracked file is in the tree')
        listed = [p for p in out.rglob('*') if p.is_file() and '.git' not in p.relative_to(out).parts]
        check(len(listed) == len(kept), 'nothing else is in the tree (%d files, %d expected)' % (len(listed), len(kept)))
        readme = (out / 'README.md').read_text()
        check('ExportCheckName' in readme and '{{NAME}}' not in readme, 'the name is filled in in README.md')
        check('{{VALIDATION_URL}}' not in readme, 'the validation link is filled in')
        check(git(out, 'rev-list', '--count', 'HEAD') == '1', 'exactly one commit')
        who = git(out, 'log', '-1', '--format=%an|%ae|%cn|%ce')
        check(who == '%s|%s|%s|%s' % (E.AUTHOR + E.AUTHOR), 'author and committer are the export identity (%s)' % who)
        check(git(out, 'remote') == '', 'no remote')
        check('[remote' not in (out / '.git' / 'config').read_text(), 'no remote in .git/config')
        check(git(out, 'status', '--porcelain') == '', 'the commit holds the whole tree')
        man = (out.parent / 'MANIFEST.md').read_text()
        check('privacy scan: passed' in man, 'the MANIFEST says the privacy scan passed')
        check(all(p in man for p, _ in E.EXCLUDE), 'the MANIFEST lists the exclude list')

        print('run again')
        r = export('--out', out)
        check(r.returncode == 0 and git(out, 'rev-list', '--count', 'HEAD') == '1',
              'a second run replaces its own folder (one commit)')
        foreign = tmp / 'foreign'
        foreign.mkdir()
        (foreign / 'keep.txt').write_text('not an export\n')
        r = export('--out', foreign)
        check(r.returncode != 0 and (foreign / 'keep.txt').exists(), 'a folder it did not write is refused and kept')

        print('planted private content')
        src = tmp / 'src'
        for f in tracked:
            if (REPO / f).is_file():
                (src / f).parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(REPO / f, src / f)
        subprocess.run(['git', 'init', '-q', str(src)], check=True, env=E.git_env())
        (src / 'tools' / 'planted_note.txt').write_text(
            'results in ' + '/ro' + 'ot/somewhere/case\n'
            + 'write to someone' + '@' + 'example.net\n'
            + 'see https://claude.ai' + '/code/session_0123\n')
        subprocess.run(['git', 'add', '-A'], cwd=src, check=True, env=E.git_env())
        bad = tmp / 'pub_bad' / 'tree'
        r = export('--source', src, '--out', bad)
        text = r.stdout + r.stderr
        check(r.returncode == 3, 'the export fails with exit status 3 (%d)' % r.returncode)
        check('planted_note.txt: local path' in text, 'the local path is reported')
        check('planted_note.txt: e-mail address' in text, 'the e-mail address is reported')
        check('planted_note.txt: session link' in text, 'the session link is reported')
        check(git(bad, 'rev-parse', '--verify', '-q', 'HEAD') == '', 'nothing is committed')
        check('FAILED' in (bad.parent / 'MANIFEST.md').read_text(), 'the MANIFEST says the scan failed')

        print('commit metadata')
        meta = tmp / 'meta'
        subprocess.run(['git', 'init', '-q', str(meta)], check=True, env=E.git_env())
        (meta / 'a.txt').write_text('a\n')
        env = dict(E.git_env(), GIT_AUTHOR_NAME='root', GIT_AUTHOR_EMAIL='root' + '@' + 'MYPC-1234.localdomain')
        subprocess.run(['git', 'add', 'a.txt'], cwd=meta, check=True, env=env)
        subprocess.run(['git', 'commit', '-q', '-m', 'x\n\nClaude-' + 'Session: https://claude.ai' + '/code/session_1'],
                       cwd=meta, check=True, env=env)
        hits = E.scan_meta(meta)
        check(any('e-mail' in h for h in hits), 'a machine e-mail address in the author is found')
        check(any('session link' in h for h in hits), 'a session link in the message is found')
    except SystemExit:
        pass
    finally:
        if a.keep:
            print('kept: %s' % tmp)
        else:
            shutil.rmtree(tmp, ignore_errors=True)
    print('export check: %s' % ('FAILED: ' + '; '.join(FAIL) if FAIL else 'all passed'))
    return 1 if FAIL else 0


if __name__ == '__main__':
    sys.exit(main())
