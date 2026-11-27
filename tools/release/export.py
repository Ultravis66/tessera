#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Export the public tree: the files of this checkout that are meant to be public, as a new git repository with
one commit and no remote.

    tools/release/export.py [--out DIR] [--name NAME] [--validation-url URL] [--source DIR] [--manifest FILE]

From the source checkout (default: the one this file is in) it takes the files `git ls-files` lists, as they are
in the working tree, leaves out the paths in EXCLUDE below, copies the rest to --out, fills in the placeholders
({{NAME}}, {{VALIDATION_URL}}) in the files of FILL, and then

  1. scans the tree for private content: local absolute paths, host names, e-mail addresses (other than
     ALLOWED_EMAILS), session links, the source checkout's own folder (the scanner of tools/validation/package.py,
     plus the patterns of EXTRA_PATTERNS); a finding stops the export before anything is committed;
  2. makes --out a git repository (`git init`, no remote) with ONE commit, authored and committed as AUTHOR,
     with a plain message; hooks, signing and the user's git configuration are not used;
  3. scans that commit's metadata (author, committer, message) the same way;
  4. writes the MANIFEST (default <out>/../MANIFEST.md, outside the tree): file count, total size, largest
     files, the exclude list as applied, the lines the scan was told to skip, the placeholders left.

Nothing is pushed and no network service is used. The tool can be run again: it replaces --out when that folder is
a previous export (or empty), and refuses any other folder. Exit status 0 when exported, 3 when the privacy scan
found something (the tree is left for inspection, without a commit), 2 on other errors.
"""
import argparse
import datetime
import fnmatch
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve()
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / 'tools' / 'validation'))
import package  # noqa: E402  (the privacy scanner of the validation packages)

DEFAULT_OUT = REPO / 'work' / 'publish' / 'mesher' / 'tree'

# The identity of the public repository's one commit (author and committer).
AUTHOR = ('Mitchell Stolk', '222859464+Ultravis66@users.noreply.github.com')
MESSAGE = 'First public release, version 2.0.0\n'

# Placeholders filled in from the command line; left as they are when not given (the MANIFEST lists them).
PLACEHOLDERS = {'NAME': '{{NAME}}', 'VALIDATION_URL': '{{VALIDATION_URL}}'}
FILL = ('README.md', 'NOTICE', 'CHANGELOG.md')

# What is NOT published, with the reason. Shell patterns against the path relative to the checkout; a pattern
# that ends in '/' takes the whole folder.
EXCLUDE = [
    ('CLAUDE.md', 'instructions for the AI coding agents of the private repository (one line pointing to AGENTS.md)'),
    ('AGENTS.md', 'instructions for the AI coding agents of the private repository (commit and push rules for the '
                  'private backup remote); the contributor rules in it are in docs/DEVELOPMENT.md'),
    ('docs/reports/', 'dated internal reports (code review, settings checks, performance, overnight runs, plans): '
                      'working notes with local paths and session details, not written for users; their findings '
                      'are in docs/GUIDE.md, docs/MESHDICT.md and the schema help'),
    ('docs/design/knife_edge_layers.md', 'working note of a development branch; its method depends on scratch '
                                         'scripts in the private work folder that are not in the repository'),
]

# Addresses that may appear in the tree: the original cfMesh author's address in the copyright header of every
# cfMesh file (the header must stay as it is), and the public no-reply identity above.
# (the two nasa.gov addresses: the page curators' public contact lines in the saved copies of NASA's Turbulence
# Modeling Resource pages under tests/validation/data/tmr_*; the pages are kept unchanged as the record of the source)
ALLOWED_EMAILS = ('franjo.juretic@c-fields.com', AUTHOR[1], 'clark.c.pederson@nasa.gov', 'ethan.a.vogel@nasa.gov')
# Addresses that may appear in the commit's metadata.
ALLOWED_META_EMAILS = (AUTHOR[1],)

# Patterns looked for besides the scanner's own (local paths, Windows and WSL paths, host names, e-mail addresses).
EXTRA_PATTERNS = [
    ('session link', re.compile(rb'claude\.ai/code|Claude-Session', re.I)),  # privacy-scan: allow
    ('machine account', re.compile(rb'\broot@[A-Za-z0-9-]+')),
]


def run(cmd, cwd=None, check=True, env=None):
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, env=env)
    if check and r.returncode != 0:
        sys.exit('failed: %s\n%s' % (' '.join(map(str, cmd)), r.stderr.decode(errors='replace')))
    return r.stdout


def tracked_files(source):
    out = run(['git', 'ls-files', '-z'], cwd=source)
    return [p for p in out.decode().split('\0') if p]


def excluded_by(path):
    for pat, _ in EXCLUDE:
        if pat.endswith('/') and path.startswith(pat):
            return pat
        if fnmatch.fnmatchcase(path, pat):
            return pat
    return None


def prepare_out(out):
    """Empty --out when it is a previous export or empty; refuse anything else."""
    if out.exists():
        if not out.is_dir():
            sys.exit('%s exists and is not a folder' % out)
        if any(out.iterdir()) and not (out / '.git' / 'release-export').exists():
            sys.exit('%s is not empty and not an earlier export: choose another --out' % out)
        shutil.rmtree(out)
    out.mkdir(parents=True)


def git_env():
    """Git without the user's configuration, hooks or signing; author and committer AUTHOR."""
    env = {k: v for k, v in os.environ.items() if not k.startswith('GIT_')}
    env.update(GIT_CONFIG_NOSYSTEM='1', GIT_CONFIG_GLOBAL=os.devnull, HOME=os.devnull,
               GIT_AUTHOR_NAME=AUTHOR[0], GIT_AUTHOR_EMAIL=AUTHOR[1],
               GIT_COMMITTER_NAME=AUTHOR[0], GIT_COMMITTER_EMAIL=AUTHOR[1])
    return env


def scan_meta(out):
    """The commit's metadata: author, committer, message, and the repository's config (no remote)."""
    env = git_env()
    raw = run(['git', 'cat-file', '-p', 'HEAD'], cwd=out, env=env)
    pats, email = package.scan_patterns()
    pats = pats + EXTRA_PATTERNS
    hits = []
    package.scan_bytes('commit HEAD', raw, pats, email, hits, (), ALLOWED_META_EMAILS)
    config = (out / '.git' / 'config').read_bytes()
    if b'[remote' in config:
        hits.append('.git/config: a remote is set')
    package.scan_bytes('.git/config', config, pats, email, hits, (), ())
    return hits


def allowed_lines(out):
    """The lines the scanner skips (marked with package.ALLOW_MARK), for the MANIFEST."""
    found = []
    for p in sorted(out.rglob('*')):
        if '.git' in p.relative_to(out).parts or not p.is_file():
            continue
        data = p.read_bytes()
        if package.ALLOW_MARK in data:
            for n, line in enumerate(data.split(b'\n'), 1):
                if package.ALLOW_MARK in line:
                    found.append('%s:%d' % (p.relative_to(out), n))
    return found


def human(n):
    for unit in ('B', 'kB', 'MB', 'GB'):
        if n < 1024 or unit == 'GB':
            return ('%d %s' % (n, unit)) if unit == 'B' else ('%.1f %s' % (n, unit))
        n /= 1024.0


def write_manifest(path, out, files, excluded, fills, left, allowed, commit, source_state, hits):
    sizes = sorted(((out / f).stat().st_size, f) for f in files)
    total = sum(s for s, _ in sizes)
    top = {}
    for s, f in sizes:
        k = f.split('/')[0] if '/' in f else '(top level)'
        top.setdefault(k, [0, 0])
        top[k][0] += 1
        top[k][1] += s
    L = ['# Release export manifest', '',
         'Written %s by tools/release/export.py. This file is for review; it is not part of the tree.' %
         datetime.datetime.now().strftime('%Y-%m-%d %H:%M'), '',
         '* tree: `%s`' % out.name,
         '* files: %d, total %s (%d bytes)' % (len(files), human(total), total),
         '* commit: %s' % (commit or 'none (the privacy scan failed)'),
         '* author and committer: %s <%s>' % AUTHOR,
         '* source: %s' % source_state,
         '* placeholders filled: %s' % (', '.join('%s = %s' % kv for kv in fills.items()) or 'none'),
         '* placeholders left: %s' % (', '.join(left) or 'none'),
         '* privacy scan: %s' % ('passed' if not hits else 'FAILED, %d finding(s)' % len(hits)), '']
    if hits:
        L += ['## Privacy findings', ''] + ['* %s' % h for h in hits] + ['']
    L += ['## Folders', '', '| Folder | Files | Size |', '|---|---|---|']
    L += ['| %s | %d | %s |' % (k, v[0], human(v[1])) for k, v in sorted(top.items())]
    L += ['', '## Largest files', '', '| Size | File |', '|---|---|']
    L += ['| %s | %s |' % (human(s), f) for s, f in reversed(sizes[-20:])]
    L += ['', '## Excluded (as applied)', '']
    for pat, why in EXCLUDE:
        hit = [f for f, p in excluded if p == pat]
        L.append('* `%s` (%d file%s): %s' % (pat, len(hit), '' if len(hit) == 1 else 's', why))
        L += ['  * %s' % f for f in hit]
    L += ['', '## E-mail addresses allowed in the tree', ''] + ['* %s' % a for a in ALLOWED_EMAILS]
    L += ['', '## Lines the privacy scan skips (marked "privacy-scan: allow")', '']
    L += ['* %s' % a for a in allowed] or ['* none']
    path.write_text('\n'.join(L) + '\n')


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=str(DEFAULT_OUT), help='the tree to write (default %(default)s)')
    ap.add_argument('--source', default=str(REPO), help='the checkout to export (default: this one)')
    ap.add_argument('--name', default=None, help='the project name for {{NAME}} (left as the placeholder if not given)')
    ap.add_argument('--validation-url', default=None, help='the link for {{VALIDATION_URL}}')
    ap.add_argument('--manifest', default=None, help='default <out>/../MANIFEST.md')
    a = ap.parse_args()

    source = Path(a.source).resolve()
    out = Path(a.out).resolve()
    if out == source or source in out.parents and not str(out).startswith(str(source / 'work')):
        sys.exit('--out must be outside the checkout (or under its work/ folder)')
    manifest = Path(a.manifest).resolve() if a.manifest else out.parent / 'MANIFEST.md'

    files, excluded = [], []
    for f in tracked_files(source):
        p = excluded_by(f)
        if p:
            excluded.append((f, p))
        elif (source / f).is_file() or (source / f).is_symlink():
            files.append(f)
        else:
            print('note: %s is tracked but missing from the working tree; left out' % f)
    unused = [pat for pat, _ in EXCLUDE if not any(p == pat for _, p in excluded)]
    if unused:
        print('note: exclude patterns that match nothing: %s' % ', '.join(unused))
    dirty = run(['git', 'status', '--porcelain', '--untracked-files=no'], cwd=source).decode().rstrip()
    head = run(['git', 'rev-parse', '--short', 'HEAD'], cwd=source, check=False).decode().strip() or '(none)'
    source_state = 'commit %s%s' % (head, ' with uncommitted changes in: ' +
                                    ', '.join(l[3:] for l in dirty.splitlines()) if dirty else '')

    prepare_out(out)
    env = git_env()
    run(['git', 'init', '-q', '--template=', '-b', 'main', str(out)], env=env)
    (out / '.git' / 'release-export').write_text('a tree written by tools/release/export.py\n')
    for f in files:
        src, dst = source / f, out / f
        dst.parent.mkdir(parents=True, exist_ok=True)
        if src.is_symlink():
            os.symlink(os.readlink(src), dst)
        else:
            shutil.copy2(src, dst)

    fills = {}
    values = {'NAME': a.name, 'VALIDATION_URL': a.validation_url}
    for f in FILL:
        p = out / f
        if not p.exists():
            continue
        s = p.read_text()
        for key, token in PLACEHOLDERS.items():
            if values[key] and token in s:
                s = s.replace(token, values[key])
                fills[key] = values[key]
        p.write_text(s)
    left = sorted({t for f in FILL if (out / f).exists() for t in PLACEHOLDERS.values() if t in (out / f).read_text()})

    literals = [str(source)]
    hits = package.scan(out, literals=literals, allowed_emails=ALLOWED_EMAILS, extra_patterns=EXTRA_PATTERNS)
    hits = [h for h in hits if not h.startswith('.git/') and not h.startswith('.git:')]
    allowed = allowed_lines(out)
    commit = None
    if not hits:
        run(['git', 'add', '-A'], cwd=out, env=env)
        subprocess.run(['git', '-c', 'core.hooksPath=' + os.devnull, '-c', 'commit.gpgsign=false', 'commit', '-q',
                        '--no-verify', '-F', '-'], cwd=out, env=env, input=MESSAGE.encode(), check=True)
        commit = run(['git', 'rev-parse', 'HEAD'], cwd=out, env=env).decode().strip()
        hits = scan_meta(out)
        if hits:
            shutil.rmtree(out / '.git')
            run(['git', 'init', '-q', '--template=', '-b', 'main', str(out)], env=env)
            (out / '.git' / 'release-export').write_text('a tree written by tools/release/export.py\n')
            commit = None
    write_manifest(manifest, out, files, excluded, fills, left, allowed, commit, source_state, hits)

    total = sum((out / f).stat().st_size for f in files)
    print('exported %d files (%s) to %s; %d excluded' % (len(files), human(total), out, len(excluded)))
    print('manifest: %s' % manifest)
    if left:
        print('placeholders left: %s' % ', '.join(left))
    if hits:
        print('PRIVACY SCAN FAILED: %d finding(s); nothing committed' % len(hits))
        for h in hits[:50]:
            print('  ' + h)
        return 3
    print('one commit %s by %s <%s>, no remote' % (commit[:12], AUTHOR[0], AUTHOR[1]))
    return 0


if __name__ == '__main__':
    sys.exit(main())
