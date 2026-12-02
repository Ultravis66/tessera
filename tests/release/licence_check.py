#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""File-level licence check of this checkout (fast, no build, no network).

    tests/release/licence_check.py [--list]

Every tracked C/C++ source or header, Python, JavaScript, shell, CSS and HTML file of this project must
carry either
  * an original author's header (cfMesh: "This file is part of cfMesh" / Creative Fields; OpenFOAM: the
    OpenFOAM Foundation's header), or
  * the line "SPDX-License-Identifier: GPL-3.0-or-later" near the top.
A C/H file with the SPDX line must also carry the project's copyright line (COPYRIGHT below), so that the
line is one pattern that can be changed everywhere at once.

The files that are not ours, or are data, are left out by EXCLUDE below (the one place for exclusions,
each with its reason); an exclusion that matches nothing is reported as a failure, except for internal
reports absent from the public tree. --list prints every checked file with what it carries. Exits 1 on a failure.
"""
import argparse
import fnmatch
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]

SPDX = 'SPDX-License-Identifier: GPL-3.0-or-later'
# The project's copyright line (the user has not confirmed it yet: change it here and in the headers).
COPYRIGHT = 'Copyright (C) 2026 Mitchell Stolk'
# Markers of an original author's header (looked for in the first HEAD_LINES lines).
ORIGINAL = ('This file is part of cfMesh', 'Creative Fields', 'This file is part of OpenFOAM',
            'OpenFOAM Foundation', 'copyright held by the original author')
HEAD_LINES = 40

C_EXT = ('.C', '.H', '.c', '.h', '.cpp', '.hpp', '.cxx', '.hxx')
SCRIPT_EXT = ('.py', '.js', '.mjs', '.sh', '.css', '.html', '.htm')

# What is not checked, with the reason. Shell patterns against the path relative to the checkout; a pattern
# that ends in '/' takes the whole folder.
EXCLUDE = [
    ('gui/static/vendor/', 'third party: three.js r160 (MIT licence), unmodified copies (NOTICE, '
                           'gui/static/vendor/README.md)'),
    ('tests/validation/data/', 'reference data fetched from third parties and kept unchanged (saved NASA TMR '
                               'pages, the Oceananigans.jl script reproducing Ghia\'s tables): sources in the '
                               'SOURCES.txt files there and in NOTICE'),
    ('tests/regression/cases/*/Allrun', 'run scripts of the regression cases taken from the cfMesh tutorials '
                                        '(NOTICE), kept as they are'),
    ('tests/regression/cases/*/Allclean', 'clean scripts of the regression cases taken from the cfMesh tutorials '
                                          '(NOTICE), kept as they are'),
    ('docs/reports/', 'dated internal reports (two HTML pages), not published (tools/release/export.py EXCLUDE) '
                      'and kept unchanged as the record'),
]
# The public release omits these internal files.
OPTIONAL_EXCLUSIONS = {'docs/reports/'}


def tracked():
    out = subprocess.run(['git', 'ls-files', '-z'], cwd=REPO, capture_output=True, check=True).stdout
    return [p for p in out.decode().split('\0') if p and (REPO / p).is_file() and not (REPO / p).is_symlink()]


def excluded_by(path):
    for pat, _ in EXCLUDE:
        if pat.endswith('/'):
            if path.startswith(pat):
                return pat
        elif fnmatch.fnmatchcase(path, pat):
            return pat
    return None


def excluded(path):
    return excluded_by(path) is not None


def has_shebang(path):
    try:
        with open(REPO / path, 'rb') as f:
            return f.read(2) == b'#!'
    except OSError:
        return False


def c_files(files=None):
    return [f for f in (files or tracked()) if f.endswith(C_EXT)]


def script_files(files=None):
    return [f for f in (files or tracked())
            if f.endswith(SCRIPT_EXT) or ('.' not in Path(f).name and has_shebang(f))]


def head(path):
    with open(REPO / path, errors='replace') as f:
        return ''.join(f.readline() for _ in range(HEAD_LINES))


def has_licence(path):
    """'original', 'spdx' or None. Original headers count for C/H files only (no script of ours comes from
    cfMesh or OpenFOAM, and a docstring that names them must not pass for a header)."""
    h = head(path)
    if str(path).endswith(C_EXT) and any(m in h for m in ORIGINAL):
        return 'original'
    if SPDX in h:
        return 'spdx'
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--list', action='store_true', help='print every checked file with what it carries')
    a = ap.parse_args()
    files = tracked()
    checked = sorted(set(c_files(files)) | set(script_files(files)))
    fail = []
    counts = {'original': 0, 'spdx': 0}
    skipped = {pat: 0 for pat, _ in EXCLUDE}
    for f in checked:
        p = excluded_by(f)
        if p:
            skipped[p] += 1
            continue
        kind = has_licence(f)
        if a.list:
            print('  %-8s %s' % (kind or 'NONE', f))
        if kind is None:
            fail.append('%s: neither an original header nor the SPDX line' % f)
            continue
        counts[kind] += 1
        if kind == 'spdx' and f.endswith(C_EXT) and COPYRIGHT not in head(f):
            fail.append('%s: SPDX line without the project copyright line "%s"' % (f, COPYRIGHT))
    for pat, n in skipped.items():
        if n == 0 and pat not in OPTIONAL_EXCLUSIONS:
            fail.append('exclude pattern %s matches no checked file' % pat)
    print('licence check: %d files checked, %d with an original header, %d with the SPDX line, %d excluded'
          % (sum(counts.values()) + len([x for x in fail if ': neither' in x]), counts['original'], counts['spdx'],
             sum(skipped.values())))
    for pat, why in EXCLUDE:
        print('  excluded %-38s %3d  (%s)' % (pat, skipped[pat], why))
    if fail:
        print('FAIL (%d):' % len(fail))
        for x in fail:
            print('  ' + x)
        return 1
    print('ok: every checked file carries a licence statement')
    return 0


if __name__ == '__main__':
    sys.exit(main())
