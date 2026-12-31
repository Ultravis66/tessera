#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/schema/foamdict.py reads a dictionary as OpenFOAM does.

    tests/tools/test_foamdict.py

A dictionary that is given twice is merged, a value that is given twice is the last one. The layer report read the
second boundaryLayers of a meshDict alone and said that no layers were asked for.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/schema'))
import foamdict  # noqa: E402

CASES = [
    ('a dictionary twice', 'a { b 1; c { d 2; } } a { b 3; c { e 4; } }', {'a': {'b': '3', 'c': {'d': '2', 'e': '4'}}}),
    ('a value twice', 'x 1; x 2;', {'x': '2'}),
    ('a value, then a dictionary', 'x 1; x { y 2; }', {'x': {'y': '2'}}),
]


def text(v):
    return {k: text(x) for k, x in v.items()} if isinstance(v, dict) else str(v)


def main():
    bad = 0
    for name, given, expected in CASES:
        found = text(foamdict.loads(given))
        if found != expected:
            bad += 1
            print('FAIL %s: %s, expected %s' % (name, found, expected))
    # a list of named dictionaries reads as a dictionary, and an edit leaves its other entries alone
    given = 'renameBoundary { newPatchNames ( "outer.*" { type patch; } b { type wall; } ); }\nmaxCellSize 1;\n'
    edited = foamdict.edit_text(given, {'renameBoundary/newPatchNames/top/type': 'patch',
                                        'renameBoundary/newPatchNames/b/type': 'empty'})
    found = text(foamdict.loads(edited))
    expected = {'renameBoundary': {'newPatchNames': {'"outer.*"': {'type': 'patch'}, 'b': {'type': 'empty'},
                                                     'top': {'type': 'patch'}}}, 'maxCellSize': '1'}
    if found != expected or 'newPatchNames (' not in edited:
        bad += 1
        print('FAIL named list: %s, expected %s' % (found, expected))
    print('foamdict: %d of %d OK' % (len(CASES) + 1 - bad, len(CASES) + 1))
    return 1 if bad else 0


if __name__ == '__main__':
    sys.exit(main())
