#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""tools/schema/foamtext.py finds, sets and removes entries of a dictionary as OpenFOAM reads it, and leaves the rest alone.

    tests/tools/test_foamtext.py [--tutorials /opt/openfoam14]

With --tutorials every dictionary of the tutorials is cut into its entries (none may be reported as faulty), and with
--foam the edits are compared with what foamDictionary reads back.
"""
import argparse
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'tools/schema'))
import foamtext as F  # noqa: E402

FILE = r'''/* a banner */
FoamFile { format ascii; class dictionary; object x; }
// a comment ; with { signs }
#include "initialConditions"
nu              [0 2 -1 0 0 0 0] 1e-05;   // of water
rate            #calc "2*$nu;";
code #codeStream
{
    code #{ os << "a;}"; #};
};
divSchemes
{
    default         none;
    div(phi,U)      bounded Gauss linearUpwind grad(U);
    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}
solvers
{
    p { solver PCG; preconditioner { preconditioner GAMG; tolerance 1e-5; } relTol 0.01; }
    pFinal { $p; relTol 0; }
    "(U|k|epsilon)"
    {
        solver          smoothSolver;
        relTol          0.1;
    }
}
list ( { a 1; } { a 2; } );
functions
{
    #includeFunc patchAverage(patch=outlet, fields=(p U))
    f1 { type probes; }
}
last            1;
'''
bad = 0


def check(name, found, expected):
    global bad
    if found != expected:
        bad += 1
        print('FAIL %s:\n  found    %r\n  expected %r' % (name, found, expected))


def changed(before, after):
    """The lines that are not in both."""
    a, b = before.splitlines(), after.splitlines()
    return [x for x in a if x not in b], [x for x in b if x not in a]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--tutorials')
    ap.add_argument('--foam')
    a = ap.parse_args()
    check('no fault', F.problems(FILE), [])
    check('names', [k for k, _ in F.keys(FILE)], ['FoamFile', '#include', 'nu', 'rate', 'code', 'divSchemes', 'solvers', 'list', 'functions', 'last'])
    check('dimensions', F.get(FILE, 'nu'), '[0 2 -1 0 0 0 0] 1e-05')
    check('a name with brackets', F.get(FILE, ['divSchemes', 'div((nuEff*dev2(T(grad(U)))))']), 'Gauss linear')
    check('a pattern', F.get(FILE, 'solvers/U/relTol'), '0.1')
    check('nested', F.get(FILE, 'solvers/p/preconditioner/tolerance'), '1e-5')
    check('not there', F.get(FILE, 'solvers/T/relTol'), None)
    check('may come from the include', F.found(FILE, 'T0'), 'maybe')
    check('for certain not there', F.found('a { b 1; }', 'a/c'), None)
    t = F.set_value(FILE, ['divSchemes', 'div(phi,U)'], 'Gauss upwind')
    check('one line changed', changed(FILE, t), (['    div(phi,U)      bounded Gauss linearUpwind grad(U);'], ['    div(phi,U)      Gauss upwind;']))
    check('back again', F.set_value(t, ['divSchemes', 'div(phi,U)'], 'bounded Gauss linearUpwind grad(U)'), FILE)
    t = F.set_value(FILE, 'solvers/U/relTol', '0.05')
    check('own entry beside a pattern', (F.get(t, 'solvers/U/relTol'), F.get(t, 'solvers/U/solver'), F.get(t, 'solvers/k/relTol')), ('0.05', 'smoothSolver', '0.1'))
    check('nothing taken away', changed(FILE, t)[0], [])
    t = F.set_value(FILE, 'solvers/p/preconditioner/smoother', 'DIC')
    check('inside one line', (F.get(t, 'solvers/p/preconditioner/smoother'), F.get(t, 'solvers/p/relTol'), F.problems(t)), ('DIC', '0.01', []))
    t = F.set_value(FILE, 'nu', '1e-6')
    check('comment kept', '1e-6;   // of water' in t, True)
    t = F.set_value(FILE, 'solvers/p', '{ solver GAMG; smoother DIC; }')
    check('value replaced by a dictionary', (F.get(t, 'solvers/p/solver'), F.get(t, 'solvers/p/relTol'), F.get(t, 'solvers/pFinal/relTol')), ('GAMG', None, '0'))
    t = F.set_value(FILE, 'a/b/c', '3')
    check('made on the way', (F.get(t, 'a/b/c'), F.problems(t)), ('3', []))
    check('taken out again', F.remove(t, 'a').rstrip(), FILE.rstrip())
    t = F.merge(FILE, 'functions', 'f1 { type sets; fields (p U); }\n#includeFunc yPlus\nf2\n{\n    type            x;\n    code #{ a; }; #};\n}')
    check('merged', ([k for k, _ in F.keys(t, 'functions')], F.get(t, 'functions/f1/fields'), F.get(t, 'functions/f2/code'), F.problems(t)),
          (['#includeFunc', 'f1', '#includeFunc', 'f2'], '(p U)', '#{ a; }; #}', []))
    check('merged twice is the same', F.merge(t, 'functions', '#includeFunc yPlus'), t)
    check('last of two', F.get('a 1; a 2;', 'a'), '2')
    check('two dictionaries are one', (F.get('a { b 1; } a { c 2; }', 'a/b'), F.get('a { b 1; } a { c 2; }', 'a/c')), ('1', '2'))
    check('list on top', [k for k, _ in F.keys('5\n(\n a { type wall; }\n)\n')], [''])
    check('macro alone', [q for _, q in F.keys('a { $b }\n$c\nd 1;')], ['dict', 'macro', 'value'])
    for text, line, word in (('a { b 1; ', 1, 'not closed'), ('a 1;\nb 2\n', 2, 'no ;'), ('a (1 2;\nb 1;', 1, 'not closed'), ('a "x;\n', 1, 'quotes'), ('a 1; }\n', 1, 'without'),
                             ('a { b 1 }\n', 1, 'no ;'), ('a #{ x', 1, '#}'), ('a (1 2];', 1, 'closed by')):
        p = F.problems(text)
        check('fault in %r' % text, bool(p) and p[0][0] == line and word in p[0][1], True)
    n = files = 0
    if a.tutorials:
        for d, sub, names in os.walk(Path(a.tutorials) / 'tutorials'):
            sub[:] = [s for s in sub if s not in ('geometry', 'triSurface')]
            for name in names:
                p = os.path.join(d, name)
                if name.startswith(('All', 'README')) or os.path.getsize(p) > 200000 or re.search(r'\.(gz|stl|obj|C|H|png|eMesh|py|sh|csv|dat|vtk|foam|orig.gz|awk|gnuplot|plt|pdf|md|m)$', name):
                    continue
                text = Path(p).read_text(errors='replace')
                if 'FoamFile' not in text:
                    continue
                files += 1
                f = F.problems(text)
                if f:
                    n += 1
                    if n < 12:
                        print('  fault in %s: line %d, %s' % (p, *f[0]))
        print('tutorial dictionaries: %d, with a fault reported: %d' % (files, n))
        bad_t = n
    else:
        bad_t = 0
    if a.foam:
        # what OpenFOAM reads from an edited file
        text = re.sub(r'#include "initialConditions"\n|    #includeFunc[^\n]*\n', '', FILE)
        t = F.set_value(F.set_value(text, 'solvers/U/relTol', '0.05'), ['divSchemes', 'div(phi,U)'], 'Gauss upwind')
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / 'x'
            f.write_text(t)
            for path, want in (('solvers/U/relTol', '0.05'), ('solvers/k/relTol', '0.1'), ('divSchemes/div(phi,U)', 'Gauss upwind'), ('solvers/U/solver', 'smoothSolver')):
                r = subprocess.run(['bash', '-c', '. %s/etc/bashrc; foamDictionary -entry "$1" -value "$2"' % a.foam, 'x', path, str(f)], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
                check('OpenFOAM reads %s' % path, r.stdout.strip(), want)
    print('foamtext: %s' % ('all OK' if not bad else '%d checks failed' % bad))
    return 1 if bad or bad_t else 0


if __name__ == '__main__':
    sys.exit(main())
