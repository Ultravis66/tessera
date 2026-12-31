#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Test full rotational periodic coupling, a near miss, and a deliberate residual wall."""
import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / 'tools' / 'solver'))
import setup
import sliding

A, B = 'sectorHigh', 'sectorLow'
ANGLE = 90
CONTROL = """FoamFile { format ascii; class dictionary; object controlDict; }
application foamRun;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 2;
deltaT 1;
writeControl timeStep;
writeInterval 1;
writePrecision 3;
"""

BLOCK = """FoamFile { format ascii; class dictionary; object blockMeshDict; }
vertices
(
    (1 0 0)     (2 0 0)     (0 2 0)     (0 1 0)
    (1 0 0.25)  (2 0 0.25)  (0 2 0.25)  (0 1 0.25)
    (1 0 1)     (2 0 1)     (0 2 1)     (0 1 1)
);
blocks
(
    hex (0 1 2 3 4 5 6 7) (4 6 1) edgeGrading (1 2 2 1 1 1 1 1 1 1 1 1)
    hex (4 5 6 7 8 9 10 11) (4 6 3) edgeGrading (1 2 2 1 1 1 1 1 1 1 1 1)
);
boundary
(
    sectorHigh { type wall; faces ((3 7 6 2) (7 11 10 6)); }
    sectorLow  { type wall; faces ((4 5 9 8) LOW_FACE); }
);
defaultPatch { name walls; type wall; }
"""


def create_case(case, bashrc, full, outer_radius=2):
    (case / 'system').mkdir(parents=True)
    control = case / 'system/controlDict'
    control.write_text(CONTROL.replace('writePrecision 3;', 'writePrecision 16;'))
    blocks = BLOCK.replace('LOW_FACE', '(0 1 5 4)' if full else '').replace('(0 2 ', f'(0 {outer_radius} ')
    (case / 'system/blockMeshDict').write_text(blocks)
    sliding.foam(case, bashrc, 'blockMesh', 'log.blockMesh')
    control.write_text(CONTROL)


def cli(case, bashrc, angle, *options):
    return subprocess.run([sys.executable, str(REPO / 'tools/solver/sliding.py'), 'periodic', str(case),
                           '--patches', A, B, '--angle', str(angle), '--bashrc', str(bashrc), *options],
                          capture_output=True, text=True)


def check_reports():
    def report(a, b, source, target):
        return (f'patchToPatch: Calculating couplings between ...\n'
                f'    source patch {a} with 8 faces and ...\n'
                f'    target patch {b} with 8 faces ...\n'
                f'    Source min/average/max coverage = {source}\n'
                f'    Target min/average/max coverage = {target}\n')

    def valid(text, allow_partial=False):
        try:
            sliding.check_periodic_coverage(sliding.couple_coverage(text, (A, B)),
                                            A, B, ANGLE, 'test log', allow_partial)
        except sliding.SlidingError:
            return False
        return True

    good = report(A, B, '0.9999994/1/1.0000004', '1/1/1')
    unrelated = report('otherA', 'otherB', '1/1/1', '1/1/1')
    assert valid(good + unrelated)
    assert not valid(unrelated)
    assert not valid(good + report(A, B, '1/1/1', 'malformed'))
    assert not valid(good + report(A, B, '1/1/1', '').split('    Target')[0])
    for triple in ('0/0.999/1', '1/1/1.25', 'nan/1/1', '1/inf/1', '1/1/1e999'):
        assert not valid(report(A, B, '1/1/1', triple)), triple
    assert valid(report(A, B, '0/0.75/1.0000004', '1/1/1'), allow_partial=True)
    assert not valid(report(A, B, '0/0.75/2', '1/1/1'), allow_partial=True)


def solve(case, bashrc):
    model = setup.defaults(case)
    for path, value in (('physics.turbulence', 'laminar'), ('run.cores', 1), ('run.iterations', 2),
                        ('run.steadyStop', False), ('run.writeEvery', 1), ('initial.U', [0, 0, 0])):
        model = setup.set_value(case, model, path, value)
    assert not [p for p in setup.problems(case, model) if p['level'] == 'error'], setup.problems(case, model)
    setup.write(case, model)
    sliding.foam(case, bashrc, 'foamRun', 'log.foamRun')
    assert (case / '1/U').is_file()
    assert 'End' in (case / 'log.foamRun').read_text()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--bashrc', type=Path, required=True)
    ap.add_argument('--work', type=Path, required=True)
    args = ap.parse_args()
    bashrc, work = args.bashrc.resolve(), args.work.resolve()
    check_reports()

    full = work / 'full'
    create_case(full, bashrc, True)
    boundary = full / 'constant/polyMesh/boundary'
    original = boundary.read_bytes()
    prior_dict = full / 'system/createNonConformalCouplesDict'
    prior_dict.write_text('// original dictionary\n')
    res = cli(full, bashrc, -ANGLE)
    assert res.returncode and 'coverage' in res.stderr, res
    assert boundary.read_bytes() == original and prior_dict.read_text() == '// original dictionary\n'
    assert (full / 'system/controlDict').read_text() == CONTROL
    assert not (full / 'constant/fvMesh').exists()
    assert not (full / '0/U').exists()

    res = cli(full, bashrc, ANGLE)
    assert res.returncode == 0, res
    assert 'source side coverage min/average/max 1/1/1' in res.stdout, res.stdout
    assert 'target side coverage min/average/max 1/1/1' in res.stdout, res.stdout
    solve(full, bashrc)
    print('matching rotational pair passed and completed a solver iteration')

    near = work / 'near'
    create_case(near, bashrc, True, outer_radius=1.99999)
    res = cli(near, bashrc, ANGLE)
    assert res.returncode and 'Expected full coverage' in res.stderr, res
    cov = sliding.couple_coverage((near / 'log.createNonConformalCouples').read_text(), (A, B))
    assert 0.9995 < cov['target'][0] < 1 - sliding.NCC_TOLERANCE, cov
    assert (near / 'system/controlDict').read_text() == CONTROL
    print('near match rejected despite low case write precision')

    partial = work / 'partial'
    create_case(partial, bashrc, False)
    original = (partial / 'constant/polyMesh/boundary').read_bytes()
    res = cli(partial, bashrc, ANGLE)
    assert res.returncode and 'Expected full coverage' in res.stderr, res
    assert (partial / 'constant/polyMesh/boundary').read_bytes() == original
    assert not (partial / 'constant/fvMesh').exists()
    assert not (partial / 'system/createNonConformalCouplesDict').exists()
    assert not (partial / '0/U').exists()

    res = cli(partial, bashrc, ANGLE, '--allow-partial')
    assert res.returncode == 0, res
    assert 'source side coverage min/average/max 0/0.75/1' in res.stdout, res.stdout
    assert 'target side coverage min/average/max 1/1/1' in res.stdout, res.stdout
    solve(partial, bashrc)
    print('incomplete pair rejected by default and solved with explicit residual wall opt-in')

    measured(work / 'measured', bashrc)


def measured(case, bashrc):
    """The Solver tab's way (gui/solve.py periodic, setup role periodic): the pair suggested by its names, the angle
    and the order measured on the mesh whichever way round the sides and the axis are given, the setup refusing to
    be written while the sides are not joined (or left as a lone sliding interface), then joined and run."""
    create_case(case, bashrc, True)
    names = [p['name'] for p in setup.read_patches(case)]
    pairs = setup.periodic_pairs_of(setup.read_patches(case))
    assert len(pairs) == 1 and set(pairs[0]) == {A, B}, pairs
    assert setup.periodic_pairs(['blade_1', 'blade_2', 'blade_3', 'periodic_1', 'periodic_2']) == [('periodic_1', 'periodic_2')]
    assert setup.periodic_pairs(['wall_a', 'wall_b']) == [('wall_a', 'wall_b')] and \
        setup.periodic_pairs_of([{'name': 'wall_a', 'type': 'wall'}, {'name': 'wall_b', 'type': 'wall'}]) == []
    for a, b, axis in ((A, B, [0, 0, 1]), (B, A, [0, 0, 1]), (B, A, [0, 0, -2])):
        m = sliding.measure_periodic(case, a, b, axis, [0, 0, 0])
        assert m['patches'] == [A, B] and m['angle'] == ANGLE and m['sectors'] == 4 and m['axis'] == [0, 0, 1], m
        assert abs(m['measuredAngle'] - ANGLE) < 0.5 and not m['mismatch'], m

    model = setup.defaults(case)
    for path, value in (('physics.turbulence', 'laminar'), ('run.cores', 1), ('run.iterations', 2), ('run.steadyStop', False),
                        ('run.writeEvery', 1), ('initial.U', [0, 0, 0])):
        model = setup.set_value(case, model, path, value)
    errors = lambda m: [p for p in setup.problems(case, m) if p['level'] == 'error']   # noqa: E731
    risks = lambda m: [p for p in setup.problems(case, m) if p.get('risk') and p['level'] == 'warning']   # noqa: E731
    # a periodic side left as a sliding interface joined to nothing: said (it runs as a wall without friction)
    lone = setup.set_value(case, model, 'boundaries.%s.role' % A, 'slidingInterface')
    assert any('not coupled to another patch' in p['message'] and B in p['message'] for p in risks(lone)), risks(lone)
    lone = setup.set_value(case, lone, 'boundaries.%s.role' % B, 'wall')
    trial = case.parent / 'measured_not_joined'
    shutil.rmtree(trial, ignore_errors=True)
    shutil.copytree(case, trial)
    setup.write(trial, lone)
    assert re.search(r'\b%s\b\s*\{[^}]*\bslip;' % A, (trial / '0' / 'U').read_text()), 'the interface joined to nothing is a wall without friction'
    sliding.foam(trial, bashrc, 'foamRun', 'log.foamRun')
    assert 'End' in (trial / 'log.foamRun').read_text(), 'a run with an interface joined to nothing starts and ends'
    # choosing "periodic side" for one pairs the other with it; refused until joined, as the solver has no condition for them
    model = setup.set_value(case, model, 'boundaries.%s.role' % B, 'periodic')
    assert model['boundaries'][A] == {'role': 'periodic', 'partner': B} and model['boundaries'][B] == {'role': 'periodic', 'partner': A}, model['boundaries']
    assert any('not joined yet' in p['message'] for p in errors(model)), errors(model)
    form = setup.form(case, model)
    side = next(b for b in form['boundaries'] if b['patch'] == A)
    assert side['action'] == 'periodic-join:' + A and not form['ready'], side
    try:
        setup.write(case, model)
    except setup.SetupError:
        pass
    else:
        raise AssertionError('the setup was written with the periodic sides not joined')
    setup.save(case, model)
    # a wrong angle is refused; the sides are joined given backwards with the axis reversed
    try:
        sliding.join_periodic(case, A, B, 45, [0, 0, -1], [0, 0, 0], bashrc)
    except sliding.SlidingError as e:
        assert 'differs from the angle between' in str(e), e
    else:
        raise AssertionError('a wrong angle was taken')
    r = sliding.join_periodic(case, B, A, None, [0, 0, -1], [0, 0, 0], bashrc)
    assert r['patches'] == ['periodic_on_' + A, 'periodic_on_' + B] and min(r['coverage']['source'] + r['coverage']['target']) > 1 - 1e-9, r
    text = (case / 'system/createNonConformalCouplesDict').read_text()
    assert 'patches         (%s %s);' % (A, B) in text and 'rotationAxis    (0 0 1);' in text and 'rotationAngle   90;' in text, text
    model = setup.load(case)
    assert model['boundaries'][A] == {'role': 'slidingInterface'} and model['boundaries'][B] == {'role': 'slidingInterface'}, model['boundaries']
    assert not errors(model), errors(model)
    assert sliding.couple_name(case) == 'periodic2'
    setup.write(case, model)
    sliding.foam(case, bashrc, 'foamRun', 'log.foamRun')
    assert 'End' in (case / 'log.foamRun').read_text()
    print('measured pair (either order, either axis sign) refused until joined, joined at 90 degrees and run')

    # a rotating frame over the whole mesh switched on: walls whose motion was never chosen turn with it
    m2 = setup.set_value(case, model, 'boundaries.walls.role', 'wall')
    m2 = setup.set_value(case, m2, 'physics.rotation', True)
    assert m2['boundaries']['walls'].get('motion') == 'frame', m2['boundaries']['walls']
    m3 = setup.set_value(case, setup.set_value(case, model, 'boundaries.walls.motion', 'stationary'), 'physics.rotation', True)
    assert m3['boundaries']['walls']['motion'] == 'stationary'
    assert any('no wall rotates with it' in p['message'] for p in setup.problems(case, m3)), setup.problems(case, m3)
    print('walls turn with a rotating frame switched on (unless chosen), with a warning when none does')


if __name__ == '__main__':
    main()
