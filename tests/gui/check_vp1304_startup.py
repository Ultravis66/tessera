#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Replay the two published VP1304 cuts through the Simulation tab on OpenFOAM 14.

The input is the retained run 4 case. No solver starts there. The temporary
cases disappear after the test. Output contains only the diagnostic records.
"""
import argparse
import csv
import json
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
from playwright.sync_api import expect, sync_playwright

from check_mesh_verdict import ROOT, open_case, server

sys.path.insert(0, str(ROOT / 'tests/solver/vp1304_piece'))
from extract import BOXES, Mesh, digest, prepare  # noqa: E402
import setup  # noqa: E402


def skin(case):
    """Give the GUI an input boundary for its patch list. Leave the cells alone."""
    mesh = Mesh(case)
    points, faces = {}, []
    for i, p in enumerate(mesh.patches):
        for f in range(p['start'], p['start'] + p['n']):
            indices = mesh.fIdx[mesh.fOff[f]:mesh.fOff[f]+mesh.fSize[f]]
            ids = [points.setdefault(j, len(points)) for j in indices]
            for j in range(1, len(ids)-1):
                faces.append('((%d %d %d) %d)' % (ids[0], ids[j], ids[j+1], i))
    with (case / 'constant/skin.fms').open('w') as f:
        def group(rows):
            f.write('%d\n(\n' % len(rows) + '\n'.join(rows) + '\n)\n')
        group([p['name'] + ' ' + p['type'] for p in mesh.patches])
        group(['(%.16g %.16g %.16g)' % tuple(mesh.P[k]) for k in points])
        group(faces)
        f.write('0()\n'*4)
    (case / 'system/meshDict').write_text(
        'FoamFile { format ascii; class dictionary; object meshDict; }\n'
        'surfaceFile "constant/skin.fms";\nmaxCellSize 0.001;\n')


def configure(source, case):
    # The automatic pressure correctors and scheme depend on this log.
    (case / 'log.checkMesh').symlink_to('log.check')
    model = json.loads((source / 'system/solverSetup.json').read_text())
    model['run']['cores'] = 1
    setup.save(case, model)
    skin(case)
    model = setup.load(case)
    first = setup.stage_model(model, setup.stage_plan(case, model)[0], 0)
    for key, text in setup.generate(case, first).items():
        if key not in ('system/controlDict', 'system/decomposeParDict'):
            assert text == (source / key).read_text(), f'Changed startup input {key}'


def inputs(case):
    return {str(p): digest(p) for d in ('0', 'system', 'constant') for p in (case/d).rglob('*')
            if p.is_file() and p.name != 'solverSetup.json'}


def compare(name, record):
    with (ROOT / 'docs/vp1304-speed.csv').open() as f:
        reference = list(csv.DictReader(f))
    assert record['openfoam'] == '14' and record['correctors'] == 2
    assert record['faceTets'] == {'inner': 182, 'outer': 242}[name]
    assert len(record['runs']) == 7 and all(t['complete'] for t in record['runs'])
    assert record['runs'][0]['name'] == 'Potential flow'
    seen = set()
    for trial in record['runs'][1:]:
        suffix = 'gui' if trial['start'] == 'potential' else 'uniform'
        key = name + '_' + trial['name'].split()[0].lower() + '_' + suffix
        assert key not in seen
        seen.add(key)
        speed = [r['maxU'] for r in trial['history']]
        np.testing.assert_allclose(speed, [float(r[key]) for r in reference[:60]], rtol=1.e-7)
        assert trial['peakU'] == max(speed)
        print(key, 'peak', max(speed), 'at', trial['peakAt'], 'last', speed[-1], flush=True)


def check(browser, url, case, out):
    before = inputs(case)
    page = open_case(browser, url, case.name)
    errors = []
    page.on('pageerror', lambda exc: errors.append(str(exc)))
    page.locator('button[data-mode="solve"]').click()
    page.locator('details[data-sec="startup"] > summary').click()
    page.locator('#checkStartup').click()
    expect(page.locator('#startupAdvice')).to_contain_text('stationary approximation')
    # Open the existing production launch review and cancel it.
    page.locator('#solveRun').click()
    expect(page.locator('#freshStartup')).to_contain_text('flux imbalance')
    page.locator('#modalButtons').get_by_role('button', name='Cancel').click()
    page.locator('#usePotential').click()
    expect(page.locator('#usePotential')).to_have_count(0)
    assert setup.load(case)['initial']['potentialFlow']
    page.locator('#checkStartup').click()
    expect(page.locator('#startupAdvice')).to_contain_text('already selected')
    with page.expect_response('**/api/solve/stability', timeout=900000) as capture:
        page.locator('#testPiece').click()
    response = capture.value
    assert response.ok, response.text()[-550:]
    report = response.json()
    expect(page.locator('#pieceResults')).to_contain_text('extended mesh checks')
    expect(page.locator('#piecePlot svg')).to_be_visible()
    (out / (case.name + '.json')).write_text(json.dumps(report, indent=2, allow_nan=False))
    compare(case.name, report)
    initial = page.locator('details[data-sec="initial"]')
    if initial.get_attribute('open') is None:
        initial.locator('summary').first.click()
    field = page.locator('input[data-path="initial.potentialFlow"]')
    field.uncheck()
    expect(page.locator('#staleStability')).to_be_visible()
    expect(page.locator('#pieceResults')).to_have_count(0)
    field.check()
    expect(page.locator('#pieceResults')).to_be_visible()
    assert before == inputs(case) and not list((case/'.solver').glob('piece-*'))
    assert not errors, errors
    page.close()


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('source', type=Path)
    args.add_argument('output', type=Path)
    args.add_argument('--build', required=True, type=Path)
    options = args.parse_args()
    if os.environ.get('WM_PROJECT_VERSION') != '14':
        args.error('Load the OpenFOAM 14 environment before running the test.')
    build = options.build.resolve()
    os.environ['MESHER_BUILD'] = str(build)
    source = options.source.resolve()
    out = options.output.resolve()
    if out.is_relative_to(source):
        args.error('Choose an empty output path outside the input case.')
    out.mkdir(parents=True)
    with tempfile.TemporaryDirectory(dir=out) as tmp:
        work = Path(tmp)
        prepare(source, work, BOXES)
        for name in BOXES:
            configure(source, work/name)
        with server(work, build) as url, sync_playwright() as pw:
            browser = pw.chromium.launch(args=['--enable-unsafe-swiftshader'])
            try:
                for name in BOXES:
                    check(browser, url, work/name, out)
            finally:
                browser.close()


if __name__ == '__main__':
    main()
