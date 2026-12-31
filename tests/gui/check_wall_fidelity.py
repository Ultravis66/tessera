#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Mesh small gap fixtures with the actual GUI and check the written results.

python3 tests/gui/check_wall_fidelity.py --build build-of14 --threads 32
"""
import argparse
import json
from pathlib import Path
import runpy
import tempfile

from playwright.sync_api import expect, sync_playwright
from check_mesh_verdict import ROOT, open_case, server


def check(browser, url, case, build, threads):
    page = open_case(browser, url, case.name)
    errors = []
    page.on('pageerror', lambda exc: errors.append(str(exc)))
    if page.locator('#runBuild').is_visible():
        page.locator('#runBuild').select_option(value=str(build))
    method = 'cut' if case.name == 'cut' else 'snapped'
    expect(page.locator('#meshPath input:checked')).to_have_value(method)
    page.locator('#meshPath label').filter(has_text='Cut cell' if method == 'cut' else 'Snapped').click()
    page.locator('#runThreads').fill(str(threads))
    page.locator('#extendedCheck').uncheck()
    page.locator('#runMesh').click()
    confirm = page.get_by_role('button', name='Run anyway', exact=True)
    for _ in range(600):
        if confirm.is_visible():
            confirm.click()
        if (case / 'STATUS').exists() and not (case / '.checking').exists():
            break
        page.wait_for_timeout(200)
    else:
        raise TimeoutError(case.name)
    data = json.loads((case / 'run_summary.json').read_text())
    assert data['status'] == 'PASS' and data['acceptance']['faceTets'] == 0, data['status']
    assert data['threads'] == threads
    gap = data['gapFill']['slot']
    assert gap['faces'] > 0 and gap['reached'] >= .99*gap['faces'], gap['reached']
    assert gap['target'] == 6 and gap['belowTarget'] == 0 and gap['cells']['min'] >= 6
    if case.name == 'snapped':
        assert gap['onTarget'] == gap['faces']
    expect(page.locator('#statusChip')).to_have_text('PASS', timeout=45000)
    page.get_by_text('Quality', exact=True).first.click()
    panel = page.locator('#gapQuality')
    expect(panel).to_contain_text('Below target')
    if gap['reached'] != gap['faces']:
        expect(panel).to_contain_text('Review coverage')
        if 'firstMiss' in gap:
            show = panel.get_by_role('button', name='View first miss')
            expect(show).to_be_visible()
            assert [float(s) for s in show.get_attribute('data-fly').split(',')] == gap['firstMiss']
            show.click()
            page.wait_for_timeout(100)
    if method == 'snapped':
        assert data['snappedWallDamagedFaces'] == data['snappedWallUnmeasured'] == 0
        assert data['snappedMeasuredFaces'] and not data['snappedPatchReviews']
        expect(page.locator('#snappedFidelity')).to_contain_text('Displaced wall faces')
    else:
        expect(page.locator('#snappedFidelity')).to_have_count(0)
    assert not errors, errors
    print(case.name, data['status'], gap['reached'], 'of', gap['faces'], gap['histogram'])
    page.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', required=True, type=Path)
    parser.add_argument('--threads', type=int, default=1)
    args = parser.parse_args()
    build = args.build.resolve()
    create = runpy.run_path(str(ROOT / 'tests/tools/gap_preservation/case.py'))['create']
    with tempfile.TemporaryDirectory(prefix='tessera-gap-') as td:
        work = Path(td)
        with server(work, build) as url, sync_playwright() as pw:
            browser = pw.chromium.launch(args=['--enable-unsafe-swiftshader'])
            try:
                for name in ('snapped', 'cut', 'split'):
                    create(work/name, name == 'cut', name == 'split')
                    check(browser, url, work/name, build, args.threads)
            finally:
                browser.close()


if __name__ == '__main__':
    main()
