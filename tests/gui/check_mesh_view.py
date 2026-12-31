#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check that an idle mesh stops drawing and the view still responds."""
import argparse
from pathlib import Path
import shutil
import tempfile

from playwright.sync_api import sync_playwright
from check_mesh_verdict import ROOT, open_case, server


def check(browser, url, case):
    # Count WebGL calls in the test browser only. A static screenshot alone
    # cannot distinguish an idle renderer from one redrawing the same frame.
    browser.add_init_script("""
        window.draws = 0;
        for (const type of [WebGL2RenderingContext, WebGLRenderingContext]) {
            for (const method of ['drawArrays', 'drawElements']) {
                const draw = type.prototype[method];
                type.prototype[method] = function(...args) {
                    window.draws++;
                    return draw.apply(this, args);
                };
            }
        }
    """)
    page = open_case(browser, url, case)
    canvas = page.locator('#viewport canvas').first

    def frames():
        return page.evaluate("""async () => {
            const start = window.draws;
            for (let i = 0; i < 8; ++i) await new Promise(requestAnimationFrame);
            return [start, window.draws];
        }""")

    page.wait_for_function('window.draws > 0')
    frames()
    before, after = frames()
    assert before == after, 'Guards should skip unmodified scenes'
    previous = canvas.screenshot()
    for control in ('#toggleEdges', '#toggleOrigin', '[data-view="x"]',
                    '[data-view="y"]', '#toggleOrigin', '#toggleEdges'):
        page.locator(control).click()
        page.wait_for_function('start => window.draws > start', arg=after)
        image = canvas.screenshot()
        assert image != previous, control
        previous = image
        _, after = frames()
    # zoomed out, then one patch fitted to the view from the right-click menu
    box = canvas.bounding_box()
    page.mouse.move(box['x'] + box['width'] / 2, box['y'] + box['height'] / 2)
    page.mouse.wheel(0, 400)
    page.wait_for_function('start => window.draws > start', arg=after)
    _, after = frames()
    previous = canvas.screenshot()
    canvas.click(button='right', position=dict(x=box['width'] / 2, y=box['height'] / 2))
    page.get_by_text('Fit this patch to the view').click()
    page.wait_for_function('start => window.draws > start', arg=after)
    assert canvas.screenshot() != previous, 'Fit this patch left the view as it was'
    page.set_viewport_size(dict(width=1450, height=790))
    page.wait_for_function('start => window.draws > start', arg=after)
    frames()
    before, after = frames()
    assert before == after, 'Renderer stayed active after resize'
    page.close()


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--build', required=True, type=Path)
    build = parser.parse_args().build.resolve()
    with tempfile.TemporaryDirectory(prefix='tessera-view-') as tmp:
        work = Path(tmp)
        case = 'sphere_box_snapped'
        shutil.copytree(ROOT / 'tests/regression/cases' / case, work / case,
                        ignore=shutil.ignore_patterns('polyMesh', 'processor*'))
        with server(work, build) as url, sync_playwright() as pw:
            chromium = pw.chromium.launch(args=['--enable-unsafe-swiftshader'])
            try:
                check(chromium.new_context(), url, case)
            finally:
                chromium.close()
    print('Idle rendering, grid lines, axes, camera and resizing passed.')
