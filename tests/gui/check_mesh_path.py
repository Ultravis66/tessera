#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Click through the 3D path choices, review, save and reopen isolated cases."""
import argparse
import json
from pathlib import Path
import shutil
import sys
import tempfile

from playwright.sync_api import expect, sync_playwright
from check_mesh_verdict import ROOT, open_case, server

sys.path.insert(0, str(ROOT / 'tools' / 'schema'))
from foamdict import load  # noqa: E402


def path(page, name):
    return page.get_by_role('radio', name=name, exact=True)


def select(page, name):
    page.locator('#meshPath label').filter(has_text=name).click()
    expect(path(page, name)).to_be_checked()


def method(page, name):
    return page.locator(f'.smethod button[data-k="{name}"]')


def layer_switch(page, key):
    return page.locator(f'span.lbl[title="boundaryLayers / {key}"] + select')


def open_switch(page, key):
    control = layer_switch(page, key)
    groups = control.locator('xpath=ancestor::details')
    for i in range(groups.count()):
        group = groups.nth(i)
        if group.get_attribute('open') is None:
            group.locator(':scope > summary').first.click()
    return control


def check_offset_needs_cut_cells(browser, url, work):
    # Offset layers are offered with Cut cell only. On a snapped mesh they are the constraint planner under another name.
    def saved(name):
        return load(work / name / 'system' / 'meshDict')

    def save(page):
        page.locator('#reviewEdits').click()
        page.get_by_role('button', name='Save to this case', exact=True).click()
        expect(page.locator('#reviewEdits')).to_be_disabled(timeout=20000)

    def shown(page, cut, key):
        expect(path(page, 'Cut cell' if cut else 'Snapped')).to_be_checked()
        expect(method(page, key)).to_have_attribute('aria-pressed', 'true')
        expect(method(page, 'legacy')).to_have_count(0 if cut else 1)
        expect(method(page, 'offsetLayers')).to_have_count(1 if cut else 0)

    # A case with offset layers and no switch: to Snapped, back, Discard, save, reopen, back again.
    name = 'flat_plate_offset_layers'
    before = (work / name / 'system' / 'meshDict').read_bytes()
    assert 'cutCell' not in saved(name)
    page = open_case(browser, url, name)
    shown(page, True, 'offsetLayers')
    for _ in range(2):
        select(page, 'Snapped')
        shown(page, False, 'constraintPlanner')
        expect(page.locator('#reviewEdits')).to_have_text('Review changes (1)')
        select(page, 'Cut cell')
        shown(page, True, 'offsetLayers')
        expect(page.locator('#reviewEdits')).to_be_disabled()
    select(page, 'Snapped')
    page.locator('#discardEdits').click()
    shown(page, True, 'offsetLayers')
    assert (work / name / 'system' / 'meshDict').read_bytes() == before
    select(page, 'Snapped')
    save(page)
    page.close()
    assert saved(name)['boundaryLayers']['boundaryLayerArchitecture'] == 'constraintPlanner'
    page = open_case(browser, url, name)
    shown(page, False, 'constraintPlanner')
    select(page, 'Cut cell')
    method(page, 'offsetLayers').click()
    shown(page, True, 'offsetLayers')
    page.close()

    # A dictionary written by hand with offset layers on a snapped mesh opens unchanged and says what they are.
    name = 'offset_layers_on_snapped_walls'
    before = (work / name / 'system' / 'meshDict').read_bytes()
    page = open_case(browser, url, name)
    expect(path(page, 'Snapped')).to_be_checked()
    expect(method(page, 'offsetLayers')).to_have_count(0)
    expect(page.locator('.smethod .cards')).to_contain_text('makes them with the Constraint planner')
    expect(page.locator('#reviewEdits')).to_be_disabled()
    method(page, 'constraintPlanner').click()
    shown(page, False, 'constraintPlanner')
    page.locator('#discardEdits').click()
    select(page, 'Cut cell')
    shown(page, True, 'offsetLayers')
    page.locator('#discardEdits').click()
    page.close()
    assert (work / name / 'system' / 'meshDict').read_bytes() == before


def check_recovery(browser, url):
    page = open_case(browser, url, 'elbow_90degree')
    page.locator('button[data-tab="settings"]').click()
    choice = page.locator('#sheetRecovery')
    expect(choice).to_have_value('off')
    expect(layer_switch(page, 'compareSheetRecovery')).to_be_disabled()
    expect(page.locator('#sheetRecoveryHint')).to_contain_text('under 200,000 cells')
    choice.select_option('height')
    expect(layer_switch(page, 'preRefBLAutoRepair')).to_have_value('true')
    expect(layer_switch(page, 'compareSheetRecovery')).to_have_value('true')
    expect(layer_switch(page, 'heightFirstQualityRepair')).to_have_value('true')
    expect(page.locator('span.lbl[title="boundaryLayers / heightFirstSeedScale"] + input')).to_be_enabled()
    choice.select_option('off')
    expect(page.locator('span.lbl[title="boundaryLayers / heightFirstSeedScale"] + input')).to_be_disabled()
    expect(page.locator('#reviewEdits')).to_be_disabled()
    expect(layer_switch(page, 'cfmitchV10KCrossPatchLayerSync')).to_have_count(0)

    # Enabling a cap experiment must not activate further topology changes.
    page.locator('button[data-tab="experimental"]').click()
    reduced, vertices = 'useHardBLBLReducedCells', 'useHardBLBLCapVertexInsertion'
    expect(layer_switch(page, reduced)).to_be_disabled()
    expect(layer_switch(page, vertices)).to_be_disabled()
    open_switch(page, 'useHardBLBLCapCells').select_option('true')
    expect(layer_switch(page, reduced)).to_be_enabled()
    expect(layer_switch(page, vertices)).to_be_disabled()
    open_switch(page, reduced).select_option('true')
    expect(layer_switch(page, vertices)).to_be_enabled()
    expect(layer_switch(page, vertices)).to_have_value('')
    open_switch(page, 'cfmitchV52bApplyFrontCaps').select_option('true')
    expect(layer_switch(page, 'cfmitchV52aFrontCensus')).to_be_disabled()
    expect(layer_switch(page, 'cfmitchV52aFrontCensus')).to_have_value('true')
    expect(layer_switch(page, 'repairLayerRows')).to_have_value('false')
    page.locator('button[data-tab="settings"]').click()
    page.locator('#discardEdits').click()

    # A new census must not silently activate the historical committed row pass.
    census = 'cfmitchV52aFrontCensus'
    open_switch(page, census).select_option('true')
    expect(layer_switch(page, 'repairLayerRows')).to_have_value('false')
    open_switch(page, census).select_option('')
    expect(page.locator('#reviewEdits')).to_be_disabled()
    open_switch(page, census).select_option('true')
    page.locator('button[data-tab="settings"]').click()
    choice.select_option('height')
    page.locator('#reviewEdits').click()
    page.get_by_role('button', name='Save to this case', exact=True).click()
    expect(page.locator('#reviewEdits')).to_be_disabled(timeout=20000)
    page.close()
    page = open_case(browser, url, 'elbow_90degree')
    expect(page.locator('#sheetRecovery')).to_have_value('height')
    expect(layer_switch(page, 'compareSheetRecovery')).to_have_value('true')
    expect(layer_switch(page, census)).to_have_value('true')
    expect(layer_switch(page, 'repairLayerRows')).to_have_value('false')
    page.close()

    # Rotor37 opts into the census and historically inherited the row repair.
    page = open_case(browser, url, 'rotor37_coarse')
    expect(page.locator('#sheetRecovery')).to_have_value('auto')
    expect(page.locator('#sheetRecoveryHint')).to_contain_text('Direct recovery')
    expect(layer_switch(page, 'compareSheetRecovery')).to_have_value('')
    page.locator('button[data-tab="settings"]').click()
    page.locator('#sheetRecovery').select_option('height')
    expect(layer_switch(page, 'compareSheetRecovery')).to_have_value('true')
    page.locator('#sheetRecovery').select_option('auto')
    expect(layer_switch(page, 'compareSheetRecovery')).to_have_value('')
    expect(layer_switch(page, 'cfmitchV10KCrossPatchLayerSync')).to_have_value('true')
    expect(layer_switch(page, 'useHardBLBLCapVertexInsertion')).to_be_enabled()
    expect(layer_switch(page, 'useHardBLBLCapVertexInsertion')).to_have_value('true')
    expect(layer_switch(page, 'repairLayerRows')).to_have_value('')
    expect(layer_switch(page, 'repairLayerRows').locator('option:checked')).to_have_text('default (true)')
    expect(page.locator('#reviewEdits')).to_be_disabled()
    page.close()


def check_sheet_report(browser, url, work):
    # A saved standard mesh can be followed by an unsuccessful trial. On
    # reload both the tick and comparison label must refer to the earlier pass.
    name = 'elbow_90degree'
    summary = dict(keptPass=1, sheetRecoveryStandardPass=1, sheetRecoveryComparison='rejected',
                   passes=[{'pass': i, 'kept': i == 1, 'cells': 256,
                            'quality': dict(complete=True, validityErrors=0, maxSkew=2.5,
                                            aboveTarget=0, faceTets=failures)}
                           for i, failures in enumerate([8, 2, 5])])
    (work / name / 'run_summary.json').write_text(json.dumps(summary))
    page = open_case(browser, url, name)
    page.locator('button[data-tab="quality"]').click()
    expect(page.locator('#sheetRecoveryResult')).to_contain_text('Kept standard pass 1')
    expect(page.locator('#qualityBody tr.kept td').first).to_contain_text('1 ✓')
    page.close()

    summary.update(sheetRecoveryComparison='wall check unavailable')
    (work / name / 'run_summary.json').write_text(json.dumps(summary))
    page = open_case(browser, url, name)
    page.locator('button[data-tab="quality"]').click()
    expect(page.locator('#sheetRecoveryResult')).to_contain_text('requires wall measurements')
    page.close()


def check_shared_edge_report(browser, url, work):
    # Use a retained pass followed by a rejected trial with different counts.
    name = 'elbow_90degree'
    previous = dict(volumeSites=3, volumeTrials=7, volumeRepairs=1, volumeCells=8,
                    volumeFaces=2, sharedStrips=1)
    repaired = dict(previous, sharedCandidates=2, sharedTrials=7, sharedFanTrials=3,
                    sharedFanRepairs=1, sharedRepairedFaces=2, sharedWorkers=4,
                    sharedRejectSurface=5, sharedRejectCells=1)

    def show(kept):
        summary = dict(keptPass=0, acceptance=dict(faceTets=2, affectedCells=3),
                       passes=[{'pass': i, 'kept': i == 0, 'cells': 256,
                                'quality': dict(complete=True, validityErrors=0, maxSkew=2.5,
                                                aboveTarget=0, faceTets=2+i, reconstruction=result)}
                               for i, result in enumerate((kept, repaired))])
        (work / name / 'run_summary.json').write_text(json.dumps(summary))
        page = open_case(browser, url, name)
        page.locator('button[data-tab="quality"]').click()
        expect(page.locator('#qualityBody')).to_contain_text('Written mesh')
        return page

    page = show(previous)
    expect(page.locator("#variableFrontRepair")).to_have_count(0)
    expect(page.locator('#volumeRepair')).to_contain_text('Shared strips · 1')
    expect(page.locator('#sharedEdgeRepair')).to_have_count(0)
    expect(page.locator('#connectedEdgeRepair')).to_have_count(0)
    page.close()

    page = show(dict(repaired, sharedStrips=0, sharedFanRepairs=0, sharedRepairedFaces=0,
                     sharedStaggeredCandidates=2, sharedStaggered=0,
                     sharedRejectCells=2, volumeRepairs=0, volumeCells=0, volumeFaces=0))
    row = page.locator('#sharedEdgeRepair')
    expect(row).to_be_visible()
    expect(row).to_contain_text('2 eligible pairs. Accepted 0 of 7 trials. Locally cleared faces · 0')
    expect(page.locator('#sharedEdgeDetails')).to_contain_text(
        'Trials with split caps · 3 (0 accepted). Rejected on surface or layout · 5. '
        'Other rejections · 2. Peak threads · 4. Pairs with staggered rows · 0 of 2 accepted.')
    page.close()

    page = show(repaired)
    expect(page.locator('#volumeRepair')).not_to_contain_text('Shared strips')
    expect(page.locator('#volumeRepair')).to_contain_text('including shared edges. Single-column sites · 3')
    expect(page.locator('#sharedEdgeRepair')).to_contain_text('Accepted 1 of 7 trials. Locally cleared faces · 2')
    expect(page.locator('#sharedEdgeDetails')).to_contain_text('Trials with split caps · 3 (1 accepted)')
    expect(page.locator('#sharedEdgeDetails')).not_to_contain_text('Pairs with staggered rows')
    page.close()

    page = show(dict(repaired, sharedStaggeredCandidates=0, sharedStaggered=0, chainCandidates=0))
    expect(page.locator('#sharedEdgeDetails')).not_to_contain_text('Pairs with staggered rows')
    expect(page.locator('#connectedEdgeRepair')).to_have_count(0)
    page.close()

    page = show(dict(repaired, sharedStaggeredCandidates=2, sharedStaggered=1))
    expect(page.locator('#sharedEdgeDetails')).to_contain_text('Pairs with staggered rows · 1 of 2 accepted.')
    page.close()

    # The volume totals already include the pair and chain trials.
    chains = dict(chainCandidates=3, chainTrials=6, chainRepairs=1, chainRepairedFaces=4,
                  chainStaggered=1, chainRejectSurface=2, chainRejectCells=3, chainWorkers=5)
    page = show(dict(repaired, **chains, volumeTrials=13, volumeRepairs=2, volumeCells=20, volumeFaces=6))
    expect(page.locator('#volumeRepair')).to_contain_text('Accepted 2 of 13 trials')
    expect(page.locator('#sharedEdgeRepair')).to_contain_text('Accepted 1 of 7 trials')
    expect(page.locator('#connectedEdgeRepair')).to_contain_text(
        '3 candidate chains. Accepted 1 of 6 trials. Locally cleared faces · 4')
    details = page.locator('#connectedEdgeDetails')
    expect(details).to_be_visible()
    expect(details).to_contain_text(
        'Each chain spans three wall columns and two shared edges. Accepted chains with staggered rows · 1. '
        'Rejected on surface or layout · 2. Other rejections · 3. Peak threads · 5.')
    page.close()

    fronts = dict(frontCandidates=2, frontMaxColumns=7, frontSurfaceFits=1, frontRepairs=1,
                  frontTrials=10, frontColumns=7, frontRepairedFaces=6, frontWorkers=32,
                  frontDoubleTrials=4, frontDoubleRepairs=1, frontRejectSurface=5,
                  frontRejectCells=4, volumeSites=0, volumeTrials=10, volumeRepairs=1,
                  volumeCells=27, volumeFaces=6)
    page = show(fronts)
    expect(page.locator('#volumeRepair')).to_contain_text('Accepted 1 of 10 trials')
    expect(page.locator('#variableFrontRepair')).to_contain_text(
        '2 groups. Longest group · 7 columns. Groups with a surface fit · 1. '
        'Accepted 1 of 10 trials. Rebuilt columns · 7. Locally cleared faces · 6.')
    expect(page.locator('#variableFrontDetails')).to_contain_text(
        'Trials with two points on one edge · 4 (1 accepted). Rejected on surface or layout · 5. '
        'Other rejections · 4. Peak threads · 32.')
    page.close()
    page = show(dict(fronts, frontRepairs=0, frontRepairedFaces=0, frontColumns=0,
                     frontDoubleRepairs=0, frontRejectCells=5, volumeRepairs=0,
                     volumeCells=0, volumeFaces=0))
    expect(page.locator('#variableFrontRepair')).to_contain_text(
        'Groups with a surface fit · 1. Accepted 0 of 10 trials. Rebuilt columns · 0.')
    expect(page.locator('#connectedEdgeRepair')).to_have_count(0)
    page.close()

    # A chain may be the only attempt, even when no repair was accepted.
    page = show(dict(chains, chainRepairs=0, chainRepairedFaces=0, chainStaggered=0, chainRejectCells=4,
                     volumeSites=0, volumeTrials=6, volumeRepairs=0, volumeCells=0, volumeFaces=0,
                     volumeRejectedSurface=2, volumeRejectedFaceTet=4))
    expect(page.locator('#volumeRepair')).to_contain_text('Accepted 0 of 6 trials')
    page.locator('#repairBreakdown > summary').click()
    expect(page.locator('#volumeReasons')).to_contain_text('face decomposition 4')
    expect(page.locator('#sharedEdgeRepair')).to_have_count(0)
    expect(page.locator('#connectedEdgeRepair')).to_contain_text('Accepted 0 of 6 trials')
    expect(page.locator('#connectedEdgeDetails')).to_contain_text('Other rejections · 4')
    page.close()

    page = show(dict(chainCandidates=1, chainTrials=0))
    expect(page.locator('#connectedEdgeRepair')).to_contain_text('1 candidate chain. No trials ran.')
    expect(page.locator('#connectedEdgeDetails')).to_be_visible()
    page.close()


def check(browser, url, work):
    native = work / 'naca0012_blunt_offset_layers' / 'system' / 'meshDict'
    contents = native.read_bytes()
    page = open_case(browser, url, 'naca0012_blunt_offset_layers')
    errors = []
    page.on('pageerror', lambda exc: errors.append(str(exc)))
    expect(path(page, 'Cut cell')).to_be_checked()
    expect(method(page, 'offsetLayers')).to_have_attribute('aria-pressed', 'true')
    expect(method(page, 'legacy')).to_have_count(0)
    expect(page.locator('#sheetRecovery')).to_have_count(0)
    expect(layer_switch(page, 'preserveFirstLayer')).to_have_count(1)
    expect(layer_switch(page, 'repairLayerRows')).to_have_count(0)
    expect(layer_switch(page, 'useHardBLBLCapCells')).to_have_count(0)
    expect(page.locator('span.lbl[title="cutCell / optimiseVolume"] + select')).to_have_count(0)
    page.locator('button[data-tab="settings"]').click()
    allowance = page.locator('span.lbl[title="cutCell / allowIsolatedWallOffsets"] + select')
    narrow = page.locator('span.lbl[title="protectNarrowPatches"] + select')
    ragged = page.locator('span.lbl[title="joinRaggedPatches"] + select')
    expect(narrow).to_have_count(0)
    expect(ragged).to_have_count(0)
    expect(layer_switch(page, 'layerFallback')).to_have_count(1)
    expect(allowance).to_have_count(1)
    expect(allowance).not_to_have_value('true')
    page.locator('#checkGeometry').click()
    expect(page.locator('#geometryFindings')).to_contain_text('triangles sampled', timeout=15000)
    page.locator('#modalButtons button').first.click()
    groups = allowance.locator('xpath=ancestor::details')
    for i in range(groups.count()):
        group = groups.nth(i)
        if group.get_attribute('open') is None:
            group.locator(':scope > summary').first.click()
    allowance.select_option('true')
    expect(page.locator('#reviewEdits')).to_have_text('Review changes (1)')
    page.locator('#discardEdits').click()
    expect(allowance).not_to_have_value('true')
    open_switch(page, 'preserveFirstLayer').select_option('true')
    expect(page.locator('#reviewEdits')).to_have_text('Review changes (1)')
    page.locator('#discardEdits').click()
    expect(page.locator('.smethod .layerCompatibility')).to_contain_text('Original Legacy requires a snapped surface')
    expect(page.locator('#reviewEdits')).to_be_disabled()
    # Offset layers are not on the other path, which has the settings of a snapped mesh and of its layers.
    select(page, 'Snapped')
    expect(method(page, 'constraintPlanner')).to_have_attribute('aria-pressed', 'true')
    expect(method(page, 'offsetLayers')).to_have_count(0)
    expect(page.locator('#reviewEdits')).to_have_text('Review changes (1)')
    expect(allowance).to_have_count(0)
    expect(layer_switch(page, 'layerFallback')).to_have_count(0)
    expect(narrow).to_have_count(1)
    expect(ragged).to_have_count(1)
    expect(page.locator('#checkGeometry')).to_be_visible()
    expect(layer_switch(page, 'preserveFirstLayer')).to_have_count(0)
    expect(page.locator('#sheetRecovery')).to_have_count(1)
    expect(page.locator('.smethod .layerCompatibility')).to_contain_text('Offset layers require Cut cell')
    method(page, 'legacyEnhanced').click()
    expect(path(page, 'Snapped')).to_be_checked()
    expect(allowance).to_have_count(0)
    expect(narrow).to_have_count(1)
    expect(ragged).to_have_count(1)
    expect(layer_switch(page, 'preserveFirstLayer')).to_have_count(0)
    expect(page.locator('#sheetRecovery')).to_have_count(1)
    select(page, 'Cut cell')
    method(page, 'offsetLayers').click()
    page.locator('#discardEdits').click()
    expect(page.locator('#reviewEdits')).to_be_disabled()
    method(page, 'constraintPlanner').click()
    expect(page.locator('#sheetRecovery')).to_have_count(1)
    expect(layer_switch(page, 'cfmitchV10KCrossPatchLayerSync')).to_have_count(1)
    expect(page.locator('span.lbl[title="cutCell / optimiseVolume"] + select option:checked')).to_have_text('default (true)')
    expect(path(page, 'Cut cell')).to_be_checked()
    expect(page.locator('#reviewEdits')).to_have_text('Review changes (2)')
    page.locator('#discardEdits').click()
    expect(method(page, 'offsetLayers')).to_have_attribute('aria-pressed', 'true')
    assert native.read_bytes() == contents
    page.locator('#runMesher').select_option('cartesian2DMesh')
    expect(page.locator('#meshPath')).to_be_hidden()
    page.locator('#runMesher').select_option('cartesianMesh')
    expect(path(page, 'Cut cell')).to_be_checked()
    page.close()

    page = open_case(browser, url, 'singleOrifice_legacy')
    expect(path(page, 'Snapped')).to_be_checked()
    select(page, 'Cut cell')
    expect(method(page, 'legacyEnhanced')).to_have_attribute('aria-pressed', 'true')
    expect(method(page, 'legacy')).to_have_count(0)
    page.locator('#discardEdits').click()
    expect(path(page, 'Snapped')).to_be_checked()
    expect(method(page, 'legacy')).to_have_attribute('aria-pressed', 'true')
    expect(page.locator('#sheetRecovery')).to_have_count(0)
    page.close()

    case = 'sphere_box_snapped'
    page = open_case(browser, url, case)
    page.set_viewport_size({'width': 1280, 'height': 800})
    expect(path(page, 'Snapped')).to_be_checked()
    page.locator('#meshPath input:checked').press('ArrowLeft')
    expect(path(page, 'Cut cell')).to_be_checked()
    page.locator('#reviewEdits').click()
    page.get_by_role('button', name='Save to this case', exact=True).click()
    expect(page.locator('#reviewEdits')).to_be_disabled(timeout=20000)
    page.close()
    page = open_case(browser, url, case)
    expect(path(page, 'Cut cell')).to_be_checked()
    expect(page.locator('#reviewEdits')).to_be_disabled()
    select(page, 'Snapped')
    page.locator('#reviewEdits').click()
    page.locator('#newName').fill('roundtrip')
    page.get_by_role('button', name='Create new case', exact=True).click()
    expect(page.locator('#caseInput')).to_have_value('roundtrip', timeout=30000)
    expect(path(page, 'Snapped')).to_be_checked()
    page.close()
    page = open_case(browser, url, case)
    expect(path(page, 'Cut cell')).to_be_checked()
    page.close()
    assert not errors, errors

    page = open_case(browser, url, 'naca0012_sharp_taper')
    page.locator('#checkGeometry').click()
    findings = page.locator('#geometryFindings')
    expect(findings).to_contain_text('excluded thickness', timeout=15000)
    expect(findings).not_to_contain_text('side1 / side2')
    page.close()


if __name__ == '__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--build', required=True, type=Path)
    build = args.parse_args().build.resolve()
    with tempfile.TemporaryDirectory(prefix='tessera-path-') as tmp:
        work = Path(tmp)
        for name in ('flat_plate_offset_layers', 'offset_layers_on_snapped_walls', 'singleOrifice_legacy', 'naca0012_blunt_offset_layers', 'naca0012_sharp_taper', 'sphere_box_snapped',
                     'elbow_90degree', 'rotor37_coarse'):
            shutil.copytree(ROOT / 'tests/regression/cases' / name, work / name,
                            ignore=shutil.ignore_patterns('polyMesh', 'processor*'))
        with server(work, build) as url, sync_playwright() as pw:
            browser = pw.chromium.launch(args=['--enable-unsafe-swiftshader'])
            try:
                check_offset_needs_cut_cells(browser, url, work)
                check(browser, url, work)
                check_recovery(browser, url)
                check_sheet_report(browser, url, work)
                check_shared_edge_report(browser, url, work)
            finally:
                browser.close()
    print('Mesh path, offset layers with cut cells only, compatible layer methods, recovery controls, shared-edge and variable-length reports, discard, save and new case passed.')
