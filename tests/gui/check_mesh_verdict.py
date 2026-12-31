#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Smoke test the real Run mesher, Quality and Simulation controls.

Run with Playwright for Python and Chromium installed. Uses small, temporary
cases and its own GUI server. Never opens or restarts a running user session.
"""
import argparse
from contextlib import contextmanager
import json
import os
from pathlib import Path
import re
import runpy
import shutil
import socket
import subprocess
import sys
import tempfile
import time

from playwright.sync_api import expect, sync_playwright

ROOT = Path(__file__).resolve().parents[2]
DISPLACED = 'sBendOctree_displaced'
SEALED = 'sBendOctree_sealed'
OFF_SHAPE = 'sBendOctree_off_shape'


@contextmanager
def server(work, build):
    with socket.socket() as sock:
        sock.bind(('127.0.0.1', 0))
        port = sock.getsockname()[1]
    command = [sys.executable, str(ROOT / 'gui/server.py'), '--port', str(port),
               '--work-root', str(work)]
    with (work / 'server.log').open('w') as log:
        proc = subprocess.Popen(command, cwd=ROOT, env=dict(os.environ, MESHER_BUILD=str(build)),
                                stdout=log, stderr=subprocess.STDOUT)
        try:
            for _ in range(150):
                if proc.poll() is not None:
                    raise RuntimeError((work / 'server.log').read_text()[-1600:])
                try:
                    with socket.create_connection(('127.0.0.1', port), timeout=0.2):
                        break
                except OSError:
                    time.sleep(0.1)
            else:
                raise TimeoutError('Test GUI did not start')
            yield 'http://127.0.0.1:%d/' % port
        finally:
            proc.terminate()
            proc.wait(timeout=15)


def open_case(browser, url, name):
    page = browser.new_page()
    page.set_viewport_size({'width': 1880, 'height': 1040})
    page.goto(url, wait_until='domcontentloaded')
    page.locator('#caseInput').fill(name)
    page.locator('#caseInput').press('Enter')
    expect(page.locator('#runMesh')).to_be_enabled(timeout=60000)
    return page


def generate(browser, url, case, build, extended):
    page = open_case(browser, url, case.name)
    if page.locator('#runBuild').is_visible():
        page.locator('#runBuild').select_option(value=str(build))
    threads = page.locator('#runThreads')
    if hasattr(os, 'sched_getaffinity'):
        expect(threads).to_have_value(str(len(os.sched_getaffinity(0))))
    cut = ('blade_on_hub_seam', 'propeller_offset_layers', 'layer_fallback_acute_notch',
           'box_fans_in_blocks', 'cube_rotated_offset_layers', 'naca0012_wing_tip_offset_layers',
           'round_rim_72_sides_fans_in_blocks', 'round_rim_360_sides_fans_in_blocks',
           'needle_in_symmetry_plane',
           'blade_through_side_plane', 'bar_leaning_through_curved_boundary', 'bar_leaning_thick_layers',
           'blade_on_floor_sheet_layers_cut_cells', 'prism_12_sides_fans_in_blocks',
           'hexagonal_prism_fans_in_blocks', 'blade_leaning_sharp_corner', 'spheres_packed_in_box')
    path = 'Cut cell' if case.name in cut else 'Snapped'
    expect(page.get_by_role('radio', name=path, exact=True)).to_be_checked()
    if case.name in ('asmoOctree', 'layer_fallback_acute_notch', 'box_fans_in_blocks',
                      'bunnyOctree', 'intakePortOctree', 'cube_rotated_offset_layers',
                      'round_rim_72_sides_fans_in_blocks', 'round_rim_360_sides_fans_in_blocks',
                      'layer_rows_cube_snapped', 'naca0012_wing_tip_offset_layers',
                      'needle_in_symmetry_plane', 'blade_through_side_plane', 'sBendOctree',
                      'bar_leaning_through_curved_boundary', 'bar_leaning_thick_layers',
                      'blade_on_floor_sheet_layers_cut_cells', 'prism_12_sides_fans_in_blocks',
                      'hexagonal_prism_fans_in_blocks', 'blade_leaning_sharp_corner', 'spheres_packed_in_box'):
        # Compare to the deterministic, single-threaded regression fixture.
        threads.fill('1')
    expect(page.locator('#extendedCheck')).to_be_checked()
    if not extended:
        page.locator('#extendedCheck').uncheck()
    page.locator('#runMesh').click()
    confirm = page.get_by_role('button', name='Run anyway', exact=True)
    for _ in range(1500):
        if confirm.is_visible():
            confirm.click()
        if (case / 'STATUS').exists() and not (case / '.checking').exists():
            break
        page.wait_for_timeout(200)
    else:
        raise TimeoutError(case.name)
    summary = json.loads((case / 'run_summary.json').read_text())
    final = summary['acceptance']
    assert summary['checkMesh']['regular']['ok']
    assert (case / 'log.checkMesh.all').exists() == extended
    assert (case / 'log.meshFaceTets').exists()
    assert not summary.get('snappedWallDamagedFaces')
    assert final['verdict'] == summary['status'] == 'PASS', summary
    expect(page.locator('#statusChip')).to_have_text('PASS', timeout=45000)
    if final['faceTets']:
        groups = summary['failureGroups']
        assert groups['failed'] == final['faceTets'] == groups['internalOnly'] + groups['boundaryOnly'] + groups['mixed']
    expect(page.locator('#nextStep')).to_be_visible()
    page.get_by_text('Quality', exact=True).first.click()
    expect(page.locator('#qualityBody')).to_contain_text('Written mesh')
    if final['faceTets']:
        expect(page.locator('#failureGroups')).to_contain_text('Failed faces by shared cell')
        expect(page.locator('#verdict')).to_contain_text('tetrahedron check')
    kept = next(p for p in summary['passes'] if p.get('kept'))['quality']
    topo = kept['reconstruction']
    if topo.get('refillTrials'):
        assert 0 <= topo['refills'] <= topo['refillTrials']
        assert topo['refillCells'] >= 2 * topo['refills']
        text = 'replacement cells' if topo['refills'] else 'No partition met all the repair checks'
        expect(page.locator('#cavityRefill')).to_contain_text(text)
    if topo.get('multiTrials'):
        assert 0 < topo['multiTrials'] <= min(48000, topo['refillTrials'])
        assert topo['multiParents'] >= 3 * topo['multiRefills']
        assert topo['multiParents'] <= topo['multiCells'] <= topo['refillCells']
        assert topo['multiRefills'] <= topo['multiFaces'] <= topo['refillFaces']
        section = page.locator('#expandedCavities')
        expect(section).to_contain_text('at least three neighbouring cells')
        if topo['multiRefills']:
            expect(section).to_contain_text('Replaced %d original cells' % topo['multiParents'])
        else:
            expect(section).to_contain_text('No larger cavity passed all the checks')
    else:
        expect(page.locator('#expandedCavities')).to_have_count(0)
    constrained = page.locator('#constrainedRepair')
    if topo.get('clearanceSites'):
        assert topo['clearanceTargets'] + topo['wallTargetsMissed'] <= topo['clearanceSites']
        assert 0 <= topo['coupledFits'] <= topo['coupledPoints']
        assert 0 <= topo['wallSplits'] <= topo['clearanceSites']
        expect(constrained).to_contain_text('Layer and surface repair')
        expect(constrained).to_contain_text('Accepted %s interior' % format(topo['coupledFits'], ','))
        expect(constrained).to_contain_text('Subdivided %s wall' % format(topo['wallSplits'], ','))
    else:
        expect(constrained).to_have_count(0)
    if summary.get('conformedSurfaceEdges'):
        expect(page.locator('#surfaceEdges')).to_contain_text(
            'Split {:,} input edge'.format(summary['conformedSurfaceEdges']))
    else:
        expect(page.locator('#surfaceEdges')).to_have_count(0)
    if summary.get('seamPointsBetweenPatches'):
        expect(page.locator('#patchSeams')).to_contain_text('{:,} point'.format(int(summary['seamPointsBetweenPatches'])))
    else:
        expect(page.locator('#patchSeams')).to_have_count(0)
    if topo.get('surfaceSites'):
        assert 0 <= topo['surfaceRepairs'] <= min(topo['surfaceTrials'], topo['jointWalls'])
        expect(page.locator('#curvedWalls')).to_contain_text('Accepted {:,} of {:,}'.format(
            topo['surfaceRepairs'], topo['surfaceTrials']))
    else:
        expect(page.locator('#curvedWalls')).to_have_count(0)
    if topo.get('rowTrials'):
        assert 0 <= topo['regrownRows'] <= min(topo['rowTrials'], topo['rowPoints'])
        expect(page.locator('#firstRows')).to_contain_text('Accepted {:,} of {:,} trials'.format(
            topo['regrownRows'], topo['rowTrials']))
    else:
        expect(page.locator('#firstRows')).to_have_count(0)
    for kind in ('regional', 'hybrid'):
        section = page.locator('#' + kind + 'Repair')
        trials = topo.get(kind + 'Trials', 0)
        if trials:
            accepted = topo[kind + 'Repairs']
            assert 0 <= accepted <= trials
            assert topo[kind + 'Faces'] >= accepted
            if kind == 'regional':
                assert topo['regionalBands'] >= 4 * accepted
            else:
                assert topo['hybridPyramids'] + topo['hybridTets'] >= accepted
            expect(section).to_contain_text('Accepted {:,} of {:,} trials'.format(accepted, trials))
        else:
            expect(section).to_have_count(0)
    joint = page.locator('#jointRepair')
    if topo.get('jointTrials'):
        assert 0 <= topo['jointMovedRepairs'] <= topo['jointRepairs'] <= topo['jointTrials']
        assert 0 <= topo['jointMovedWalls'] <= min(topo['jointWalls'], topo['jointMovedRepairs'])
        assert topo['jointRepairs'] <= topo['jointWalls'] + topo['jointInterfaces'] <= 2 * topo['jointRepairs']
        assert topo['jointPoints'] >= topo['jointMovedRepairs']
        expect(joint).to_contain_text('Accepted {:,} of {:,} trials'.format(
            topo['jointRepairs'], topo['jointTrials']))
        if topo['jointRepairs']:
            expect(joint).to_contain_text('Subdivided {:,} wall'.format(topo['jointWalls']))
        else:
            expect(joint).to_contain_text('No trial met all the local checks')
    else:
        expect(joint).to_have_count(0)
    offsets = page.locator('#deepWallOffsets')
    if topo.get('deepWallOffsets'):
        expect(offsets).to_contain_text('On {:,} unresolved'.format(topo['deepWallOffsets']))
    else:
        expect(offsets).to_have_count(0)
    if summary.get('validityGateInteriorFits'):
        expect(page.locator('#gateRefit')).to_contain_text('boundary points fixed')
    difference = page.locator('#writtenFaceChange')
    if kept.get('faceTets') is not None and kept['faceTets'] != final['faceTets']:
        expect(difference).to_contain_text('The written mesh has {:,}'.format(final['faceTets']))
    else:
        expect(difference).to_have_count(0)
    expect(page.locator('#boundaryEdges')).to_contain_text('Boundary edges with defects')
    expect(page.locator('#boundaryPoints')).to_contain_text('Pinched boundary points 0 of')
    assert final['boundaryPoints']['defects'] == final['boundaryPoints']['atBadEdges'] == 0
    assert (case / 'boundaryPointFailures.csv').read_text().splitlines() == ['point,x,y,z,rings']
    if topo.get('irregularStarts'):
        repair = page.locator('#irregularRepairs')
        expect(repair).to_contain_text('Irregular regions')
        expect(repair).to_contain_text('Rebuilt %d panels' % topo['irregularPanels'])
        assert topo['irregularSeconds'] > 0
        assert topo['irregularStarts'] >= kept['faceTets']
        assert 0 <= topo['balancedPanels'] <= topo['irregularPanels']
        assert topo['maxSpacingRatio'] <= 2.500001
        if topo['thickenedFaces']:
            expect(repair).to_contain_text('Local layer resolution decreased')
    else:
        expect(page.locator('#irregularRepairs')).to_have_count(0)
    if case.name == 'layer_fallback_acute_notch':
        # A non-manifold edge and redundant points are distinct repairs.
        # Verify the final native count: a note on the PASS.
        assert topo['straightRepairs'] > 0 and topo['straightPoints'] >= topo['straightRepairs']
        assert 0 < final['faceTets'] < 35 and final['verdict'] == 'PASS'
        assert 'were distributed before straight-edge repair' in (case / 'log.cartesianMesh').read_text()
        expect(page.locator('#straightEdges')).to_contain_text('on straight edges')
        edges = final['boundaryEdges']
        assert edges['shared'] == edges['defects'] == 0 and topo['separatedEdges'] == 1, (edges, topo)
        assert len((case / 'boundaryEdgeFailures.csv').read_text().splitlines()) == 1
        expect(page.locator('#seamRepairs')).to_contain_text('Separated 1')
        expect(page.get_by_role('button', name='View first edge')).to_have_count(0)
        assert topo['columnRepairs'] and topo['columnCells'] >= 4 * topo['columnRepairs']
        expect(page.locator('#columnRepair')).to_contain_text('Neighbouring columns')
    elif case.name == 'blade_on_floor_sheet_layers_cut_cells':
        assert summary['conformedSurfaceEdges'] == 2
        assert final['verdict'] == 'PASS' and final['faceTets'] == 0, final
        assert not summary['wallDamagedFaces']
    elif case.name == 'prism_12_sides_fans_in_blocks':
        # Row repair can turn a useful intermediate pass into a tie.
        # Follow the changed patch once more without losing the saved mesh.
        counts = [p['quality']['faceTets'] for p in summary['passes']]
        if counts[:2] == [7, 7]:
            assert 'failure count tied after patch changes' in (case / 'log.cartesianMesh').read_text()
        assert final['faceTets'] == kept['faceTets'] <= 1, counts
        assert not summary['wallDamagedFaces']
    elif case.name == 'blade_on_hub_seam':
        assert summary['conformedSurfaceEdges'] == 2
        expect(page.locator('#surfaceEdges')).to_contain_text('Split 2 input edges')
        assert final['verdict'] == 'PASS' and final['faceTets'] == 0, final
        assert topo['irregularJoins'] > 0 and topo['thickenedFaces'] > 0, topo
        assert topo['cellJoins'] > 0 and final['faceTets'] < topo['before'], topo
        expect(page.locator('#qualityBody')).to_contain_text('Local reconstruction')
        expect(page.locator('#layerCoverage')).to_contain_text('Full count')
        expect(page.locator('#layerCoverage')).to_contain_text('Median / asked')
        expect(page.locator('#layerCoverage')).to_contain_text('blade')
    elif case.name == 'spheres_packed_in_box':
        # Verify real wall subdivisions with interior movement separately
        # from subdivisions of purely internal faces.
        assert topo['jointMovedWalls'] > 0 and final['faceTets'] <= 57, (topo, final)
        expect(joint).to_contain_text('Wall splits with interior movement')
    elif case.name == 'naca0012_wing_tip_offset_layers':
        # Pair trials consume their allowance here. The separate group
        # budget still has to reach two neighbouring-cell repairs.
        assert 0 < topo['refillTrials'] - topo['multiTrials'] <= 60000, topo
        assert topo['multiRefills'] >= 2 and topo['multiFaces'] >= 2, topo
        assert final['faceTets'] == kept['faceTets'] <= 72, final
        assert topo['regrownRows'] > 0 and topo['rowPoints'] > 0, topo
        if final['faceTets']:
            assert topo['jointInterfaces'] > 0 and topo['jointPoints'] > 0, topo
            assert topo['clearanceTargets'] and topo['coupledPoints'] > topo['coupledFits'] > 0
        assert summary['wallDamagedFaces'] == 0
        expect(page.locator('#expandedCavities')).to_contain_text(
            'resolved %d face failures' % topo['multiFaces'])
    elif case.name == 'blade_leaning_sharp_corner':
        # The lower growth rate permits a graded outer merge in this
        # separate stress test. Count initial decisions across all passes.
        log_text = (case / 'log.cartesianMesh').read_text()
        assert re.search(r'Cut layer clearance: [0-9]+ .*?, [1-9][0-9]* alternative', log_text)
        assert final['faceTets'] <= 26 and not summary['wallDamagedFaces']
    elif case.name == 'hexagonal_prism_fans_in_blocks':
        # The last bad cap activates over thirty neighbour bounds. Keep
        # the written-mesh requirement even if an earlier pass resolves it.
        assert final['verdict'] == 'PASS' and final['faceTets'] == 0, final
        assert not summary['wallDamagedFaces']
    elif case.name == 'bar_leaning_thick_layers':
        # This concave wall previously survived the chord and fan passes.
        assert final['faceTets'] <= 2 and not summary['wallDamagedFaces']
        if final['faceTets'] == 2:
            # The retained pass now repairs a divider. The previous
            # build retained a later pass with a wall-only split.
            assert topo['wallTargetsMissed'] > 0
            assert topo['jointInterfaces'] and topo['jointMovedRepairs'], topo
            assert not topo['wallSplits'] and not topo['jointWalls'], topo
            expect(joint).to_contain_text('Subdivided 0 wall faces and 1 internal face.')
    elif case.name == 'propeller_offset_layers':
        # Old side panels and previously split caps must survive the same
        # 3D repair, after writing and reading the actual mesh back.
        assert 0 < topo['panelStacks'] <= topo['stacks'] <= topo['stackTrials'], topo
        assert topo['sectors'] > topo['stackCells'] > topo['stacks'], topo
        assert final['faceTets'] <= 70, final
        assert topo['stackFaces'] > 0 and topo['stackSeconds'] > 0, topo
        assert topo['neighbourStarts'] == topo['stackStarts'] - topo['stackFaces'], topo
        assert kept['faceTets'] < topo['neighbourStarts'] and topo['optimizedFaces'] > 0
        assert topo['neighbourSeconds'] > 0 and topo['retiledFaces'] > 0
        expect(page.locator('#columnRepair')).to_contain_text('Faces divided')
        assert 0 < topo['restoredColumns'] <= topo['collapsedColumns']
        assert topo['restoredLayers'] >= 2 * topo['restoredColumns']
        assert topo['restoredFaces'] >= topo['restoredColumns'] and topo['restoreSeconds'] > 0
        expect(page.locator('#restoredLayers')).to_contain_text(
            'Recovered %d layer cells' % topo['restoredLayers'])
        assert final['faceTets'] == kept['faceTets'] and summary['wallDamagedFaces'] == 0
        assert topo['balancedPanels'] > 0 and topo['irregularJoins'] > 0
        assert final['faceTets'] < topo['irregularStarts']
        expect(page.locator('#irregularRepairs')).to_contain_text('internal panels')
        rotor = summary['layerReport']['rotor']
        assert rotor['layersMedian'] == 8
        if (build / 'bin/meshLayerWalk').is_file():
            assert rotor['sampled'] == rotor['faces'] > 4000
            expect(page.locator('#layerCoverage')).to_contain_text('faces measured')
        else:
            assert rotor['sampled'] == 4000 < rotor['faces']
            expect(page.locator('#layerCoverage')).to_contain_text('faces sampled')
        expect(page.locator('#qualityBody')).to_contain_text('Layer stack repair')
        expect(page.locator('#qualityBody')).to_contain_text('Rebuilt %d of %d' % (
            topo['stacks'], topo['stackTrials']))
        assert sum(summary['stackRejections'].values()) == topo['stackTrials'] - topo['stacks']
        page.locator('#stackRejections summary').click()
        expect(page.locator('#stackRejections table')).to_contain_text('Wall fit')
    elif case.name in ('box_fans_in_blocks', 'bunnyOctree'):
        # Collinear wall runs need a common subdivision. The snapped
        # surface exercises a free interior fit with a fixed boundary.
        assert final['faceTets'] == kept['faceTets'] == 0, final
        assert final['boundaryEdges']['defects'] == 0 and summary['wallDamagedFaces'] == 0
        assert topo['neighbourStarts'] > 0 and final['verdict'] == 'PASS'
        key = 'retiledFaces' if case.name == 'box_fans_in_blocks' else 'optimizedFaces'
        assert topo[key] > 0, topo
        expect(page.locator('#columnRepair')).to_contain_text('Neighbouring columns')
    elif case.name == 'needle_in_symmetry_plane':
        # The straight run is now repairable before spending any
        # refinement budget or sacrificing layers at the junction.
        assert final['faceTets'] == kept['faceTets'] == 0 and final['verdict'] == 'PASS'
        assert summary['wallDamagedFaces'] == final['boundaryEdges']['defects'] == 0
        assert topo['straightRepairs'] == 1 and topo['straightPoints'] == 3
        assert topo['junctionSites'] == 0
        assert 'one local layer taper' not in (case / 'log.cartesianMesh').read_text()
        assert 'local refinement at' not in (case / 'log.cartesianMesh').read_text()
        expect(page.locator('#junctionTaper')).to_have_count(0)
        expect(page.locator('#straightEdges')).to_contain_text('3 redundant points')
        expect(page.locator('#isolatedRefinement')).to_have_count(0)
    elif case.name == 'blade_through_side_plane':
        assert final['faceTets'] == kept['faceTets'] == 0 and final['verdict'] == 'PASS'
        assert 1 <= topo['junctionSites'] <= 8
        assert summary['wallDamagedFaces'] == final['boundaryEdges']['defects'] == 0
        log_text = (case / 'log.cartesianMesh').read_text()
        assert log_text.count('one local layer taper') == 1
        assert log_text.index('local refinement at') < log_text.index('one local layer taper')
        expect(page.locator('#junctionTaper')).to_contain_text('Layers end locally')
        assert topo['slideFits'] > 0, topo
        expect(page.locator('#irregularRepairs')).to_contain_text(
            '%d additional vertex adjustments' % topo['slideFits'])
    elif case.name == 'bar_leaning_through_curved_boundary':
        # The wider first request reproduced a folded cap here. Check
        # the geometry in the file and that no layers needed a taper.
        assert summary['passes'][0]['quality']['faceTets'] == 1
        assert summary['isolatedRefinementRadius'] == 2
        assert final['faceTets'] == kept['faceTets'] == 0 and final['verdict'] == 'PASS'
        assert summary['wallDamagedFaces'] == final['boundaryEdges']['defects'] == 0
        assert not topo['junctionSites']
        expect(page.locator('#isolatedRefinement')).to_contain_text('2 local cell widths')
    elif case.name == 'sBendOctree':
        # Where a curved wall meets an opening, two wall faces of the first pass used to stand a cell off the
        # surface, and it took finer cells and a second pass. The corner's points go along both walls now.
        assert len(summary['passes']) == 1 and summary['keptPass'] == 0
        assert 'unresolved snapped wall faces' not in (case / 'log.cartesianMesh').read_text()
        expect(page.locator('#isolatedRefinement')).to_have_count(0)
        assert final['faceTets'] == kept['faceTets'] == 0
        assert not final['boundaryEdges']['defects']
        assert topo['planePoints'] > 0, topo
        expect(page.locator('#symmetryRepair')).to_contain_text('along the symmetry plane')
    elif case.name == 'round_rim_72_sides_fans_in_blocks':
        # This divider has two panels. Repartitioning the cavity
        # must leave a usable, closed mesh on disk.
        assert final['verdict'] == 'PASS' and final['faceTets'] == 0, final
        assert topo['refills'] > 0 and topo['refillCells'] > 2 * topo['refills']
        assert topo['refillFaces'] > 0 and summary['wallDamagedFaces'] == 0
    elif case.name == 'round_rim_360_sides_fans_in_blocks':
        assert topo['weldedEdges'] > 0 and final['faceTets'] == 0, topo
        assert final['verdict'] == 'PASS' and not final['boundaryEdges']['defects']
        expect(page.locator('#seamCleanup')).to_contain_text('zero-length edges')
    elif case.name == 'layer_rows_cube_snapped':
        log_text = (case / 'log.cartesianMesh').read_text()
        assert re.search(r'Prism layer clearance: [0-9]+ .*?, [1-9][0-9]* row adjustments', log_text)
        assert final['verdict'] == 'PASS' and final['faceTets'] == 0, final
        # Earlier retries use the slide fit. The retained mesh should
        # only show the adjustments that its own successful pass used.
        assert any(p['quality']['reconstruction']['slideFits'] for p in summary['passes'])
        assert topo['irregularFits'] > 0, topo
        expect(page.locator('#irregularRepairs')).to_contain_text(
            'Adjusted vertices around %d failed faces' % topo['irregularFits'])
        if not (topo['slideFits'] or topo['panelFlips'] or topo['cavityGroups']):
            expect(page.locator('#irregularRepairs')).not_to_contain_text('additional vertex adjustments')
    elif case.name in ('intakePortOctree', 'cube_rotated_offset_layers'):
        # Both paths can recover by refining locally. The rotated cube
        # temporarily gets worse before the wider retry clears the last face.
        counts = [p['quality']['faceTets'] for p in summary['passes']]
        assert final['verdict'] == 'PASS' and final['faceTets'] == kept['faceTets'] == 0, final
        assert sum(bool(p.get('kept')) for p in summary['passes']) == 1
        if counts[0]:
            log_text = (case / 'log.cartesianMesh').read_text()
            assert 'residual face-tet sites' in log_text, counts
            if case.name == 'cube_rotated_offset_layers' and any(
                    a < b for a, b in zip(counts, counts[1:])):
                assert 'wider local refinement' in log_text, counts
    elif case.name == 'asmoOctree':
        assert topo['before'] > 0 and topo['cellJoins'] > 0, topo
        assert final['faceTets'] == 0 and kept['faceTets'] == 0, final
        expect(page.locator('#qualityBody')).to_contain_text('Local reconstruction')
    elif case.name == 'sphere_box_snapped':
        assert not any(topo.values()), topo
        expect(page.locator('#qualityBody')).not_to_contain_text('Local reconstruction')
    if final['faceTets']:
        problem = page.locator('[data-problem="tesseraFaceTets"]')
        problem.check()
        expect(problem).to_be_checked()
    log = page.locator('#logFile')
    if not log.is_visible():
        page.locator('#toggleLog').click()
    log.select_option('log.meshFaceTets')
    expect(page.locator('#logBody')).to_contain_text('Final face tets', timeout=20000)
    page.close()
    print(case.name, final['verdict'], final['faceTets'], 'failed faces')
    return final['verdict']


def ask_for_passes(case, passes=4):
    """meshQuality/faceTetPasses in the temporary copy: off by default, and the mechanism is tested here."""
    f = case / 'system/meshDict'
    text, count = re.subn(r'(\nmeshQuality\s*\{)', r'\g<1>\n    faceTetPasses %d;' % passes, f.read_text())
    assert count <= 1
    f.write_text(text if count else text + '\nmeshQuality\n{\n    faceTetPasses %d;\n}\n' % passes)


def displaced_wall(case, copy):
    """A copy of a finished case whose summary has two displaced wall faces, with the verdict the rule gives it.

    No small case keeps such a wall any more; the rule itself is tested in tests/tools/test_mesh_verdict.py.
    """
    shutil.copytree(case, copy, symlinks=True)
    sys.path.insert(0, str(ROOT / 'tools/summary'))
    import mesh_verdict
    file = copy / 'run_summary.json'
    summary = json.loads(file.read_text())
    assert mesh_verdict.snapped_problem(summary) is None
    summary['snappedWallDamagedFaces'] = 2
    summary['status'] = summary['acceptance']['verdict'] = mesh_verdict.snapped_problem(summary)
    file.write_text(json.dumps(summary, indent=2))
    (copy / 'STATUS').write_text(summary['status'] + '\n')


def off_shape(browser, url, case, copy):
    """REVIEW(shape): the words, the list and the way to a place, on a copy of a finished case with such places in its summary."""
    shutil.copytree(case, copy, symlinks=True)
    file = copy / 'run_summary.json'
    summary = json.loads(file.read_text())
    places = [dict(kind='missing', cells=2.58, metres=0.0644, at=[0.01, 0.02, 0.03], patches=['blk<b>', 'floor'], missing=155, faces=24),
              dict(kind='extra', cells=0.84, metres=0.021, at=[0.02, 0, 0], patches=['body'], missing=0, faces=1)]
    summary['wallShape'] = dict(measured=True, limit=1, limitExtra=0.8, places=14, list=places)
    summary['status'] = summary['acceptance']['verdict'] = 'REVIEW(shape)'
    file.write_text(json.dumps(summary, indent=2))
    (copy / 'STATUS').write_text('REVIEW(shape)\n')
    errors = []
    page = open_case(browser, url, copy.name)
    page.on('pageerror', lambda exc: errors.append(str(exc)))
    expect(page.locator('#statusChip')).to_have_text('REVIEW(shape)')
    page.get_by_text('Quality', exact=True).first.click()
    expect(page.locator('#verdict')).to_contain_text('does not follow the geometry in 14 places')
    rows = page.locator('#wallShape tr[data-fly]')
    expect(rows).to_have_count(2)
    expect(rows.first.locator('td')).to_have_text(['blk<b>, floor', 'wall missing', '2.6', '64.4 mm'])
    page.wait_for_timeout(1500)
    before = page.locator('#viewport > canvas').screenshot()
    rows.first.click()
    page.wait_for_timeout(1500)
    assert page.locator('#viewport > canvas').screenshot() != before, 'the view did not move to the place'
    page.close()
    assert not errors, errors
    print(copy.name, 'held back and listed')


def sealed_gaps(browser, url, case, copy):
    """The Sealed gaps section, the status and the way out, on a copy of a finished case with gaps in its summary."""
    shutil.copytree(case, copy, symlinks=True)
    sys.path.insert(0, str(ROOT / 'tools/summary'))
    import mesh_verdict
    file = copy / 'run_summary.json'
    summary = json.loads(file.read_text())
    assert not mesh_verdict.closed_passages(summary)
    gaps = [dict([('from', 'tip<b>'), ('to', 'casing')], narrowest=0.0003089, widest=0.001397, cells=0.002, area=4.6e-05,
                 through=0.00236, openLength=0.03, passage=True, at=[0.01, 0.02, 0.03])]
    gaps += [dict([('from', 'body'), ('to', 'body')], narrowest=0.001, widest=0.001, cells=0.002, area=1e-5 / i,
                  through=0, openLength=0.01, passage=False, at=[0.01 * i, 0, 0]) for i in range(1, 15)]
    summary.update(sealedGaps=len(gaps), sealedGapArea=0.000567, sealedPassages=1, sealAskedFor=0, sealedGapList=gaps)
    assert mesh_verdict.closed_passages(summary)

    def show(status):
        summary['status'] = summary['acceptance']['verdict'] = status
        file.write_text(json.dumps(summary, indent=2))
        (copy / 'STATUS').write_text(status + '\n')
        page = open_case(browser, url, copy.name)
        page.on('pageerror', lambda exc: errors.append(str(exc)))
        expect(page.locator('#statusChip')).to_have_text(status)
        page.get_by_text('Quality', exact=True).first.click()
        return page

    errors = []
    page = show('REVIEW(sealed-gaps)')
    expect(page.locator('#nextStep')).to_be_hidden()
    expect(page.locator('#verdict')).to_contain_text('closed 1 gap that flow would go through')
    expect(page.locator('#verdict')).to_contain_text('narrowGaps/seal')
    panel = page.locator('#sealedGaps')
    expect(panel).to_have_attribute('open', '')
    expect(panel.locator('summary')).to_have_text('Sealed gaps · 15 places, 1 with flow')
    rows = panel.locator('tr[data-fly]')
    expect(rows).to_have_count(15)
    expect(rows.nth(11)).to_be_visible()
    expect(rows.nth(12)).to_be_hidden()
    expect(rows.first.locator('td')).to_have_text(['tip<b> and casing', '0.309–1.4 mm', '2.36 mm', 'yes'])
    expect(rows.nth(1).locator('td')).to_have_text(['within body', '1 mm', '–', 'no'])
    page.locator('#sealedAll').click()
    expect(rows.nth(14)).to_be_visible()
    expect(page.locator('#sealedAll')).to_have_count(0)
    page.wait_for_timeout(1500)
    before = page.locator('#viewport > canvas').screenshot()
    rows.first.click()
    page.wait_for_timeout(1500)
    assert page.locator('#viewport > canvas').screenshot() != before, 'the view did not move to the gap'
    if os.environ.get('SHOT'):
        page.screenshot(path=os.environ['SHOT'])
    page.close()
    # meant to be closed: a PASS, and the list stays
    summary.update(sealAskedFor=1)
    page = show('PASS')
    expect(page.locator('#nextStep')).to_be_visible()
    expect(page.locator('#sealedGaps')).to_have_attribute('open', '')
    page.close()
    # nothing flows through them: listed, and closed
    summary.update(sealAskedFor=0, sealedPassages=0, sealedGaps=14, sealedGapList=gaps[1:])
    page = show('PASS')
    expect(page.locator('#sealedGaps')).to_contain_text('14 places')
    assert page.locator('#sealedGaps').get_attribute('open') is None
    page.close()
    assert not errors, errors
    print(copy.name, 'held back, listed and released')


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--build', required=True, type=Path)
    args.add_argument('cases', nargs='*', help='only these (default: all); parts can run side by side')
    only = set(args.parse_args().cases)
    build = args.parse_args().build.resolve()
    for program in ('cartesianMesh', 'meshFaceTets'):
        if not (build / 'bin' / program).is_file():
            args.error('Missing '+program+' in '+str(build))
    with tempfile.TemporaryDirectory(prefix='tessera-verdict-') as tmp:
        work = Path(tmp)
        blade, sphere = 'blade_on_hub_seam', 'sphere_box_snapped'
        snapped, propeller = 'asmoOctree', 'propeller_offset_layers'
        notch = 'layer_fallback_acute_notch'
        box, bunny = 'box_fans_in_blocks', 'bunnyOctree'
        retries = ('intakePortOctree', 'cube_rotated_offset_layers',
                   'round_rim_72_sides_fans_in_blocks', 'round_rim_360_sides_fans_in_blocks',
                   'layer_rows_cube_snapped', 'naca0012_wing_tip_offset_layers',
                   'needle_in_symmetry_plane', 'blade_through_side_plane', 'sBendOctree',
                   'bar_leaning_through_curved_boundary', 'bar_leaning_thick_layers',
                   'blade_on_floor_sheet_layers_cut_cells', 'prism_12_sides_fans_in_blocks',
                   'hexagonal_prism_fans_in_blocks', 'blade_leaning_sharp_corner', 'spheres_packed_in_box')
        for name in (blade, sphere, snapped, propeller, notch, box, bunny, *retries):
            source = ROOT / 'tests/regression/cases' / name
            shutil.copytree(source, work / name, ignore=shutil.ignore_patterns('polyMesh', 'processor*'))
        regression = runpy.run_path(str(ROOT / 'tests/regression/run.py'))
        # The notch without finer cells along its thin edge: with them no edge is shared by two parts of its wall
        # any more, and the separation of such an edge would go untested. (The temporary copy only.)
        cfg = work / 'layer_fallback_acute_notch/system/meshDict'
        text, count = re.subn(r'cutCell \{ enabled true; \}', 'cutCell { enabled true; thinPartLevels 0; }', cfg.read_text())
        assert count == 1
        cfg.write_text(text)
        # Exercise construction with a gentler expansion in the
        # temporary copy. Leave the 62 reference configurations intact.
        cfg = work / 'blade_leaning_sharp_corner/system/meshDict'
        text, count = re.subn(r'(thicknessRatio +)1[.]3;', r'\g<1>1.10;', cfg.read_text())
        assert count == 2
        cfg.write_text(text)
        # The archived ASMO controlDict requests compressed, six-digit
        # output. Use the same write settings as the 62-case regression.
        for name in (snapped, propeller, notch, box, bunny, *retries):
            regression['normalise_control_dict'](work / name)
        for name in (notch, box, bunny, *retries):
            ask_for_passes(work / name)
        assert only <= {blade, sphere, snapped, propeller, notch, box, bunny, *retries}, only
        with server(work, build) as url, sync_playwright() as pw:
            browser = pw.chromium.launch(args=['--enable-unsafe-swiftshader'])
            try:
                for case in (blade, snapped, propeller, notch, *retries, box, bunny):
                    if not only or case in only:
                        generate(browser, url, work / case, build, case in (box, bunny))
                if not only or 'sBendOctree' in only:
                    displaced_wall(work / 'sBendOctree', work / DISPLACED)
                    page = open_case(browser, url, DISPLACED)
                    expect(page.locator('#statusChip')).to_have_text('REVIEW(snapped-wall)')
                    expect(page.locator('#nextStep')).to_be_hidden()
                    page.close()
                    print(DISPLACED, 'held back')
                    sealed_gaps(browser, url, work / 'sBendOctree', work / SEALED)
                    off_shape(browser, url, work / 'sBendOctree', work / OFF_SHAPE)
                if only and sphere not in only:
                    return
                result = generate(browser, url, work / sphere, build, True)
                assert result == 'PASS'
                # A file written again with the same contents is the same mesh.
                points = work / sphere / 'constant/polyMesh/points'
                points.touch()
                page = open_case(browser, url, sphere)
                expect(page.locator('#statusChip')).to_have_text('PASS')
                expect(page.locator('#nextStep')).to_be_visible()
                page.close()
                # Keep the old PASS and change the mesh under it.
                text = points.read_bytes()
                at = text.rindex(b')', 0, text.rindex(b')')) - 1
                points.write_bytes(text[:at] + (b'1' if text[at:at + 1] != b'1' else b'2') + text[at + 1:])
                page = open_case(browser, url, sphere)
                expect(page.locator('#statusChip')).to_have_text('REVIEW(stale)')
                expect(page.locator('#nextStep')).to_be_hidden()
                print(sphere, 'stale result blocked')
            finally:
                browser.close()


if __name__ == '__main__':
    main()
