# SPDX-License-Identifier: GPL-3.0-or-later
"""Identify the Cartesian core and layer paths reached in a mesher log."""

import re


def classify_route(log):
    """Return observed route evidence, including for incomplete runs.

    Configuration messages and workflow step names alone cannot establish
    that a method executed. Offset column counts describe the last logged
    extrusion, before the finished mesh is checked or measured.
    """
    cut_finished = bool(re.search(r'^Cut cells: \d+ faces clipped, \d+ cells cut,', log, re.M))
    offset_front = bool(re.search(r'^Offset layers: \d+ grid points lie nearer a layered wall', log, re.M))
    offset_extrusions = re.findall(
        r'^Offset layers: (\d+) columns of (\d+) layer cells \((\d+) cells\)', log, re.M,
    )
    cut_started = (
        cut_finished or offset_front or bool(offset_extrusions)
        or bool(re.search(r'^Cut cells: (?:surface in |orientation votes |\d+ of \d+ surface patches are flat)', log, re.M))
    )
    snapped = bool(re.search(r'^(?:Checking for irregular surface connections|Ordered snap: snapping )', log, re.M))
    core_routes = [route for route, seen in (('cut', cut_started), ('snapped', snapped)) if seen]

    layer_routes = []
    if re.search(r'^CFMITCH V2\.8 NEUTRAL PROJECTION CONFIG:', log, re.M):
        layer_routes.append('constraintPlanner')
    elif re.search(r'^CFMITCH V2\.3 HEIGHT CONFIG:', log, re.M):
        layer_routes.append('legacyEnhanced')
    elif snapped and re.search(r'^Adding layer subset ', log, re.M):
        layer_routes.append('legacy')
    if offset_front or offset_extrusions:
        layer_routes.append('offsetLayers')

    offset_specs = 'unknown'
    if re.search(r'^Offset layers: no patch asks for layers$', log, re.M):
        offset_specs = 'none'
    if re.search(r'^Offset layers: patch .*: \d+ layers, first cell', log, re.M):
        offset_specs = 'present'

    columns, layers_per_column, layer_cells = (
        map(int, offset_extrusions[-1]) if offset_extrusions else (None, None, None)
    )
    return {
        'coreRoute': 'mixed' if len(core_routes) > 1 else next(iter(core_routes), None),
        'layerRoute': 'mixed' if len(layer_routes) > 1 else next(iter(layer_routes), None),
        'cutCompleted': cut_finished,
        'offsetLayerSpecs': offset_specs,
        'offsetColumns': columns,
        'offsetLayersPerColumn': layers_per_column,
        'offsetLayerCells': layer_cells,
        'layerFallbackObserved': 'The mesh is completed WITHOUT boundary layers.' in log,
    }
