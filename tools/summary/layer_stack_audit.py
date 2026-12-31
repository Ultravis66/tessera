#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit wall-normal layer thickness on a written polyMesh. See docs/LAYER_STACK_AUDIT.md."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import re

import numpy as np

from layer_report import Mesh, foamdict, read_labels
from layer_plan import first_for_stack, geometric, mesher_scope, offset_common_ratio, request, request_for
from layer_refinement_status import classify_refinement


# Tagged and geometric measurements are reported separately. No untagged count is
# inferred for a partial stack: such a column may have entered the ordinary mesh.
STATUS = ('tagged', 'geometric', 'no-tagged-cell', 'incomplete-prism', 'nonpositive-height',
          'ambiguous-end', 'ambiguous-spacing', 'unconfirmed-generation', 'rolled-back',
          'no-layers', 'degenerate-wall', 'invalid-cell-volume')


def generation(log):
    if log is None or not log.is_file():
        return {'scope': 'missing-log', 'state': 'unknown'}
    text = log.read_text(errors='replace')
    # The cut builds offset layers directly. Bind that success to the kept pass
    # with the same parser that the run summary uses for split macro layers.
    marker = 'Offset layers: the layers were built with the cut'
    return classify_refinement(text.replace(marker, 'Finished refining boundary layers'))


def positive(value):
    if value is None:
        return None
    number = float(value)
    if not np.isfinite(number) or number <= 0:
        raise ValueError(f'expected a positive finite height, got {value}')
    return number


def patch_targets(name, layers, global_settings, patches, totals, firsts, is_3d, offset_ratio=None):
    """Resolve the chosen normal target and distinguish it from an audit-only comparison.

    offset_ratio: the growth ratio the layered patches share when Offset layers is asked for a
    total thickness on any of them (layer_plan.offset_common_ratio), else None."""
    physical = global_settings.get('targetLayerThickness')
    for pattern, settings in patches.items():
        try:
            matched = pattern == name or re.fullmatch(pattern, name)
        except re.error:
            matched = False
        if matched:
            physical = settings.get('targetLayerThickness', physical)
    if not physical:
        # (offset layers on a snapped mesh: the sum of the layers, which the plan has worked out)
        physical = layers.get('targetLayerThickness')
    n, ratio = layers['nLayers'], layers['thicknessRatio']
    cap = layers.get('maxFirstLayerThickness')
    has_cap = cap is not None and np.isfinite(cap) and cap > 0
    height, first, source = None, None, None
    if (physical is not None and float(physical) > 0 and is_3d and n >= 2
            and layers['method'] in ('legacyEnhanced','constraintPlanner')):
        height = positive(physical)
        first = min(cap,height/n) if has_cap else first_for_stack(height,ratio,n)
        source = 'physical dictionary normal-height target'
    elif layers['method'] == 'offsetLayers' and offset_ratio and is_3d:
        if physical is not None and float(physical) > 0:
            height = positive(physical)
            first = first_for_stack(height, offset_ratio, n)
            source = 'offset stack at the requested total thickness'
        elif has_cap:
            first = cap
            height = sum(geometric(cap, offset_ratio, n))
            source = 'nominal offset stack'
    elif layers['method'] == 'offsetLayers' and has_cap:
        first = cap
        height = sum(geometric(cap, ratio, n))
        source = 'nominal offset stack'
    first_source = source if first is not None else None
    if name in totals or '*' in totals:
        height = positive(totals.get(name,totals.get('*')))
        source = 'diagnostic override'
    if name in firsts or '*' in firsts:
        first = positive(firsts.get(name,firsts.get('*')))
        first_source = 'diagnostic override'
    return {'stack':height,'first':first,'stackSource':source,'firstSource':first_source}


def ring(mesh, cell, base):
    """Unique disjoint cap and a bijection of base/cap vertices via quad side edges."""
    base_points = set(mesh.face_points(base).tolist())
    faces = mesh.cell_faces(cell)
    if len(faces) != len(base_points) + 2:
        return None
    sides, cap = [], None
    for face in faces:
        if face == base:
            continue
        vertices = mesh.face_points(face).tolist()
        if base_points.isdisjoint(vertices):
            if cap is not None or len(vertices) != len(base_points):
                return None
            cap = int(face)
        elif len(vertices) == 4:
            sides.append(vertices)
        else:
            return None
    if cap is None or len(sides) != len(base_points):
        return None
    cap_points = set(mesh.face_points(cap).tolist())
    matched = {}
    for side in sides:
        if len(base_points.intersection(side)) != 2 or len(cap_points.intersection(side)) != 2:
            return None
        crossings = 0
        for a, b in zip(side, side[1:] + side[:1]):
            if a in cap_points:
                a, b = b, a
            if a in base_points and b in cap_points:
                if matched.setdefault(a, b) != b:
                    return None
                crossings += 1
        if crossings != 2:
            return None
    if set(matched) != base_points or set(matched.values()) != cap_points:
        return None
    return cap


def across(mesh, cell, face):
    if face >= mesh.nInt:
        return None
    return int(mesh.nei[face] if mesh.own[face] == cell else mesh.own[face])


def measure(mesh, face, count, tags, state):
    """Return status, observed count, first height, total height. All lengths project onto the base normal."""
    empty = (None, None, None)
    if not mesh.fMag[face]:
        return ('degenerate-wall', *empty)
    if state == 'unsplit':
        return ('rolled-back', *empty)
    if state == 'no-layers':
        return ('no-layers', 0, None, None)
    if tags is None and count < 2:
        return ('ambiguous-end', *empty)
    if tags is None and state != 'completed':
        return ('unconfirmed-generation', *empty)
    origin = mesh.fCentre[face]
    normal = -mesh.fArea[face] / mesh.fMag[face]
    cell, inc = int(mesh.own[face]), face
    if tags is not None and not tags[cell]:
        return ('no-tagged-cell', 0, None, None)
    heights = []
    total = 0.0
    while True:
        if not np.isfinite(mesh.cVol[cell]) or mesh.cVol[cell] <= 0:
            return ('invalid-cell-volume', *empty)
        cap = ring(mesh, cell, inc)
        if cap is None:
            return ('incomplete-prism', *empty)
        top = float((mesh.fCentre[cap] - origin) @ normal)
        h = top - total
        if h <= 0:
            return ('nonpositive-height', *empty)
        heights.append(h)
        total = top
        cell = across(mesh, cell, cap)
        if tags is not None:
            if cell is None or not tags[cell]:
                return ('tagged', len(heights), heights[0], total)
            # A strictly increasing projected cap height prevents returning
            # around a curved/closed ring of cells.
        else:
            if len(heights) == 1 and h >= 0.7 * np.sqrt(mesh.fMag[face]):
                return ('ambiguous-spacing', *empty)
            # A jump resembling the first bulk cell before n layers have been
            # seen is censored, as is a merged or deliberately non-geometric stack.
            if len(heights) == 2 and not 0.5 <= h/heights[0] <= 2.5:
                return ('ambiguous-spacing', *empty)
            # Learn growth from measured layers, independently of both targets.
            growth = heights[1]/heights[0] if len(heights) >= 2 else 1.0
            if len(heights) > 2 and not 0.7 <= h/(growth*heights[-2]) <= 1.4:
                return ('ambiguous-spacing', *empty)
            if cell is None:
                return ('ambiguous-end', *empty)
            if len(heights) == count:
                outside = ring(mesh, cell, cap)
                if outside is not None:
                    next_h = float((mesh.fCentre[outside] - mesh.fCentre[cap]) @ normal)
                    next_ratio = next_h/(growth*h)
                    abrupt_jump = next_ratio > 1.5
                    # Four or more layers can establish a repeated spacing law.
                    # A cut bulk cell can be shallower than the final layer.
                    # Require both a tightly repeated law and a distinct break
                    # exceeding five times its observed variation.
                    departure = max((abs(b/(a*growth)-1) for a,b in zip(heights,heights[1:])), default=0)
                    spacing_break = (len(heights) >= 4 and departure <= .02 and next_h > 0
                                     and abs(next_ratio-1) > max(.05, 5*departure))
                    if not (abrupt_jump or spacing_break):
                        return ('ambiguous-end', *empty)
                # The independently observed bulk transition establishes the
                # candidate cap without using the nominal or explicit target.
                return ('geometric', count, heights[0], total)
        inc = cap


def distribution(values, weights):
    if not len(values):
        return None
    values, weights = np.asarray(values), np.asarray(weights)
    order = np.argsort(values)
    sorted_values = values[order]
    cumulative = np.cumsum(weights[order])
    if not cumulative[-1] > 0:
        return None
    return {name: float(sorted_values[min(np.searchsorted(cumulative, q * cumulative[-1]), len(order)-1)])
            for name, q in [('min', 0), ('p05', .05), ('p50', .50), ('p95', .95), ('max', 1)]}


def metric(values, area, total, target, known_absent):
    out = {'areaWeightedMetres': distribution(values, area)}
    if target is not None:
        assessed = float(np.sum(area))
        out['targetMetres'] = target
        for percent in (10, 20):
            good = np.abs(values - target) <= (percent / 100 + 1e-12) * target
            good_area = float(np.sum(area[good]))
            out[f'within{percent}Pct'] = {
                'pctOfMeasuredArea': 100 * good_area / assessed if assessed else None,
                'lowerPctOfWholePatch': 100 * good_area / total if total else None,
                'upperPctOfWholePatch': 100 * max(0, good_area + total - assessed - known_absent) / total if total else None}
    return out


def usable_stack(entries, weights, target, requested):
    """Assess the requested layer count separately from any geometric macro thickness."""
    states = np.full(len(entries), -1, dtype=int)  # unresolved
    first = np.array([v[2] for v in entries], dtype=float)
    stack = np.array([v[3] for v in entries], dtype=float)
    for i, (reason, count, _, _) in enumerate(entries):
        if reason in ('tagged', 'geometric'):
            states[i] = int(count == requested)
        elif reason in ('rolled-back', 'no-layers', 'no-tagged-cell', 'invalid-cell-volume',
                        'nonpositive-height', 'degenerate-wall'):
            states[i] = 0
    good = states == 1
    area = float(weights.sum())
    assessed = float(weights[good].sum())
    failed = float(weights[states == 0].sum())
    unknown = float(weights[states < 0].sum())
    pct = lambda val: 100 * val / area if area else None
    return {
        'requestedLayerCount': requested, 'knownUnusableAreaPct': pct(failed),
        'unresolvedAreaPct': pct(unknown),
        'countCoverage': {'lowerPctOfWholePatch': pct(assessed),
                          'upperPctOfWholePatch': pct(assessed + unknown)},
        'firstNormalHeight': metric(first[good], weights[good], area, target['first'], failed),
        'stackNormalHeight': metric(stack[good], weights[good], area, target['stack'], failed)
    }, states


def neighbours(mesh, faces, stacks):
    """Only shared edges on this patch; weight each identified pair by shared edge length."""
    edge_faces = defaultdict(list)
    for i, face in enumerate(faces):
        p = mesh.face_points(face).tolist()
        for a, b in zip(p, p[1:] + p[:1]):
            edge_faces[(min(a,b), max(a,b))].append(i)
    values, ratios, lengths = [], [], []
    unavailable = 0
    for (a,b), pair in edge_faces.items():
        if len(pair) != 2:
            continue
        h1, h2 = stacks[pair]
        if not np.isfinite(h1+h2):
            unavailable += 1
            continue
        diff = abs(h1-h2)
        values.append(diff)
        ratios.append(diff/min(h1,h2))
        lengths.append(float(np.linalg.norm(mesh.P[a]-mesh.P[b])))
    return {'measuredSharedEdges': len(values), 'censoredSharedEdges': unavailable,
            'edgeLengthWeightedJumpMetres': distribution(values,lengths),
            'edgeLengthWeightedJumpOverSmallerHeight': distribution(ratios,lengths)}


def write_vtk(path, mesh, records):
    faces = [r[0] for r in records]
    polygons = [mesh.face_points(f) for f in faces]
    points = np.unique(np.concatenate(polygons)) if polygons else np.array([],int)
    with Path(path).open('w') as out:
        out.write('# vtk DataFile Version 3.0\nwall-normal layer audit, missing height is -1\nASCII\nDATASET POLYDATA\n')
        out.write(f'POINTS {len(points)} double\n')
        np.savetxt(out, mesh.P[points], fmt='%.12g')
        out.write(f'POLYGONS {len(faces)} {sum(len(p)+1 for p in polygons)}\n')
        for p in polygons:
            out.write(f'{len(p)} ' + ' '.join(map(str,np.searchsorted(points,p))) + '\n')
        out.write(f'CELL_DATA {len(faces)}\n')
        fields = [('meshFaceId','int'),('statusId','int'),('layers','int'),
                  ('firstNormalHeight','double'),('stackNormalHeight','double'),('stackTarget','double')]
        if records and len(records[0]) == 7:
            fields.append(('usableRequestedCount', 'int'))
        for index, (name, typ) in enumerate(fields):
            out.write(f'SCALARS {name} {typ} 1\nLOOKUP_TABLE default\n')
            for record in records:
                value = record[index]
                out.write(str(-1 if value is None else value)+'\n')


def measure_patch(mesh, patch, requested, target, tags, state):
    """Summarize the audit and retain results in original boundary polygon order."""
    faces = np.arange(patch['start'], patch['start'] + patch['n'])
    weights = mesh.fMag[faces]
    area = float(weights.sum())
    entries = [measure(mesh, int(face), requested, tags, state) for face in faces]
    statuses = np.array([v[0] for v in entries], dtype=object)
    measured = (statuses == 'tagged') | (statuses == 'geometric')
    known_absent = float(weights[(statuses == 'no-tagged-cell') | (statuses == 'no-layers')].sum())
    first = np.array([entry[2] for entry in entries], dtype=float)
    stack = np.array([entry[3] for entry in entries], dtype=float)
    summary = {status: {'faces': int(np.sum(statuses == status)), 'area': float(weights[statuses == status].sum())}
               for status in STATUS if np.any(statuses == status)}
    usable, usable_states = usable_stack(entries, weights, target, requested)
    return {
        'usableRequestedStack': usable, 'faces': len(faces), 'wallArea': area,
        'requestedLayers': requested, 'targets': target, 'status': summary,
        'measuredAreaPct': 100 * float(weights[measured].sum()) / area if area else None,
        'layerCountAreaWeighted': distribution([entry[1] for entry in entries if entry[2] is not None],
                                               weights[measured]),
        'firstNormalHeight': metric(first[measured], weights[measured], area, target['first'], known_absent),
        'stackNormalHeight': metric(stack[measured], weights[measured], area, target['stack'], known_absent),
        'neighbourJump': neighbours(mesh, faces, stack),
    }, faces, entries, usable_states


def audit(case, patches=(), totals=None, firsts=None, cell_set=None, log=None, vtk=None):
    case = Path(case)
    md = foamdict.load(case/'system/meshDict')
    glob, per, excluded = request(md)
    log = Path(log) if log else case/'log.cartesianMesh'
    outcome = generation(log)
    mesh = Mesh(case, area_centres=True)
    tags = None
    if cell_set:
        with Path(cell_set).open('rb') as f:
            if not re.search(rb'\bclass\s+cellSet\s*;',f.read(4096)):
                raise ValueError('layer membership requires a cellSet using the written cell labels')
        ids = read_labels(cell_set)
        if np.any((ids<0) | (ids>=mesh.nCells)):
            raise ValueError('layer cellSet contains a cell outside this mesh')
        tags = np.zeros(mesh.nCells, bool)
        tags[ids] = True
    scope = mesher_scope(log, mesh.patches)
    output = {'generation':outcome, 'mesherScope':scope, 'statusIds':dict(enumerate(STATUS)), 'patches':{}}
    selected = set(patches)
    records = []
    is_3d = scope['mesher'] == 'cartesianMesh'
    offset_ratio = offset_common_ratio([request_for(q['name'], glob, per, excluded, scope['mesher'])
                                        for q in mesh.patches], scope['mesher'])
    for p in mesh.patches:
        name = p['name']
        settings = request_for(name, glob, per, excluded, scope['mesher'])
        if selected and name not in selected:
            continue
        if not selected and p['type'] != 'wall' and settings['source'] != 'patch':
            continue
        if settings['nLayers'] <= 0:
            continue
        target = patch_targets(name, settings, md.get('boundaryLayers') or {}, per, totals or {}, firsts or {}, is_3d,
                               offset_ratio)
        report, faces, entries, usable_states = measure_patch(mesh, p, settings['nLayers'], target, tags,
                                                               outcome['state'])
        output['patches'][name] = report
        if vtk:
            records.extend((int(f),STATUS.index(s),n,h,total,target['stack'],int(u))
                           for f,(s,n,h,total),u in zip(faces,entries,usable_states))
    if selected-set(output['patches']):
        raise ValueError('selected patch missing or has no requested layers: '+', '.join(sorted(selected-set(output['patches']))))
    if vtk:
        write_vtk(vtk,mesh,records)
    return output


def assignment(text):
    name, sep, value = text.rpartition('=')
    if not sep or not name:
        raise argparse.ArgumentTypeError('expected PATCH=METRES')
    try:
        return name, positive(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('case', type=Path)
    ap.add_argument('--patch', action='append', default=[], help='include this layered patch; repeatable')
    ap.add_argument('--target', action='append', type=assignment, default=[], help='nominal total PATCH=METRES; repeatable')
    ap.add_argument('--first-target', action='append', type=assignment, default=[], help='nominal first height PATCH=METRES; repeatable')
    ap.add_argument('--layer-cells', type=Path, help='external authoritative OpenFOAM cellSet of layer-cell labels for this written mesh')
    ap.add_argument('--log', type=Path, help='mesher log for this written mesh; defaults to CASE/log.cartesianMesh')
    ap.add_argument('--vtk', type=Path, help='export each selected wall face and its status/measurement')
    args = ap.parse_args()
    print(json.dumps(audit(args.case,args.patch,dict(args.target),dict(args.first_target),
                           args.layer_cells,args.log,args.vtk),indent=2,allow_nan=False))

if __name__ == '__main__':
    main()
