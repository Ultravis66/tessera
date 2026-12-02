#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Apply a case's optional boundary acceptance policy to its written polyMesh."""
import argparse
import json
import math
import shutil
import subprocess
from pathlib import Path
import sys



def check_keys(value, keys, where):
    if not isinstance(value, dict):
        raise ValueError(f'{where} must be an object')
    unknown = set(value) - set(keys)
    if unknown:
        raise ValueError(f'Unknown {where} field(s): {", ".join(sorted(unknown))}')


def number(value, name):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        raise ValueError(f'{name} must be a positive finite number')
    return value


def check_components(counts, name, failures):
    source, mesh = counts['reference'], counts['mesh']
    if counts['difference']:
        failures.append(f'{name}: {mesh["count"]} edge-connected components, input has {source["count"]}')
    if source['openEdges'] == 0 and mesh['openEdges']:
        failures.append(f'{name}: closed input has {mesh["openEdges"]} open mesh edges')
    if source['nonManifoldEdges'] == 0 and mesh['nonManifoldEdges']:
        failures.append(f'{name}: {mesh["nonManifoldEdges"]} non-manifold mesh edges')


def evaluate(case, policy):
    """Return measured results; invalid requests or unreadable inputs raise an error."""
    import numpy as np
    from boundary_audit import boundary_components, load_surface, patch_mapping
    from gap_clearance import measure
    from surface_fidelity import read_boundary, read_faces_flat
    from foamdict import loads, tokens

    case = Path(case)
    check_keys(policy, ('connectivity', 'includePatchConnectivity', 'gaps'), 'policy')
    topology = policy.get('connectivity', False)
    patch_topology = policy.get('includePatchConnectivity', True)
    if type(patch_topology) is not bool or ('includePatchConnectivity' in policy and not topology):
        raise ValueError('includePatchConnectivity requires connectivity and a boolean value')
    gaps = policy.get('gaps', [])
    if type(topology) is not bool or not isinstance(gaps, list) or not (topology or gaps):
        raise ValueError('Select connectivity (boolean) or specify one or more gaps')
    text = (case / 'system/meshDict').read_text()
    if any(token.startswith('#') or '$' in token for _, token in tokens(text)):
        if not shutil.which('foamDictionary'):
            raise ValueError('Source the case OpenFOAM environment to expand its meshDict')
        expanded = subprocess.run(['foamDictionary', '-expand', 'system/meshDict'], cwd=case,
                                  capture_output=True, text=True)
        if expanded.returncode:
            raise ValueError('foamDictionary could not expand system/meshDict: ' + expanded.stderr.strip())
        text = expanded.stdout
    settings = loads(text)
    reference = load_surface(case / settings['surfaceFile'])
    names, _, triangles, region = reference
    directory = case / 'constant/polyMesh'
    patches = read_boundary(directory / 'boundary')
    targets, missing, extra = patch_mapping(names, patches, settings, {})
    failures = []
    result = {'failures': failures}
    if topology:
        if missing:
            failures.append('Missing input patch destinations: ' + ', '.join(missing))
        if extra:
            failures.append('Unexpected mesh patches: ' + ', '.join(extra))
        offsets, vertices = read_faces_flat(directory / 'faces')
        union = boundary_components(triangles, offsets, vertices, patches)
        check_components(union, 'Whole boundary', failures)
        result['topology'] = {'wholeBoundary': union, 'patches': {}}
        selected_patches = patches if patch_topology else []
        for patch in selected_patches:
            name, _, count = patch
            ids = [i for i, src in enumerate(names) if targets[src] == name]
            if not ids or not count:
                continue
            counts = boundary_components(triangles[np.isin(region, ids)], offsets, vertices, [patch])
            result['topology']['patches'][name] = counts
            check_components(counts, name, failures)
        del offsets, vertices
    if gaps:
        result['gaps'] = []
    for gap in gaps:
        check_keys(gap, ('source', 'opposing', 'minCells', 'minWidthRatio', 'minAreaPct'), 'gap')
        source, opposing = gap['source'], gap['opposing']
        for name in (source, opposing):
            if not isinstance(name, str) or name not in targets:
                raise ValueError(f'Unknown input gap patch {name!r}')
        minimum = gap.get('minCells', 1)
        if type(minimum) is not int or minimum < 1:
            raise ValueError('minCells must be a positive integer')
        ratio = number(gap.get('minWidthRatio', .5), 'minWidthRatio')
        area = number(gap.get('minAreaPct', 100), 'minAreaPct')
        if area > 100:
            raise ValueError('minAreaPct must be at most 100')
        measured = measure(case, source, opposing, mesh_source=targets[source],
                           mesh_opposing=targets[opposing], cells=True, min_width_ratio=ratio,
                           reference=reference)
        histogram = measured.get('fluidCells', {}).get('cellsAcrossByAreaPct', {})
        passing = sum(weight for cells, weight in histogram.items() if cells >= minimum)
        measured.update(minCells=minimum, minWidthRatio=ratio, minAreaPct=area, passingAreaPct=passing)
        result['gaps'].append(measured)
        if passing + 1e-9 < area:
            failures.append(f'{source} to {opposing}: {passing:.6g}% of input area met width and cell limits; required {area:g}%')
    result['passed'] = not failures
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path)
    args = parser.parse_args()
    case = args.case
    try:
        policy = json.loads((case / 'system/boundaryAcceptance.json').read_text())
        result = evaluate(case, policy)
        body = json.dumps(result, indent=2, allow_nan=False)
    except Exception as error:
        # A requested check that cannot run must never release a mesh as passed.
        result = {'passed': False, 'failures': [str(error)], 'error': type(error).__name__}
        body = json.dumps(result, indent=2)
    destination = case / 'boundary_acceptance.json'
    tmp = destination.with_suffix('.json.tmp')
    tmp.write_text(body + '\n')
    tmp.replace(destination)
    for failure in result['failures']:
        print(failure, file=sys.stderr)
    return 0 if result['passed'] else 1


if __name__ == '__main__':
    sys.exit(main())
