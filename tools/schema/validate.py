#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check a case's system/meshDict against schema/meshDict.schema.yaml.

Reports, per setting: keys the mesher does not read (dead or misspelt),
wrong types, values out of range, unknown enum values, and settings that do
not apply to the chosen options. Lists the experimental settings in use.

    tools/schema/validate.py <case or meshDict> [--json]
Exit status 1 if there are errors.
"""
import argparse
import json
import sys
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from foamdict import load  # noqa: E402

SCHEMA = HERE.parent.parent / 'schema' / 'meshDict.schema.yaml'
TRUE_WORDS = {'true', 'on', 'yes', 'y', 't', 'any'}
FALSE_WORDS = {'false', 'off', 'no', 'n', 'f', 'none'}
BOOL_WORDS = TRUE_WORDS | FALSE_WORDS


class Schema:
    def __init__(self, path=SCHEMA):
        self.entries = yaml.safe_load(Path(path).read_text())
        self.index = {(e['path'], e['key']): e for e in self.entries}
        # containers whose children are user-chosen names (patches, objects)
        self.named = {e['path'].rsplit('/<name>', 1)[0] or '/'
                      for e in self.entries if e['path'].endswith('<name>')}
        self.named |= {
            p + ('' if p == '/' else '/') + k
            for (p, k) in self.index
            for q in [p + ('' if p == '/' else '/') + k]
            if q in self.named
        }

    def child_path(self, path, key):
        """Schema path of the dictionary 'key' inside 'path'."""
        if path in self.named:
            return path + '/<name>'
        return (path.rstrip('/') + '/' + key) if path != '/' else '/' + key

    def entry(self, path, key):
        return self.index.get((path, key))


def type_error(e, v):
    t = e.get('type')
    if t in (None, 'TODO'):
        return None
    if t == 'scalar' and not (isinstance(v, (int, float)) and not isinstance(v, bool)):
        return 'expects a number'
    if t == 'label' and not isinstance(v, int):
        return 'expects a whole number'
    if t == 'bool' and not (isinstance(v, int) and v in (0, 1)) and \
            not (isinstance(v, str) and v.lower() in BOOL_WORDS):
        return 'expects true or false'
    if t == 'dict' and not isinstance(v, dict):
        return 'expects a sub-dictionary { ... }'
    if t in ('wordList', 'patchPairList', 'labelList', 'scalarList') and not isinstance(v, list):
        return 'expects a list ( ... )'
    if t == 'vector' and not (isinstance(v, list) and len(v) == 3 and
                              all(isinstance(x, (int, float)) for x in v)):
        return 'expects a vector ( x y z )'
    if t == 'enum' and str(v) not in (e.get('values') or {}):
        return 'expects one of: ' + ', '.join(e.get('values') or {})
    if t == 'word' and not isinstance(v, str):
        return 'expects a word'
    return None


def range_error(e, v):
    r = e.get('range')
    if not r or not isinstance(v, (int, float)) or isinstance(v, bool):
        return None
    if 'min' in r and (v < r['min'] or (r.get('exclusiveMin') and v == r['min'])):
        return 'must be %s %s' % ('>' if r.get('exclusiveMin') else '>=', r['min'])
    if 'max' in r and v > r['max']:
        return 'must be <= %s' % r['max']
    return None


def validate(d, schema):
    findings = []

    def add(level, path, key, msg, e=None):
        f = {'level': level, 'setting': (path.rstrip('/') + '/' + key), 'message': msg}
        if e and e.get('summary') not in (None, 'TODO'):
            f['help'] = e['summary']
        findings.append(f)

    def walk(node, path, parents):
        for key, v in node.items():
            if key.startswith('#'):
                continue
            e = schema.entry(path, key)
            if path in schema.named:
                # a user-chosen name (patch, object): its value is a dictionary
                if isinstance(v, dict):
                    walk(v, path + '/<name>', parents + [node])
                continue
            if e is None:
                add('error', path, key, 'not read by the mesher (dead or misspelt key)')
                if isinstance(v, dict):
                    continue
                continue
            msg = type_error(e, v) or range_error(e, v)
            if msg:
                add('error', path, key, msg, e)
            if e.get('tier') == 'deprecated':
                add('warning', path, key, 'deprecated' + (
                    '; use %s' % e['replacedBy'] if e.get('replacedBy') else ''), e)
            for ck, cv in (e.get('appliesWhen') or {}).items():
                if str(node.get(ck, cv)) != str(cv):
                    add('warning', path, key, 'has no effect unless %s is %s' % (ck, cv), e)
            if e.get('tier') == 'experimental':
                add('experimental', path, key, 'experimental setting in use', e)
            if isinstance(v, dict):
                walk(v, schema.child_path(path, key), parents + [node])

    walk(d, '/', [])

    # settings that only work together
    def on(*keys, default=False):
        node = d
        for k in keys:
            if not isinstance(node, dict) or k not in node:
                return default
            node = node[k]
        return node in (True, 1) or (isinstance(node, str) and node in TRUE_WORDS)

    lr = d.get('localRefinement') if isinstance(d.get('localRefinement'), dict) else {}
    floors = [k for k, v in lr.items() if isinstance(v, dict) and v.get('minCellSize') is not None]
    if floors and d.get('minCellSize') is None:
        add('warning', '/localRefinement', 'minCellSize',
            'a per-patch minCellSize (%s) only limits automatic refinement, which is off without the global minCellSize'
            % ', '.join(str(f).strip('"') for f in floors))
    for k in floors:
        v = lr[k]
        try:
            if v.get('cellSize') is not None and float(v['minCellSize']) > float(v['cellSize']):
                add('warning', '/localRefinement/%s' % str(k).strip('"'), 'minCellSize',
                    'the minimum is larger than the target cellSize; the target still applies')
        except (TypeError, ValueError):
            pass
    bl = d.get('boundaryLayers') if isinstance(d.get('boundaryLayers'), dict) else {}
    cut = d.get('cutCell')
    cut_enabled = on('cutCell', 'enabled')
    offset_layers = bl.get('boundaryLayerArchitecture') == 'offsetLayers'
    # (written as no: offset layers on a snapped mesh, made as the constraint planner makes them, each patch as it asks)
    snapped_offset = offset_layers and isinstance(cut, dict) and cut.get('enabled') is not None and not cut_enabled
    if bl.get('boundaryLayerArchitecture') == 'legacy':
        # the original cfMesh layers: no cut cells, and only the original settings are read
        if cut_enabled:
            add('error', '/boundaryLayers', 'boundaryLayerArchitecture',
                'legacy (the original cfMesh layers) cannot be combined with cut cells; '
                'choose legacyEnhanced or constraintPlanner')
        if isinstance(d.get('gapFill'), dict) and d['gapFill']:
            add('warning', '/boundaryLayers', 'boundaryLayerArchitecture',
                'legacy ignores the layer limits that gap fill sets in narrow gaps')
        read = {'boundaryLayerArchitecture', 'nLayers', 'thicknessRatio', 'maxFirstLayerThickness',
                'excludedPatches', 'patchBoundaryLayers', 'optimiseLayer', 'optimiseLayerBuffer',
                'untangleLayers', 'optimisationParameters'}
        ignored = sorted(k for k in bl if k not in read)
        if ignored:
            add('warning', '/boundaryLayers', 'boundaryLayerArchitecture',
                'legacy reads only the original cfMesh layer settings; these have no effect: '
                + ', '.join(ignored))
    if offset_layers:
        if not on('meshQuality', 'enabled', default=True) and not snapped_offset:
            add('warning', '/boundaryLayers', 'boundaryLayerArchitecture',
                'offsetLayers needs the quality loop (meshQuality enabled true)')
        # a total thickness (targetLayerThickness) on any layered patch makes the mesher find one
        # ratio for all of them, and gives a patch with a target its first cell when none is set
        specs = []
        glob = (bl.get('nLayers', 0), bl.get('thicknessRatio', 1.2), bl.get('maxFirstLayerThickness', 0),
                bl.get('targetLayerThickness', 0))

        def positive(x):
            try:
                return float(x) > 0
            except (TypeError, ValueError):
                return False

        any_target = False
        for name, v in (bl.get('patchBoundaryLayers') or {}).items():
            if not isinstance(v, dict):
                continue
            n = v.get('nLayers', glob[0])
            if isinstance(n, int) and n > 0:
                target = positive(v.get('targetLayerThickness', glob[3]))
                any_target = any_target or target
                specs.append((n, v.get('thicknessRatio', glob[1])))
                if not target and not v.get('maxFirstLayerThickness', glob[2]) and not (snapped_offset and n == 1):
                    add('error', '/boundaryLayers/patchBoundaryLayers/' + name, 'maxFirstLayerThickness',
                        'offsetLayers needs the first cell height of every layered patch '
                        '(or a total thickness, targetLayerThickness)')
        if isinstance(glob[0], int) and glob[0] > 0:
            target = positive(glob[3])
            any_target = any_target or target
            specs.append((glob[0], glob[1]))
            if not target and not glob[2] and not (snapped_offset and glob[0] == 1):
                add('error', '/boundaryLayers', 'maxFirstLayerThickness',
                    'offsetLayers needs the first cell height (maxFirstLayerThickness) '
                    'or a total thickness (targetLayerThickness)')
        if snapped_offset:
            pass
        elif any_target:
            if len({n for n, _ in specs}) > 1:
                add('error', '/boundaryLayers', 'nLayers',
                    'offsetLayers needs the same nLayers on every layered patch')
        elif len(set(specs)) > 1:
            add('error', '/boundaryLayers', 'nLayers',
                'offsetLayers needs the same nLayers and thicknessRatio on every layered patch')

    # Imported settings can bypass the GUI's prerequisites. Match the
    # builders without mutating a saved dictionary or changing old defaults.
    method = 'constraintPlanner' if snapped_offset else bl.get('boundaryLayerArchitecture', 'legacyEnhanced')
    if method in ('constraintPlanner', 'legacyEnhanced'):
        if not on('boundaryLayers', 'preRefBLAutoRepair'):
            for key in ('heightFirstQualityRepair', 'compareSheetRecovery'):
                if on('boundaryLayers', key):
                    add('warning', '/boundaryLayers', key,
                        'requires preRefBLAutoRepair. Select an automatic retry in Setup.')
        elif on('boundaryLayers', 'compareSheetRecovery'):
            if cut_enabled and not on('cutCell', 'wallCheck', default=True):
                add('warning', '/boundaryLayers', 'compareSheetRecovery',
                    'comparison on cut-cell sheets requires cutCell/wallCheck')
            mq = d.get('meshQuality') if isinstance(d.get('meshQuality'), dict) else {}
            wf = d.get('workflowControls') if isinstance(d.get('workflowControls'), dict) else {}
            if (not on('meshQuality', 'enabled', default=True) or mq.get('maxRefinementPasses') == 0
                    or wf.get('stopAfter') or on('workflowControls', 'restartFromLatestStep')
                    or (isinstance(cut, dict) and cut.get('recoverClosedWall'))):
                add('warning', '/boundaryLayers', 'compareSheetRecovery',
                    'comparison needs a complete quality run and an unused pass without closed-wall recovery')
        if on('boundaryLayers', 'preserveFirstLayer'):
            add('warning', '/boundaryLayers', 'preserveFirstLayer', 'applies only to offsetLayers with cut cells')
        if method != 'constraintPlanner' and on('boundaryLayers', 'cfmitchV10KCrossPatchLayerSync'):
            add('warning', '/boundaryLayers', 'cfmitchV10KCrossPatchLayerSync',
                'cross-patch synchronisation requires constraintPlanner')
        if on('boundaryLayers', 'useHardBLBLCapVertexInsertion') and not (
                on('boundaryLayers', 'useHardBLBLCapCells') and on('boundaryLayers', 'useHardBLBLReducedCells')):
            add('warning', '/boundaryLayers', 'useHardBLBLCapVertexInsertion',
                'requires both useHardBLBLCapCells and useHardBLBLReducedCells')
    elif offset_layers:
        for key in ('preRefBLAutoRepair', 'heightFirstQualityRepair', 'compareSheetRecovery',
                    'repairLayerRows', 'cfmitchV52aFrontCensus', 'cfmitchV52bApplyFrontCaps'):
            if on('boundaryLayers', key):
                add('warning', '/boundaryLayers', key, 'applies only to legacyEnhanced or constraintPlanner')

    if cut_enabled or offset_layers:
        if not offset_layers and not on('meshQuality', 'enabled', default=True):
            add('warning', '/cutCell', 'enabled',
                'cut cells need the quality loop (meshQuality enabled true): a few cells at '
                'patch junctions are only cured by its local refinement, so checkMesh can fail without it')
        if on('boundaryLayers', 'optimiseLayerBuffer'):
            add('warning', '/boundaryLayers', 'optimiseLayerBuffer', 'is not used with cut cells or offset layers')
    return findings


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('case')
    ap.add_argument('--json', action='store_true')
    args = ap.parse_args()
    p = Path(args.case)
    if p.is_dir():
        p = p / 'system' / 'meshDict'
    findings = validate(load(p), Schema())
    if args.json:
        print(json.dumps(findings, indent=1))
    else:
        for level in ('error', 'warning', 'experimental'):
            fs = [f for f in findings if f['level'] == level]
            if not fs:
                continue
            print('%s (%d):' % (level.upper(), len(fs)))
            for f in fs:
                print('  %-60s %s' % (f['setting'], f['message']))
        if not findings:
            print('meshDict OK')
    sys.exit(1 if any(f['level'] == 'error' for f in findings) else 0)


if __name__ == '__main__':
    main()
