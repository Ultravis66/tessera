#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Build or refresh schema/meshDict.schema.yaml from the keys the code reads.

New keys get a skeleton entry (type, default, readAt, a guessed tier,
summary 'TODO'); existing entries keep their hand-written fields and only
get readAt refreshed. Keys that are not meshDict settings (mesh files,
workflow state) are left out.

    tools/schema/make_skeleton.py            # update the schema in place
    tools/schema/make_skeleton.py --check    # exit 1 if it would change
"""
import argparse
import re
import sys
from pathlib import Path

import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent))
from scan_keys import scan  # noqa: E402

SCHEMA = Path('schema/meshDict.schema.yaml')
ORDER = ['key', 'path', 'label', 'type', 'units', 'default', 'range', 'values', 'tier', 'tab',
         'appliesWhen', 'summary', 'use', 'pros', 'cons', 'typical', 'help', 'replacedBy', 'readBy', 'readAt']

# Files whose generic 'dict' argument is a known meshDict location
FILE_PATHS = {
    'boxRefinement.C': '/objectRefinements/<name>',
    'coneRefinement.C': '/objectRefinements/<name>',
    'hollowConeRefinement.C': '/objectRefinements/<name>',
    'lineRefinement.C': '/objectRefinements/<name>',
    'sphereRefinement.C': '/objectRefinements/<name>',
    'objectRefinement.C': '/objectRefinements/<name>',
    'newObjectRefinement.C': '/objectRefinements/<name>',
    'boxScaling.C': '/anisotropicSources/<name>',
    'planeScaling.C': '/anisotropicSources/<name>',
    'newCoordinateModification.C': '/anisotropicSources/<name>',
    'BLJunctionClassifier.H': '/boundaryLayers/patchRoles',
    'cartesianMeshExtractor.C': '/',
    'meshOctreeAddressing.C': '/',
    'meshOctreeAutomaticRefinement.C': '/',
    'checkMeshDict.C': '/renameBoundary',
    'cutSurfaceData.H': '/renameBoundary',
    'renameBoundaryPatches.C': '/renameBoundary/newPatchNames/<name>',
}
# Not meshDict settings: polyMesh boundary files, run state
NOT_MESHDICT_FILES = {'boundaryPatchBase.C', 'processorBoundaryPatch.C',
                      'workflowControls.C'}
NOT_MESHDICT_DICTS = {'metaData()'}

TYPE_MAP = {'scalar': 'scalar', 'label': 'label', 'bool': 'bool', 'Switch': 'bool',
            'word': 'word', 'fileName': 'word', 'vector': 'vector', 'point': 'vector',
            'wordList': 'wordList', 'labelList': 'labelList', 'scalarList': 'scalarList',
            'patchPairList': 'patchPairList'}


def guess_tier(key):
    if re.match(r'(cfmitch|v\d|V\d)', key) or re.search(r'V\d+[a-z]?[A-Z]', key):
        return 'experimental'
    return 'advanced'


# Validators re-read keys that are read elsewhere; count them only for keys
# nobody else reads (their dictionary paths are also less reliable)
VALIDATOR_FILES = {'checkMeshDict.C'}


def records(root):
    out = {}
    for key, recs in scan(root).items():
        if any(Path(r['file']).name not in VALIDATOR_FILES for r in recs):
            recs = [r for r in recs if Path(r['file']).name not in VALIDATOR_FILES]
        for r in recs:
            fname = Path(r['file']).name
            if fname in NOT_MESHDICT_FILES or r['dict'] in NOT_MESHDICT_DICTS:
                continue
            path = r['path'] or FILE_PATHS.get(fname)
            if path is None:
                path = '?'
            out.setdefault((path, key), []).append(r)
    return out


def merged_entry(path, key, recs, old):
    e = dict(old) if old else {}
    e['key'] = key
    e['path'] = path
    e['readAt'] = sorted({'%s:%d' % (r['file'], r['line']) for r in recs})
    if not old:
        types = {TYPE_MAP.get(r.get('type', ''), r.get('type')) for r in recs if r.get('type')}
        if any(r['call'] in ('subDict', 'isDict') for r in recs):
            types.add('dict')
        e['type'] = sorted(t for t in types if t)[0] if types else 'TODO'
        defaults = sorted({r['default'] for r in recs if r.get('default')})
        if defaults:
            e['default'] = defaults[0] if len(defaults) == 1 else defaults
        e['tier'] = guess_tier(key)
        e['summary'] = 'TODO'
    return {k: e[k] for k in ORDER if k in e} | {k: v for k, v in e.items() if k not in ORDER}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--root', default='source')
    ap.add_argument('--check', action='store_true')
    args = ap.parse_args()

    old = {}
    if SCHEMA.exists():
        for e in yaml.safe_load(SCHEMA.read_text()) or []:
            old[(e['path'], e['key'])] = e
    recs = records(args.root)
    entries = [merged_entry(p, k, recs[(p, k)], old.get((p, k)))
               for (p, k) in sorted(recs)]
    # keep hand-written entries the code does not read directly
    for (p, k), e in sorted(old.items()):
        if (p, k) not in recs:
            e = dict(e)
            e['readAt'] = []
            entries.append({f: e[f] for f in ORDER if f in e})
    entries.sort(key=lambda e: (e['path'], e['key']))
    text = ('# meshDict settings: one entry per key the mesher reads.\n'
            '# Generated readAt lines by tools/schema/make_skeleton.py; all other\n'
            '# fields are hand-written. See docs/GUI_AI_SPEC.md (0.1).\n'
            + yaml.safe_dump(entries, sort_keys=False, width=88))
    if args.check:
        same = SCHEMA.exists() and SCHEMA.read_text() == text
        print('schema up to date' if same else 'schema out of date: run make_skeleton.py')
        sys.exit(0 if same else 1)
    SCHEMA.parent.mkdir(exist_ok=True)
    SCHEMA.write_text(text)
    todo = sum(1 for e in entries if e.get('summary') == 'TODO')
    unknown = sum(1 for e in entries if e['path'] == '?')
    print('%d entries, %d without summary, %d with unknown path' % (len(entries), todo, unknown))


if __name__ == '__main__':
    main()
