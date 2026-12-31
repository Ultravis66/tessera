#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Schema checks (run with the regression suite):

1. schema/meshDict.schema.yaml matches the keys the code reads
   (tools/schema/make_skeleton.py --check), and docs/MESHDICT_REFERENCE.md
   matches the schema;
2. every basic/advanced setting has a type, a tab and a summary
   (experimental ones may still be undocumented);
3. the regression cases' meshDicts have no type or range errors
   (dead keys are reported, not failed);
4. every layer method but original legacy goes with the cut-cell switch on, off or left out.

    python3 tests/schema/check_schema.py
"""
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools' / 'schema'))
import yaml  # noqa: E402
from foamdict import load  # noqa: E402
from validate import Schema, validate  # noqa: E402


def main():
    failures = []

    r = subprocess.run([sys.executable, 'tools/schema/make_skeleton.py', '--check'],
                       cwd=ROOT, capture_output=True, text=True)
    print('1. ' + r.stdout.strip())
    if r.returncode:
        failures.append('schema out of date')

    r = subprocess.run([sys.executable, 'tools/schema/make_reference.py', '--check'],
                       cwd=ROOT, capture_output=True, text=True)
    print('1b. ' + r.stdout.strip())
    if r.returncode:
        failures.append('docs/MESHDICT_REFERENCE.md out of date')

    entries = yaml.safe_load((ROOT / 'schema' / 'meshDict.schema.yaml').read_text())
    missing = [e['path'].rstrip('/') + '/' + e['key'] for e in entries
               if e.get('tier') != 'experimental'
               and (e.get('summary') in (None, 'TODO') or e.get('type') in (None, 'TODO')
                    or not e.get('tab'))]
    print('2. %d basic/advanced settings, %d undocumented; %d experimental undocumented'
          % (sum(e.get('tier') != 'experimental' for e in entries), len(missing),
             sum(e.get('tier') == 'experimental' and e.get('summary') == 'TODO'
                 for e in entries)))
    for m in missing:
        print('   undocumented: ' + m)
    if missing:
        failures.append('undocumented settings')

    schema = Schema()
    # Chained readers and optional settings must survive schema regeneration.
    # A retained hand-written entry alone can hide the loss of its actual reader.
    for path, key in [('/boundaryLayers', 'localLayerRepair'),
                      ('/boundaryLayers', 'repairBudget'),
                      ('/cutCell', 'optimiseVolume'),
                      ('/boundaryLayers', 'preserveFirstLayer'),
                      ('/boundaryLayers', 'compareSheetRecovery'),
                      ('/boundaryLayers', 'repairLayerRows')]:
        if not schema.index.get((path, key), {}).get('readAt'):
            failures.append('missing reader for %s/%s' % (path, key))
    for path, key in [('/cutCell', 'optimiseVolume'), ('/boundaryLayers', 'repairLayerRows')]:
        if 'default' in schema.index.get((path, key), {}):
            failures.append('static default for dependent setting %s/%s' % (path, key))
    for md in sorted((ROOT / 'tests').glob('**/system/meshDict')):
        fs = validate(load(md), schema)
        bad = [f for f in fs if f['level'] == 'error' and 'not read' not in f['message']]
        dead = [f for f in fs if 'not read' in f['message']]
        print('3. %-55s %d type/range errors, %d dead keys'
              % (md.relative_to(ROOT), len(bad), len(dead)))
        for f in bad:
            print('   %s: %s' % (f['setting'], f['message']))
        if bad:
            failures.append(str(md))

    for method in ('offsetLayers', 'legacyEnhanced', 'constraintPlanner', 'legacy'):
        for value in (None, False, 0, 'no', 'off', True, 'yes'):
            settings = {'boundaryLayers': {'boundaryLayerArchitecture': method, 'nLayers': 0},
                        'cutCell': {} if value is None else {'enabled': value}}
            found = [f['message'] for f in validate(settings, schema)
                     if f['setting'] == '/cutCell/enabled' or 'cut cells' in f['message']]
            if bool(found) != (method == 'legacy' and value in (True, 'yes')):
                failures.append('unexpected findings for %s with enabled=%r: %s' % (method, value, found))
    print('4. checked layer methods with the cut-cell switch')

    sheet = {'heightFirstQualityRepair': True, 'compareSheetRecovery': True}
    cap = {'useHardBLBLCapVertexInsertion': True}
    offset = {'boundaryLayerArchitecture': 'offsetLayers', 'preserveFirstLayer': True,
              'nLayers': 3, 'maxFirstLayerThickness': 0.001}
    for bl, expected in [
        (sheet, set(sheet)),
        (dict(sheet, preRefBLAutoRepair='yes'), set()),
        (cap, set(cap)),
        (dict(cap, useHardBLBLCapCells='yes', useHardBLBLReducedCells=True), set()),
        ({'preserveFirstLayer': True}, {'preserveFirstLayer'}),
        (offset, set()),
        (dict(offset, repairLayerRows='on'), {'repairLayerRows'}),
    ]:
        warnings = {f['setting'].split('/')[-1] for f in validate({'boundaryLayers': bl}, schema)
                    if f['level'] == 'warning' and f['setting'].startswith('/boundaryLayers/')}
        if warnings != expected:
            failures.append('unexpected repair dependency warnings for %s: %s' % (bl, warnings))
    for active in (False, True):
        for flag in (True, False, 'off'):
            settings = dict(boundaryLayers=dict(sheet, preRefBLAutoRepair=True),
                            cutCell=dict(enabled=active, wallCheck=flag))
            warning = any(f['setting'].endswith('/compareSheetRecovery') and 'wallCheck' in f['message']
                          for f in validate(settings, schema))
            if warning != (active and flag is not True):
                failures.append('wall measurement prerequisite incorrect for %s' % settings)
    print('5. checked sheet and offset repair prerequisites')

    print('FAIL: ' + '; '.join(failures) if failures else 'schema checks OK')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
