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
4. only Offset layers overrides an explicit disabled cut-cell switch.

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

    settings = {'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers'}}
    for method in ('offsetLayers', 'legacyEnhanced', 'constraintPlanner'):
        settings['boundaryLayers']['boundaryLayerArchitecture'] = method
        for value in (None, False, 0, 'no', 'off', True, 'yes'):
            settings['cutCell'] = {} if value is None else {'enabled': value}
            effective_cut_warnings = [
                f for f in validate(settings, schema)
                if f['setting'] == '/cutCell/enabled' and f['level'] == 'warning'
                and 'requires cut cells' in f['message']
            ]
            expect_warning = method == 'offsetLayers' and value in (False, 0, 'no', 'off')
            if bool(effective_cut_warnings) != expect_warning:
                failures.append('unexpected cut-cell override warning for %s with enabled=%r' % (method, value))
    print('4. checked cut-cell switch overrides')

    print('FAIL: ' + '; '.join(failures) if failures else 'schema checks OK')
    sys.exit(1 if failures else 0)


if __name__ == '__main__':
    main()
