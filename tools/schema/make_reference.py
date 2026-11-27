#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Write docs/MESHDICT_REFERENCE.md from schema/meshDict.schema.yaml: every
setting, grouped by GUI tab, with type, units, default and meaning.

    tools/schema/make_reference.py           # write
    tools/schema/make_reference.py --check   # exit 1 if out of date
"""
import argparse
import sys
from collections import defaultdict
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[2]
SCHEMA = ROOT / 'schema' / 'meshDict.schema.yaml'
OUT = ROOT / 'docs' / 'MESHDICT_REFERENCE.md'
TAB_ORDER = ['Geometry', 'Mesh size', 'Refinement', 'Boundary layers', 'Patches', 'Quality',
             'Workflow', 'Experimental']


def cell(v):
    if v is None:
        return ''
    if isinstance(v, dict):
        return ', '.join('%s %s' % (k, x) for k, x in v.items())
    if isinstance(v, list):
        return ' '.join(str(x) for x in v)
    return str(v).replace('|', '/').replace('\n', ' ').strip()


def render():
    entries = yaml.safe_load(SCHEMA.read_text())
    by_tab = defaultdict(list)
    for e in entries:
        by_tab[e.get('tab', 'Other')].append(e)
    tabs = sorted(by_tab, key=lambda t: (TAB_ORDER.index(t) if t in TAB_ORDER else 99, t))
    out = ['# meshDict settings reference', '',
           'Generated from `schema/meshDict.schema.yaml` by `tools/schema/make_reference.py`;',
           'do not edit by hand. %d settings. `<name>` stands for a patch or object name.' % len(entries),
           'For how the settings work together, see [MESHDICT.md](MESHDICT.md).', '']
    for tab in tabs:
        out += ['## ' + tab, '', '| Setting | Type | Units | Default | Meaning |', '|---|---|---|---|---|']
        for e in sorted(by_tab[tab], key=lambda e: (e['path'], e['key'])):
            name = (e['path'].rstrip('/') + '/' + e['key']).lstrip('/')
            meaning = cell(e.get('summary'))
            if e.get('values'):
                meaning += ' Choices: ' + ', '.join('`%s`' % k for k in e['values']) + '.'
            if e.get('tier') == 'experimental':
                meaning = '*(experimental)* ' + meaning
            out.append('| `%s` | %s | %s | %s | %s |' % (
                name, cell(e.get('type')), cell(e.get('units')), cell(e.get('default')), meaning))
        out.append('')
    return '\n'.join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--check', action='store_true')
    args = ap.parse_args()
    text = render()
    if args.check:
        same = OUT.exists() and OUT.read_text() == text
        print('reference up to date' if same else 'reference out of date: run make_reference.py')
        sys.exit(0 if same else 1)
    OUT.write_text(text)
    print('wrote %s' % OUT)


if __name__ == '__main__':
    main()
