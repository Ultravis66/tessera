#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Merge hand-written documentation into schema/meshDict.schema.yaml.

Docs live in schema/docs/*.yaml as {"<path> <key>": {field: value}} maps, so
they can be reviewed and extended separately from the generated fields.
Entries listed in docs but not read by the code (e.g. roles looked up by
name) are added with readAt [] and must say so in 'readBy'.

    tools/schema/apply_docs.py
"""
from pathlib import Path

import yaml

SCHEMA = Path('schema/meshDict.schema.yaml')
DOCS = Path('schema/docs')
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_skeleton import ORDER  # noqa: E402


def main():
    text = SCHEMA.read_text()
    header = ''.join(l for l in text.splitlines(True) if l.startswith('#'))
    entries = yaml.safe_load(text)
    index = {(e['path'], e['key']): e for e in entries}
    n = 0
    for f in sorted(DOCS.glob('*.yaml')):
        for name, fields in (yaml.safe_load(f.read_text()) or {}).items():
            path, key = name.split(' ', 1)
            e = index.get((path, key))
            if e is None:
                e = {'key': key, 'path': path, 'readAt': []}
                entries.append(e)
                index[(path, key)] = e
            e.update(fields)
            n += 1
    entries = [{k: e[k] for k in ORDER if k in e} for e in entries]
    entries.sort(key=lambda e: (e['path'], e['key']))
    SCHEMA.write_text(header + yaml.safe_dump(entries, sort_keys=False, width=88))
    todo = sum(1 for e in entries if e.get('summary') == 'TODO')
    print('applied %d docs; %d entries, %d still TODO' % (n, len(entries), todo))


if __name__ == '__main__':
    main()
