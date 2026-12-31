#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Find every dictionary key the mesher's C++ reads.

Scans source/ (without lnInclude) for calls such as
    dict.found("key"), dict.lookup("key"), dict.lookupOrDefault<T>("key", d),
    dict.subDict("key"), dict.isDict("key"), dict.readIfPresent("key", x)
and prints one JSON record per key with every place it is read: file, line,
the dictionary variable, the call, the template type and the default value.

Used to build and check schema/meshDict.schema.yaml.

    tools/schema/scan_keys.py [--root source] > keys.json
"""
import argparse
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

KEY_CALL = (
    r'(?P<method>found|lookup|lookupOrDefault|lookupOrAddDefault|subDict|'
    r'isDict|readIfPresent|optionalSubDict|subOrEmptyDict)'
    r'\s*(?:<\s*(?P<type>[^>]+?)\s*>)?\s*\(\s*"(?P<key>[A-Za-z_][A-Za-z0-9_]*)"'
)
CALL = re.compile(r'(?P<var>[A-Za-z_][A-Za-z0-9_]*(?:\(\))?)\s*(?:\.|->)\s*' + KEY_CALL)
CHAINED_CALL = re.compile(r'\s*\)\s*(?:\.|->)\s*' + KEY_CALL)


# readScalar(dict.lookup("k")), Switch(dict.lookup("k")), ...: the type
WRAPPER = re.compile(
    r'\b(readScalar|readLabel|readBool|Switch|word|wordList|wordReList|scalar|label|'
    r'vector|point|fileName|labelList|scalarList|List<Pair<word>>|List<wordList>)'
    r'\s*\(\s*(?:\n\s*)*\Z'
)
WRAPPER_TYPES = {
    'readScalar': 'scalar', 'scalar': 'scalar', 'readLabel': 'label', 'label': 'label',
    'readBool': 'bool', 'Switch': 'bool', 'word': 'word', 'fileName': 'word',
    'wordList': 'wordList', 'wordReList': 'wordList', 'vector': 'vector', 'point': 'vector',
    'labelList': 'labelList', 'scalarList': 'scalarList',
    'List<Pair<word>>': 'patchPairList', 'List<wordList>': 'patchPairList',
}


def strip_comments(text):
    """Blank out comments, keeping line numbers and string literals."""
    out, i, n = [], 0, len(text)
    while i < n:
        c = text[i]
        if c == '"':
            j = i + 1
            while j < n and text[j] != '"':
                j += 2 if text[j] == '\\' else 1
            out.append(text[i:j + 1])
            i = j + 1
        elif text.startswith('//', i):
            j = text.find('\n', i)
            j = n if j < 0 else j
            out.append(' ' * (j - i))
            i = j
        elif text.startswith('/*', i):
            j = text.find('*/', i + 2)
            j = n if j < 0 else j + 2
            out.append(re.sub(r'[^\n]', ' ', text[i:j]))
            i = j
        else:
            out.append(c)
            i += 1
    return ''.join(out)


def default_arg(text, pos):
    """Text of the second argument of the call whose key ends at pos."""
    depth, i, start = 0, pos, None
    while i < len(text):
        c = text[i]
        if c in '([{':
            depth += 1
        elif c in ')]}':
            if depth == 0:
                break
            depth -= 1
        elif c == ',' and depth == 0 and start is None:
            start = i + 1
        i += 1
    if start is None:
        return None
    return ' '.join(text[start:i].split())


# (a reference, or a copy; with a test before it: x.isDict("a") ? x.subDict("a") : dictionary())
ASSIGN = re.compile(
    r'dictionary(?:\s*&\s*|\s+)(?P<var>[A-Za-z_][A-Za-z0-9_]*)\s*(?:=|\()\s*'
    r'(?:[A-Za-z_][A-Za-z0-9_]*(?:\(\))?\s*(?:\.|->)\s*(?:isDict|found)\s*\(\s*"[A-Za-z0-9_]+"\s*\)\s*\?\s*)?'
    r'(?P<parent>[A-Za-z_][A-Za-z0-9_]*(?:\(\))?)\s*(?:\.|->)\s*'
    r'(?:subDict|optionalSubDict|subOrEmptyDict)\s*\(\s*'
    r'(?:"(?P<key>[A-Za-z_][A-Za-z0-9_]*)"|(?P<expr>[^)]+))'
)
ROOTS = {'meshDict_', 'meshDict', 'meshDictPtr_', 'meshDict()'}


HINT = re.compile(r'//\s*schema-path:\s*(\w+)\s*=\s*(\S+)')


def dict_path(text, var, pos, depth=0, hints=None):
    """Dictionary path of variable var at pos: the nearest earlier
    'dictionary& var = parent.subDict("key")' in the same file, followed up
    to meshDict. '<name>' stands for a key chosen at run time (a patch).
    A comment '// schema-path: var = /a/b' in the file names the path of a
    dictionary that arrives from elsewhere (a function argument)."""
    if var in ROOTS:
        return []
    if hints and var in hints:
        return [x for x in hints[var].split('/') if x]
    if depth > 8:
        return None
    best = None
    for m in ASSIGN.finditer(text, 0, pos):
        if m.group('var') == var:
            best = m
    if best is None:
        return None
    parent = dict_path(text, best.group('parent'), best.start(), depth + 1, hints)
    if parent is None:
        return None
    return parent + [best.group('key') or '<name>']


def dictionary_calls(text, hints):
    """Report both the subdictionary and any lookups directly chained to it."""
    for m in CALL.finditer(text):
        var = m.group('var')
        path = dict_path(text, var, m.start(), hints=hints)
        start = m.start()
        yield m, var, path, start
        while m.group('method') in ('subDict', 'optionalSubDict', 'subOrEmptyDict'):
            if path is not None:
                path = path + [m.group('key')]
            m = CHAINED_CALL.match(text, m.end())
            if not m:
                break
            yield m, var, path, start


def scan(root):
    keys = defaultdict(list)
    for path in sorted(Path(root).rglob('*')):
        if path.suffix not in ('.C', '.H') or 'lnInclude' in path.parts:
            continue
        raw = path.read_text(errors='replace')
        hints = dict(HINT.findall(raw))
        text = strip_comments(raw)
        for m, var, dpath, start in dictionary_calls(text, hints):
            rec = {
                'file': str(path),
                'line': text.count('\n', 0, m.start('method')) + 1,
                'dict': var,
                'call': m.group('method'),
            }
            rec['path'] = None if dpath is None else '/' + '/'.join(dpath)
            if m.group('type'):
                rec['type'] = m.group('type')
            else:
                wrapped = WRAPPER.search(text[max(0, start - 80):start])
                if wrapped:
                    rec['type'] = WRAPPER_TYPES[wrapped.group(1)]
            if m.group('method') in ('lookupOrDefault', 'lookupOrAddDefault'):
                rec['default'] = default_arg(text, m.end())
            keys[m.group('key')].append(rec)
    return keys


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--root', default='source')
    args = ap.parse_args()
    keys = scan(args.root)
    json.dump({k: keys[k] for k in sorted(keys)}, sys.stdout, indent=1)
    print()


if __name__ == '__main__':
    main()
