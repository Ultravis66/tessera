#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Minimal reader for OpenFOAM dictionaries such as system/meshDict.

Parses into Python values: dictionaries -> dict, ( ... ) lists -> list,
numbers -> int/float, quoted strings and words -> str, "key value;" entries.
Quoted keys keep their quotes ('"orificeRegion.*"'): OpenFOAM treats them as
regular expressions, and writing them back unquoted would silently turn them
into literal names that match nothing.
The FoamFile header is dropped. Directives (#include and similar) are kept as
'#include' keys with their argument; they are not expanded.

    from foamdict import load
    d = load('case/system/meshDict')
"""
import re

TOKEN = re.compile(r'''
    (?P<ws>\s+)
  | (?P<comment>//[^\n]*|/\*.*?\*/)
  | (?P<string>"(?:\\.|[^"\\])*")
  | (?P<punct>[{}();\[\]])
  | (?P<word>[^\s{}();"\[\]]+)
''', re.S | re.X)


# Entries that OpenFOAM also takes as a list of named dictionaries, ( name { ... } name { ... } ); read as the
# dictionary of the same meaning
NAMED_LISTS = ('newPatchNames', 'objectRefinements')


def tokens(text):
    for m in TOKEN.finditer(text):
        kind = m.lastgroup
        if kind in ('ws', 'comment'):
            continue
        yield kind, m.group(kind)


def scalar(word):
    try:
        return int(word)
    except ValueError:
        pass
    try:
        return float(word)
    except ValueError:
        return word


class Parser:
    def __init__(self, text):
        self.toks = list(tokens(text))
        self.i = 0

    def peek(self):
        return self.toks[self.i] if self.i < len(self.toks) else (None, None)

    def take(self):
        tok = self.peek()
        self.i += 1
        return tok

    def value_token(self, kind, tok):
        if kind == 'string':
            return tok[1:-1]
        if tok == '(':
            return self.list_body()
        if tok == '{':
            return self.dict_body()
        return scalar(tok)

    def list_body(self):
        out = []
        while True:
            kind, tok = self.take()
            if tok is None:
                raise ValueError('unterminated list')
            if tok == ')':
                return out
            out.append(self.value_token(kind, tok))

    def dict_body(self, top=False, end='}'):
        d = {}
        while True:
            kind, tok = self.take()
            if tok is None:
                if top:
                    return d
                raise ValueError('unterminated dictionary')
            if tok == end:
                return d
            if tok == ';':
                continue
            # a quoted key is a regular expression in OpenFOAM: keep the quotes
            key = tok
            k2, t2 = self.peek()
            if t2 == '{':
                self.take()
                body = self.dict_body()
                # (a dictionary given twice is one: OpenFOAM merges them, and a value given twice is the last)
                if isinstance(d.get(key), dict):
                    merge(d[key], body)
                else:
                    d[key] = body
                continue
            if key in NAMED_LISTS and t2 == '(' and self.toks[self.i + 2:self.i + 3] == [('punct', '{')]:
                self.take()
                d[key] = self.dict_body(end=')')
                continue
            values = []
            while True:
                k3, t3 = self.take()
                if t3 is None:
                    raise ValueError('missing ; after %s' % key)
                if t3 == ';':
                    break
                if key.startswith('#') and not values:
                    values.append(self.value_token(k3, t3))
                    break
                values.append(self.value_token(k3, t3))
            d[key] = values[0] if len(values) == 1 else values
        return d


def merge(into, more):
    for key, value in more.items():
        if isinstance(value, dict) and isinstance(into.get(key), dict):
            merge(into[key], value)
        else:
            into[key] = value


def loads(text):
    d = Parser(text).dict_body(top=True)
    d.pop('FoamFile', None)
    return d


def load(path):
    with open(path) as f:
        return loads(f.read())


def _fmt(v, indent):
    pad = ' ' * indent
    if isinstance(v, dict):
        lines = ['\n' + pad + '{']
        for k, x in v.items():
            if isinstance(x, dict):
                lines.append(pad + '    ' + k + _fmt(x, indent + 4))
            else:
                lines.append(pad + '    %-23s %s;' % (k, _fmt(x, indent + 4)))
        lines.append(pad + '}')
        return '\n'.join(lines)
    if isinstance(v, list):
        return '( ' + ' '.join(_fmt(x, indent) for x in v) + ' )'
    if isinstance(v, bool):
        return 'true' if v else 'false'
    if isinstance(v, str) and (v == '' or re.search(r'[\s/.]', v)):
        return '"%s"' % v
    return str(v)


def dumps(d, obj='meshDict', location='system'):
    """Write a dictionary back in OpenFOAM format (comments are not kept)."""
    head = ('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
            '    class       dictionary;\n    location    "%s";\n    object      %s;\n}\n\n'
            % (location, obj))
    body = []
    for k, x in d.items():
        if isinstance(x, dict):
            body.append(k + _fmt(x, 0) + '\n')
        else:
            body.append('%-15s %s;' % (k, _fmt(x, 0)))
    return head + '\n'.join(body) + '\n'


# ------------------------------------------------- editing text in place ----
# Change a few entries of a dictionary file and leave everything else (comments,
# banner, layout, order) exactly as it was.

def _spans(text):
    """Entries of the file with their character positions:
    {key: {'kind': 'value'|'dict', 'start', 'end', 'vstart', 'vend' (values),
    'open', 'close', 'children' (dicts)}} (the last of repeated keys)."""
    toks = [(m.group(m.lastgroup), m.start(), m.end()) for m in TOKEN.finditer(text)
            if m.lastgroup not in ('ws', 'comment')]
    i = 0

    def body(end='}'):
        nonlocal i
        entries = {}
        while i < len(toks):
            tok, s, e = toks[i]
            if tok == end:
                i += 1
                return entries, s
            if tok == ';':
                i += 1
                continue
            key, ks = tok, s
            i += 1
            if i < len(toks) and toks[i][0] == '{':
                op = toks[i][1]
                i += 1
                sub, close = body()
                entries[key] = {'kind': 'dict', 'start': ks, 'end': close + 1, 'open': op,
                                'close': close, 'children': sub}
                continue
            if key in NAMED_LISTS and i + 2 < len(toks) and toks[i][0] == '(' and toks[i + 2][0] == '{':
                op = toks[i][1]                         # ( name { ... } ... ); a new name goes before the ')'
                i += 1
                sub, close = body(')')
                stop = close + 1
                if i < len(toks) and toks[i][0] == ';':
                    stop = toks[i][2]
                    i += 1
                entries[key] = {'kind': 'dict', 'start': ks, 'end': stop, 'open': op,
                                'close': close, 'children': sub}
                continue
            if key.startswith('#'):                     # directive: one argument, no ;
                end = toks[i][2] if i < len(toks) else e
                i += 1
                entries[key] = {'kind': 'value', 'start': ks, 'vstart': toks[i - 1][1], 'vend': end, 'end': end}
                continue
            vs = toks[i][1] if i < len(toks) else e
            depth = 0
            while i < len(toks):
                t3 = toks[i][0]
                if t3 in ('(', '['):
                    depth += 1
                elif t3 in (')', ']'):
                    depth -= 1
                elif t3 == ';' and depth <= 0:
                    break
                i += 1
            semi = toks[i][1] if i < len(toks) else len(text)
            i += 1
            entries[key] = {'kind': 'value', 'start': ks, 'vstart': vs, 'vend': semi, 'end': semi + 1}
        return entries, len(text)

    return body()[0]


def _line_start(text, pos):
    return text.rfind('\n', 0, pos) + 1


def _indent_at(text, pos):
    ls = _line_start(text, pos)
    return len(text[ls:pos]) - len(text[ls:pos].lstrip(' '))


def _entry_text(key, value, indent):
    pad = ' ' * indent
    if isinstance(value, dict):
        return pad + key + _fmt(value, indent).replace('\n', '\n', 1)
    return pad + '%-*s %s;' % (max(15 if indent == 0 else 23, len(key)), key, _fmt(value, indent))


def _nested(parts, value):
    for p in reversed(parts[1:]):
        value = {p: value}
    return parts[0], value


def _edit_one(text, parts, value):
    node, parent = _spans(text), None
    for depth, key in enumerate(parts):
        last = depth == len(parts) - 1
        info = node.get(key)
        if info is None:
            if value is None:
                return text
            k, v = _nested(parts[depth:], value)
            if parent is None:                                  # top level: after the last entry
                ends = [x['end'] for x in node.values()]
                at = max(ends) if ends else len(text)
                eol = text.find('\n', at)
                at = len(text) if eol < 0 else eol
                return text[:at] + '\n' + _entry_text(k, v, 0) + text[at:]
            close = parent['close']
            ls = _line_start(text, close)
            if text[ls:close].strip() == '':                    # '}' on its own line
                kids = list(parent['children'].values())
                ind = _indent_at(text, kids[0]['start']) if kids else _indent_at(text, close) + 4
                return text[:ls] + _entry_text(k, v, ind) + '\n' + text[ls:]
            return text[:close] + ' ' + _entry_text(k, v, 0) + ' ' + text[close:]
        if last:
            if value is None:                                   # remove the entry (and its line)
                s, e = info['start'], info['end']
                ls = _line_start(text, s)
                eol = text.find('\n', e)
                if text[ls:s].strip() == '' and (eol < 0 or text[e:eol].strip() == ''):
                    return text[:ls] + text[(len(text) if eol < 0 else eol + 1):]
                return text[:s] + text[e:]
            if info['kind'] == 'value' and not isinstance(value, dict):
                return text[:info['vstart']] + _fmt(value, _indent_at(text, info['start'])) + text[info['vend']:]
            ind = _indent_at(text, info['start'])
            return text[:info['start']] + _entry_text(key, value, ind).lstrip(' ') + text[info['end']:]
        if info['kind'] != 'dict':                              # a value where a dictionary is needed
            if value is None:
                return text
            k, v = _nested(parts[depth:], value)
            return text[:info['start']] + _entry_text(k, v, _indent_at(text, info['start'])).lstrip(' ') + text[info['end']:]
        node, parent = info['children'], info
    return text


def edit_text(text, edits):
    """Apply {path: value} edits (path 'a/b/c', value None removes) to the
    text of a dictionary file, changing only those entries."""
    for dotted, value in edits.items():
        parts = [x for x in (dotted.split('/') if '/' in dotted else dotted.split('.')) if x]
        text = _edit_one(text, parts, value)
    return text


if __name__ == '__main__':
    import json
    import sys
    print(json.dumps(load(sys.argv[1]), indent=1))
