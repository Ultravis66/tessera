#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""OpenFOAM dictionaries as text: find, set, add and remove entries and leave every other character as it is.

foamdict.py turns a dictionary into Python values; what it cannot express (macros, #calc, #codeStream, dimensions, words
with brackets such as div(phi,U)) would be lost on the way back. Here the text stays the text: the file is only cut into
its entries, the way OpenFOAM does it, and an edit replaces the characters of one entry.

    get(text, 'solvers/p/relTol')                  -> '0.01' (the text of the value), None when it is not there
    set_value(text, ['divSchemes', 'div(phi,U)'], 'Gauss upwind')
    merge(text, ['functions'], 'probes1 { type probes; ... }')      the entries of a piece of text put into a dictionary
    remove(text, ['functions', 'probes1'])
    problems(text)                                 -> [(line, what is wrong)]: brackets, quotes, a missing ;

A path is a list of names (or one string with / between them, for names without a /). Read as OpenFOAM does:
  - "(U|k)" in quotes is a pattern: get() falls back on it, the last one first, when no entry has the name itself;
    set_value() writes an entry of its own beside it, with what the pattern gave (an entry goes before a pattern).
  - a dictionary given twice is one, and of a value given twice the last one counts.
  - $name; and #include, #includeFunc, #calc, #codeStream, #if ... are kept where they are and not carried out. What they
    bring in is not seen: found() tells an entry that is not in the text from one that may come from there.
"""
import re

SPACE, STOP = ' \t\r\n\f\v', '{}();"'
KEY = re.compile(r'\S')


class TextError(ValueError):
    pass


class Entry:
    """One entry: kind 'value', 'dict', 'directive' (#include ...) or 'macro' ($name;). start..end is all of it,
    vstart..vend the value, open and close the brackets of a dictionary."""
    __slots__ = ('key', 'kind', 'start', 'end', 'vstart', 'vend', 'open', 'close', 'children')

    def __init__(self, key, kind, start):
        self.key, self.kind, self.start = key, kind, start
        self.end = self.vstart = self.vend = self.open = self.close = None
        self.children = []


def line_of(text, pos):
    return text.count('\n', 0, pos) + 1


def _skip(t, i, faults=None):
    """The next place that is neither space nor comment."""
    n = len(t)
    while i < n:
        c = t[i]
        if c in SPACE:
            i += 1
        elif t.startswith('//', i):
            j = t.find('\n', i)
            i = n if j < 0 else j + 1
        elif t.startswith('/*', i):
            j = t.find('*/', i + 2)
            if j < 0:
                if faults is not None:
                    faults.append((i, 'a comment /* is not closed by */'))
                return n
            i = j + 2
        else:
            break
    return i


def _token(t, i, faults=None):
    """End of the token that starts at i (no space, no comment there)."""
    n, c = len(t), t[i]
    if c == '"':
        j = i + 1
        while j < n and t[j] != '"':
            j += 2 if t[j] == '\\' else 1
        if j >= n and faults is not None:
            faults.append((i, 'a text in quotes is not closed'))
        return min(j + 1, n)
    if t.startswith('#{', i):
        j = t.find('#}', i + 2)
        if j < 0:
            if faults is not None:
                faults.append((i, 'a piece of code #{ is not closed by #}'))
            return n
        return j + 2
    if t.startswith('${', i) or t.startswith('#${', i):
        depth = 0                                     # ${a}, and ${${a}b}
        for j in range(i, n):
            depth += {'{': 1, '}': -1}.get(t[j], 0)
            if t[j] == '}' and depth == 0:
                return j + 1
        return n
    if c in '{}();[]':
        return i + 1
    # a word: its own brackets belong to it, as in div(phi,U)
    j, depth, square = i, 0, 0
    while j < n:
        c = t[j]
        if c == '(':
            depth += 1
        elif c == ')':
            if depth == 0:
                break
            depth -= 1
        elif c == '[':
            square += 1
        elif c == ']':
            if square == 0:
                break
            square -= 1
        elif c in SPACE or c in '{};"' or t.startswith('//', j) or t.startswith('/*', j):
            break
        j += 1
    return max(j, i + 1)


def _value_end(t, i, faults=None, key=''):
    """(place of the ; that ends the value starting at i, or of what ends it without one; whether the ; is there)"""
    n, stack, start = len(t), [], i
    while True:
        i = _skip(t, i, faults)
        if i >= n:
            break
        c = t[i]
        if c == ';' and not stack:
            return i, True
        if c in '([{':
            stack.append((c, i))
        elif c in ')]}':
            if not stack:
                break
            if stack[-1][0] != {')': '(', ']': '[', '}': '{'}[c]:
                if faults is not None:
                    faults.append((stack[-1][1], 'the bracket %s of "%s" is closed by %s (line %d)' % (stack[-1][0], key, c, line_of(t, i))))
                return i, False
            stack.pop()
        i = _token(t, i, faults)
    if faults is not None:
        if stack:
            faults.append((stack[-1][1], 'the bracket %s of "%s" is not closed' % (stack[-1][0], key)))
        else:
            faults.append((start, 'the entry "%s" has no ; at its end' % key))
    return i, False


def _directive_end(t, i, faults=None):
    """A directive (#include "x", #includeFunc name(a, b=(1 2)), #if ..., #remove (a b)) goes on to the end of its line, or
    further while a bracket is open."""
    n, depth = len(t), 0
    m = re.compile(r'#(\w+)').match(t, i)
    i = m.end() if m else i + 1
    while i < n:
        c = t[i]
        if c == '\n' and depth == 0:
            # (the arguments of #includeFunc name may begin on the next line)
            j = _skip(t, i)
            if not (m and m.group(1) in ('includeFunc', 'includeModel', 'includeConstraint') and j < n and t[j] == '(' and '(' not in t[m.end():i]):
                return i
            i = j
            continue
        if t.startswith('//', i) or t.startswith('/*', i):
            if depth == 0 and t.startswith('//', i):
                return i
            i = _skip(t, i, faults)
            continue
        if c in SPACE:
            i += 1
            continue
        if c == '"' or t.startswith('#{', i):
            i = _token(t, i, faults)
            continue
        if c in '([{':
            depth += 1
        elif c in ')]}':
            if depth == 0:
                return i
            depth -= 1
        elif c == ';' and depth == 0:
            return i + 1
        i += 1
    return n


def _entries(t, i, faults, top):
    out, n = [], len(t)
    while True:
        i = _skip(t, i, faults)
        if i >= n:
            return out, n, False
        c = t[i]
        if c == '}':
            if top:
                faults.append((i, 'a } without a {'))
                i += 1
                continue
            return out, i, True
        if c in ';':
            i += 1
            continue
        if c == '#' and not t.startswith('#{', i):
            e = Entry(re.compile(r'#\w*').match(t, i).group(0), 'directive', i)
            e.vstart = i + len(e.key)
            e.end = e.vend = _directive_end(t, i, faults)
            out.append(e)
            i = e.end
            continue
        j = _token(t, i, faults)
        e = Entry(t[i:j], 'value', i)
        if c in '()[]{':
            # a list (or a dictionary) without a name, as in polyMesh/boundary: taken as one piece
            e.key = ''
            j = i
            if c in ')]':
                faults.append((i, 'a %s without its partner' % c))
                i += 1
                continue
        k = _skip(t, j, faults)
        if e.key and k < n and t[k] == '{':
            e.kind, e.open = 'dict', k
            e.children, e.close, closed = _entries(t, k + 1, faults, False)
            if not closed:
                faults.append((k, 'the { of "%s" is not closed' % e.key))
            e.vstart, e.vend, e.end = k, min(e.close + 1, n), min(e.close + 1, n)
            out.append(e)
            i = e.end
            continue
        if e.key.startswith('$'):
            e.kind = 'macro'
            # $name; or $name alone on its line
            if k < n and t[k] == ';':
                e.vstart, e.vend, e.end = j, j, k + 1
                out.append(e)
                i = e.end
                continue
            if '\n' in t[j:k] or k >= n or t[k] == '}':
                e.vstart = e.vend = e.end = j
                out.append(e)
                i = j
                continue
        if not e.key and c in '({[':
            q, depth = i, 0
            while q < n:
                q = _skip(t, q, faults)
                if q >= n:
                    break
                if t[q] in '([{':
                    depth += 1
                elif t[q] in ')]}':
                    depth -= 1
                q = _token(t, q, faults)
                if depth == 0:
                    break
            e.vstart, e.vend, e.end = i, q, q
            out.append(e)
            i = q
            continue
        if re.fullmatch(r'\d+', e.key) and k < n and t[k] == '(':
            i = j                                     # the length before a list without a name
            continue
        e.vstart = k
        at, semi = _value_end(t, k, faults, e.key)
        e.vend = len(t[:at].rstrip()) if at > k else k
        e.vend = max(e.vend, min(k, at))
        e.end = at + 1 if semi else at
        out.append(e)
        i = max(e.end, i + 1)


def parse(text, faults=None):
    """The entries of a dictionary file (or of a piece of one)."""
    return _entries(text, 0, faults if faults is not None else [], True)[0]


def problems(text):
    faults = []
    parse(text, faults)
    seen, out = set(), []
    for pos, what in sorted(faults, key=lambda f: f[0]):
        if what not in seen:
            seen.add(what)
            out.append((line_of(text, pos), what))
    return out


def path_of(path):
    return [p for p in path.split('/') if p] if isinstance(path, str) else list(path)


def is_pattern(key):
    return len(key) > 1 and key[0] == '"' and re.search(r'[.*+?|()\[\]\\^$]', key) is not None


def same(key, name):
    return key == name or key.strip('"') == name.strip('"') and is_pattern(key) == is_pattern(name)


def matches(key, name):
    """Does the pattern key stand for the entry name?"""
    if not is_pattern(key):
        return False
    try:
        return re.fullmatch(key[1:-1].replace('\\\\', '\\'), name.strip('"')) is not None
    except re.error:
        return False


def _named(children, name):
    return [e for e in children if e.kind in ('value', 'dict') and same(e.key, name)]


def _find(text, path):
    """The last entry with this path by its own names, and the dictionaries on the way: (entry or None, [entries])."""
    def walk(children, parts):
        for e in reversed(_named(children, parts[0])):
            if len(parts) == 1:
                return [e]
            if e.kind == 'dict':
                r = walk(e.children, parts[1:])
                if r:
                    return [e] + r
        return None
    way = walk(parse(text), path)
    return (way[-1], way[:-1]) if way else (None, [])


def found(text, path):
    """'own' when the entry stands there by its name, 'pattern' when a pattern gives it, 'maybe' when a macro or an
    #include on the way could bring it, else None."""
    path = path_of(path)
    if _find(text, path)[0] is not None:
        return 'own'
    if get(text, path) is not None:
        return 'pattern'
    level = parse(text)
    for i, name in enumerate(path):
        if any(e.kind in ('directive', 'macro') for e in level):
            return 'maybe'
        nxt = [e for e in _named(level, name) if e.kind == 'dict'] or [e for e in level if e.kind == 'dict' and matches(e.key, name)]
        if not nxt or i == len(path) - 1:
            return None
        level = nxt[-1].children
    return None


def get(text, path):
    """The text of a value (or of a dictionary, with its brackets), a name before a pattern, as OpenFOAM looks it up."""
    path = path_of(path)

    def walk(children, parts):
        name = parts[0]
        own = list(reversed(_named(children, name)))
        for cands in (own, [e for e in reversed(children) if e.kind in ('value', 'dict') and matches(e.key, name)]):
            for e in cands:
                if len(parts) == 1:
                    return e
                if e.kind == 'dict':
                    r = walk(e.children, parts[1:])
                    if r is not None:
                        return r
            if cands and cands is own and len(parts) > 1:
                return None
        return None
    e = walk(parse(text), path)
    return None if e is None else text[e.vstart:e.vend]


def _line_start(t, pos):
    return t.rfind('\n', 0, pos) + 1


def _indent(t, pos):
    line = t[_line_start(t, pos):pos]
    return len(line) - len(line.lstrip(' \t')) if line.strip() == '' else len(line) - len(line.lstrip(' \t'))


def indented(piece, by):
    """A piece of text moved in by so many spaces (its own common indent taken off). Code between #{ and #} goes with it."""
    lines = piece.strip('\n').splitlines()
    own = min([len(x) - len(x.lstrip(' ')) for x in lines[1:] if x.strip()] or [0])
    first = min(own, len(lines[0]) - len(lines[0].lstrip(' '))) if lines else 0
    own = first if len(lines) < 2 or lines[0].startswith(' ') else own
    if lines and not lines[0].startswith(' '):
        own = 0 if any(x.strip() and not x.startswith(' ') for x in lines[1:]) else 0
    return '\n'.join((' ' * by + x[own:]).rstrip() if x.strip() else '' for x in lines)


def entry_text(key, value, indent=0):
    """key and value as OpenFOAM writes them: 'key   value;' or 'key { ... }' on lines of its own."""
    pad, v = ' ' * indent, value.strip()
    if v.startswith('{') and v.endswith('}'):
        inner = v[1:-1].strip('\n')
        if '\n' not in v:
            parts = parse(v[1:-1])
            inner = '\n'.join(entry_text(e.key, v[1:-1][e.vstart:e.vend]) if e.kind in ('value', 'dict') else v[1:-1][e.start:e.end].strip() for e in parts)
        body = _flush(inner)
        return '%s%s\n%s{\n%s%s}' % (pad, key, pad, (indented(body, indent + 4) + '\n') if body.strip() else '', pad)
    return '%s%s %s;' % (pad, key.ljust(15), v) if v else '%s%s;' % (pad, key)


def _flush(piece):
    """The piece with the indent its lines have in common taken off."""
    lines = piece.strip('\n').splitlines()
    own = min([len(x) - len(x.lstrip(' ')) for x in lines if x.strip()] or [0])
    return '\n'.join(x[own:].rstrip() for x in lines)


def _insert(text, holder, new):
    """new(indent) put at the end of the dictionary holder (None: of the file)."""
    if holder is None:
        ents = parse(text)
        at = ents[-1].end if ents else len(text)
        eol = text.find('\n', at)
        rest = text[at:eol if eol >= 0 else len(text)]
        at = at if rest.strip() and not rest.strip().startswith('//') else (len(text) if eol < 0 else eol)
        return text[:at] + '\n\n' + new(0) + text[at:]
    close = holder.close
    ls = _line_start(text, close)
    kids = [e for e in holder.children]
    ind = _indent(text, holder.start) + 4
    if kids and text[_line_start(text, kids[-1].start):kids[-1].start].strip() == '':
        ind = _indent(text, kids[-1].start)
    if text[ls:close].strip() == '':
        return text[:ls] + new(ind) + '\n' + text[ls:]
    # all on one line: { a 1; }
    base = _indent(text, holder.start)
    return text[:close].rstrip() + '\n' + new(base + 4) + '\n' + ' ' * base + text[close:]


def set_value(text, path, value):
    """The entry set to value (text; a dictionary in its brackets). What is missing on the way is made. Where a pattern
    gave the dictionary ("(U|k)" for solvers/U), an entry of its own is made with what the pattern has."""
    path = path_of(path)
    if not path:
        raise TextError('no entry named')
    value = value.strip()
    if value.endswith(';') and not value.startswith('{'):
        value = value[:-1].rstrip()
    e, way = _find(text, path)
    if e is not None:
        ind = _indent(text, e.start)
        if e.kind == 'value' and not (value.startswith('{') and value.endswith('}')):
            head = text[e.start + len(e.key):e.vstart]
            return text[:e.vstart] + ('' if head else ' ') + value + text[e.vend:]
        return text[:e.start] + entry_text(e.key, value, ind).lstrip(' ') + text[e.end:]
    # the deepest dictionary that is there
    holder, depth, level = None, 0, parse(text)
    while depth < len(path) - 1:
        nxt = [x for x in _named(level, path[depth])]
        d = [x for x in nxt if x.kind == 'dict']
        if not d:
            break
        holder, level = d[-1], d[-1].children
        depth += 1
    rest = path[depth:]
    if len(rest) > 1:
        same_name = _named(level, rest[0])
        pattern = [x for x in reversed(level) if x.kind == 'dict' and matches(x.key, rest[0])]
        if not same_name and pattern:
            # an entry of its own with the pattern's text, then the change in it
            p = pattern[0]
            body = text[p.open:p.close + 1]
            own = _insert(text, holder, lambda ind: entry_text(rest[0], body, ind))
            return set_value(own, path, value)
        if same_name:                                 # a value where a dictionary is needed
            q = same_name[-1]
            inner = _nest(rest[1:], value)
            return text[:q.start] + entry_text(q.key, inner, _indent(text, q.start)).lstrip(' ') + text[q.end:]
    v = _nest(rest[1:], value)
    return _insert(text, holder, lambda ind: entry_text(rest[0], v, ind))


def _nest(names, value):
    for n in reversed(names):
        value = '{\n%s\n}' % entry_text(n, value, 4)
    return value


def remove(text, path):
    """The entry taken out, with its line when nothing else stands there (every one of that name)."""
    path = path_of(path)
    while True:
        e, _ = _find(text, path)
        if e is None:
            return text
        ls = _line_start(text, e.start)
        eol = text.find('\n', e.end)
        eol = len(text) if eol < 0 else eol
        if text[ls:e.start].strip() == '' and text[e.end:eol].strip() == '':
            text = text[:ls] + text[eol + 1:]
        else:
            text = text[:e.start] + text[e.end:]


def merge(text, path, piece):
    """The entries of a piece of text put into the dictionary at path (made when it is not there; [] is the file): an entry
    that is there already is replaced as a whole, one that is not is added. Directives and macros are added once."""
    path = path_of(path)
    if path and _find(text, path)[0] is None:
        text = set_value(text, path, '{\n}')
    for e in parse(piece):
        if e.kind in ('value', 'dict') and e.key:
            text = set_value(text, path + [e.key], piece[e.vstart:e.vend] if e.vend > e.vstart else '')
        else:
            line = piece[e.start:e.end].strip()
            holder = _find(text, path)[0] if path else None
            inside = text[holder.open:holder.close] if holder else text
            if line not in inside:
                text = _insert(text, holder, lambda ind, line=line: ' ' * ind + line)
    return text


def keys(text, path=()):
    """[(name, kind)] of the entries of a dictionary."""
    path = path_of(path)
    e = _find(text, path)[0] if path else None
    level = (e.children if e else []) if path else parse(text)
    return [(x.key, x.kind) for x in level]


def flat(text):
    """{(names): text of the value} of a piece of text; a directive or macro under its own text."""
    out = {}

    def walk(children, up):
        for e in children:
            if e.kind == 'dict':
                out.setdefault(up + (e.key,), None)
                walk(e.children, up + (e.key,))
            elif e.kind == 'value':
                out[up + (e.key,)] = text[e.vstart:e.vend]
            else:
                out[up + (text[e.start:e.end].strip(),)] = ''
    walk(parse(text), ())
    return out
