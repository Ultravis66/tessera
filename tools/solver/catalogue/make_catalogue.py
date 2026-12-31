#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Catalogue of every model of an OpenFOAM (Foundation) installation that a user can select.

    python3 -B make_catalogue.py 14 out/catalogue14.json [--root /opt/openfoam14] [--work <folder>]

What it does, in this order:
 1. OpenFOAM lists itself: foamToC gives each run-time selection table, the names in it and the library of each name;
    foamToC -noLibs -solver <module> says which of them a solver module has without further 'libs'. The schemes and the
    linear solvers are not in foamToC's tables: a small case is run with a wrong name on purpose, and the list of
    valid names is read from the error message.
 2. The sources of the same installation say what each name takes: the "Usage" block of the class header (table of
    properties, examples) and the look-ups in the code (keyword, type, dimensions, default, required), up through
    the base classes.
 3. Examples: the header's own, else a template of etc/caseDicts, else a dictionary of a tutorial; with the number of
    tutorial cases that use the name.

The result is one JSON file. A program that uses it needs neither the sources nor OpenFOAM.
Nothing is written below the installation. No packages outside the standard library.
"""
import argparse
import collections
import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import by_hand

SKIP_TABLES = {  # built from the parts of the others, or not chosen by a user
    'GAMGInterface', 'GAMGInterfaceField', 'ensightPart', 'fileOperationInitialise', 'fixedValue', 'functionEntry',
    'chemistryReductionMethod', 'fvsPatchField', 'phaseInterface', 'MeshedSurface', 'UnsortedMeshedSurface', 'edgeMesh',
    'extendedEdgeMesh', 'topoSet', 'momentumTransport', 'accumulationScheme', 'SpScheme', 'interpolationWeights', 'LagrangianPatch', 'TableReader', 'userTime', 'cellsToCells', 'patchToPatch',
}
VALUE_TYPES = ('SphericalTensor', 'SymmTensor', 'Vector2D', 'Scalar', 'Vector', 'Tensor', 'Label',
               'sphericalTensor', 'symmTensor', 'vector2D', 'scalar', 'vector', 'tensor', 'label')


# ------------------------------------------------------------------------------------------- 1. OpenFOAM lists itself --
def foam(root, cmd, cwd=None, timeout=300):
    r = subprocess.run(['bash', '-c', '. %s/etc/bashrc >/dev/null 2>&1; %s' % (root, cmd)], stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, cwd=cwd, timeout=timeout)
    return r.stdout.decode(errors='replace')


def parse_toc(text):
    """foamToC -all -> {(parent table, sub-table): {name: library}}."""
    i = text.find('ToC:')
    out = {}
    if i < 0:
        return out
    body = text[i:]
    # a table's own names stand in a list "name library", its header line is "<sub> (<parent>"
    for m in re.finditer(r'(\S+) \((\S*)\s*\n(\d+)\s*\n\(\n(.*?)\n\)', body, re.S):
        names = {}
        for line in m.group(4).splitlines():
            q = line.split()
            if len(q) == 2:
                names[q[0]] = q[1]
        out[(m.group(2) or m.group(1), m.group(1))] = names
    return out


SCHEME_PROBES = [
    # (table, file, how the wrong name is written); 'WRONG' is what OpenFOAM is made to complain about
    ('gradScheme', 'grad', 'default WRONG;'),
    ('convectionScheme', 'div', 'div(phi,U) WRONG linear;'),
    ('interpolationSchemeVector', 'div', 'div(phi,U) Gauss WRONG;'),
    ('laplacianScheme', 'laplacian', 'default WRONG linear corrected;'),
    ('laplacianDiffusivityScheme', 'laplacian', 'default Gauss WRONG corrected;'),
    ('snGradScheme', 'laplacian', 'default Gauss linear WRONG;'),
    ('surfaceInterpolationScheme', 'interpolation', 'default WRONG;'),
    ('interpolationSchemeScalar', 'divk', 'div(phi,epsilon) Gauss WRONG;'),
    ('ddtScheme', 'ddt', 'default WRONG;'),
    ('linearSolverSymmetric', 'p', 'solver WRONG; preconditioner DIC; smoother GaussSeidel;'),
    ('linearSolverAsymmetric', 'U', 'solver WRONG; preconditioner DILU; smoother GaussSeidel;'),
    ('preconditionerSymmetric', 'p', 'solver PCG; preconditioner WRONG;'),
    ('preconditionerAsymmetric', 'U', 'solver PBiCGStab; preconditioner WRONG;'),
    ('smootherSymmetric', 'p', 'solver smoothSolver; smoother WRONG;'),
    ('smootherAsymmetric', 'U', 'solver smoothSolver; smoother WRONG;'),
]


def probe(root, work, item, base):
    table, where, text = item
    d = Path(work) / ('probe_' + table)
    shutil.copytree(base, d)
    s = {'grad': 'default Gauss linear;', 'div': 'div(phi,U) Gauss linear;', 'divk': '"div.phi,.*" Gauss linear;', 'ddt': 'default Euler;',
         'laplacian': 'default Gauss linear orthogonal;', 'interpolation': 'default linear;',
         'p': 'solver PCG; preconditioner DIC;', 'U': 'solver smoothSolver; smoother symGaussSeidel;'}
    s[where] = text
    (d / 'system' / 'fvSchemes').write_text(
        'FoamFile { format ascii; class dictionary; object fvSchemes; }\nddtSchemes { %s }\n'
        'gradSchemes { %s }\ndivSchemes { default none; %s %s div((nuEff*dev2(T(grad(U))))) Gauss linear; }\n'
        'laplacianSchemes { %s }\ninterpolationSchemes { %s }\nsnGradSchemes { default orthogonal; }\n'
        % (s['ddt'], s['grad'], s['div'], s['divk'], s['laplacian'], s['interpolation']))
    (d / 'system' / 'fvSolution').write_text(
        'FoamFile { format ascii; class dictionary; object fvSolution; }\nsolvers { p { %s tolerance 1e-6; relTol 0; } '
        'pFinal { $p; } "(U|k|epsilon).*" { %s tolerance 1e-6; relTol 0; } }\nPIMPLE { nCorrectors 1; pRefCell 0; pRefValue 0; }\n' % (s['p'], s['U']))
    out = foam(root, 'foamRun -solver incompressibleFluid', cwd=str(d))
    (Path(work) / ('probe_%s.log' % table)).write_text(out)
    m = re.search(r'WRONG.*?\n\s*(?:\d+)?\s*\(\s*([^()]*(?:\([^()]*\)[^()]*)*?)\)', out[out.find('FOAM FATAL'):], re.S)
    names = [n for n in m.group(1).split() if n != 'WRONG'] if m else []
    shutil.rmtree(d, ignore_errors=True)
    return table, names


def probe_schemes(root, work):
    base = Path(work) / 'probe'
    shutil.rmtree(base, ignore_errors=True)
    src = next((p for p in Path(root, 'tutorials').glob('incompressibleFluid/cavity') if p.is_dir()), None)
    if not src:
        return {}
    shutil.copytree(src, base)
    mesh = Path(root, 'tutorials', 'resources', 'blockMesh', 'cavity')
    if not (base / 'system' / 'blockMeshDict').exists() and mesh.exists():
        shutil.copy(mesh, base / 'system' / 'blockMeshDict')
    (base / 'system' / 'controlDict').write_text(
        'FoamFile { format ascii; class dictionary; object controlDict; }\nsolver incompressibleFluid; startFrom startTime; startTime 0; '
        'stopAt endTime; endTime 0.01; deltaT 0.005; writeControl timeStep; writeInterval 100;\n'
        '')
    log = foam(root, 'blockMesh', cwd=str(base))
    (Path(work) / 'probe_blockMesh.log').write_text(log)
    with ThreadPoolExecutor(7) as ex:
        found = dict(ex.map(lambda it: probe(root, work, it, base), SCHEME_PROBES))
    shutil.rmtree(base, ignore_errors=True)
    return found


# ------------------------------------------------------------------------------------------------- dimensions and units --
_D = {'dimless': (0,) * 7, 'dimMass': (1, 0, 0, 0, 0, 0, 0), 'dimLength': (0, 1, 0, 0, 0, 0, 0), 'dimTime': (0, 0, 1, 0, 0, 0, 0),
      'dimTemperature': (0, 0, 0, 1, 0, 0, 0), 'dimMoles': (0, 0, 0, 0, 1, 0, 0), 'dimCurrent': (0, 0, 0, 0, 0, 1, 0),
      'dimLuminousIntensity': (0, 0, 0, 0, 0, 0, 1)}


class Dim:
    def __init__(self, e):
        self.e = tuple(e)

    def __mul__(self, o):
        return Dim(a + b for a, b in zip(self.e, o.e)) if isinstance(o, Dim) else self

    def __truediv__(self, o):
        return Dim(a - b for a, b in zip(self.e, o.e)) if isinstance(o, Dim) else self

    def __rtruediv__(self, o):
        return Dim(-a for a in self.e)

    __rmul__ = __mul__

    def __pow__(self, n):
        return Dim(a * n for a in self.e)


def dimension_names():
    d = {k: Dim(v) for k, v in _D.items()}
    m, L, t, T, N, A = (d['dimMass'], d['dimLength'], d['dimTime'], d['dimTemperature'], d['dimMoles'], d['dimCurrent'])
    F = m * L / t ** 2
    d.update(dimArea=L ** 2, dimVolume=L ** 3, dimVol=L ** 3, dimDensity=m / L ** 3, dimForce=F, dimEnergy=F * L, dimPower=F * L / t,
             dimVelocity=L / t, dimAcceleration=L / t ** 2, dimPressure=F / L ** 2, dimCompressibility=t ** 2 / L ** 2, dimRate=Dim(_D['dimless']) / t,
             dimGasConstant=L ** 2 / t ** 2 / T, dimSpecificHeatCapacity=L ** 2 / t ** 2 / T, dimSpecificEnergy=L ** 2 / t ** 2,
             dimKinematicViscosity=L ** 2 / t, dimDynamicViscosity=m / L / t, dimThermalConductivity=F * L / t / L / T, dimMassFlux=m / t,
             dimVolumetricFlux=L ** 3 / t, dimFlux=L ** 3 / t, dimMassFraction=d['dimless'], dimVolumeFraction=d['dimless'], dimMoleFraction=d['dimless'],
             dimFraction=d['dimless'], dimMomentum=m * L / t, dimMomentOfInertia=m * L ** 2, dimMoment=F * L, dimSpecificVolume=L ** 3 / m, dimHeatCapacity=F * L / T)
    # OpenFOAM 14 writes dimensions::length and units::fraction
    for k in list(d):
        d['dimensions::' + k[3:4].lower() + k[4:]] = d[k]
    d.update({'units::none': d['dimless'], 'unitless': d['dimless'], 'units::unitless': d['dimless'], 'unitFraction': d['dimless'], 'unitNone': d['dimless'],
              'units::fraction': d['dimless'], 'unitDegrees': d['dimless'], 'unitRadians': d['dimless'], 'units::radians': d['dimless'], 'units::degrees': d['dimless'],
              'dimensions::time': t, 'dimensions::vol': L ** 3, 'dimensions::turbulentKineticEnergy': L ** 2 / t ** 2,
              'dimensions::turbulentEpsilon': L ** 2 / t ** 3, 'dimensions::turbulentOmega': d['dimless'] / t, 'unitCelsius': T})
    return d


_DIMS = dimension_names()
_SPECIAL = {'unitRadians': 'rad', 'units::radians': 'rad', 'unitDegrees': 'deg', 'units::degrees': 'deg', 'units::rotational': 'rad', 'unitRotational': 'rad'}
_KNOWN = {(1, -1, -2, 0, 0, 0, 0): 'Pa', (1, 1, -2, 0, 0, 0, 0): 'N', (1, 2, -2, 0, 0, 0, 0): 'J', (1, 2, -3, 0, 0, 0, 0): 'W',
          (1, -1, -1, 0, 0, 0, 0): 'Pa s', (0, 2, -2, -1, 0, 0, 0): 'J/(kg K)', (1, 1, -3, -1, 0, 0, 0): 'W/(m K)', (1, 0, -3, -1, 0, 0, 0): 'W/(m2 K)',
          (1, 0, -3, 0, 0, 0, 0): 'W/m2', (1, -1, -3, 0, 0, 0, 0): 'W/m3', (0, 2, -2, 0, 0, 0, 0): 'J/kg', (1, 0, -2, 0, 0, 0, 0): 'N/m', (0, 0, 0, 0, 0, 0, 0): '-'}


def unit_of(expr):
    """The SI unit of a C++ dimension expression, None when it is not one."""
    e = re.sub(r'\s+', '', expr or '')
    if not re.search(r'\bdim|\bunit', e) or re.search(r'\.dimensions|\.db|name', e):
        return None
    if e in _SPECIAL:
        return _SPECIAL[e]
    names, i = {}, [0]

    def sub(m):
        if m.group(0) not in _DIMS:
            raise KeyError(m.group(0))
        i[0] += 1
        names['_d%d' % i[0]] = _DIMS[m.group(0)]
        return '_d%d' % i[0]
    try:
        py = re.sub(r'(?:dimensions::|units::)\w+|\b(?:dim|unit)[A-Za-z]\w*', sub, e)
        if not re.fullmatch(r'[\w+\-*/().,]*', py):
            return None
        v = eval(py, {'__builtins__': {}}, dict(names, sqr=lambda x: x ** 2, pow3=lambda x: x ** 3, pow4=lambda x: x ** 4,  # noqa: S307 (our own text)
                                                sqrt=lambda x: x ** 0.5, inv=lambda x: 1 / x, pow=lambda x, n: x ** n))
        ex = tuple(int(a) if float(a).is_integer() else a for a in v.e)
    except Exception:                                 # noqa: BLE001  (an expression with something else in it: no unit)
        return None
    if ex in _KNOWN:
        return _KNOWN[ex]
    up = [u + ('' if a == 1 else '%g' % a) for u, a in zip(('kg', 'm', 's', 'K', 'kmol', 'A', 'cd'), ex) if a > 0]
    lo = [u + ('' if a == -1 else '%g' % -a) for u, a in zip(('kg', 'm', 's', 'K', 'kmol', 'A', 'cd'), ex) if a < 0]
    return (' '.join(up) or '1') + ('/' + (lo[0] if len(lo) == 1 else '(%s)' % ' '.join(lo)) if lo else '')


# ---------------------------------------------------------------------------------------------------- 2. the sources --
def strip_comments(t):
    return re.sub(r'/\*.*?\*/', lambda m: re.sub(r'[^\n]', ' ', m.group(0)), re.sub(r'//[^\n]*', lambda m: ' ' * len(m.group(0)), t), flags=re.S)


def balanced(t, i, op='(', cl=')'):
    """The text between the bracket at i and its partner, and the place after it."""
    d, q = 0, False
    for j in range(i, min(len(t), i + 20000)):
        c = t[j]
        if c == '"' and t[j - 1] != '\\':
            q = not q
        elif not q:
            if c == op:
                d += 1
            elif c == cl:
                d -= 1
                if d == 0:
                    return t[i + 1:j], j + 1
    return '', i + 1


def split_args(s):
    out, d, cur, q = [], 0, '', False
    s = s.replace('->', '\x01')                       # an arrow closes no bracket
    for c in s:
        if c == '"':
            q = not q
        if not q and c in '({[<':
            d += 1
        elif not q and c in ')}]>':
            d -= 1
        if c == ',' and d == 0 and not q:
            out.append(cur.strip())
            cur = ''
        else:
            cur += c
    if cur.strip():
        out.append(cur.strip())
    return [x.replace('\x01', '->') for x in out]


class Source:
    """One class: its header, the text of its code, what it derives from."""
    __slots__ = ('path', 'stem', 'cls', 'typename', 'bases', 'doc', 'lib', 'code', 'head', '_kw')


class Sources:
    def __init__(self, root):
        self.root = Path(root)
        self.libdir = {}                               # library name -> its folders
        self.dirlib = {}
        self.files = {}                                # folder -> names
        self.byname, self.byclass = collections.defaultdict(list), collections.defaultdict(list)
        self.alias = collections.defaultdict(set)      # class -> further names it is known by
        self.enums = {}                                # name of a NamedEnum -> its words
        self.text = {}
        self._chains = {}
        self._helpers = {}
        self._near = {}                                # class -> its bases as chain() found them
        self.borrowed = []                             # classes that take their name from another one
        self.bystem = collections.defaultdict(list)
        tops = [self.root / 'src', self.root / 'applications']
        for top in tops:
            for d, sub, names in os.walk(top):
                sub[:] = [s for s in sub if s not in ('lnInclude', 'test', 'platforms')]
                self.files[d] = names
                if os.path.basename(d) == 'Make' and 'files' in names:
                    t = Path(d, 'files').read_text(errors='replace')
                    m = re.search(r'^\s*(?:LIB|EXE)\s*=\s*\S*/(\S+)', t, re.M)
                    if m:
                        n = m.group(1) + ('.so' if re.search(r'^\s*LIB\s*=', t, re.M) else '')
                        self.libdir.setdefault(n, []).append(os.path.dirname(d))
                        self.dirlib[os.path.dirname(d)] = n
        paths = [os.path.join(d, n) for d, names in self.files.items() for n in names if n.endswith(('.H', '.C'))]
        with ThreadPoolExecutor(8) as ex:
            for p, t in zip(paths, ex.map(lambda p: Path(p).read_text(errors='replace'), paths)):
                self.text[p] = t
        for p, t in self.text.items():
            self.scan(p, t)
        self.link_names()

    def lib_of(self, path):
        d = os.path.dirname(path)
        while len(d) > len(str(self.root)):
            if d in self.dirlib:
                return self.dirlib[d]
            d = os.path.dirname(d)
        return None

    def scan(self, p, t):
        for m in re.finditer(r'(\w+)\s*(?:\{|\(|::names\[\]\s*=\s*\{)\s*((?:"[^"]*"\s*,\s*)+"[^"]*"\s*,?|"[^"]*")\s*[})]', t):
            if re.search(r'NamedEnum\s*<[^;]*$', t[max(0, m.start() - 160):m.start() + len(m.group(1)) + 12], re.S):
                q = t[max(0, m.start() - 200):m.start() + 5]
                key = m.group(1)
                if key == 'names':
                    key = (re.findall(r'(\w+)\s*,\s*\d+\s*>\s*::\s*$', q) or ['names'])[-1]
                self.enums.setdefault((os.path.dirname(p), key), re.findall(r'"([^"]*)"', m.group(2)))
        # OpenFOAM 13: template<> const char* NamedEnum<..., n>::names[] = {...};  const NamedEnum<..., n> X::theNames_;
        for m in re.finditer(r'NamedEnum\s*<\s*([\w:<>, ]+?)\s*,\s*\d+\s*>\s*::\s*names\[\]\s*=\s*\{(.*?)\}', t, re.S):
            words = re.findall(r'"([^"]*)"', m.group(2))
            enum = m.group(1).split('::')[-1]
            for k in re.finditer(r'NamedEnum\s*<\s*[\w:<>, ]*?\b%s\s*,\s*\d+\s*>\s+(?:[\w:<>]*::)?(\w+)\s*[;(]' % re.escape(enum), t, re.S):
                self.enums.setdefault((os.path.dirname(p), k.group(1)), words)
        if not p.endswith('.H'):
            return
        doc = re.search(r'/\*-{5,}.*?\*/', t, re.S)
        code = strip_comments(t)
        classes = list(re.finditer(r'\n\s*(?:template\s*<[^;{]*?>\s*)?class\s+(\w+)\s*(?:final\s*)?(:[^{;]*)?\{', code))
        if not classes:
            return
        stem = os.path.basename(p)[:-2]
        spans = []
        for m in classes:
            depth, i = 1, m.end()
            for q in re.compile(r'[{}]').finditer(code, m.end()):
                depth += 1 if q.group(0) == '{' else -1
                i = q.end()
                if not depth:
                    break
            spans.append(i)
        for k, m in enumerate(classes):
            s = Source()
            # its own text: without the classes declared inside it (probes::fieldGroup is not "probes")
            end = spans[k]
            inner = [q for q in range(k + 1, len(classes)) if classes[q].start() < end]
            body, at = '', m.start()
            for q in inner:
                if classes[q].start() >= at:
                    body, at = body + code[at:classes[q].start()], spans[q]
            body += code[at:end]
            tn = re.search(r'\bTypeName(?:NoDebug)?\s*\(\s*"([^"]+)"', body)
            s.path, s.stem, s.cls, s.typename = p, stem, m.group(1), tn.group(1) if tn else None
            if not tn:
                tn = re.search(r'\bTypeName(?:NoDebug)?\s*\(\s*(?:\w+::)*(\w+)::typeName', body)
                if tn:
                    self.borrowed.append((s, tn.group(1)))
            s.bases = [b for b in re.findall(r'(?:public|protected|private)\s+(?:virtual\s+)?(?:\w+::)*(\w+)', m.group(2) or '')]
            # class kOmegaSST : public eddyViscosity<RASModel<...>>: the model inside is a base as well
            s.bases += [b for b in re.findall(r'<\s*(?:\w+::)*(RASModel|LESModel|laminarModel)\s*<', m.group(2) or '') if b not in s.bases]
            s.doc = doc.group(0) if doc and k == 0 or doc and s.cls in doc.group(0) else ''
            s.lib, s.code, s.head, s._kw = self.lib_of(p), None, t, None
            self.byclass[s.cls].append(s)
            if k == 0:
                self.bystem[stem].append(s)
            if s.typename:
                self.byname[s.typename].append(s)

    def link_names(self):
        """Names given in the code: addNamed..., defineTemplateTypeNameAndDebugWithName, backward compatible names."""
        for s, other in self.borrowed:
            n = next((x.typename for x in self.byclass.get(other, []) if x.typename), None)
            n = n or next((x.typename for y in self.byclass.get(other, []) for x in self.chain(y) if x.typename), None)
            if n:
                s.typename = n
                self.byname[n].append(s)
        for p, t in self.text.items():
            if not p.endswith('.C') and 'addNamed' not in t and 'WithName' not in t:
                continue
            for m in re.finditer(r'\b(add\w*(?:Named|Compatible)\w*)\s*\(([^;{}]*?)\)\s*;', t, re.S):
                a = [x.strip() for x in m.group(2).split(',')]
                if len(a) >= 4 and re.fullmatch(r'[\w.:-]+', a[-1]):
                    self.alias[re.sub(r'<.*', '', a[1])].add((a[-1], 'Compatible' in m.group(1)))
            for m in re.finditer(r'define\w*TypeName\w*WithName\s*\(\s*([\w:<>, ]+?)\s*,\s*(?:word\s*\(\s*)?"([^"]+)"', t):
                self.alias[re.sub(r'<.*', '', m.group(1)).split('::')[-1]].add((m.group(2), False))
        for cls, names in self.alias.items():
            for s in self.byclass.get(cls, []):
                for n, _ in names:
                    if s not in self.byname[n]:
                        self.byname[n].append(s)

    # ---- which class a name of a table is
    def class_of(self, name):
        for n in (name, re.sub(r'(Patch|PointPatch|Lagrangian)?(?:%s)(Field|FieldSource)$' % '|'.join(VALUE_TYPES), lambda m: (m.group(1) or '') + m.group(2), name),
                  re.sub(r'(?:%s)Field$' % '|'.join(VALUE_TYPES[:7]), 'Field', name)):
            if n in self.byclass:
                return self.byclass[n]
        return []

    def chain(self, s, depth=7):
        """The class and its bases, nearest first."""
        if s in self._chains:
            return self._chains[s]
        out, todo = [], [(s, 0)]
        while todo:
            c, d = todo.pop(0)
            if c in out:
                continue
            out.append(c)
            if d < depth:
                for b in c.bases:
                    # (not itself: kOmegaSST derives from another class of that name; and a base that is only
                    # meant for functionObjects belongs to those)
                    k = [x for x in self.class_of(b) if x is not c]
                    if k:
                        fo = 'functionObjects' in c.path
                        near = sorted(k, key=lambda x: (x.cls == c.cls and x.typename is not None, ('functionObjects' in x.path) != fo, x.lib != c.lib,
                                                        -len(os.path.commonprefix([x.path, c.path]))))
                        todo.append((near[0], d + 1))
                        self._near.setdefault(c, [])
                        if near[0] not in self._near[c]:
                            self._near[c].append(near[0])
        self._chains[s] = out
        return out

    def find(self, name, lib, parent, sub):
        cands = list(self.byname.get(name, []))
        if parent in ('pointPatchField', 'fvPatchField', 'LagrangianPatchField'):
            # the constraint ones take the name of their patch: emptyPointPatchField is "empty"
            cands += [s for s in self.class_of(name + parent[:1].upper() + parent[1:]) if s not in cands]
        if parent.startswith('thermo.'):
            own = [s for x in ('Transport', 'SolidTransport', 'Thermo', '') if x.lower().endswith(parent.split('.')[1]) for s in self.class_of(name + x)]
            cands = own or cands
        if parent == 'surfaceInterpolationScheme':
            own = [s for s in self.bystem.get(re.sub(r'(V|01)$', '', name), []) if '/surfaceInterpolation/' in s.path]
            cands = own or cands
        if not cands:
            cands = [s for s in self.byclass.get(name, [])]
        for tail in {'thermo.transport': ('Transport', 'SolidTransport'), 'thermo.thermo': ('Thermo',), 'thermo.mixture': ('Mixture',), 'thermo.type': (), 'phaseModel': (),
                     'thermo.properties': ('Properties',)}.get(parent, ()) or (parent, parent[:1].upper() + parent[1:], 'FvPatchField', 'PointPatchField', 'FvModel', 'Force', 'Model', 'Function1'):
            if not cands:
                cands = [s for s in self.class_of(name + tail)] or [s for s in self.class_of(name[:1].upper() + name[1:] + tail)]
        if not cands and parent == 'surfaceInterpolationScheme':
            # flux limiters: the file is named after the scheme, its class after the limiter; V: for vectors, 01: bounded
            n = re.sub(r'^limited(?=[A-Z])', '', re.sub(r'(V|01)$', '', name))
            for x in (n, re.sub(r'\d$', '', n), n[:1].lower() + n[1:], 'limited' + n):
                cands = cands or self.bystem.get(x, []) or self.byclass.get(x, [])
        best, top = None, -1
        for s in cands:
            names = {c.cls for c in self.chain(s)}
            pts = 0
            if s.lib == lib:
                pts += 4
            if parent in names or sub in names:
                pts += 6
            elif re.sub(r'(?:%s)' % '|'.join(VALUE_TYPES), '', sub) in names:
                pts += 6
            elif parent.startswith('thermo.') and '/thermophysicalModels/' in s.path:
                pts += 4
            elif any(n.lower().startswith(parent.lower()) or parent.lower() in n.lower() for n in names):
                pts += 3
            if '/%s/' % parent in s.path:
                pts += 3
            elif '/' + parent in s.path:
                pts += 1
            if parent.startswith('thermo.') and '/%s/' % parent.split('.')[1] in s.path:
                pts += 5
            if s.doc:
                pts += 0.5
            pts -= len(s.path) * 1e-4
            if pts > top:
                best, top = s, pts
        exact = [s for s in cands if name in (s.typename, s.cls)]
        return (best, top) if best is not None and (top >= 3 or len(exact) == 1 or parent == 'surfaceInterpolationScheme') else (None, top)

    def rate_classes(self, name):
        """The classes behind a reaction's name: its rate (Arrhenius, third body, fall-off function ...)."""
        n = re.sub(r'^(irreversible|reversible|nonEquilibriumReversible)', '', name)
        out = [n + 'ReactionRate', n[:1].lower() + n[1:] + 'ReactionRate']
        m = re.fullmatch(r'(Arrhenius)(\w+?)(FallOff|ChemicallyActivated)', n)
        if m:
            out = [m.group(3) + 'ReactionRate', m.group(1) + 'ReactionRate', m.group(2) + 'FallOffFunction']
        kind = {'i': 'IrreversibleReaction', 'r': 'ReversibleReaction', 'n': 'NonEquilibriumReversibleReaction'}[name[0]]
        return [self.byclass[c][0] for c in out + [kind, 'Reaction', 'reaction'] if self.byclass.get(c)]

    # ---- what a class reads
    def code_of(self, s):
        if s.code is None:
            d = os.path.dirname(s.path)
            parts = [strip_comments(s.head)]
            for n in self.files.get(d, []):
                if n.endswith('.C') and re.fullmatch(re.escape(s.stem) + r'(Templates|New|IO|s|I)?\.C', n) or n == s.cls + '.C' or n == s.stem + 'I.H':
                    parts.append(strip_comments(self.text[os.path.join(d, n)]) if os.path.join(d, n) in self.text else '')
            s.code = '\n'.join(parts)
        return s.code

    def helpers(self, c, tables):
        """What a class gives its dictionary to: ([(helper class, flags, within, needed)], [(model table, within, needed)]).
        A member zone_(mesh, dict) reads its entries from the same dictionary; delta_(LESdelta::New(.., dict)) chooses a
        model of another table there."""
        if c in self._helpers:
            return self._helpers[c]
        t, kin, tabs = self.code_of(c), [], []
        dic = r'(?:[\w.>()-]*(?:[dD]ict|[cC]oeffs)\w*(?:\([^()]*\))?|\*this)'
        guard = lambda i: re.search(r'(\bif\s*\([^;{}]*\)\s*\{?|\?)[^;{}]*$', t[max(0, i - 300):i]) is not None   # noqa: E731
        def inside(args):
            q = re.search(r'ubDict\(\s*"(\w+)"\s*\)', args)
            return q.group(1) if q else None
        for m in re.finditer(r'\b(\w+?)\s*(?:<[\w:<>, ]*>)?\s*::\s*New\w*\s*(?:<[\w:<>, ]*>)?\s*\(', t):
            args = balanced(t, m.end() - 1)[0]
            n = m.group(1)
            low = n[:1].lower() + n[1:]
            tab = n if n in tables else low if low in tables else None
            if tab and tab != 'Function1' and re.search(dic, args) and not re.match(r'\s*"', args) and (tab, inside(args)) not in [x[:2] for x in tabs]:
                tabs.append((tab, inside(args), 'sometimes' if guard(m.start()) else 'yes'))
        for m in re.finditer(r'\b(\w+_)\s*\(', t):
            args = balanced(t, m.end() - 1)[0]
            a = split_args(args)
            if len(args) > 400 or '::New' in args or not any(re.fullmatch(dic, x) or re.fullmatch(r'[\w.>-]*ubDict\("\w+"\)', x) for x in a) or any(x.startswith('*this') for x in a):
                continue
            if any(re.search(r'lookup|found', x) for x in a):
                continue
            mt = self.member(c, m.group(1))[0]
            if not mt:
                continue
            n = re.sub(r'^(autoPtr|tmp|Tuple2)<(.*)>$', r'\2', mt).split('<')[0].split('::')[-1]
            for h in self.byclass.get(n, [])[:1]:
                if h is not c and n not in ('Time', 'fvMesh', 'polyMesh', 'dictionary', 'word', 'Function1', 'generatedCellZone', 'generatedFaceZone', 'fvCellZone', 'omega', 'IOdictionary', 'List'):
                    kin.append((h, {}, inside(args), 'sometimes' if guard(m.start()) else 'yes'))
        if re.search(r'\bboundBox\s*\(\s*\w*[dD]ict', t) or re.search(r'\bbox\w*\s*\(\s*\w*dict\s*\)', t) and 'boundBox' in c.head:
            for h in self.byclass.get('boundBox', [])[:1]:
                kin.append((h, {}, None, 'yes'))
        self._helpers[c] = (kin, tabs)
        return kin, tabs

    def member(self, s, name):
        """(type, comment) of a member variable."""
        m = re.search(r'((?:^[ \t]*//[^\n]*\n)*)^[ \t]*(?:const |mutable |static )*([\w:]+(?:<[^;()]*?>)?)[&\s]+%s\s*;' % re.escape(name), s.head, re.M)
        if not m:
            return None, None
        c = ' '.join(re.sub(r'^\s*//-?\s*', '', x).strip() for x in m.group(1).splitlines())
        return m.group(2), re.sub(r'\s+', ' ', c).strip() or None

    def options(self, s, enum):
        d = os.path.dirname(s.path)
        while len(d) > len(str(self.root)):
            if (d, enum) in self.enums:
                return self.enums[(d, enum)]
            d = os.path.dirname(d)
        return None

    def base_env(self, c, b, own):
        """What class c hands to the constructor of its base b: {flag: value} for the bool parameters, or None when the
        base is made without a dictionary (it then reads nothing). own: the flags c itself was given."""
        t = self.code_of(c)
        decl, reads = [], False
        for m in re.finditer(r'\b%s\s*\(' % b.cls, strip_comments(b.head)):
            a = split_args(balanced(strip_comments(b.head), m.end() - 1)[0])
            reads |= any('dictionary' in x for x in a)
            if any('dictionary' in x or re.search(r'\bbool\s+\w', x) for x in a):
                decl.append(a)
        # (the base may be called by a shorter name: mixedFvPatchScalarField for mixedFvPatchField<scalar>)
        call = r'\b(?:%s)' % '|'.join([re.escape(b.cls)] + [re.escape(n) for n in c.bases if b in self.class_of(n) and n != b.cls])
        if not decl or c.cls == b.cls:
            return {}
        best, some = None, False
        for m in re.finditer(call + r'\s*(?:<[^;(){}]*>)?\s*\(', t):
            a = split_args(balanced(t, m.end() - 1)[0])
            if any(re.search(r'\bconst\b|&\s*\w*$', x) for x in a):
                continue                              # a declaration
            some = True
            if any(re.search(r'\w*[dD]ict\w*|[cC]oeff|config|\bis\b|^true$|^false$', x) for x in a) and (best is None or len(a) > len(best)):
                best = a
        if best is None:
            again = re.search(call + r'\s*(?:<[^;(){}]*>)?\s*::\s*(?:read|readCoeffs|readDict)\s*\(', t)
            return None if some and reads and not again and 'IOdictionary' not in b.head else {}
        params = min((d for d in decl if len(d) >= len(best)), key=len, default=max(decl, key=len))
        env = {}
        for i, q in enumerate(params):
            m = re.search(r'\bbool\s+(\w+)\s*(?:=\s*(true|false))?', q)
            if m:
                v = best[i] if i < len(best) else m.group(2)
                v = own.get(v, v)
                if v in ('true', 'false', True, False):
                    env[m.group(1)] = v in ('true', True)
        return env

    def chain_env(self, s):
        """[(class, flags)] of the chain of s, without the bases that are made without a dictionary."""
        out, seen, cut = [], {s: {}}, set()
        for c in self.chain(s):
            if c not in seen or c in cut:
                cut.add(c)
                for b in self.near_bases(c):
                    if b not in seen:
                        cut.add(b)
                continue
            out.append((c, seen[c]))
            for b in self.near_bases(c):
                if b in seen:
                    continue
                e = self.base_env(c, b, seen[c])
                if e is None:
                    cut.add(b)
                else:
                    seen[b] = e
                    cut.discard(b)
        return out

    def near_bases(self, c):
        return [x for x in self._near.get(c, [])]

    def keywords(self, s, env=None):
        """[{name, type, default, required, unit, help}] read in the code of this class alone. env: the bool parameters
        of its constructor, as the derived class gives them."""
        env = {k: v for k, v in (env or {}).items()}
        tag = tuple(sorted(env.items()))
        if s._kw is None:
            s._kw = {}
        if tag in s._kw:
            return s._kw[tag]
        t, out = self.code_of(s), collections.OrderedDict()

        # names of sub-dictionaries read first: const dictionary& target(coeffs_.subDict("target"))
        subs = dict((v, k) for v, k in re.findall(r'(\w+)\s*(?:\(|=|\{)\s*[\w.\->()]*?(?:subDict|optionalSubDict|subOrEmptyDict|typeDict|typeOrEmptyDict)\(\s*"(\w+)"\s*\)\s*[;)}]', t))
        # the dictionary named after the model: coeffs_(typeOrEmptyDict(type))
        for v, fn, a in re.findall(r'(\w+)\s*(?:\(|=|\{)\s*[\w.\->()]*?\b(typeOrEmptyDict|typeDict|subDict|subOrEmptyDict)\(\s*((?:type|typeName|modelType|type\(\)|this->type\(\))(?:\s*\+\s*"\w+")?)\s*\)\s*[;)}]', t):
            subs.setdefault(v, '<type>' + ''.join(re.findall(r'"(\w+)"', a)))
        for b in self.chain(s)[1:]:
            for v, a in re.findall(r'\b(\w+_)\s*\(\s*(?:typeOrEmptyDict|typeDict)\(\s*(type|typeName|modelType|type\(\)|this->type\(\))\s*\)\s*\)', self.code_of(b)):
                subs.setdefault(v, '<type>')

        conds, member_of = {}, {}                      # keyword -> the conditions of each place it is needed in; member variable -> keyword

        def put(key, **kw):
            if not re.fullmatch(r'[A-Za-z_][\w.:()-]*(<\d+>)?', key) or key in ('type', 'libs'):
                return
            at = kw.pop('at', None)
            if at is not None and kw.get('required') == 'sometimes':
                conds.setdefault(key, []).append([g for g in guards(at) if known(*g) is None])
            o = out.setdefault(key, {'name': key})
            for k, v in kw.items():
                if v is not None and k not in ('required',):
                    if o.get(k) in (None, 'entry'):
                        o[k] = v
            r = kw.get('required')
            if r is not None:
                # a keyword read as optional anywhere is optional; one needed only inside an "if" is needed "sometimes"
                rank = {'no': 0, 'sometimes': 1, 'yes': 2}
                o['required'] = min(o.get('required', r), r, key=lambda x: rank[x])

        def guards(i):
            """[(condition, holds)] of the ifs and elses around place i, inside its function."""
            res, d, j = [], 0, i
            while j > max(0, i - 9000):
                j -= 1
                c = t[j]
                if c == '}':
                    d += 1
                elif c == '{':
                    if d:
                        d -= 1
                        continue
                    before = t[max(0, j - 600):j].rstrip()
                    k = len(before)
                    m = re.search(r'\bif\s*(\()', before)
                    hit = None
                    for m in re.finditer(r'\bif\s*(\()', before):
                        body, e = balanced(before, m.start(1))
                        if e == k:
                            hit = body
                    if hit is not None:
                        res.append((re.sub(r'\s+', ' ', hit).strip(), True))
                    elif re.search(r'\belse$', before):
                        # the if this else belongs to
                        q, e = 0, max(0, j - 600) + len(before) - 4
                        e2 = t.rfind('}', 0, e)
                        while e2 > 0:
                            if t[e2] == '}':
                                q += 1
                            elif t[e2] == '{':
                                q -= 1
                                if q == 0:
                                    break
                            e2 -= 1
                        b2 = t[max(0, e2 - 600):e2].rstrip()
                        cond = ''
                        for m in re.finditer(r'\bif\s*(\()', b2):
                            body, e3 = balanced(b2, m.start(1))
                            if e3 == len(b2):
                                cond = body
                        res.append((re.sub(r'\s+', ' ', cond).strip(), False))
                    elif re.search(r'\b(case\s[^;{}]*:|(for|forAll|forAllConstIter|switch|while)\s*\([^{}]*\))$', before):
                        q = re.search(r'\bcase\s+([\w:]+)\s*:$', before)
                        if q:
                            res.append(('case ' + q.group(1), True))
                        elif 'case' in before[-60:]:
                            res.append(('case', True))
                    else:
                        break
            # a choice in an expression: flag ? a : b
            m = re.search(r'([\w!]+)\s*\?([^;{}?]*)$', t[max(0, i - 400):i])
            if m:
                n = t[max(0, i - 400):i][m.start(2):]
                flat = re.sub(r'\([^()]*\)', '', re.sub(r'\([^()]*\)', '', n)).replace('::', '')
                if ')' not in re.sub(r'\([^()]*\)', '', flat):
                    res.append((m.group(1), ':' not in flat))
            return res

        def known(cond, holds):
            """True/False when the flags given decide it, None when not."""
            neg = cond.startswith('!')
            c = cond.lstrip('! ')
            if c in env:
                return (env[c] != neg) == holds
            return None

        def dead(i):
            return any(known(c, h) is False for c, h in guards(i))

        def conditional(i):
            return any(known(c, h) is None for c, h in guards(i))

        def by_member(i, args, key):
            """The member variable a look-up sets."""
            m = re.search(r'.*\b(\w+_)\s*(?:\(|=)\s*([^;{}]{0,120})$', t[max(0, i - 160):i], re.S)   # the last one: the nearest
            if not m:
                return None
            # (what a function makes of the entry, or the other half of a choice, is not of the entry's type)
            rest = re.sub(r'\b(readScalar|readLabel|readBool|Switch|word|vector|fileName|string|autoPtr|List|Field)\b(<[^()]*>)?\s*\(', '', m.group(2))
            if re.search(r'\w\s*\(\s*[^)]*$|\?', rest) and m.group(1).strip('_').lower() != key.lower():
                return None
            return m.group(1)

        # a dictionary of its own (radiationProperties ...): looked up without naming it
        if re.search(r'public\s+IOdictionary|public\s+dictionary', s.head) and s.cls != 'IOdictionary':
            t = re.sub(r'(?<![\w.>:])(?=(?:lookupOrDefault|lookup|readIfPresent|subDict)\s*(?:<[\w:<>, ]*?>)?\s*\(\s*")', 'dict.', t)
        # what a selector reads (X::New...) says which model it is; it is no setting of this one
        choosing = []
        for m in re.finditer(r'::\s*New\w*\s*(?=\()', t):
            _, e = balanced(t, m.end())
            q = re.match(r'\s*(?:const\s*)?\{', t[e:e + 40])
            if q:
                choosing.append((m.start(), balanced(t, e + q.end() - 1, '{', '}')[1]))
        acc = r'((?:\w*(?:[dD]ict|[cC]oeffs?|[pP]roperties|controls|config)\w*\s*(?:\([^()]*\))?|\)|\bis))\s*(?:\.|->)\s*(?:template\s+)?'
        for m in re.finditer(acc + r'(lookup\w*|readIfPresent\w*|found|subDict|subOrEmptyDict|optionalSubDict|isDict|subDictPtr)\s*(<[\w:<>, ]*?>)?\s*\(', t):
            fn, tmpl = m.group(2), (m.group(3) or '')[1:-1].strip()
            if env and dead(m.start()) or any(a <= m.start() < b for a, b in choosing) or re.search(r'[pP]ropsDict|physicalProperties|controlDict', m.group(1)):
                continue                               # (propsDict: what the model itself wrote in an earlier run; the others: files of the case)
            q = re.search(r'ubDict\(\s*"(\w+)"\s*\)$', t[max(0, m.start() - 60):m.start() + len(m.group(1))])
            within = q.group(1) if q else subs.get(m.group(1).strip())
            if re.search(r'Object|Class|Entry$', fn):
                continue
            if fn == 'lookupEntryPtr':                 # (nothing is said when it is not there)
                fn = 'readIfPresent'
            args, end = balanced(t, m.end() - 1)
            a = split_args(args)
            if not a:
                continue
            keys = re.findall(r'"([^"]+)"', a[0]) if a[0].startswith('{') else ([re.match(r'"([^"]+)"$', a[0]).group(1)] if re.match(r'"([^"]+)"$', a[0]) else [])
            if not keys and re.fullmatch(r'\w+', a[0]):
                # a name kept in a variable: const word key("name")
                q = re.search(r'\bword\s+%s\s*(?:\(|=|\{)\s*"([^"]+)"' % re.escape(a[0]), t)
                keys = [q.group(1)] if q else []
            if not keys:
                continue
            key, mem = keys[0], None
            if fn in ('found', 'isDict'):
                put(key, required='no', type='dictionary' if fn == 'isDict' else None)
                continue
            if 'ubDict' in fn or fn == 'subOrEmptyDict':
                put(key, at=m.start(), type='dictionary', within=within, required='sometimes' if conditional(m.start()) else ('yes' if fn == 'subDict' else 'no'))
                continue
            unit = next((unit_of(x) for x in a[1:] if unit_of(x)), None)
            rest = [x for x in a[1:] if not unit_of(x) and x not in ('false', 'true') or (fn.startswith('lookupOr') and x in ('false', 'true'))]
            typ, helptext, options = tmpl or None, None, None
            if fn.startswith('readIfPresent'):
                mem = rest[-1] if rest and re.fullmatch(r'\w+', rest[-1]) else None
            else:
                q = re.match(r'\s*>>\s*(\w+)', t[end:end + 80])
                mem = q.group(1) if q else by_member(m.start(), args, key)
            if mem:
                mt, mc = self.member(s, mem)
                typ, helptext = typ or mt, mc
                member_of[mem] = key
            q = re.search(r'(?:(\w+)\s*(?:<\w+>)?\s*::\s*)?(\w+)\s*(?:\.\s*read\s*\(|\[)\s*[^;{}]{0,60}$', t[max(0, m.start() - 120):m.start()], re.S)
            if q:
                owner = next(iter(self.class_of(q.group(1))), None) if q.group(1) else None
                options = (self.options(owner, q.group(2)) if owner else None) or self.options(s, q.group(2))
                if options:
                    typ = 'choice'
            default = None
            if fn.startswith('lookupOr'):
                default = rest[0] if rest else None
                if default is not None:
                    default = re.sub(r'\s+', ' ', default).strip()
                    q = re.fullmatch(r'"([^"]*)"|word\("([^"]*)"\)', default)
                    if q:
                        default = q.group(1) if q.group(1) is not None else q.group(2)
                        typ = typ or 'word'
                    q = re.fullmatch(r'(\w+)\s*\(\s*([^()]*)\s*\)', default)
                    if q and q.group(1) in ('scalar', 'label', 'vector', 'Switch', 'bool'):
                        typ, default = typ or q.group(1), q.group(2)
                    q = re.fullmatch(r'(\w+)\[[\w:]*?(\w+)\]', default)
                    if not typ:
                        typ = 'bool' if default in ('true', 'false') else ('label' if re.fullmatch(r'-?\d+', default) else
                                                                           ('scalar' if re.fullmatch(r'-?[\d.]+(e[+-]?\d+)?', default, re.I) else None))
            if default in ('word::null', 'fileName::null', 'string::null', 'NullObjectRef', '-vGreat', 'vGreat', 'great', '-great', 'dictionary::null', ''):
                default = None                        # "not given"
            elif default == 'polyMesh::defaultRegion':
                default = 'region0'
            elif default and default.endswith('_') and re.fullmatch(r'\w+', default):
                q = re.search(r'\b%s\s*(?:=|\(|\{)\s*([\w.+-]+)\s*[;)}]' % default, s.head + t)
                default = q.group(1) if q and re.fullmatch(r'-?[\d.]+(e-?\d+)?|true|false', q.group(1)) else None
            if fn.startswith('readIfPresent') and mem:   # (what the constructor put into the member)
                q = re.search(r'\b%s\s*\(\s*(true|false|-?[\d.]+(?:e[+-]?\d+)?)\s*\)' % re.escape(mem), t)
                default = {'false': 'no', 'true': 'yes'}.get(q.group(1), q.group(1)) if q else None
            req = 'no' if fn.startswith(('lookupOr', 'readIfPresent')) else ('sometimes' if conditional(m.start()) else 'yes')
            put(key, at=m.start(), type=tidy_type(typ) or 'entry', unit=unit, default=default, required=req, help=helptext, options=options, within=within,
                aliases=keys[1:] or None)
        # sub-models and functions of time: X::New("key", ...)
        for m in re.finditer(r'\b(\w+)\s*(<[\w:<>, ]*?>)?\s*::\s*New\w*\s*\(\s*(?=")', t):
            args, _ = balanced(t, t.index('(', m.end() - 1 if t[m.end() - 1] == '(' else m.start()))
            a = split_args(args)
            q = a and re.match(r'"([^"]+)"$', a[0])
            if not q or not re.search(r'[dD]ict|[cC]oeffs|config', args) or env and dead(m.start()):
                continue
            us = [u for u in (unit_of(x) for x in a[1:]) if u]
            mem = by_member(m.start(), args, q.group(1))
            _, c = self.member(s, mem) if mem else (None, None)
            put(q.group(1), at=m.start(), type=m.group(1) + (m.group(2) or '').replace(' ', ''), unit=us[-1] if us else None,
                required='sometimes' if conditional(m.start()) else 'yes', help=c)
        # dimensioned constants: dimensionedScalar x("key", dims, dict[, default]); name_("key", [dims,] dict[, default])
        for m in re.finditer(r'(\bdimensioned(?:<\w+>|\w*)|\b\w+_)\s*(?:::\s*lookupOrAddToDict|\s+\w+)?\s*\(\s*(?=")', t):
            args, _ = balanced(t, m.end() - 1 if t[m.end() - 1] == '(' else t.index('(', m.start()))
            a = split_args(args)
            q = a and re.match(r'"([^"]+)"$', a[0])
            if not q or len(a) < 2:
                continue
            i = next((k for k, x in enumerate(a[1:], 1) if re.search(r'[dD]ict|[cC]oeffs|config|[pP]roperties', x) and not unit_of(x)), None)
            if i is None:
                continue
            unit = next((unit_of(x) for x in a[1:] if unit_of(x)), None)
            own = any(re.search(r'\bi?F\w*(\(\))?\.dimensions\(\)|internalField\(\)', x) for x in a[1:])      # (in the unit of the field it stands in)
            default = next((x for x in a[i + 1:] if not unit_of(x) and not re.search(r'\bsize\(\)', x)), None)      # (a field has its size there)
            typ = 'vector' if 'ector' in m.group(1) else 'scalar'
            c = None
            if m.group(1).endswith('_'):
                mt, c = self.member(s, m.group(1))
                typ = 'vector' if mt and 'ector' in mt else typ
                if mt and not re.search(r'dimensioned|scalar|vector|coefficient', mt):
                    continue
                if mt and re.search(r'Field\b', mt):
                    typ = 'field<%s>' % typ
            put(q.group(1), at=m.start(), type=typ, unit=unit or (None if own else '-'), default=default, required='no' if default else ('sometimes' if conditional(m.start()) else 'yes'), help=c)
        # constants with a default that are read by their own name: a_("a", dimless, 1) ... a_.readIfPresent(dict)
        for v, fn in re.findall(r'\b(\w+_)\.(readIfPresent|read)\s*\(\s*[\w.\->]*(?:[dD]ict|[cC]oeffs)\w*(?:\([^()]*\))?\s*\)', t):
            q = re.search(r'\b%s\s*\(\s*"([^"]+)"\s*,' % v, t)
            if q:
                a = split_args(balanced(t, t.index('(', q.start()))[0])
                d = next((x for x in a[1:] if re.fullmatch(r'-?[\d.]+(e[+-]?\d+)?', x, re.I)), None) if fn == 'readIfPresent' else None
                put(q.group(1), type='scalar', unit=next((unit_of(x) for x in a[1:] if unit_of(x)), None), default=d, required='no' if fn == 'readIfPresent' else 'yes', help=self.member(s, v)[1])
        # one value, a field or a function of the place: new FunctionalDimensionedField<scalar, fvPatch>(iF.name(), "h", p, dims, dict)
        for m in re.finditer(r'\bFunctionalDimensionedField<(\w+)[^>]*>\s*\(\s*[^",]*,\s*"(\w+)"\s*,', t):
            args, _ = balanced(t, t.index('(', m.start()))
            put(m.group(2), at=m.start(), type='field<%s>' % m.group(1), required='sometimes' if conditional(m.start()) else 'yes', unit=next((unit_of(x) for x in split_args(args) if unit_of(x)), None))
            out[m.group(2)]['type'] = 'field<%s>' % m.group(1)
        # a field read by its constructor: Field<Type>("value", iF.dimensions(), dict, p.size())
        for m in re.finditer(r'\b(scalarField|vectorField|tensorField|labelField|Field<\w+>)(?:\s+\w+)?\s*\(\s*"(\w+)"\s*,', t):
            args, _ = balanced(t, t.index('(', m.start()))
            if re.search(r'[dD]ict|[cC]oeffs', args) and not dead(m.start()):
                put(m.group(2), at=m.start(), type='field<%s>' % re.sub(r'Field<(\w+)>|(\w+)Field', lambda q: q.group(1) or q.group(2), m.group(1)),
                    required='sometimes' if conditional(m.start()) else 'yes', unit=next((unit_of(x) for x in split_args(args)[1:] if unit_of(x)), None))
        for m in re.finditer(r'(?:Essential entry|[Kk]eyword) \\?[\'"](\w+)\\?[\'"] (?:missing|not specified|not found)', t):
            if not dead(m.start()) and m.group(1) in out or 'Essential' in m.group(0) and not dead(m.start()):
                g = [c for c in guards(m.start()) if known(*c) is None and '"%s"' % m.group(1) not in c[0]]
                put(m.group(1))
                out[m.group(1)]['required'] = 'sometimes' if g else 'yes'
        # words of a NamedEnum: selectionNames.lookupOrDefault("select", dict, selectionTypes::inside)
        for m in re.finditer(r'\b(\w+)\s*\.\s*(lookupOrDefault|lookup)\s*\(\s*"(\w+)"\s*,\s*[\w.>-]*[dD]ict\w*\s*(?:,\s*[\w:]*?(\w+)\s*)?\)', t):
            words = self.options(s, m.group(1))
            if words and not dead(m.start()):
                put(m.group(3), at=m.start(), type='choice', options=words, default=m.group(4) if m.group(4) in words else None,
                    required='no' if m.group(2) == 'lookupOrDefault' else ('sometimes' if conditional(m.start()) else 'yes'))
                out[m.group(3)]['type'] = 'choice'
        if re.search(r'=\s*(?:Foam::)?omega\s*\(', t):
            put('omega', type='scalar', unit='rad/s', required='yes', help='Rotational speed in rad/s (or the entry rpm instead of omega)')
        # read by a helper object: fvCellZone zone_ (cellZone), omega omega_ (omega or rpm), patchSet(dict)
        if re.search(r'\b(fvCellZone|generatedCellZone)>?\s+\w+_;', s.head):
            put('cellZone', type='cellZone', required='yes', help='The cells it applies to: "all", the name of a cell zone, or a zone generator { type box; ... }')
        if re.search(r'\bgeneratedFaceZone>?\s+\w+_;', s.head):
            put('faceZone', type='faceZone', required='yes', help='The name of a face zone, or a zone generator')
        if re.search(r'\bomega>?\s+omega_;', s.head):
            put('omega', type='Function1<scalar>', unit='rad/s', required='yes', help='Rotational speed in rad/s ("60 [rpm]" is also accepted, or the entry rpm instead of omega)')
        if re.search(r'\bpatchSet\s*\(\s*\w*[dD]ict', t):
            put('patches', type='patchList', required='yes' if not re.search(r'patchSet\s*\(\s*\w*[dD]ict\w*\s*,\s*true', t) else 'no', help='The patches it applies to (names or patterns)')
            put('patch', type='patch', required=out['patches']['required'], help='A single patch, instead of patches')
        # models of free names inside: they are read one by one
        if re.search(r'\bzoneGenerators_\s*\(\s*mesh\s*,\s*dict\s*\)', t):
            put('<zone>', type='dictionary', required='yes', help='One or more zones it operates on, each a named dictionary: { type box; box (0 0 0) (1 1 1); }, or the name of a previously defined zone')
        elif re.search(r'\bzoneGenerator_\s*\(\s*zoneGenerator::New\s*\(\s*mesh\s*,\s*dict\s*\)', t):
            put('<zone>', type='dictionary', required='yes', help='The zone it operates on, a named dictionary: { type plane; point (0 0 0); normal (1 0 0); }, or the name of a previously defined zone')
        # ways to say which patch the values come from
        if re.search(r'\bnew mappedPatchBase\s*\([^;]*[dD]ict', t):
            put('neighbourPatch', type='patch', required='sometimes', help='The source patch of the mapped values; this, samePatch or coupleGroup is required unless the mesh patch itself is of type mapped')
            put('samePatch', type='bool', default='false', required='no', help='The values are mapped from this same patch')
            put('coupleGroup', type='word', required='no', help='Name of a group of two coupled patches, instead of neighbourPatch')
            put('neighbourRegion', type='word', required='no', help='The region of that patch, if different')
            put('transformType', type='choice', options=['none', 'rotational', 'translational'], default='none', required='no', help='Transformation that maps the other patch onto this one')
        # pieces of code that a "coded" model is made of
        m = re.search(r'\bcodeKeys\s*(?:\([^)]*\)\s*)?[=({]?\s*\{([^}]*)\}', t)
        for n in re.findall(r'"(\w+)"', m.group(1)) if m else ():
            put(n, type='code', required='sometimes' if n not in ('codeInclude', 'localCode', 'codeOptions', 'codeLibs') else 'no', help='C++ between #{ and #}; compiled by OpenFOAM at the start of the run, which is refused when running as the administrator (root)')
        if s.cls == 'subModelBase':
            out.pop('defaultCoeffs', None)            # (asked only by the models that call defaultCoeffs())
        elif re.search(r'\bdefaultCoeffs\s*\(', t) and '/parcel/' in s.path:
            put('defaultCoeffs', type='bool', default='false', required='no', help='Use the default coefficients; specified values are then ignored')
        for key, places in conds.items():
            if out[key].get('required') == 'sometimes':
                said = [self.in_words(g, out, member_of) for g in places]
                if all(said) and not any(x.endswith(' is yes') and x[:-3] + 'no' in said for x in said):      # (both ways: always)
                    out[key]['when'] = ' or '.join(dict.fromkeys(said))
        s._kw[tag] = list(out.values())
        return s._kw[tag]

    @staticmethod
    def in_words(guards, out, member_of):
        """The conditions around a place, said with the keywords of the dictionary: "mode is uniform"; '' when one of them
        is of another kind."""
        said = []
        for cond, holds in guards:
            q = re.fullmatch(r'case (?:\w+::)*(\w+)', cond)
            e = q or re.fullmatch(r'\(?\s*(\w+_)\s*(==|!=)\s*(?:\w+::)*"?(\w+)"?\s*\)?', cond)
            if q:
                k = next((n for n, o in out.items() if q.group(1) in (o.get('options') or [])), None)
                if not k:
                    return ''
                said.append('%s is %s' % (k, q.group(1)))
                continue
            if e:
                k = member_of.get(e.group(1))
                if not k or e.group(3) in ('null', 'true', 'false'):
                    return ''
                said.append('%s is %s%s' % (k, '' if (e.group(2) == '==') == holds else 'not ', e.group(3)))
                continue
            neg, c = cond.startswith('!'), cond.lstrip('! ')
            q = re.fullmatch(r'\w*(?:[dD]ict|[cC]oeffs?)\w*(?:\(\))?\s*\.\s*found\(\s*"(\w+)"\s*\)', c)
            if q:
                said.append('%s is %sgiven' % (q.group(1), 'not ' if neg == holds else ''))
                continue
            k = member_of.get(c) if re.fullmatch(r'\w+_', c) else None
            if k and out.get(k, {}).get('type') == 'bool':
                said.append('%s is %s' % (k, 'no' if neg == holds else 'yes'))
                continue
            return ''
        return ' and '.join(dict.fromkeys(reversed(said)))


def tidy_type(t):
    if not t:
        return None
    t = re.sub(r'^(Foam|Function1s)::', '', re.sub(r'\s+', '', t))
    t = {'Switch': 'bool', 'dimensionedScalar': 'scalar', 'dimensionedVector': 'vector', 'doubleScalar': 'scalar', 'int': 'label', 'List<word>': 'wordList',
         'List<scalar>': 'scalarList', 'Field<scalar>': 'scalarField'}.get(t, t)
    m = re.fullmatch(r'autoPtr<(.*)>', t)
    return tidy_type(m.group(1)) if m else t


# ------------------------------------------------------------------------------------------------- the headers' own words --
def sections_of(doc):
    out, cur = collections.OrderedDict(), None
    for line in doc.splitlines():
        m = re.match(r'^([A-Z][A-Za-z ]{2,30})$', line.rstrip())
        if m:
            cur = m.group(1).strip()
            out.setdefault(cur, [])
        elif cur:
            out[cur].append(line[4:] if line.startswith('    ') else line.strip())
    return {k: '\n'.join(v).strip('\n') for k, v in out.items()}


def plain(t):
    t = re.sub(r'\\(?:verbatim|table).*?\\end(?:verbatim|table)', '', t, flags=re.S)
    t = re.sub(r'\\f\[.*?\\f\]|\\f\$(.*?)\\f\$', lambda m: m.group(1) or '', t, flags=re.S)
    t = re.sub(r'\\(?:heading|c|b|par|li|a|em|ref|note|plaintable|endplaintable|vartable|endvartable)\b\s?', '', t)
    return re.sub(r'\n{3,}', '\n\n', t).strip()


def short_of(t):
    """The first sentence or two of a description."""
    p = re.split(r'\n\s*\n', plain(t))[0] if t else ''
    p = re.sub(r'\s+', ' ', p).strip()
    p = re.sub(r'[,;:]?\s*(?:[ei]\.[eg]\.|for example)?[,:]?$', '', p)
    p += '.' if p and p[-1].isalnum() else ''
    if len(p) > 240:
        q = p[:240].rfind('. ')
        p = p[:q + 1] if q > 60 else p[:237] + '...'
    return p


def usage_table(t):
    out = []
    for m in re.finditer(r'\\table(.*?)\\endtable', t, re.S):
        body = re.sub(r'\\[ \t]*\n\s*', ' ', m.group(1))                   # (a row may go on after a backslash)
        rows = [[c.strip() for c in r.split('|')] for r in body.strip().splitlines() if '|' in r]
        if not rows:
            continue
        head = [h.lower() for h in rows[0]]
        if not head[0].startswith(('property', 'entry', 'keyword', 'name')):
            continue
        for r in rows[1:]:
            if not r[0]:
                if out and len(r) > 1 and r[1]:
                    out[-1]['help'] = (out[-1].get('help', '') + ' ' + r[1]).strip()   # a line that goes on
                continue
            row = {'name': re.sub(r'\\c\s*', '', r[0]).strip()}
            for h, v in zip(head[1:], r[1:]):
                if h.startswith('descr'):
                    row['help'] = plain(v)
                elif h.startswith('req') and v:
                    row['required'] = 'yes' if v.lower().startswith('y') else ('no' if v.lower().startswith('n') else 'sometimes')
                elif h.startswith('default') and v:
                    row['default'] = v
            u = re.search(r'\[([^\]]+)\]\s*$', row.get('help', ''))
            if u and len(u.group(1)) < 20:
                row['unit'] = u.group(1)
            if re.fullmatch(r'[A-Za-z_][\w./<>-]*', row['name']) and row['name'] != 'type':
                out.append(row)
    return out


def dedent(t):
    lines = [x.rstrip() for x in t.strip('\n').splitlines()]
    n = min([len(x) - len(x.lstrip()) for x in lines if x.strip()] or [0])
    return '\n'.join(x[n:] for x in lines).strip('\n')


def usage_examples(t, name):
    ex = [dedent(m.group(1)) for m in re.finditer(r'\\verbatim(.*?)\\endverbatim', t, re.S)]
    ex = [e for e in ex if ';' in e or '{' in e]
    # (an example of another model, copied along with the header, is none)
    ex = [e for e in ex if not re.search(r'^\s*type\s+[\w:<>]+\s*;', e, re.M) or re.search(r'(?<![\w])%s(?![\w])' % re.escape(name), e)]
    return sorted(ex, key=lambda e: not re.search(r'(?<![\w])%s(?![\w])' % re.escape(name), e))


# -------------------------------------------------------------------------------------- 3. the tutorials and the templates --
class Dicts:
    """Every dictionary of the tutorials, block by block: which words stand where."""

    def __init__(self, root):
        self.root = Path(root)
        self.blocks = []                              # (case, file, path of names, [(key, words)], start, end, text id)
        self.texts = []
        self.cases = set()
        self.index = collections.defaultdict(set)     # word -> blocks it stands in as a value
        tut = self.root / 'tutorials'
        for d, sub, names in os.walk(tut):
            sub[:] = [s for s in sub if s != 'geometry']
            for n in names:
                p = os.path.join(d, n)
                if n.startswith(('All', 'README')) or os.path.getsize(p) > 400000 or re.search(r'\.(gz|stl|obj|C|H|png|eMesh|py|sh|csv|dat|vtk)$', n):
                    continue
                t = Path(p).read_text(errors='replace')
                if '\x00' in t:
                    continue
                self.add(self.case_of(p), os.path.relpath(p, tut), t)
        for d, sub, names in os.walk(self.root / 'etc' / 'caseDicts'):
            for n in names:
                p = os.path.join(d, n)
                t = Path(p).read_text(errors='replace')
                self.add(None, os.path.relpath(p, self.root), t)

    def case_of(self, p):
        d = os.path.dirname(p)
        tut = str(self.root / 'tutorials')
        while len(d) > len(tut):
            if os.path.isdir(os.path.join(d, 'system')):
                c = os.path.relpath(d, tut)
                self.cases.add(c)
                return c
            d = os.path.dirname(d)
        return None

    def add(self, case, name, text):
        t = strip_comments(text)
        tid = len(self.texts)
        self.texts.append(text)
        stack, stmts, last = [('', 0)], [[]], 0
        i, n, depth, q = 0, len(t), 0, False
        while i < n:
            c = t[i]
            if c == '"':
                q = not q
            elif not q:
                if c == '(':
                    depth += 1
                elif c == ')':
                    depth = max(0, depth - 1)
                elif c == '{':
                    w = t[last:i].split()
                    head = ' '.join(w[-1:]) if w and len(w) < 4 else ''
                    stack.append((head.strip('"('), last + len(t[last:i]) - len(t[last:i].lstrip())))
                    stmts.append([])
                    last = i + 1
                elif c == '}':
                    if len(stack) > 1:
                        head, start = stack.pop()
                        st = stmts.pop()
                        self.block(case, name, [s[0] for s in stack[1:]] + [head], st, start, i + 1, tid)
                    last = i + 1
                elif c == ';':
                    w = t[last:i].split()
                    if w:
                        stmts[-1].append((w[0], [x.strip('()"') for x in w[1:12]]))
                    last = i + 1
            i += 1
        self.block(case, name, [], stmts[0], 0, 0, tid)
        for m in re.finditer(r'#include(?:Func|Model|Constraint)\s+(\w+)', t):
            self.block(case, name, ['#' + m.group(1)], [('#include', [m.group(1)])], 0, 0, tid)

    def block(self, case, name, path, st, a, b, tid):
        k = len(self.blocks)
        self.blocks.append((case, name, path, st, a, b, tid))
        for key, words in st:
            for w in words:
                if w:
                    self.index[w].add(k)

    def text(self, k):
        case, name, path, st, a, b, tid = self.blocks[k]
        return dedent(self.texts[tid][a:b]) if b else ''


# where the names of a table stand: file (pattern), keyword(s); anything not here: keyword 'type' or the table's selector
def rule(table):
    R = {
        'fvPatchField': (r'(^|/)0(\.orig)?/', ('type',)), 'pointPatchField': (r'point(Displacement|Motion)|cellDisplacement', ('type',)),
        'functionObject': (r'controlDict|functions|postProcessing|caseDicts/functions', ('type',)),
        'fvModel': (r'fvModels|fvOptions|MRFProperties|caseDicts/fvModels', ('type',)), 'fvConstraint': (r'fvConstraints', ('type',)),
        'RAS': (r'momentumTransport', ('model', 'RASModel')), 'LES': (r'momentumTransport', ('model', 'LESModel')),
        'laminar': (r'momentumTransport', ('model', 'laminarModel')), 'LESdelta': (r'momentumTransport', ('delta',)),
        'thermophysicalTransport': (r'thermophysicalTransport', ('model',)), 'solver': (r'controlDict|Allrun', ('solver',)),
        'ddtScheme': (r'fvSchemes', None), 'gradScheme': (r'fvSchemes', None), 'convectionScheme': (r'fvSchemes', None), 'snGradScheme': (r'fvSchemes', None),
        'laplacianScheme': (r'fvSchemes', None), 'surfaceInterpolationScheme': (r'fvSchemes', None), 'limitedScheme': (r'fvSchemes', None),
        'patchDistMethod': (r'fvSchemes', ('method',)),
        'linearSolver': (r'fvSolution', ('solver',)), 'preconditioner': (r'fvSolution', ('preconditioner',)), 'smoother': (r'fvSolution', ('smoother',)),
        'radiationModel': (r'radiationProperties', ('radiationModel',)), 'absorptionEmissionModel': (r'radiationProperties', ('absorptionEmissionModel',)),
        'scatterModel': (r'radiationProperties', ('scatterModel',)), 'sootModel': (r'radiationProperties', ('sootModel',)),
        'Function1': (r'', None), 'Function2': (r'', None),
        'decompositionMethod': (r'decomposeParDict', ('method', 'decomposer', 'distributor')), 'renumberMethod': (r'renumberMeshDict', ('method',)),
        'viscosityModel': (r'physicalProperties|transportProperties', ('viscosityModel',)), 'waveModel': (r'waveProperties', ('type',)),
        'phaseModel': (r'phaseProperties', ('type',)), 'diameterModel': (r'phaseProperties', ('diameterModel',)),
        'reactionModel': (r'combustionProperties|reactionProperties', ('combustionModel', 'reactionModel', 'model')),
        'combustionModel': (r'combustionProperties', ('combustionModel', 'model')),
        'topoSet': (r'topoSetDict|createZones|snappy|zone', ('source', 'type')), 'zoneGenerator': (r'[zZ]ones?|dynamicMesh|topo|fvModels|functions|controlDict|setFields|snappy|refineMesh', ('type',)),
        'searchableSurface': (r'snappy|blockMesh|surface|topoSet|zone', ('type',)), 'patch': (r'blockMesh|createPatch|snappy|extrude|boundary', ('type',)),
        'fvMeshMover': (r'dynamicMeshDict', ('type',)), 'fvMeshTopoChanger': (r'dynamicMeshDict', ('type',)), 'fvMeshStitcher': (r'dynamicMeshDict', ('type',)),
        'fvMeshDistributor': (r'dynamicMeshDict', ('type',)), 'setWriter': (r'', ('setFormat',)), 'surfaceWriter': (r'', ('surfaceFormat',)),
        'liquid': (r'physicalProperties|cloudProperties|thermo', None), 'chemistryModel': (r'chemistryProperties', ('solver', 'method')),
        'chemistryTabulationMethod': (r'chemistryProperties', ('method',)),
        'relativeVelocityModel': (r'phaseProperties|relativeVelocity|incompressibleDriftFlux', ('relativeVelocityModel',)),
        'GAMGProcAgglomeration': (r'fvSolution', ('processorAgglomerator',)), 'GAMGAgglomeration': (r'fvSolution', ('agglomerator',)),
        'Function2': (r'diffusiveMassTransfer|thermophysicalTransport|physicalProperties', ('type',)),
    }
    return R.get(table)


# what the sources put in place of a setting that is left out, in words a person can use; '' where nothing is worth saying
PLAIN = {
    'postProcess': 'no', 'small': 'a very small number', 'rootSmall': 'a very small number', 'TlowDefault': '0', 'ThighDefault': 'no limit', 'verbatimString::null': '', 'mesh.dynamic()': 'yes when the mesh moves', 'none': 'none',
    'coordSet::axisTypeNames_[coordSet::axisType::DEFAULT]': 'default', '()': '', 'wordList()': '', 'vGreat': 'no limit', '+vGreat': 'no limit', '-vGreat': 'no limit', 'great': 'very large', 'INT_MAX': 'no limit', 'labelMax': 'no limit',
    'motion_.initialCentreOfMass()': 'the centre of mass', 'Time::beginTime()': 'the start', 'Time::endTime()': 'the end', 'None': 'none', 'mesh.parent().name()': 'the name of the mesh', 'mesh.objectRegistry::db().name()': 'the name of the mesh',
    'linearInterpolationWeights::typeName': 'linear', 'clock::getTime()': 'the system clock', 'mesh().globalData().nTotalPoints()': 'the number of points', 'body().c()': 'the centre of mass of the body',
    'parcelCloudList::defaultCloudNames': '(cloud)', 'bb.midpoint()': 'the centre of the box', 'dict.lookup("centreOfMass")': 'centreOfMass', 'dict.lookupOrDefault("orientation", tensor::I)': 'orientation',
    'dict.lookupOrDefault("centreOfMass", vector::zero)': 'centreOfMass', 'vector::zero': '(0 0 0)', 'tensor::I': '(1 0 0 0 1 0 0 0 1)', 'string(",")': '","', 'units::unitless/units.x': '', 'unitless/units.x': '', 'sqrt(2.0)': '1.414',
    'EDCversionNames[EDCdefaultVersion]': 'v2005', 'EDCexp1[int(version_)]': 'set by the version', 'EDCexp2[int(version_)]': 'set by the version', 'Tstd': '298.15 K', 'scalarList(nReactants_, scalar(0))': 'all 0',
}


def in_plain(note):
    """A default that is an expression of the source, in plain words."""
    if note in PLAIN:
        return PLAIN[note]
    m = re.fullmatch(r'(?:this->)?(\w+?)_\.value\(\)', note)
    if m:                                             # (another constant of the same model)
        return 'as ' + m.group(1)
    m = re.fullmatch(r'IOobject::groupName\("(\w+)", \w+(?:\(\))?\)', note)
    if m:                                             # (with the name of the phase behind it, when there is one)
        return m.group(1)
    m = re.fullmatch(r'FixedList<scalar, 3>\(\{(.*)\}\)', note)
    if m:
        return '(%s)' % m.group(1).replace(',', '')
    if 'residualAlpha' in note:
        return 'that of the phase'
    return re.sub(r'\s+', ' ', note.replace('\\', '')).strip() if not re.search(r'\w_\b|::|\w\(', note) else ''


# models of the particle clouds ("parcels"): dictionary keyword -> the classes they derive from
SUBMODELS = collections.OrderedDict((
    ('injectionModel', ('InjectionModel',)), ('particleForces', ('ParticleForce',)), ('dispersionModel', ('DispersionModel',)),
    ('patchInteractionModel', ('PatchInteractionModel',)), ('collisionModel', ('CollisionModel',)), ('pairModel', ('PairModel',)), ('wallModel', ('WallModel',)),
    ('stochasticCollisionModel', ('StochasticCollisionModel',)), ('surfaceFilmModel', ('SurfaceFilmModel',)), ('heatTransferModel.parcel', ('HeatTransferModel',)),
    ('compositionModel', ('CompositionModel',)), ('phaseChangeModel', ('PhaseChangeModel',)), ('devolatilisationModel', ('DevolatilisationModel',)),
    ('surfaceReactionModel', ('SurfaceReactionModel',)), ('atomisationModel', ('AtomisationModel',)), ('breakupModel.parcel', ('BreakupModel',)),
    ('packingModel', ('PackingModel',)), ('dampingModel', ('DampingModel',)), ('isotropyModel', ('IsotropyModel',)), ('averagingMethod', ('AveragingMethod',)),
    ('cloudFunctionObject', ('CloudFunctionObject',)), ('dsmcSubModel', ('BinaryCollisionModel', 'WallInteractionModel', 'InflowBoundaryModel')),
))
# what the sources do not say in a header: written by hand (the places it was read in: the makeXxx.C files beside the class)
NOTES = {
    ('phaseModel', 'purePhaseModel'): 'A moving single-component phase, with an energy equation.',
    ('phaseModel', 'pureIsothermalPhaseModel'): 'A moving single-component phase at constant temperature (no energy equation).',
    ('phaseModel', 'pureStationaryPhaseModel'): 'A stationary single-component phase (a packed bed), with an energy equation.',
    ('phaseModel', 'pureStationaryIsothermalPhaseModel'): 'A stationary single-component phase at constant temperature.',
    ('phaseModel', 'multicomponentPhaseModel'): 'A moving phase that is a mixture of species, with energy and species equations.',
    ('phaseModel', 'multiComponentPhaseModel'): 'Older spelling of multicomponentPhaseModel.',
    ('phaseModel', 'multicomponentIsothermalPhaseModel'): 'A moving phase that is a mixture of species, at constant temperature.',
    ('phaseModel', 'reactingPhaseModel'): 'A moving phase that is a mixture of species with chemical reactions.',
    ('thermo', 'hePsiThermo'): 'A gas by its compressibility psi (density = psi p): for fluid, shockFluid, multicomponentFluid.',
    ('thermo', 'heRhoThermo'): 'A gas or liquid by its density: for buoyant flow, liquids, multiphase phases.',
    ('thermo', 'heSolidThermo'): 'A solid: for the solver modules solid and solidDisplacement.',
    ('thermo', 'bRhoThermo'): 'The burnt gas of the flame-wrinkling solver XiFluid.',
    ('thermo', 'uRhoThermo'): 'The unburnt gas of the flame-wrinkling solver XiFluid.',
    ('thermo', 'liquid'): 'A liquid (or a mixture of liquids) from the built-in property library, e.g. H2O.',
    ('parcelCloud', 'collidingCloud'): 'Particles with particle-particle and particle-wall collisions (soft-sphere model).',
    ('parcelCloud', 'thermoCloud'): 'Particles with heat transfer (energy equation).', ('parcelCloud', 'reactingCloud'): 'Particles or droplets with mass transfer to the gas (evaporation).',
    ('parcelCloud', 'reactingMultiphaseCloud'): 'Multiphase particles (gas, liquid and solid components): devolatilisation and surface reactions (coal, biomass).',
    ('parcelCloud', 'sprayCloud'): 'Fuel sprays: atomisation, droplet breakup and evaporation.',
    ('gradScheme', 'cellLimited<Venkatakrishnan>'): 'Cell-limited gradient with the smooth limiter of Venkatakrishnan.', ('gradScheme', 'cellLimited<cubic>'): 'Cell-limited gradient with a cubic limiter.',
    ('gradScheme', 'edgeCellsLeastSquares'): 'Least-squares gradient over edge-connected cells.', ('gradScheme', 'pointCellsLeastSquares'): 'Least-squares gradient over point-connected cells.',
    ('thermophysicalTransport', 'isotropic'): 'Isotropic heat conduction in a solid (Fourier).',
    ('thermophysicalTransport', 'anisotropic'): 'Anisotropic heat conduction in a solid, with principal conductivities in a coordinate system.',
    ('laminar', 'simplifiedStokes'): 'Laminar flow, viscous stress by the simplified Stokes model (nu grad U).',
    ('laminar', 'simplifiedLambdaThixotropic'): 'Thixotropic fluid (structure parameter lambda), with the simplified stress.',
    ('thermo', 'heheuPsiThermo'): 'Burnt and unburnt gas of the flame-wrinkling solver XiFluid (OpenFOAM 13).',
    ('cloudFunctionObject', 'numberFlux'): 'Number of particles per second through faces.',
    ('cloudFunctionObject', 'volumeFlux'): 'Volume of particles per second through faces.',
    ('cloudFunctionObject', 'massFlux'): 'Mass of particles per second through faces.',
    ('Function1', 'tableFile'): 'A table read from a file.',
}
for _n in ('dynamicParcel', 'dynamicParticle', 'kinematicParcel', 'kinematicParticle', 'multicomponentParcel', 'multicomponentParticle', 'particle', 'tracer'):
    for _t in ('fvModel', 'functionObject'):
        NOTES[(_t, _n + 'Cloud')] = 'The Lagrangian cloud "%s" (its models are in constant/Lagrangian/<cloud>/LagrangianModels), run as a %s.' % (
            _n, 'part of the flow solution (two-way coupling possible)' if _t == 'fvModel' else 'passive cloud (one-way coupling)')
for _n, _d in (('linearFit', 'linear polynomial fit, centred'), ('biLinearFit', 'bilinear polynomial fit, centred'), ('quadraticFit', 'quadratic polynomial fit, centred'),
               ('quadraticLinearFit', 'quadratic fit along, linear across, centred'), ('linearPureUpwindFit', 'linear polynomial fit from the upwind side only'),
               ('quadraticLinearUpwindFit', 'quadratic along, linear across, fit weighted upwind'), ('quadraticUpwindFit', 'quadratic polynomial fit weighted upwind'),
               ('cubicUpwindFit', 'cubic polynomial fit weighted upwind')):
    for _t in ('surfaceInterpolationScheme', 'snGradScheme'):
        NOTES[(_t, _n)] = 'Interpolation by least squares on a wide stencil: ' + _d + '.'
for _m in ('Homogeneous', 'Inhomogeneous', 'InhomogeneousEGR', 'Multicomponent'):
    for _s, _w in (('u', 'unburnt'), ('b', 'burnt')):
        NOTES[('thermo', _s + _m)] = 'Mixture of the %s gas of XiFluid: %s.' % (_w, {'Homogeneous': 'the same fuel-air ratio everywhere', 'Inhomogeneous': 'a fuel-air ratio that varies',
                                                                                   'InhomogeneousEGR': 'a fuel-air ratio that varies, with exhaust gas mixed in', 'Multicomponent': 'several species'}[_m])
# where a class asks for exactly one (or at least one) of several entries: [[alternatives], ...], each a list of keywords.
# Read by hand in the places where the sources say "either ... or", "neither", "both defined" (OpenFOAM 13 and 14).
# the kind of a value by the name of its keyword, for the ones whose reading does not show it
KINDS = {w: k for k, ws in {
    'word': 'patch cloud zoneType model zone phase field name lookUpTableFileName surfaceName faceZone faceSet weightField heatTransferCoefficientModel kernelShape Lagrangian angleFormat filter offsetMode mode '
            'injectionModel granularViscosityModel WallInteractionModel InflowBoundaryModel BinaryCollisionModel agglomerator trimModel surfaceType continuousPhaseName delta breakupModel parcelBasisType patchType '
            'mapMethod fieldTable dataDir nut cellType geometricType meshMover mergeWith parent topSurface motionSolver cellZone strategy minThicknessName region select patchName TAB',
    'fileName': 'file path sample', 'wordList': 'fields patches clouds zones weightFields groundPatches pointZones cellZones faceZones dictNames',
    'vector': 'axis origin centreOfMass basePoint normalVector normal direction e1 e2 e3 zDir pointAbove refDirection refDir centre g UMean', 'vectorList': 'points polygons',
    'scalar': 'lambda h rhoMin rhoMax rhoRef rhoInf p0 theta0 theta1c theta1s nuM rho Cp Pr Prt Tlow Thigh C5 alphaG epsilon Tp As Ts R concentration volumeRatio Av',
    'bool': 'correctPhi degrees writeTime smoothing setAverage', 'label': 'nCorr minIter', 'dictionary': 'coordinateSystem motionSolver function joints waves transform data libs TABCoeffs',
    'function': 'value1 rpm tangentialVelocity', 'Tuple2': 'units', 'unit': 'angularVelocityUnits angleUnits angularAccelerationUnits', 'scalarList': 'processorWeights coeffs kappaCoeffs<8> CvCoeffs<8>',
    'table': 'values es hs', 'field<Type>': 'freestreamValue inletValue fixedValue referenceField', 'searchableSurface': 'surface', 'tensor': 'orientation'}.items() for w in ws.split()}
# read, and found to look into no dictionary of their own although a class above them does
QUIET = {'liquid': 'The properties of this liquid are built in: its name alone is enough. In a dictionary after the name any constant can be replaced (W, Tc, Pc, Tb, rho, Cp, mu ...).',
         'solid': 'The properties of this solid are built in: its name alone is enough. In a dictionary after the name rho, Cp, kappa, Hf and emissivity can be replaced.'}
NO_READS = {'joint': r'P\w+|R[^a]\w*|floating|null|rigid|function\b', 'LagrangianModel': r'RanzMarshallHeatTransfer|SaffmanMeiLift|SchillerNaumannDrag|gravity|pressureGradientForce|pressureWork',
            'averagingMethod': 'basic|dual', 'cloudFunctionObject': 'relativeVelocity|volumeFraction', 'dispersionModel': r'\w+', 'integrationScheme': r'\w+', 'patchDistMethod': 'Poisson',
            'renumberMethod': 'random', 'topoSetSource': 'badQuality.*|boundaryToFace', 'binaryBreakupModel': 'LehrMilliesMewes', 'coalescenceModel': 'AdachiStuartFokkink|DahnekeInterpolation|ballisticCollisions|hydrodynamic', 'sixDoFRigidBodyMotionConstraint': 'orientation', 'ubMixtureMap': r'\w+', 'viscosityModel': 'constant|Newtonian', 'fvModel': 'zeroDimensionalFixedPressure', 'LESfilter': 'simple',
            'rigidBody': 'masslessBody|jointBody', 'fvFieldSource': r'(?!generic)\w+', 'LagrangianFieldSource': r'(?!generic)\w+', 'Function2': 'none|one|zero', 'thermo.mixture': r'\w+', 'fileOperation': r'\w+'}
# settings that stand behind the name, on the same line
IN_LINE = {('motionDiffusivity', 'directional'): '(1 200 0)', ('motionDiffusivity', 'motionDirectional'): '(1 200 0)', ('motionDiffusivity', 'exponential'): '0.1 inverseDistance (wall)',
           ('motionDiffusivity', 'quadratic'): 'inverseDistance (wall)', ('motionDiffusivity', 'file'): 'diffusivityField', ('motionDiffusivity', 'inverseDistance'): '(wall)',
           ('motionDiffusivity', 'inverseFaceDistance'): '(wall)', ('motionDiffusivity', 'inversePointDistance'): '(wall)',
           ('blockEdge', 'arc'): '0 1 (0.5 0.1 0)', ('blockEdge', 'line'): '0 1', ('blockEdge', 'spline'): '0 1 ((0.3 0.1 0) (0.6 0.1 0))', ('blockEdge', 'BSpline'): '0 1 ((0.3 0.1 0) (0.6 0.1 0))',
           ('blockEdge', 'polyLine'): '0 1 ((0.3 0.1 0) (0.6 0.1 0))', ('blockEdge', 'project'): '0 1 (surfaceName)', ('blockEdge', 'projectCurve'): '0 1 (surfaceName)'}
for _n in ('linearFit', 'quadraticFit'):
    IN_LINE[('snGradScheme', _n)] = '1'
_F = {'type': 'field<scalar>', 'required': 'no'}
# entries whose class the name does not lead to (named by a template or a macro): what it reads, by hand
BY_NAME = [
    (r'fvModel|functionObject', r'\w*(?:Parcel|Particle|particle|tracer|parcel)Cloud', {
        'phase': {'type': 'word', 'required': 'no', 'help': 'The phase the particles belong to, in a multiphase flow'},
        'carrierPhase': {'type': 'word', 'required': 'no', 'help': 'The continuous phase that carries the particles; required when a phase is specified'}}),
    (r'fvPatchField', r'compressible::thermalBaffle1D.*', {
        'neighbourPatch': {'type': 'patch', 'required': 'sometimes', 'help': 'The patch on the other side of the baffle'},
        'value': dict(_F, required='yes'), 'thickness': dict(_F, required='sometimes', help='Thickness of the baffle, m; on the side that owns it'),
        'qs': dict(_F, help='Heat source in the baffle, W/m2'), 'baffleActivated': {'type': 'bool', 'required': 'no', 'default': 'true'},
        'qr': {'type': 'word', 'required': 'no', 'default': 'none', 'help': 'Name of the radiative heat flux'}, 'qrRelaxation': {'type': 'scalar', 'required': 'no', 'default': '1'},
        **{n: {'type': 'dictionary', 'required': 'sometimes', 'help': 'Part of the solid (specie, transport, thermodynamics, equationOfState), on the side that owns the baffle'}
           for n in ('specie', 'transport', 'thermodynamics', 'equationOfState')}}),
    (r'laminar', r'simplifiedLambdaThixotropic', {
        **{n: {'type': 'scalar', 'required': 'yes'} for n in ('a', 'b', 'c', 'd', 'nu0', 'nuInf')}, 'sigmay': {'type': 'scalar', 'required': 'no', 'help': 'Yield stress / density, for a Bingham plastic'},
        'residualAlpha': {'type': 'scalar', 'required': 'no', 'default': '1e-6'}}),
]
READS = re.compile(r'\b\w*(?:[dD]ict|[cC]oeffs?|[pP]rops?|[pP]roperties)\w*(?:\(\))?\s*\.\s*(?:template\s+)?(?:lookup\w*|readIfPresent|readEntry|readScalar|read|subDict|optionalSubDict|subOrEmptyDict|found|getOrDefault|toc|isDict)'
                   r'\b(?:\s*<[^;()]*>)?\s*\(\s*([^;]{0,40})|\w_\(\s*"\w+",[^;{}"]{0,60}[dD]ict\w*\)|\bis\s*>>\s*\w+|\(\s*is\s*\)|readList<')
CHOOSES = re.compile(r'(modelType|typeName|type|"type"|"libs"|"\w*(Model|Method|Type|type|Function|solver)"|modelName|\w*::typeName|name|\w*Type\w*)')

ONE_OF = {
    'heatSource': [[['q'], ['Q']]], 'phaseChange': [[['specie'], ['species']]], 'constTransport': [[['Pr'], ['kappa']]],
    'cutLayerAverage': [[['direction'], ['distance']]], 'patchCutLayerAverage': [[['direction'], ['distance']]],
    'Airy': [[['length'], ['period']]], 'omega': [[['omega'], ['rpm']]], 'box': [[['box'], ['min', 'max'], ['boxes']]],
    'flowRateInletVelocityFvPatchVectorField': [[['meanVelocity'], ['volumetricFlowRate'], ['massFlowRate']]],
    'flowRateOutletVelocityFvPatchVectorField': [[['meanVelocity'], ['volumetricFlowRate'], ['massFlowRate']]],
    'swirlFlowRateInletVelocityFvPatchVectorField': [[['volumetricFlowRate'], ['massFlowRate']], [['rpm'], ['omega'], ['swirlNumber'], ['tangentialVelocity']]],
    'swirlInletVelocityFvPatchVectorField': [[['rpm'], ['omega'], ['swirlNumber'], ['tangentialVelocity']]],
    'populationBalanceSetSizeDistribution': [[['populationBalance'], ['phase']]], 'populationBalanceSizeDistribution': [[['populationBalance'], ['phase']]],
    'InjectionModel': [[['massFlowRate'], ['massTotal', 'duration'], ['nParticle']]],
    'manualInjection': [[['file'], ['positions']]], 'volumeInjection': [[['number'], ['numberDensity']]],
    'constantFluxCarrierTransfer': [[['volumeFlux'], ['massFlux']]], 'diskInjection': [[['diameter'], ['innerDiameter', 'outerDiameter']]],
    'flowRateNumberLagrangianScalarFieldSource': [[['volumetricFlowRate'], ['massFlowRate']]], 'totalNumberLagrangianScalarFieldSource': [[['volume'], ['mass']]],
    'LagrangianDistribution': [[['fields'], ['field']]], 'LagrangianFieldValue': [[['fields'], ['field']]], 'Repeat': [[['period'], ['frequency']]],
    'cloudSurfaceDistribution': [[['fields'], ['field']]],
    'streamlines': [[['trackLength'], ['nSubCycle']]],
    'surfaceFieldValue': [[['patch'], ['patches'], ['faceZone'], ['sampledSurface']]],
}
# keywords the reading above cannot see or gets wrong, by class: what the code does there (None: not read)
POROUS = {'type': {'within': 'porosityForceCoeffs', 'type': 'model', 'table': 'porosityModel', 'required': 'yes', 'help': 'The resistance model'},
          'cellZone': {'within': 'porosityForceCoeffs', 'type': 'cellZone', 'required': 'yes', 'help': 'The porous cell zone'},
          'coordinateSystem': {'within': 'porosityForceCoeffs', 'type': 'dictionary', 'required': 'yes', 'help': 'Coordinate system of the coefficient directions'}}
ARRH = {'required': 'yes', 'type': 'dictionary', 'help': 'A dictionary with A, beta and Ta (or Ea) of this limit'}
HAND = {
    'FallOffReactionRate': {'k0': dict(ARRH), 'kInf': dict(ARRH), 'A': None, 'beta': None, 'Ta': None, 'Ea': None},
    'ChemicallyActivatedReactionRate': {'k0': dict(ARRH), 'kInf': dict(ARRH), 'A': None, 'beta': None, 'Ta': None, 'Ea': None},
    'ArrheniusReactionRate': {'Ta': {'required': 'sometimes', 'help': 'Activation temperature; this or Ea is needed'}, 'Ea': {'required': 'sometimes', 'help': 'Activation energy; this or Ta is needed'}},
    'thirdBodyEfficiencies': {'coeffs': {'type': 'pairList', 'help': 'Pairs of a specie and its efficiency: ((H2 2.5) (H2O 12))'}},
    'MichaelisMentenReactionRate': {'S': {'type': 'word', 'help': 'Name of the consumed specie'}},
    'XiProfile': {'XiProfile': None, 'profile': None}, 'moving': {'correctMeshPhi': None},
    'rotorDisk': {'theta0': None, 'theta1c': None, 'theta1s': None, 'trimModel': {'type': 'model', 'table': 'trimModel', 'required': 'yes', 'help': 'How the blades are pitched: fixedTrim (theta0, theta1c, theta1s) or targetCoeff; its settings stand beside it or in <name>Coeffs'},
                  'pointAbove': {'required': 'sometimes', 'help': 'With geometryMode auto: a point above the disk that defines the upward direction'},
                  'origin': {'required': 'sometimes', 'help': 'With geometryMode specified: the centre of the disk'}, 'axis': {'required': 'sometimes', 'help': 'With geometryMode specified: the axis of the disk'}},
    'massTransfer': {'rho': None, 'alphas': {'type': 'pairList', 'required': 'no', 'help': 'Names of the phase fraction fields, if not alpha.<phase>'}, 'rhos': {'type': 'pairList', 'required': 'no', 'help': 'Names of the density fields, if not rho.<phase>'}},
    'waveInletOutletFvPatchField': {'inletValueAbove': {'required': 'yes'}, 'inletValueBelow': {'required': 'yes'}},
    'streamlines': {'writeTime': None, 'trackLength': {'help': 'Tracking step length along the line; either trackLength or nSubCycle'}, 'nSubCycle': {'help': 'Tracking steps per cell; either nSubCycle or trackLength'}, 'interpolationScheme': {'default': 'cellPoint'}},
    'coupledTemperatureFvPatchScalarField': {'value': {'required': 'yes'}, 'qs': {'help': 'Wall heat flux source; either qs or Qs'}, 'Qs': {'help': 'Total wall heat source; either Qs or qs'}},
    'inkJet': {'mover': None}, 'specieFluxBase': {'phase': None}, 'specieDiffusiveFlux': {'phase': None},
    'probes': {'region': {'type': 'word', 'help': 'The mesh region, if there are several'}, 'interpolationScheme': {'default': 'cell'}},
    'timeVaryingMappedFvPatchField': {'perturb': {'type': 'scalar', 'default': '1e-5', 'help': 'Point perturbation to avoid degenerate triangulation, as a fraction of the point cloud extent'}, 'points': {'type': 'fileName', 'default': 'points', 'help': 'Name of the file of points in constant/boundaryData/<patch>'},
                                      'offset': {'type': 'Function1<Type>', 'help': 'Added to the values read'}, 'mapMethod': {'type': 'choice', 'options': ['planarInterpolation', 'nearest'], 'default': 'planarInterpolation'},
                                      'dataDir': {'help': 'The data folder; default constant/boundaryData/<patch>, with points and one folder per time'}},
    'rigidBodySectionalForcesBase': {'axis': {'type': 'choice', 'options': ['x', 'y', 'z'], 'help': 'The direction along which the body is divided into sections'}},
    'multiValveEngine': {'piston': {'help': 'The piston: axis, motion (a function of time, m), patches; also maxMotionDistance, movingFrozenLayerThickness, staticFrozenLayerThickness, cosineScale'},
                         'valves': {'help': 'The valves, each a named dictionary: axis, motion (its lift over time, m), patches, minLift'}},
    'Ramp': {'start': {'default': '0'}}, 'FickianEddyDiffusivity': {'Prt': {'type': 'scalar', 'required': 'yes', 'help': 'Turbulent Prandtl number, typically 0.85'}},
    'Fickian': {'mixtureDiffusionCoefficients': {'required': 'yes'}},
    'sectionalForcesBase': {'rhoRef': None, 'rhoInf': {'type': 'scalar', 'unit': 'kg/m3', 'required': 'sometimes', 'help': 'Density, required when rho is rhoInf (incompressible flow)'}},
    'PhaseChangeModel': {'enthalpyTransfer': {'type': 'choice', 'options': ['latentHeat', 'enthalpyDifference']}},
    'mappedValueFvPatchField': {'value': {'required': 'yes'}, 'average': {'required': 'sometimes', 'help': 'The target mean value; required with setAverage yes'}},
    'surfaceFieldValue': {'patch': {'type': 'patch', 'help': 'The patch over which the operation is evaluated'}, 'patches': {'type': 'patchList', 'help': 'Several patches combined'},
                          'faceZone': {'type': 'faceZone', 'help': 'A zone of faces inside the mesh'}, 'sampledSurface': {'type': 'dictionary', 'help': 'A sampled surface: its type (cutPlane, isoSurface ...) and settings'},
                          'weightField': {'type': 'word'},
                          'surfaceFormat': {'help': 'Required when the values are written (writeFields yes): the surface file format'},
                          'operation': {'help': 'The operation applied to the values; with a weightField the averages and sums are weighted by it (phi gives the average over the flow)'}},
    'porosityForce': POROUS, 'interRegionPorosityForce': {k: v for k, v in POROUS.items() if k != 'cellZone'},
    'nonUnityLewisEddyDiffusivity': {'Prt': {'type': 'scalar', 'required': 'yes', 'help': 'Turbulent Prandtl number, typically 0.85'}},
    'restraint': {'body': {'type': 'word', 'help': 'Name of the body it is applied to', 'required': 'yes'}},
    'joint': {}, 'singleStepReaction': {'reaction': {'type': 'dictionary', 'required': 'yes', 'help': 'The single-step reaction'}},
    'FSD': {'Cv': {'required': 'yes'}, 'ftVarMin': {'required': 'yes'}, 'fuel': {'type': 'word', 'help': 'Name of the fuel specie', 'required': 'yes'}},
    'coefficientMulticomponentMixture': {'<specie>': {'type': 'dictionary', 'required': 'yes', 'help': 'One dictionary per specie, named after it, with its molar mass, heat capacity and transport'}},
    'multicomponentMixture': {'elements': {'within': '<specie>'}, '<specie>': {'type': 'dictionary', 'required': 'yes', 'help': 'One dictionary per specie, named after it, with its molar mass, heat capacity and transport'}},
    'reaction': {'reaction': {'type': 'string', 'required': 'yes', 'help': 'The reaction equation in quotes, e.g. "CH4 + 2O2 = CO2 + 2H2O"; exponents with ^'}},
    'BreakupModel': {k: {'within': 'TAB', 'required': 'sometimes'} for k in ('Comega', 'Cmu', 'WeCrit')},
    'radiationModel': {'solverFreq': {'type': 'label', 'required': 'no', 'default': '1', 'help': 'Number of time steps between radiation solutions'},
                       'absorptionEmissionModel': {'type': 'model', 'table': 'absorptionEmissionModel', 'required': 'yes'},
                       'scatterModel': {'type': 'model', 'table': 'scatterModel', 'required': 'yes'},
                       'sootModel': {'type': 'model', 'table': 'sootModel', 'required': 'no'}},
    'noRadiation': {'absorptionEmissionModel': None, 'scatterModel': None, 'sootModel': None, 'solverFreq': None},
    'boundBox': {'box': {'type': 'box', 'help': 'Two corner points: (0 0 0) (1 1 1)'}, 'min': {'type': 'vector', 'help': 'Lower corner'}, 'max': {'type': 'vector', 'help': 'Upper corner'}},
    'box': {'boxes': {'type': 'boxList', 'help': 'Several boxes: ( (0 0 0) (1 1 1) (2 0 0) (3 1 1) )'}},
    'fvDOM': {k: {'within': 'fvDOM'} for k in ('nTheta', 'nPhi', 'tolerance', 'maxIter')},
    'curvatureSeparation': {'patchRadii': {'type': 'pairList', 'help': 'Radius of each patch: ((patch 0.01)); names may be patterns'}, 'deltaStable': {'unit': 'm'}},
    'LESModel': {'turbulence': {'type': 'bool', 'default': 'true', 'required': 'no', 'help': 'Off: the model viscosity is unchanged'}},
    'fluxLimitedLangmuirHinshelwoodReactionRate': {'Av': {'type': 'entry', 'required': 'sometimes', 'help': 'Surface area per volume, a number or the name of a field (read only when s is given)'}, 'W': {'required': 'sometimes'}},
    'setWriter': {'writeFormat': {'type': 'choice', 'options': ['ascii', 'binary'], 'default': 'ascii', 'required': 'no'},
                  'writeCompression': {'type': 'choice', 'options': ['compressed', 'uncompressed'], 'default': 'uncompressed', 'required': 'no'}},
}
HAND['timeVaryingMappedFixedValueFvPatchField'] = HAND['timeVaryingMappedFvPatchField']
CONTROLS = collections.OrderedDict((
    ('controlDict', ('Time',)),
    ('PIMPLE, SIMPLE, PISO', ('pimpleLoop', 'pimpleNoLoopControl', 'pimpleSingleRegionControl', 'pisoControl', 'simpleControl', 'fluidSolutionControl', 'nonOrthogonalSolutionControl',
                              'singleRegionSolutionControl', 'convergenceControl', 'singleRegionConvergenceControl', 'correctorConvergenceControl',
                              'singleRegionCorrectorConvergenceControl', 'fluidSolver', 'solver')),
    ('decomposeParDict', ('decompositionMethod', 'domainDecomposition')),
))


class Catalogue:
    def __init__(self, version, root, work, probe_too=True):
        self.version, self.root, self.work = str(version), root, Path(work)
        self.work.mkdir(parents=True, exist_ok=True)
        self.toc = parse_toc(foam(root, 'foamToC -all'))
        self.modules = [n for (p, s), names in self.toc.items() if p == 'solver' for n in names]
        with ThreadPoolExecutor(8) as ex:
            texts = list(ex.map(lambda s: foam(root, 'foamToC -noLibs -solver %s -all' % s), self.modules))
        self.has = {s: {(p, u, n) for (p, u), names in parse_toc(t).items() for n in names} for s, t in zip(self.modules, texts)}
        self.schemes = probe_schemes(root, self.work) if probe_too else {}
        self.src = Sources(root)
        self.dicts = Dicts(root)
        self.uses = {}                                 # "table name" -> [case, file, dictionaries] of each tutorial that has it (for try_tutorials.py)
        self.literals = {m for t in self.src.text.values() for m in re.findall(r'"\w+"', t)}
        self.count = collections.Counter(n for names in self.toc.values() for n in set(names))

    def selector(self, table):
        """The keyword whose value names the model: read from the table's own New."""
        r = rule(table)
        if table in ('cloud', 'IATEsource', 'LagrangianModel'):
            return 'type'
        if r and r[1]:
            return r[1][0]
        for s in self.src.byclass.get(table, []) + self.src.class_of(table):
            d = os.path.dirname(s.path)
            for n in (s.stem + 'New.C', 'new' + s.stem[:1].upper() + s.stem[1:] + '.C', s.stem + '.C', s.stem + 'Templates.C', s.stem + 'New.H'):
                t = self.src.text.get(os.path.join(d, n))
                m = t and re.search(r'::New\w*\s*\(.*?lookup\w*(?:<\w+>)?\s*\(\s*"(\w+)"', strip_comments(t), re.S)
                if m:
                    return m.group(1)
                if t and re.search(r'\blookup\w*(?:<\w+>)?\s*\(\s*(?:%s::)?typeName\s*\)' % re.escape(table), strip_comments(t)):
                    q = re.search(r'\bTypeName(?:NoDebug)?\s*\(\s*"(\w+)"', s.head)
                    return q.group(1) if q else table
        if table.endswith(('Scheme', 'Schemes')) or table in ('interpolation', 'smoother', 'preconditioner'):
            return {'smoother': 'smoother', 'preconditioner': 'preconditioner'}.get(table, '(the words of the scheme)')
        return 'type'

    def used(self, table, name, sel):
        """(tutorial cases, blocks) in which the name is chosen."""
        r = rule(table) or (r'', (sel,))
        pat, keys = re.compile(r[0]), r[1]
        cases, blocks, templ = set(), [], []
        many = self.count[name] > 1
        for k in self.dicts.index.get(name, ()):
            case, f, path, st, a, b, tid = self.dicts.blocks[k]
            if r[0] and not pat.search(f) and not f.startswith('etc/'):
                continue
            hit = False
            for key, words in st:
                if name not in words:
                    continue
                if key == '#include':
                    hit = table == 'functionObject'
                elif table == 'solver' and path and path[-1] == 'regionSolvers':
                    hit = words[0] == name
                elif keys is None:
                    if table in ('Function1', 'Function2'):
                        hit = (words[0] == name and len(words) > 1 and key != 'type' and name != 'uniform') or (key == 'type' and not re.search(r'(^|/)0(\.orig)?/|functions|fvModels', f) and not many)
                    elif table == 'ddtScheme':
                        hit = 'ddt' in ' '.join(path + [key])
                    elif table in ('gradScheme', 'laplacianScheme', 'snGradScheme'):
                        want = {'gradScheme': 'gradSchemes', 'laplacianScheme': 'laplacianSchemes', 'snGradScheme': 'snGradSchemes'}[table]
                        hit = any(want in x for x in path) or table == 'snGradScheme' and any('laplacianSchemes' in x for x in path)
                    else:
                        hit = True
                elif key in keys and words[0] == name:
                    # a name that other tables have too counts only where the dictionary around it says the table
                    hit = bool(rule(table)) or not many or any(table.lower()[:6] in x.lower() or len(x) > 4 and x.lower() in table.lower() for x in path + [os.path.basename(f)])
                elif rule(table) is None and not many and words[0] == name and len(words) == 1:
                    hit = True
                elif rule(table) is None and not many and words[0] == name and key.lower().rstrip('s') in table.lower():
                    hit = True
            if hit:
                if case:
                    cases.add(case)
                (blocks if case else templ).append(k)
        # sub-models chosen by the name of their dictionary (drag { type X; }), force lists: "sphereDrag;" as a block name
        return cases, blocks, templ

    def quiet(self, table, name, s, uses):
        """Whether an entry without keywords truly takes none, by its code: nothing in the class or those above it looks into a dictionary (but for the choice of the model itself)."""
        if re.fullmatch('none|no[A-Z]\\w*', name) or table in QUIET or table == 'patch' or re.fullmatch(NO_READS.get(table, ' '), name):
            return True
        if s is None or uses:
            return False
        for i, c in enumerate(self.src.chain(s)):
            for m in READS.finditer(self.src.code_of(c)):
                if not (i and m.group(1) and CHOOSES.match(m.group(1))) and c.cls not in ('dictionary', 'FieldField', 'subModelBase', 'regIOobject', 'IOdictionary'):
                    return False
        return True

    def entry(self, table, sub_tables, name, lib):
        s, pts = self.src.find(name, lib, table, sub_tables[0])
        pairs = [(c, {}) for c in self.src.rate_classes(name)] if table == 'Reaction' else (self.src.chain_env(s) if s else [])
        classes = [c for c, _ in pairs]
        if s is None and table == 'fvPatchField' and name.startswith('prgh'):
            # makePrghPatchScalarField(totalPressure, prghTotalPressure): the plain condition, given for p_rgh
            wrap = self.src.class_of('PrghPressureFvPatchScalarField')
            b = name[4:5].lower() + name[5:]
            base = self.src.find(b, lib, table, sub_tables[0])[0]
            if wrap and base:
                s = wrap[0]
                pairs = [(s, {})] + self.src.chain_env(base)
                classes = [c for c, _ in pairs]
        s = s or (classes[0] if classes else None)
        e = {'name': name, 'table': table, 'for': sub_tables, 'library': lib}
        inside = [m for m in self.modules if any((table, u, name) in self.has[m] for u in sub_tables)]
        e['solvers'] = 'all' if len(inside) == len(self.modules) else sorted(inside)
        if table in SUBMODELS:
            e['solvers'] = 'through a cloud (fvModel "clouds")'
        elif not sub_tables[0][:1].isupper() and not inside and table in ('gradScheme', 'convectionScheme', 'laplacianScheme', 'snGradScheme', 'surfaceInterpolationScheme', 'linearSolver',
                                                                         'preconditioner', 'smoother') or table.startswith('thermo.'):
            e['solvers'] = 'all' if not table.startswith('thermo.') else 'those of thermoPackages'
        sel = self.sel[table]
        kws, examples = collections.OrderedDict(), []
        if s:
            e['header'] = os.path.relpath(s.path, self.root)
            sec = sections_of(s.doc)
            text = sec.get('Description', '')
            e['description'] = short_of(text)
            more = plain(text)
            if len(more) > len(e['description']) + 20:
                e['details'] = more[:2500]
            usage = sec.get('Usage', '') or (text if '\\verbatim' in text or '\\table' in text else '')
            whole = usage + '\n' + text
            for row in usage_table(whole):
                kws[row['name']] = dict(row, source='usage')
            examples = usage_examples(whole, name)
            flat, uses = [], []
            for depth, (c, env) in enumerate(pairs):
                if depth and c.cls in ('regIOobject', 'IOdictionary', 'IOobject', 'dictionary', 'Time'):
                    continue
                flat.append((depth, c, env, None, 'yes'))
                kin, tabs = self.src.helpers(c, self.sel)
                uses += [x for x in tabs if x[0] != table]
                for h, henv, within, need in kin:
                    if h not in classes:
                        flat += [(1, x, xe, within, need) for x, xe in self.src.chain_env(h)[:3]]
            for depth, c, env, inside, need in flat:
                for k in self.src.keywords(c, env):
                    if k['name'] == sel:
                        continue
                    k = dict(k)
                    if inside:
                        k.setdefault('within', inside)
                    if need != 'yes' and k.get('required') == 'yes':
                        k['required'] = need
                    if str(k.get('within', '')).startswith('<type>'):
                        k['within'] = k['within'].replace('<type>', name)
                    o = kws.get(k['name'])
                    if o is None:
                        kws[k['name']] = dict(k, source='code', **({'from': c.cls} if depth else {}))
                    else:
                        for f, v in k.items():
                            if f == 'required':
                                # the code is right about what may be left out and about what it cannot do without
                                o['required'] = v if v == 'no' or v == 'yes' and o['source'].startswith('usage') else o.get('required', v)
                                if o['source'] == 'usage' and v == 'sometimes' and o['required'] == 'no':
                                    o['required'] = 'sometimes'
                            elif v is not None and not o.get(f):
                                o[f] = v
                        if o['source'] == 'usage':
                            o['source'] = 'usage+code'
                if depth and sections_of(c.doc).get('Usage') and depth < 3 and c in classes:
                    read = {k['name'] for k in self.src.keywords(c, env)}
                    for row in usage_table(sections_of(c.doc)['Usage']):
                        if '"%s"' % row['name'] in self.src.code_of(c) and row['name'] not in read:
                            continue                  # (not asked for when it is a base of this class)
                        if row['name'] not in kws:
                            kws[row['name']] = dict(row, source='usage', **{'from': c.cls})
                        elif not kws[row['name']].get('help') and row.get('help'):
                            kws[row['name']]['help'] = row['help']
            # a model that chooses another one from the same dictionary: LESdelta::New(.., dict) -> the keyword delta
            for t2, within, need in uses:
                if t2 not in e.setdefault('uses', []):
                    e['uses'].append(t2)
                n2 = self.sel[t2]
                if (n2 != 'type' or within) and re.fullmatch(r'\w+', n2):
                    o = kws.setdefault(n2, {'name': n2, 'source': 'code', 'required': need})
                    o.update(type='model', table=t2, **({'within': within} if within else {}))
            # a row of a header's table whose name no code of OpenFOAM reads is no keyword
            for n in [n for n, k in kws.items() if k.get('source') == 'usage' and '"%s"' % n not in self.literals and not re.search(r'[<.]', n)]:
                del kws[n]
            # (one that other classes read, but none of this model: try_models.py drops it when OpenFOAM did not look for it)
            own = '\n'.join(self.src.code_of(c) for _, c, _, _, _ in flat)
            for n, k in kws.items():
                if k.get('source') == 'usage' and '"%s"' % n not in own and not re.search(r'[<.]', n):
                    k['unread'] = True
            for c in classes + [c for d, c, x, w, q in flat if c not in classes and not w]:
                hand = HAND.get(c.cls)
                for n, more in (hand or {}).items():
                    if more is None:
                        kws.pop(n, None)
                        e.setdefault('notOwn', []).append(n)
                    elif n not in e.get('notOwn', []):
                        kws.setdefault(n, {'name': n, 'source': 'code'}).update(more)
            if table == 'pointPatchField' and 'value' in kws and any(c.cls == 'fixedValuePointPatchField' for c in classes[1:]) and not any(
                    re.search(r'\bfixedValuePointPatch\w*(?:<\w+>)?\s*\(\s*p\s*,\s*iF\s*,\s*dict\s*,\s*false', self.src.code_of(c)) for c in classes):
                kws['value']['required'] = 'yes'               # (the base class asks for it unless told not to)
            if 'uniformParcelSize' in kws and any(c.cls == 'InjectionModel' for c in classes):
                kws['uniformParcelSize'].update(required='sometimes', help='The quantity that is equal for all parcels: nParticle, mass, volume or surfaceArea; required unless nParticle is specified')
            q = next((m for c in classes[:2] for m in re.finditer(r'\bfieldExpression\s*\(', self.src.code_of(c)) if c.cls != 'fieldExpression'), None)
            if 'field' in kws and any(c.cls == 'fieldExpression' for c in classes) and q:
                # the field may be left out only when the class names one for that case (its 5th argument)
                a = next((x for c in classes[:2] for m in re.finditer(r'\bfieldExpression\s*\(', self.src.code_of(c)) for x in [split_args(balanced(self.src.code_of(c), m.end() - 1)[0])]
                          if len(x) >= 4 and 'const' not in x[0]), [])
                kws['field'].pop('default', None)
                kws['field'].update({'required': 'no', 'default': a[4].strip('"')} if len(a) > 4 and a[4].startswith('"') else {'required': 'yes'})
            groups = [g for c in classes for g in ONE_OF.get(c.cls, [])] + [g for d, c, x, w, q in flat if c not in classes for g in ONE_OF.get(c.cls, [])]
            if any(re.search(r'\bpatchSet\s*\(\s*\w*[dD]ict\w*\s*\)', self.src.code_of(c)) for c in classes) and not any(['patch'] in g for g in groups):
                groups.append([['patches'], ['patch']])
            if not any(re.search(r'\breadMass(?:Total|FlowRate)\s*\(', self.src.code_of(c)) for c in classes if c.cls != 'InjectionModel'):
                groups = [g for g in groups if ['massTotal', 'duration'] not in g]
            if any(c.cls == 'phaseChange' for c in classes[1:]):
                # which species a change of phase concerns is asked by the helper the model itself calls
                own = ' '.join(self.src.code_of(c) for c in classes if c.cls != 'phaseChange')
                one, many = re.search(r'\breadSpecie\s*\([^;]*?(true|false)\s*\)', own), re.search(r'\breadSpecies\s*\([^;]*?(true|false)\s*\)', own)
                if not (one and many):
                    groups = [g for g in groups if ['specie'] not in g]
                    for n, m in (('specie', one), ('species', many)):
                        if m and n in kws:
                            kws[n]['required'] = 'yes' if m.group(1) == 'true' else 'no'
                        elif not m:
                            kws.pop(n, None)
            groups = [[alt for alt in g if all(n in kws for n in alt)] for g in groups]
            groups = [g for g in groups if len(g) > 1]
            if groups:
                e['oneOf'] = groups
                for g in groups:
                    for alt in g:
                        for n in alt:
                            kws[n]['required'] = 'one of'
        for c in classes[:2] if s else []:
            code = self.src.code_of(c)
            # (chosen from a dictionary of another name)
            for m in re.finditer(r'\b(\w+?)(?:<[\w:<>, ]*>)?\s*::\s*New\w*\s*\(([^;]{0,200})', code):
                t2 = m.group(1)[:1].lower() + m.group(1)[1:]
                t2 = m.group(1) if m.group(1) in self.sel else t2
                if t2 in self.sel and t2 not in ('Function1', 'Function2', table, 'fvPatchField') and re.search(r'[dD]ict|[cC]oeff|config|mdData', m.group(2)):
                    if t2 not in e.setdefault('uses', []):
                        e['uses'].append(t2)
            if table.endswith('Scheme') and 'Istream' in c.head:
                arg = re.findall(r'(\w+?)_?\s*\(\s*(?:readScalar\(\s*(?:is|schemeData)\s*\)|is)\s*\)', c.head + code)
                arg = [a for a in arg if a not in ('word', 'schemeName', 'FatalIOErrorInFunction', 'FatalErrorInFunction', 'limiter', 'Limiter', 'tScheme') and len(a) < 30]
                if arg:
                    e['arguments'] = list(collections.OrderedDict.fromkeys(arg))
        for k in kws.values():
            d = k.get('default')
            if d and k.get('type') in ('scalar', 'label', 'bool', None, 'entry') and re.search(r'[A-Za-z_]{2}', d) and d not in ('true', 'false', 'yes', 'no', 'on', 'off', 'region0'):
                k['defaultNote'] = k.pop('default')     # a name or an expression of the source, not a value
            d = k.get('default')
            if d is not None:
                d = re.sub(r'^(scalar|label|word|vector|dimensionedScalar)\((.*)\)$', r'\2', str(d).strip()).strip('"')
                q = re.fullmatch(r'(?:vector::|tensor::|symmTensor::)?(zero|one|Zero|I)', d)
                d = {'vector': '(0 0 0)'}.get(k.get('type'), '0') if q and q.group(1).lower() == 'zero' else '(1 1 1)' if q and q.group(1) == 'one' else '(1 0 0 1 0 1)' if q else d
                q = re.fullmatch(r'\w+\[(?:\w+::)*(\w+)\]', d)
                if q and k.get('options'):
                    d = q.group(1) if q.group(1) in k['options'] else d
                if re.search(r'[()\[\]:]|->|\?|_$', d) and not re.fullmatch(r'\([-\d. e]+\)', d) or re.search(r'\w+\.\w+[(.]', d):
                    k.pop('default')
                    if not re.search(r'null\(\)|List\(\)', d) and len(d) < 60:
                        k['defaultNote'] = d
                else:
                    k['default'] = d
            if re.search(r'typename|::', str(k.get('type', ''))) and 'Function1<' in str(k['type']):
                k['type'] = 'Function1<Type>'
            if k.get('type') == 'time_t':
                k['type'] = 'label'
            if str(k.get('default', '')).startswith(('units.', 'units_.')) or re.fullmatch(r'units\.\w+', str(k.get('defaultNote', ''))):
                k.pop('default', None), k.pop('defaultNote', None)
            if str(k.get('type', '')) in ('Field<Type>', 'Type&'):
                k['type'] = 'field<Type>'
            if k['name'] == 'value' and name == 'fixedValue':
                k['required'] = 'yes'
            if k.get('defaultNote'):
                k['defaultNote'] = in_plain(k['defaultNote'])
                if not k['defaultNote']:
                    del k['defaultNote']
            if k['name'] == 'region' and k.get('type') == 'entry':
                k['type'] = 'word'
        cases, blocks, templ = self.used(table, name, sel)
        e['tutorials'] = len(cases)
        self.uses['%s %s' % (table, name)] = [[self.dicts.blocks[k][0], self.dicts.blocks[k][1], self.dicts.blocks[k][2]] for k in blocks]
        if cases:
            e['tutorialCases'] = sorted(cases, key=lambda c: (c.count('/'), c))[:3]
        e['keywords'] = list(kws.values())
        if examples:
            e['example'], e['exampleFrom'] = examples[0][:3000], 'header'
        else:
            for kind, ks in (('etc/caseDicts', templ), ('tutorial', blocks)):
                best = None
                for k in ks:
                    x = self.dicts.text(k)
                    if x and len(x) < 3000 and (best is None or abs(len(x) - 300) < abs(len(best[0]) - 300)):
                        best = (x, self.dicts.blocks[k][1])
                if best:
                    e['example'], e['exampleFrom'] = best[0], '%s: %s' % (kind, best[1])
                    break
        for k in e['keywords']:
            if table.startswith('thermo.') and k.get('source') == 'usage' and not k.get('required'):
                k['required'] = 'yes'
            if k.get('type') in (None, '', 'entry', '?') and k['name'] in KINDS:
                k['type'] = KINDS[k['name']]
        for t, n, hand in BY_NAME:
            if re.fullmatch(t, table) and re.fullmatch(n, name) and not e['keywords']:
                e['keywords'] = [dict(k, name=q, source='code') for q, k in hand.items()]
        if (table, name) in IN_LINE:
            e['argumentsExample'] = IN_LINE[(table, name)]
        if not e['keywords'] and not e.get('arguments') and self.quiet(table, name, s, bool(e.get('uses'))):
            e['noSettings'] = True
            if table in QUIET and s:
                e['details'] = QUIET[table]
        note = NOTES.get((table, name)) or NOTES.get((table.split('.')[0], name))
        if note and not e.get('description'):
            e['description'] = note
        if name in {n for ns in self.src.alias.values() for n, old in ns if old}:
            e['oldName'] = True
        return e

    def thermo(self, groups):
        """The thermophysical packages: foamToC names each compiled combination (heRhoThermo<pureMixture<const<hConst<
        perfectGas<specie>>,sensibleEnthalpy>>>). -> the list of combinations, as the thermoType dictionary has them; the
        parts become tables of their own (thermo.transport, thermo.thermo, ...)."""
        out, seen = [], {}
        for t in [g for g in groups if g.lower().endswith('thermo')]:
            for n in list(groups[t]):
                m = re.fullmatch(r'(\w+)<(\w+)<(?:(\w+)<(\w+)<(\w+)<(\w+)>>|(\w+)),(\w+)>>+', n)
                if not m:
                    continue
                subs, lib = groups[t].pop(n)
                q = m.groups()
                c = {'type': q[0], 'mixture': q[1], 'energy': q[7]}
                c.update({'properties': q[6]} if q[6] else {'transport': q[2], 'thermo': q[3], 'equationOfState': q[4], 'specie': q[5]})
                key = json.dumps(c, sort_keys=True)
                if key not in seen:
                    seen[key] = dict(c, tables=[], library=lib)
                    out.append(seen[key])
                if t not in seen[key]['tables']:
                    seen[key]['tables'].append(t)
            if not groups[t]:
                del groups[t]
        for c in out:
            c['solvers'] = [m for m in self.modules if any((t, t, self.package(c)) in self.has[m] for t in c['tables'])]
            for part in ('type', 'mixture', 'transport', 'thermo', 'equationOfState', 'energy', 'properties'):
                if c.get(part):
                    groups.setdefault('thermo.' + part, collections.OrderedDict()).setdefault(c[part], [[part], c['library']])
        for n in [n for n in groups.get('chemistryModel', {}) if '<' in n]:
            subs, lib = groups['chemistryModel'].pop(n)
            groups['chemistryModel'].setdefault(n.split('<')[0], [subs, lib])
        return out

    @staticmethod
    def package(c):
        inner = c['properties'] if c.get('properties') else '%s<%s<%s<%s>>' % (c['transport'], c['thermo'], c['equationOfState'], c['specie'])
        return '%s<%s<%s,%s>>' % (c['type'], c['mixture'], inner, c['energy']) + ('' if c.get('properties') else '>')

    def templates(self):
        """The ready-made entries of etc/caseDicts (#includeFunc patchAverage ...): name, folder, text, use in tutorials."""
        out, base = [], Path(self.root) / 'etc' / 'caseDicts'
        used = collections.defaultdict(set)
        for case, f, path, st, a, b, tid in self.dicts.blocks:
            for key, words in st:
                if key == '#include' and case:
                    used[words[0]].add(case)
        for kind in ('functions', 'fvModels', 'fvConstraints', 'annotated', 'mesh', 'solvers', 'surface', 'general', 'preProcessing', 'postProcessing'):
            for f in sorted((base / kind).rglob('*')) if (base / kind).is_dir() else []:
                if not f.is_file() or f.suffix in ('.cfg',):
                    continue
                t = f.read_text(errors='replace')
                d = re.search(r'Description\n(.*?)\n\s*\n?\\\*-', t, re.S)
                out.append({'name': f.name, 'kind': kind, 'path': str(f.relative_to(self.root)), 'description': short_of(dedent(d.group(1))) if d else '',
                            'tutorials': len(used.get(f.name, ())), 'text': re.sub(r'^/\*-.*?\*/\s*', '', t, flags=re.S)[:12000]})
        return out

    def applications(self):
        out = []
        have = set(os.listdir(next(Path(self.root, 'platforms').glob('*/bin'))))
        for p, t in sorted(self.src.text.items()):
            m = re.search(r'^Application\n\s+(\w+)', t[:6000], re.M) if p.endswith('.C') and '/applications/' in p else None
            if m and m.group(1) in have:
                sec = sections_of(t[:t.find('*/', 1200) if t.find('*/', 1200) > 0 else 6000])
                rel = os.path.relpath(p, self.root)
                out.append({'name': m.group(1), 'kind': '/'.join(rel.split('/')[1:-2]) or 'applications', 'path': rel, 'description': short_of(sec.get('Description', '')),
                            'usage': plain(sec.get('Usage', ''))[:3000]})
        # those whose header does not name them: by EXE in Make/files
        for mk in sorted(Path(self.root, 'applications').rglob('Make/files')):
            m = re.search(r'EXE\s*=\s*\S*/(\w+)\s*$', mk.read_text(errors='replace'), re.M)
            if m and m.group(1) in have and m.group(1) not in {a['name'] for a in out}:
                f = mk.parents[1] / (m.group(1) + '.C')
                doc = f.read_text(errors='replace')[:6000] if f.exists() else ''
                sec = sections_of(doc[doc.find('/*'):].split('*/')[1] if doc.count('*/') > 1 else doc)
                rel = os.path.relpath(f, self.root)
                out.append({'name': m.group(1), 'kind': '/'.join(rel.split('/')[1:-2]) or 'applications', 'path': rel, 'description': short_of(sec.get('Description', '')),
                            'usage': plain(sec.get('Usage', ''))[:3000]})
        # what each prints with -help, asked in one shell per eighth of them
        def ask(names):
            return re.findall(r'@@@ (\w+)\n(.*?)(?=@@@|\Z)', foam(self.root, '; '.join('echo "@@@ %s"; %s -help 2>&1' % (n, n) for n in names)), re.S)
        names = [a['name'] for a in out]
        with ThreadPoolExecutor(8) as ex:
            said = {n: h for part in ex.map(ask, [names[i::8] for i in range(8)]) for n, h in part}
        for a in out:
            h = said.get(a['name'], '')
            a['help'] = h[max(h.find('Usage:'), 0):h.find('Using:')].strip()[:3000]
        return out

    def controls(self):
        """The entries of controlDict and of fvSolution's PIMPLE / SIMPLE / PISO dictionaries, by the classes that read them."""
        out = collections.OrderedDict()
        for title, classes in CONTROLS.items():
            for c in classes:
                for s in self.src.byclass.get(c, [])[:1]:
                    d = os.path.dirname(s.path)
                    s.code = '\n'.join(strip_comments(self.src.text[os.path.join(d, n)]) for n in self.src.files[d] if n.endswith('.C') or n == s.stem + '.H')
                    s._kw = None
                    for k in self.src.keywords(s):
                        out.setdefault(title, collections.OrderedDict()).setdefault(k['name'], dict(k, **{'class': c}))
        return {t: list(v.values()) for t, v in out.items()}

    def build(self):
        groups = collections.OrderedDict()
        for (parent, sub), names in sorted(self.toc.items()):
            if parent in SKIP_TABLES or sub in SKIP_TABLES:
                continue
            for n, lib in names.items():
                g = groups.setdefault(parent, collections.OrderedDict())
                g.setdefault(n, [[], lib])[0].append(sub)
        # the names of one table read in as many forms (gases, liquids) as it has sub-tables: thermophysical transport models
        # stand under RAS, LES and laminar in foamToC; they are kept apart from the momentum models here
        for t in ('RAS', 'LES', 'laminar'):
            for n in list(groups.get(t, {})):
                subs, lib = groups[t][n]
                heat = [s for s in subs if 'Thermophysical' in s]
                if heat:
                    g = groups.setdefault(t + 'ThermophysicalTransport', collections.OrderedDict())
                    g[n] = [heat, lib]
                    rest = [s for s in subs if s not in heat]
                    if rest:
                        libs = [self.toc[(t, s)][n] for s in rest]
                        groups[t][n] = [rest, libs[0]]
                    else:
                        del groups[t][n]
        packages = self.thermo(groups)
        # OpenFOAM 13 names a chemistry solver once per gas (ode<chemistryModel<...>>): one entry per solver here
        for n in list(groups.get('basicChemistryModel', {})):
            m = re.match(r'(\w+)<', n)
            if m:
                subs, lib = groups['basicChemistryModel'].pop(n)
                groups['basicChemistryModel'].setdefault(m.group(1), [subs, lib])
        lists = self.schemes
        # foamToC lists only the time schemes of the Lagrangian library, under the name of those of the flow
        for n in [n for n, (subs, lib) in groups.get('ddtScheme', {}).items() if 'Lagrangian' in str(lib)]:
            groups.setdefault('LagrangianDdtScheme', collections.OrderedDict())[n] = groups['ddtScheme'].pop(n)
        for table, keys in (('ddtScheme', ('ddtScheme',)), ('gradScheme', ('gradScheme',)), ('convectionScheme', ('convectionScheme',)), ('laplacianScheme', ('laplacianScheme',)),
                            ('snGradScheme', ('snGradScheme',)), ('surfaceInterpolationScheme', ('surfaceInterpolationScheme', 'interpolationSchemeScalar', 'interpolationSchemeVector')),
                            ('linearSolver', ('linearSolverSymmetric', 'linearSolverAsymmetric')), ('preconditioner', ('preconditionerSymmetric', 'preconditionerAsymmetric')),
                            ('smoother', ('smootherSymmetric', 'smootherAsymmetric'))):
            for k in keys:
                for n in lists.get(k, []):
                    groups.setdefault(table, collections.OrderedDict()).setdefault(n, [[], 'libOpenFOAM.so' if table in ('linearSolver', 'preconditioner', 'smoother') else 'libfiniteVolume.so'])[0].append(k)
        particle = [s for s in {id(x): x for xs in self.src.byname.values() for x in xs}.values() if s.typename and '/lagrangian/' in s.path]
        for t, bases in SUBMODELS.items():
            # models of the particle clouds: their tables are made per cloud type and foamToC does not list them
            for s in particle:
                if s.cls not in bases and any(c.cls in bases for c in self.src.chain(s)[1:]):
                    groups.setdefault(t, collections.OrderedDict()).setdefault(s.typename, [['parcel clouds'], s.lib])
        self.sel = {t: self.selector(t) for t in groups}
        self.sel.update({t: t.split('.')[0] for t in SUBMODELS if t in groups})
        self.sel.update(injectionModel='type', cloudFunctionObject='type', particleForces='(the name of the entry)', dsmcSubModel='(BinaryCollisionModel | WallInteractionModel | InflowBoundaryModel)')
        self.sel.update({t: t.split('.')[1] for t in groups if t.startswith('thermo.')})
        if 'basicChemistryModel' in groups:
            self.sel['basicChemistryModel'] = 'solver'
        self.sel.update(RASThermophysicalTransport='model', LESThermophysicalTransport='model', laminarThermophysicalTransport='model')
        tables = collections.OrderedDict()
        for t, names in groups.items():
            tables[t] = {'selector': self.sel[t], 'count': len(names), 'entries': [self.entry(t, subs, n, lib) for n, (subs, lib) in sorted(names.items())]}
            base = next((s for s in self.src.class_of(t) if s.doc), None)
            if base:
                tables[t]['description'] = short_of(sections_of(base.doc).get('Description', ''))
        return {'format': 1, 'openfoam': self.version, 'build': foam(self.root, 'foamToC -help').split('Build:')[-1].strip().split()[0], 'solverModules': sorted(self.modules),
                'tutorialCases': len(self.dicts.cases), 'tables': tables, 'thermoPackages': packages,
                'templates': self.templates(), 'applications': self.applications(), 'caseControls': self.controls()}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('version')
    ap.add_argument('out')
    ap.add_argument('--root')
    ap.add_argument('--work')
    ap.add_argument('--no-probe', action='store_true', help='leave out the schemes and linear solvers (they need a short run of foamRun each)')
    ap.add_argument('--uses', help='write here where each model stands in the tutorials (try_tutorials.py takes it)')
    a = ap.parse_args()
    root = a.root or '/opt/openfoam' + a.version
    work = a.work or tempfile.mkdtemp(prefix='catalogue_')
    maker = Catalogue(a.version, root, work, not a.no_probe)
    cat = by_hand.apply(maker.build())
    if a.uses:
        Path(a.uses).write_text(json.dumps(maker.uses))
    Path(a.out).write_text(json.dumps(cat, indent=1, sort_keys=False) + '\n')
    n = sum(t['count'] for t in cat['tables'].values())
    es = [e for t in cat['tables'].values() for e in t['entries']]
    print('OpenFOAM %s: %d tables, %d entries; %d with a header, %d with a description, %d with keywords, %d with an example, %d used in tutorials'
          % (a.version, len(cat['tables']), n, sum('header' in e for e in es), sum(bool(e.get('description')) for e in es), sum(bool(e['keywords']) for e in es),
             sum('example' in e for e in es), sum(e['tutorials'] > 0 for e in es)))


if __name__ == '__main__':
    main()
