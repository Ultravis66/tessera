#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Tries the models of the catalogue in OpenFOAM itself, to learn what each really needs.

    python3 -B try_models.py 14 catalogue14.json [--root /opt/openfoam14] [--work <folder>] [-j 12] [--tables fvModel,RAS]

make_catalogue.py reads the sources, and a reader of C++ misses things. OpenFOAM does not: each model is put into a small
case (a box of 125 cells) with its name alone, one time step is run, and OpenFOAM says which keyword is missing. That
keyword is added with a harmless value and the case is run again, until it runs or stops for another reason. What was
asked for is what the model needs. A small library loaded in front of OpenFOAM (watch_reads.C) notes every entry the
model looks for, so that the optional ones are known too. The result is written into the catalogue: 'required' is
corrected, 'tried' says how far it came: runs (a time step was made), reads (all entries were accepted; it stopped later,
most often because the box is no case for it) or not (it stopped for a reason that says nothing about its entries).
try_tutorials.py does the same inside the tutorials; its report is put in as well (--tutorials).
"""
import argparse
import json
import os
import re
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import by_hand

HEAD = 'FoamFile { format ascii; class %s; object %s; }\n'
FIELDS = {  # name: (class, dimensions, value)
    'U': ('volVectorField', '[0 1 -1 0 0 0 0]', '(1 0 0)'), 'p': ('volScalarField', '[1 -1 -2 0 0 0 0]', '1e5'), 'p_rgh': ('volScalarField', '[1 -1 -2 0 0 0 0]', '1e5'),
    'T': ('volScalarField', '[0 0 0 1 0 0 0]', '300'), 'k': ('volScalarField', '[0 2 -2 0 0 0 0]', '0.01'), 'epsilon': ('volScalarField', '[0 2 -3 0 0 0 0]', '0.01'),
    'omega': ('volScalarField', '[0 0 -1 0 0 0 0]', '10'), 'nut': ('volScalarField', '[0 2 -1 0 0 0 0]', '1e-3'), 'alphat': ('volScalarField', '[1 -1 -1 0 0 0 0]', '1e-3'),
    'nuTilda': ('volScalarField', '[0 2 -1 0 0 0 0]', '1e-3'), 'R': ('volSymmTensorField', '[0 2 -2 0 0 0 0]', '(0.01 0 0 0.01 0 0.01)'), 'v2': ('volScalarField', '[0 2 -2 0 0 0 0]', '0.01'),
    'f': ('volScalarField', '[0 0 -1 0 0 0 0]', '0.1'), 'kt': ('volScalarField', '[0 2 -2 0 0 0 0]', '0.01'), 'kl': ('volScalarField', '[0 2 -2 0 0 0 0]', '0.001'),
    'gammaInt': ('volScalarField', '[0 0 0 0 0 0 0]', '1'), 'ReThetat': ('volScalarField', '[0 0 0 0 0 0 0]', '200'), 'sigma': ('volSymmTensorField', '[0 2 -2 0 0 0 0]', '(0 0 0 0 0 0)'),
    'flm': ('volScalarField', '[0 4 -4 0 0 0 0]', '0.001'), 'fmm': ('volScalarField', '[0 4 -4 0 0 0 0]', '0.001'), 'lambda': ('volScalarField', '[0 0 0 0 0 0 0]', '0.5'),
    's': ('volScalarField', '[0 0 0 0 0 0 0]', '0'), 'B': ('volSymmTensorField', '[0 2 -2 0 0 0 0]', '(0.01 0 0 0.01 0 0.01)'), 'A': ('volSymmTensorField', '[0 0 0 0 0 0 0]', '(1 0 0 1 0 1)'),
}
PLAIN = {  # values for keywords whose kind the sources do not say
    'porosityForceCoeffs': ['{ type DarcyForchheimer; cellZone all; d (1 1 1); f (0 0 0); coordinateSystem { type cartesian; origin (0 0 0); coordinateRotation { type axesRotation; e1 (1 0 0); e2 (0 1 0); } } }'],
    'heatTransferCoefficientModel': ['constant'], 'htc': ['1'], 'traction': ['uniform (0 0 0)'], 'locations': ['((0.5 0.5 0.5))'], 'probeLocations': ['((0.5 0.5 0.5))'],
    'phases': ['(T U)', 'T'], 'box': ['(0 0 0) (1 1 1)'], 'bounds': ['(0 1)'], 'planeType': ['pointAndNormal'], 'delta': ['cubeRootVol', '1', '{ type cubeRootVol; }'], 'filter': ['simple'],
    'offsetMode': ['normal'], 'surfaceType': ['closedTriSurface'], 'trimModel': ['fixedTrim', '{ type fixedTrim; }'], 'propellerCurve': ['{ type polynomial; coefficients ((0 1)); }', '{ n 1; reference 1; }'],
    'volumetricFlowRate': ['1', '0.001'], 'convergedAngularVelocity': ['(1 0 0)'], 'fileVsTime': ['((0 "x"))'], 'refValue': ['uniform 1', 'uniform (1 0 0)', 'uniform 300'],
    'pressure': ['uniform 1', '1'], 'points': ['((0.5 0.5 0.5))', '(T)'], 'body': ['T', '"x"'], 'select': ['all', 'patch'], 'Av': ['1'],
}
ASKED = ((r'Unknown porosityModel type', 'porosityForceCoeffs'), (r'Area per unit volume', 'Av'), (r'None of the options selected', 'patch'), (r'neither of keywords box', 'box'), (r'cellZone not specified', 'cellZone'), (r"Neither 'patch' nor 'patches'", 'patch'), (r'Neither rotational speed rpm nor omega', 'omega'))   # words for a missing entry
WANTS = {  # a field whose name decides which conditions fit it
    'nut': r'^nut|^nutk', 'alphat': r'alphat', 'epsilon': r'^epsilon|turbulentMixingLengthDissipation', 'omega': r'^omega|turbulentMixingLengthFreq', 'k': r'^kqR|^kLowRe|turbulentIntensity|^k[A-Z]',
    'f': r'^fWall', 'v2': r'^v2', 'p_rgh': r'^prgh|p_rgh|fixedFluxPressure|^waveAlpha', 'p': r'[pP]ressure|waveTransmissive|syringe|fan|^plenum',
}

# the solver entry of all fields but the pressure
REST = '(U|T|h|e|k|epsilon|omega|nuTilda|R|v2|f|kt|kl|gammaInt|ReThetat|sigma|flm|fmm|lambda|s|B|A|C|q|Yi|specie.*|[a-oq-z][a-zA-Z0-9]*)(Final)?'
# the turbulence model that has the field in which a condition is tried
MODEL_OF = {'omega': ('kOmegaSST', ['k', 'omega', 'nut', 'alphat']), 'v2': ('v2f', ['k', 'epsilon', 'v2', 'f', 'nut', 'alphat']), 'f': ('v2f', ['k', 'epsilon', 'v2', 'f', 'nut', 'alphat'])}


def table_of(field, k):
    return k.get('table')


def env_of(root):
    r = subprocess.run(['bash', '-c', '. %s/etc/bashrc >/dev/null 2>&1; env -0' % root], stdout=subprocess.PIPE)
    return dict(q.split('=', 1) for q in r.stdout.decode(errors='replace').split('\0') if '=' in q)


def watcher(version, root, work):
    """watch_reads.C made into a library for this OpenFOAM."""
    so = Path(work) / ('watch_reads%s.so' % version)
    if not so.exists():
        cmd = ('. %s/etc/bashrc; g++ -std=c++17 -m64 -O1 -DWM_DP -DWM_LABEL_SIZE=32 -DWM_ARCH_OPTION=64 -DNoRepository -Dlinux64 -fPIC -shared -w -I$FOAM_SRC/OpenFOAM/lnInclude '
               '-I$FOAM_SRC/OSspecific/POSIX/lnInclude -o %s %s -ldl' % (root, so, Path(__file__).resolve().parent / 'watch_reads.C'))
        subprocess.run(['bash', '-c', cmd], check=True)
    return str(so)


def reads_of(file, case):
    """{dictionary, as file!a/b: {entry: whether it was there}} of what the library noted."""
    out = {}
    if Path(file).exists():
        for line in Path(file).read_text(errors='replace').splitlines():
            q = line.split('\t')
            if len(q) == 3 and q[0].startswith(str(case)):
                d = out.setdefault(q[0][len(str(case)) + 1:].replace('"', ''), {})
                d[q[1]] = max(int(q[2] == '1'), d.get(q[1], 0))
    return out


def asked_of(reads, base, asked):
    """The entries looked for in the dictionary "base" and those inside it, added to "asked"."""
    if not any(dn == base or dn.startswith(base + '/') for dn in reads):
        # OpenFOAM 13 writes the names with / alone, and leaves out the dictionary around it: 0/T/outlet; the function
        # objects are in controlDict or in a file of their own
        file, _, path = base.partition('!')
        inner = path.partition('/')[2]
        for b in (file + '/' + path, file + '/' + inner, 'system/controlDict!functions/' + path, 'system/controlDict/functions/' + path, 'system/controlDict/' + path, 'system/functions/' + path):
            if path and b[-1] != '/' and any(dn == b or dn.startswith(b + '/') for dn in reads):
                base = b
                break
    for dn, q in reads.items():
        if dn == base or dn.startswith(base + '/') or '!' not in base and dn.startswith(base + '!'):
            pre = dn[len(base) + 1:]
            for k, there in q.items():
                n = '%s/%s' % (pre, k) if pre else k
                asked[n] = max(there, asked.get(n, 0))


def kind_fault(msg, key):
    """Does the message say that the value of this entry is of the wrong kind?"""
    return bool(re.search(r'[!/]%s (?:at|from) line' % re.escape(key), msg)) and 'is undefined in dictionary' not in msg


def page_values(k, value):
    """What a person would put into the input of an optional setting, the way the page asks for it: its default, else a value
    of its kind; then values of other kinds, to see which one OpenFOAM takes. value(k, n): the n-th harmless value."""
    t, d = str(k.get('type') or ''), str(k.get('default') or '')
    first = d if re.fullmatch(r'[-+\d.eE]+|yes|no|on|off|true|false|\([-\d. eE]+\)', d) or d and k.get('options') and d in k['options'] else {'scalar': '0.5', 'label': '1', 'bool': 'yes', 'vector': '(1 0 0)'}.get(t) or value(k, 0)
    return [v for v in dict.fromkeys([first, '0.5', 'uniform 0.5', 'uniform (1 0 0)', '(1 0 0)', '1', 'T', '(T)']) if v]


def to_try(e, given):
    """The settings of a model that did not need to be given, the ones the page has an input of a certain kind for."""
    return [k for k in e['keywords'] if k['name'] not in given and not k.get('within') and '<' not in k['name'] and (k.get('options') or re.match(r'(scalar|label|bool|vector|Function1<|field<)', str(k.get('type') or '')))]


def with_it(e, name):
    """The settings that are needed as soon as this one is given."""
    return [k for k in e['keywords'] if re.search(r'\b%s is given' % re.escape(name), k.get('when') or '')]


def try_kinds(e, given, once, value):
    """Each optional setting given by itself, as the page asks for it. -> {name: 'ok', or [message, the value OpenFOAM took]}."""
    out = {}
    for k in to_try(e, given):
        n, extra, first = k['name'], {q['name']: value(q, 0) or '1' for q in with_it(e, k['name'])}, None
        for v in page_values(k, value):
            rc, msg = once({**extra, n: v})
            if not kind_fault(msg, n):
                out[n] = 'ok' if first is None else [first, v]
                break
            first = first or '%s: %s' % (v, msg[:160])
        else:
            out[n] = [first, None]
    return out


class Tries:
    def __init__(self, version, root, work, cat):
        self.v, self.root, self.work, self.cat = version, root, Path(work), cat
        self.kinds = False                            # (--kinds: the optional settings are tried as well)
        self.env = env_of(root)
        self.work.mkdir(parents=True, exist_ok=True)
        self.so, self.reads = watcher(version, root, self.work), {}
        self.names = {t: [e['name'] for e in T['entries']] for t, T in cat['tables'].items()}
        # the box, and the same box with an inlet and outlet that are joined (a flow that comes in where it goes out)
        self.base = {}
        for kind, ends in (('open', 'inlet { type patch; faces ((0 4 7 3)); } outlet { type patch; faces ((1 2 6 5)); }'),
                           ('cyclic', 'inlet { type cyclic; neighbourPatch outlet; faces ((0 4 7 3)); } outlet { type cyclic; neighbourPatch inlet; faces ((1 2 6 5)); }')):
            self.base[kind] = self.box(self.work / ('base_' + kind), ends)

    def box(self, d, ends):
        shutil.rmtree(d, ignore_errors=True)
        (d / 'system').mkdir(parents=True)
        (d / 'system' / 'controlDict').write_text(self.control('fluid'))
        (d / 'system' / 'blockMeshDict').write_text(HEAD % ('dictionary', 'blockMeshDict') + '''
vertices ((0 0 0) (1 0 0) (1 1 0) (0 1 0) (0 0 1) (1 0 1) (1 1 1) (0 1 1));
blocks (hex (0 1 2 3 4 5 6 7) zone1 (5 5 5) simpleGrading (1 1 1));
boundary (
 %s
 walls { type wall; faces ((0 1 5 4) (3 7 6 2)); } sides { type patch; faces ((0 3 2 1) (4 5 6 7)); } );
''' % ends)
        self.foam('blockMesh', d)
        if not (d / 'constant/polyMesh/faces').exists():
            raise SystemExit('the box could not be meshed')
        return d

    def foam(self, cmd, cwd, timeout=40, watch=None):
        try:
            r = subprocess.run(('WATCH_READS=%s LD_PRELOAD=%s ' % (watch, self.so) if watch else '') + 'nice -n 10 ' + cmd, shell=True, cwd=str(cwd), env=self.env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, stdin=subprocess.DEVNULL, timeout=timeout)
            return r.returncode, r.stdout.decode(errors='replace')
        except subprocess.TimeoutExpired as e:
            return 124, (e.stdout or b'').decode(errors='replace') + '\nTIMEOUT'

    def control(self, solver, extra=''):
        return HEAD % ('dictionary', 'controlDict') + ('solver %s; startFrom startTime; startTime 0; stopAt endTime; endTime 0.002; deltaT 0.001; writeControl timeStep; '
                                                       'writeInterval 1000; writeFormat ascii; runTimeModifiable no;\n%s\n' % (solver, extra))

    def files(self, solver, o):
        """The files of the box for one try. o: {'patch': {(field, patch): text}, 'functions', 'fvModels', 'fvConstraints',
        'momentumTransport', 'schemes': {section: text}, 'solver': {'p': text, 'U': text}, 'fields': [further ones]}"""
        out = {}
        gas = solver != 'incompressibleFluid'
        if o.get('g'):
            out['constant/g'] = HEAD % ('uniformDimensionedVectorField', 'g') + 'dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);\n'
        names = ['U', 'p', 'T'] + (o['fields'] if 'momentumTransport' in o else ['k', 'epsilon', 'nut'] + (['alphat'] if gas else []) + list(o.get('fields', [])))
        if o.get('gravity'):
            names.append('p_rgh')
            out['constant/g'] = HEAD % ('uniformDimensionedVectorField', 'g') + 'dimensions [0 1 -2 0 0 0 0]; value (0 0 -9.81);\n'
        for f in dict.fromkeys(names):
            cls, dims, val = FIELDS[f]
            if not gas and f in ('p', 'p_rgh'):
                dims, val = '[0 2 -2 0 0 0 0]', '0'
            bc = {}
            for q in ('inlet', 'outlet', 'walls', 'sides'):
                fixed = f in ('p', 'p_rgh') and q == 'outlet' or f not in ('p', 'p_rgh', 'nut', 'alphat') and q == 'inlet'
                bc[q] = ('type fixedValue; value uniform %s;' % val) if fixed else 'type zeroGradient;'
            bc['walls'] = {'U': 'type noSlip;', 'k': 'type kqRWallFunction; value uniform 0.01;', 'epsilon': 'type epsilonWallFunction; value uniform 0.01;',
                           'omega': 'type omegaWallFunction; value uniform 10;', 'nut': 'type nutkWallFunction; value uniform 0;',
                           'alphat': 'type compressible::alphatWallFunction; Prt 0.85; value uniform 0;'}.get(f, bc['walls'])
            if o.get('mesh') == 'cyclic':
                bc['inlet'] = bc['outlet'] = 'type cyclic;'
            for (ff, q), text in o.get('patch', {}).items():
                if ff == f:
                    bc[q] = text
            out['0/' + f] = HEAD % (cls, f) + 'dimensions %s;\ninternalField uniform %s;\nboundaryField\n{\n%s\n}\n' % (dims, val, '\n'.join('%s\n{\n%s\n}' % x for x in bc.items()))
            if f in o.get('sources', {}):
                out['0/' + f] += 'sources\n{\n    try1\n    {\n%s\n    }\n}\n' % o['sources'][f]
        if gas:
            out['constant/physicalProperties'] = HEAD % ('dictionary', 'physicalProperties') + (
                'thermoType { type hePsiThermo; mixture pureMixture; transport const; thermo hConst; equationOfState perfectGas; specie specie; energy sensibleEnthalpy; }\n'
                'mixture { specie { molWeight 28.9; } thermodynamics { Cp 1005; hf 0; } transport { mu 1.8e-5; Pr 0.7; } }\n')
        else:
            out['constant/physicalProperties'] = HEAD % ('dictionary', 'physicalProperties') + 'viscosityModel constant; nu 1e-3;\n'
        out['constant/momentumTransport'] = HEAD % ('dictionary', 'momentumTransport') + o.get('momentumTransport', 'simulationType RAS; RAS { model kEpsilon; turbulence on; }')
        s = {'ddtSchemes': 'default Euler;', 'gradSchemes': 'default Gauss linear;', 'divSchemes': 'default Gauss linear;', 'laplacianSchemes': 'default Gauss linear corrected;',
             'interpolationSchemes': 'default linear;', 'snGradSchemes': 'default corrected;', 'wallDist': 'method meshWave;'}
        s.update(o.get('schemes', {}))
        out['system/fvSchemes'] = HEAD % ('dictionary', 'fvSchemes') + '\n'.join('%s { %s }' % q for q in s.items()) + '\n'
        lin = dict({'p': 'solver GAMG; smoother GaussSeidel;', 'U': 'solver PBiCGStab; preconditioner DILU;'}, **o.get('solver', {}))
        out['system/fvSolution'] = HEAD % ('dictionary', 'fvSolution') + (
            'solvers { "(p|p_rgh)" { %s tolerance 1e-6; relTol 0.1; } "(p|p_rgh)Final" { %s tolerance 1e-6; relTol 0; } "rho.*" { solver diagonal; } '
            '"cell(Displacement|Motion).*" { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; } "%s" { %s tolerance 1e-6; relTol 0; } "f(Final)?" { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; } }\n'
            'PIMPLE { nCorrectors 1; pRefCell 0; pRefValue %s; }\n' % (lin['p'], lin['p'], REST, lin['U'], '1e5' if gas else '0'))
        for name in ('fvModels', 'fvConstraints'):
            if o.get(name):
                out[('constant/' if name == 'fvModels' else 'system/') + name] = HEAD % ('dictionary', name) + o[name]
        if o.get('mrf'):
            out['constant/MRFProperties'] = HEAD % ('dictionary', 'MRFProperties') + 'z { cellZone all; origin (0.5 0.5 0.5); axis (1 0 0); omega 1; }\n'
        out['system/controlDict'] = self.control(solver, 'functions\n{\n%s\n}' % o['functions'] if o.get('functions') else '')
        for n, text in o.get('files', {}).items():
            out[n] = HEAD % ('dictionary', os.path.basename(n)) + text
        for n, (cls, text) in o.get('others', {}).items():
            out[n] = HEAD % (cls, os.path.basename(n)) + text
        return out

    def run(self, tag, solver, o, command=None):
        d = self.work / 'try' / re.sub(r'\W', '_', tag)
        shutil.rmtree(d, ignore_errors=True)
        for n, text in self.files(solver, o).items():
            f = d / n
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(text)
        os.symlink(self.base[o.get('mesh', 'open')] / 'constant/polyMesh', d / 'constant/polyMesh')
        rc, log = self.foam(command or 'foamRun', d, watch=d / 'reads.txt')
        self.reads[tag] = reads_of(d / 'reads.txt', d)
        shutil.rmtree(d, ignore_errors=True)
        return rc, log

    # ---- a harmless value for a keyword
    def value(self, k, field, n=0):
        name, typ = k['name'], str(k.get('type') or '')
        cls = FIELDS[field][0] if field else 'volScalarField'
        val = FIELDS[field][2] if field else '1'
        kind = {'volVectorField': 'vector', 'volSymmTensorField': 'symmTensor'}.get(cls, 'scalar')
        if k.get('type') == 'model' and k.get('table') in self.names:
            own = {'LESdelta': 'cubeRootVol', 'setWriter': 'raw', 'surfaceWriter': 'vtk', 'absorptionEmissionModel': 'none', 'scatterModel': 'none', 'generalisedNewtonianViscosityModel': 'Newtonian'}
            v = [own.get(k['table'])] if own.get(k['table']) else self.names[k['table']]
        elif name in PLAIN and not (name == 'box' and n):
            v = PLAIN[name]
        elif k.get('options'):
            v = k['options']
        elif re.search(r'[pP]atch(Name)?$', name) and 'Type' not in name:
            v = ['outlet']
        elif re.search(r'[pP]atches$|patchNames', name) or typ == 'patchList':
            v = ['(walls)', '(outlet)']
        elif typ == 'cellZone':
            v = ['all']
        elif typ == 'faceZone':
            v = ['{ type plane; point (0.5 0.5 0.5); normal (1 0 0); }']
        elif name in ('smoother', 'preconditioner') and table_of(field, k) is None:
            v = {'smoother': ['GaussSeidel'], 'preconditioner': ['DIC', 'DILU']}[name]
        elif name in ('field', 'fieldName'):
            v = ['T', 'U']
        elif name == 'fields':
            v = ['(T)', '(U)', '(T T)', '(T U)', '{ T 300; }', '( T { mean on; prime2Mean off; base time; } )']
        elif re.search(r'axis|direction|normal|span|dir$', name, re.I) and 'Function' not in typ and typ in ('vector', 'entry', 'word', ''):
            v = ['(0 0 1)', 'x', 'distance']
        elif name in ('U', 'p', 'T', 'phi', 'rho', 'k', 'epsilon') and typ in ('word', '', 'entry'):
            v = [name]
        elif name == 'dimensions':
            v = ['[0 0 0 0 0 0 0]']
        elif name in ('valueFraction', 'refGradient', 'refGrad'):
            v = ['uniform 1'] if name == 'valueFraction' else ['uniform ' + {'vector': '(0 0 0)', 'symmTensor': '(0 0 0 0 0 0)'}.get(kind, '0')]
        elif typ == 'code':
            v = ['#{ #}']
        elif name == 'values' and field:
            v = ['((0 %s) (1 %s))' % (val, val)]
        elif name in ('value', 'refValue', 'refGradient', 'valueFraction', 'gradient') and typ in ('', 'entry') or typ == 'field<Type>':
            v = ['uniform ' + (val if field else '1'), 'uniform 0', val]
        elif typ == 'Function1<Type>' and field:
            v = [val]
        else:
            t = typ.replace('Type', kind)
            v = {'scalar': ['0.5'], 'label': ['1'], 'bool': ['no'], 'word': ['T', 'U', 'outlet'], 'string': ['"x"'], 'vector': ['(1 0 0)'], 'tensor': ['(1 0 0 0 1 0 0 0 1)'],
                 'Function1<scalar>': ['1'], 'Function1<vector>': ['(1 0 0)'], 'field<scalar>': ['uniform 1'], 'field<vector>': ['uniform (1 0 0)'], 'wordList': ['(T)'], 'point': ['(0.5 0.5 0.5)'],
                 'Function1<symmTensor>': ['(1 0 0 1 0 1)'], 'field<symmTensor>': ['uniform (1 0 0 1 0 1)'], 'pointField': ['((0.5 0.5 0.5))'], 'dictionary': ['{ }'], 'symmTensor': ['(1 0 0 1 0 1)'],
                 'Function1<label>': ['1'], 'Function2<scalar>': ['1'], 'scalarList': ['(1 1)'], 'fileName': ['"x"']}.get(t, [])
        v = v + [x for x in ('1', val if field else '(1 0 0)', 'uniform ' + (val if field else '1'), '(1 0 0)', 'T', '(T)', '{ }', '((0.5 0.5 0.5))') if x not in v]
        return v[n] if n < len(v) else None

    def learn(self, tag, e, solver, put, field=None, command=None, start=(), at=''):
        """Run with the needed entries found so far until OpenFOAM asks for no more. put(text of the entries) -> o.
        at: the dictionary the entries are put into, as file!a/b."""
        known, asked = {}, {}
        for k in e['keywords']:
            known.setdefault(k['name'], k)
        given, order, nth, res = dict(start), [k for k, _ in start], {}, {'needs': [], 'state': 'not'}
        # one of several is asked for: the first alternative
        for g in e.get('oneOf', []):
            for n in g[0]:
                if not known.get(n, {}).get('within'):
                    given[n] = self.value(known.get(n, {'name': n}), field)
                    order.append(n)
        fields, last, more = [], None, set()
        for turn in range(40):
            o = put(''.join('    %s %s%s\n' % (k, given[k], '' if given[k].startswith('{') else ';') for k in order))
            o['fields'] = list(o.get('fields', [])) + [x for x in fields if x not in o.get('fields', [])]
            if o.get('gravity') is None and last == 'gravity':
                o['gravity'] = True
            o['g'], o['mrf'] = 'g' in more, 'mrf' in more
            rc, log = self.run(tag, solver, o, command)
            asked_of(self.reads.pop(tag, {}), at, asked)
            i = log.find('FOAM FATAL')
            msg = re.sub(r'\s+', ' ', log[i:i + 1500]).strip() if i >= 0 else ''
            if i < 0:
                res['state'] = 'runs' if rc == 0 else ('reads' if 'Time = ' in log or 'floating' in log.lower() or 'sigFpe' in log else 'not')
                res['message'] = '' if rc == 0 else 'stopped (%d) %s' % (rc, log.strip().splitlines()[-1][:120] if log.strip() else '')
                break
            res['message'] = msg[:300]
            if 'uniformDimensionedVectorField g from' in msg and 'g' not in more:
                more.add('g')
                continue
            if 'no MRF zones' in msg and 'mrf' not in more:
                more.add('mrf')
                continue
            key = next((k for pat, k in ASKED if re.search(pat, msg)), None)
            if key and key not in given:
                given[key] = self.value(known.get(key, {'name': key}), field)
                order.append(key)
                res['needs'].append(key)
                last = key
                continue
            # a value of the wrong kind: the next one, for the entry the message names
            path = re.split('[!/]', (re.search(r'(?:file: |in dictionary ")\S*?(?:/0/|/constant/|/system/)([\w!/<>:.]+)', msg) or re.search(r'!([\w/<>:.]+)', msg) or [None, ''])[1])
            wrong = next((x for x in reversed(path) if x in given), None)
            if wrong and re.search(r'wrong token|at least 2 fields|beyond EOF|as a primitive|[Ee]xpected|ill defined|keyword (type|value|values|\w+) is undefined in dictionary "[^"]*/%s"' % re.escape(wrong), msg):
                nth[wrong] = nth.get(wrong, 0) + 1
                v = self.value(known.get(wrong, {'name': wrong}), field, nth[wrong])
                if v is None:
                    break
                given[wrong] = v
                continue
            if 'at least 2 fields' in msg and 'fields' in given and given['fields'] != '(T T)':
                given['fields'] = '(T T)'
                continue
            m = re.search(r'[kK]eyword (\S+) is undefined in dictionary|Essential entry \'(\w+)\' missing|keyword \'?(\w+)\'? not found|Unable to find (?:keyword|entry) \'?(\w+)', msg)
            if m:
                key = next(x for x in m.groups() if x).strip('"\'')
                where = re.search(r'undefined in dictionary "([^"]*)"', msg)
                if key in given or not re.fullmatch(r'[\w.:]+', key):
                    res['state'] = 'not'
                    break
                if where and re.search(r'system/(fvSchemes|fvSolution)|physicalProperties', where.group(1)) and key not in ('smoother', 'preconditioner'):
                    break                             # the box lacks something, not the model
                v = self.value(known.get(key, {'name': key}), field)
                given[key] = v
                order.append(key)
                last = key
                res['needs'].append(key)
                continue
            m = re.search(r'cannot (?:find|open) file.*?/0/(\w+)\b|cannot find file "?\S*/0/(\w+)', msg)
            if m:
                f = m.group(1) or m.group(2)
                if f in FIELDS and f not in fields:
                    fields.append(f)
                    if 'needsFields' not in res:
                        res['needsFields'] = []
                    res['needsFields'].append(f)
                    continue
                break
            # a value of the wrong kind: the next one for the entry asked for last (or the one of the line named)
            if last and last in given and not re.search('matrix|solver', msg[:120]) and re.search(r'wrong token|expected|[Uu]nknown|invalid|not a valid|incorrect|ill defined|Attempt to|is not', msg) and nth.get(last, 0) < 7:
                nth[last] = nth.get(last, 0) + 1
                v = self.value(known.get(last, {'name': last}), field, nth[last])
                if v is not None:
                    given[last] = v
                    continue
            # it read all and stopped elsewhere (a model that this solver does not even know read nothing)
            res['state'] = 'reads' if 'IO ERROR' not in msg[:40] and not re.search(r'Unknown [\w<>, :]+ (type )?"?%s\b' % re.escape(e['name']), msg) else 'not'
            break
        res['given'] = {k: given[k] for k in order}
        res['asked'] = asked
        if 'g' in more:
            res['gravity'] = True
        if self.kinds and res['state'] != 'not':
            def once(values):
                now = {**given, **values}
                o = put(''.join('    %s %s%s\n' % (k, v, '' if v.startswith('{') else ';') for k, v in now.items()))
                o['fields'] = list(o.get('fields', [])) + [x for x in fields if x not in o.get('fields', [])]
                o['g'], o['mrf'] = 'g' in more, 'mrf' in more
                rc, log = self.run(tag, solver, o, command)
                self.reads.pop(tag, None)
                i = log.find('FOAM FATAL')
                return rc, re.sub(r'\s+', ' ', log[i:i + 1500]) if i >= 0 else ''
            res['kinds'] = try_kinds(e, given, once, lambda k, n: self.value(k, field, n))
        return res

    # ---- the tables
    def patch_try(self, e):
        n, scalar = e['name'], any('Scalar' in x for x in e['for'])
        vec = any('Vector' in x for x in e['for'])
        f = next((f for f, p in WANTS.items() if scalar and re.search(p, n)), None) or ('T' if scalar and not (vec and re.search('[vV]elocity', n)) else 'U' if vec else 'R')
        q = 'walls' if re.search(r'[wW]all|noSlip|alphat|contactAngle|externalTemp|coupledTemp|heatFlux', n) else ('inlet' if re.search(r'[iI]nlet', n) and 'Outlet' not in n else 'outlet')
        libs = '    libs ("%s");\n' % e['library'] if e.get('library') and e['library'] != 'libfiniteVolume.so' else ''
        best = None
        for solver in ('fluid', 'incompressibleFluid'):
            if f in ('alphat', 'T') and solver != 'fluid':     # (there is no T in the flow of constant density: the condition would not be made at all)
                continue
            model, fields = MODEL_OF.get(f, (None, []))
            own = {'momentumTransport': 'simulationType RAS; RAS { model %s; turbulence on; }' % model, 'fields': [x for x in fields if solver == 'fluid' or x != 'alphat']} if model else {}
            r = self.learn('fvPatchField_%s_%s' % (n, solver), e, solver, lambda t: dict(own, patch={(f, q): 'type %s;\n%s%s' % (n, libs, t)}, gravity=True if f == 'p_rgh' else None), field=f, at='0/%s!boundaryField/%s' % (f, q))
            if r['state'] == 'runs' and not r['asked']:
                r.update(state='not', message='the box does not read the field %s' % f)
            r['with'] = solver
            r['field'] = f
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def cyclic_try(self, e):
        """A condition for two patches that are joined: on both of them."""
        n, best = e['name'], None
        libs = '    libs ("%s");\n' % e['library'] if e.get('library') and e['library'] != 'libfiniteVolume.so' else ''
        for solver, f in (('fluid', 'T'), ('incompressibleFluid', 'p'), ('fluid', 'U')):
            def put(t):
                text = 'type %s;\n%spatchType cyclic;\n%s' % (n, libs, t)
                return {'mesh': 'cyclic', 'patch': {(f, 'inlet'): text, (f, 'outlet'): text}}
            r = self.learn('cyclic_%s_%s_%s' % (n, solver, f), e, solver, put, field=f, at='0/%s!boundaryField/inlet' % f)
            if r['state'] == 'runs' and not r['asked']:
                r.update(state='not', message='the box does not read the field %s' % f)
            r.update({'with': solver, 'field': f}, needs=['patchType'] + r['needs'], given=dict({'patchType': 'cyclic'}, **r['given']))
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def viscosity_try(self, e):
        """A viscosity that depends on shear, in laminar flow."""
        r = self.learn('visc_' + e['name'], e, 'incompressibleFluid', lambda t: {'momentumTransport': 'simulationType laminar;\nlaminar\n{\n    model generalisedNewtonian;\n    viscosityModel %s;\n%s}\n' % (e['name'], t), 'fields': []},
                       at='constant/momentumTransport!laminar')
        return dict(r, **{'with': 'incompressibleFluid'})

    def heat_try(self, e, table):
        """The transport of heat by turbulence."""
        kind = table.replace('ThermophysicalTransport', '')
        model = {'RAS': 'kEpsilon', 'LES': 'Smagorinsky', 'laminar': 'Stokes'}[kind]
        delta = ' delta cubeRootVol;' if kind == 'LES' else ''
        o = {'momentumTransport': 'simulationType %s; %s { model %s; turbulence on;%s }' % (kind, kind, model, delta), 'fields': {'RAS': ['k', 'epsilon', 'nut', 'alphat'], 'LES': ['k', 'nut', 'alphat'], 'laminar': []}[kind]}
        r = self.learn('%s_%s' % (table, e['name']), e, 'fluid', lambda t: dict(o, files={'constant/thermophysicalTransport': '%s\n{\n    model %s;\n%s}\n' % (kind, e['name'], t)}), at='constant/thermophysicalTransport!' + kind)
        return dict(r, **{'with': 'fluid'})

    def source_try(self, e):
        """The value a source of mass brings in."""
        n, best = e['name'], None
        libs = '    libs ("%s");\n' % e['library'] if e.get('library') and e['library'] != 'libfiniteVolume.so' else ''
        plain = {'U': 'type uniformFixedValue; uniformValue (0 0 0);', 'T': 'type uniformFixedValue; uniformValue 300;', 'k': 'type uniformFixedValue; uniformValue 0.01;', 'epsilon': 'type uniformFixedValue; uniformValue 0.01;'}
        for f in ('epsilon', 'k') if 'urbulentE' in n or 'urbulentK' in n else ('T', 'U', 'k'):
            r = self.learn('fvFieldSource_%s_%s' % (n, f), e, 'fluid', lambda t: {'fvModels': 'try1 { type massSource; libs ("libfvModels.so"); cellZone all; massFlowRate 1e-3; }',
                           'sources': dict(plain, **{f: 'type %s;\n%s%s' % (n, libs, t)})}, field=f, at='0/%s!sources/try1' % f)
            r.update({'with': 'fluid', 'field': f})
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def mover_try(self, e):
        """A mesh that moves: its points stand still here, but all entries are read."""
        n, best = e['name'], None
        libs = '    libs ("%s");\n' % e['library'] if e.get('library') and e['library'] != 'libfiniteVolume.so' else ''
        still = "boundaryField { \".*\" { type fixedValue; value uniform %s; } }\n"
        others = {}
        for q, cls, dims, val in (('pointDisplacement', 'pointVectorField', '[0 1 0 0 0 0 0]', '(0 0 0)'), ('pointDisplacementx', 'pointScalarField', '[0 1 0 0 0 0 0]', '0'),
                                  ('pointMotionU', 'pointVectorField', '[0 1 -1 0 0 0 0]', '(0 0 0)'), ('pointMotionUx', 'pointScalarField', '[0 1 -1 0 0 0 0]', '0')):
            others['0/' + q] = (cls, 'dimensions %s;\ninternalField uniform %s;\n' % (dims, val) + still % val)
        start = (('component', 'x'),) if 'Component' in n else ()
        r = self.learn('mover_' + n, e, 'fluid', lambda t: {'files': {'constant/dynamicMeshDict': 'mover\n{\n    type %s;\n%s%s}\n' % (n, libs, t)}, 'others': others}, at='constant/dynamicMeshDict!mover', start=start)
        r['needs'] += [k for k, _ in start]
        return dict(r, **{'with': 'fluid'})

    @staticmethod
    def better(a, b):
        rank = {'not': 0, 'reads': 1, 'runs': 2}
        return b if a is None or rank[b['state']] > rank[a['state']] else a

    def named_try(self, e, table):
        """fvModels, fvConstraints and function objects: a dictionary of any name."""
        libs = '    libs ("%s");\n' % e['library'] if e.get('library') else ''
        where = {'fvModel': 'fvModels', 'fvConstraint': 'fvConstraints', 'functionObject': 'functions'}[table]
        best = None
        for solver in ('fluid', 'incompressibleFluid'):
            r = self.learn('%s_%s_%s' % (table, e['name'], solver), e, solver, lambda t: {where: 'try1\n{\n    type %s;\n%s%s}\n' % (e['name'], libs, t)},
                           at={'fvModel': 'constant/fvModels!try1', 'fvConstraint': 'system/fvConstraints!try1', 'functionObject': 'system/functions!try1'}[table])
            r['with'] = solver
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def turbulence_try(self, e, table):
        best = None
        for solver in ('incompressibleFluid', 'fluid'):
            libs = '    libs ("%s");\n' % e['library'] if not e.get('solvers') and e.get('library') else ''

            def put(t):
                return {'momentumTransport': 'simulationType %s;\n%s\n{\n    model %s;\n    turbulence on;\n%s%s}\n' % (table, table, e['name'], libs, t), 'fields': [],
                        'fvModels': 'g { type buoyancyForce; libs ("libfvModels.so"); }' if e['name'].startswith('buoyant') else ''}
            r = self.learn('%s_%s_%s' % (table, e['name'], solver), e, solver, put, at='constant/momentumTransport!' + table)
            r['with'] = solver
            r['needs'] = [n for n in r['needs'] if n not in ('model',)]
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def scheme_try(self, e, table):
        """How many words a scheme takes after its name: tried with none, a number, ..."""
        n = e['name']
        where = {'surfaceInterpolationScheme': ('divSchemes', 'default Gauss linear; div(phi,%s) Gauss %s%s;'), 'gradScheme': ('gradSchemes', 'default %s%s;'),
                 'snGradScheme': ('laplacianSchemes', 'default Gauss linear %s%s;'), 'ddtScheme': ('ddtSchemes', 'default %s%s;'), 'convectionScheme': ('divSchemes', 'default Gauss linear; div(phi,U) %s%s;'),
                 'laplacianScheme': ('laplacianSchemes', 'default %s%s;'), }[table]
        args = {'surfaceInterpolationScheme': ['', ' 1', ' 0.5', ' grad(%s)', ' default', ' 0 1', ' linear upwind', ' phi', ' 0.5 linear upwind', ' vanLeer linear upwind', ' 1 0 1', ' 10 linear 50 upwind', ' 0.5 1 1 1'],
                'gradScheme': ['', ' linear', ' leastSquares 1', ' Gauss linear 1', ' 1'], 'snGradScheme': ['', ' corrected', ' corrected 0.5', ' 0.5', ' linear', ' corrected 0.33'],
                'ddtScheme': ['', ' 0.9', ' Euler', ' CoEuler 1', ' 1', ' rDeltaT', ' phi rho 1', ' 1 1'],
                'convectionScheme': [' linear', '', ' Gauss linear', ' upwind phi', ' upwind grad(U)'], 'laplacianScheme': [' linear corrected', '']}[table]
        best = None
        for field in (('U', 'k') if table == 'surfaceInterpolationScheme' else ('U',)):
            for a in args:
                a2 = a % field if '%s' in a else a
                text = where[1] % ((field, n, a2) if table == 'surfaceInterpolationScheme' else (n, a2))
                sch = {where[0]: text}
                if table == 'surfaceInterpolationScheme' and re.search('LimitedGrad|cubic|SFCD', n):
                    pass
                rc, log = self.run('%s_%s_%s_%d' % (table, n, field, args.index(a)), 'incompressibleFluid', {'schemes': sch})
                i = log.find('FOAM FATAL')
                msg = re.sub(r'\s+', ' ', log[i:i + 400]) if i >= 0 else ''
                if rc == 0:
                    return {'state': 'runs', 'arguments': a2.strip(), 'needs': [], 'with': 'incompressibleFluid', 'field': field}
                if i < 0 or 'IO ERROR' not in msg[:40]:
                    best = best or {'state': 'reads', 'arguments': a2.strip(), 'needs': [], 'message': msg[:200]}
        return best or {'state': 'not', 'needs': [], 'message': msg[:200]}

    def linear_try(self, e, table):
        n = e['name']
        sym = {'linearSolver': 'solver %s;', 'preconditioner': 'solver PCG; preconditioner %s;', 'smoother': 'solver smoothSolver; smoother %s;'}[table] % n
        asy = {'linearSolver': 'solver %s;', 'preconditioner': 'solver PBiCGStab; preconditioner %s;', 'smoother': 'solver smoothSolver; smoother %s;'}[table] % n
        best = None
        for key, text, on in (('p', sym, 'linearSolverSymmetric preconditionerSymmetric smootherSymmetric'), ('U', asy, 'linearSolverAsymmetric preconditionerAsymmetric smootherAsymmetric')):
            if not set(on.split()) & set(e['for']):
                continue
            r = self.learn('%s_%s_%s' % (table, n, key), e, 'incompressibleFluid', lambda t: {'solver': {key: text + t.replace('\n', ' ')}}, at='system/fvSolution!solvers/' + ('(p|p_rgh)Final' if key == 'p' else REST))
            r['with'] = 'incompressibleFluid'
            best = self.better(best, r)
        return best

    def function1_try(self, e):
        n = e['name']
        best = None
        for field, base in (('T', '300'), ('U', '(1 0 0)')):
            r = self.learn('Function1_%s_%s' % (n, field), e, 'fluid', lambda t: {'patch': {(field, 'inlet'): 'type uniformFixedValue;\nuniformValue\n{\n    type %s;\n%s}\nvalue uniform %s;' % (n, t, base)}}, field=field, at='0/%s!boundaryField/inlet/uniformValue' % field)
            r['field'] = field
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def zone_try(self, e):
        best = None
        for zt in ('cell', 'face', 'point'):
            r = self.learn('zone_%s_%s' % (e['name'], zt), e, 'fluid', lambda t: {'files': {'system/createZonesDict': 'z1\n{\n    type %s;\n%s}\n' % (e['name'], t if 'zoneType' in t else '    zoneType %s;\n%s' % (zt, t))}},
                           command='createZones -dict system/createZonesDict', at='system/createZonesDict!z1')
            r['needs'] = [x for x in r['needs']]
            r['zoneType'] = zt
            best = self.better(best, r)
            if best['state'] == 'runs':
                break
        return best

    def sampled_try(self, e, table):
        inner = {'sampledSet': ('type sets; libs ("libsampling.so"); setFormat raw; interpolationScheme cell; fields (T); sets { a { type %s; %s } }'),
                 'sampledSurface': ('type surfaces; libs ("libsampling.so"); surfaceFormat vtk; interpolationScheme cell; fields (T); surfaces { a { type %s; %s } }')}[table]
        return self.learn('%s_%s' % (table, e['name']), e, 'fluid', lambda t: {'functions': 'try1 { %s }' % (inner % (e['name'], t))},
                          at='system/controlDict!functions/try1/%s/a' % {'sampledSet': 'sets', 'sampledSurface': 'surfaces'}[table])

    def one(self, item):
        table, e = item
        try:
            if table == 'fvPatchField':
                r = self.patch_try(e)
                if r['state'] != 'runs' and re.search('[jJ]ump|[bB]affle|[cC]yclic|conformed', e['name']) and e['name'] not in ('cyclic', 'cyclicSlip', 'processorCyclic') and 'Conformal' not in e['name']:
                    r = self.better(r, self.cyclic_try(e))
            elif table in ('fvModel', 'fvConstraint', 'functionObject'):
                r = self.named_try(e, table)
            elif table in ('RAS', 'LES', 'laminar'):
                r = self.turbulence_try(e, table)
            elif table.endswith('Scheme'):
                r = self.scheme_try(e, table)
            elif table in ('linearSolver', 'preconditioner', 'smoother'):
                r = self.linear_try(e, table)
            elif table == 'Function1':
                r = self.function1_try(e)
            elif table == 'zoneGenerator':
                r = self.zone_try(e)
            elif table == 'generalisedNewtonianViscosityModel':
                r = self.viscosity_try(e)
            elif table.endswith('ThermophysicalTransport'):
                r = self.heat_try(e, table)
            elif table == 'fvFieldSource':
                r = self.source_try(e)
            elif table == 'fvMeshMover':
                r = self.mover_try(e)
            else:
                r = self.sampled_try(e, table)
        except Exception as x:                       # noqa: BLE001  (one model that cannot be tried does not end the list)
            r = {'state': 'not', 'needs': [], 'message': 'not tried: %r' % x}
        return table, e['name'], r or {'state': 'not', 'needs': [], 'message': 'not tried'}


TABLES = ('fvPatchField', 'fvModel', 'fvConstraint', 'functionObject', 'RAS', 'LES', 'laminar', 'surfaceInterpolationScheme', 'gradScheme', 'snGradScheme', 'ddtScheme', 'convectionScheme',
          'laplacianScheme', 'linearSolver', 'preconditioner', 'smoother', 'Function1', 'zoneGenerator', 'sampledSet', 'sampledSurface', 'generalisedNewtonianViscosityModel', 'RASThermophysicalTransport', 'LESThermophysicalTransport', 'laminarThermophysicalTransport', 'fvFieldSource', 'fvMeshMover')
# what OpenFOAM looks for around every model of a table: no setting of the model itself
FRAME = {'functionObject': 'enabled executeControl writeControl outputControl executeInterval writeInterval outputInterval startTime endTime timeStart timeEnd region log executeAtStart useNamePrefix writeFrequency writeFormat writeCompression',
         'fvPatchField': 'patchType value rpm', 'fvModel': 'active name', 'fvConstraint': 'active name', 'RAS': 'RASModel turbulence printCoeffs viscosityModel', 'LES': 'LESModel turbulence printCoeffs viscosityModel',
         'laminar': 'laminarModel printCoeffs viscosityModel', 'generalisedNewtonianViscosityModel': 'viscosityModel laminarModel', 'smoother': 'maxIter minIter nSweeps', 'preconditioner': 'maxIter minIter', 'zoneGenerator': 'name moveUpdate zone zones', 'linearSolver': 'maxIter minIter log', 'Function1': 'units'}
GENERAL = {'libs', 'type', 'model', 'solver', 'smoother', 'preconditioner', 'zoneType', 'turbulence', 'tolerance', 'relTol'}


def beside(e, asked, tables):
    """A model that is chosen in this entry can read its settings from a dictionary of its name beside the choice (model SchnerrSauer;
    SchnerrSauer { ... }): one row for every choice that needs settings, asked for only with that choice. -> all these names, and
    those of the settings inside (without such a dictionary OpenFOAM looks for them beside the choice)."""
    all_names, settings = set(), set()
    for k in list(e['keywords']):
        if k.get('type') != 'model' or k.get('within'):
            continue
        inner = (tables.get(k.get('table')) or {'entries': []})['entries']
        have = {q['name'] for q in e['keywords']}
        names = {n for x in inner for n in (x['name'], x['name'] + 'Coeffs')} - have
        looked = names & {n for n in asked if n not in GENERAL}
        if not looked:
            continue
        all_names |= names
        settings |= {q['name'] for x in inner for q in x['keywords']} - have
        for x in inner:
            need = [q['name'] + (' (%s)' % {'J/kg': 'm2/s2'}.get(q['unit'], q['unit']) if q.get('unit') not in (None, '', '-') else '') for q in x['keywords'] if q.get('required') == 'yes' and q.get('within') in (None, x['name'], x['name'] + 'Coeffs')]
            if need:
                e['keywords'].append({'name': x['name'] + ('' if looked & {y['name'] for y in inner} else 'Coeffs'), 'type': 'dictionary', 'required': 'sometimes', 'when': '%s is %s' % (k['name'], x['name']),
                                      'source': 'tried', 'help': 'Its settings: ' + ', '.join(need)})
    return all_names, settings


def apply(e, r, models=(), tables=None):
    """Put what a try told into the entry of the catalogue. models: the names of the models of its table (a dictionary named after one
    of them is not an entry of this one). tables: all tables, for the models that are chosen inside this one."""
    t = {'state': r['state']}
    for k in ('with', 'field', 'arguments', 'needsFields', 'gravity', 'in'):
        if r.get(k):
            t[k] = r[k]
    if r['state'] == 'not' and r.get('message'):
        t['message'] = r['message'][:200]
    e['tried'] = t
    if r.get('given'):
        t['given'] = r['given']
    if 'arguments' in r:
        e['argumentsExample'] = r['arguments'] or e.get('argumentsExample') or ''
    if e.get('argumentsExample'):
        e.pop('noSettings', None)
    groups = [n for g in e.get('oneOf', []) for alt in g for n in alt]
    asked, needs = r.get('asked') or {}, list(r['needs'])
    own = next((d for d in (e['name'], e['name'] + 'Coeffs') if asked.get(d) == 1), '')
    if own and any(n.startswith(own + '/') for n in asked):
        # (its settings stood in a dictionary of its name: what was found in there is what it needs)
        mine = {k['name'] for k in e['keywords']}
        asked = dict(asked, **{n[len(own) + 1:]: there for n, there in asked.items() if n.startswith(own + '/') and n[len(own) + 1:] in mine})
        needs = [n for n in needs if n != own] + [k['name'] for k in e['keywords'] if k.get('required') == 'yes' and asked.get(k['name'])]
    inner, settings = beside(e, asked, tables or {})
    kw = {k['name']: k for k in e['keywords']}
    shared = 'in' in r and e['table'] not in TABLES   # (its entries may stand in one dictionary with those of other models)
    for n in needs:
        if n in GENERAL and not (n in ('smoother', 'preconditioner') and (n in kw or e.get('table') == 'linearSolver')):
            continue
        if n in e.get('notOwn', []) or n in inner or (n in settings and n not in kw):   # (read by a model it chooses: listed there)
            continue
        if n not in kw and (shared or n + 'Coeffs' in asked or any(k.get('within') == n + 'Coeffs' for k in kw.values())):
            continue                                 # (the second: another name of the dictionary its settings stand in)
        if n not in kw:
            kw[n] = {'name': n, 'type': 'entry', 'source': 'tried'}
            e['keywords'].append(kw[n])
        if n not in groups and not (kw[n].get('required') == 'sometimes' and kw[n].get('when')):
            kw[n].pop('default', None), kw[n].pop('defaultNote', None)      # (it does not start with it, so it is none here)
            kw[n]['required'] = 'yes'                 # (one with a known condition was needed for the values tried: it keeps its condition)
    # a setting whose value has to be written as a field: "uniform 10", where the source reads it by a class of its own
    for n, v in list((r.get('given') or {}).items()) + [(n, q[1]) for n, q in (r.get('kinds') or {}).items() if q != 'ok' and q[1]]:
        if n in kw and str(v).startswith('uniform ') and not str(kw[n].get('type')).startswith('field<'):
            kw[n]['type'] = 'field<vector>' if '(' in str(v) else 'field<scalar>'
    if not e['keywords'] and r['state'] != 'not' and not r.get('arguments') and (e.get('header') or r['state'] == 'runs'):
        e['noSettings'] = True
    if r['state'] == 'runs':
        for n, k in kw.items():
            if '<' in n:                              # (names the person gives, not tried)
                continue
            if k.get('required') == 'yes' and n not in needs and n not in groups and n not in GENERAL and not k.get('within'):
                # (looked for, not there, and it ran: it can be left out)
                k['required'] = 'no' if k.get('source') != 'code' or asked.get(n) == 0 else 'sometimes'
            elif k.get('required') == 'sometimes' and not k.get('when') and asked and not k.get('within'):
                if asked.get(n) == 0:
                    k['required'] = 'no'              # (looked for, not there, and it ran)
                elif n not in asked and k.get('from') == 'fvPatchField':
                    e['keywords'].remove(k)           # (this condition does not read the value it stands for)
        if asked:
            # a row of the header that nothing of this model reads, and OpenFOAM did not look for
            e['keywords'] = [k for k in e['keywords'] if not (k.get('unread') and k['name'] not in asked and not k.get('within'))]
            # what it looked for and the sources did not show
            alias = {a for k in e['keywords'] for a in k.get('aliases') or []}
            own = {n[:-6] for n in asked if n.endswith('Coeffs')}      # (dictionaries named after a model: a second place for the same settings)
            old = {'points', 'select'} if 'cellZone' in kw else set()      # (generatedCellZone.C: former ways to say the zone)
            for n, there in asked.items() if not shared else ():
                if n in old or n in models or n in inner or n in settings or re.sub('Coeffs$', '', n) in models | own or n in ('deltaCoeff', 'internalField', 'beginTime'):
                    continue
                if re.fullmatch(r'[A-Za-z][\w.]*', n) and n not in kw and n not in GENERAL and n not in FRAME.get(e['table'], '').split() and n not in alias and n not in e.get('notOwn', []) \
                        and n not in (e['name'], e['name'] + 'Coeffs') and '_' not in n[-1:]:
                    e['keywords'].append({'name': n, 'type': 'entry', 'source': 'asked', 'required': 'no'})


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('version')
    ap.add_argument('catalogue')
    ap.add_argument('--root')
    ap.add_argument('--work')
    ap.add_argument('--tables', default=','.join(TABLES))
    ap.add_argument('--only', default='')
    ap.add_argument('-j', type=int, default=2)
    ap.add_argument('--report')
    ap.add_argument('--reuse', help='a report of an earlier try: what ran there is taken over, the rest is tried again')
    ap.add_argument('--tutorials', help='the report of try_tutorials.py: it counts for the models that do not run in the box')
    ap.add_argument('--again', default='reads,not', help='with --reuse: the states that are tried again')
    ap.add_argument('--kinds', action='store_true', help='give each optional setting by itself as well, as the page asks for it: does OpenFOAM take a value of that kind?')
    a = ap.parse_args()
    cat = json.loads(Path(a.catalogue).read_text())
    work = a.work or tempfile.mkdtemp(prefix='try_models_')
    T = Tries(a.version, a.root or '/opt/openfoam' + a.version, work, cat)
    T.kinds = a.kinds
    for t in ('RAS', 'LES', 'laminar'):              # (the name of the model's own dictionary is no keyword in it)
        for e in cat['tables'].get(t, {'entries': []})['entries']:
            e['keywords'] = [k for k in e['keywords'] if k['name'] not in ('RAS', 'LES', 'laminar')]
    items = [(t, e) for t in a.tables.split(',') if t in cat['tables'] for e in cat['tables'][t]['entries'] if not a.only or re.fullmatch(a.only, e['name'])]
    by_hand.apply(cat)
    known = {(t, n): r for t, n, r in json.loads(Path(a.reuse).read_text())} if a.reuse else {}
    known = {k: r for k, r in known.items() if r['state'] not in a.again.split(',')}
    with ThreadPoolExecutor(a.j) as ex:
        done = list(ex.map(lambda q: (q[0], q[1]['name'], known[q[0], q[1]['name']]) if (q[0], q[1]['name']) in known else T.one(q), items))
    shutil.rmtree(Path(work) / 'try', ignore_errors=True)
    count = {}
    inside = {(t, n): r for t, n, r in json.loads(Path(a.tutorials).read_text())} if a.tutorials else {}
    done = [(t, n, inside.pop((t, n), r) if r['state'] != 'runs' else r) for t, n, r in done]
    done += [(t, n, r) for (t, n), r in inside.items() if t not in TABLES]
    models = {t: {e['name'] for q in (t, 'LESdelta') for e in cat['tables'].get(q, {'entries': []})['entries']} for t in cat['tables']}
    index = {(t, e['name']): e for t in cat['tables'] for e in cat['tables'][t]['entries']}
    forms = False
    for t, n, r in sorted(done, key=lambda q: q[0] in TABLES):      # (the models that are chosen inside others first)
        if t in TABLES and not forms:                               # (their settings are listed in the forms: with the lines by hand)
            forms = bool(by_hand.apply(cat))
        if (t, n) not in index:
            continue
        count.setdefault(t, {}).setdefault(r['state'], 0)
        count[t][r['state']] += 1
        apply(index[(t, n)], r, models[t], cat['tables'])
    if a.report:
        Path(a.report).write_text(json.dumps([[t, n, r] for t, n, r in done], indent=0))
    by_hand.apply(cat)
    if not a.only:
        Path(a.catalogue).write_text(json.dumps(cat, indent=1) + '\n')
    print('OpenFOAM %s: %d models tried' % (a.version, len(items)))
    for t, n, r in done:
        for k, q in (r.get('kinds') or {}).items():
            if q != 'ok':
                print('  wrong kind: %s %s, %s: %s; taken: %s' % (t, n, k, q[0], q[1]))
    for t, c in count.items():
        print('  %-28s %s' % (t, ', '.join('%s %d' % q for q in sorted(c.items()))))


if __name__ == '__main__':
    main()
