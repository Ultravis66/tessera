# SPDX-License-Identifier: GPL-3.0-or-later
"""The regions of a case that has more than one mesh: parts of another material beside the case's own mesh, joined at the walls
they share (made by tools/solver/cht.py, tools/solver/regions_mesh.py or tools/parts/parts.py).

setup.py writes a solid region with constant properties and four conditions on its surfaces. This module adds, per region:

  - its kind: a solid, a second fluid (heat exchanger) or a porous block the fluid seeps through;
  - properties that change with temperature or differ by direction, heat made inside, electric heating;
  - radiation, a total heat, values that change over time on its surfaces;
  - the contact where two regions meet: perfect, with a resistance, or with a thin layer between them.

It has no switch: it is there when the mesh has regions, and changes no file until something of this is asked for.

A fluid region is set up by setup.py itself, as a case of its own whose mesh is the region's (a folder of links in the
temporary directory); its form stands in the region's section with px.regions.<region>.fluid. in front of every path."""
import copy
import hashlib
import os
import re
import tempfile
from pathlib import Path

import setup as S
from physics import _solidprops as P

ADDITION = ('regions', 'Regions', '')
ALWAYS = True                               # no switch: fits() alone decides
KINDS = [['solid', 'Solid'], ['fluid', 'Separate fluid'], ['porous', 'Porous medium']]
CONTACT = {'kind': 'perfect', 'resistance': 1e-4, 'thickness': 1e-4, 'conductivity': 1.0}
POROUS = {'darcy': [1e8, 1e8, 1e8], 'forchheimer': [0.0, 0.0, 0.0]}
TAKEN = ('physics', 'fluid', 'initial')     # the sections of a fluid region's own form that are shown
SHARED = ('numerics', 'run', 'monitors')    # what a fluid region takes from the case


def fits(ctx):
    return ctx.cht


def raw(model):
    return ((model.get('px') or {}).get('regions') or {})


def values(model, r):
    """What this module keeps of one region, the defaults filled in (the fluid's own setup left as it is)."""
    v = dict({'kind': 'solid'}, **P.DEFAULTS, **copy.deepcopy(POROUS))
    v.update({k: x for k, x in raw(model).get(r, {}).items() if x is not None})
    return v


def defaults(model):
    return {}


# ------------------------------------------------------------- a fluid region --
def twin(case, r):
    """A folder that looks like a case whose own mesh is the region's (links; nothing is written into the case)."""
    d = Path(tempfile.gettempdir()) / ('tessera_regions_%d' % os.getuid()) / hashlib.md5(('%s:%s' % (Path(case).resolve(), r)).encode()).hexdigest()
    for name, target in (('constant', Path(case).resolve() / 'constant' / r), ('log.checkMesh', Path(case).resolve() / ('log.checkMesh.' + r))):
        link = d / name
        if not link.is_symlink() or os.readlink(link) != str(target):
            d.mkdir(parents=True, exist_ok=True)
            if link.is_symlink():
                link.unlink()
            os.symlink(target, link)
    return d


def fluid_model(case, model, r):
    """The setup of a fluid region: its own physics, boundaries and start, with the case's time, numerics and run."""
    t = twin(case, r)
    sub = S.defaults(t)
    if sub['physics']['flow'] == 'incompressible':
        sub = S.set_value(t, sub, 'physics.flow', 'compressible')
        sub['physics']['turbulence'] = 'laminar'
    sub = S.merge(sub, raw(model).get(r, {}).get('fluid') or {})
    for key in ('numerics', 'run'):
        sub[key] = copy.deepcopy(model[key])
    sub['physics']['time'] = model['physics']['time']
    sub['initial']['potentialFlow'] = False
    sub['run']['staged'] = sub['run']['sweep'] = False
    return sub


def fluid_ctx(ctx, r):
    if not hasattr(ctx, '_region_ctx'):
        ctx._region_ctx = {}
    if r not in ctx._region_ctx:
        ctx._region_ctx[r] = S.Ctx(twin(ctx.case, r), fluid_model(ctx.case, ctx.m, r))
    return ctx._region_ctx[r]


def fluids(ctx):
    return [r for r in ctx.regions if values(ctx.m, r)['kind'] != 'solid']


def set_value(case, model, path, value):
    """Asked before setup.set_value changes anything: a value of a fluid region goes through that region's own setup, with
    all that follows from it there."""
    m = re.match(r'^px\.regions\.(\w[\w+-]*)\.fluid\.(.+)$', path)
    if not m or m.group(1) not in S.read_regions(case):
        return None
    r, inner = m.groups()
    t = twin(case, r)
    sub = S.set_value(t, fluid_model(case, model, r), inner, value)
    model = copy.deepcopy(model)
    model.setdefault('px', {}).setdefault('regions', {}).setdefault(r, {})['fluid'] = {k: v for k, v in sub.items() if k not in SHARED}
    return model


def fluid_form(ctx, r):
    """The fields of a fluid region: its flow, fluid, start and boundaries."""
    t = twin(ctx.case, r)
    form = S.form(t, fluid_model(ctx.case, ctx.m, r))
    front = 'px.regions.%s.fluid.' % r
    out = []
    for name in TAKEN:
        for f in S.section(form['sections'], name)['fields']:
            p = str(f.get('path') or '')
            if f.get('action') or f['type'] == 'add' or p in ('physics.time', 'initial.potentialFlow', 'initial.fromCase', 'initial.referenceSpeed') \
                    or (p.startswith('px.') and p.endswith('.on')):
                continue
            f = dict(f)
            if p:
                f['path'] = front + p
            if p == 'physics.flow':
                f['options'] = [o for o in f['options'] if o[0] in ('compressible', 'buoyant')]
                f['help'] = 'A gas or liquid with the energy equation (set Density to "constant" for a liquid), or buoyant flow.'
            out.append(f)
    roles = [x for x in form['roles'] if x[0] not in ('supersonicInlet', 'supersonicOutlet', 'periodic', 'slidingInterface')]
    for b in form['boundaries']:
        if b['fixed']:
            continue
        shared = bool(b['coupledTo'])
        out.append(S._field(None, 'Boundary ' + b['patch'], 'info', '', heading=True))
        if shared:
            out.append(S._field(None, 'Coupled wall', 'info', 'conjugate heat transfer with %s' % ('the main mesh' if b['coupledTo'] in ('region0', S.FLUID_REGION) else b['coupledTo'])))
        else:
            out.append(S._field(front + 'boundaries.%s.role' % b['patch'], 'Type', 'choice', b['role'],
                                options=([['unassigned', 'choose…']] if b['role'] == 'unassigned' else []) + roles, help='Condition at this boundary (%d faces).' % b['faces']))
        out += [dict(f, path=front + f['path']) for f in b['fields'] if not f.get('action')]
    return out


def fluid_files(ctx, r):
    """The files of a fluid region in its folders."""
    sub = fluid_ctx(ctx, r)
    out = {}
    for name, text in S.generate(sub.case, sub.m).items():
        top, _, rest = name.partition('/')
        if name in ('system/controlDict', 'system/decomposeParDict', 'constant/dynamicMeshDict'):
            continue
        out['%s/%s/%s' % (top, r, rest)] = text.replace('location    "%s"' % top, 'location    "%s/%s"' % (top, r))
    return out


# ------------------------------------------------------- where two regions meet --
def neighbours(case, region):
    """{patch: (neighbour region, neighbour patch)} of the shared walls of a region (None: the case's own mesh)."""
    f = Path(case) / 'constant' / (region or '') / 'polyMesh' / 'boundary'
    out = {}
    if f.exists():
        for m in re.finditer(r'([A-Za-z_][\w.+-]*)\s*\{([^{}]*)\}', S.strip_comments(f.read_text(errors='replace'))):
            n, q = [re.search(r'\b%s\s+([\w.+-]+)\s*;' % k, m.group(2)) for k in ('neighbourRegion', 'neighbourPatch')]
            if n:
                out[m.group(1)] = (n.group(1), q.group(1) if q else '')
    return out


def contacts(ctx):
    """[(region, patch, neighbour region or None for the main mesh, its patch, values)]: each pair of touching walls once, kept
    with the first region of the list that has it."""
    out = []
    for r in ctx.regions:
        for patch, (nr, np_) in neighbours(ctx.case, r).items():
            nr = nr if nr in ctx.regions else None
            if nr and ctx.regions.index(nr) < ctx.regions.index(r):
                continue
            kept = ((raw(ctx.m).get(r) or {}).get('contact') or {}).get(patch) or {}
            out.append((r, patch, nr, np_, dict(CONTACT, **{k: v for k, v in kept.items() if v is not None})))
    return out


def contact_coefficient(c):
    """W/(m2 K) of what lies between two touching walls, 0 for a perfect contact."""
    if c['kind'] == 'resistance':
        return 1 / float(c['resistance']) if float(c['resistance']) > 0 else 0.0
    if c['kind'] == 'layer':
        return float(c['conductivity']) / float(c['thickness']) if float(c['thickness']) > 0 else 0.0
    return 0.0


def contact_entries(c):
    h = contact_coefficient(c)
    if int(S.openfoam_version()) >= 14:
        return {'h': S.Raw('h               uniform %s;' % S.num(float('%.8g' % h)))}
    # (OpenFOAM 13 has the layers of a thin wall instead: thickness and conductivity)
    t, k = (float(c['thickness']), float(c['conductivity'])) if c['kind'] == 'layer' else (1.0, float('%.8g' % h))
    return {'thicknessLayers': S.Raw('thicknessLayers (%s);' % S.num(t)), 'kappaLayers': S.Raw('kappaLayers     (%s);' % S.num(k))}


# ----------------------------------------------------------------- the context --
def context(ctx):
    kinds = fluids(ctx)
    if not kinds:
        return
    ctx.region_solvers = dict([(ctx.fluid_region or 'region0', ctx.solver)] + [(r, fluid_ctx(ctx, r).solver if r in kinds else 'solid') for r in ctx.regions])


def surface(ctx, r, patch):
    b = dict(P.SURFACE, **{k: v for k, v in S.solid_values(ctx, r)['boundaries'].get(patch, {}).items() if v is not None})
    return b


def plain_surface(b):
    """Is this one of the conditions setup.py writes itself?"""
    return b['thermal'] in ('adiabatic', 'temperature', 'convection', 'flux') and not b['overTime'] and not (b['thermal'] == 'convection' and float(b['emissivity']))


def electric(ctx, r):
    return values(ctx.m, r)['source'] == 'electric' and P.electric_here()


def change(ctx, name, body):
    parts = name.split('/')
    if name == 'system/controlDict':
        for r in fluids(ctx):
            sub = fluid_ctx(ctx, r)
            funcs = body.setdefault('functions', {})
            for k, f in S.monitor_functions(sub).items():
                funcs['%s_%s' % (r, k)] = dict(f, region=r)
            if not funcs:
                body.pop('functions')
        return
    if parts[0] == '0' and parts[-1] == 'T' and len(parts) in (2, 3):
        here = parts[1] if len(parts) == 3 else None
        for r, patch, nr, npatch, c in contacts(ctx):
            if contact_coefficient(c) <= 0:
                continue
            for region, q in ((r, patch), (nr, npatch)):
                # version 14 takes the coefficient on one side only, version 13 the layers on both
                if region == here and q in body['boundaryField'] and (region == r or int(S.openfoam_version()) < 14):
                    b = body['boundaryField'][q]
                    if b.get('type') == 'coupledTemperature':
                        last = b.pop('value')
                        b.update(contact_entries(c), value=last)
    if len(parts) != 3 or parts[1] not in ctx.regions:
        return
    r = parts[1]
    v = values(ctx.m, r)
    if v['kind'] != 'solid':
        return                              # (its files come from its own setup)
    if parts[0] == '0' and parts[2] == 'T':
        T0 = float(S.solid_values(ctx, r)['T'])
        for q in S.read_patches(ctx.case, r):
            if S.is_coupled(q) or q['type'] in S.CONSTRAINT_TYPES:
                continue
            b = surface(ctx, r, q['name'])
            if not plain_surface(b):
                body['boundaryField'][q['name']] = P.surface_bc(b, T0, ctx.steady)
    elif name == 'constant/%s/physicalProperties' % r and v['properties'] != 'constant':
        s = S.solid_values(ctx, r)
        body.clear()
        body.update(P.physical_properties(s['rho'], s['Cp'], s['kappa'], v))
    elif name == 'system/%s/fvSolution' % r and electric(ctx, r):
        body['solvers']['phi'] = {'solver': 'PCG', 'preconditioner': 'DIC', 'tolerance': 1e-12, 'relTol': 0, 'nCorr': 1}


def region_files(ctx, files):
    for r in ctx.regions:
        v = values(ctx.m, r)
        if v['kind'] != 'solid':
            for name in [n for n in files if n.split('/')[1:2] == [r] and not n.endswith('decomposeParDict')]:
                files.pop(name)
            files.update(fluid_files(ctx, r))
            if v['kind'] == 'porous':
                name = 'constant/%s/fvModels' % r
                if name in files:
                    raise S.SetupError('%s: a porous region with additional models is not available' % r)
                files[name] = S.foam_file('dictionary', 'constant/' + r, 'fvModels', {'porous': porous_model(v, r)})
            continue
        models = P.source_models(v, (), ctx.steady) if v['source'] != 'electric' or P.electric_here() else {}
        if models:
            files['constant/%s/fvModels' % r] = S.foam_file('dictionary', 'constant/' + r, 'fvModels', models)
        t = P.transport_file(v, 'constant/' + r)
        if t:
            files['constant/%s/thermophysicalTransport' % r] = t
        if electric(ctx, r):
            bnd = {}
            for q in S.read_patches(ctx.case, r):
                bnd[q['name']] = {'type': q['type']} if q['type'] in S.CONSTRAINT_TYPES and not S.is_coupled(q) else P.potential_bc(surface(ctx, r, q['name']))
            files['0/%s/phi' % r] = S.foam_file('volScalarField', '0/' + r, 'phi', {'dimensions': '[1 2 -3 0 0 -1 0]', 'internalField': S.uniform(0.0), 'boundaryField': bnd})


def porous_model(v, r):
    """The model wants a zone of cells by name ('all' is refused): the one with the region's own name, see written()."""
    body = {'cellZone': r, 'type': 'DarcyForchheimer', 'd': S.Raw('d               %s;' % S.vec(v['darcy'])), 'f': S.Raw('f               %s;' % S.vec(v['forchheimer'])),
            'coordinateSystem': {'type': 'cartesian', 'origin': S.Raw('origin          (0 0 0);'),
                                 'coordinateRotation': {'type': 'axesRotation', 'e1': S.Raw('e1              (1 0 0);'), 'e2': S.Raw('e2              (0 1 0);')}}}
    return {'type': 'porosityForce', 'porosityForce' if int(S.openfoam_version()) >= 14 else 'porosityForceCoeffs': body}


def fluid_changes(ctx):
    """[(context of the fluid region, the patch types its mesh has to change to)]"""
    out = []
    for r in ctx.regions:
        if values(ctx.m, r)['kind'] != 'solid':
            sub = fluid_ctx(ctx, r)
            out.append((r, sub, S.patch_type_changes(sub.case, sub.m)))
    return out


def no_zone(ctx):
    """The porous regions whose mesh has no zone of their own name yet (a region from a split mesh has one with all its cells)."""
    return [r for r in ctx.regions if values(ctx.m, r)['kind'] == 'porous' and r not in S.read_cell_zones(twin(ctx.case, r))]


def mesh_files(ctx):
    """The files of the mesh written() changes (a copy of them is kept)."""
    return ['constant/%s/polyMesh/boundary' % r for r, _, changes in fluid_changes(ctx) if changes] + ['constant/%s/polyMesh/cellZones' % r for r in no_zone(ctx)]


def written(ctx):
    """After the files are written: the patch types a fluid region's boundaries need."""
    for _, sub, changes in fluid_changes(ctx):
        S.set_patch_types(sub.case, changes)
    for r in no_zone(ctx):
        n = S.counted_cells(twin(ctx.case, r))
        (Path(ctx.case) / 'constant' / r / 'polyMesh' / 'cellZones').write_text(
            'FoamFile { format ascii; class regIOobject; location "constant/%s/polyMesh"; object cellZones; }\n\n1\n(\n%s\n{\n    type cellZone;\n    cellLabels List<label> %d\n(\n%s\n);\n}\n)\n'
            % (r, r, n, '\n'.join(map(str, range(n)))))


def old_files(ctx):
    """What an earlier setup of a region may have left (a region that was a fluid, with another turbulence model)."""
    return [n % r for r in ctx.regions for n in (
        'constant/%s/fvModels', 'constant/%s/thermophysicalTransport', '0/%s/phi', '0/%s/U', '0/%s/p', '0/%s/p_rgh', '0/%s/k', '0/%s/omega', '0/%s/epsilon',
        '0/%s/nut', '0/%s/alphat', '0/%s/nuTilda', 'constant/%s/momentumTransport', 'constant/%s/g', 'system/%s/fvConstraints')]


# -------------------------------------------------------------------- the form --
def sections(ctx, sections):
    F = S._field
    pairs = contacts(ctx)
    for r in ctx.regions:
        v = values(ctx.m, r)
        base, solid = 'px.regions.%s.' % r, 'solids.%s.' % r
        sec = S.section(sections, 'solid_' + r)
        old = {f.get('path'): f for f in sec['fields']}
        head = [f for f in sec['fields'] if f.get('label') == 'Mesh']
        joined = sorted({nr or 'the main mesh' for a, _, nr, _, _ in pairs if a == r} | {a for a, _, nr, _, _ in pairs if nr == r})
        if head:
            head[0]['value'] = '%d cells, touches %s' % (S.region_cells(ctx.case, r) or S.counted_cells(twin(ctx.case, r)) or 0, ', '.join(joined) or 'nothing')
        kind = F(base + 'kind', 'Region type', 'choice', v['kind'], options=KINDS,
                 help='Type of this mesh region. A separate fluid does not mix with the main fluid: a heat exchanger, a cooling jacket.')
        if v['kind'] != 'solid':
            sec['title'] = ('Fluid: ' if v['kind'] == 'fluid' else 'Porous: ') + r
            fields = head + [kind]
            if v['kind'] == 'porous':
                fields += [F(base + 'darcy', 'Viscous resistance (Darcy) along x, y, z', 'vector', v['darcy'], unit='1/m2',
                             help='1/permeability. The pressure gradient is viscosity x this value x velocity. Fine filter 1e10, pin-fin heat sink 1e7.'),
                           F(base + 'forchheimer', 'Inertial resistance (Forchheimer) along x, y, z', 'vector', v['forchheimer'], unit='1/m',
                             help='The pressure gradient is this value x half the density x velocity squared. 0 for creeping flow.')]
            sec['fields'] = fields + fluid_form(ctx, r) + contact_fields(ctx, r, pairs)
            continue
        s = S.solid_values(ctx, r)
        plain = {k: solid + k for k in ('rho', 'Cp', 'kappa')}
        more, drop = P.property_fields(base, v, plain)
        fields = head + [kind] + [old[p] for p in (solid + 'material', plain['rho'], plain['Cp'], plain['kappa']) if p in old and p not in drop]
        if v['properties'] == 'constant':
            fields += [f for f in sec['fields'] if f.get('label') == 'Derived']
        fields += more + P.source_fields(base, v, (), ctx.steady) + [old[solid + 'T']]
        for q in S.read_patches(ctx.case, r):
            if S.is_coupled(q) or q['type'] in S.CONSTRAINT_TYPES:
                continue
            for key, label, type_, value, extra in P.surface_fields(surface(ctx, r, q['name']), v['source'] == 'electric', ctx.steady):
                if key == 'thermal':
                    label, extra = 'Surface ' + q['name'], dict(extra, help='The outer surface of the solid named %s (%d faces).' % (q['name'], q['faces']))
                fields.append(F('%sboundaries.%s.%s' % (solid, q['name'], key), label, type_, value, **extra))
        sec['fields'] = fields + contact_fields(ctx, r, pairs)


def contact_fields(ctx, r, pairs):
    F, out = S._field, []
    for a, patch, nr, _, c in pairs:
        if a != r:
            continue
        base = 'px.regions.%s.contact.%s.' % (r, patch)
        out.append(F(base + 'kind', 'Interface with ' + (nr or 'the main mesh'), 'choice', c['kind'],
                     options=[['perfect', 'Perfect contact (continuous temperature)'], ['resistance', 'Contact resistance'], ['layer', 'Thin layer']],
                     help='At the wall %s. A resistance or a layer causes a temperature jump: a dry joint, adhesive, thermal paste, paint, a gasket.' % patch))
        if c['kind'] == 'resistance':
            out.append(F(base + 'resistance', 'Thermal contact resistance', 'number', c['resistance'], unit='m2 K/W', min=0,
                         help='Dry machined metal 1e-4 to 5e-4, with thermal paste 5e-6 to 2e-5.'))
        elif c['kind'] == 'layer':
            out += [F(base + 'thickness', 'Layer thickness', 'number', c['thickness'], unit='m', min=0),
                    F(base + 'conductivity', 'Layer thermal conductivity', 'number', c['conductivity'], unit='W/(m K)', min=0)]
    return out


def changed(case, model, path, value):
    m = re.match(r'^px\.regions\.(\w[\w+-]*)\.kind$', path)
    if m and value != 'solid' and m.group(1) in S.read_regions(case):
        # a second fluid: every boundary that has not been given a type starts as what its name says
        kept = model['px']['regions'][m.group(1)]
        if not kept.get('fluid'):
            sub = fluid_model(case, model, m.group(1))
            kept['fluid'] = {k: v for k, v in sub.items() if k not in SHARED}
    m = re.match(r'^solids\.(\w[\w+-]*)\.material$', path)
    if m and value in P.CONDUCTIVITY and m.group(1) in S.read_regions(case):
        kept = raw(model).get(m.group(1))
        if kept and 'sigma' in kept:
            kept['sigma'] = P.CONDUCTIVITY[value]


def problems(ctx, roles, add):
    pairs = contacts(ctx)
    for r in ctx.regions:
        v = values(ctx.m, r)
        base = 'px.regions.%s.' % r
        if v['kind'] != 'solid':
            sub = fluid_ctx(ctx, r)
            for p in S.problems(sub.case, sub.m):
                if p['where'].startswith(('monitors', 'run', 'numerics')):
                    continue                # (these are the case's own: said once)
                add(p['level'], base + 'fluid.' + p['where'], '%s: %s' % (r, p['message']))
            if v['kind'] == 'porous' and min(float(x) for x in list(v['darcy']) + list(v['forchheimer'])) < 0:
                add('error', base + 'darcy', '%s: the resistances must not be negative' % r)
            continue
        s = S.solid_values(ctx, r)
        name = 'solid ' + r
        if v['properties'] != 'constant':
            P.property_problems(add, base, name, s['rho'], s['Cp'], s['kappa'], v)
        surfaces = [{'thermal': 'coupled'}]
        for q in S.read_patches(ctx.case, r):
            if S.is_coupled(q) or q['type'] in S.CONSTRAINT_TYPES:
                continue
            b = surface(ctx, r, q['name'])
            P.surface_problems(add, 'solids.%s.boundaries.%s.' % (r, q['name']), '%s, surface %s' % (name, q['name']), b)
            surfaces.append(b)
        P.source_problems(add, base, name, v, surfaces)
    for r, patch, nr, npatch, c in pairs:
        if c['kind'] != 'perfect' and contact_coefficient(c) <= 0:
            add('error', 'px.regions.%s.contact.%s.kind' % (r, patch), 'interface of %s with %s: the contact resistance, or the layer thickness and conductivity, must be above zero'
                % (r, nr or 'the main mesh'))


def results(ctx):
    return {'phi': ('Electric potential', 'V')} if any(electric(ctx, r) for r in ctx.regions if values(ctx.m, r)['kind'] == 'solid') else {}
