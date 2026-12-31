# SPDX-License-Identifier: GPL-3.0-or-later
"""A mesh that is made finer where something happens and coarser again behind it: the surface between two fluids, a shock, a flame
(OpenFOAM's refiner), and, in a parallel run, cells handed from process to process so that all have the same work.

OpenFOAM splits hexahedra only, each into eight. A cell of another shape (cut by the body, a prism) is left as it is, and a cell
beside it goes one step finer at most. The form says how many cells that are.

The mesh usually has cells of several sizes from the start. OpenFOAM is told how often each has been halved already (_levels.py),
and a refiner of our own (openfoam/levelRefiner, OpenFOAM's with one test changed) makes use of it: without that the cells beside a
wall are halved on and on past their neighbours, and the ones at a border between two sizes are never refined."""
import functools

import automatic
import setup as S
from physics import _levels as L
from physics import _moving as M

ADDITION = ('refine', 'Adaptive mesh refinement (AMR)', 'Cells are refined where a quantity lies between two limits (fluid interface, shock) and coarsened again afterwards. Only hexahedral cells can be refined.'
            '')
STEEP = 'steep '                                    # 'steep rho': where rho changes fast, per metre
JUMP = 'jump '                                      # 'jump rho U': where rho or U differs from cell to cell by more than a share of its whole range (openfoam/levelRefiner/jumps.C)


def defaults(model):
    vof = model['physics']['flow'] in ('vof', 'compressible_vof')
    return {'field': '', 'jump': 5.0, 'lower': 0.01 if vof else 1.0, 'upper': 0.99 if vof else 1e30, 'levels': 0, 'every': 5, 'buffer': 1, 'cells': 2000000, 'zone': 'all',
            'box': False, 'boxMin': None, 'boxMax': None,
            'show': True, 'balance': False, 'balanceEvery': 20}


def jumps(ctx):
    """[[id, label]] of the criteria that compare a cell with its neighbours: they need our refiner, built with jumps.C."""
    if not leveled(ctx) or getattr(ctx, 'phases', None):
        return []
    lib = S.addon_dir() / 'liblevelRefiner.so'
    if not _has_jumps(str(lib), lib.stat().st_mtime):
        return []
    main = ['rho', 'Density'] if ctx.compressible else ['T', 'Temperature'] if 'T' in ctx.fields else None
    if not main:
        return [[JUMP + 'U', 'Velocity change per cell']]
    return [[JUMP + main[0] + ' U', '%s and velocity change per cell' % main[1]], [JUMP + main[0], main[1] + ' change per cell'],
            [JUMP + 'U', 'Velocity change per cell']]


@functools.lru_cache(maxsize=8)
def _has_jumps(lib, _time, word=b'jumpFields'):
    with open(lib, 'rb') as f:
        return word in f.read()


def boxed(ctx):
    """Can the refinement be kept to a box? (Our refiner, built with that part of jumps.C, and a criterion that compares cells.)"""
    if not values(ctx)['field'].startswith(JUMP) or not leveled(ctx):
        return False
    lib = S.addon_dir() / 'liblevelRefiner.so'
    return _has_jumps(str(lib), lib.stat().st_mtime, b'withinBox')


def corners(ctx):
    """The two corners of that box; one that is not set is that of the mesh."""
    v = values(ctx)
    return [v[k] or c for k, c in zip(('boxMin', 'boxMax'), S.mesh_bounds(ctx) or ([0.0] * 3, [1.0] * 3))]


def choices(ctx):
    """[[id, label]] of what the refinement can follow."""
    out = [[f, 'Volume fraction of ' + f[6:]] for f in ctx.fields if f.startswith('alpha.')]
    if getattr(ctx, 'vof', False) and not out:
        out = [[ctx.alpha, 'Volume fraction of ' + ctx.alpha[6:] + ' (fluid interface)']]
    out += jumps(ctx)
    phases = getattr(ctx, 'phases', None)
    if phases:                                      # (each has a density, a temperature and a velocity of its own; none of the whole)
        out.append([STEEP + 'p', 'Pressure gradient'])
        for p in phases:
            out += [[STEEP + f + '.' + p.name, 'Gradient of the %s of %s' % (label, p.name)] for f, label in (('U', 'velocity'), ('T', 'temperature')) if f + '.' + p.name in ctx.fields]
        return out + [[f, f] for f in ctx.fields if f.partition('.')[0] in ('p', 'p_rgh', 'T', 'k')]
    if ctx.compressible:
        out += [[STEEP + 'rho', 'Density gradient (shocks)'], [STEEP + 'p', 'Pressure gradient (shocks)'], [STEEP + 'T', 'Temperature gradient']]
    elif 'T' in ctx.fields:
        out.append([STEEP + 'T', 'Temperature gradient'])
    out.append([STEEP + 'U', 'Velocity gradient (shear layers, wakes)'])
    return out + [[f, dict(p='Pressure', p_rgh='Pressure minus hydrostatic head', T='Temperature', k='Turbulent kinetic energy').get(f, f)] for f in ctx.fields
                  if f != 'U' and not f.startswith('alpha.') and f not in ('D', 'phi', 'omega', 'epsilon', 'nut', 'alphat')]


def values(ctx):
    v = ctx.px('refine')
    names = [c[0] for c in choices(ctx)]
    if v['field'] not in names:
        v['field'] = names[0]
    return v


def fits(ctx):
    return M.moves(ctx) or (ctx.density_based and not ctx.density_module and not ctx.regions)


def balanced(ctx):
    """Are the cells shared out again on the way? Only on a mesh of nothing but hexahedra: OpenFOAM (13 and 14) keeps a list of the
    cells it must not split and does not carry it along when cells go to another process; it then splits a wrong one and stops
    ("nAnchors:3" in hexRef8), seen after 160 steps of a dam break with 8 such cells in 1792."""
    if not ctx.px('refine').get('balance') or not leveled(ctx):       # (OpenFOAM's own refiner leaves the face fluxes wrong after a move, see openfoam/levelRefiner)
        return False
    n, all_ = split_cells(ctx)
    return n == all_ > 0


def context(ctx):
    """Cells can only be handed from one process to another over an empty patch of the type 'internal' (OpenFOAM stops with "Cannot
    find a internal patch" else): the mesh gets one when the case is written.

    The two sides of a 2D mesh become symmetry planes: nothing changes for the flow, and the cells may be split across the thickness
    as well, which OpenFOAM does not leave out (between sides of the type 'empty' it must not)."""
    ctx.patches = [dict(p, type='symmetry', flatSide=True) if p['type'] == 'empty' else p for p in ctx.patches]
    if balanced(ctx) and not any(p['type'] == 'internal' for p in ctx.patches):
        ctx.patches = list(ctx.patches) + [{'name': 'internal', 'type': 'internal', 'faces': 0}]


def flat(ctx):
    return any(p.get('flatSide') for p in ctx.patches)


BOUNDARY = 'constant/polyMesh/boundary'


def patch_missing(ctx):
    return balanced(ctx) and not any(p['type'] == 'internal' for p in S.read_patches(ctx.case))


def mesh_files(ctx):
    return [BOUNDARY] if patch_missing(ctx) or flat(ctx) and 'flatSide' not in (ctx.case / BOUNDARY).read_text() else []


def flat_sides(case, open_):
    """The sides of a 2D mesh in the mesh files: symmetry planes (open_: to be refined) or 'empty' again."""
    import re
    f = case / BOUNDARY
    text = f.read_text() if f.is_file() else ''
    new = re.sub(r'\btype(\s+)empty\s*;', r'type\1symmetry; flatSide yes;', text) if open_ else re.sub(r'\btype(\s+)symmetry; flatSide yes;', r'type\1empty;', text)
    if new != text:
        f.write_text(new)


def put_back(case):
    """Switched off: the mesh as it was."""
    from pathlib import Path
    L.clear(case)
    flat_sides(Path(case), False)


def written(ctx):
    import re
    if leveled(ctx) and len(grid(ctx)['levels']) > 1:
        L.put(ctx.case)
    else:
        L.clear(ctx.case)
    flat_sides(ctx.case, flat(ctx))
    if not patch_missing(ctx):
        return
    f = ctx.case / BOUNDARY
    text = f.read_text()
    at = max(int(a) + int(b) for a, b in re.findall(r'nFaces\s+(\d+)\s*;\s*startFace\s+(\d+)\s*;', text))
    m = re.search(r'(\n\s*)(\d+)(\s*\n?\s*\()', text)
    end = text.rindex(')')
    text = (text[:m.start()] + m.group(1) + str(int(m.group(2)) + 1) + m.group(3) + text[m.end():end]
            + '\ninternal\n{\n    type internal;\n    nFaces 0;\n    startFace %d;\n}\n\n' % at + text[end:])
    f.write_text(text)


def leveled(ctx):
    """Is the refiner there that knows the sizes of the cells? (OpenFOAM 14, and the add-ons built.)"""
    return int(S.openfoam_version()) >= 14 and (S.addon_dir() / 'liblevelRefiner.so').is_file()


def grid(ctx):
    """What the refiner has to do with: {'splits' (cells it can split), 'cells', 'levels' (cells of each level), 'size' (m, of a cell of
    level 0)}; levels is [all] where the refiner is OpenFOAM's or the cells are all of one size."""
    def make(pm):
        import numpy as np
        mesh = L.read(pm.parent.parent)
        n = int(max(mesh[3].max(), mesh[4].max() if len(mesh[4]) else 0)) + 1
        found = L.levels(*mesh) if own else None
        if found is None:
            can = L.splits(np.zeros(n, int), np.zeros(len(mesh[0]), int), *mesh[1:])
            sizes = automatic.cell_sizes(ctx.case) or (None, None)
            return {'splits': int(can.sum()), 'cells': n, 'levels': [n], 'size': sizes[1] or sizes[0]}
        level, _, can, size = found
        return {'splits': int(can.sum()), 'cells': n, 'levels': np.bincount(level).tolist(), 'size': float(size)}
    own = leveled(ctx)
    return automatic._cached(ctx.case, 'levels' if own else 'splits', make) or {'splits': 0, 'cells': 0, 'levels': [0], 'size': None}


def split_cells(ctx):
    """(cells OpenFOAM can split, all cells) of the mesh."""
    g = grid(ctx)
    return g['splits'], g['cells']


def finest(ctx):
    """The size (m) the refiner makes the cells at most, or None."""
    g = grid(ctx)
    return g['size'] / 2.0 ** top(ctx) if g['size'] else None


def smallest_cell(ctx):
    """(automatic.capillary_step asks: the waves on the surface cross these cells)"""
    return finest(ctx)


def top(ctx):
    """The finest level. Not chosen: one (a shock: two) finer than the coarsest cells, or as fine as the mesh already is somewhere."""
    v = values(ctx)
    n = int(v['levels'] or 0)
    return n if n > 0 else max(1 if v['field'].startswith('alpha.') else 2, len(grid(ctx)['levels']) - 1)


def field_name(ctx, chosen):
    if not chosen.startswith(STEEP):
        return chosen
    f = chosen[len(STEEP):]
    return 'mag(grad(%s))' % f


def files(ctx, files):
    v = values(ctx)
    own = leveled(ctx)
    d = {'type': 'levelRefiner' if own else 'refiner', 'libs': S.Raw('libs            ("%s");' % (S.addon_path('liblevelRefiner.so') if own else 'libfvMeshTopoChangers.so')), 'refineInterval': max(1, int(v['every'])),
         **({'jumpFields': S.Raw('jumpFields      (%s);' % v['field'][len(JUMP):]), 'jump': float(v['jump']) / 100} if v['field'].startswith(JUMP) else
            {'field': field_name(ctx, v['field']), 'lowerRefineLevel': float(v['lower']), 'upperRefineLevel': float(v['upper'])}), 'nBufferLayers': max(1, int(v['buffer'])), 'maxRefinement': top(ctx),
         'maxCells': max(1, int(v['cells'])), 'dumpLevel': bool(v['show'])}
    if v['zone'] in ctx.zones:
        d['cellZone'] = v['zone']
    if v['box'] and boxed(ctx):
        d['withinBox'] = S.Raw('withinBox       (%s) (%s);' % tuple(' '.join('%.9g' % float(x) for x in p) for p in corners(ctx)))
    entries = {'topoChanger': d}
    if balanced(ctx):
        d['balanceInterval'] = max(1, int(v['balanceEvery']))     # (then it reports a change, and the solver corrects its face fluxes)
        entries['distributor'] = {'type': 'distributor', 'libs': S.Raw('libs            ("libfvMeshDistributors.so");'), 'redistributionInterval': max(1, int(v['balanceEvery']))}
    M.add_entries(files, entries)


def change(ctx, name, body):
    v = values(ctx)
    if name == 'system/fvSolution' and not ctx.density_based:
        M.solve_on_moving_mesh(ctx, body, topology=True)
    elif name == 'system/controlDict' and v['field'].startswith(STEEP):
        f = v['field'][len(STEEP):]
        funcs = body.setdefault('functions', {})
        libs = S.Raw('libs            ("libfieldFunctionObjects.so");')
        # (worked out at the start and after every step: the refiner looks at it before the next one)
        funcs['steepness'] = {'type': 'grad', 'libs': libs, 'field': f, 'executeControl': 'timeStep', 'executeInterval': 1, 'writeControl': 'none', 'log': False}
        funcs['steepnessSize'] = {'type': 'mag', 'libs': libs, 'field': 'grad(%s)' % f, 'executeControl': 'timeStep', 'executeInterval': 1, 'writeControl': 'none', 'log': False}
    elif name == 'system/decomposeParDict':
        # the eight cells of a split one stay with one process, or they could not be joined again
        body['constraints'] = {'refinementHistory': {'type': 'refinementHistory'}}
        if balanced(ctx):
            n = max(1, int(ctx.m['run']['cores']))
            body.pop('method', None)
            body.update(decomposer='hierarchical', distributor='hierarchical')
            body['hierarchical' if int(S.openfoam_version()) >= 14 else 'hierarchicalCoeffs'] = {'n': S.Raw('n               (%d %d %d);' % parts(ctx, n)), 'order': 'xyz'}


def parts(ctx, n):
    """n processes as nx x ny x nz blocks, most along the longest side of the mesh."""
    b = ctx.quality.get('bounds') or [[0, 0, 0], [1, 1, 1]]
    size = [max(float(y) - float(x), 1e-30) for x, y in zip(*b)]
    # an empty direction (one layer of cells) is not cut
    thin = flat(ctx)
    if thin:
        size[size.index(min(size))] = 1e-30
    best = None
    for i in range(1, n + 1):
        for j in range(1, n // i + 1):
            if n % i or (n // i) % j:
                continue
            k = n // i // j
            if thin and (i, j, k)[size.index(min(size))] > 1:
                continue
            cut = [s / c for s, c in zip(size, (i, j, k))]
            real = [c for c in cut if c > 1e-20]
            score = max(real) / min(real)
            if best is None or score < best[0]:
                best = (score, (i, j, k))
    return best[1]


def sections(ctx, sections):
    F, v = S._field, values(ctx)
    n, all_ = split_cells(ctx)
    g, base = grid(ctx), 'px.refine.'
    mm = lambda level: '%.3g mm' % (1000 * g['size'] / 2.0 ** level)
    fields = [F(None, 'Refinable cells', 'info', '%s of %s%s' % ('{:,}'.format(n), '{:,}'.format(all_), ' (%.0f %%)' % (100.0 * n / all_) if all_ else ''),
                help='Hexahedra only. Other cells (cut cells, prisms, a few cells in corners) are not refined, and their neighbours are refined by one level at most.'),
              F(base + 'field', 'Refinement criterion', 'choice', v['field'], options=choices(ctx),
                help='"Change per cell" refines wherever a quantity differs between two neighbouring cells by more than a share of its whole range, and coarsens again where it does not. '
                     'It suits plumes, mixing layers, flames, shocks and wakes without a limit to guess. For the surface between two liquids or a liquid and a gas use the volume fraction.'),
              F(base + 'jump', 'Refine above', 'number', v['jump'], unit='% of range', min=0.01, max=100,
                help='The range is the largest minus the smallest value in the domain at that moment (velocity: the largest speed). 5 % puts about 20 cells across a layer that spans the whole range, as far as the maximum level allows. '
                     'Cells are joined again below 40 % of this limit.'),
              F(base + 'lower', 'Lower limit', 'number', v['lower'], help='Fluid interface: 0.01 to 0.99. Gradient criterion: approximately the jump across the shock divided by five coarse cells; inspect the field after a short run and choose limits that isolate the shock.'
                ''),
              F(base + 'upper', 'Upper limit', 'number', v['upper']),
              F(base + 'levels', 'Maximum refinement level', 'number', top(ctx), min=1, max=10, integer=True, help='Each level halves the cell size: level 1 gives 8 times the cells locally, level 2 gives 64 times. Level 0 is the largest cell size of the mesh. '
                'Regions the mesher has already refined start at a higher level and are refined further only up to this one.'),
              F(base + 'buffer', 'Buffer layers between levels', 'number', v['buffer'], min=1, integer=True),
              F(base + 'every', 'Refinement interval', 'number', v['every'], unit='time steps', min=1, integer=True,
                help='The front must not leave the refined region between updates: at a Courant number of 0.5 it crosses one cell in two steps.'),
              F(base + 'cells', 'Maximum cell count', 'number', v['cells'], unit='cells', min=1, integer=True, help='Refinement stops once the mesh reaches this size. 1 million cells require about 1 to 2 GB.')]
    if v['field'].startswith(JUMP):
        fields = [f for f in fields if f['path'] not in (base + 'lower', base + 'upper')]
    else:
        fields = [f for f in fields if f['path'] != base + 'jump']
    at = next(i for i, f in enumerate(fields) if f['path'] == base + 'levels') + 1
    if g['size']:
        fields.insert(at, F(None, 'Cell size', 'info', '%s at level 0, %s at level %d%s' % (mm(0), mm(top(ctx)), top(ctx), '; this mesh already has cells down to level %d (%s)' % (len(g['levels']) - 1, mm(len(g['levels']) - 1))
                                                                                            if len(g['levels']) > 1 else '')))
    if flat(ctx):
        fields.insert(at + 1 if g['size'] else at, F(None, '2D mesh', 'info', 'refined regions become %d cells thick' % 2 ** top(ctx),
                                               help='OpenFOAM splits cells in all three directions, also across a mesh that is one cell thick. Its two flat sides become symmetry planes for this run, which does not change a 2D flow, but each level costs 8 times the cells instead of 4.'))
    if ctx.zones:
        fields.append(F(base + 'zone', 'Refinement region', 'choice', v['zone'] if v['zone'] in ctx.zones else 'all', options=[['all', 'Entire mesh']] + [[z, 'Cell zone ' + z] for z in ctx.zones]))
    if boxed(ctx):
        fields.append(F(base + 'box', 'Only inside a box', 'bool', bool(v['box']),
                        help='Keeps the refinement to the part of the flow that matters. A plume, a jet or a wake otherwise fills more and more of the domain with fine cells, and the run becomes slower all the time.'))
        if v['box']:
            low, high = corners(ctx)
            fields += [F(base + 'boxMin', 'Minimum corner', 'vector', low, unit='m'), F(base + 'boxMax', 'Maximum corner', 'vector', high, unit='m')]
    if int(S.openfoam_version()) < 14:                  # (14 reads the switch and writes nothing)
        fields.append(F(base + 'show', 'Write refinement level', 'bool', bool(v['show']), help='The field cellLevel on the Results page.'))
    fields += [F(base + 'balance', 'Dynamic load balancing', 'bool', bool(v['balance']),
                 help='In a parallel run the refined cells concentrate the load on a few processes. This option redistributes the mesh during the run. Only for all-hexahedral meshes (a plain box): disabled on others, where OpenFOAM stops with an error.'
                      '')]
    if v['balance']:
        fields.append(F(base + 'balanceEvery', 'every', 'number', v['balanceEvery'], unit='time steps', min=1, integer=True))
    S.insert_section(sections, 'numerics', {'id': 'refine', 'title': 'Adaptive mesh refinement (AMR)', 'fields': fields})


def problems(ctx, roles, add):
    v = values(ctx)
    n, all_ = split_cells(ctx)
    if ctx.iterating:
        add('error', 'physics.time', 'adaptive mesh refinement requires a transient run')
    if any(p['type'] == 'wedge' for p in ctx.patches):
        add('error', 'px.refine.on', 'an axisymmetric mesh (a wedge) cannot be refined: OpenFOAM also splits the cells across the thickness, which the two sides of a wedge do not allow. Use a 3D mesh, for example a quarter of the body with symmetry planes')
    if not all_:
        add('warning', 'px.refine.on', 'the mesh cells could not be read: it is unknown whether they can be refined')
    elif n == 0:
        add('error', 'px.refine.on', 'the mesh contains no hexahedral cells: no cell can be refined')
    elif n < all_:
        add('warning', 'px.refine.on', '%s of %s cells (%.1f %%) are not hexahedra and cannot be refined%s. Their neighbours are refined by one level at most'
            % ('{:,}'.format(all_ - n), '{:,}'.format(all_), 100.0 * (all_ - n) / all_,
               ': most of them lie along the body' if leveled(ctx) else ': most of them lie along the body and at cell size transitions'))
    if not leveled(ctx) and all_:
        cells = automatic.cell_sizes(ctx.case)
        if cells and cells[1] and any(p['type'] == 'wall' for p in ctx.patches):
            add('warning', 'px.refine.on', 'OpenFOAM does not know which cells the mesher has already refined: on a mesh with regions of different cell size it refines the fine ones on past their neighbours, and the run can diverge there. Use a mesh of one cell size, or OpenFOAM 14 with the add-ons (tools/solver/openfoam/build.sh)')
    if not v['field'].startswith(JUMP) and float(v['lower']) >= float(v['upper']):
        add('error', 'px.refine.lower', 'the lower limit must be below the upper limit')
    if int(v['cells']) <= all_:
        add('error', 'px.refine.cells', 'the mesh already has %s cells: the maximum cell count must be higher' % '{:,}'.format(all_))
    if any(p['type'].startswith('nonConformal') for p in ctx.patches):
        add('error', 'px.refine.on', 'adaptive mesh refinement cannot be used with a sliding interface')
    if ctx.sliding or ctx.body or ctx.moved_body:
        add('warning', 'px.refine.on', 'the combination with %s has not been tested' % M.own_motion(ctx))
    if v['box'] and boxed(ctx) and any(float(a) >= float(b) for a, b in zip(*corners(ctx))):
        add('error', 'px.refine.boxMin', 'the minimum corner of the box must be below its maximum corner in x, y and z')
    if v['balance'] and not leveled(ctx):
        add('warning', 'px.refine.balance', 'load balancing stays off: it needs the refiner of Tessera (OpenFOAM 14 with the OpenFOAM add-ons built)')
    elif v['balance'] and all_ and n < all_:
        add('warning', 'px.refine.balance', 'dynamic load balancing is disabled on this mesh: it has %s non-hexahedral cells, which OpenFOAM cannot track during redistribution, and the run would stop with an error a few steps later. The initial decomposition is kept; refinement itself works in parallel. On a snapped mesh, another Grid shift, such as 0.25, often leaves hexahedra only (Mesh, Other settings, Cut cells)'
            '' % '{:,}'.format(all_ - n))
    if v['balance'] and int(ctx.m['run']['cores']) < 2:
        add('warning', 'px.refine.balance', 'serial run: load balancing has no effect')


def results(ctx):
    return {'cellLevel': ('Refinement level', '-')} if int(S.openfoam_version()) < 14 else {}
