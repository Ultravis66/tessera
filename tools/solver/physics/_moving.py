# SPDX-License-Identifier: GPL-3.0-or-later
"""What the additions that move or change the mesh have in common (bodies.py, meshmotion.py, refine.py): the one dynamicMeshDict
they share, the settings of the solution on a moving mesh, which of them goes with which flow. No kind of physics by itself."""
import setup as S

FLOWS = ('incompressible', 'compressible', 'vof', 'buoyant', 'species', 'flame', 'compressible_vof', 'multiphase_vof', 'euler', 'driftflux')
FILE = 'constant/dynamicMeshDict'


def moves(ctx):
    """Can the mesh of this flow move? (Transient, one mesh, none of setup.py's own motions.)"""
    return ctx.m['physics']['flow'] in FLOWS and not ctx.regions


def one_cell_thick(ctx):
    """Is the mesh a slab of one layer of cells: every cell has a face on both flat sides ('empty' ones, or the symmetry planes
    that tools/ makes of a flat 2D mesh)?"""
    if any(p['type'] in ('empty', 'wedge') for p in ctx.patches):
        return True
    n = (S.counted_cells(ctx.case) or 0)
    return n > 0 and sorted(p['faces'] for p in ctx.patches if p['type'] == 'symmetryPlane' and p['faces'] == n) == [n, n]


def own_motion(ctx):
    """What setup.py moves itself, as text, or ''."""
    return ('a sliding mesh' if ctx.sliding and not ctx.free_rotation else 'flow-driven rotation' if ctx.free_rotation else 'the flow-driven body (6-DoF)' if ctx.body
            else 'a body with a prescribed motion' if ctx.moved_body else 'a rotating frame' if ctx.rotating else '')


def add_entries(files, entries):
    """Put mover, topoChanger or distributor into constant/dynamicMeshDict, beside what is there."""
    text = files.get(FILE)
    more = S.foam_file('dictionary', 'constant', 'dynamicMeshDict', entries)
    if text is None:
        files[FILE] = more
        return
    end = text.rindex('// *****')
    files[FILE] = text[:end] + more[len(S.HEADER % ('dictionary', 'constant', 'dynamicMeshDict')):]


def solve_on_moving_mesh(ctx, body, with_flow=False, topology=False):
    """fvSolution: the fluxes are made to fit the moved mesh before each step; with_flow: the mesh is moved in every round of
    the time step (a body and the flow that drives it have to agree); topology: cells come and go."""
    control = body.setdefault('PIMPLE', {})
    # not for a liquid in a closed box: OpenFOAM's compressible modules fix no level in that equation, which then has no
    # single answer and runs away (seen with 14: a cylinder on a spring in water stopped in the third time step)
    control['correctPhi'] = not (getattr(ctx, 'liquid', False) and not ctx.fixes_pressure())
    if not topology:
        control['correctMeshPhi'] = True
    if with_flow:
        control['moveMeshOuterCorrectors'] = True
    p = 'p_rgh' if 'p_rgh' in body['solvers'] else 'p'
    if '"pcorr.*"' not in body['solvers'] and p in body['solvers']:
        body['solvers']['"pcorr.*"'] = {'$' + p: S.Raw('$%s;' % p), 'tolerance': 1e-2, 'relTol': 0}
    body['solvers'].setdefault('MeshPhi', {'solver': 'smoothSolver', 'smoother': 'symGaussSeidel', 'tolerance': 1e-2, 'relTol': 0})


SLANTED = 70.0          # degrees between a face and the line joining its cells, from which the rounds need relaxation
NEEDED = 5              # rounds (outer correctors) for the relaxation to have worked itself out


def slanted(ctx):
    return float(ctx.quality.get('maxNonOrtho') or 0) > SLANTED


def share_of(ctx, given):
    """The relaxation between the rounds: as given, or (0: automatic) 0.8 on a mesh with slanted faces, as cut cells have, and
    none on others. Measured: a cylinder swung in water on cut cells (83 degrees) without it ran to the end with forces 1e5 times
    too large; with 0.8 and 6 rounds its added mass was 1.7 % and its damping 0.7 % off the exact ones."""
    return float(given) if float(given) > 0 else 0.8 if slanted(ctx) else 1.0


def rounds_field(path, value, ctx):
    return S._field(path, 'Under-relaxation between outer correctors', 'number', value, min=0, max=1,
                    help='0: automatic (now %s): 0.8 where the mesh has non-orthogonality above %g degrees, as with cut cells, 1 elsewhere. 1: none. Below 1 use %d or more outer '
                         'correctors (Numerics); with moving walls on cut cells the pressure otherwise oscillates with growing amplitude between correctors.' % (S.num(share_of(ctx, value)), SLANTED, NEEDED))


def rounds_problems(ctx, key, given, add):
    if not 0 <= float(given) <= 1:
        add('error', key, 'under-relaxation between outer correctors: 0 (automatic) to 1')
        return
    n = int(ctx.m['numerics'].get('outerCorrectors', 1))
    if share_of(ctx, given) < 1 and n < NEEDED:
        add('warning', 'numerics.outerCorrectors', 'moving walls on a non-orthogonal mesh: the pressure is under-relaxed between the outer correctors of a time step, which needs %d or more outer correctors (now %d)' % (NEEDED, n))
    elif slanted(ctx) and share_of(ctx, given) == 1:
        add('warning', key, 'moving walls on a non-orthogonal mesh without under-relaxation between outer correctors: the run can complete with forces that are far too large; use 0 (automatic)')


def damped_rounds(ctx, body, share):
    """Relax the pressure and the velocity between the rounds of a time step (the last one is taken in full): on cut cells with
    moving walls the rounds of a time step can otherwise swing against each other."""
    if share >= 1:
        return
    p = 'p_rgh' if 'p_rgh' in body['solvers'] else 'p'
    body['relaxationFactors'] = {'fields': {p: float('%.3g' % (0.6 * share)), p + 'Final': 1},
                                 'equations': {'".*"': float(share), '".*Final"': 1}}


def wall_velocity(ctx, patches, field, patch, b, init):
    """The condition of U on a wall whose points move: it takes the fluid along, or (a wall the flow slides along) pushes it aside.
    With a velocity per phase the same for each: the plain noSlip and slip would let the flow through the wall as it moves."""
    if patch['name'] not in patches or ctx.role(patch) != 'wall' or field != 'U' and not (field.startswith('U.') and getattr(ctx, 'phases', None)):
        return None
    still = ctx.physics.field_bc(ctx, field, patch, b, init) if field != 'U' else {'type': 'slip' if b.get('motion') == 'slip' else 'noSlip'}
    # (the friction of grains on a wall is a law for walls that stand still: they slide along a moving one, slide_problems says so)
    slides = (still or {}).get('type') in ('slip', FRICTION)
    return {'type': 'movingWallSlipVelocity' if slides else 'movingWallVelocity', 'value': S.uniform([0, 0, 0])}


FRICTION = 'JohnsonJacksonParticleSlip'


def slide_problems(ctx, patches, add):
    if any(p['kind'] == 'solid' and p.granular for p in getattr(ctx, 'phases', None) or []):
        for q in ctx.patches:
            b = S.bvalues(ctx, q)
            if q['name'] in patches and ctx.role(q) == 'wall' and b.get('particles', 'partial') == 'partial':
                add('warning', 'boundaries.%s.particles' % q['name'], '%s moves: the particle wall-friction model applies to stationary walls only, so free slip is used for the particles on this wall'
                    '' % q['name'])


def point_displacement(ctx, moving, conditions=None):
    """0/pointDisplacement: the moving walls follow the mover (or the condition given for them), the others stay."""
    bnd = {}
    for q in ctx.patches:
        n = q['name']
        if q['type'] in S.CONSTRAINT_TYPES or q['type'].startswith('nonConformal'):
            bnd[n] = {'type': q['type']}
        elif ctx.role(q) == 'symmetry':
            bnd[n] = {'type': 'symmetry'}
        elif conditions and n in conditions:
            bnd[n] = conditions[n]
        elif n in moving:
            bnd[n] = {'type': 'calculated', 'value': S.uniform([0, 0, 0])}
        else:
            bnd[n] = {'type': 'fixedValue', 'value': S.uniform([0, 0, 0])}
    return S.foam_file('pointVectorField', '0', 'pointDisplacement', {'dimensions': '[0 1 0 0 0 0 0]', 'internalField': S.uniform([0, 0, 0]), 'boundaryField': bnd})


def only_the_mesh(ctx):
    """No flow: OpenFOAM's movingMesh moves the mesh and nothing else."""
    ctx.solver = 'movingMesh'
    ctx.only_mesh = ctx.driven = True


def without_flow(ctx, name, body):
    """Take out of controlDict what needs a flow."""
    if name == 'system/controlDict' and getattr(ctx, 'only_mesh', False):
        funcs = body.get('functions') or {}
        for k in list(funcs):
            funcs.pop(k)
        if not funcs:
            body.pop('functions', None)
        body['adjustTimeStep'] = False
