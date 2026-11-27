"""NACA 0012 at Re = 6 million, angles of attack 0 to 16 degrees (up to stall), k-omega SST with wall functions."""
import numpy as np
import geom

TITLE = 'NACA 0012 airfoil, air, Re 6 million, 0 to 16 degrees'
ABOUT = '''
A NACA 0012 section (chord 1 m, sharp trailing edge) at Re = 6e6, fully turbulent, k-omega SST with
wall functions (first cell centre at y+ of the order of 50), steady. The section is turned nose-up
about the quarter chord; the stream stays along x, so lift is the force along y. A thin 3D slab,
0.4 chords of span with symmetry faces; the domain reaches 8 chords upstream and to each side and
12 downstream (small: expect lift a few per cent off for that alone). The upper and lower sides are
separate patches, so the leading and trailing edges are edges between patches. Fields are not
kept (only the results and the mesh), except where a variant says so.
'''
REFERENCE = ('NASA Turbulence Modeling Resource (TMR), 2D NACA 0012 validation case, SST: CFL3D, FUN3D and NTS on '
             'the same 897 x 257 grid, far field 500 chords, M 0.15, fully turbulent, inflow turbulence 0.052 % with an '
             'eddy viscosity 0.009 of the molecular one. CFL3D: Cd 0.00809 at 0 degrees; Cl 1.0778, Cd 0.01236 at 10; '
             'Cl 1.5068, Cd 0.02219 at 15 (the three codes within 1 % in lift and 5 % in drag). Between those angles '
             'interpolated: Cl linear (0.1078 per degree to 10), Cd quadratic in the angle to 10. Grid-converged split at '
             '10 degrees (TMR verification case, SA, which gives the same total drag as SST there): pressure 0.00607, '
             'friction 0.00621. The TMR names the tripped data of Ladson (NASA TM 4074) as the measurements to compare '
             'fully turbulent forces with. Lift at M 0.15 is about 1 % above the incompressible value. 16 degrees is '
             'at stall, where steady RANS with wall functions is not expected to be exact. (Until 2026-11-25 this '
             'text quoted the SA numbers as SST ones and the lift values followed SA: 1.2 % higher.)')

C, T = 1.0, 0.4
NU = 1.81e-5 / 1.225
U = 6.0e6 * NU / C

# angle: (Cl, tolerance, Cd, tolerance)
REF = {0: (0.0, 0.03, 0.0081, 0.30), 4: (0.431, 0.08, 0.0087, 0.30), 8: (0.862, 0.08, 0.0108, 0.30),
       10: (1.078, 0.08, 0.01236, 0.30), 12: (1.249, 0.08, 0.0150, 0.35), 16: (1.60, 0.15, 0.0240, 0.50)}


T2D = 0.1        # thickness of the 2D mesher's ribbon (one cell): only the reference area depends on it


def geometry(v):
    pts, le = geom.naca4(0.12, 160, C, v.get('alpha', 0.0), v.get('blunt', False))
    if v.get('twoD'):
        # the 2D mesher: outlines extruded along z, no end faces; X0, X1, H: inlet, outlet, half height (chords)
        x0, x1, H = v.get('X0', -8), v.get('X1', 12), v.get('H', 8)
        up = [tuple(p) for p in pts[:le + 1]]
        low = [tuple(p) for p in pts[le:]] + [tuple(pts[0])]
        return geom.ribbon([('inlet', geom.line((x0, -H), (x0, H))), ('top', geom.line((x0, H), (x1, H), 16)),
                            ('outlet', geom.line((x1, H), (x1, -H))), ('bottom', geom.line((x1, -H), (x0, -H), 16)),
                            ('upper', up), ('lower', low)], T2D, walls=('upper', 'lower'))
    names = ['upper'] * le + ['lower'] * (len(pts) - le)
    return geom.slab_with_body([-8, -8, 0], [12, 8, v.get('span', T)], pts, names)


def mesh(kind='offset', cut=False, fine=False, layers=8):
    """Kept small: surface cells c/80, c/160 around the nose, a wake zone of c/40; 8 layers, ratio 1.3."""
    m = {'maxCellSize': T / 4,
         'localRefinement': {'upper': {'cellSize': C / 64, 'refinementThickness': 0.03 * C},
                             'lower': {'cellSize': C / 64, 'refinementThickness': 0.03 * C}},
         'objectRefinements': {'nose': {'type': 'box', 'cellSize': C / 128, 'centre': [0.05, 0.03, T / 2],
                                        'lengthX': 0.16, 'lengthY': 0.24, 'lengthZ': 2 * T},
                               'wake': {'type': 'box', 'cellSize': 0.025, 'centre': [1.2, -0.1, T / 2],
                                        'lengthX': 2.6, 'lengthY': 0.6, 'lengthZ': 2 * T}}}
    if fine:
        # one level finer on the surface and around the nose (about 700 000 cells): a resolution check
        for p in ('upper', 'lower'):
            m['localRefinement'][p]['cellSize'] = C / 128
        m['objectRefinements']['nose']['cellSize'] = C / 256
    if kind == 'offset':
        m['boundaryLayers'] = {'boundaryLayerArchitecture': 'offsetLayers',
                               'patchBoundaryLayers': {p: {'nLayers': 8, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 4e-4}
                                                       for p in ('upper', 'lower')}}
    elif kind == 'snapped':
        m['boundaryLayers'] = {'patchBoundaryLayers': {p: {'nLayers': layers, 'thicknessRatio': 1.3} for p in ('upper', 'lower')}}
    if cut:
        m['cutCell'] = {'enabled': True, 'splitAtPatchJunctions': True}
    return m


def mesh2d(layers=20, first=1e-5, ratio=1.3, fine=True):
    """For the 2D mesher, the same cell sizes as mesh('offset', fine) near the section (surface c/160, nose
    c/320; without fine c/80 and c/160), wake 0.025, cells of 0.1 up to the slab's own boundaries at
    -8..12 x +-8 chords, coarser beyond that when the domain is larger (up to 1.6 chords). The 2D mesher's
    own layers: the stack is the wall cell, divided into `layers` with `ratio` (first cell at most `first`):
    20 x 1.3 on c/160 gives a stack of about 4.3 mm and a first cell of about 7e-6 (its centre at y+ 0.7 to 0.8 on
    average, at most 1.4, measured at 8 and 10 degrees;
    22 layers gave 3.9e-6 and one cell of aspect ratio 1198, over the mesh check's 1000), but the cell above
    the stack is about 4.8 times the last layer (the method cannot do much better: the last layer is a fixed
    share of the stack).
    With the sharp trailing edge the 2D mesher's layers leave inverted cells there (tried: 3, 4, 6, 22 layers);
    the blunt (standard NACA) trailing edge meshes cleanly, so the 2D variants use it. There the layers of the
    sides wrap round the base's two corners onto the base (one diagonal face per layer joins the stacks): sound
    cells, but the longest for their thickness (5 to 7 um by 3 to 6 mm; checkMesh's aspect ratio 811 at 8 degrees)."""
    zc, zl = T2D / 2, 4 * T2D
    f = 2 if fine else 1
    return {'maxCellSize': 1.6,
            'localRefinement': {p: {'cellSize': C / (64 * f), 'refinementThickness': 0.03 * C} for p in ('upper', 'lower')},
            'objectRefinements': {'nose': {'type': 'box', 'cellSize': C / (128 * f), 'centre': [0.05, 0.03, zc],
                                           'lengthX': 0.16, 'lengthY': 0.24, 'lengthZ': zl},
                                  'wake': {'type': 'box', 'cellSize': 0.025, 'centre': [1.2, -0.1, zc],
                                           'lengthX': 2.6, 'lengthY': 0.6, 'lengthZ': zl},
                                  'slab': {'type': 'box', 'cellSize': 0.1, 'centre': [2.0, 0.0, zc],
                                           'lengthX': 20.0, 'lengthY': 16.0, 'lengthZ': zl}},
            'boundaryLayers': {'patchBoundaryLayers': {p: {'nLayers': layers, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}
                                                       for p in ('upper', 'lower')}}}


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'kOmegaSST',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.inlet.intensity': 0.001,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.bottom.role': 'symmetry',
    'boundaries.front.role': 'symmetry', 'boundaries.upper.role': 'wall', 'boundaries.lower.role': 'wall',
    'monitors.forcePatches': ['upper', 'lower'], 'monitors.referenceArea': C * T, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 1, 0], 'monitors.referenceLength': C,
    'numerics.residualTarget': 1e-5, 'run.iterations': 3000, 'run.writeEvery': 3000,
}


def _te_box(m, alpha, size=C / 640):
    """m with a refinement box round the trailing edge of the section at alpha degrees."""
    pts, _ = geom.naca4(0.12, 160, C, alpha)
    te = pts[0]
    m = dict(m)
    m['objectRefinements'] = dict(m.get('objectRefinements', {}))
    m['objectRefinements']['trailingEdge'] = {'type': 'box', 'cellSize': size, 'centre': [float(te[0]), float(te[1]), T / 2],
                                              'lengthX': 0.08 * C, 'lengthY': 0.05 * C, 'lengthZ': 2 * T}
    return m


def _expected(a):
    cl, tcl, cd, tcd = REF[a]
    return {'Cl': (cl, tcl, '-'), 'Cd': (cd, tcd, '-')}


def _v(a, kind='offset', cut=False, suffix='', keep=False, note=''):
    return {'name': 'a%02d%s' % (a, suffix), 'alpha': float(a), 'mesh': mesh(kind, cut), 'cores': 8, 'solveMinutes': 180,
            'expected': _expected(a), 'discardFields': not keep,
            'note': note or '%d degrees, offset layers (8, first 0.4 mm, ratio 1.3)' % a}


VARIANTS = [_v(0), _v(4), _v(8), _v(12), _v(16, keep=True, note='16 degrees (at stall), offset layers; fields kept'),
            dict(_v(8, suffix='_fine', note='8 degrees, offset layers, surface and nose one level finer'), mesh=mesh('offset', fine=True), solveMinutes=300),
            # wall-resolved: first cell 1e-5 chord (y+ about 2 across the cell, centre near 1), 22 layers to the same stack;
            # on the finer surface so the first cell's aspect ratio stays under 1000
            # Results: Cl -1.4 %, Cd +14.0 % before the fans at the trailing edge (326 single-cell columns there);
            # Cl -1.6 %, Cd +13.6 % with them (2026-11-24, none left)
            dict(_v(8, suffix='_resolved', note='8 degrees, offset layers resolved to the wall: 22 layers, first cell 0.01 mm, ratio 1.3, finer surface'),
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000}),
            # 2026-11-23: a08_resolved came out Cd +14 %, and its only wall cells without layers were the last 2 % of the
            # chord (154 faces, cells 1.4-1.9 cm tall beside 0.01 mm): the two 1 cm layer stacks do not fit in the closing
            # wedge of the sharp trailing edge. The same with the cells round the trailing edge c/640: does the step there
            # cost the drag?
            dict(_v(8, suffix='_resolved_te', keep=True,
                    note='as a08_resolved, cells round the trailing edge c/640 (box 0.08 x 0.05 chord); fields kept'),
                 mesh=_te_box(dict(mesh('offset', fine=True),
                                   boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                                   'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                           for q in ('upper', 'lower')}}), 8.0),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000}),
            # 2026-11-24: the same mesh as a08_resolved, other gradient schemes (the drag error falls slowly with
            # resolution: +13.6 % -> +8.7 % with the cells outside the layers halved, a08_resolved_x2)
            dict(_v(8, suffix='_resolved_ls', keep=False, note='as a08_resolved, least-squares gradients'),
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000, 'numerics.gradient': 'leastSquares'}),
            dict(_v(8, suffix='_resolved_ls05', keep=False, note='as a08_resolved, least-squares gradients, limiter 0.5'),
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000, 'numerics.gradient': 'leastSquares', 'numerics.gradientLimiter': 0.5}),
            dict(_v(8, suffix='_resolved_ls05acc', keep=False, note='as a08_resolved, least-squares gradients, limiter 0.5, second-order turbulence'),
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000, 'numerics.gradient': 'leastSquares', 'numerics.gradientLimiter': 0.5, 'numerics.accuracy': 'accurate'}),
            # 2026-11-24: where does the drag error come from? As a08_resolved (same layers, same first cell) with every
            # cell outside the layers half the size: surface c/256, nose c/512, wake c/80, far field 0.05 instead of
            # 0.1. In a slab an eighth as wide (0.05 chords), so the cell count stays about 1.6 million.
            dict(_v(8, suffix='_resolved_x2', keep=True,
                    note='as a08_resolved, all cells outside the layers half the size, slab 0.05 chords wide; fields kept'),
                 span=0.05,
                 mesh={'maxCellSize': 0.05,
                       'localRefinement': {q: {'cellSize': C / 256, 'refinementThickness': 0.03 * C} for q in ('upper', 'lower')},
                       'objectRefinements': {'nose': {'type': 'box', 'cellSize': C / 512, 'centre': [0.05, 0.03, 0.025],
                                                      'lengthX': 0.16, 'lengthY': 0.24, 'lengthZ': 0.2},
                                             'wake': {'type': 'box', 'cellSize': 0.0125, 'centre': [1.2, -0.1, 0.025],
                                                      'lengthX': 2.6, 'lengthY': 0.6, 'lengthZ': 0.2}},
                       'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers',
                                          'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                  for q in ('upper', 'lower')}}},
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000, 'monitors.referenceArea': C * 0.05}),
            # 2026-11-23: as a08_resolved without the fan at the trailing edge, the layers thinned towards it instead
            # (knifeEdgeThickness 0.25) and the hair on the edge bent: every column at the trailing edge has layers,
            # no tall wall cells there. Drag +14.1 % (a08_resolved with the tall cells: +14.0 %): the trailing-edge
            # cells are not what the drag error comes from. Friction drag 0.0060 is right; pressure drag 0.0063 is high.
            dict(_v(8, suffix='_resolved_ke', keep=True,
                    note='as a08_resolved, no fan: layers thinned towards the trailing edge (knifeEdgeThickness 0.25); fields kept'),
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers', 'knifeEdgeFans': False, 'knifeEdgeThickness': 0.25,
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000}),
            # 2026-11-23: the same with the standard NACA trailing edge, 0.25 % of the chord thick and closed by a flat
            # base (part of the lower patch): is the knife edge what costs the drag? (A blunt base adds a little base
            # drag of its own.)
            dict(_v(8, suffix='_resolved_blunt', keep=True,
                    note='as a08_resolved, blunt trailing edge (standard NACA, 0.25 % chord); fields kept'),
                 blunt=True,
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000}),
            # the same mesh sizes as a08 with the edges between boundaries recovered (and, from 2026-11-21, the edge where
            # the layers' outer surface meets a boundary without layers): are the side planes flat, and does it matter?
            dict(_v(8, suffix='_edges', keep=True, note='8 degrees, offset layers, sharp edges recovered; fields kept'),
                 mesh=dict(mesh('offset'), cutCell={'splitAtPatchJunctions': True})),
            # 2026-11-21: inlet velocity as a vector instead of "normal to the face" (a quarter of the inlet's area
            # is tilted faces along the slab edges, which blew sideways)
            dict(_v(8, suffix='_vec', keep=True, note='8 degrees, offset layers, inlet velocity as a vector; fields kept'),
                 setup={'boundaries.inlet.specify': 'components', 'boundaries.inlet.velocity': [U, 0.0, 0.0]}),
            # 12 degrees: is the shortfall resolution or the wall treatment? (the model itself is good to about 15 degrees)
            dict(_v(12, suffix='_fine', note='12 degrees, offset layers, surface and nose one level finer'), mesh=mesh('offset', fine=True), solveMinutes=300),
            dict(_v(12, suffix='_resolved', keep=True, note='12 degrees, offset layers resolved to the wall: 22 layers, first cell 0.01 mm, ratio 1.3, finer surface; fields kept'),
                 mesh=dict(mesh('offset', fine=True),
                           boundaryLayers={'boundaryLayerArchitecture': 'offsetLayers',
                                           'patchBoundaryLayers': {q: {'nLayers': 22, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 1e-5}
                                                                   for q in ('upper', 'lower')}}),
                 solveMinutes=600, setup={'run.iterations': 5000, 'run.writeEvery': 5000}),
            # the snapped mesher (cut cells off) with three default layers: eight invert cells at the trailing edge
            dict(_v(0, 'snapped', suffix='_snap3', note='0 degrees, snapped mesh, 3 default layers (ratio 1.3)'), mesh=mesh('snapped', layers=3)),
            dict(_v(8, 'snapped', suffix='_snap3', keep=True, note='8 degrees, snapped mesh, 3 default layers (ratio 1.3); fields kept'),
                 mesh=mesh('snapped', layers=3)),
            _v(8, 'snapped', suffix='_snapped', note='8 degrees, snapped mesh with the default layers (8, ratio 1.3)'),
            _v(8, 'snapped', cut=True, suffix='_cut', note='8 degrees, cut cells with sharp edges recovered, default layers'),
            # 2026-11-23: the same with the cut made against the triangles (cutThinParts, recoverSharpEdges): the trailing
            # edge exact, its cells split in two, most of the splits to a new point on a grid edge. Does a flow solution
            # mind those points? Compare with a08_cut.
            dict(_v(8, 'snapped', cut=True, suffix='_cut_tri', keep=True,
                    note='8 degrees, cut cells, cut against the triangles (thin parts, sharp edges), default layers; fields kept'),
                 mesh=dict(mesh('snapped', cut=True),
                           cutCell={'enabled': True, 'splitAtPatchJunctions': True, 'cutThinParts': True, 'recoverSharpEdges': True}))]
# 2026-11-25, the drag error budget (work of branch airfoil-drag): which part of the +7 % (wall functions, and
# wall-resolved with least-squares gradients) or +14 % (wall-resolved, Gauss gradients) at 8 degrees is the domain,
# the inflow turbulence, the trailing edge? Saved runs at 8 degrees split the drag as follows (pressure / friction):
# wall functions 0.00397 / 0.00757, wall-resolved (least squares) 0.00543 / 0.00611; the reference (TMR, SA, 10
# degrees, grid-converged) is 0.00607 / 0.00621, so at 8 degrees about 0.0045 / 0.0063: with wall functions the
# friction is 20 % high and the pressure drag low (they cancel), wall-resolved the friction is right and the
# pressure drag 0.001 high. A potential-flow estimate puts the effect of the domain's ends (inlet 8 chords
# upstream holding the velocity, pressure outlet 12 downstream) at -6 to +11 % of the drag at 8 degrees, nothing
# at 0 degrees. The 2D mesher makes the larger domain cheap (about 45 000 cells instead of 1.6 million).
# 2026-11-26: the four 2D variants first ran (queue of 2026-11-26) with least squares for the pressure gradient as
# well and all diverged within 115 iterations: floating-point exception in the pressure solve. The blow-up began in
# the layer cells at the two corners of the blunt base, where the layers of the sides wrap round onto the base
# (cells 5 to 7 um by 3 to 6 mm); the mesh there is sound (no inverted, concave or self-crossing cell). Least squares for p
# in the pressure equation's non-orthogonal correction was unstable there; the solver setup now writes grad(p)
# Gauss linear (U and the turbulence keep least squares). Laminar, first-order, wall functions, SIMPLEC, lower
# relaxation, other pressure solvers and pseudo-time marching all diverged the same way before that change.
# The walls are set to the resolved treatment (nutLowReWallFunction): the forces are the same as with the
# k-based wall function on these meshes (eddy viscosity 0 at the wall either way below y+ 11), but the y+ the run
# reports is then taken from the wall shear.
# Results (one core, OpenFOAM 14, 2026-11-26; forces constant to 4 digits from about iteration 1500, checked
# to 4000; pressure / friction drag; first-cell-centre y+ from the wall shear 0.66 to 0.80 on average, at most 1.44):
#   a08_twod_res          Cl 0.8998 (+4.4 %)  Cd 0.01275 (+18.0 %)  0.00659 / 0.00616
#   a08_twod_res_far      Cl 0.9043 (+4.9 %)  Cd 0.01193 (+10.5 %)  0.00579 / 0.00614   domain: drag -6.4 %, all of it
#                                                                                       pressure drag; lift +0.5 %
#   a08_twod_res_far_tu   Cl 0.9042 (+4.9 %)  Cd 0.01193 (+10.5 %)  0.00579 / 0.00614   inflow turbulence: no effect
#                                                                                       (it decays before the section)
#   a10_twod_res_far_tu   Cl 1.1389 (+5.7 %)  Cd 0.01380 (+11.7 %)  0.00776 / 0.00604   TMR SA split 0.00607 / 0.00621:
#                                                                                       pressure +28 %, friction -2.7 %
# All Gauss gradients on the a08_twod_res mesh: Cl 0.8895, Cd 0.01441 (0.00751 / 0.00690). Open: the pressure
# drag (+0.0017 at 10 degrees in the large domain) and the lift (+5 to +6 %, about 1 % of which the reference's
# Mach 0.15 would explain the other way); a08_blunt (3D, wall functions) not run yet.
TWOD_SETUP = {'monitors.referenceArea': C * T2D, 'run.iterations': 5000, 'run.writeEvery': 5000,
              'boundaries.upper.wallTreatment': 'resolved', 'boundaries.lower.wallTreatment': 'resolved'}
# the inflow turbulence of the TMR SST runs (CFL3D, FUN3D): intensity 0.052 %, eddy viscosity 0.009 of the molecular
# one (BASE_SETUP: 0.1 % with the default length scale of 1 cm, an eddy viscosity about 40 times the molecular one)
TMR_INFLOW = {'boundaries.inlet.intensity': 0.00052, 'boundaries.inlet.lengthScale': 4.3e-6}
FAR = {'X0': -60, 'X1': 80, 'H': 60}
VARIANTS += [
    dict(_v(8, suffix='_twod_res', keep=True,
            note='8 degrees, 2D mesher, blunt trailing edge, 20 layers (first cell about 7e-6), surface c/160, the slab domain; fields kept'),
         twoD=True, blunt=True, cores=4, solveMinutes=120, mesh=mesh2d(), setup=TWOD_SETUP),
    dict(_v(8, suffix='_twod_res_far', keep=True,
            note='as a08_twod_res in a domain -60..80 x +-60 chords (against a08_twod_res: the effect of the domain); fields kept'),
         twoD=True, blunt=True, cores=4, solveMinutes=120, mesh=mesh2d(), setup=TWOD_SETUP, **FAR),
    dict(_v(8, suffix='_twod_res_far_tu', keep=True,
            note='as a08_twod_res_far with the TMR inflow turbulence (0.052 %, eddy viscosity ratio 0.009); fields kept'),
         twoD=True, blunt=True, cores=4, solveMinutes=120, mesh=mesh2d(), setup=dict(TWOD_SETUP, **TMR_INFLOW), **FAR),
    # the 3D slab with wall functions, blunt trailing edge: what the blunt edge of the 2D variants costs (against a08)
    dict(_v(8, suffix='_blunt', note='8 degrees, offset layers as a08, blunt trailing edge (standard NACA, 0.25 % chord)'), blunt=True),
    # 10 degrees: the TMR's own angle, no interpolation in the reference (SST 0.01236; SA split 0.00607 / 0.00621)
    dict(_v(10, suffix='_twod_res_far_tu', keep=True,
            note='10 degrees, as a08_twod_res_far_tu: the TMR angle itself; fields kept'),
         twoD=True, blunt=True, cores=4, solveMinutes=120, mesh=mesh2d(), setup=dict(TWOD_SETUP, **TMR_INFLOW), **FAR),
]
EXPECTED = {'Cl': (None, 0.08, '-'), 'Cd': (None, 0.30, '-')}


def post(ctx):
    f = ctx.monitor()['forces']
    if not f:
        return {'Cl': None, 'Cd': None}
    n = max(1, min(200, len(f['Cl']) // 10))      # the last tenth of the run, at most 200 steps
    return {'Cl': float(np.mean(f['Cl'][-n:])), 'Cd': float(np.mean(f['Cd'][-n:])),
            'Cl_swing': float(np.max(f['Cl'][-n:]) - np.min(f['Cl'][-n:]))}
