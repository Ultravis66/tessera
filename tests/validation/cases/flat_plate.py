# SPDX-License-Identifier: GPL-3.0-or-later
"""Laminar boundary layer on a flat plate (Blasius), air: a test of the boundary-layer mesh."""
import numpy as np
import geom

TITLE = 'Flat plate, laminar boundary layer, air (Blasius)'
ABOUT = '''
Air at 1.5 m/s along a sharp flat plate 1.2 m long (Re = 1e5 at x = 1 m), 2D as a slab with symmetry
faces; the plate starts at x = 0 after a 0.2 m symmetry run-in, the top at y = 0.2 m is a symmetry
plane. Laminar, steady. The boundary layer is 16 mm thick at x = 1 m, so its resolution comes from
the boundary-layer cells of the mesh: this case compares the layer methods. Compared: local skin
friction at x = 0.4 m and 0.8 m.
'''
REFERENCE = 'Blasius solution: Cf = 0.664 / sqrt(Re_x).'

U, L = 1.5, 1.2
NU = 1.81e-5 / 1.225
X1, X2 = 0.4, 0.8


def cf(x):
    return 0.664 / np.sqrt(U * x / NU)


def geometry(v):
    t = v.get('t', 0.08)
    if v.get('twoD'):
        # the 2D mesher: outline extruded along z, no end faces; H is the height of the domain
        H = v.get('H', 0.2)
        return geom.ribbon([('runin', geom.line((-0.2, 0), (0, 0), 4)), ('plate', geom.line((0, 0), (L, 0), 24)),
                            ('outlet', geom.line((L, 0), (L, H))), ('top', geom.line((L, H), (-0.2, H), 24)),
                            ('inlet', geom.line((-0.2, H), (-0.2, 0)))], t, walls=('plate',))
    H3 = v.get('H', 0.2)        # height of the domain (0.2 m squeezes the outer flow as the layer grows)
    return geom.extrude([(-0.2, 0), (0, 0), (L, 0), (L, H3), (-0.2, H3)], ['runin', 'plate', 'outlet', 'top', 'inlet'],
                        t, h=t / 4, wall_names=('plate',))


def mesh(layers, arch='legacyEnhanced', first=5e-4, n=8, size=0.005, ratio=1.15):
    m = {'maxCellSize': 0.02, 'localRefinement': {'plate': {'cellSize': size, 'refinementThickness': 0.02}}}
    if layers:
        m['boundaryLayers'] = {'boundaryLayerArchitecture': arch,
                               'patchBoundaryLayers': {'plate': {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}
    return m


BASE_SETUP = {
    'physics.fluid': 'air', 'physics.turbulence': 'laminar',
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.speed': U,
    'boundaries.outlet.role': 'pressureOutlet', 'boundaries.top.role': 'symmetry', 'boundaries.runin.role': 'symmetry',
    'boundaries.front.role': 'symmetry', 'boundaries.plate.role': 'wall',
    'numerics.residualTarget': 1e-6, 'run.iterations': 3000, 'run.writeEvery': 3000,
}
VARIANTS = [
    {'name': 'nolayers', 'mesh': mesh(None), 'note': 'plate cells 5 mm, no layers'},
    {'name': 'legacy_enhanced', 'mesh': mesh(True), 'note': '8 layers, ratio 1.15, first cell at most 0.5 mm'},
    {'name': 'planner', 'mesh': mesh(True, 'constraintPlanner'), 'note': 'constraint planner, same layer request'},
    {'name': 'legacy', 'mesh': mesh(True, 'legacy'), 'note': 'legacy (original cfMesh), same layer request'},
    {'name': 'offset', 'mesh': mesh(True, 'offsetLayers', 2e-4, 10), 'note': 'offset layers, 10 layers, first cell 0.2 mm'},
    # 2026-11-20 upgrade: plate cells 2.5 mm, 14 layers over 8.9 mm (the layer is 10-14 mm thick at the stations)
    {'name': 'offset_bl', 'mesh': mesh(True, 'offsetLayers', 1.5e-4, 14, 0.0025, 1.2), 'cores': 4,
     'note': 'plate cells 2.5 mm, offset layers: 14 layers, first 0.15 mm, ratio 1.2 (stack 8.9 mm)'},
    {'name': 'offset_bl_coarse', 'mesh': mesh(True, 'offsetLayers', 2.5e-4, 12, 0.005, 1.2), 'cores': 4,
     'note': 'plate cells 5 mm, offset layers: 12 layers, first 0.25 mm, ratio 1.2 (stack 9.9 mm)'},
    # 2026-11-20: the same mesh sizes with cut cells at the walls, to compare the solution with the snapped mesh
    {'name': 'cut_nolayers', 'mesh': dict(mesh(None), cutCell={'enabled': True, 'splitAtPatchJunctions': True}), 'note': 'plate cells 5 mm, no layers, cut cells (compare nolayers)'},
    # 2026-11-20: with the sharp edges of the domain recovered in the cut (cutCell/splitAtPatchJunctions).
    # Without it every edge of the box is chamfered by one 20 mm cell and 12 % of the outlet is closed.
    {'name': 'offset_bl_edges', 'mesh': dict(mesh(True, 'offsetLayers', 1.5e-4, 14, 0.0025, 1.2), cutCell={'splitAtPatchJunctions': True}), 'cores': 6,
     'setup': {'numerics.residualTarget': 1e-8, 'run.iterations': 4000, 'run.writeEvery': 4000},
     'note': 'as offset_bl, sharp edges recovered; run to 4000 iterations'},
    {'name': 'offset_bl_coarse_edges', 'mesh': dict(mesh(True, 'offsetLayers', 2.5e-4, 12, 0.005, 1.2), cutCell={'splitAtPatchJunctions': True}), 'cores': 4,
     'setup': {'numerics.residualTarget': 1e-8, 'run.iterations': 4000, 'run.writeEvery': 4000},
     'note': 'as offset_bl_coarse, sharp edges recovered; run to 4000 iterations'},
    # 2026-11-20: truly two-dimensional (cartesian2DMesh). On the slab meshes the wall shear varied
    # by a factor of two across the slab (streaks from where the layers meet the side planes and the
    # leading edge), so no slab variant can be compared with Blasius.
    # 2026-11-24: the run-in patch lies in the plate's plane. With layers on the plate only, the 2D mesher
    # turns the layer stack round the plate's leading edge onto the run-in patch and leaves 8 slivers there
    # (skewness 32, the mesh check fails). With the same layers on the run-in patch (a symmetry plane: they
    # cost nothing) the stack runs on and the mesh passes (largest skewness 1.5).
    {'name': 'twod', 'twoD': True, 'cores': 2,
     'mesh': {'maxCellSize': 0.02, 'localRefinement': {'plate': {'cellSize': 0.0025, 'refinementThickness': 0.02}, 'runin': {'cellSize': 0.0025, 'refinementThickness': 0.02}},
              'boundaryLayers': {'patchBoundaryLayers': {'plate': {'nLayers': 8, 'thicknessRatio': 1.2}, 'runin': {'nLayers': 8, 'thicknessRatio': 1.2}}}},
     'setup': {'numerics.residualTarget': 1e-8, 'run.iterations': 6000, 'run.writeEvery': 6000},
     'note': '2D mesher, plate cells 2.5 mm to 20 mm above it, 8 layers, domain 0.2 m high'},
    {'name': 'twod_tall', 'twoD': True, 'H': 0.6, 'cores': 2,
     'mesh': {'maxCellSize': 0.02, 'localRefinement': {'plate': {'cellSize': 0.0025, 'refinementThickness': 0.02}, 'runin': {'cellSize': 0.0025, 'refinementThickness': 0.02}},
              'boundaryLayers': {'patchBoundaryLayers': {'plate': {'nLayers': 8, 'thicknessRatio': 1.2}, 'runin': {'nLayers': 8, 'thicknessRatio': 1.2}}}},
     'setup': {'numerics.residualTarget': 1e-8, 'run.iterations': 6000, 'run.writeEvery': 6000},
     'note': '2D mesher, as twod with the domain 0.6 m high (the free stream speeds up less)'},
    {'name': 'twod_fine', 'twoD': True, 'H': 0.6, 'cores': 4,
     'mesh': {'maxCellSize': 0.02, 'localRefinement': {'plate': {'cellSize': 0.00125, 'refinementThickness': 0.02}, 'runin': {'cellSize': 0.00125, 'refinementThickness': 0.02}},
              'boundaryLayers': {'patchBoundaryLayers': {'plate': {'nLayers': 8, 'thicknessRatio': 1.2}, 'runin': {'nLayers': 8, 'thicknessRatio': 1.2}}}},
     'setup': {'numerics.residualTarget': 1e-8, 'run.iterations': 8000, 'run.writeEvery': 8000},
     'note': '2D mesher, plate cells 1.25 mm, 8 layers, domain 0.6 m high'},
]
# 2026-11-21: offset layers in a domain three times as high (0.6 m), as the 2D variant that passes
# (2026-11-23 also the fine one: in the 0.2 m domain fine and coarse miss alike, +6 to +10 %)
for _n in ('offset_bl_coarse', 'offset_bl'):
    for _b in [v for v in VARIANTS if v['name'] == _n]:
        VARIANTS.append(dict(_b, name=_n + '_tall', H=0.6, note=_b.get('note', '') + '; domain 0.6 m high'))

# 2026-11-21: the same meshes with the inlet velocity given as a vector (U, 0, 0) instead of "normal to the face":
# the inlet's faces along the slab edges are not in the inlet plane, and a normal inflow there blows sideways
_VEC = {'boundaries.inlet.specify': 'components', 'boundaries.inlet.velocity': [U, 0.0, 0.0]}
for _n in ('legacy_enhanced', 'nolayers', 'offset_bl_coarse_edges', 'offset_bl_coarse'):
    _b = [v for v in VARIANTS if v['name'] == _n]
    if _b:
        VARIANTS.append(dict(_b[0], name=_n + '_vec', setup=dict(_b[0].get('setup', {}), **_VEC),
                             note=_b[0].get('note', '') + '; inlet velocity as a vector'))
EXPECTED = {'Cf_x04': (cf(X1), 0.05, '-'), 'Cf_x08': (cf(X2), 0.05, '-')}


def post(ctx):
    ctx.ensure(['wallShearStress'])
    X, tau, A = ctx.patch_cells('wallShearStress', 'plate', areas=True)     # Pa (density included), m2
    q = 0.5 * 1.225 * U ** 2
    out = {}
    for key, x in (('Cf_x04', X1), ('Cf_x08', X2)):
        # weighted by face area: a plain mean over the faces counts a patch of small faces several times
        # (2026-11-25: on a mesh with uneven plate faces, 2026-11-23, the plain mean read 1.4 and 1.9 points
        # higher than the friction over the strip; on even faces the two agree to 0.05 points)
        sel = np.abs(X[:, 0] - x) < 0.02
        out[key] = float(np.sum(tau[sel] * A[sel]) / np.sum(A[sel])) / q if sel.any() else None
    return out


NOTES = """
**Where it stands (runs of 2026-11-24, the 2D variants 2026-11-25): 9 of the 19 variants reproduce
Blasius within 5 % at both stations.**

- Pass: the snapped meshes with their default layers (Legacy enhanced, constraint planner, legacy,
  and Legacy enhanced with the inlet velocity as a vector): -2.1 to -3.4 % at x = 0.4 m, +3.0 to
  +4.3 % at 0.8 m. Offset layers, 10 layers with a 0.2 mm first cell: +0.3 / +3.4 %. Offset layers in
  the 0.6 m high domain: +0.5 / +2.0 % (plate cells 5 mm) and +1.1 / +2.9 % (2.5 mm). The 2D mesher in
  the 0.6 m domain: +3.6 / +3.6 % and, with 1.25 mm plate cells, +2.7 / +3.6 %.
- Miss: without layers (snapped, also with the vector inlet) +44 / +56 %: the boundary layer is about
  1.4 cells thick there. The offset-layer meshes with 12 and 14 layers (also with the domain's edges
  recovered and with the vector inlet) and the 2D mesher in the 0.2 m domain: +4.5 to +7.3 % at 0.4 m,
  +8.1 to +9.7 % at 0.8 m; the same meshes in the 0.6 m domain pass (the low domain squeezes the
  outer flow as the layer grows, see the 2026-11-21 variants). Cut cells without layers: -2.8 / +63 %
  as saved (-4.6 / +22 % with the friction weighted by face area, 2026-11-25).

What changed since the note below: the inlet "normal to the face" blew sideways on the slab's tilted
edge faces (fixed 2026-11-21: the misses of 30 to 47 % came down to within 6 %); the flat boundaries
were made to keep their planes and corners (2026-11-21 to 2026-11-23: the inlet patch had been 6 to 9 %
short, see below); offset layers no longer leave a step of wall where they roll over the plate's leading
edge (2026-11-23); every variant was run again on 2026-11-24.

**History, 2026-11-20: no variant reproduced the Blasius boundary layer.** Skin friction relative to
Blasius along the plate (x = 0.1 ... 1.0 m), on the meshes of that day:

| variant | x=0.1 | 0.2 | 0.4 | 0.6 | 0.8 | 1.0 |
|---|---|---|---|---|---|---|
| no layers (5 mm cells) | 0.46 | 0.63 | 0.82 | 0.91 | 0.96 | 1.02 |
| Legacy enhanced, 8 layers | 0.54 | 0.59 | 0.68 | 0.76 | 0.82 | 0.92 |
| offset layers, 10 layers | 0.95 | 1.05 | 1.16 | 1.25 | 1.36 | 1.70 |

Velocity profiles at x = 0.8 m: with offset layers the wall slope is about twice Blasius and the
flow levels off at 0.92 U inside the layer; with Legacy enhanced the layer is far too thick
(0.77 U at eta = 7, where Blasius gives 1.0). Without layers 5 mm cells cannot resolve a 10-16 mm
layer, so its low values are expected; the layered meshes should do much better and do not.
The layered meshes pass checkMesh but their non-orthogonality rises to 70-76 degrees (40 without
layers): the layer cells meet the slab's symmetry faces along the plate's side edges. Suspects, in
order: (1) the layer cells at the plate/symmetry-face junction (a slab artefact: a 3D test without
the side faces would tell), (2) the free stream: only 0.97 U at y = 0.15 m and a pressure that
does not fall to the outlet value, (3) the steady solver not fully converged (pressure residual
target not reached in 3000 iterations on the layered meshes).

Checked afterwards: the inlet patch of the unlayered mesh has 6 % less area than the inlet plane
and reaches x = -0.18 instead of lying at x = -0.2; the top and outlet patches likewise have faces
off their planes along the slab edges (corner faces, see the Mach 3 sphere notes). That explains
the 0.96 U free stream of that mesh. The layered meshes have the right free stream (1.47-1.50 m/s)
and still miss, so the corner faces are not the whole story.
"""

