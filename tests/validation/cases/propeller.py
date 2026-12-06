# SPDX-License-Identifier: GPL-3.0-or-later
"""Marine propeller in open water: thrust and torque against the owner's own snappyHexMesh and STAR-CCM+ runs."""
from pathlib import Path
import subprocess

import numpy as np
import geom

TITLE = 'Marine propeller, water, 2 m/s inflow, 400 rpm'
ABOUT = '''
A propeller of diameter 0.72 m in a box 7 m long and 2.4 m square, water, inflow 2 m/s along x,
400 rpm (41.89 rad/s, advance ratio 0.42). Steady, k-omega SST with wall functions, the rotation as
a rotating frame (MRF) in a cylinder around the propeller. Settings follow the published case
(github.com/Ultravis66/marine-propeller-simulation): inlet k 0.015, omega 3, slip sides.
Compared: thrust and torque on the propeller.
'''
REFERENCE = ('The same propeller in OpenFOAM on a snappyHexMesh mesh, MRF: thrust 4506 N, torque about 735 N m; '
             'STAR-CCM+, trimmed mesh with 14 prism layers, rigid body motion, 8.3 million cells: thrust 4520 N '
             '(README of the repository; thrust coefficient 0.375). Two codes on two meshes agree within 0.3 percent.')

NOTES = '''
## What this case shows (2026-11-21)

**The geometry.** A four-bladed propeller from a public CAD library, not a catalogued design, so there is
no measured data. Measured from the surface: diameter 0.723 m, hub ratio 0.22, blade area ratio about 0.73,
pitch ratio 1.22 at the root, 1.12 at 70 % radius and 0.85 at the tip, thickness about 5 % of chord, no rake
or skew. The Wageningen B-series for a similar propeller (B4-70, pitch ratio 1.05 to 1.12) gives 4000 to
4500 N and 480 to 560 N m at this advance ratio - an estimate for a similar propeller, about +-10 %.
The reference thrust (4506 N) is the owner's own two computations, both with a rotating zone.

**Result to quote.** Snapped mesh, 1 layer, 422,000 cells, rotating zone of the original case:
thrust 4272 N (-5.2 %), torque 748 N m (+1.8 %), forces flat, under half an hour on 16 cores.
Good as an engineering estimate (thrust within roughly 5 to 10 %); not a validated number, for the
reasons below.

**Trade-off 1: the rotating zone decides more than the mesh.** Same coarse mesh, 5 layers:

| Rotating zone | Thrust | Torque |
|---|---|---|
| x -0.1 to 1.2 m, radius 0.5 m | 3382 N | 586 N m |
| original case: x -0.1 to 0.95 m, radius 0.5 m | 3749 N | 777 N m |
| published topoSetDict (cylinder along z) | 3988 N | 869 N m |
| x -0.5 to 1.8 m, radius 0.8 m | 5320 N | 836 N m |
| x -1 to 3.5 m, radius 1 m | collapses below 400 N | - |

Four times the cells (0.59 to 2.6 million) moved thrust by 4 %; the zone moves it by 50 %. A very large
zone fails outright on this mesh. Keep the zone close around the propeller and state it with the result.

**Trade-off 2: layers on the blades against thrust.** Snapped mesh, coarse sizes, original zone. On the
snapped mesher the layer stack is about three quarters of a wall cell, so fewer layers means a taller
first cell:

| Layers | First cell | y+ average | Thrust | Torque |
|---|---|---|---|---|
| 5 | 0.6 mm | 104 | 3749 N (-16.8 %), still falling slowly | 777 N m (+5.7 %) |
| 2 | 2.1 mm | 382 | 4028 N (-10.6 %) | 751 N m (+2.2 %) |
| 1 | 4.7 mm | 903 | 4272 N (-5.2 %) | 748 N m (+1.8 %) |
| none | - | 1064 | 4004 N (-11.1 %) | 712 N m (-3.2 %) |

The runs nearest the reference have y+ far above the 30 to 300 that wall functions are meant for; the
run with y+ in range gives the lowest thrust. Whether the higher thrust is nearer the truth or an effect
of the coarse wall cells is not settled by these runs. The original snappyHexMesh mesh kept its layers
only in places, so it was itself a mix of very low and very high y+.

**Trade-off 3: the wall method.** Original zone. Every snapped mesh lands below the reference and every
cut-cell or offset-layer mesh on the coarse sizes above it; the difference is almost all blade pressure
(friction is about 3 % of the torque). The blades are 7 to 15 mm thick and the coarse cells 6.25 mm, so
the blade is one to two cells thick and its edges are not resolved; each method shapes them differently.

| Mesh | Cells | y+ average | Thrust | Torque |
|---|---|---|---|---|
| snapped, 5 layers, coarse | 586,343 | 104 | 3749 N (-16.8 %) | 777 N m (+5.7 %) |
| snapped, 1 layer, coarse | 422,311 | 903 | 4272 N (-5.2 %) | 748 N m (+1.8 %) |
| cut cells, no layers, coarse | 430,981 | 880 | 4777 N (+6.0 %) | 806 N m (+9.7 %) |
| offset, 4 layers 0.6 mm, coarse | 587,754 | 165 | 4696 N (+4.2 %) | 897 N m (+22.1 %) |
| offset, 8 layers 0.2 mm, coarse | 752,444 | 43 | 4622 N (+2.6 %) | 947 N m (+28.9 %) |
| offset, 4 layers, coarse with edges and tips refined to 1.6 mm | 1,541,509 | 145 | 4904 N (+8.8 %) | 835 N m (+13.6 %) |
| offset, 4 layers 0.6 mm, medium (stopped at iteration 3487 of 4000, forces within 0.6 %) | 2,456,160 | - | about 3900 N (-13.5 %) | about 700 N m (-4.8 %) |

On the medium sizes offset layers come down to about 3900 N, near the medium snapped mesh (3534 N on the
tighter zone): the methods come together with resolution, below the reference. The medium cut-cell run was
not made.

**The zone cuts the blades.** The original zone ends at x = 0.95 m; the blade roots reach x = 0.977 m, so
about 5 % of the blade area lies outside the rotating zone. That alone makes the answer depend on where a
mesh puts its cells relative to that plane.

**State (2026-11-21).** Stopped here at the owner's request, to be gone over together later. Not a
validated case: no measured data, and the reference shares the zone and has patchy layers.

**What does not matter.** The four sides as symmetry instead of a slip wall: 4027 N against 4028 N.

**What would settle it.** A result that does not depend on a rotating zone (a transient run with the
propeller turning), or measured open-water data for this propeller.
'''

U, RPM, D = 2.0, 400.0, 0.72
LO, HI = [-1.5, -1.2, -1.2], [5.5, 1.2, 1.2]
ZONE = {'point1': (-0.10, 0, 0), 'point2': (1.20, 0, 0), 'radius': 0.50}      # the rotating frame


def geometry():
    d = np.load(Path(__file__).resolve().parents[1] / 'data' / 'propeller_surface.npz')
    body = (d['points'], d['triangles'], np.zeros(len(d['triangles']), np.int64), [{'name': 'rotor', 'type': 'wall'}])
    return geom.box_with_body(LO, HI, body, faces=('inlet', 'outlet', 'sides', 'sides', 'sides', 'sides'))


def mesh(surface, box, layers=5, extra=None):
    """Largest cells 0.1 m; a box around the propeller of size `box`; the propeller at `surface`."""
    m = {'maxCellSize': 0.1,
         'localRefinement': {'rotor': {'cellSize': surface, 'refinementThickness': 3 * surface}},
         'objectRefinements': {'rotorBox': {'type': 'box', 'cellSize': box, 'centre': [0.55, 0, 0],
                                            'lengthX': 1.5, 'lengthY': 0.9, 'lengthZ': 0.9},
                               'wake': {'type': 'box', 'cellSize': 2 * box, 'centre': [2.0, 0, 0],
                                        'lengthX': 3.0, 'lengthY': 1.1, 'lengthZ': 1.1}}}
    if layers:
        m['boundaryLayers'] = {'patchBoundaryLayers': {'rotor': {'nLayers': layers, 'thicknessRatio': 1.2}}}
    if extra:
        m.update(extra)
    return m


def after_mesh(case, variant):
    """The rotating zone: the cells inside a cylinder about the axis."""
    z = variant.get('zone', ZONE)
    (Path(case) / 'system' / 'topoSetDict').write_text('''FoamFile { version 2.0; format ascii; class dictionary; object topoSetDict; }
actions
(
    { name rotorZoneCells; type cellSet; action new; source cylinderToCell;
      point1 (%g %g %g); point2 (%g %g %g); radius %g; }
    { name rotorZone; type cellZoneSet; action new; source setToCellZone; set rotorZoneCells; }
);
''' % (z['point1'] + z['point2'] + (z['radius'],)))
    with open(Path(case) / 'log.topoSet', 'w') as log:
        subprocess.run(['bash', '-c', 'source /opt/openfoam13/etc/bashrc >/dev/null 2>&1; topoSet'], cwd=str(case),
                       stdout=log, stderr=subprocess.STDOUT, check=True)


def blade_edges(out, angle=40.0):
    """The sharp edges of the propeller surface (leading and trailing edges, tips, hub ends) as VTK lines, for
    edgeMeshRefinement: edges whose two triangles' normals differ by more than `angle` degrees (as rotor37.py's
    blade_edges). 2026-11-29: about 1390 edges, 5.0 m, 1.5 m of it at the hub (r < 0.08 m). -> number of edges."""
    d = np.load(Path(__file__).resolve().parents[1] / 'data' / 'propeller_surface.npz')
    P, T = d['points'], d['triangles']
    n = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
    n /= np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    e = np.sort(np.stack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]], 1).reshape(-1, 2), 1)
    o = np.lexsort((e[:, 1], e[:, 0]))
    es, tri = e[o], o // 3
    same = (es[1:] == es[:-1]).all(1)
    a, b, pairs = tri[:-1][same], tri[1:][same], es[:-1][same]
    keep = pairs[np.degrees(np.arccos(np.clip((n[a] * n[b]).sum(1), -1.0, 1.0))) > angle]
    used = np.unique(keep)
    idx = {v: i for i, v in enumerate(used)}
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with open(out, 'w') as fh:
        fh.write('# vtk DataFile Version 3.0\npropeller edges\nASCII\nDATASET POLYDATA\nPOINTS %d double\n' % len(used))
        for i in used:
            fh.write('%.9g %.9g %.9g\n' % tuple(P[i]))
        fh.write('LINES %d %d\n' % (len(keep), 3 * len(keep)))
        for p, q in keep:
            fh.write('2 %d %d\n' % (idx[p], idx[q]))
    return len(keep)


def before_mesh(case, variant):
    """Only for the variants with 'edges' (2026-11-29 mesh study): the edge file for edgeMeshRefinement."""
    if variant.get('edges'):
        blade_edges(Path(case) / 'constant' / 'triSurface' / 'prop_edges.vtk')


def edges(size, thickness=3):
    """edgeMeshRefinement along the sharp edges: cells of `size` within `thickness` cells of them."""
    return {'edgeMeshRefinement': {'propEdges': {'edgeFile': 'constant/triSurface/prop_edges.vtk', 'cellSize': size,
                                                 'refinementThickness': thickness * size}}}


BASE_SETUP = {
    'physics.fluid': 'water', 'physics.turbulence': 'kOmegaSST',
    'physics.rotation': True, 'physics.rotationZone': 'rotorZone', 'physics.rotationOrigin': [0.0, 0.0, 0.0],
    'physics.rotationAxis': [1.0, 0.0, 0.0], 'physics.rotationRpm': RPM,
    'boundaries.inlet.role': 'velocityInlet', 'boundaries.inlet.specify': 'components', 'boundaries.inlet.velocity': [U, 0.0, 0.0],
    'boundaries.inlet.intensity': 0.05, 'boundaries.inlet.lengthScale': 0.0745,        # k = 0.015, omega = 3
    'boundaries.outlet.role': 'pressureOutlet',
    'boundaries.sides.role': 'wall', 'boundaries.sides.motion': 'slip',
    'boundaries.rotor.role': 'wall', 'boundaries.rotor.motion': 'frame',
    'monitors.forcePatches': ['rotor'], 'monitors.referenceArea': np.pi * D * D / 4, 'monitors.dragDirection': [1, 0, 0],
    'monitors.liftDirection': [0, 1, 0], 'monitors.referenceLength': D, 'monitors.yPlus': True,
    'numerics.residualTarget': 1e-5, 'run.iterations': 4000, 'run.writeEvery': 4000,
}
VARIANTS = [
    {'name': 'coarse', 'mesh': mesh(0.00625, 0.025), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 240,
     'note': 'snapped mesh, propeller cells 6.25 mm, box 25 mm, 5 default layers'},
    {'name': 'medium', 'mesh': mesh(0.003125, 0.0125), 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600,
     'note': 'snapped mesh, propeller cells 3.1 mm, box 12.5 mm, 5 default layers (close to the snappyHexMesh sizes)'},
    # 2026-11-21: is the thrust sensitive to the rotating zone? (coarse mesh, five minutes each)
    {'name': 'coarse_zone_big', 'mesh': mesh(0.00625, 0.025), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.50, 0, 0), 'point2': (1.80, 0, 0), 'radius': 0.80},
     'note': 'coarse, rotating zone enlarged: x -0.5 to 1.8 m, radius 0.8 m'},
    {'name': 'coarse_zone_readme', 'mesh': mesh(0.00625, 0.025), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (0.56, 0, -0.4), 'point2': (0.56, 0, 0.4), 'radius': 0.64},
     'note': 'coarse, rotating zone as in the published topoSetDict: a cylinder along z, radius 0.64 m, centred at x 0.56'},
    {'name': 'coarse_zone_disk', 'mesh': mesh(0.00625, 0.025), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, rotating zone as in the original case on disk: x -0.1 to 0.95 m (ends on the hub), radius 0.5 m'},
    {'name': 'coarse_zone_huge', 'mesh': mesh(0.00625, 0.025), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-1.00, 0, 0), 'point2': (3.50, 0, 0), 'radius': 1.00},
     'note': 'coarse, rotating zone x -1 to 3.5 m, radius 1 m: does the thrust settle as the zone grows?'},
    # relaxed boundary layers (as the original snappyHexMesh case had to), original zone
    {'name': 'coarse_disk_nolayers', 'mesh': mesh(0.00625, 0.025, 0), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, original zone, snapped mesh without layers'},
    {'name': 'coarse_disk_2layers', 'mesh': mesh(0.00625, 0.025, 2), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, original zone, snapped mesh with 2 layers'},
    {'name': 'coarse_disk_1layer', 'mesh': mesh(0.00625, 0.025, 1), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, original zone, snapped mesh with 1 layer'},
    {'name': 'coarse_disk_2layers_symm', 'mesh': mesh(0.00625, 0.025, 2), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50}, 'setup': {'boundaries.sides.role': 'symmetry'},
     'note': 'coarse, original zone, 2 layers, the four sides as symmetry instead of a slip wall'},
    {'name': 'medium_disk_2layers', 'mesh': mesh(0.003125, 0.0125, 2), 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'medium sizes, original zone, 2 layers'},
    # the other two wall methods, original zone
    {'name': 'coarse_disk_cut', 'mesh': mesh(0.00625, 0.025, 0, {'cutCell': {'enabled': True}}), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, original zone, cut cells, no layers'},
    {'name': 'coarse_disk_offset4', 'mesh': mesh(0.00625, 0.025, 0, {'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers', 'patchBoundaryLayers': {'rotor': {'nLayers': 4, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 0.0006}}}}), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, original zone, offset layers: 4 layers, first cell 0.6 mm (y+ about 100), ratio 1.3'},
    {'name': 'coarse_disk_offset8', 'mesh': mesh(0.00625, 0.025, 0, {'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers', 'patchBoundaryLayers': {'rotor': {'nLayers': 8, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 0.0002}}}}), 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse, original zone, offset layers: 8 layers, first cell 0.2 mm (y+ about 35), ratio 1.3'},
    {'name': 'coarse_disk_offset4_edges', 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600,
     'mesh': mesh(0.00625, 0.025, 0, {'minCellSize': 0.0015625, 'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers', 'patchBoundaryLayers': {'rotor': {'nLayers': 4, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 0.0006}}}}),
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'coarse sizes with automatic refinement to 1.6 mm at blade edges and tips (minCellSize), offset layers: 4 layers, first cell 0.6 mm'},
    {'name': 'medium_disk_offset4', 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600,
     'mesh': mesh(0.003125, 0.0125, 0, {'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers', 'patchBoundaryLayers': {'rotor': {'nLayers': 4, 'thicknessRatio': 1.3, 'maxFirstLayerThickness': 0.0006}}}}),
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'medium sizes, original zone, offset layers: 4 layers, first cell 0.6 mm, ratio 1.3'},
    {'name': 'medium_disk_cut', 'mesh': mesh(0.003125, 0.0125, 0, {'cutCell': {'enabled': True}}), 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'medium sizes, original zone, cut cells, no layers'},
    {'name': 'medium_zone_disk', 'mesh': mesh(0.003125, 0.0125), 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600,
     'zone': {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50},
     'note': 'medium sizes with the rotating zone of the original case on disk: the like-for-like against the published thrust'},
    {'name': 'coarse_offset', 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 240,
     'mesh': mesh(0.00625, 0.025, 0, {'boundaryLayers': {'boundaryLayerArchitecture': 'offsetLayers',
                                                         'patchBoundaryLayers': {'rotor': {'nLayers': 8, 'thicknessRatio': 1.3,
                                                                                         'maxFirstLayerThickness': 2e-4}}}}),
     'note': 'offset layers (8, first 0.2 mm, ratio 1.3) on the coarse sizes'},
]

# 2026-11-29 mesh study (validation agent; work/revalidate/prop_mesh, report work/revalidate/validation_report_20261129.md):
# a mesh better where thrust and torque come from - the blade surface kept, the edges and tips resolved, layers on
# most of the blade. All on the medium sizes (blade 3.1 mm, box 12.5 mm) and the original rotating zone, so they
# compare with medium_zone_disk. Sharp edges (leading and trailing edges, tips, hub ends: 5 m) refined by
# edgeMeshRefinement from an edge file the case writes (before_mesh, 'edges': True).
DISK = {'point1': (-0.10, 0, 0), 'point2': (0.95, 0, 0), 'radius': 0.50}


def offset(n, first, ratio, **more):
    b = {'boundaryLayerArchitecture': 'offsetLayers',
         'patchBoundaryLayers': {'rotor': {'nLayers': n, 'thicknessRatio': ratio, 'maxFirstLayerThickness': first}}}
    b.update(more)
    return {'boundaryLayers': b}


VARIANTS += [
    {'name': 'medium_edges', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 5, edges(0.0015625)),
     'note': 'medium_zone_disk (snapped, 5 default layers) with the sharp edges refined to 1.6 mm'},
    {'name': 'medium_offset5', 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, offset(5, 0.0003, 1.2)),
     'note': 'medium sizes, offset layers 5 x 1.2, first 0.3 mm (y+ about 50-80), no edge refinement'},
    {'name': 'medium_offset5_edges', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.0015625), **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5))),
     'note': 'medium sizes, edges refined to 1.6 mm, offset layers 5 x 1.2 first 0.3 mm, thinned to half a cell at sharp edges'},
    {'name': 'medium_offset5_edges08', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.00078125), **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5))),
     'note': 'as medium_offset5_edges with the edges refined to 0.8 mm'},
]


def with_tip_ring(m, size=0.00625):
    """A ring of cells of `size` round the blade tips and their wake (radius 0.29 to 0.39 m, x 0.70 to 1.15 m)."""
    m = dict(m, objectRefinements=dict(m['objectRefinements']))
    m['objectRefinements']['tipRing'] = {'type': 'hollowCone', 'cellSize': size, 'p0': [0.70, 0, 0], 'p1': [1.15, 0, 0],
                                         'radius0_Inner': 0.29, 'radius0_Outer': 0.39, 'radius1_Inner': 0.29, 'radius1_Outer': 0.39}
    return m


VARIANTS += [
    {'name': 'medium_offset5_edges08_tip', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': with_tip_ring(mesh(0.003125, 0.0125, 0, dict(edges(0.00078125), **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5)))),
     'note': 'as medium_offset5_edges08 with a ring of 6.25 mm cells round the tips and their wake (box 12.5 mm)'},
    {'name': 'medium_offset5_edges_no70', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.0015625), cutCell={'repairMaxNonOrtho': 70},
                                            **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5))),
     'note': 'as medium_offset5_edges, the repair aiming at non-orthogonality 70 instead of 80'},
    {'name': 'medium_offset5_edges08_no70', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.00078125), cutCell={'repairMaxNonOrtho': 70},
                                            **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5))),
     'note': 'as medium_offset5_edges08, the repair aiming at non-orthogonality 70 instead of 80'},
]
EXPECTED = {'thrust': (4506.0, 0.05, 'N'), 'torque': (735.0, 0.05, 'N m')}


def post(ctx):
    f = sorted(Path(ctx.case).glob('postProcessing/forces/*/forces.dat'))
    if not f:
        return {'thrust': None, 'torque': None}
    rows = []
    for line in f[-1].read_text().split('\n'):
        if line.startswith('#') or not line.strip():
            continue
        v = [float(x) for x in line.replace('(', ' ').replace(')', ' ').split()]
        if len(v) >= 13:
            rows.append(v)
    a = np.array(rows[-max(1, min(200, len(rows) // 10)):])
    # time, pressure force xyz, viscous force xyz, pressure moment xyz, viscous moment xyz
    return {'thrust': float(abs(np.mean(a[:, 1] + a[:, 4]))), 'torque': float(abs(np.mean(a[:, 7] + a[:, 10]))),
            'thrust_swing': float(np.ptp(a[:, 1] + a[:, 4]))}


# 2026-12-05: the constraint planner on its home ground (a snapped mesh), original zone, to set beside offset layers.
def planner(n, ratio=1.2):
    return {'boundaryLayers': {'boundaryLayerArchitecture': 'constraintPlanner',
                               'patchBoundaryLayers': {'rotor': {'nLayers': n, 'thicknessRatio': ratio}}}}


VARIANTS += [
    {'name': 'coarse_disk_planner', 'cores': 16, 'meshMinutes': 60, 'solveMinutes': 120, 'zone': DISK,
     'mesh': mesh(0.00625, 0.025, 0, planner(5)),
     'note': 'coarse, original zone, snapped mesh, constraint planner: 5 layers, ratio 1.2'},
    {'name': 'medium_planner_edges', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 600, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.0015625), **planner(5))),
     'note': 'medium sizes, snapped mesh, edges refined to 1.6 mm, constraint planner: 5 layers, ratio 1.2'},
]

# 2026-12-05: medium_offset5_edges08_no70 diverged in second order after iteration 650 (thrust 4099 N at 600).
# The same mesh with a first-order start (its result is kept on disk), then second order.
VARIANTS += [
    {'name': 'medium_offset5_edges08_staged', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 900, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.00078125), cutCell={'repairMaxNonOrtho': 70},
                                            **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5))),
     'setup': {'numerics.accuracy': 'robust', 'run.iterations': 1200, 'run.writeEvery': 1200},
     'stages': [{'setup': {'numerics.accuracy': 'balanced'}, 'iterations': 4000}],
     'note': 'as medium_offset5_edges08_no70; first order to 1200 iterations, then second order'},
]

# 2026-12-05: the same mesh settings with the small cells outside the layers merged
# (boundaryLayers/minOuterCellFraction): does the flow still blow up at the blade roots?
VARIANTS += [
    {'name': 'medium_offset5_edges08_merged', 'edges': True, 'cores': 16, 'meshMinutes': 120, 'solveMinutes': 900, 'zone': DISK,
     'mesh': mesh(0.003125, 0.0125, 0, dict(edges(0.00078125), cutCell={'repairMaxNonOrtho': 70},
                                            **offset(5, 0.0003, 1.2, knifeEdgeThickness=0.5, minOuterCellFraction=0.05))),
     'note': 'as medium_offset5_edges08_no70 with the cells the cut leaves under 0.05 of a grid cell outside the layers merged'},
]
