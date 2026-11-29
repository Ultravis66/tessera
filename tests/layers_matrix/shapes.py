# SPDX-License-Identifier: GPL-3.0-or-later
"""Hard shapes for the layer-method matrix (tests/layers_matrix/run.py).

Every shape is small (meshes in well under a minute on 2 threads when nothing goes wrong) and is built
round one thing that is known to break boundary layers. Each shape asks for the same layers on all its
layered walls: 5 layers, ratio 1.3, a first cell capped at a fifth of the wall cell, so the asked stack
is about 1.8 wall cells: larger than one wall cell, which shows the limit of the legacy family (its
stack is split out of the first wall cell).

    SHAPES: {name: function() -> dict}
      surface      (points, triangles, region per triangle, patches [{name, type}]) for geom.write
      mesh         meshDict entries without boundaryLayers / cutCell (run.py adds those)
      layered      the patches that get layers
      wallCell     the cell size at the layered walls (m)
      standoff     patch-name prefix of the walls whose stand-off from the surface is measured
      format       'fms' (default; patch types in the file) or 'stl' (types through renameBoundary)
      about        one line: what the shape tests

    naca_te      3D NACA 0012 slab at 8 degrees with a sharp trailing edge
    tip_gap      a thin blade whose tip sits 0.6 of the asked stack below a wall (the Rotor 37 tip gap)
    slot         two blocks whose facing walls are 0.75 of the asked stack apart, oblique to the grid
    cube_rotated a cube with every face and edge oblique to the grid (convex sharp edges and corners)
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / 'tools' / 'validation'))
sys.path.insert(0, str(REPO / 'tests' / 'robustness'))
import geom              # noqa: E402
import cases as RC       # noqa: E402

N_LAYERS, RATIO, FIRST_SHARE = 5, 1.3, 0.2


def asked_stack(first, n=N_LAYERS, ratio=RATIO):
    return first * (ratio ** n - 1) / (ratio - 1)


def layer_entry(wall_cell):
    return {'nLayers': N_LAYERS, 'thicknessRatio': RATIO, 'maxFirstLayerThickness': float('%.4g' % (FIRST_SHARE * wall_cell))}


def _soup(solids, types):
    """[(patch, [(a, b, c), ...])] -> geom surface (points, triangles, regions, patches); welded on writing."""
    names = [n for n, _ in solids]
    P, T, R = [], [], []
    for r, (_, tris) in enumerate(solids):
        for t in tris:
            T.append([len(P), len(P) + 1, len(P) + 2])
            P.extend(np.asarray(q, float) for q in t)
            R.append(r)
    return (np.array(P), np.array(T, np.int64), np.array(R, np.int64),
            [{'name': n, 'type': types.get(n, 'patch')} for n in names])


def _facing(tri, normal):
    """The triangle turned so that its normal points along `normal`."""
    a, b, c = (np.asarray(q, float) for q in tri)
    return (a, b, c) if np.dot(np.cross(b - a, c - a), normal) >= 0 else (a, c, b)


# ------------------------------------------------------------------ shapes --
def naca_te():
    """NACA 0012, chord 1, at 8 degrees, sharp trailing edge, a slab 0.2 thick (front faces at z = 0 and
    0.2); the domain coarsened from the validation case (-2..4 x -2..2 chords), wall cells c/64, c/128
    round the nose, c/256 round the trailing edge. Upper and lower sides are separate patches, so both
    edges are patch junctions."""
    h = 1.0 / 64
    pts, le = geom.naca4(0.12, 80, 1.0, 8.0)
    names = ['wing_upper'] * le + ['wing_lower'] * (len(pts) - le)
    surf = geom.slab_with_body([-2, -2, 0], [4, 2, 0.2], pts, names)
    te = pts[0]
    mesh = {'maxCellSize': 0.25,
            'localRefinement': {p: {'cellSize': h, 'refinementThickness': 0.03} for p in ('wing_upper', 'wing_lower')},
            # finer round the nose and the trailing edge (as the validation case): there the asked stack is
            # several cells thick
            'objectRefinements': {'nose': {'type': 'box', 'cellSize': h / 2, 'centre': [0.05, 0.03, 0.1],
                                           'lengthX': 0.16, 'lengthY': 0.24, 'lengthZ': 0.4},
                                  'trailingEdge': {'type': 'box', 'cellSize': h / 4, 'centre': [float(te[0]), float(te[1]), 0.1],
                                                   'lengthX': 0.08, 'lengthY': 0.05, 'lengthZ': 0.4}}}
    return dict(surface=surf, mesh=mesh, layered=['wing_upper', 'wing_lower'], wallCell=h, standoff='wing',
                about='3D NACA 0012 slab at 8 deg, sharp trailing edge')


def _rect_minus(lo, hi, hole):
    """Triangles (indices into the returned 2D points, counter-clockwise) of the rectangle lo..hi minus a
    hole (counter-clockwise outline), as geom.slab_with_body does it: the rectangle gets a bridge point
    on its x-max side at the height of the hole's rightmost point."""
    nh = len(hole)
    k = max(range(nh), key=lambda i: hole[i][0])
    yb = hole[k][1]
    rect = [(lo[0], lo[1]), (hi[0], lo[1]), (hi[0], yb), (hi[0], hi[1]), (lo[0], hi[1])]
    pts = rect + [tuple(map(float, q)) for q in hole]
    loop = [0, 1, 2] + [5 + (k - j) % nh for j in range(nh)] + [5 + k, 2, 3, 4]
    return pts, geom._ear_clip(pts, loop)


def tip_gap(tilt=None):
    """A thin blade (NACA 0008 section, chord 1, staggered 10 degrees, sharp trailing edge) standing on the
    hub (z = 0) with its flat tip 0.6 of the asked layer stack below the shroud (z = 0.4). Layers on the
    blade's sides, the hub and the shroud; the tip has none asked (as in the Rotor 37 case, where the
    legacy family made every layer face of the tip zero-height). gapFill asks for 3 cells across the gap
    (as Rotor 37 does).
    This shape does NOT reproduce the Rotor 37 collapse (2026-11-27, legacyEnhanced with cut cells: 1 of
    about 400 tip faces zero-height, PASS; also tried: everything turned 6 degrees about x and 3 about z
    (tilt=(0.1, 0.05)): 0 collapsed, PASS, 71 s; the gap 0.35 of the stack, tilted: 1 tip face collapsed,
    over 3 minutes); the --with-rotor37 row does reproduce it (shroud 31 474 faces zero-height)."""
    h = 0.0125
    stack = asked_stack(FIRST_SHARE * h)
    gap = 0.6 * stack
    H = 0.4
    zt = H - gap
    lo, hi = (-1.0, -0.6), (2.0, 0.6)
    outline, _ = geom.naca4(0.08, 60, 1.0, 10.0)
    outline = [tuple(q) for q in outline]
    nh = len(outline)
    solids = {n: [] for n in ('inlet', 'outlet', 'side', 'hub', 'shroud', 'blade', 'blade_tip')}
    pts2, tris = _rect_minus(lo, hi, outline)
    P0 = [np.array([x, y, 0.0]) for x, y in pts2]
    PH = [np.array([x, y, H]) for x, y in pts2]
    # normals out of the fluid
    for a, b, c in tris:
        solids['hub'].append(_facing((P0[a], P0[b], P0[c]), (0, 0, -1)))
    # the shroud: the same ring round the blade's outline plus the outline itself filled, so that it has
    # points right over the tip (with three large triangles, gapFill found no gap: "no gap between
    # blade_tip and shroud narrower than 0.1")
    for a, b, c in tris:
        solids['shroud'].append(_facing((PH[a], PH[b], PH[c]), (0, 0, 1)))
    for a, b, c in geom._ear_clip(outline, list(range(nh))):
        solids['shroud'].append(_facing(tuple(np.array([outline[i][0], outline[i][1], H]) for i in (a, b, c)), (0, 0, 1)))

    def quad(name, a, b, c, d, n):
        solids[name] += [_facing((a, b, c), n), _facing((a, c, d), n)]
    quad('side', P0[0], P0[1], PH[1], PH[0], (0, -1, 0))
    quad('outlet', P0[1], P0[2], PH[2], PH[1], (1, 0, 0))
    quad('outlet', P0[2], P0[3], PH[3], PH[2], (1, 0, 0))
    quad('side', P0[3], P0[4], PH[4], PH[3], (0, 1, 0))
    quad('inlet', P0[4], P0[0], PH[0], PH[4], (-1, 0, 0))
    B0 = [np.array([x, y, 0.0]) for x, y in outline]
    BT = [np.array([x, y, zt]) for x, y in outline]
    for i in range(nh):
        j = (i + 1) % nh
        e = B0[j] - B0[i]
        into = -np.array([e[1], -e[0], 0.0])                 # the outline is counter-clockwise: (dy, -dx) points out of the blade
        quad('blade', B0[i], B0[j], BT[j], BT[i], into)
    for a, b, c in geom._ear_clip(outline, list(range(nh))):
        solids['blade_tip'].append(_facing((BT[a], BT[b], BT[c]), (0, 0, -1)))
    if tilt:
        # turned about x and z: hub, shroud and tip oblique to the grid (Rotor 37's are curved), so
        # the cut leaves cells of every size against them
        solids = {n: RC.rotate(t, ax=tilt[0], az=tilt[1], about=(0.5, 0.0, 0.2)) for n, t in solids.items()}
    walls = ('hub', 'shroud', 'blade', 'blade_tip')
    surf = _soup(list(solids.items()), {n: 'wall' for n in walls})
    mesh = {'maxCellSize': 0.1,
            'localRefinement': {'blade': {'cellSize': h, 'refinementThickness': 0.02},
                                'blade_tip': {'cellSize': h},
                                'shroud': {'cellSize': 2 * h},
                                'hub': {'cellSize': 4 * h}},
            'gapFill': {'tipGap': {'patches': ['blade_tip', 'shroud'], 'cellsAcrossGap': 3}}}
    # written as STL (as the Rotor 37 surface is): with the same surface as .fms, gapFill found no gap
    # ("no gap between blade_tip and shroud narrower than 0.1", 2026-11-27) and the snapped and offset-layer
    # meshes closed the gap (no blade_tip faces left)
    return dict(surface=surf, mesh=mesh, layered=['blade', 'hub', 'shroud'], wallCell=h, standoff='blade', format='stl',
                gap=gap, about='blade tip %.3g below a wall (0.6 of the asked stack), gapFill 3 cells' % gap)


def slot():
    """A block 0.5 x 0.5 x 0.5 split in two halves by a slot 0.75 of the asked stack wide, turned
    about y and z so that the slot's walls are oblique to the grid."""
    h = 0.025
    gap = 0.75 * asked_stack(FIRST_SHARE * h)
    g = gap / 2
    body = RC.closed_box((-0.25, -0.25, -0.25), (-g, 0.25, 0.25)) + RC.closed_box((g, -0.25, -0.25), (0.25, 0.25, 0.25))
    body = RC.rotate(body, ay=0.1, az=0.15)
    surf = _soup(RC.domain() + [('body', body)], {'body': 'wall'})
    mesh = {'maxCellSize': 0.1, 'localRefinement': {'body': {'cellSize': h, 'refinementThickness': 0.05}}}
    return dict(surface=surf, mesh=mesh, layered=['body'], wallCell=h, standoff='body', gap=gap,
                about='two walls %.3g apart (0.75 of the asked stack), oblique' % gap)


def cube_rotated():
    """The edge-case suite's rotated cube (tests/robustness/cases.py): every face and edge oblique."""
    h = 0.025
    c = RC.cube_rotated()
    surf = _soup(c['solids'], {'body': 'wall'})
    mesh = {'maxCellSize': 0.1, 'localRefinement': {'body': {'cellSize': h, 'refinementThickness': 0.05}}}
    return dict(surface=surf, mesh=mesh, layered=['body'], wallCell=h, standoff='body',
                about='cube with every edge and corner oblique to the grid')


SHAPES = {'naca_te': naca_te, 'tip_gap': tip_gap, 'slot': slot, 'cube_rotated': cube_rotated}
