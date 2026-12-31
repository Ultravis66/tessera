#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""CAD files (STEP, IGES, BREP) as triangulated surfaces, through the optional Gmsh package.

The mesher reads triangles. A CAD file holds exact faces (planes, cylinders, splines, trimmed along curves),
and turning those into triangles that meet without gaps takes a CAD kernel: OpenCascade, used here through
Gmsh's Python module. The module is optional. Without it available() is False, read() raises CadUnavailable
with the one command that installs it, and nothing else in Tessera is affected.

    cad.available()                              -> bool
    cad.read(path, per_circle=48, max_size=0.05, report=None)
                                                 -> names, points (n x 3), triangles (m x 4: three points, patch)

Every CAD face becomes a patch of its own (the name the file gives it, else face_0001, ...), so the sharp
edges and the parts of the model keep their boundaries; neighbouring faces share their edge points.

A file with several bodies that touch (an assembly: a chip, its cold plate, the water) is imprinted first: where two
bodies touch they get one face in common, cut to the shape of the contact. That face is a patch A_to_B; the rest of a
body's skin is the patch A_outer (faces the file has names for keep them). The parts are then found from the surface
(tools/parts/volumes.py).
per_circle: triangles' edges round a full circle on curved faces (finer with a larger number).
max_size: the longest triangle edge, as a share of the model's largest extent.

A part with a thin rounded edge (a propeller or turbine blade, whose edge may have a radius of a hundred-
thousandth of the model) asks for triangles so small that even-sided ones never finish. Such a model gets
OpenCascade's own triangulation instead, long triangles along the edge and short ones across it, which stays
within TOLERANCE of the exact faces (max_size has no effect there). On faces narrower than that tolerance it
lays triangles over one another; these folds are taken out again (folds.repair, the surface moves by no more than
twice the tolerance). A dict given as report receives what was done: folds before and after, the moves made, the
largest change, and the names of faces narrower than the tolerance that were left with no triangle.

Command line:  tools/preprocess/cad.py part.step out.stl [--per-circle 48] [--max-size 0.05]
"""
import os
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import folds  # noqa: E402

CAD_TYPES = ('.step', '.stp', '.iges', '.igs', '.brep')
INSTALL = 'pip install gmsh'
SMALL = 2e-5        # triangles smaller than this share of the model: triangulate by tolerance
SHARED_MIN = 1e-3   # bodies that touch: no triangle edge asked for below this share of the model
TOLERANCE = 2e-5    # how far such triangles may lie off the exact face, as a share of the model
SLIVER = 1e-4       # a face narrower than this share of the model, made by joining bodies: their edges were meant to be one
JOIN = (1e-7, 3e-5, 1e-4, 3e-4)      # what is taken as touching when bodies are joined, as a share of the model: the first that leaves no such face
_REPO = Path(__file__).resolve().parents[2]


class CadUnavailable(RuntimeError):
    pass


def _module():
    """Gmsh's Python module: installed as a package, or unpacked under TESSERA_PYDEPS / <repository>/work/pydeps."""
    try:
        import gmsh
        if hasattr(gmsh, 'initialize'):
            return gmsh
        del sys.modules['gmsh']                  # only a folder of that name on the path
    except Exception:
        pass
    for root in (os.environ.get('TESSERA_PYDEPS'), str(_REPO / 'work' / 'pydeps')):
        if root and (Path(root) / 'gmsh' / 'gmsh.py').is_file():
            sys.path.insert(0, str(Path(root) / 'gmsh'))
            try:
                import gmsh
                return gmsh
            except Exception:
                sys.path.pop(0)
    return None


def available():
    return _module() is not None


def unavailable_message():
    return ('STEP, IGES and BREP files need the optional CAD import (Gmsh, free). Install it with:  %s  '
            'and try again. STL, OBJ, FMS and VTK files open without it.' % INSTALL)


def _smallest_radius(gmsh, faces, n=25):
    """The smallest radius of curvature met on a grid of n x n points of every face."""
    r = np.inf
    for f in faces:
        try:
            lo, hi = gmsh.model.getParametrizationBounds(2, f)
            u, v = np.meshgrid(np.linspace(lo[0], hi[0], n), np.linspace(lo[1], hi[1], n), indexing='ij')
            uv = np.column_stack([u.ravel(), v.ravel()])
            k = np.abs(gmsh.model.getCurvature(2, f, uv.ravel()))
        except Exception:
            continue
        k = k[np.isfinite(k)]
        if len(k) and k.max() > 0:
            r = min(r, 1.0/k.max())
    return r


def _close_shared_edges(P, T, tol):
    """Where one face has points on a shared edge that its neighbour has not, the neighbour's triangles are cut at
    those points. P: points, T: triangles (three points, patch). Returns T; what is open for another reason stays."""
    for _ in range(20):
        e = np.vstack([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
        key = np.sort(e, 1)
        _, inv, count = np.unique(key, axis=0, return_inverse=True, return_counts=True)
        is_open = np.flatnonzero(count[inv.ravel()] == 1)
        if not len(is_open):
            break
        near = {}                                # open edges meeting at a point
        for i in is_open:
            for q in e[i]:
                near.setdefault(int(q), []).append(int(i))
        cut, new = set(), []
        for i in is_open:
            row = int(i % len(T))
            if row in cut:
                continue
            a, b = (int(q) for q in e[i])
            d = P[b] - P[a]
            length = float(np.dot(d, d))**0.5
            if not length > 0:
                continue
            # the open points reached from either end over open edges, that lie on this edge between its ends
            best, seen, front = None, {a, b}, [a, b]
            for _step in range(6):
                ahead = []
                for q in front:
                    for j in near.get(q, ()):
                        if j == i:
                            continue
                        for c in (int(x) for x in e[j]):
                            if c in seen:
                                continue
                            seen.add(c)
                            s = float(np.dot(P[c] - P[a], d))/length
                            off = float(np.linalg.norm(P[c] - P[a] - d*(s/length)))
                            if 0 < s < length and off <= tol:
                                ahead.append(c)
                                if best is None or off < best[0]:
                                    best = (off, c)
                front = ahead
            if best is None:
                continue
            c = best[1]
            o = int(T[row][[2, 0, 1][int(i // len(T))]])
            if c == o:
                continue
            cut.add(row)
            new += [[a, c, o, T[row, 3]], [c, b, o, T[row, 3]]]
        if not cut:
            break
        T = np.vstack([np.delete(T, sorted(cut), 0), np.asarray(new, np.int64)])
    return T


def _label(gmsh, dim, tag):
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', (gmsh.model.getEntityName(dim, tag) or '').split('/')[-1]).strip('_')


def _slivers(gmsh, width):
    """How many faces are narrower than this on average."""
    n = 0
    for d, f in gmsh.model.getEntities(2):
        around = sum(gmsh.model.occ.getMass(1, e) for _, e in gmsh.model.getBoundary([(d, f)], oriented=False))
        n += 2*gmsh.model.occ.getMass(2, f) < width*around
    return n


def _joined(gmsh, extent, again):
    """_imprint, with the smallest tolerance that leaves no slivers. Curved edges of two bodies that were drawn as one often
    differ by a few millionths of the model (one an arc, the other a spline): taken as they are, they leave crescents some
    thousand times longer than wide, on which the triangulation does not end. again() reads the file anew."""
    volumes = lambda: sorted(gmsh.model.occ.getMass(3, v) for _, v in gmsh.model.getEntities(3))      # noqa: E731
    own, bodies = _slivers(gmsh, SLIVER*extent), volumes()
    for tolerance in JOIN:
        if tolerance != JOIN[0]:
            again()
        out = _imprint(gmsh, extent, tolerance)
        clean = _slivers(gmsh, SLIVER*extent) <= own
        if tolerance == JOIN[0] and (out is None or clean):
            return out, tolerance
        now = volumes()                          # (every body has to come out whole)
        if out and clean and len(now) == len(bodies) and all(abs(a - b) <= 1e-3*b for a, b in zip(now, bodies)):
            return out, tolerance
    again()
    return _imprint(gmsh, extent, JOIN[0]), JOIN[0]


def _imprint(gmsh, extent, tolerance=JOIN[0]):
    """Bodies that touch get one face in common. Returns {face: patch name} and the names of the bodies, or None when the
    file has one body or none of them touch."""
    solids = gmsh.model.getEntities(3)
    if len(solids) < 2:
        return None
    names = []
    for k, (d, t) in enumerate(solids):
        n = _label(gmsh, d, t).replace('_to_', '-to-')
        if not n or n.startswith(('Open_CASCADE', 'NONE', 'Unnamed')):       # (what writers put when a body has no name)
            n = 'body%d' % (k + 1)
        names.append(n if n not in names else '%s_%d' % (n, k + 1))
    whole = {n for n in (_label(gmsh, 3, t) for _, t in solids) if n}
    known = []                                   # faces the file has a name for (other than their body's): found again by place and area
    for _, f in gmsh.model.getEntities(2):
        n = _label(gmsh, 2, f)
        if n and n not in whole:
            known.append((np.array(gmsh.model.occ.getCenterOfMass(2, f)), gmsh.model.occ.getMass(2, f), n))
    before = len(gmsh.model.getEntities(2))
    # (contacts in a CAD file are as exact as its writer: at first a ten-millionth of the model is taken as touching)
    gmsh.option.setNumber('Geometry.ToleranceBoolean', tolerance*extent)
    try:
        _, came = gmsh.model.occ.fragment(solids[:1], solids[1:])
    finally:
        gmsh.option.setNumber('Geometry.ToleranceBoolean', 0)
    gmsh.model.occ.synchronize()
    body, overlap = {}, set()                    # volume -> body; a volume two bodies claim goes to the first
    for k, pieces in enumerate(came):
        for d, t in pieces:
            if d == 3:
                if t in body:
                    overlap.add((names[body[t]], names[k]))
                else:
                    body[t] = k
    on = {}
    for t, k in body.items():
        for _, f in gmsh.model.getBoundary([(3, t)], oriented=False):
            on.setdefault(f, []).append(k)
    if not any(len(set(ks)) > 1 for ks in on.values()):
        return None if len(on) == before else ({f: None for f in on}, names, overlap)
    out = {}
    for f, ks in on.items():
        ks = sorted(ks)
        if len(ks) > 1 and ks[0] == ks[-1]:
            continue                             # inside one body (a piece an overlap cut off)
        if len(ks) > 1:
            out[f] = '%s_to_%s' % (names[ks[0]], names[ks[-1]])
            continue
        out[f] = names[ks[0]] + '_outer'
        if known:
            c, a = np.array(gmsh.model.occ.getCenterOfMass(2, f)), gmsh.model.occ.getMass(2, f)
            for c0, a0, n in known:
                if abs(a - a0) <= 1e-6*a0 and np.linalg.norm(c - c0) <= 1e-6*extent:
                    out[f] = n
                    break
    return out, names, overlap


def read(path, per_circle=48, max_size=0.05, report=None, bodies=True):
    gmsh = _module()
    if gmsh is None:
        raise CadUnavailable(unavailable_message())
    path = Path(path)
    if path.suffix.lower() not in CAD_TYPES:
        raise ValueError('not a CAD file: %s' % path.name)
    started = not gmsh.isInitialized()
    if started:
        gmsh.initialize(interruptible=False)       # no signal handler: the GUI's server reads files off its main thread
    try:
        gmsh.option.setNumber('General.Terminal', 0)
        gmsh.option.setNumber('General.Verbosity', 1)
        gmsh.option.setNumber('Geometry.OCCImportLabels', 1)
        gmsh.model.add('cad_import')
        try:
            gmsh.model.occ.importShapes(str(path))
        except Exception as e:
            raise ValueError('could not read %s as a CAD file: %s' % (path.name, e))
        gmsh.model.occ.synchronize()
        if path.suffix.lower() in ('.iges', '.igs'):
            # IGES holds faces one by one, with no word on which share an edge: neighbouring faces would be
            # triangulated each for itself and the surface come out open along every edge. They are sewn
            # together first, within a ten-thousandth of the model's size (the default tolerance, 1e-8, left
            # 192 open edges on a bracket of ten faces), and made a solid where they close.
            b = gmsh.model.getBoundingBox(-1, -1)
            size = max(b[3] - b[0], b[4] - b[1], b[5] - b[2])
            if size > 0:
                try:
                    gmsh.model.occ.healShapes([], 1e-4 * size, True, True, True, True, True)
                except Exception:
                    pass
        gmsh.model.occ.synchronize()
        faces = [t for d, t in gmsh.model.getEntities(2)]
        if not faces:
            raise ValueError('%s holds no faces' % path.name)
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(-1, -1)
        extent = max(x1 - x0, y1 - y0, z1 - z0)
        if not extent > 0:
            raise ValueError('%s has no extent' % path.name)
        def again():
            gmsh.model.remove()
            gmsh.model.add('cad_import')
            gmsh.model.occ.importShapes(str(path))
            gmsh.model.occ.synchronize()
        # (faces sewn together above are not sewn a second time: such files are joined once, as they are)
        sewn = path.suffix.lower() in ('.iges', '.igs')
        imprinted, taken = (_imprint(gmsh, extent), JOIN[0]) if bodies and sewn else _joined(gmsh, extent, again) if bodies else (None, 0.0)
        if imprinted:
            given, body_names, overlap = imprinted
            faces = [f for f in sorted(given)]
            if report is not None:
                report.update(bodies=body_names, overlap=sorted(overlap), touching=taken*extent)
        circle = max(6, int(per_circle))
        by_tolerance = 2*np.pi*_smallest_radius(gmsh, faces)/circle < SMALL*extent
        tol = TOLERANCE*extent
        gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', circle)
        gmsh.option.setNumber('Mesh.MeshSizeMax', max(1e-6, float(max_size)) * extent)
        gmsh.option.setNumber('Mesh.MeshSizeMin', 1e-5 * extent)
        gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 1)
        gmsh.option.setNumber('Mesh.Algorithm', 6)
        if by_tolerance and imprinted:
            # bodies that share faces have to stay closed to the last edge: even-sided triangles do, and with a lower limit
            # to their size they also finish; a radius below that limit is cut off flat, by less than the radius
            try:
                gmsh.option.setNumber('Mesh.MeshSizeMin', SHARED_MIN*extent)
                gmsh.model.mesh.generate(2)
                by_tolerance = any(not len(gmsh.model.mesh.getElements(2, f)[1]) for f in faces)
            except Exception:
                pass
            if by_tolerance:
                gmsh.model.mesh.clear()
        elif not by_tolerance:
            gmsh.model.mesh.generate(2)
        if by_tolerance:
            gmsh.option.setNumber('Mesh.StlLinearDeflection', tol)
            gmsh.option.setNumber('Mesh.StlLinearDeflectionRelative', 0)
            gmsh.option.setNumber('Mesh.StlAngularDeflection', 2*np.pi/circle)
            gmsh.model.mesh.importStl()
        tags, coords, _ = gmsh.model.mesh.getNodes()
        index = np.full(int(tags.max()) + 1, -1, np.int64)
        index[tags.astype(np.int64)] = np.arange(len(tags))
        P = np.asarray(coords, float).reshape(-1, 3)
        names, used, tris = [], {}, []
        # one name on every face is the name of the body, which says nothing about the faces
        whole = len(faces) > 1 and len({gmsh.model.getEntityName(2, f) for f in faces}) == 1
        for k, f in enumerate(faces):
            types, _, nodes = gmsh.model.mesh.getElements(2, f)
            t3 = [np.asarray(n, np.int64).reshape(-1, 3) for ty, n in zip(types, nodes) if ty == 2]
            if not t3:
                continue
            name = (given[f] or '') if imprinted else '' if whole else _label(gmsh, 2, f)
            if not name:
                name = 'face_%04d' % (k + 1)
            if name in used:                     # the same name on several faces: one patch
                r = used[name]
            else:
                r = used[name] = len(names)
                names.append(name)
            t = index[np.vstack(t3)]
            tris.append(np.column_stack([t, np.full(len(t), r)]))
        if not tris:
            raise ValueError('%s gave no triangles' % path.name)
        T = np.vstack(tris)
        gmsh.model.remove()
        if by_tolerance:                         # every face came with its own copy of the edge points
            _, first, same = np.unique(np.round(P/(1e-9*extent)), axis=0, return_index=True, return_inverse=True)
            P = P[first]
            T = np.column_stack([same.ravel()[T[:, :3]], T[:, 3]])
            T = T[(T[:, 0] != T[:, 1]) & (T[:, 1] != T[:, 2]) & (T[:, 0] != T[:, 2])]
            T = _close_shared_edges(P, T, 10*tol)
            # the triangulator folds triangles over one another on faces narrower than its tolerance (the
            # thin rounded edges), and the closing adds a few: taken out again, within twice the tolerance
            P, T, folded = folds.repair(P, T, tol)
            if report is not None:
                report.update(folded, names=[names[i] for i in folded['vanished']])
        return names, P, T
    finally:
        if started:
            gmsh.finalize()


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('cad'); ap.add_argument('out')
    ap.add_argument('--per-circle', type=int, default=48); ap.add_argument('--max-size', type=float, default=0.05)
    a = ap.parse_args()
    try:
        names, P, T = read(a.cad, a.per_circle, a.max_size)
    except CadUnavailable as e:
        sys.exit(str(e))
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from surface import Model, guess_type
    m = Model(P, T[:, :3], T[:, 3], [{'name': n, 'type': guess_type(n)} for n in names], a.cad)
    m._drop_unused_points()
    m.save(a.out)
    print('%s: %d faces as patches, %d triangles -> %s' % (Path(a.cad).name, len(names), len(T), a.out))


if __name__ == '__main__':
    main()
