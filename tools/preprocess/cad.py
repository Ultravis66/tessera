#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""CAD files (STEP, IGES, BREP) as triangulated surfaces, through the optional Gmsh package.

The mesher reads triangles. A CAD file holds exact faces (planes, cylinders, splines, trimmed along curves),
and turning those into triangles that meet without gaps takes a CAD kernel: OpenCascade, used here through
Gmsh's Python module. The module is optional. Without it available() is False, read() raises CadUnavailable
with the one command that installs it, and nothing else in Tessera is affected.

    cad.available()                              -> bool
    cad.read(path, per_circle=48, max_size=0.05) -> names, points (n x 3), triangles (m x 4: three points, patch)

Every CAD face becomes a patch of its own (the name the file gives it, else face_0001, ...), so the sharp
edges and the parts of the model keep their boundaries; neighbouring faces share their edge points.
per_circle: triangles' edges round a full circle on curved faces (finer with a larger number).
max_size: the longest triangle edge, as a share of the model's largest extent.

Command line:  tools/preprocess/cad.py part.step out.stl [--per-circle 48] [--max-size 0.05]
"""
import os
import re
import sys
from pathlib import Path

import numpy as np

CAD_TYPES = ('.step', '.stp', '.iges', '.igs', '.brep')
INSTALL = 'pip install gmsh'
_REPO = Path(__file__).resolve().parents[2]


class CadUnavailable(RuntimeError):
    pass


def _module():
    """Gmsh's Python module: installed as a package, or unpacked under TESSERA_PYDEPS / <repository>/work/pydeps."""
    try:
        import gmsh
        return gmsh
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


def read(path, per_circle=48, max_size=0.05):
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
        gmsh.option.setNumber('Mesh.MeshSizeFromCurvature', max(6, int(per_circle)))
        gmsh.option.setNumber('Mesh.MeshSizeMax', max(1e-6, float(max_size)) * extent)
        gmsh.option.setNumber('Mesh.MeshSizeMin', 1e-5 * extent)
        gmsh.option.setNumber('Mesh.MeshSizeExtendFromBoundary', 1)
        gmsh.option.setNumber('Mesh.Algorithm', 6)
        gmsh.model.mesh.generate(2)
        tags, coords, _ = gmsh.model.mesh.getNodes()
        index = np.full(int(tags.max()) + 1, -1, np.int64)
        index[tags.astype(np.int64)] = np.arange(len(tags))
        P = np.asarray(coords, float).reshape(-1, 3)
        names, used, tris = [], {}, []
        for k, f in enumerate(faces):
            types, _, nodes = gmsh.model.mesh.getElements(2, f)
            t3 = [np.asarray(n, np.int64).reshape(-1, 3) for ty, n in zip(types, nodes) if ty == 2]
            if not t3:
                continue
            name = re.sub(r'[^A-Za-z0-9_.-]+', '_', (gmsh.model.getEntityName(2, f) or '').split('/')[-1]).strip('_')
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
