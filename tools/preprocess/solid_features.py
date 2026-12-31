# SPDX-License-Identifier: GPL-3.0-or-later
"""Local, patch-preserving edits on the preprocessor's triangulated solids."""
import math
import re

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from surface import Model, OpError, _vtk_triangles


def unit(v):
    length = np.linalg.norm(v)
    if not np.isfinite(length) or length == 0:
        raise OpError('the selected geometry has no usable direction')
    return v / length


def patch_name(name):
    if not isinstance(name, str) or not re.fullmatch(r'[A-Za-z0-9_.-]+', name):
        raise OpError('use letters, digits, underscores, hyphens or dots for the patch name')
    return name


def triangulate_face(shell, poly, P, points):
    """Preserve every rim segment, even a collinear one along a densely meshed CAD face."""
    ids = np.asarray(poly, dtype=int)
    if len(ids) == 3:
        return ids.reshape(1, 3)
    q = P[ids] - P[ids[0]]
    normal = np.cross(q, np.roll(q, -1, axis=0)).sum(axis=0)
    # Scale both in-plane dimensions separately. A long edge and a small fillet can
    # differ by orders of magnitude. All triangle-area tests below are dimensionless.
    x = unit(q[np.argmax(np.linalg.norm(q, axis=1))])
    y = unit(np.cross(unit(normal), x))
    uv = np.column_stack((q @ x, q @ y))
    uv /= np.ptp(uv, axis=0)
    edges = np.roll(uv, -1, axis=0) - uv

    def areas_from(point):
        v = point - uv
        return edges[:, 0]*v[:, 1] - edges[:, 1]*v[:, 0]

    eps = 64 * np.finfo(float).eps
    # First try a vertex fan. If some rim vertices are collinear, an interior
    # fan joins all of them without making zero-area triangles.
    for root in (0, len(ids) // 2):
        area = areas_from(uv[root])
        use = (np.arange(len(ids)) != root) & (np.roll(np.arange(len(ids)), -1) != root)
        if np.all(area[use] > eps):
            return np.column_stack((np.full(use.sum(), ids[root]), ids[use], np.roll(ids, -1)[use]))
    if np.all(areas_from(uv.mean(axis=0)) > eps):
        centre = len(points)
        points.append(P[ids[0]] + q.mean(axis=0))
        return np.column_stack((np.full(len(ids), centre), ids, np.roll(ids, -1)))

    # A non-convex section can require a general polygon triangulation.
    local = np.arange(len(ids))
    tri = shell._fill_segments(np.column_stack((uv, np.zeros(len(uv)))), list(zip(local, np.roll(local, -1))))
    if len(tri) != len(ids)-2:
        raise OpError('the clipped face could not be triangulated')
    a, b, c = uv[tri].transpose(1, 0, 2)
    ab, ac = b-a, c-a
    signed = ab[:, 0]*ac[:, 1] - ab[:, 1]*ac[:, 0]
    if np.any(np.abs(signed) <= eps):
        raise OpError('the requested edit produces a collapsed triangle')
    tri[signed < 0] = tri[signed < 0, ::-1]
    return ids[tri]


def clip_edge(shell, planes, name, tol):
    """Clip polygon faces, triangulating once at the end to avoid splitting long slivers repeatedly.

    Each cut through this single exterior edge must make one cap loop. New intersection
    vertices are shared by the two incident faces, including at the ends of the edge.
    """
    points = list(shell.P)
    # Only visit faces that meet at least one clipping plane. Preserve all other triangles.
    affected = np.zeros(len(shell.T), dtype=bool)
    for origin, normal in planes:
        affected |= np.any(((shell.P - origin) @ normal >= -tol)[shell.T], axis=1)
    polys = [(list(map(int, t)), int(r)) for t, r in zip(shell.T[affected], shell.R[affected])]
    original = shell.T[~affected]
    original_regions = shell.R[~affected]
    feature = shell._new_patch(name, 'wall')
    for origin, normal in planes:
        distances = (np.asarray(points) - origin) @ normal
        distances[np.abs(distances) <= tol] = 0
        cutpoints = {}
        clipped = []
        segments = []
        for poly, region in polys:
            d = distances[poly]
            if np.all(d > 0):
                continue
            if np.all(d <= 0):
                result = poly
            else:
                result = []
                for i, a in enumerate(poly):
                    b = poly[(i + 1) % len(poly)]
                    da, db = distances[a], distances[b]
                    if da <= 0:
                        result.append(a)
                    if (da < 0 < db) or (db < 0 < da):
                        key = (min(a, b), max(a, b))
                        if key not in cutpoints:
                            cutpoints[key] = len(points)
                            points.append(points[a] + (da / (da - db)) * (points[b] - points[a]))
                        result.append(cutpoints[key])
            if len(result) < 3:
                continue
            clipped.append((result, region))
            # The cap traverses each new boundary edge in the opposite direction.
            on = [v >= len(distances) or distances[v] == 0 for v in result]
            for i, a in enumerate(result):
                j = (i+1) % len(result)
                if on[i] and on[j]:
                    segments.append((result[j], a))
        # Edges already on the plane can have two surviving neighbours; they are internal.
        boundary = set(segments)
        boundary = {(a, b) for a, b in boundary if (b, a) not in boundary}
        following = dict(boundary)
        if len(following) < 3 or len(following) != len(boundary):
            raise OpError('the requested cut does not form a simple cap at this size')
        loop = [next(iter(following))]
        while (v := following.pop(loop[-1], None)) is not None and v != loop[0]:
            loop.append(v)
        if v != loop[0] or following:
            raise OpError('the cut also reaches another part of this body')
        polys = clipped + [(loop, feature)]

    P = np.asarray(points)
    triangles = [original]
    regions = [original_regions]
    for poly, region in polys:
        tri = triangulate_face(shell, poly, P, points)
        triangles.append(tri)
        regions.append(np.full(len(tri), region, dtype=int))
    shell.P, shell.T, shell.R = np.asarray(points), np.vstack(triangles), np.concatenate(regions)
    shell._drop_unused_points()


def topology(m):
    """Two consistently opposed incident triangles per edge of a closed, oriented shell."""
    if not len(m.T) or any(v for k, v in m.checks().items() if k != 'foldedTriangles') or not np.isfinite(m.P).all():
        raise OpError('the edit needs a closed surface with clean triangles; check Repair')
    directed = m.T[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2)
    edges, inv, _ = m._edges()
    order = np.argsort(inv, kind='stable').reshape(-1, 2)
    if not np.array_equal(directed[order[:, 0]], directed[order[:, 1], ::-1]):
        raise OpError('adjacent faces have inconsistent normals; orient the patches first')
    return edges[order[:, 0]], order // 3


def area_normal(m, region, tol):
    area = m.normals()[region]
    n = unit(area.sum(axis=0))
    points = m.P[np.unique(m.T[region])]
    if np.ptp((points - points[0]) @ n) > tol or np.any(area @ n <= 0):
        raise OpError('choose two planar face patches; split or name the faces first')
    return n


def body_labels(model, faces):
    graph = coo_matrix((np.ones(len(faces), dtype=bool), faces.T), shape=(len(model.T), len(model.T)))
    return connected_components(graph, directed=False)[1]


def unique_region(model, name):
    if sum(p['name'] == name for p in model.patches) > 1:
        raise OpError('multiple regions are called ' + name + '; give the selected region a unique name first')
    return model._patch(name)


def check_nesting(model, labels, target, P, T):
    """A cavity wholly within the removed material never touches the cap. Its enclosing
    shell must still contain it after the edit. The converse applies to a filled recess.
    """
    others = np.flatnonzero(labels != target)
    if not len(others):
        return
    _, first = np.unique(labels[others], return_index=True)
    samples = model.P[model.T[others[first], 0]]
    from vtk import vtkSelectEnclosedPoints

    def inside(points, tris):
        used, inv = np.unique(tris, return_inverse=True)
        v = points[used]
        in_box = ((samples >= v.min(axis=0)) & (samples <= v.max(axis=0))).all(axis=1)
        result = np.zeros(len(samples), dtype=bool)
        if in_box.any():
            shell = _vtk_triangles(v, inv.reshape(-1, 3))
            query = vtkSelectEnclosedPoints()
            query.SetTolerance(1e-10)
            query.Initialize(shell)
            result[in_box] = [query.IsInsideSurface(*pt) for pt in samples[in_box]]
            query.Complete()
        return result

    if not np.array_equal(inside(model.P, model.T[labels == target]), inside(P, T)):
        raise OpError('the edit would detach or enclose a separate shell')


def check_feature_contacts(model, selected, shell, feature, planes):
    """Compare the new facets with other shells that share their bounding box."""
    caps = shell.T[shell.R == feature]
    coords = shell.P[caps]
    tol = np.linalg.norm(np.ptp(coords.reshape(-1, 3), axis=0))*1e-10
    other = model.T[~selected]
    pts = model.P[other]
    lo, hi = coords.min(axis=(0, 1))-tol, coords.max(axis=(0, 1))+tol
    nearby = ((pts.max(axis=1) >= lo) & (pts.min(axis=1) <= hi)).all(axis=1)
    if not nearby.any():
        return
    # Compact point sets keep the intersection check local to the feature.
    used, local = np.unique(other[nearby], return_inverse=True)
    used_cap, cap = np.unique(caps, return_inverse=True)
    points = np.vstack((model.P[used], shell.P[used_cap]))
    cap = cap.reshape(-1, 3) + len(used)
    distances = [np.max(np.abs((coords-origin) @ n), axis=1) for origin, n in planes]
    belongs = np.argmin(distances, axis=0)
    for i, (origin, n) in enumerate(planes):
        if np.any(belongs == i):
            x = unit(np.cross(n, np.eye(3)[np.argmin(np.abs(n))]))
            check_cap_clear(points, local.reshape(-1, 3), cap[belongs == i], origin, np.array([x, np.cross(n, x), n]), tol)


def edge_feature(model, patches, name, size, segments=None):
    if len(patches) != 2 or len(set(patches)) != 2:
        raise OpError('select two different face patches sharing one straight edge')
    size = float(size)
    if not np.isfinite(size) or size <= 0:
        raise OpError('enter a positive, finite feature size in geometry units')
    if segments is not None and (not np.isfinite(segments) or not 2 <= segments <= 32 or int(segments) != segments):
        raise OpError('use 2 to 32 segments across the blend')
    indices = [unique_region(model, p) for p in patches]
    name = patch_name(name)
    if any(p['name'] == name for p in model.patches):
        raise OpError('give the new feature its own patch name')
    edges, faces = topology(model)
    shared = np.all(np.sort(model.R[faces], axis=1) == sorted(indices), axis=1)
    seam = edges[shared]
    if not len(seam):
        raise OpError('the two patches have no common edge')
    vertices, degree = np.unique(seam, return_counts=True)
    ends = vertices[degree == 1]
    if len(ends) != 2 or np.any(degree > 2):
        raise OpError('select patches sharing one open, straight edge')
    a, b = model.P[ends]
    axis = unit(b - a)
    length = np.linalg.norm(b - a)
    tol = length * 1e-8
    if np.max(np.linalg.norm(np.cross(model.P[vertices] - a, axis), axis=1)) > tol or abs(
            np.linalg.norm(model.P[seam[:, 1]] - model.P[seam[:, 0]], axis=1).sum() - length) > tol:
        raise OpError('this tool needs a single straight shared edge')

    labels = body_labels(model, faces)
    target = labels[faces[shared][0, 0]]
    selected = labels == target
    if not np.all(selected[faces[shared]]):
        raise OpError('the selected edges belong to separate bodies')
    region_ids, regions = np.unique(model.R[selected], return_inverse=True)
    shell = Model(model.P, model.T[selected], regions, [model.patches[i] for i in region_ids])
    shell._drop_unused_points()
    q = shell.P[shell.T] - a
    inward = np.einsum('ij,ij->i', q[:, 0], np.cross(q[:, 1], q[:, 2])).sum() < 0
    if inward:
        shell.T = shell.T[:, ::-1]
    normals = [area_normal(shell, shell.R == shell._patch(p), tol) for p in patches]
    n1, n2 = [unit(n - (n @ axis)*axis) for n in normals]
    theta = math.acos(np.clip(n1 @ n2, -1, 1))
    if min(theta, math.pi-theta) < 1e-4:
        raise OpError('the selected faces do not form a usable corner')
    # Inspect the faces incident on the seam itself. A distant boss may legitimately
    # extend above either supporting plane. The footprint check below protects it.
    incident = np.unique(faces[shared])
    for i, n in enumerate((n1, n2)):
        other = incident[model.R[incident] == indices[1-i]]
        if np.max((model.P[model.T[other]] - a) @ n) > tol:
            raise OpError('this edit requires an exterior convex edge')
    mid = unit(n1 + n2)
    if segments is None:
        planes = [(a - mid * size * math.sin(theta/2), mid)]
        reach = size
    else:
        centre = a - mid * size / math.cos(theta/2)
        tangent = unit(n2 - n1 * math.cos(theta))
        planes = []
        for i in range(int(segments)):
            angle = (i + .5) * theta / segments
            n = n1 * math.cos(angle) + tangent * math.sin(angle)
            planes.append((centre + size * math.cos(theta/(2*segments)) * n, n))
        reach = size * math.tan(theta/2)
    relative = shell.P - a
    nearest = a + np.outer(np.clip(relative @ axis, 0, length), axis)
    for origin, normal in planes:
        outside = (shell.P - origin) @ normal > tol
        if np.any(np.linalg.norm(shell.P[outside] - nearest[outside], axis=1) > reach + tol):
            raise OpError('the requested cut reaches beyond the selected edge')
    # Clipping precision is set by coordinate roundoff and feature size, not by a
    # fraction of the edge length. A fine round on a long edge must retain each facet.
    clip_tol = max(16*np.finfo(float).eps * np.max(np.abs(shell.P)), size*1e-12)
    clip_edge(shell, planes, name, clip_tol)
    topology(shell)
    if len(np.unique(shell.R)) != len(region_ids)+1:
        raise OpError('the feature removes an entire patch or cannot be formed at this size')
    if inward:
        shell.T = shell.T[:, ::-1]
    if not selected.all():
        check_feature_contacts(model, selected, shell, len(region_ids), planes)
        check_nesting(model, labels, target, shell.P, shell.T)
    # Reuse the original numeric patch IDs. Imported names may contain punctuation,
    # and an untouched STL region can even have a duplicate name.
    ids = np.r_[region_ids, model._new_patch(name, 'wall')]
    model.T = np.vstack([model.T[~selected], shell.T + len(model.P)])
    model.R = np.r_[model.R[~selected], np.asarray(ids)[shell.R]]
    model.P = np.vstack([model.P, shell.P])
    model._drop_unused_points()
    return ('blend' if segments else 'chamfer') + ' on ' + ' / '.join(patches) + ' created patch ' + name


def check_cap_clear(points, triangles, cap, centre, axes, tol):
    """Reject a cap that crosses an existing face, or covers a face already in its plane."""
    xyz = (points - centre) @ axes.T
    xy, height = xyz[:, :2], xyz[:, 2]
    rim_pts = xy[np.unique(cap)]
    d = height[triangles]
    near_plane = (d.min(axis=1) <= tol) & (d.max(axis=1) >= -tol)
    triangles = triangles[near_plane]
    pts = xy[triangles]
    lo, hi = pts.min(axis=1), pts.max(axis=1)
    nearby = ((hi >= rim_pts.min(axis=0)-tol) & (lo <= rim_pts.max(axis=0)+tol)).all(axis=1)
    triangles, lo, hi = triangles[nearby], lo[nearby], hi[nearby]
    for face in cap:
        q = xy[face]
        box = ((hi >= q.min(axis=0)-tol) & (lo <= q.max(axis=0)+tol)).all(axis=1)
        edges = np.roll(q, -1, axis=0) - q
        normals = np.column_stack((-edges[:, 1], edges[:, 0]))
        normals /= np.linalg.norm(normals, axis=1)[:, None]
        if normals[0] @ (q[2]-q[0]) < 0:
            normals *= -1
        for other in triangles[box]:
            offsets = height[other]
            offsets = np.where(np.abs(offsets) <= tol, 0, offsets)
            t = xy[other]
            if not np.any(offsets):
                # Positive overlap of the projected interiors on every separating axis.
                te = np.roll(t, -1, axis=0) - t
                tn = np.column_stack((-te[:, 1], te[:, 0]))
                tn /= np.linalg.norm(tn, axis=1)[:, None]
                directions = np.vstack((normals, tn))
                a, b = q @ directions.T, t @ directions.T
                if np.all(np.minimum(a.max(0), b.max(0)) - np.maximum(a.min(0), b.min(0)) > tol):
                    raise OpError('the replacement face would overlap a retained face')
                continue
            # Find the retained triangle's intersection with the repair plane.
            points = list(t[offsets == 0])
            for i in range(3):
                j = (i+1) % 3
                if offsets[i]*offsets[j] < 0:
                    points.append(t[i] + offsets[i]/(offsets[i]-offsets[j]) * (t[j]-t[i]))
            if not points:
                continue
            a, b = points[0], points[-1]
            interval_lo, interval_hi = 0., 1.
            for n, origin in zip(normals, q):
                start, end = (a-origin) @ n, (b-origin) @ n
                if start < -tol and end < -tol:
                    break
                if (start < -tol) != (end < -tol):
                    u = (-tol-start)/(end-start)
                    if start < -tol:
                        interval_lo = max(interval_lo, u)
                    else:
                        interval_hi = min(interval_hi, u)
            else:
                if interval_lo > interval_hi:
                    continue
                # Contact along a shared rim edge or at its vertex is required.
                # Test true contact, avoiding tolerance-wide slivers beside a vertex.
                contacts = [a+u*(b-a) for u in (interval_lo, interval_hi)]
                shared = xy[np.intersect1d(face, other)]
                if len(shared) == 2 and np.all(offsets[np.isin(other, face)] == 0):
                    continue
                if len(shared) and all(np.linalg.norm(pt-shared, axis=1).min() <= 20*tol for pt in contacts):
                    continue
                raise OpError('the replacement face would intersect another part of the surface')



def triangulate_rim(model, directed, centre):
    """Use rim winding to distinguish the outer contour from any holes."""
    vertices, inv = np.unique(directed, return_inverse=True)
    segments = inv.reshape(-1, 2)
    pts = model.P[vertices] - centre
    start, end = pts[segments[:, 0]], pts[segments[:, 1]]
    normal = unit(np.cross(start, end).sum(axis=0))
    span = end - start
    x = unit(span[np.argmax(np.linalg.norm(span, axis=1))])
    uv = np.column_stack((pts @ x, pts @ unit(np.cross(normal, x))))
    uv /= np.ptp(uv, axis=0)
    # Project only for triangulation. Rounding at floating-point precision keeps a
    # rotated straight side straight in VTK. The output retains the original vertices.
    uv = uv.round(14)
    P = np.column_stack((uv, np.zeros(len(uv))))
    expected = np.cross(P[segments[:, 0]], P[segments[:, 1]]).sum(axis=0)[2]
    for oriented in (True, False):
        try:
            tri = model._fill_segments(P, segments, [0, 0, 1], oriented=oriented)
        except OpError:
            continue
        q = P[tri]
        signed = np.cross(q[:, 1]-q[:, 0], q[:, 2]-q[:, 0])[:, 2]
        if len(tri) and np.all(np.abs(signed) > 1e-16) and np.isclose(np.abs(signed).sum(), expected, rtol=1e-10, atol=0):
            tri[signed < 0] = tri[signed < 0, ::-1]
            return vertices[tri]
    raise OpError('the planar rim could not be filled without holes or overlapping faces')


def rim_loops(directed):
    """The closed loops of a rim, each as its points in the direction the new faces run along it."""
    nxt = {int(a): int(b) for a, b in directed}
    if len(nxt) != len(directed):
        raise OpError('the selection does not have a closed, unbranched rim')
    loops = []
    while nxt:
        start = cur = next(iter(nxt))
        loop = []
        while cur in nxt:
            loop.append(cur)
            cur = nxt.pop(cur)
        if cur != start:
            raise OpError('the selection does not have a closed, unbranched rim')
        loops.append(np.array(loop))
    return loops


def band_between(P, a, b):
    """Triangles of a band between two closed loops of points. Loop a runs the way the band's faces run along it,
    loop b the same way round (against the band's faces). The band starts at the closest pair of points and takes
    its next point from the loop that is behind along its length, so loops of different point counts go together."""
    pa, pb = P[a], P[b]
    d = np.linalg.norm(pa[:, None, :] - pb[None, :, :], axis=2)
    i0, j0 = np.unravel_index(np.argmin(d), d.shape)
    a, b = np.roll(a, -i0), np.roll(b, -j0)

    def along(loop):
        q = P[np.r_[loop, loop[0]]]
        t = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]
        if t[-1] <= 0:
            raise OpError('a rim of the selection has no length')
        return t / t[-1]

    ta, tb = along(a), along(b)
    na, nb = len(a), len(b)
    i = j = 0
    tri = []
    while i < na or j < nb:
        if j == nb or (i < na and ta[i+1] <= tb[j+1]):
            tri.append((a[i], a[(i+1) % na], b[j % nb]))
            i += 1
        else:
            tri.append((b[(j+1) % nb], b[j], a[i % na]))
            j += 1
    return np.array(tri)


def segments_cross(P, segments, triangles, chunk=2000000):
    """True if one of the segments passes through the inside of one of the triangles (pairs that share a point
    are left out: they meet there)."""
    if not len(segments) or not len(triangles):
        return False
    v0, v1, v2 = (P[triangles[:, k]] for k in range(3))
    e1, e2 = v1 - v0, v2 - v0
    eps = 1e-9
    step = max(1, chunk // len(triangles))
    for k in range(0, len(segments), step):
        seg = segments[k:k+step]
        o = P[seg[:, 0]][:, None, :]
        dirs = (P[seg[:, 1]] - P[seg[:, 0]])[:, None, :]
        h = np.cross(dirs, e2[None])
        det = np.einsum('tk,stk->st', e1, h)
        ok = np.abs(det) > 1e-300
        f = np.where(ok, 1.0/np.where(ok, det, 1.0), 0.0)
        sv = o - v0[None]
        u = f*np.einsum('stk,stk->st', sv, h)
        q = np.cross(sv, e1[None])
        v = f*np.einsum('stk,stk->st', np.broadcast_to(dirs, q.shape), q)
        t = f*np.einsum('tk,stk->st', e2, q)
        hit = ok & (u > eps) & (v > eps) & (u + v < 1 - eps) & (t > eps) & (t < 1 - eps)
        if hit.any():
            shared = (seg[:, :, None, None] == triangles[None, None, :, :]).any(axis=(1, 3))
            if (hit & ~shared).any():
                return True
    return False


def edges_of(triangles):
    e = np.sort(triangles[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1)
    return np.unique(e, axis=0)


def bridge_rims(model, directed, sel, kept):
    """A band of faces between the two rims a removed feature leaves in two different planes: a gap between two
    parts of a shaft, a groove round a body. (One flat face cannot close those.)"""
    loops = rim_loops(directed)
    if len(loops) != 2:
        raise OpError('the feature rim must lie in one plane to heal it with one face, or be two closed loops '
                      'to join them with a band (this selection has %d loops out of one plane)' % len(loops))
    new = band_between(model.P, loops[0], loops[1][::-1])
    q = model.P[new]
    normals = np.cross(q[:, 1]-q[:, 0], q[:, 2]-q[:, 0])
    size = np.linalg.norm(np.ptp(model.P[np.unique(directed)], axis=0))
    if np.any(np.linalg.norm(normals, axis=1) <= 1e-14*size*size):
        raise OpError('the band between the two rims would have faces without area')
    # the band does not fold back onto the faces it meets along the rims
    retained = model.T[np.unique(kept)]
    r = model.P[retained]
    rn = np.cross(r[:, 1]-r[:, 0], r[:, 2]-r[:, 0])
    of_edge = {}
    for t, n in zip(retained, rn):
        for i in range(3):
            of_edge[int(t[i]), int(t[(i+1) % 3])] = n
    for t, n in zip(new, normals):
        for i in range(3):
            m = of_edge.get((int(t[(i+1) % 3]), int(t[i])))
            if m is not None and (n @ m) < -(1 - 1e-9)*np.linalg.norm(n)*np.linalg.norm(m):
                raise OpError('the band between the two rims would fold back onto a retained face')
    # nor passes through a retained face, or through itself
    other = model.T[~sel]
    pts = model.P[other]
    lo, hi = q.min(axis=(0, 1)), q.max(axis=(0, 1))
    pad = 1e-9*size
    other = other[((pts.max(axis=1) >= lo - pad) & (pts.min(axis=1) <= hi + pad)).all(axis=1)]
    if segments_cross(model.P, edges_of(new), other) or segments_cross(model.P, edges_of(other), new):
        raise OpError('the band between the two rims would intersect another part of the surface')
    if segments_cross(model.P, edges_of(new), new):
        raise OpError('the band between the two rims would cross itself')
    return new


def remove_and_heal(model, patches, name=None):
    """Replace the selected connected feature by a cap fitted to its planar rim, or, where it leaves two rims
    out of one plane, by a band of faces between the two."""
    edges, faces = topology(model)
    for patch in patches or []:
        unique_region(model, patch)
    sel, _ = model._selection(patches, 'feature to remove')
    rim = sel[faces[:, 0]] != sel[faces[:, 1]]
    if not np.any(rim):
        raise OpError('selection needs a boundary shared with the faces being kept')
    cut = edges[rim]
    vertices, counts = np.unique(cut, return_counts=True)
    if np.any(counts != 2):
        raise OpError('the selection does not have a closed, unbranched rim')
    inside = sel[faces].all(axis=1)
    graph = coo_matrix((np.ones(inside.sum()), faces[inside].T), shape=(len(sel), len(sel))).tocsr()
    if connected_components(graph[sel][:, sel], directed=False)[0] != 1:
        raise OpError('remove one connected feature at a time')
    pts = model.P[vertices]
    centre = pts.mean(axis=0)
    _, s, axes = np.linalg.svd(pts-centre, full_matrices=False)
    tol = np.linalg.norm(np.ptp(pts, axis=0)) * 1e-8
    if s[1] <= tol:
        raise OpError('the feature rim must be planar to heal it with one face')
    planar = np.max(np.abs((pts-centre) @ axes[-1])) <= tol
    kept = np.where(sel[faces[rim, 0]], faces[rim, 1], faces[rim, 0])
    # Wind the cap against the retained triangles on each rim edge.
    side = {}
    for t in model.T[np.unique(kept)]:
        for i in range(3):
            a, b = int(t[i]), int(t[(i+1)%3])
            side[min(a,b), max(a,b)] = (b,a)
    directed = np.array([side[tuple(e)] for e in cut])
    if planar:
        new = triangulate_rim(model, directed, centre)
        check_cap_clear(model.P, model.T[~sel], new, centre, axes, tol)
    else:
        new = bridge_rims(model, directed, sel, kept)
    labels = body_labels(model, faces)
    target = labels[np.flatnonzero(sel)[0]]
    if np.any(labels != target):
        check_nesting(model, labels, target, model.P, np.vstack([model.T[(labels == target) & ~sel], new]))
    candidate = Model(model.P, np.vstack([model.T[~sel], new]),
                      np.r_[model.R[~sel], np.zeros(len(new), dtype=int)], model.patches)
    if not name:
        lengths = np.linalg.norm(model.P[cut[:, 0]] - model.P[cut[:, 1]], axis=1)
        idx = np.bincount(model.R[kept], weights=lengths).argmax()
        name = model.patches[idx]['name']
    elif any(p['name'] == name for p in model.patches):
        idx = unique_region(model, name)
    else:
        idx = candidate._new_patch(patch_name(name), 'wall')
    candidate.R[-len(new):] = idx
    candidate._drop_unused_points()
    candidate._drop_empty_patches()
    topology(candidate)
    model.P, model.T, model.R, model.patches = candidate.P, candidate.T, candidate.R, candidate.patches
    return 'remove and heal ' + ', '.join(patches) + (' into patch ' if planar else ', its two rims joined by a band in patch ') + name
