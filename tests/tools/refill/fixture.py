# SPDX-License-Identifier: GPL-3.0-or-later
"""Small polyMesh inputs with known bad faces and fixed shells."""
from pathlib import Path
import sys


def write(name, kind, entries):
    path = Path("constant/polyMesh") / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        f"FoamFile\n{{\n version 2.0;\n format ascii;\n class {kind};\n object {name};\n}}\n"
        f"{len(entries)}\n(\n" + "\n".join(entries) + "\n)\n"
    )


def build(kind, shift=1.0, first=0.2, amp=0.2):
    tiles = kind in ("wall_tiles", "wall_tile_row")
    column = kind == "column"
    stagger = kind == "shared_stagger"
    shared = kind in ("shared_fans", "shared_seam") or stagger
    variable = kind == "variable_front"
    transition = kind in ("variable_transition", "variable_core", "variable_transition_batch")
    lifted = kind in ("variable_deep", "variable_tile")
    ribbon = kind in ("variable_ribbon", "variable_step", "variable_deep", "variable_tile")
    chain = kind == "shared_chain" or variable
    stepped = kind in ("shared_chain_step", "variable_step")
    ridge = kind == "shared_chain_ridge"
    automatic = kind == "shared_chain_auto" or stepped or ridge or ribbon
    corner = kind == "shared_corner"
    batch = kind == "shared_batch" or chain
    # Each rim goes counterclockwise as seen from above.
    points, cells = [], []
    if tiles or shared or batch or automatic or corner or transition or kind in ("regional", "hybrid", "volume", "volume_fans"):
        # Two neighbouring saddles in thin rows, or one saddle with
        # room on the core side for a band of transition cells.
        if tiles:
            nx, ny, nz, first, amp = 3, 3, 2, 0.30, 0
        elif kind == "regional":
            nx, ny, nz = 4, 3, 2
            shift, first, amp = 2.0, 0.30, 0.20
        elif transition:
            nx, ny, nz = (60, 36, 4) if kind == "variable_transition_batch" else (5, 3, 4)
            # With no complete row above the merged band, A must
            # qualify as a thin layer on that band alone.
            first = 0.15 if kind == "variable_core" else 0.30
        elif corner:
            nx, ny, nz = 5, 5, 3
            first = 0.30
        elif automatic:
            nx, ny, nz = 9 if ribbon else 5, 3, 4 if stepped or lifted else 3
            first = 0.55
        elif shared or batch:
            nx, ny, nz = (48, 48, 3) if batch else (4, 3, 3)
            first = 0.30
        else:
            nx, ny, nz = 3, 3, 4
            shift, first, amp = 1.0, 0.30, 0.168

        def index(i, j, k):
            return (k * (ny+1) + j) * (nx+1) + i

        for k in range(nz+1):
            for j in range(ny+1):
                for i in range(nx+1):
                    z = first * (k-nz/2)
                    if variable and k == 0:
                        # Both rails of a double insertion must move
                        # to the source. Leave the original corners fixed.
                        z += 0.012
                    if corner:
                        # Adjacent shared wall edges meet at (2, 3).
                        # Both need a nonzero projection to the plane.
                        if k == 0:
                            z += {(2, 2): 0.012, (2, 3): 0.016, (3, 3): 0.020}.get((i, j), 0)
                        points.append((i, j, z))
                        continue
                    if automatic:
                        # The two opposing shared panels of the first
                        # centre cell each lack a common base. Both wall
                        # polygons stay planar and the grids meet at k=2.
                        seams = range(2, 8) if ribbon else (2, 3)
                        # Moving the twist up one row leaves the wall
                        # cells undamaged, including their side panels.
                        start = 1 if lifted else 0
                        twisted = i in seams and j in (1, 2) and start <= k < start+2
                        dx = 0.55*(-1)**(j+k) if twisted else 0
                        points.append((i+dx, 2*j, z))
                        continue
                    if not (shared or batch or transition) and k == nz//2 and 0 < i < nx and 0 < j < ny:
                        z = amp * (-1)**(i+j)
                    points.append((i*shift, j*shift, z))
        heights = []
        with Path("dummy.stl").open("w") as surface:
            print("solid walls", file=surface)
            for sign in (-1, 1):
                if ridge and sign == -1:
                    # The midpoint of the direct cut is above a recessed
                    # source. Both new end points can still lie on it.
                    z = -first*nz/2
                    def square(r):
                        return [(2.5+x*r, 3+y*r, z) for x, y in
                                ((-1,-1), (-1,1), (1,1), (1,-1))]
                    outer, inner = square(8), square(0.14)
                    for i in range(4):
                        j = (i+1) % 4
                        for triangle in ((outer[i], outer[j], inner[j]),
                                         (outer[i], inner[j], inner[i]),
                                         (inner[i], inner[j], (2.5, 3, z-0.25))):
                            print("facet normal 0 0 -1", "outer loop", sep="\n", file=surface)
                            for v in triangle:
                                print("vertex", *v, file=surface)
                            print("endloop\nendfacet", file=surface)
                    continue
                print("facet normal 0 0", sign, file=surface)
                print("outer loop", file=surface)
                extent = 110 if batch or transition else 20
                for x, y in ((-5,-5), (extent,-5), (-5,extent)):
                    print("vertex", x, y, first*nz/2*sign, file=surface)
                print("endloop\nendfacet", file=surface)
            print("endsolid walls", file=surface)
    elif kind == "coupled":
        # The internal four corners of the middle cap are just high
        # enough to disagree on its diagonal. All exterior points stay put.
        for k in range(3):
            for j in range(4):
                for i in range(4):
                    z = 0.3 * (k-1)
                    if k == 1 and 0 < i < 3 and 0 < j < 3:
                        z = 0.16 * (-1)**(i+j)
                    points.append((2*i, 2*j, z))
        heights = []
    elif kind in ("joint", "rollback"):
        # The lower L needs a chord. Fitting that chord while preserving
        # the first volume also requires moving the shared interior hub.
        lower = [(0,0), (3,0), (3,1), (1,1), (1,3), (0,3)]
        upper = [(0,0), (3,0), (3,1), (3,3), (1,3), (0,3)]
        rise = 0.25 if kind == "joint" else 0.31
        points = [(x, y, rise if i == 3 else 0) for i, (x, y) in enumerate(lower)]
        points.extend((x,y,z) for z in (0.5,1) for x,y in upper)
        points.append((1.5,1.5,0.5))
        heights = []
        with Path("dummy.stl").open("w") as surface:
            print("solid patch", file=surface)
            for tri in ((0,3,1), (1,3,2), (3,4,5), (0,5,3)):
                print("facet normal 0 0 -1\nouter loop", file=surface)
                for v in tri:
                    print("vertex %g %g %g" % points[v], file=surface)
                print("endloop\nendfacet", file=surface)
            print("endsolid patch", file=surface)
    elif kind == "wall":
        # The bottom L has its centroid in the missing corner. The
        # bevel widens above it so the cell itself is star-shaped.
        lower = [(0,0), (3,0), (3,1), (1,1), (1,3), (0,3)]
        upper = [(0,0), (3,0), (3,1), (3,3), (1,3), (0,3)]
        points = [(x,y,0) for x,y in lower] + [(x,y,2) for x,y in upper]
        heights = []
    elif column:
        heights = (0, first, first+0.30, first+0.60, first+1.0)
    else:
        # Every internal divider needs a different triangulation.
        # The cells in the middle have a bad face on both sides.
        count = {"saddle": 2, "separator": 2, "chain": 3, "long": 14, "oversize": 15}[kind]
        heights = [0.3 * (i - count / 2) for i in range(count + 1)]
    for k, z in enumerate(heights):
        for i, (x, y) in enumerate(((-1,-1), (1,-1), (1,1), (-1,1))):
            twisted = k == 2 if column else 0 < k < len(heights)-1
            dz = amp * (-1)**i if twisted else 0
            dx = shift if column and k == 0 and i == 1 else 0
            points.append((x+dx, y, z+dz))

    def band(bottom, top):
        return [(a, b, top[(i+1)%len(bottom)], top[i])
                for i, a in enumerate(bottom) for b in [bottom[(i+1)%len(bottom)]]]

    def prism(bottom, top):
        return [bottom[::-1], top] + band(bottom, top)

    rings = [tuple(range(4*i, 4*i+4)) for i in range(len(heights))]
    if tiles or shared or batch or automatic or corner or transition or kind in ("regional", "hybrid", "volume", "volume_fans"):
        stride = (nx+1)*(ny+1)
        if shared:
            # Five vertices to the left of the common edge and four to
            # its right. Each row is surrounded by ordinary neighbours.
            extra = len(points)
            for k in range(nz+1):
                z = first * (k-nz/2)
                points.extend(((0, 1.5, z), (0.9, 1.5, z)))
        for k in range(nz):
            for j in range(ny):
                for i in range(nx):
                    a = index(i, j, k)
                    lo = (a, a+1, a+nx+2, a+nx+1)
                    if shared and j == 1 and i < 2:
                        # Split the outer neighbour so all wall polygons
                        # remain convex at the fifth corner.
                        x = extra+2*k
                        if i == 0:
                            cells.append(prism(lo[:2]+(x+1, x),
                                               (lo[0]+stride, lo[1]+stride, x+3, x+2)))
                            cells.append(prism((x, x+1)+lo[2:],
                                               (x+2, x+3, lo[2]+stride, lo[3]+stride)))
                        else:
                            cells.append(prism(lo+(x+1,),
                                               tuple(v+stride for v in lo)+(x+3,)))
                        continue
                    cells.append(prism(lo, tuple(v+stride for v in lo)))

        if tiles:
            # Two extra points per edge leave the central wall
            # without a common base. A compatible upper 12-gon
            # permits a one-row sweep on the second input.
            extra = {}
            for k in range(2 if kind == "wall_tile_row" else 1):
                a = index(1, 1, k)
                ring = (a, a+1, a+nx+2, a+nx+1)
                for u, v in zip(ring, ring[1:]+ring[:1]):
                    ids = []
                    for t in (0.25, 0.75):
                        x, y, z = [j+t*(h-j) for j, h in zip(points[u], points[v])]
                        ids.append(len(points))
                        points.append((x+k*0.05*(x-1.5), y+k*0.05*(y-1.5), z))
                    extra[u,v], extra[v,u] = ids, ids[::-1]
            for shell in cells:
                revised = []
                for g in shell:
                    edges = [(u, v) for u, v in zip(g, g[1:]+g[:1])]
                    sides = [(u, *extra[u,v], v) for u, v in edges if (u,v) in extra]
                    if len(sides)==2:
                        line, back = sides[0], sides[1][::-1]
                        revised.extend((line[j],line[j+1],back[j+1],back[j]) for j in range(3))
                    else:
                        revised.append(tuple(h for u,v in edges for h in (u,*extra.get((u,v),()))))
                shell[:] = revised

        def split_row(c):
            # Subdivide all incident faces consistently, including
            # hanging points on the neighbouring columns' rails.
            lo, hi = cells[c][0][::-1], cells[c][1]
            mid = tuple(range(len(points), len(points)+4))
            points.extend(tuple((x+y)/2 for x, y in zip(points[a], points[b]))
                          for a, b in zip(lo, hi))
            rail = {frozenset((a,b)): v for a,b,v in zip(lo,hi,mid)}
            panels = {frozenset(g): (a[::-1], b[::-1]) for g,a,b in
                      zip(band(lo,hi), band(lo,mid), band(mid,hi))}
            for j, shell in enumerate(cells):
                if j == c:
                    continue
                pieces = []
                for g in shell:
                    if frozenset(g) in panels:
                        pieces.extend(panels[frozenset(g)])
                        continue
                    ring = []
                    for a, b in zip(g, g[1:]+g[:1]):
                        ring.append(a)
                        v = rail.get(frozenset((a,b)))
                        if v is not None:
                            ring.append(v)
                    pieces.append(tuple(ring))
                cells[j] = pieces
            cells[c] = prism(lo, mid)
            cells.append(prism(mid, hi))

        if transition:
            # A, B, C lie along x. A has one band across rows 0-1,
            # C across rows 1-2. Keep every original lateral panel.
            # A named cap just above A's second band then makes the
            # legal stops in B {2} on the left and {1, 3} on the right.
            for j in range(1, ny, 3):
                for x0 in range(0, nx, 5):
                    # Mirror alternate groups to check both orientations
                    # of the transition, independent of front direction.
                    sign = -1 if (j//3+x0//5) % 2 else 1
                    b = nx*j+x0+2
                    for c in (b-sign, b+sign+nx*ny):
                        lower, upper = cells[c], cells[c+nx*ny]
                        assert lower[1] == upper[0][::-1]
                        cells[c] = [lower[0], upper[1], *lower[2:], *upper[2:]]
                        cells[c+nx*ny] = []
                    if kind == "variable_core":
                        # The unchanged receiving cell in A has two
                        # triangles instead of an opposite quadrilateral.
                        # These named triangles must survive the repair.
                        u = b-sign+2*nx*ny
                        low, high = cells[u], cells[u+nx*ny]
                        a0, a1, a2, a3 = low[1]
                        assert high[0] == low[1][::-1]
                        cap = [(a0, a1, a2), (a0, a2, a3)]
                        low[1:2] = cap
                        high[0:1] = [g[::-1] for g in cap]
                    # Both first caps in B and C fail. The off-centre
                    # apex in C reaches the taller merged neighbour.
                    for c, dx, rise in ((b, 0, 0.19), (b+sign, sign*0.65, 0.18)):
                        hub = len(points)
                        if kind == "variable_core":
                            rise *= 0.5
                        points.append((x0+2.5+dx, j+0.5, -first+rise))
                        for k, side in ((0, 1), (1, 0)):
                            shell = cells[c+k*nx*ny]
                            cap = shell[side]
                            shell[side:side+1] = [
                                (a, b, hub) for a, b in zip(cap, cap[1:]+cap[:1])
                            ]
            cells = [shell for shell in cells if shell]
        if kind == "variable_tile":
            # Divide the first-row panels without splitting either cell.
            # Both ends of each new horizontal edge lie on shared rails.
            mids = {}
            for i in range(2, 8):
                for j in (1, 2):
                    a, b = index(i, j, 0), index(i, j, 1)
                    mids[frozenset((a, b))] = len(points)
                    points.append(tuple((x+y)/2 for x, y in zip(points[a], points[b])))
            for c, shell in enumerate(cells):
                parts = []
                for g in shell:
                    ring, cuts = [], []
                    for a, b in zip(g, g[1:]+g[:1]):
                        ring.append(a)
                        hit = mids.get(frozenset((a, b)))
                        if hit is not None:
                            cuts.append(len(ring))
                            ring.append(hit)
                    if len(cuts) == 2:
                        i, j = cuts
                        parts.extend((tuple(ring[i:j+1]), tuple(ring[j:]+ring[:i+1])))
                    else:
                        parts.append(tuple(ring))
                cells[c] = parts
        if stepped:
            # Both flanks have a finer row at k=2. A central divider
            # joining the seams must pick up both hanging points.
            # Stagger every second column for the longer path.
            for i in ((2, 4, 6) if ribbon else (1, 3)):
                split_row((2*ny+1)*nx+i)
        if shared:
            # The first two caps have existing fans. On the right the
            # hub rises past the upper cell centre, invalidating all four
            # fan triangles. Both shells share each triangle exactly.
            per_row = nx*ny+1
            left, right = nx+2, nx+3
            next_right = right+per_row
            if stagger:
                # Keep two rows on the pentagon but split the square into
                # four. All incident panels share the hanging rail points.
                next_right = len(cells)
                for c in (right, right+per_row):
                    split_row(c)
            for i, lower, upper in ((1, left, left+per_row), (2, right, next_right)):
                hub = len(points)
                rise = 0.19 if i == 2 else 0
                scale = 0.5 if stagger and i == 2 else 1
                points.append((i+0.5, 1.5, -1.5*first+scale*(first+rise)))
                for cell, side in ((lower, 1), (upper, 0)):
                    shell = cells[cell]
                    cap = shell[side]
                    shell[side:side+1] = [(a, b, hub) for a, b in zip(cap, cap[1:]+cap[:1])]
        if corner:
            # Only the end column has a damaged cap. Advancing the
            # second edge requires traversal through a healthy neighbour.
            for i, j in ((1, 2), (2, 2), (2, 3)):
                hub = len(points)
                rise = 0.182 if i == 1 else 0
                points.append((i+0.5, j+0.5, -0.5*first+rise))
                for k, side in ((0, 1), (1, 0)):
                    shell = cells[(k*ny+j)*nx+i]
                    cap = shell[side]
                    shell[side:side+1] = [(a, b, hub) for a, b in zip(cap, cap[1:]+cap[:1])]
        if batch:
            # 144 separate defects in a connected grid. The two fan
            # interfaces on each side retire more internal triangles
            # than the number of new internal faces. This also tests
            # moving the boundary prefix down during compaction.
            # For a connected chain every one of the three first
            # interfaces fails. Leave an intact perimeter on all sides.
            rows = range(1, ny-1, 3) if chain else range(1, ny, 4)
            columns = range(1, nx-3, 5) if chain else range(1, nx, 4)
            if variable:
                columns = range(1, nx, 8)
            for j in rows:
                width = (2, 3, 4, 5, 6, 7, 4, 5)[(j//3) % 8] if variable else (3 if chain else 2)
                for x in columns:
                    for i in range(x, x+width):
                        for level in ((1,) if chain else (2, 1)):
                            rise = 0.19 if level == 1 and (chain or i == x+1) else 0
                            hub = len(points)
                            points.append((i+0.5, j+0.5, (level-1.5)*first+rise))
                            for k, side in ((level-1, 1), (level, 0)):
                                shell = cells[(k*ny+j)*nx+i]
                                cap = shell[side]
                                shell[side:side+1] = [
                                    (a, b, hub) for a, b in zip(cap, cap[1:]+cap[:1])
                                ]
        if kind == "volume_fans":
            # The same saddle as 'volume', between two existing fans.
            # Both sides refer to the same triangles in opposite order.
            for k in (1, 3):
                hub = len(points)
                points.append((1.5, 1.5, first*(k-2)))
                for layer, side in ((k-1, 1), (k, 0)):
                    shell = cells[layer*nx*ny+nx+1]
                    cap = shell[side]
                    shell[side:side+1] = [(a, b, hub) for a, b in zip(cap, cap[1:]+cap[:1])]
    elif kind == "coupled":
        for k in range(2):
            for j in range(3):
                for i in range(3):
                    a = k*16 + j*4 + i
                    lo = (a,a+1,a+5,a+4)
                    cells.append(prism(lo, tuple(v+16 for v in lo)))
    elif kind in ("joint", "rollback"):
        lo, mid, hi = [tuple(range(k, k+6)) for k in (0,6,12)]
        caps = [(mid[i], mid[(i+1)%6], 18) for i in range(6)]
        cells.append(caps + [lo[::-1]] + band(lo, mid))
        cells.append([g[::-1] for g in caps] + band(mid, hi) + [hi])
    elif kind == "wall":
        cells.append(prism(tuple(range(6)), tuple(range(6,12))))
    elif not column:
        cells.extend(prism(a, b) for a, b in zip(rings, rings[1:]))
    else:
        # A collapsed three-row column with intact side panels. Only
        # the first cap can be kept. The second cap would be folded.
        shell = [rings[0][::-1], rings[3]]
        for k in range(3):
            shell.extend(band(rings[k], rings[k+1]))
        cells.extend([shell, prism(rings[3], rings[4])])
        for i, (dx, dy) in enumerate(((0,-2), (2,0), (0,2), (-2,0))):
            out = []
            for ring in rings[:4]:
                a, b = ring[i], ring[(i+1)%len(ring)]
                j = len(points)
                for v in (a,b):
                    x,y,z = points[v]
                    points.append((x+dx,y+dy,z))
                out.append((b,a,j,j+1))
            for k in range(3):
                cells.append(prism(out[k], out[k+1]))

    faces = {}
    for cell, shell in enumerate(cells):
        for face in shell:
            faces.setdefault(tuple(sorted(face)), [face]).append(cell)
    internal = sorted((f for f in faces.values() if len(f)==3), key=lambda f: f[1:])
    walls = [f for f in faces.values() if len(f)==2]
    if kind == "shared_seam":
        # The same two fans but with distinct source labels sharing
        # the exact x=2 source edge on the lower smooth surface.
        def partition(item):
            ps = [points[v] for v in item[0]]
            return all(abs(z + 0.45) < 1e-8 for x, y, z in ps) and sum(x for x, y, z in ps) > 2*len(ps)
        walls.sort(key=partition)
        count = sum(map(partition, walls))
        with Path("dummy.stl").open("w") as surface:
            for name, lo, hi in (("walls", -1, 2), ("partition", 2, 5)):
                print("solid", name, file=surface)
                a, b, c, d = (lo,-1), (lo,4), (hi,4), (hi,-1)
                for tri in ((a,b,c), (a,c,d)):
                    print("facet normal 0 0 -1", "outer loop", sep="\n", file=surface)
                    for u, v in tri:
                        print("vertex", u, v, -0.45, file=surface)
                    print("endloop\nendfacet", file=surface)
                print("endsolid", name, file=surface)
    write("points", "vectorField", ["(%g %g %g)" % p for p in points])
    write("faces", "faceList", [f"{len(f[0])}({' '.join(map(str, f[0]))})" for f in internal + walls])
    write("owner", "labelList", [str(f[1]) for f in internal + walls])
    write("neighbour", "labelList", [str(f[2]) for f in internal])
    if kind == "shared_seam":
        offset = len(walls)-count
        write("boundary", "polyBoundaryMesh",
              [f"walls {{ type wall; nFaces {offset}; startFace {len(internal)}; }}",
               f"partition {{ type wall; nFaces {count}; startFace {len(internal)+offset}; }}"])
        return
    write("boundary", "polyBoundaryMesh",
          [f"walls {{ type wall; nFaces {len(walls)}; startFace {len(internal)}; }}"])


if __name__ == "__main__":
    build(sys.argv[1], *map(float, sys.argv[2:]))
    Path("system").mkdir(exist_ok=True)
    Path("system/controlDict").write_text("""FoamFile
{
    version 2.0;
    format ascii;
    class dictionary;
    object controlDict;
}
application refillTest;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime 1;
deltaT 1;
writeControl timeStep;
writeInterval 1;
writePrecision 16;
""")
    if sys.argv[1] in ("wall_tiles", "wall_tile_row", "joint", "rollback", "regional", "hybrid", "volume", "volume_fans", "shared_fans", "shared_seam", "shared_stagger", "shared_batch", "shared_chain", "shared_chain_auto", "shared_chain_step", "shared_chain_ridge", "shared_corner",
                       "variable_transition", "variable_core", "variable_transition_batch", "variable_front", "variable_ribbon", "variable_step", "variable_deep", "variable_tile"):
        sys.exit(0)
    Path("dummy.stl").write_text("""solid patch
facet normal 0 0 1
outer loop
vertex -1 -1 0
vertex 1 -1 0
vertex 1 1 0
endloop
endfacet
endsolid patch
""")
    if sys.argv[1] == "wall":
        Path("dummy.stl").write_text("""solid patch
facet normal 0 0 -1
outer loop
vertex -1 -1 0
vertex -1 8 0
vertex 8 -1 0
endloop
endfacet
endsolid patch
""")
