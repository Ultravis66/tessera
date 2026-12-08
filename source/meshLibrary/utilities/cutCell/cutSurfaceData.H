/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 1 of cutCellMesher::cut(): what is known of the surface before any distance is
    taken. Normals and patch orientation, which patches are flat, the offset-layer
    settings per patch, which flat boundaries are cut exactly, and walls that face
    each other across a gap.

    Included by cutCellMesher.C (at namespace level): the queries on the surface data
    that the later stages ask (cutCellMesher::surfaceData, cutCellStages.H), then the
    stage itself, cutCellMesher::cutSurfaceData.
\*---------------------------------------------------------------------------*/

cutCellMesher::surfaceData::surfaceData(const cutCellMesher& mesher)
:
    octree_(mesher.octree_),
    surf(octree_.surface()),
    sp(surf.points()),
    nTri(surf.size()),
    nSurfPatches(surf.patches().size()),
    layerEdgeSlope_(mesher.layerEdgeSlope_),
    layerRimClear_(mesher.layerRimClear_)
{}


// ---- surface normals: face, angle-weighted vertex, edge pseudo-normals,
// with each patch oriented into the domain

void cutCellMesher::surfaceData::buildNormals()
{
    std::fill(vn.begin(), vn.end(), vector::zero);
    en.clear();
    for( label t = 0; t < nTri; ++t )
    {
        const labelledTri& tri = surf[t];
        vector n = (sp[tri[1]] - sp[tri[0]]) ^ (sp[tri[2]] - sp[tri[0]]);
        n *= triFlip[t]*compOrient[triComp[t]]/max(mag(n), VSMALL);
        fn[t] = n;
        if( clipTri[t] ) continue;
        for( label k = 0; k < 3; ++k )
        {
            const vector e1 = sp[tri[(k + 1) % 3]] - sp[tri[k]];
            const vector e2 = sp[tri[(k + 2) % 3]] - sp[tri[k]];
            const scalar c = (e1 & e2)/max(mag(e1)*mag(e2), VSMALL);
            vn[tri[k]] += std::acos(max(scalar(-1), min(scalar(1), c)))*n;
            // (Foam vectors are not zeroed when default-constructed)
            const auto ins = en.emplace(edgeKey(tri[k], tri[(k + 1) % 3]), vector::zero);
            ins.first->second += n;
        }
    }
}

vector cutCellMesher::surfaceData::pseudoNormal(const label t, const label feature) const
{
    const labelledTri& tri = surf[t];
    auto edgeN = [&](const label a, const label b) -> vector
    {
        const auto it = en.find(edgeKey(a, b));
        return it == en.end() ? fn[t] : it->second;
    };
    switch( feature )
    {
        case 1: return edgeN(tri[0], tri[1]);
        case 2: return edgeN(tri[1], tri[2]);
        case 3: return edgeN(tri[2], tri[0]);
        case 4: return vn[tri[0]];
        case 5: return vn[tri[1]];
        case 6: return vn[tri[2]];
        default: return fn[t];
    }
}

// is the nearest feature (edge 1-3, vertex 4-6 of the triangle) on the
// edge where the distance field's surface stops at an exactly cut flat boundary?
bool cutCellMesher::surfaceData::seamFeature(const label tri, const label feature) const
{
    if( !nClipPlanes || tri < 0 || feature <= 0 ) return false;
    const labelledTri& t = surf[tri];
    if( feature >= 4 ) return bool(seamVertex[t[feature - 4]]);
    return seamEdge.count(edgeKey(t[feature - 1], t[feature % 3])) > 0;
}

// Where a sharp edge of the walls ends on the edge at which the surface
// stops at an exactly cut flat boundary (a trailing edge that runs out
// through a side plane), the surface continued "straight on" is not the plane
// through the vertex normal: that normal is the mean of the two walls of the
// edge, weighted by the corner angles of their triangles there, and for a
// knife edge it can point anywhere between them. The plane square to it was a
// flat wall across the wake behind the edge's end, as far out as the vertex
// is the nearest point of the surface: with layers, an outer edge beyond the
// plane standing two layer thicknesses to the side of a swept wing's trailing
// edge, cap faces 10 to 18 mm from the wall in the cells astride the plane
// with no column, and the wall 20 mm off there. Past such a vertex the two
// walls continue each in its own plane, on its own side of the edge's line,
// and the edge along that line: the distance is that to the nearer of the
// two half planes (for a point beyond the line: to the line).
bool cutCellMesher::surfaceData::seamWedgeAt
(
    const label tri, const label feature, const point& x, const boolList* only,
    scalar& d, bool& fluid, vector* grad
) const
{
    if( seamWedges.empty() || tri < 0 || feature < 4 ) return false;
    const label v = surf[tri][feature - 4];
    const auto it = seamWedges.find(v);
    if( it == seamWedges.end() ) return false;
    const seamWedge& w = it->second;
    const vector r = x - sp[v];
    const label T[2] = {w.t1, w.t2};
    const vector* M[2] = {&w.m1, &w.m2};
    scalar a[2];
    d = GREAT;
    vector dir = vector::zero;
    for( label i = 0; i < 2; ++i )
    {
        a[i] = r & fn[T[i]];
        if( only && !(*only)[surf[T[i]].region()] ) continue;
        const scalar s = r & *M[i];
        const scalar di = s <= 0 ? mag(a[i]) : std::sqrt(a[i]*a[i] + s*s);
        if( di < d )
        {
            d = di;
            // (from the nearest point of that wall to x)
            dir = s <= 0 ? (a[i] >= 0 ? fn[T[i]] : vector(-fn[T[i]])) : vector(a[i]*fn[T[i]] + s*(*M[i]));
        }
    }
    if( d >= GREAT ) return false;
    // the second wall lies behind the first or on it (a plate): a convex
    // edge, with x in the flow where either wall has it in front; at a
    // concave edge, where both have
    const bool convex = (w.m2 & fn[w.t1]) > -0.17;
    fluid = convex ? (a[0] > 0 || a[1] > 0) : (a[0] > 0 && a[1] > 0);
    if( grad )
    {
        const scalar l = mag(dir);
        *grad = l > VSMALL ? vector(dir/l) : fn[T[0]];
        if( !fluid ) *grad = -*grad;
    }
    return true;
}

// ---- bodies that overlap. Which side of the surface a point lies on
// goes by the nearest triangle. Where two closed bodies overlap, part of
// each body's surface lies inside the other, and a point inside body B
// whose nearest triangle is such a hidden part of body A is called
// "in the flow" by it (two overlapping spheres: a wedge of flow along
// the hidden caps, joined to the outside along the line where the
// surfaces cross; wall area 39 % too large). So a point the surface
// puts in the flow, next to a triangle that may be hidden, is tested
// against the other bodies with the winding number (the solid angle
// their triangles fill as seen from the point, over 4 pi: 1 inside a
// closed body, 0 outside). Only closed pieces whose normals face out of
// them into the flow are bodies; an enclosure faces inwards and is not.
// Set up once the orientation is known (cutDistanceField.H).
bool cutCellMesher::surfaceData::insideOtherBody(const point& x, const label own) const
{
    for( label c = 0; c < nComp; ++c )
    {
        if( c == own || !compBody[c] ) continue;
        if( x.x() < compMin[c].x() || x.y() < compMin[c].y() || x.z() < compMin[c].z()
         || x.x() > compMax[c].x() || x.y() > compMax[c].y() || x.z() > compMax[c].z() ) continue;
        // (a body that sticks out through the enclosing piece has its tree)
        if( nThroughBodies && !compWind[c].nodes.empty() )
        {
            if( pieceWinding(c, x) > 0.5 ) return true;
            continue;
        }
        scalar w = 0;
        for( const label t : compTris[c] )
        {
            const vector a = sp[surf[t][0]] - x, b = sp[surf[t][1]] - x, cc = sp[surf[t][2]] - x;
            const scalar la = mag(a), lb = mag(b), lc = mag(cc);
            const scalar den = la*lb*lc + (a & b)*lc + (b & cc)*la + (cc & a)*lb;
            w += triFlip[t]*2*std::atan2(a & (b ^ cc), den);
        }
        // (with normals facing out of the body the solid angle seen from inside is +4 pi)
        if( compOrient[c]*w >= 2*constant::mathematical::pi ) return true;
    }
    // next to a body that sticks out through the piece that encloses the domain: past that piece
    if( nThroughBodies && compEnclosure[own] >= 0 && pastEnclosure(x, compEnclosure[own]) ) return true;
    return false;
}

// ---- closed bodies that stick out through the closed piece of the
// surface that encloses the domain (found in cutDistanceField.H). The
// winding number of one closed piece: the solid angle its triangles fill
// as seen from a point, over 4 pi; 1 inside the piece and 0 outside,
// whichever way the triangles face. Far triangles are taken together: a
// tree over the piece's triangles, and a group farther than four times its
// radius counts as one dipole at its centre of area (as for the seam
// points in cutDistanceField.H).
void cutCellMesher::surfaceData::buildPieceWinding(const label c)
{
    pieceWindingTree& tree = compWind[c];
    if( !tree.nodes.empty() || compTris[c].empty() ) return;
    tree.order = compTris[c];
    std::vector<label>& order = tree.order;
    auto cen = [&](const label t) { return point((sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0); };
    tree.nodes.reserve(order.size()/2 + 8);
    std::function<label(label, label)> build = [&](const label first, const label last) -> label
    {
        const label id = label(tree.nodes.size());
        tree.nodes.push_back(pieceWindingTree::node());
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT), c0(vector::zero);
        vector dipole(vector::zero);
        scalar areaSum = 0;
        for( label i = first; i < last; ++i )
        {
            const label t = order[i];
            const vector av = (0.5*triFlip[t])*((sp[surf[t][1]] - sp[surf[t][0]]) ^ (sp[surf[t][2]] - sp[surf[t][0]]));
            const point ct = cen(t);
            const scalar ar = mag(av);
            c0 += ar*ct; areaSum += ar; dipole += av;
            lo = min(lo, ct); hi = max(hi, ct);
        }
        c0 = areaSum > VSMALL ? point(c0/areaSum) : point(0.5*(lo + hi));
        scalar r2 = 0;
        for( label i = first; i < last; ++i )
            for( label k = 0; k < 3; ++k ) r2 = max(r2, magSqr(sp[surf[order[i]][k]] - c0));
        label left = -1, right = -1;
        if( last - first > 8 )
        {
            const vector ext = hi - lo;
            const direction ax = (ext.x() >= ext.y() && ext.x() >= ext.z()) ? 0 : (ext.y() >= ext.z() ? 1 : 2);
            const label mid = (first + last)/2;
            std::nth_element(order.begin() + first, order.begin() + mid, order.begin() + last,
                [&](const label s, const label t) { return cen(s)[ax] < cen(t)[ax]; });
            left = build(first, mid);
            right = build(mid, last);
        }
        pieceWindingTree::node& nd = tree.nodes[id];
        nd.c = c0; nd.r2 = r2; nd.dipole = dipole; nd.first = first; nd.last = last; nd.left = left; nd.right = right;
        return id;
    };
    build(0, label(order.size()));
}

scalar cutCellMesher::surfaceData::pieceWinding(const label c, const point& x) const
{
    const pieceWindingTree& tree = compWind[c];
    if( tree.nodes.empty() ) return 0;
    scalar w = 0;
    label stack[128];
    label n = 0;
    stack[n++] = 0;
    while( n )
    {
        const pieceWindingTree::node& nd = tree.nodes[stack[--n]];
        const vector d = nd.c - x;
        const scalar d2 = magSqr(d);
        if( d2 > 16*nd.r2 ) { w += (nd.dipole & d)/(d2*std::sqrt(d2)); continue; }
        if( nd.left < 0 || n > 124 )
        {
            for( label i = nd.first; i < nd.last; ++i )
            {
                const label t = tree.order[i];
                const vector a = sp[surf[t][0]] - x, b = sp[surf[t][1]] - x, cc = sp[surf[t][2]] - x;
                const scalar la = mag(a), lb = mag(b), lc = mag(cc);
                const scalar den = la*lb*lc + (a & b)*lc + (b & cc)*la + (cc & a)*lb;
                w += triFlip[t]*2*std::atan2(a & (b ^ cc), den);
            }
            continue;
        }
        stack[n++] = nd.left;
        stack[n++] = nd.right;
    }
    return mag(w)/(4*constant::mathematical::pi);
}

// Past a flat boundary that is cut by its plane, and on it, the plane does
// the cutting and the surfaces continue through it: nothing there counts
// as past the enclosing piece.
bool cutCellMesher::surfaceData::pastEnclosure(const point& x, const label e) const
{
    for( label r = 0; r < label(clipRegion.size()); ++r )
        if( clipRegion[r] && ((x - flatPoint[r]) & clipNormal[r]) <= clipTol ) return false;
    return pieceWinding(e, x) < 0.5;
}

bool cutCellMesher::surfaceData::insideThroughBody(const point& x) const
{
    for( label c = 0; c < nComp; ++c )
    {
        if( compEnclosure[c] < 0 ) continue;
        if( x.x() < compMin[c].x() || x.y() < compMin[c].y() || x.z() < compMin[c].z()
         || x.x() > compMax[c].x() || x.y() > compMax[c].y() || x.z() > compMax[c].z() ) continue;
        if( pieceWinding(c, x) > 0.5 ) return true;
    }
    return false;
}

// The patches of a closed body that sticks out through the enclosing piece
// which have nothing inside the domain (the far end of a bar through the
// boundary, as a patch of its own): every triangle of the patch belongs to
// such a body and lies wholly past one flat boundary that is cut by its
// plane, or past the enclosing piece with its three corners and its centre.
// Such a patch gets no faces, and a wall among them is no wall the mesh has
// lost: the body is in the mesh (cartesianMeshGenerator::
// missingRequiredCutWall refused the bar otherwise, and release 2.0.0 gave
// the patch faces of a shell it meshed round the bar's far part, outside the
// domain). A body that lies past
// the boundary as a whole is no such body, and its walls are still missed.
void cutCellMesher::surfaceData::findRegionsPastBoundary()
{
    const label nRegions = surf.patches().size();
    pastRegion = boolList(nRegions, false);
    if( !nThroughBodies ) return;
    boolList has(nRegions, false), reaches(nRegions, false);
    forAll(surf, t)
    {
        const label r = surf[t].region();
        if( r < 0 || r >= nRegions || reaches[r] ) continue;
        const point a = sp[surf[t][0]], b = sp[surf[t][1]], c = sp[surf[t][2]];
        if( mag((b - a) ^ (c - a)) <= VSMALL ) continue;
        has[r] = true;
        const label piece = triComp[t];
        const label e = piece >= 0 ? compEnclosure[piece] : -1;
        bool past = false;
        if( e >= 0 )
        {
            for( label q = 0; q < label(clipRegion.size()) && !past; ++q )
                if( clipRegion[q]
                 && ((a - flatPoint[q]) & clipNormal[q]) < -clipTol
                 && ((b - flatPoint[q]) & clipNormal[q]) < -clipTol
                 && ((c - flatPoint[q]) & clipNormal[q]) < -clipTol ) past = true;
            if( !past && !compWind[e].nodes.empty() )
                past = pieceWinding(e, a) < 0.5 && pieceWinding(e, b) < 0.5 && pieceWinding(e, c) < 0.5
                    && pieceWinding(e, point((a + b + c)/3.0)) < 0.5;
        }
        if( !past ) reaches[r] = true;
    }
    label nPast = 0;
    for( label r = 0; r < nRegions; ++r )
        if( has[r] && !reaches[r] ) { pastRegion[r] = true; ++nPast; }
    if( nPast )
    {
        Info<< "Cut cells: " << nPast << " patches of closed bodies that stick out through the boundary of the domain lie"
            << " wholly past it and get no faces:";
        for( label r = 0; r < nRegions; ++r ) if( pastRegion[r] ) Info<< ' ' << surf.patches()[r].name();
        Info<< endl;
    }
}

// signed distance by the surface alone (sign: +1 along the pseudo-normal);
// orientation (which side is fluid) is calibrated below
scalar cutCellMesher::surfaceData::rawSignedF(const point& p, point& nearest, label& tri, label& feature,
                                             const label maxWidenings) const
{
    scalar distSq;
    label region;
    tri = -1;
    feature = -1;
    // exact: a triangle that is not the nearest can face the other way
    // and put the point on the wrong side
    octree_.findNearestSurfacePoint(nearest, distSq, tri, region, p, maxWidenings, true, nClipPlanes ? &cutRegion : nullptr);
    // not found: the octree leaves region at -1 (its triangle label is
    // not negative then, so it cannot be used as the test)
    if( region < 0 || tri < 0 || tri >= nTri ) { tri = -1; return GREAT; }
    const labelledTri& t = surf[tri];
    nearest = closestOnTriangle(p, sp[t[0]], sp[t[1]], sp[t[2]], feature);
    const scalar d = mag(p - nearest);
    const vector pn = pseudoNormal(tri, feature);
    const scalar s = ((p - nearest) & pn);
    // Past the edge where the surface stops at a flat boundary that is
    // cut exactly, the surface continues straight on: the value is the
    // distance to the plane of its last triangle. The cut then runs
    // smoothly up to and past the flat boundary, whose plane clips it.
    // (where a sharp edge of the walls ends there: its two walls, see seamWedgeAt)
    if( seamFeature(tri, feature) )
    {
        scalar dw; bool fluid;
        if( seamWedgeAt(tri, feature, p, nullptr, dw, fluid) ) return fluid ? dw : -dw;
    }
    if( seamFeature(tri, feature) && mag(pn) > VSMALL ) return s/mag(pn);
    // (next to a part of one body's surface that lies inside another body: not in the flow)
    if( hiddenActive && s >= 0 && maybeHidden[tri] && insideOtherBody(p, triComp[tri]) ) return -d;
    return s >= 0 ? d : -d;
}

scalar cutCellMesher::surfaceData::rawSigned(const point& p, point& nearest, label& tri) const
{
    label feature;
    return rawSignedF(p, nearest, tri, feature);
}

// the point of a line of knife edges at a place along it (the edges of each line in order: keLineEdges)
point cutCellMesher::surfaceData::linePoint(const label line, scalar t) const
{
    const std::vector<label>& E = keLineEdges[line];
    if( keLineLength[line] > 0 ) t -= keLineLength[line]*std::floor(t/keLineLength[line]);
    label e = E.back();
    for( const label x : E ) if( t <= keT0[x] + mag(keB[x] - keA[x]) ) { e = x; break; }
    const vector ab = keB[e] - keA[e];
    const scalar u = max(scalar(0), min(scalar(1), (t - keT0[e])/max(mag(ab), VSMALL)));
    return keA[e] + (keFlip[e] ? 1 - u : u)*ab;
}

// the place of x round the fan of edge e in bands, by that frame (0: the
// normal of wall 1, keLineBands: of wall 2), and along the line in steps
void cutCellMesher::surfaceData::fanPlace(const label e, const point& x, scalar& bands, scalar& steps) const
{
    const vector ab = keB[e] - keA[e];
    const scalar u = max(scalar(0), min(scalar(1), ((x - keA[e]) & ab)/max(ab & ab, VSMALL)));
    const label line = keLine[e];
    steps = (keT0[e] + (keFlip[e] ? 1 - u : u)*mag(ab))/keLineStep[line];
    vector n1 = (1 - u)*keN1a[e] + u*keN1b[e], n2 = (1 - u)*keN2a[e] + u*keN2b[e], ax = (1 - u)*keAxA[e] + u*keAxB[e];
    n1 /= max(mag(n1), VSMALL); n2 /= max(mag(n2), VSMALL); ax /= max(mag(ax), VSMALL);
    scalar phi = std::atan2((n1 ^ n2) & ax, n1 & n2);
    if( phi < 0 ) phi += 2*constant::mathematical::pi;
    vector r = x - (keA[e] + u*ab);
    r -= (r & ax)*ax;
    scalar a = std::atan2(r & (ax ^ n1), r & n1);
    if( a < -0.5*(2*constant::mathematical::pi - phi) ) a += 2*constant::mathematical::pi;
    bands = a*scalar(keLineBands[line])/max(phi, VSMALL);
}

// the angle of x in the fan of edge e, from the normal of wall 1
scalar cutCellMesher::surfaceData::fanAngle(const label e, const point& x) const
{
    const vector& ax = keAxis[e];
    const vector r = (x - keA[e]) - ((x - keA[e]) & ax)*ax;
    scalar a = std::atan2(r & (ax ^ keN1[e]), r & keN1[e]);
    // (a little before the first wall's normal is not a turn the long way round)
    if( a < -0.5*(2*constant::mathematical::pi - kePhi[e]) ) a += 2*constant::mathematical::pi;
    return a;
}

// the place of x along the line of edge e (measured on e's own straight line)
scalar cutCellMesher::surfaceData::lineParam(const label e, const point& x) const
{
    const vector ab = keB[e] - keA[e];
    const scalar u = ((x - keA[e]) & ab)/max(ab & ab, VSMALL);
    return keT0[e] + (keFlip[e] ? 1 - u : u)*mag(ab);
}

unsigned long long cutCellMesher::surfaceData::keKey(const label i, const label j, const label k) const
{
    return (static_cast<unsigned long long>(i & 0x1fffff) << 42)
         | (static_cast<unsigned long long>(j & 0x1fffff) << 21)
         |  static_cast<unsigned long long>(k & 0x1fffff);
}

scalar cutCellMesher::surfaceData::edgeLimit(const point& foot, const scalar T) const
{
    if( !keLimit ) return T;
    const vector g = (foot - keOrigin)/keCell;
    const auto it = keGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == keGrid.end() ) return T;
    scalar best = T;
    for( const label e : it->second )
    {
        if( keTmin[e] >= best ) continue;
        const vector ab = keB[e] - keA[e];
        const scalar u = max(scalar(0), min(scalar(1), ((foot - keA[e]) & ab)/max(ab & ab, VSMALL)));
        best = min(best, keTmin[e] + layerEdgeSlope_*mag(foot - (keA[e] + u*ab)));
    }
    return best;
}

// the knife edge a point of the wall lies on (within tol), or -1
label cutCellMesher::surfaceData::knifeEdgeAt(const point& foot, const scalar tol) const
{
    if( keA.empty() ) return -1;
    const vector g = (foot - keOrigin)/keCell;
    const auto it = keGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == keGrid.end() ) return -1;
    label best = -1; scalar bestD = tol;
    for( const label e : it->second )
    {
        const vector ab = keB[e] - keA[e];
        const scalar u = max(scalar(0), min(scalar(1), ((foot - keA[e]) & ab)/max(ab & ab, VSMALL)));
        const scalar d = mag(foot - (keA[e] + u*ab));
        if( d <= bestD ) { bestD = d; best = e; }
    }
    return best;
}

// every line of sharp edges a point of the wall lies on (within tol),
// with its place along the line: more than one at a corner
void cutCellMesher::surfaceData::knifeLinesAt(const point& foot, const scalar tol, std::vector<std::pair<label, scalar>>& out) const
{
    out.clear();
    if( keA.empty() ) return;
    const vector g = (foot - keOrigin)/keCell;
    const auto it = keGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == keGrid.end() ) return;
    for( const label e : it->second )
    {
        const vector ab = keB[e] - keA[e];
        const scalar u = max(scalar(0), min(scalar(1), ((foot - keA[e]) & ab)/max(ab & ab, VSMALL)));
        if( mag(foot - (keA[e] + u*ab)) > tol ) continue;
        bool have = false;
        for( const auto& lt : out ) if( lt.first == keLine[e] ) { have = true; break; }
        if( !have ) out.push_back(std::make_pair(keLine[e], keT0[e] + (keFlip[e] ? 1 - u : u)*mag(ab)));
    }
}

scalar cutCellMesher::surfaceData::limitedThickness(const point& x, const point& foot, const scalar dL, const label pl) const
{
    scalar T = thick[pl];
    if( hasKeepClear[pl] )
    {
        point q; scalar d2; label t2, r2;
        octree_.findNearestSurfacePointWithin(q, d2, t2, r2, x, T/gapKappa, &keepClear[pl]);
        if( r2 >= 0 ) T = max(min(T, gapKappa*std::sqrt(d2)), 0.1*T);
    }
    if( rtCell > 0 ) T = retreatLimit(foot, T, thick[pl]);
    if( rmCell > 0 ) T = rimLimit(foot, T, thick[pl]);
    return edgeLimit(foot, T);
}

// Where the last mesh could not keep its layers they are a tenth as thick,
// out to the height they had there, and grow from that by knifeEdgeSlope
// times the distance beyond it. Where they failed again although they were
// thinned there (boundaryLayers/retreatClear) they are taken away: none
// within the place's radius (rtClear), growing by knifeEdgeSlope beyond.
scalar cutCellMesher::surfaceData::retreatLimit(const point& foot, const scalar T, const scalar T0) const
{
    const vector g = (foot - rtOrigin)/rtCell;
    const auto it = rtGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == rtGrid.end() ) return T;
    scalar best = T;
    for( const label e : it->second )
    {
        // (boundaryLayers/retreatClear: a fiftieth within rtClear of the place. Not none: without layers the cut
        // meets the wall itself, and along a junction with a wall without layers and at sharp edges the cut
        // alone stands off the surface by up to a cell, where the layers' columns stand on it)
        if( rtClear[e] > 0 )
            best = min(best, max(0.02*T0, layerEdgeSlope_*max(scalar(0), mag(foot - rtAt[e]) - rtClear[e])));
        else
            best = min(best, max(max(0.1*T0, rtKeep[e]), layerEdgeSlope_*max(scalar(0), mag(foot - rtAt[e]) - rtDepth[e])));
    }
    return best;
}

// Towards an edge where the layered wall ends at a sharp convex edge with a
// wall that has no layers, the layers thin to nothing: none within
// rimClearCells cells of the edge (rmClear), growing from there by
// knifeEdgeSlope times the distance. (boundaryLayers/rimClearCells 0: a
// tenth at the edge itself, growing by that slope from it, as before.)
scalar cutCellMesher::surfaceData::rimLimit(const point& foot, const scalar T, const scalar T0) const
{
    const vector g = (foot - rmOrigin)/rmCell;
    const auto it = rmGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == rmGrid.end() ) return T;
    scalar best = T;
    for( const label e : it->second )
    {
        const vector ab = rmB[e] - rmA[e];
        const scalar u = max(scalar(0), min(scalar(1), ((foot - rmA[e]) & ab)/max(ab & ab, VSMALL)));
        const scalar d = mag(foot - (rmA[e] + u*ab));
        best = min(best, layerRimClear_ > 0 ? layerEdgeSlope_*max(scalar(0), d - rmClear[e])
                                            : max(0.1*T0, layerEdgeSlope_*d));
    }
    return best;
}

bool cutCellMesher::surfaceData::thinnedOut(const point& foot, const label pl) const
{
    return (rmCell > 0 && layerRimClear_ > 0 && rimLimit(foot, thick[pl], thick[pl]) <= noLayers(pl))
        || (rtCell > 0 && retreatLimit(foot, thick[pl], thick[pl]) <= noLayers(pl));
}

// distance to the nearest layered wall minus its layer thickness there,
// given the nearest triangle of the whole surface (tri, or -1) and the
// distance s to it; nearestL comes in as the nearest surface point.
// thickL: the thickness used (the patch's, or less in a gap)
scalar cutCellMesher::surfaceData::layerDistance(const point& x, const label tri, const scalar s,
                                                point& nearestL, label& patchL, scalar* thickL, label* nearL) const
{
    if( nearL ) *nearL = -1;
    // Where the layers have thinned to nothing (beside the rim they share with a
    // wall that has none) there is no outer edge: the wall is cut there, like
    // one without layers, and the answer is that of no layered wall in reach.
    auto none = [&](const label pl) -> scalar
    {
        if( nearL ) *nearL = pl;
        if( thickL ) *thickL = 0;
        patchL = -1;
        return GREAT;
    };
    // A point outside the domain, beyond a flat boundary that is cut exactly,
    // next to the edge where a layered wall stops at that boundary (its
    // "seam"). The wall itself continues straight on there (rawSignedF: the
    // distance to the plane of its last triangle), and the plane clips it.
    // The layers were measured from the wall as it is, from the seam: their
    // outer edge came round the seam down to the continued wall, and in every
    // grid cell astride the plane it was cut on a slope from the full
    // thickness inside to nothing outside. Layers thinner than asked all
    // along the plane; and in a cell astride two planes, a face so far down
    // that it no longer counted as a face of the outer edge, got no column
    // and stayed a wall face with the sides of the columns round it standing
    // open. (Rotor 37 with 3.5 mm cells at a shroud with layers of 0.45 mm:
    // the outer edge 0.08 mm off the wall at the corner of the periodic
    // plane and the outlet.) So, outside the domain only:
    //   - where the wall meets the plane squarely or leans over the flow
    //     towards it, the layers continue straight on with the wall, at
    //     their thickness;
    //   - where the wall leans away (an obtuse corner in the flow), the
    //     value is that of the point of the plane straight below: the outer
    //     edge comes up to the plane as inside and goes on unchanged.
    // Inside the domain nothing changes: there the outer edge of an obtuse
    // corner is the round about the seam, and the hairs of its points end on
    // the seam. (Continued straight inside as well, that region grew from
    // the round to a wedge as long as the thickness over the sine of the
    // angle, with every foot still on the seam: where a blade leaves through
    // a periodic side at 17 degrees, faces 1.5 mm from the wall without a
    // column, where there had been one of 0.45 mm.)
    auto pastSeam = [&](const label t, scalar& dW, point& foot, point& at) -> void
    {
        if( !nClipPlanes || t < 0 || t >= nTri ) return;
        label feature = 0;
        const labelledTri& tt = surf[t];
        const point q = closestOnTriangle(x, sp[tt[0]], sp[tt[1]], sp[tt[2]], feature);
        if( !seamFeature(t, feature) ) return;
        vector pn = pseudoNormal(t, feature);
        if( mag(pn) <= VSMALL ) return;
        pn /= mag(pn);
        // the flat boundaries through the seam there that x lies beyond
        point xp = x; bool beyond = false, away = false;
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( !clipRegion[r] ) continue;
            if( mag((q - flatPoint[r]) & clipNormal[r]) > max(10*flatResidual[r], 1e-6*surfSize) ) continue;
            const scalar out = -((xp - flatPoint[r]) & clipNormal[r]);
            if( out <= clipTol ) continue;
            beyond = true;
            // (the wall's normal, into the flow, has a part into the domain across the plane: it leans away)
            if( (pn & clipNormal[r]) > 1e-3 ) away = true;
            xp += out*clipNormal[r];
        }
        if( !beyond ) return;
        // A sharp edge of the layered walls ends there (seamWedgeAt): its
        // two walls continue past the plane. As on the plane itself, where
        // the nearest point of the walls from the point of the plane straight
        // below lies inside the domain (the edge leans over the flow): the
        // value there, and from there on as the continued walls have it.
        // Where it lies on the seam (the edge leans away), the value there
        // goes on unchanged, as for a wall that leans away.
        {
            scalar dx, dp; bool fluid;
            if( seamWedgeAt(t, feature, x, &layeredRegion, dx, fluid) && seamWedgeAt(t, feature, xp, &layeredRegion, dp, fluid) )
            {
                point nl; scalar d2; label t2, region;
                octree_.findNearestSurfacePointWithin(nl, d2, t2, region, xp, mag(xp - q)*(1 + 1e-9) + VSMALL, &layeredRegion);
                const scalar dT = region >= 0 ? std::sqrt(d2) : mag(xp - q);
                bool inside = region >= 0;
                for( label r = 0; r < nSurfPatches && inside; ++r )
                {
                    if( !clipRegion[r] ) continue;
                    if( mag((q - flatPoint[r]) & clipNormal[r]) > max(10*flatResidual[r], 1e-6*surfSize) ) continue;
                    if( ((nl - flatPoint[r]) & clipNormal[r]) <= max(max(10*flatResidual[r], 1e-6*surfSize), 0.02*dT) ) inside = false;
                }
                if( inside ) { dW = max(scalar(0), dT + dx - dp); return; }
                at = xp;
                dW = dT;
                foot = region >= 0 ? nl : q;
                return;
            }
        }
        if( !away ) { dW = mag((x - q) & pn); return; }
        point nl; scalar d2; label t2, region;
        octree_.findNearestSurfacePointWithin(nl, d2, t2, region, xp, mag(xp - q)*(1 + 1e-9) + VSMALL, &layeredRegion);
        at = xp;
        if( region >= 0 ) { dW = std::sqrt(d2); foot = nl; }
        else { dW = mag(xp - q); foot = q; }
    };
    if( tri >= 0 && layeredRegion[surf[tri].region()] )
    {
        patchL = surf[tri].region();
        scalar dW = nClipPlanes ? mag(x - nearestL) : mag(s);
        point at = x;
        pastSeam(tri, dW, nearestL, at);
        const scalar T = limitedThickness(at, nearestL, dW, patchL);
        if( T <= noLayers(patchL) ) return none(patchL);
        if( thickL ) *thickL = T;
        return dW - T;
    }
    // every caller uses the result only where it is smaller than |s|,
    // the distance to the nearest boundary: a layered wall farther than
    // |s| plus the thickest layer cannot matter, so the search stops
    // there. (It used to widen its box ten times, to the whole domain,
    // for every grid point that has no layered wall nearby.)
    scalar d2; label t2, region;
    const scalar range = (mag(s) + maxThick)*(1 + 1e-9) + VSMALL;
    octree_.findNearestSurfacePointWithin(nearestL, d2, t2, region, x, range, &layeredRegion);
    patchL = region;
    if( region < 0 ) return GREAT;
    scalar dW = std::sqrt(d2);
    point at = x;
    pastSeam(t2, dW, nearestL, at);
    const scalar T = limitedThickness(at, nearestL, dW, region);
    if( T <= noLayers(region) ) return none(region);
    if( thickL ) *thickL = T;
    return dW - T;
}


// ---- the stage: fills the surface data (the knife and concave edges, the
// orientation and the overlapping bodies are found later, in cutDistanceField.H),
// the local size at the grid points, and pushes grid points off the flat
// boundaries cut exactly
void cutCellMesher::cutSurfaceData(surfaceData& surface, gridData& grid)
{
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;

    // ---- surface normals: face, angle-weighted vertex, edge pseudo-normals,
    // with each patch oriented into the domain (orientation found below)
    // consistent orientation: walk across shared edges, so neighbouring
    // triangles traverse their common edge in opposite directions (STL files
    // often have a few triangles the wrong way round); each connected piece
    // is then oriented as a whole by the inside/outside votes below
    auto& triFlip = surface.triFlip; triFlip.assign(nTri, 1);
    auto& triComp = surface.triComp; triComp.assign(nTri, -1);
    label& nComp = surface.nComp;
    auto& compClosed = surface.compClosed;           // per piece: every edge is shared by exactly two triangles
    {
        std::unordered_map<unsigned long long, std::vector<std::pair<label, bool>>> edgeTris;
        for( label tI = 0; tI < nTri; ++tI )
            for( label k = 0; k < 3; ++k )
            {
                const label a = surf[tI][k], b = surf[tI][(k + 1) % 3];
                edgeTris[edgeKey(a, b)].push_back({tI, a < b});
            }
        std::vector<label> stack;
        for( label s = 0; s < nTri; ++s )
        {
            if( triComp[s] >= 0 ) continue;
            triComp[s] = nComp;
            stack.push_back(s);
            while( !stack.empty() )
            {
                const label tI = stack.back(); stack.pop_back();
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[tI][k], b = surf[tI][(k + 1) % 3];
                    const auto& lst = edgeTris[edgeKey(a, b)];
                    if( lst.size() != 2 ) continue;           // open or non-manifold edge
                    const bool mine = (a < b);
                    for( const auto& x : lst )
                    {
                        if( x.first == tI || triComp[x.first] >= 0 ) continue;
                        // same traversal direction (after my flip) means the
                        // neighbour must be flipped relative to me
                        const bool sameDir = (x.second == mine);
                        triFlip[x.first] = sameDir ? -triFlip[tI] : triFlip[tI];
                        triComp[x.first] = nComp;
                        stack.push_back(x.first);
                    }
                }
            }
            ++nComp;
        }
        compClosed.assign(nComp, 1);
        for( const auto& kv : edgeTris )
            if( kv.second.size() != 2 )
                for( const auto& x : kv.second ) compClosed[triComp[x.first]] = 0;
    }
    // flat boundaries that are cut exactly (found below, with the flat
    // patches): their triangles take no part in the distance field
    auto& clipTri = surface.clipTri; clipTri.assign(nTri, 0);
    boolList& cutRegion = surface.cutRegion; cutRegion = boolList(surf.patches().size(), true);      // the patches in the distance field
    label& nClipPlanes = surface.nClipPlanes;
    auto& seamEdge = surface.seamEdge;      // edges where the distance field's surface stops at such a boundary
    auto& seamVertex = surface.seamVertex; seamVertex.assign(sp.size(), 0);
    surface.compOrient.assign(nComp, 1);
    surface.compEnclosure.assign(nComp, -1);
    surface.compWind.clear();
    surface.nThroughBodies = 0;
    auto& fn = surface.fn; fn.resize(nTri);
    surface.vn.assign(sp.size(), vector::zero);
    surface.buildNormals();

    pointFieldPMG& points = grid.points;
    const faceListPMG& faces = grid.faces;
    const label nPoints = grid.nPoints;

    // ---- local size per point: shortest edge touching it
    auto& hP = grid.hP; hP.assign(nPoints, GREAT);
    forAll(faces, fI)
    {
        const face& f = faces[fI];
        forAll(f, i)
        {
            const scalar l = mag(points[f[i]] - points[f.nextLabel(i)]);
            hP[f[i]] = min(hP[f[i]], l);
            hP[f.nextLabel(i)] = min(hP[f.nextLabel(i)], l);
        }
    }

    // ---- boundary layers built from the cut (offsetLayers): the cells are
    // cut where the distance to a layered wall equals the layer thickness
    const bool offsetLayers = surface.offsetLayers = !layers_.empty();
    boolList& layeredRegion = surface.layeredRegion; layeredRegion = boolList(surf.patches().size(), false);
    auto& thick = surface.thick; thick.assign(surf.patches().size(), 0);
    scalar& maxThick = surface.maxThick;
    if( offsetLayers )
        forAll(layeredRegion, pI)
        {
            thick[pI] = layers_[pI].total();
            layeredRegion[pI] = thick[pI] > 0;
            maxThick = max(maxThick, thick[pI]);
        }
    const label nSurfPatches = surface.nSurfPatches;
    // surface patches that lie in one plane (periodic sides, inlets, outlets,
    // symmetry planes): a point of the patch and its unit normal
    auto& flatRegion = surface.flatRegion; flatRegion.assign(nSurfPatches, 0);
    auto& flatPoint = surface.flatPoint; flatPoint.assign(nSurfPatches, point::zero);
    auto& flatNormal = surface.flatNormal; flatNormal.assign(nSurfPatches, vector::zero);
    auto& flatResidual = surface.flatResidual; flatResidual.assign(nSurfPatches, 0);
    {
        // the plane: area-weighted mean normal through the area centroid;
        // flat when no corner is farther from it than 1e-5 of the patch
        // size (surface files carry about seven digits)
        std::vector<scalar> area(nSurfPatches, 0), extent(nSurfPatches, 0);
        for( label t = 0; t < nTri; ++t )
        {
            const label r = surf[t].region();
            if( r < 0 || r >= nSurfPatches ) continue;
            const labelledTri& tri = surf[t];
            const scalar a2 = mag((sp[tri[1]] - sp[tri[0]]) ^ (sp[tri[2]] - sp[tri[0]]));
            flatNormal[r] += a2*fn[t];
            flatPoint[r] += a2*(sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
            area[r] += a2;
        }
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( area[r] < VSMALL || mag(flatNormal[r]) < 0.999999*area[r] ) continue;
            flatNormal[r] /= mag(flatNormal[r]);
            flatPoint[r] /= area[r];
            flatRegion[r] = 1;
        }
        for( label t = 0; t < nTri; ++t )
        {
            const label r = surf[t].region();
            if( r < 0 || r >= nSurfPatches || !flatRegion[r] ) continue;
            for( label k = 0; k < 3; ++k )
            {
                const vector dx = sp[surf[t][k]] - flatPoint[r];
                extent[r] = max(extent[r], mag(dx));
                flatResidual[r] = max(flatResidual[r], mag(dx & flatNormal[r]));
            }
        }
        label nFlat = 0;
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( flatRegion[r] && flatResidual[r] > 1e-5*max(extent[r], VSMALL) ) flatRegion[r] = 0;
            if( flatRegion[r] ) ++nFlat;
        }
        Info<< "Cut cells: " << nFlat << " of " << nSurfPatches << " surface patches are flat" << endl;
    }

    // ---- flat boundaries cut exactly. A flat patch with the whole surface
    // on one side of its plane (an inlet, an outlet, a periodic side, a
    // symmetry plane, a side of a box) is left out of the distance field.
    // The cells are cut by the other patches, continued straight past the
    // plane, and then clipped by the plane itself (clipMeshByPlane). The
    // boundary is then flat to rounding and its edge with every wall is
    // sharp, with no corner face left over. (Cut through the distance field,
    // the corner between the plane and a wall is cut off wherever the sharp
    // edge is not recovered, and the face across it has to be given to one
    // of the two: a dent in a periodic side or a tilted face on the wall.)
    auto& clipRegion = surface.clipRegion; clipRegion.assign(nSurfPatches, 0);
    auto& clipNormal = surface.clipNormal; clipNormal.assign(nSurfPatches, vector::zero);     // into the domain
    scalar& surfSize = surface.surfSize;
    {
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
        forAll(sp, i) { lo = min(lo, sp[i]); hi = max(hi, sp[i]); }
        surfSize = mag(hi - lo);
    }
    surface.clipTol = 1e-8*surfSize;
    label nBodiesThrough = 0, nFarEnds = 0;
    if( exactFlatBoundaries_ )
    {
        // A flat boundary with closed bodies sticking out through it: a body across a symmetry
        // plane, a wheel through the ground, a part through an outlet, the surfaces left as
        // they are, not trimmed against each other. The surface then lies on both sides of the
        // plane, and the patch used to go into the distance field like a wall. There the side
        // of a grid point goes by its nearest triangle, and that is wrong on both sides of the
        // plane: inside the body, a point nearer to the boundary than to the body's surface
        // takes the boundary's side and counts as flow, and past the boundary a point nearer to
        // the body takes the body's. (A sphere through the outlet of a box, cut cells without
        // layers: a pocket of cells inside the sphere and a shell round its part past the
        // outlet, 0.5 % too much volume and three times the body's area, on a mesh that passes
        // the mesh check. With layers the result hung on the layers closing the ring where the
        // two surfaces cross.) Cut by its plane, the boundary takes no part in the distance
        // field: the body alone decides the sides, on both sides of the plane, and the plane
        // cuts off what lies past it.
        // Only where it is plain that the patch belongs to the enclosure and the others are
        // bodies in it: the patch lies in one closed piece of the surface, all of it on one
        // side of the plane; every other piece that reaches past the plane is closed and
        // reaches back to the domain's side; part of each such body's surface lies inside the
        // enclosure; and the enclosure holds at least twice the share of the body's surface
        // that the body holds of the enclosure's. (The last tells the two apart where
        // both are closed and cross each other. A body over an edge or a corner of the domain
        // has a strip of two or three boundaries inside it, a small share of the enclosure,
        // and a quarter or more of its own surface inside the domain. A flat face of a body
        // that sticks out of a closed domain is the other way round: most of that body lies
        // inside the domain's piece, and next to nothing of the domain inside the body. A
        // second enclosure past the plane does not reach back.) The solid angle a closed
        // piece fills as seen from a point is 4 pi inside it and nothing outside, whichever
        // way its triangles face.
        // Such a body is oriented by its own volume, its triangles facing out of it
        // (cutDistanceField.H), not by the octree's inside and outside: the octree takes the
        // inside of a body that crosses the boundary for flow (the body's inside and the space
        // past the boundary share cubes where the two surfaces cross), and the votes of the
        // grid points inside the body then stand against those outside it (a sphere through
        // one boundary: 1036 votes to 605, the right way; over an edge between two: 2228 to
        // 2322, the wrong way, and the mesh had its walls 0.5 m from the sphere).
        auto solidAngle = [&](const label c, const point& x) -> scalar
        {
            scalar w = 0;
            for( label t = 0; t < nTri; ++t )
            {
                if( triComp[t] != c ) continue;
                const vector a = sp[surf[t][0]] - x, b = sp[surf[t][1]] - x, d = sp[surf[t][2]] - x;
                const scalar la = mag(a), lb = mag(b), ld = mag(d);
                const scalar den = la*lb*ld + (a & b)*ld + (b & d)*la + (d & a)*lb;
                w += triFlip[t]*2*std::atan2(a & (b ^ d), den);
            }
            return mag(w);
        };
        const scalar pi2 = 2*constant::mathematical::pi;
        // the share of piece a's area that lies inside the closed piece b (within b's bounds bMin, bMax)
        auto shareInside = [&](const label a, const label b, const point& bMin, const point& bMax) -> scalar
        {
            std::vector<label> tris;
            for( label t = 0; t < nTri; ++t ) if( triComp[t] == a ) tris.push_back(t);
            const label stride = max(label(1), label(tris.size()/400));
            scalar in = 0, all = 0;
            for( label i = 0; i < label(tris.size()); i += stride )
            {
                const labelledTri& tr = surf[tris[i]];
                const scalar ar = mag((sp[tr[1]] - sp[tr[0]]) ^ (sp[tr[2]] - sp[tr[0]]));
                const point x = (sp[tr[0]] + sp[tr[1]] + sp[tr[2]])/3.0;
                all += ar;
                if( x.x() < bMin.x() || x.y() < bMin.y() || x.z() < bMin.z()
                 || x.x() > bMax.x() || x.y() > bMax.y() || x.z() > bMax.z() ) continue;
                if( solidAngle(b, x) >= pi2 ) in += ar;
            }
            return all > VSMALL ? in/all : scalar(0);
        };
        auto& compEnclosure = surface.compEnclosure;       // (per body found here: its enclosing piece)
        std::unordered_map<unsigned long long, std::pair<scalar, scalar>> shares;  // (enclosure, body): the two shares
        auto bodiesThrough = [&](const label r, const scalar tol, vector& normalIn) -> bool
        {
            label own = -1;
            for( label t = 0; t < nTri; ++t )
            {
                if( surf[t].region() != r ) continue;
                if( own >= 0 && triComp[t] != own ) return false;
                own = triComp[t];
            }
            if( own < 0 || !compClosed[own] ) return false;
            std::vector<scalar> lo(nComp, GREAT), hi(nComp, -GREAT);
            for( label t = 0; t < nTri; ++t )
                for( label k = 0; k < 3; ++k )
                {
                    const scalar d = (sp[surf[t][k]] - flatPoint[r]) & flatNormal[r];
                    lo[triComp[t]] = min(lo[triComp[t]], d);
                    hi[triComp[t]] = max(hi[triComp[t]], d);
                }
            scalar side;
            if( lo[own] >= -tol ) side = 1;
            else if( hi[own] <= tol ) side = -1;
            else return false;
            std::vector<label> found;
            label nThrough = 0;
            for( label c = 0; c < nComp; ++c )
            {
                if( c == own ) continue;
                // (how far it reaches past the plane, and back to the domain's side)
                const scalar past = side > 0 ? -lo[c] : hi[c];
                const scalar back = side > 0 ? hi[c] : -lo[c];
                if( past <= tol ) continue;
                if( !compClosed[c] || back <= tol ) return false;
                // the share of the body's surface inside the enclosure, and of the
                // enclosure's inside the body (by the centres of up to 400 triangles
                // of each, weighted by area; the same for every boundary of the pair)
                const unsigned long long key = (static_cast<unsigned long long>(own) << 32) | static_cast<unsigned long long>(c);
                auto it = shares.find(key);
                if( it == shares.end() )
                {
                    point cMin(GREAT, GREAT, GREAT), cMax(-GREAT, -GREAT, -GREAT);
                    for( label t = 0; t < nTri; ++t )
                        if( triComp[t] == c )
                            for( label k = 0; k < 3; ++k ) { cMin = min(cMin, sp[surf[t][k]]); cMax = max(cMax, sp[surf[t][k]]); }
                    const scalar shareC = shareInside(c, own, point(-GREAT, -GREAT, -GREAT), point(GREAT, GREAT, GREAT));
                    const scalar shareOwn = shareInside(own, c, cMin, cMax);
                    it = shares.emplace(key, std::make_pair(shareC, shareOwn)).first;
                }
                // (part of the body lies inside the enclosure, on the domain's side)
                if( it->second.first <= 0 || it->second.second > 0.5*it->second.first ) return false;
                found.push_back(c);
                ++nThrough;
            }
            if( !nThrough ) return false;
            normalIn = side*flatNormal[r];
            for( const label c : found ) compEnclosure[c] = own;
            return true;
        };
        // The far end of a body that sticks out through the enclosing piece (the flat end of a
        // bar through a curved wall, a patch of its own): the whole surface lies on one side of
        // it, but it bounds nothing, and cut by its plane it kept the body from being found
        // (cutDistanceField.H takes a piece with such a boundary for the enclosing one). A bar
        // through a spherical boundary, its far end a patch of its own, cut cells without
        // layers: 1 557 boundary faces off the surface, the farthest 0.45 from it, and 6.5 % of
        // the volume gone, on a mesh that passes the mesh check; release 2.0.0 the same. So not
        // a patch of a closed piece that sticks out through another closed piece (by the
        // shares above, that piece the enclosure), with the patch itself past that piece.
        std::vector<point> pieceMin(nComp, point(GREAT, GREAT, GREAT)), pieceMax(nComp, point(-GREAT, -GREAT, -GREAT));
        for( label t = 0; t < nTri; ++t )
            for( label k = 0; k < 3; ++k )
            {
                pieceMin[triComp[t]] = min(pieceMin[triComp[t]], sp[surf[t][k]]);
                pieceMax[triComp[t]] = max(pieceMax[triComp[t]], sp[surf[t][k]]);
            }
        auto farEndOfBody = [&](const label r) -> bool
        {
            label own = -1;
            std::vector<label> mine;
            for( label t = 0; t < nTri; ++t )
            {
                if( surf[t].region() != r ) continue;
                if( own >= 0 && triComp[t] != own ) return false;
                own = triComp[t];
                mine.push_back(t);
            }
            if( own < 0 || !compClosed[own] ) return false;
            const point& oMin = pieceMin[own];
            const point& oMax = pieceMax[own];
            for( label c = 0; c < nComp; ++c )
            {
                if( c == own || !compClosed[c] ) continue;
                const point& cMin = pieceMin[c];
                const point& cMax = pieceMax[c];
                // (apart; or the other piece within the bounds of this one: a body in its enclosure)
                if( cMin.x() > oMax.x() || cMax.x() < oMin.x() || cMin.y() > oMax.y() || cMax.y() < oMin.y()
                 || cMin.z() > oMax.z() || cMax.z() < oMin.z() ) continue;
                if( cMin.x() >= oMin.x() && cMax.x() <= oMax.x() && cMin.y() >= oMin.y() && cMax.y() <= oMax.y()
                 && cMin.z() >= oMin.z() && cMax.z() <= oMax.z() ) continue;
                // the patch itself past that piece (by the centres of up to 64 of its triangles)
                bool inside = false;
                const label stride = max(label(1), label(mine.size()/64));
                for( label i = 0; i < label(mine.size()) && !inside; i += stride )
                {
                    const labelledTri& tr = surf[mine[i]];
                    const point x = (sp[tr[0]] + sp[tr[1]] + sp[tr[2]])/3.0;
                    if( x.x() < cMin.x() || x.y() < cMin.y() || x.z() < cMin.z()
                     || x.x() > cMax.x() || x.y() > cMax.y() || x.z() > cMax.z() ) continue;
                    inside = solidAngle(c, x) >= pi2;
                }
                if( inside ) continue;
                const unsigned long long key = (static_cast<unsigned long long>(c) << 32) | static_cast<unsigned long long>(own);
                auto it = shares.find(key);
                if( it == shares.end() )
                {
                    const scalar shareBody = shareInside(own, c, cMin, cMax);
                    const scalar shareEncl = shareBody > 0 ? shareInside(c, own, oMin, oMax) : scalar(0);
                    it = shares.emplace(key, std::make_pair(shareBody, shareEncl)).first;
                }
                if( it->second.first > 0 && it->second.second <= 0.5*it->second.first ) return true;
            }
            return false;
        };
        for( label r = 0; r < nSurfPatches && nClipPlanes < 32; ++r )
        {
            if( !flatRegion[r] || (offsetLayers && layeredRegion[r]) ) continue;
            // nor a patch in the plane of a layered flat wall (the slip floor
            // ahead of a flat plate): the layers end over it, and cut by the
            // plane their rounded front end is a knife edge on the floor
            // (flat plate: cells there that only absorbing could remove, a
            // second attempt, the floor 3 % short)
            if( offsetLayers )
            {
                bool beside = false;
                for( label q = 0; q < nSurfPatches && !beside; ++q )
                    beside = q != r && flatRegion[q] && layeredRegion[q]
                          && mag(flatNormal[q] & flatNormal[r]) > 1 - 1e-8
                          && mag((flatPoint[q] - flatPoint[r]) & flatNormal[r]) <= 1e-6*surfSize;
                if( beside ) continue;
            }
            scalar lo = GREAT, hi = -GREAT;
            for( label t = 0; t < nTri; ++t )
                for( label k = 0; k < 3; ++k )
                {
                    const scalar d = (sp[surf[t][k]] - flatPoint[r]) & flatNormal[r];
                    lo = min(lo, d);
                    hi = max(hi, d);
                }
            const scalar tol = max(10*flatResidual[r], 1e-6*surfSize);
            if( lo >= -tol || hi <= tol )
            {
                if( farEndOfBody(r) ) { ++nFarEnds; continue; }
                clipNormal[r] = lo >= -tol ? flatNormal[r] : vector(-flatNormal[r]);
            }
            else if( bodiesThrough(r, tol, clipNormal[r]) ) ++nBodiesThrough;
            else continue;                  // the surface lies on both sides: an ordinary patch
            clipRegion[r] = 1;
            cutRegion[r] = false;
            ++nClipPlanes;
        }
        if( nClipPlanes )
        {
            std::unordered_map<unsigned long long, char> kind;       // 1 clipped, 2 other, 3 both
            for( label t = 0; t < nTri; ++t )
            {
                const label r = surf[t].region();
                clipTri[t] = (r >= 0 && r < nSurfPatches && clipRegion[r]) ? 1 : 0;
                for( label k = 0; k < 3; ++k )
                    kind[edgeKey(surf[t][k], surf[t][(k + 1) % 3])] |= clipTri[t] ? 1 : 2;
            }
            for( const auto& kv : kind )
                if( kv.second == 3 )
                {
                    seamEdge.insert(kv.first);
                    seamVertex[label(kv.first >> 32)] = 1;
                    seamVertex[label(kv.first & 0xffffffffULL)] = 1;
                }
            // the sharp edges of the walls that end on a seam (seamWedgeAt):
            // an edge between two triangles of the walls that turn by more
            // than 20 degrees across it, with an end on a seam; at a vertex
            // where several end, the sharpest
            {
                std::unordered_map<unsigned long long, std::pair<label, label>> wallsAt;
                for( label t = 0; t < nTri; ++t )
                {
                    if( clipTri[t] ) continue;
                    for( label k = 0; k < 3; ++k )
                    {
                        const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                        if( !seamVertex[a] && !seamVertex[b] ) continue;
                        const unsigned long long key = edgeKey(a, b);
                        if( seamEdge.count(key) ) continue;
                        const auto ins = wallsAt.emplace(key, std::make_pair(t, label(-1)));
                        if( !ins.second ) ins.first->second.second = ins.first->second.second == -1 ? t : label(-2);
                    }
                }
                std::unordered_map<label, scalar> sharpest;
                for( const auto& kv : wallsAt )
                {
                    const label t1 = kv.second.first, t2 = kv.second.second;
                    if( t2 < 0 ) continue;
                    const label ends[2] = {label(kv.first >> 32), label(kv.first & 0xffffffffULL)};
                    for( label k = 0; k < 2; ++k )
                    {
                        const label v = ends[k], u = ends[1 - k];
                        if( !seamVertex[v] ) continue;
                        vector e = sp[u] - sp[v];
                        if( mag(e) <= VSMALL ) continue;
                        e /= mag(e);
                        auto across = [&](const label t, vector& m) -> bool
                        {
                            label o = -1;
                            for( label j = 0; j < 3; ++j ) if( surf[t][j] != v && surf[t][j] != u ) o = surf[t][j];
                            if( o < 0 ) return false;
                            vector r = sp[o] - sp[v];
                            r -= (r & e)*e;
                            if( mag(r) <= 1e-12*surfSize ) return false;
                            m = -r/mag(r);
                            return true;
                        };
                        surfaceData::seamWedge w;
                        if( !across(t1, w.m1) || !across(t2, w.m2) ) continue;
                        // (1: the two walls lie on each other, a plate; -1: one continues the other)
                        const scalar c = w.m1 & w.m2;
                        if( c <= -0.9397 ) continue;
                        const auto sIt = sharpest.find(v);
                        if( sIt != sharpest.end() && sIt->second >= c ) continue;
                        sharpest[v] = c;
                        w.t1 = t1; w.t2 = t2;
                        surface.seamWedges[v] = w;
                    }
                }
            }
            surface.buildNormals();
        }
        Info<< "Cut cells: " << nClipPlanes << " flat boundaries are cut exactly by their plane";
        if( nBodiesThrough )
            Info<< " (" << nBodiesThrough << " of them with closed bodies sticking out through them, left untrimmed in the"
                << " surface: what lies past the boundary is cut away)";
        if( !surface.seamWedges.empty() )
            Info<< "; " << label(surface.seamWedges.size()) << " sharp edges of the other patches end on one"
                << " (their two walls are continued past it, each in its own plane)";
        if( nFarEnds )
            Info<< "; " << nFarEnds << " more flat patches have the whole surface on one side and are not cut by their plane:"
                << " each is the far end of a closed body that sticks out through the enclosing piece";
        Info<< endl;
    }

    // ---- layers in a gap. A layer of constant thickness closes a gap that
    // is narrower than the layers of its walls (Rotor37: a 0.45 mm stack on
    // the casing against a tip clearance of 0.35 to 0.87 mm left no cell on
    // the blade tip at all). So where two walls face each other across a gap
    // the layers of each take at most the share gapShare of it: at x, with
    // dL to the layered wall and dK to the wall it must keep clear of, the
    // thickness is min(T, kappa dK), kappa = share/(1 - share), which puts
    // the layers' outer edge at dL = share (dL + dK). Beside the gap dK
    // grows with the distance to it, so the thickness returns to T at the
    // slope kappa.
    // Which walls: pairs of patches found facing each other within reach
    // (below, once the surface is oriented). A patch also keeps clear of the
    // partners of the patches it touches: the layer of a blade's side rounds
    // the tip edge, and that roll must fit under the casing too. Walls that
    // meet in a corner do not face each other and keep their full layers.
    // Flat patches that are neither layered nor walls (periodic sides,
    // inlets, outlets) are not walls to keep clear of. Two parts of the same
    // patch that face each other are not seen.
    // Such an open boundary has the flow on one side of its plane only. A
    // flat patch with flow on both sides of its plane (by the octree's
    // inside cells) lies inside the domain, whatever its type says: a
    // surface read from an STL file has no patch types, and a flat blade
    // tip under a casing was taken for an open boundary there; the
    // casing's layers then filled the gap and the tip was not in the mesh.
    // Such a patch is looked at when gaps are found (gapFacing); for the
    // layer columns it stays what its type says (gapPartner), as before.
    surface.gapKappa =
        (offsetLayers && layerGapShare_ > 0 && layerGapShare_ < 1) ? layerGapShare_/(1 - layerGapShare_) : 0;
    boolList& gapPartner = surface.gapPartner; gapPartner = boolList(surf.patches().size(), true);
    forAll(gapPartner, r)
        if( flatRegion[r] && !layeredRegion[r] && surf.patches()[r].geometricType() != "wall" ) gapPartner[r] = false;
    // gapFacing: the patches looked at when the walls that face each other across a gap are found:
    // the gap partners, and the flat patches left out above that have flow on both sides of their plane
    boolList& gapFacing = surface.gapFacing; gapFacing = gapPartner;
    {
        std::vector<label> open;
        forAll(gapPartner, r)
            if( r < nSurfPatches && !gapPartner[r] ) open.push_back(r);
        if( !open.empty() )
        {
            std::vector<char> above(open.size(), 0), below(open.size(), 0);
            const boundBox& rb = octree_.rootBox();
            const label nLeaves = octree_.numberOfLeaves();
            for( label l = 0; l < nLeaves; ++l )
            {
                const meshOctreeCubeBasic& leaf = octree_.returnLeaf(l);
                if( !(leaf.cubeType() & meshOctreeCubeBasic::INSIDE) ) continue;
                const point c = leaf.centre(rb);
                const scalar h = leaf.size(rb);
                for( size_t k = 0; k < open.size(); ++k )
                {
                    const scalar d = (c - flatPoint[open[k]]) & flatNormal[open[k]];
                    if( d > h ) above[k] = 1; else if( d < -h ) below[k] = 1;
                }
            }
            for( size_t k = 0; k < open.size(); ++k )
                if( above[k] && below[k] ) gapFacing[open[k]] = true;
        }
    }
    surface.keepClear.assign(nSurfPatches, boolList(surf.patches().size(), false));
    surface.hasKeepClear.assign(nSurfPatches, 0);
    // (the knife edges and the concave edges, surfaceData in cutCellStages.H,
    // are found in cutDistanceField.H once the surface is oriented)

    // grid points close to an exactly cut flat boundary are pushed off its
    // plane (as they are pushed off the surface below), so no slab thinner
    // than the push distance is left; points past a plane are marked
    auto& beyondPlane = grid.beyondPlane; beyondPlane.assign(nPoints, 0);
    if( nClipPlanes )
    {
        label nPlanePushed = 0;
        for( label p = 0; p < nPoints; ++p )
            for( label r = 0; r < nSurfPatches; ++r )
            {
                if( !clipRegion[r] ) continue;
                scalar d = (points[p] - flatPoint[r]) & clipNormal[r];
                const scalar lim = snapFraction_*hP[p];
                // (a point on the plane stays on it: a grid that ends at
                // the plane must not be drawn inside it)
                if( mag(d) <= 1e-6*hP[p] ) { points[p] -= d*clipNormal[r]; continue; }
                if( mag(d) < lim )
                {
                    const scalar to = d >= 0 ? lim : -lim;
                    points[p] += (to - d)*clipNormal[r];
                    d = to;
                    ++nPlanePushed;
                }
                if( d < 0 ) beyondPlane[p] = 1;
            }
        Info<< "Cut cells: " << nPlanePushed << " points closer than " << snapFraction_
            << " x local size pushed off the exactly cut flat boundaries" << endl;
    }
}
