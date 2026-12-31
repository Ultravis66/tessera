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
    searchTree_(octree_),
    surf(octree_.surface()),
    sp(surf.points()),
    triEdges(surf.facetEdges()),
    edgeTris(surf.edgeFacets()),
    nTri(surf.size()),
    nSurfPatches(surf.patches().size()),
    layerEdgeSlope_(mesher.layerEdgeSlope_),
    layerRimClear_(mesher.layerRimClear_)
{}


// ---- surface normals: face, angle-weighted vertex, edge pseudo-normals,
// with each patch oriented into the domain

void cutCellMesher::surfaceData::buildNormals()
{
    const VRWGraph& vertexTris = surf.pointFacets();
    const label nVertices = label(vn.size()), nEdges = edgeTris.size();
    en.resize(nEdges);
    enHas.resize(nEdges);
    // The sums at a vertex and at an edge run over its triangles in ascending
    // order, as one loop over the triangles adds them: the same to the last
    // digit with any number of threads. (A triangle that has the vertex or
    // the edge twice is in the row twice, one after the other.)
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested())
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for( label t = 0; t < nTri; ++t )
        {
            const labelledTri& tri = surf[t];
            vector n = (sp[tri[1]] - sp[tri[0]]) ^ (sp[tri[2]] - sp[tri[0]]);
            n *= triFlip[t]*compOrient[triComp[t]]/max(mag(n), VSMALL);
            fn[t] = n;
        }
        # ifdef USE_OMP
        # pragma omp for schedule(static) nowait
        # endif
        for( label v = 0; v < nVertices; ++v )
        {
            vector sum = vector::zero;
            const label nAt = v < vertexTris.size() ? vertexTris.sizeOfRow(v) : 0;
            for( label i = 0, before = -1; i < nAt; ++i )
            {
                const label t = vertexTris(v, i);
                if( t == before || clipTri[t] ) continue;
                before = t;
                const labelledTri& tri = surf[t];
                for( label k = 0; k < 3; ++k )
                {
                    if( tri[k] != v ) continue;
                    const vector e1 = sp[tri[(k + 1) % 3]] - sp[tri[k]];
                    const vector e2 = sp[tri[(k + 2) % 3]] - sp[tri[k]];
                    const scalar c = (e1 & e2)/max(mag(e1)*mag(e2), VSMALL);
                    sum += std::acos(max(scalar(-1), min(scalar(1), c)))*fn[t];
                }
            }
            vn[v] = sum;
        }
        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        for( label e = 0; e < nEdges; ++e )
        {
            vector sum = vector::zero;
            char has = 0;
            forAllRow(edgeTris, e, i)
            {
                const label t = edgeTris(e, i);
                if( clipTri[t] ) continue;
                sum += fn[t];
                has = 1;
            }
            en[e] = sum;
            enHas[e] = has;
        }
    }
}

vector cutCellMesher::surfaceData::pseudoNormal(const label t, const label feature) const
{
    const labelledTri& tri = surf[t];
    switch( feature )
    {
        case 1: case 2: case 3:
        {
            const label e = triEdges(t, feature - 1);
            return enHas[e] ? en[e] : fn[t];
        }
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
// t is the triangle nearest to x. Where its part has grown over itself (a gap
// in the part that was sealed), x is asked of that part as well.
bool cutCellMesher::surfaceData::insideOtherBody(const point& x, const label t) const
{
    const label own = triComp[t];
    if( maybeHidden[t] == 2 )
    {
        // (Normals into the fluid: a body has them facing out, and is entered with the solid angle positive. A piece that
        // encloses the domain has the fluid inside, where it is negative; grown over itself it comes to nought or more.)
        const scalar w = compOrient[own]*signedWinding(own, x);
        if( compBody[own] ? w > 0.5 : w > -0.5 ) return true;
    }
    for( label c = 0; c < nComp; ++c )
    {
        if( c == own || !compBody[c] ) continue;
        if( x.x() < compMin[c].x() || x.y() < compMin[c].y() || x.z() < compMin[c].z()
         || x.x() > compMax[c].x() || x.y() > compMax[c].y() || x.z() > compMax[c].z() ) continue;
        // (By the tree over its triangles where it has one, and triangle by
        // triangle where that comes near a half. A turbine of 59 touching
        // parts took minutes for this, each triangle of a part for each
        // point within its bounds.)
        if( compWind[c] )
        {
            const scalar w = pieceWinding(c, x);
            if( w > 0.6 ) return true;
            if( w < 0.4 ) continue;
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
    if( compWind[c] || compTris[c].empty() ) return;
    auto& kept = keptWind();
    if( c < label(kept.size()) && kept[c] ) { compWind[c] = kept[c]; return; }
    const std::shared_ptr<pieceWindingTree> made = std::make_shared<pieceWindingTree>();
    pieceWindingTree& tree = *made;
    tree.order = compTris[c];
    std::vector<label>& order = tree.order;
    const label n = order.size();
    const int nt = n < 5000 ? 1 : threadBudget::requested();
    // (centre and area of the triangle at each place in the order, moved with it)
    struct item { point cen; vector area; label t; };
    std::vector<item> items(n);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nt) schedule(static)
    # endif
    for( label i = 0; i < n; ++i )
    {
        const label t = order[i];
        items[i].t = t;
        items[i].cen = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0;
        items[i].area = (0.5*triFlip[t])*((sp[surf[t][1]] - sp[surf[t][0]]) ^ (sp[surf[t][2]] - sp[surf[t][0]]));
    }
    // (a group of m triangles has the same number of groups in it wherever it lies, so each knows its place in the
    // list, and the groups of a level are made at once)
    std::map<label, label> groupsIn;
    std::function<label(label)> groups = [&](const label m) -> label
    {
        if( m <= 8 ) return 1;
        const auto it = groupsIn.find(m);
        if( it != groupsIn.end() ) return it->second;
        const label k = 1 + groups(m/2) + groups(m - m/2);
        return groupsIn[m] = k;
    };
    tree.nodes.resize(groups(n));
    groupsIn[0] = 1;                                        // (stands for all of 8 or fewer)
    struct openGroup { label id, first, last; };
    const auto build = [&](const label id, const label first, const label last, openGroup* halves)
    {
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT), c0(vector::zero);
        vector dipole(vector::zero);
        scalar areaSum = 0;
        for( label i = first; i < last; ++i )
        {
            const item& it = items[i];
            const scalar ar = mag(it.area);
            c0 += ar*it.cen; areaSum += ar; dipole += it.area;
            lo = min(lo, it.cen); hi = max(hi, it.cen);
        }
        c0 = areaSum > VSMALL ? point(c0/areaSum) : point(0.5*(lo + hi));
        scalar r2 = 0;
        for( label i = first; i < last; ++i )
            for( label k = 0; k < 3; ++k ) r2 = max(r2, magSqr(sp[surf[items[i].t][k]] - c0));
        label left = -1, right = -1;
        if( last - first > 8 )
        {
            const vector ext = hi - lo;
            const direction ax = (ext.x() >= ext.y() && ext.x() >= ext.z()) ? 0 : (ext.y() >= ext.z() ? 1 : 2);
            const label mid = (first + last)/2;
            std::nth_element(items.begin() + first, items.begin() + mid, items.begin() + last,
                [&](const item& s, const item& q) { return s.cen[ax] < q.cen[ax]; });
            left = id + 1;
            right = left + groupsIn.at(mid - first > 8 ? mid - first : label(0));
            halves[0] = openGroup{left, first, mid};
            halves[1] = openGroup{right, mid, last};
        }
        pieceWindingTree::node& nd = tree.nodes[id];
        nd.c = c0; nd.r2 = r2; nd.dipole = dipole; nd.first = first; nd.last = last; nd.left = left; nd.right = right;
    };
    std::vector<openGroup> open(1, openGroup{0, 0, n}), below;
    while( !open.empty() )
    {
        const label nOpen = open.size();
        below.assign(2*nOpen, openGroup{-1, 0, 0});
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nt) schedule(dynamic, 1 + nOpen/2000) if( nt > 1 && nOpen > 1 )
        # endif
        for( label i = 0; i < nOpen; ++i ) build(open[i].id, open[i].first, open[i].last, &below[2*i]);
        open.clear();
        for( const openGroup& g : below ) if( g.id >= 0 ) open.push_back(g);
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nt) schedule(static)
    # endif
    for( label i = 0; i < n; ++i ) order[i] = items[i].t;
    compWind[c] = made;
    if( c < label(kept.size()) ) kept[c] = made;
}

// (signed: the turns of the piece's triangles as the votes have them face)
scalar cutCellMesher::surfaceData::signedWinding(const label c, const point& x) const
{
    if( !compWind[c] ) return 0;
    const pieceWindingTree& tree = *compWind[c];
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
    return w/(4*constant::mathematical::pi);
}

scalar cutCellMesher::surfaceData::pieceWinding(const label c, const point& x) const
{
    return mag(signedWinding(c, x));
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
            if( !past && compWind[e] )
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
    if( hiddenActive && s >= 0 && maybeHidden[tri] && insideOtherBody(p, tri) ) return -d;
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
    for( const label x : E ) if( t <= keT0[x] + keLen[x] ) { e = x; break; }
    const vector ab = keB[e] - keA[e];
    const scalar u = max(scalar(0), min(scalar(1), (t - keT0[e])/max(keLen[e], VSMALL)));
    return keA[e] + (keFlip[e] ? 1 - u : u)*ab;
}

// The share of x along edge e of a fan in blocks. Where the line of sharp edges turns at a vertex and no
// other sharp edge ends there (a rim of many sides, a round rim), the plane across the line at the vertex
// halves the turn, and the planes between the two ends of an edge turn from the one to the other: the
// plane at share u goes through the edge's point there, square to the axis of the fan's frame there
// (the mean of the two ends' axes by u, as the frame's normals are). The share of x is the u whose plane
// x lies on; e becomes the edge of the line between whose end planes x lies.
// (The share was the foot of the perpendicular on the edge, held at the edge's ends. Beyond the end of
// each edge, on the outer side of the turn, lies a wedge of space as wide as the turn: 52 mm at the
// layers' outer edge 0.1 m from a rim that turns by 30 degrees, four cells of 12.5 mm. Every point in
// it had the vertex as its foot and the vertex's place along the line, so the place along the line
// stood still across the wedge, and a point made where an edge of the cut crossed a plane of the
// lattice, at the share of the edge that its ends' places gave, stood far from that plane.)
void cutCellMesher::surfaceData::fanShare(label& e, const point& x, scalar& u, scalar& beyond) const
{
    beyond = 0;
    for( label hop = 0; ; ++hop )
    {
        const vector ab = keB[e] - keA[e];
        const scalar len2 = max(ab & ab, VSMALL);
        const scalar uRaw = ((x - keA[e]) & ab)/len2;
        if( keFan[e] != 2 || !fanTurns(e) )
        {
            u = max(scalar(0), min(scalar(1), uRaw));
            beyond = (uRaw - u)*std::sqrt(len2);
            return;
        }
        const vector& xa = keAxA[e]; const vector& xb = keAxB[e];
        // (the axes point along the edge or against it)
        const scalar s = (ab & (xa + xb)) < 0 ? -1 : 1;
        const scalar p = s*((x - keA[e]) & xa), q = s*((x - keB[e]) & xb);
        if( p < 0 || q > 0 )
        {
            // before the plane at a, or beyond the plane at b (both: beyond where the planes meet, on the
            // inner side of the turn; the nearer end by the perpendicular)
            const bool atA = (p < 0 && q > 0) ? uRaw < 0.5 : p < 0;
            const label en = atA ? keTurnA[e] : keTurnB[e];
            if( en >= 0 && keFan[en] == 2 && hop < 6 && !(p < 0 && q > 0) ) { e = en; continue; }
            u = atA ? 0 : 1;
            beyond = (uRaw - u)*std::sqrt(len2);
            return;
        }
        // (x - a - u ab) . ((1 - u) xa + u xb) = 0: c0 + c1 u + c2 u^2, c0 >= 0 at u = 0 and <= 0 at u = 1
        const scalar al = s*(ab & xa), be = s*(ab & xb);
        const scalar c0 = p, c1 = s*((x - keA[e]) & xb) - p - al, c2 = al - be;
        scalar r = -1;
        if( mag(c2) > 1e-12*(mag(c1) + mag(c0)) )
        {
            const scalar disc = c1*c1 - 4*c2*c0;
            if( disc >= 0 )
            {
                const scalar sq = std::sqrt(disc);
                const scalar h = -0.5*(c1 + (c1 >= 0 ? sq : -sq));
                const scalar r1 = h/c2, r2 = mag(h) > VSMALL ? c0/h : r1;
                if( r1 >= -1e-9 && r1 <= 1 + 1e-9 ) r = r1;
                if( r2 >= -1e-9 && r2 <= 1 + 1e-9 && (r < 0 || mag(r2 - uRaw) < mag(r - uRaw)) ) r = r2;
            }
        }
        else if( mag(c1) > VSMALL ) r = -c0/c1;
        if( !(r >= -1e-9 && r <= 1 + 1e-9) )
        {
            // (by halving: the sign changes between the ends)
            scalar lo = 0, hi = 1;
            for( label i = 0; i < 60; ++i )
            {
                const scalar m = 0.5*(lo + hi);
                if( c0 + m*(c1 + m*c2) >= 0 ) lo = m; else hi = m;
            }
            r = 0.5*(lo + hi);
        }
        u = max(scalar(0), min(scalar(1), r));
        return;
    }
}

// the edge of e's line and the share along it at place t of the line
void cutCellMesher::surfaceData::lineAt(label& e, const scalar t, scalar& u, scalar& beyond) const
{
    beyond = 0;
    const scalar L = keLineLength[keLine[e]];
    for( label hop = 0; ; ++hop )
    {
        const scalar len = max(keLen[e], VSMALL);
        scalar w = t - keT0[e];
        // (a closed line: the turn on which the place lies nearest this edge)
        if( L > 0 ) w -= L*std::floor((w - 0.5*len)/L + 0.5);
        if( w < 0 || w > len )
        {
            const bool low = w < 0;
            // (the end of the edge towards the start of the line is b on an edge that runs against it)
            const label en = (low != bool(keFlip[e])) ? keTurnA[e] : keTurnB[e];
            if( en >= 0 && keFan[en] == 2 && hop < 12 ) { e = en; continue; }
            u = (low != bool(keFlip[e])) ? 0 : 1;
            beyond = low ? w : w - len;
            return;
        }
        u = keFlip[e] ? 1 - w/len : w/len;
        return;
    }
}

// the place of x round the fan of edge e in bands, by that frame (0: the
// normal of wall 1, keLineBands: of wall 2), and along the line in steps
void cutCellMesher::surfaceData::fanPlace(const label e0, const point& x, scalar& bands, scalar& steps) const
{
    label e = e0;
    scalar u, held;
    fanShare(e, x, u, held);
    const vector ab = keB[e] - keA[e];
    const label line = keLine[e];
    steps = (keT0[e] + (keFlip[e] ? 1 - u : u)*keLen[e])/keLineStep[line];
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
scalar cutCellMesher::surfaceData::lineParam(const label e0, const point& x) const
{
    if( keFan[e0] == 2 && fanTurns(e0) )
    {
        // (a fan in blocks on a line that turns: between the planes that halve the turns, and beyond
        // the end of the line as on a straight one)
        label e = e0;
        scalar u, beyond;
        fanShare(e, x, u, beyond);
        // (beyond the end of the line: by the measure of its last edge)
        const scalar len = keLen[e], past = beyond*len/max(mag(keB[e] - keA[e]), VSMALL);
        return keT0[e] + (keFlip[e] ? (1 - u)*len - past : u*len + past);
    }
    const label e = e0;
    const vector ab = keB[e] - keA[e];
    const scalar u = ((x - keA[e]) & ab)/max(ab & ab, VSMALL);
    return keT0[e] + (keFlip[e] ? 1 - u : u)*keLen[e];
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

// the knife edge with a fan a point of the wall lies on (within tol), or -1
label cutCellMesher::surfaceData::fanEdgeAt(const point& foot, const scalar tol) const
{
    if( keA.empty() ) return -1;
    const vector g = (foot - keOrigin)/keCell;
    const auto it = keGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == keGrid.end() ) return -1;
    label best = -1; scalar bestD = tol;
    for( const label e : it->second )
    {
        if( !keFan[e] ) continue;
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
        if( !have ) out.push_back(std::make_pair(keLine[e], keT0[e] + (keFlip[e] ? 1 - u : u)*keLen[e]));
    }
}

// The same values on both sides of a triangle edge. Using the value at
// the triangle centre throughout would put steps in the offset surface.
scalar cutCellMesher::surfaceData::partLimit(const point& foot, const label tri, const scalar T) const
{
    if( partCap.empty() || tri < 0 || tri >= nTri ) return T;
    const labelledTri& t = surf[tri];
    if( min(partCap[t[0]], min(partCap[t[1]], partCap[t[2]])) >= T ) return T;
    const point& a = sp[t[0]];
    const vector b = sp[t[1]] - a, c = sp[t[2]] - a, n = b ^ c;
    const scalar area2 = magSqr(n);
    if( area2 <= VSMALL ) return T;
    const scalar u = max(scalar(0), (((foot - a) ^ c) & n)/area2);
    const scalar v = max(scalar(0), ((b ^ (foot - a)) & n)/area2);
    return min(T, max(scalar(0), 1 - u - v)*partCap[t[0]] + u*partCap[t[1]] + v*partCap[t[2]]);
}

scalar cutCellMesher::surfaceData::limitedThickness(const point& x, const point& foot, const label tri, const label pl) const
{
    // (the least of several limits. The clearance to the walls across a gap comes last, being the only one that
    // costs a search: that need reach no farther than where it would still be the least, and it is left out where
    // the others leave less than the tenth that this one never goes below)
    const scalar full = thick[pl];
    scalar T = full;
    if( rtCell > 0 ) T = retreatLimit(foot, T, full);
    if( rmCell > 0 ) T = rimLimit(foot, T, full);
    T = edgeLimit(foot, partLimit(foot, tri, T));
    if( hasKeepClear[pl] && T > 0.1*full )
    {
        point q; scalar d2; label t2, r2;
        octree_.findNearestSurfacePointWithin(q, d2, t2, r2, x, T/gapKappa, &keepClear[pl]);
        if( r2 >= 0 ) T = min(T, max(gapKappa*std::sqrt(d2), 0.1*full));
    }
    return T;
}

// Where the last mesh could not keep its layers they are a tenth as thick,
// out to the height they had there, and grow from that by knifeEdgeSlope
// times the distance beyond it. Where they failed again although they were
// thinned there (boundaryLayers/retreatClear) they are taken away: none
// within the place's radius (rtClear), growing by knifeEdgeSlope beyond.
scalar cutCellMesher::surfaceData::retreatLimit
(
    const point& foot, const scalar T, const scalar T0, scalar* cell
) const
{
    if( cell ) *cell = GREAT;
    if( rtCell <= 0 ) return T;
    const vector g = (foot - rtOrigin)/rtCell;
    const auto it = rtGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == rtGrid.end() ) return T;
    scalar best = T;
    for( const label e : it->second )
    {
        // Compare the thickness after applying the floor. An overlapping
        // coarser retreat may win on distance but lose on thickness.
        const bool clear = rtClear[e] > 0;
        const scalar radius = clear ? rtClear[e] : rtDepth[e];
        const scalar floor = clear ? 0.02*T0 : max(min(0.1*T0, 0.4*rtH[e]), rtKeep[e]);
        const scalar limit = max(floor, layerEdgeSlope_*max(scalar(0), mag(foot - rtAt[e]) - radius));
        if( limit < best || (cell && limit == best && rtH[e] < *cell) )
        {
            best = limit;
            if( cell ) *cell = rtH[e];
        }
    }
    return best;
}

// The same distance and clearance as rimLimit, restricted to a failed
// sharp taper. The other rims must keep their straight cut across the
// patch junction. A margin is only for rejecting distant grid edges.
bool cutCellMesher::surfaceData::nearTaper(const point& x, scalar margin, label tri) const
{
    if( taperPiece.empty() || rmCell <= 0 || taperBoxes.empty() ) return false;
    const vector g = (x - rmOrigin)/rmCell;
    const unsigned long long key = keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z())));
    const size_t box = taperBox(key);
    if( !(taperBoxes[box >> 6] >> (box & 63) & 1) ) return false;
    const auto it = rmGrid.find(key);
    if( it == rmGrid.end() ) return false;
    for( const label e : it->second )
    {
        if( e >= label(taperPiece.size()) || (tri >= 0 && triComp[tri] != taperPiece[e]) ) continue;
        const vector ab = rmB[e] - rmA[e];
        const scalar u = max(scalar(0), min(scalar(1), ((x - rmA[e]) & ab)/max(magSqr(ab), VSMALL)));
        if( magSqr(x - (rmA[e] + u*ab)) <= sqr(rmClear[e] + margin) ) return true;
    }
    return false;
}

bool cutCellMesher::surfaceData::bareTaper(const point& x) const
{
    point foot; label t;
    if( rawSigned(x, foot, t) >= GREAT || t < 0 ) return false;
    const label r = surf[t].region();
    return layeredRegion[r] && nearTaper(foot, 0, t) && thinnedOut(foot, r, t);
}

// The distance field continues across a symmetry plane but the input
// triangles end there. Intersect the last parallel section just inside
// the plane, then translate the cuts back before the exact plane clip.
vector cutCellMesher::surfaceData::taperShift(const point& x, scalar h) const
{
    if( taperAtPlane )
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( !clipRegion[r] || surf.patches()[r].geometricType() != "symmetryPlane" ) continue;
            const scalar d = (x - flatPoint[r]) & clipNormal[r];
            if( d < 1e-5*h && d > -2*h ) return (1e-5*h - d)*clipNormal[r];
        }
    return vector::zero;
}

// Towards an edge where the layered wall ends at a sharp convex edge with a
// wall that has no layers, the layers thin to nothing: none within
// rimClearCells cells of the edge (rmClear), growing from there by
// knifeEdgeSlope times the distance. (boundaryLayers/rimClearCells 0: a
// tenth at the edge itself, growing by that slope from it, as before.)
scalar cutCellMesher::surfaceData::rimLimit(const point& foot, const scalar T, const scalar T0) const
{
    if( rmBoxes.empty() ) return T;
    scalar best = T;
    // (a rim limits the layers to less than the best so far only from nearer than this. Not at all where the
    // best is as little as a rim gives)
    const scalar perHeight = 1/max(layerEdgeSlope_, scalar(0.05));
    const auto near2 = [&](const rimBox& b)
    {
        scalar d2 = 0;
        for( direction k = 0; k < 3; ++k ) d2 += sqr(max(max(b.lo[k] - foot[k], foot[k] - b.hi[k]), scalar(0)));
        return d2*(1 - 1e-12);
    };
    const auto canLimit = [&](const rimBox& b, const scalar d2)
    {
        return best > (layerRimClear_ > 0 ? scalar(0) : 0.1*T0) && d2 < sqr(best*perHeight + (layerRimClear_ > 0 ? b.clear : scalar(0)));
    };
    struct waiting { label at; scalar d2; };
    waiting stack[64];
    label n = 0;
    stack[n++] = waiting{0, near2(rmBoxes[0])};
    while( n )
    {
        const waiting w = stack[--n];
        const rimBox& b = rmBoxes[w.at];
        if( !canLimit(b, w.d2) ) continue;
        if( !b.n )
        {
            // (the nearer of the two first)
            waiting one{w.at + 1, near2(rmBoxes[w.at + 1])}, two{b.next, near2(rmBoxes[b.next])};
            if( one.d2 < two.d2 ) std::swap(one, two);
            stack[n++] = one;
            stack[n++] = two;
            continue;
        }
        for( label i = b.first; i < b.first + b.n; ++i )
        {
            const rimPiece& r = rmPieces[i];
            const scalar u = max(scalar(0), min(scalar(1), ((foot - r.a) & r.ab)/max(r.len2, VSMALL)));
            const scalar d = mag(foot - (r.a + u*r.ab));
            best = min(best, layerRimClear_ > 0 ? layerEdgeSlope_*max(scalar(0), d - r.clear)
                                                : max(0.1*T0, layerEdgeSlope_*d));
        }
    }
    return best;
}

void cutCellMesher::surfaceData::boxRims()
{
    const label nRims = label(rmA.size());
    rmPieces.clear();
    rmBoxes.clear();
    if( !nRims ) return;
    std::vector<label> order(nRims);
    for( label e = 0; e < nRims; ++e ) order[e] = e;
    // (halved along the longest side of the box of their middles: never deeper than the logarithm of their number)
    std::function<void(label, label)> box = [&](const label from, const label to)
    {
        const label at = label(rmBoxes.size());
        rmBoxes.push_back(rimBox{point(VGREAT, VGREAT, VGREAT), point(-VGREAT, -VGREAT, -VGREAT), 0, from, 0, -1});
        point lo(VGREAT, VGREAT, VGREAT), hi(-VGREAT, -VGREAT, -VGREAT);
        for( label i = from; i < to; ++i )
        {
            const label e = order[i];
            rmBoxes[at].lo = min(rmBoxes[at].lo, min(rmA[e], rmB[e]));
            rmBoxes[at].hi = max(rmBoxes[at].hi, max(rmA[e], rmB[e]));
            rmBoxes[at].clear = max(rmBoxes[at].clear, rmClear[e]);
            lo = min(lo, rmA[e] + rmB[e]);
            hi = max(hi, rmA[e] + rmB[e]);
        }
        if( to - from <= 4 ) { rmBoxes[at].n = to - from; return; }
        const vector size = hi - lo;
        const direction k = size.x() >= size.y() && size.x() >= size.z() ? 0 : size.y() >= size.z() ? 1 : 2;
        const label mid = (from + to)/2;
        std::nth_element(order.begin() + from, order.begin() + mid, order.begin() + to, [&](const label a, const label b)
        {
            const scalar ma = rmA[a][k] + rmB[a][k], mb = rmA[b][k] + rmB[b][k];
            return ma < mb || (ma == mb && a < b);
        });
        box(from, mid);
        rmBoxes[at].next = label(rmBoxes.size());
        box(mid, to);
    };
    box(0, nRims);
    rmPieces.reserve(nRims);
    for( const label e : order )
    {
        const vector ab = rmB[e] - rmA[e];
        rmPieces.push_back(rimPiece{rmA[e], ab, ab & ab, rmClear[e]});
    }
}

// The size of the grid cells at the rim that limits the layers most at a foot:
// rimClearCells of them is the strip without layers beside that rim.
scalar cutCellMesher::surfaceData::rimCellSize(const point& foot) const
{
    if( rmCell <= 0 || layerRimClear_ <= 0 ) return GREAT;
    const vector g = (foot - rmOrigin)/rmCell;
    const auto it = rmGrid.find(keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
    if( it == rmGrid.end() ) return GREAT;
    scalar best = GREAT, cell = GREAT;
    for( const label e : it->second )
    {
        const vector ab = rmB[e] - rmA[e];
        const scalar u = max(scalar(0), min(scalar(1), ((foot - rmA[e]) & ab)/max(ab & ab, VSMALL)));
        const scalar limit = layerEdgeSlope_*max(scalar(0), mag(foot - (rmA[e] + u*ab)) - rmClear[e]);
        if( limit < best || (limit == best && rmClear[e]/layerRimClear_ < cell) )
            { best = limit; cell = rmClear[e]/layerRimClear_; }
    }
    return cell;
}

bool cutCellMesher::surfaceData::thinnedOut(const point& foot, const label pl, const label tri) const
{
    return (!partCap.empty() && partLimit(foot, tri, thick[pl]) <= noLayers(pl))
        || (rmCell > 0 && layerRimClear_ > 0 && rimLimit(foot, thick[pl], thick[pl]) <= noLayers(pl))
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
    auto pastSeam = [&](label& t, scalar& dW, point& foot, point& at) -> void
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
                if( region >= 0 ) t = t2;
                foot = region >= 0 ? nl : q;
                return;
            }
        }
        if( !away ) { dW = mag((x - q) & pn); return; }
        point nl; scalar d2; label t2, region;
        octree_.findNearestSurfacePointWithin(nl, d2, t2, region, xp, mag(xp - q)*(1 + 1e-9) + VSMALL, &layeredRegion);
        at = xp;
        if( region >= 0 ) { dW = std::sqrt(d2); foot = nl; t = t2; }
        else { dW = mag(xp - q); foot = q; }
    };
    if( tri >= 0 && layeredRegion[surf[tri].region()] )
    {
        patchL = surf[tri].region();
        scalar dW = nClipPlanes ? mag(x - nearestL) : mag(s);
        point at = x;
        label wallTri = tri;
        pastSeam(wallTri, dW, nearestL, at);
        const scalar T = limitedThickness(at, nearestL, wallTri, patchL);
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
    const scalar T = limitedThickness(at, nearestL, t2, region);
    if( T <= noLayers(region) ) return none(region);
    if( thickL ) *thickL = T;
    return dW - T;
}


// ---- the stage: fills the surface data (the knife and concave edges, the
// orientation and the overlapping bodies are found later, in cutDistanceField.H),
// the local size at the grid points, and pushes grid points off the flat
// boundaries cut exactly
namespace
{
    // What takes long to find out about the input and is the same in every mesh made of it: a repair of a car's mesh made
    // twelve, and each took two seconds for this. Kept as long as the surface is the same, point for point.
    struct surfaceFacts
    {
        typedef std::unordered_map<unsigned long long, std::pair<Foam::scalar, Foam::scalar>> ofPairs;
        unsigned long long stamp = 0;
        ofPairs shares;                                     // cutSurfaceData: the shares of two closed pieces inside each other
        std::unordered_map<Foam::label, char> farEnd;       // farEndOfBody, by patch
        ofPairs inOut;                                      // cutDistanceField.H: the areas of a piece inside and outside another
        static unsigned long long key(const Foam::label a, const Foam::label b)
        {
            return (static_cast<unsigned long long>(a) << 32) | static_cast<unsigned long long>(b);
        }
    };

    surfaceFacts& theFacts() { static surfaceFacts facts; return facts; }

    //- Is it still that surface? (Asked once for every mesh.)
    bool otherSurface(const Foam::triSurf& surf)
    {
        const unsigned long long s = Foam::narrowGaps::stamp(surf);
        if( s == theFacts().stamp ) return false;
        theFacts() = surfaceFacts();
        theFacts().stamp = s;
        return true;
    }
}


void cutCellMesher::cutSurfaceData(surfaceData& surface, gridData& grid)
{
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;

    sectionTimer sub_;
    sub_.next("  surf: pieces");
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
        const VRWGraph& triEdges = surface.triEdges; const VRWGraph& edgeTris = surface.edgeTris;
        auto upwards = [&](const label t, const label k) { return surf[t][k] < surf[t][(k + 1) % 3]; };
        // The threads each walk through a run of the triangles, and the pieces they find are joined over the edges
        // between two runs. A piece is numbered by its first triangle, which also gives it its way round: the same
        // as from one walk through all of them. (Only a surface with one side, a Moebius band, has no such answer:
        // it is walked through by one thread, below.)
        bool twisted = false;
        {
            const label nRuns = max(label(1), min(label(4*threadBudget::requested()), nTri/2048));
            struct joint { label a, b; signed char turned; };
            struct run { std::vector<char> closed; std::vector<joint> joints; bool twisted = false; };
            std::vector<run> runs(nRuns);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) if( nRuns > 1 )
            # endif
            for( label r = 0; r < nRuns; ++r )
            {
                const label lo = label((long long)(nTri)*r/nRuns), hi = label((long long)(nTri)*(r + 1)/nRuns);
                run& mine = runs[r];
                std::vector<label> stack;
                for( label s = lo; s < hi; ++s )
                {
                    if( triComp[s] >= 0 ) continue;
                    const label id = label(mine.closed.size());
                    triComp[s] = id;
                    mine.closed.push_back(1);
                    stack.push_back(s);
                    while( !stack.empty() )
                    {
                        const label tI = stack.back(); stack.pop_back();
                        for( label k = 0; k < 3; ++k )
                        {
                            const label e = triEdges(tI, k);
                            if( edgeTris.sizeOfRow(e) != 2 ) { mine.closed[id] = 0; continue; }     // open or non-manifold edge
                            const label other = edgeTris(e, 0) == tI ? edgeTris(e, 1) : edgeTris(e, 0);
                            if( other == tI ) continue;
                            const bool here = other >= lo && other < hi;
                            if( !here && other < tI ) continue;         // (the other run has it)
                            label m = 0;
                            while( triEdges(other, m) != e ) ++m;
                            // same traversal direction (after my flip) means the
                            // neighbour must be flipped relative to me
                            const label turned = upwards(other, m) == upwards(tI, k) ? -1 : 1;
                            if( !here ) { mine.joints.push_back(joint{tI, other, (signed char)(turned)}); continue; }
                            if( triComp[other] >= 0 )
                            {
                                if( label(triFlip[other]) != turned*label(triFlip[tI]) ) mine.twisted = true;
                                continue;
                            }
                            triFlip[other] = turned*triFlip[tI];
                            triComp[other] = id;
                            stack.push_back(other);
                        }
                    }
                }
            }
            std::vector<label> first(nRuns + 1, 0);
            for( label r = 0; r < nRuns; ++r ) { first[r + 1] = first[r] + label(runs[r].closed.size()); twisted = twisted || runs[r].twisted; }
            const auto runOf = [&](const label t)
            {
                label r = label((long long)(t)*nRuns/max(nTri, label(1)));
                while( r > 0 && label((long long)(nTri)*r/nRuns) > t ) --r;
                while( r + 1 < nRuns && label((long long)(nTri)*(r + 1)/nRuns) <= t ) ++r;
                return r;
            };
            // joined: each part points to an earlier one, with the way round it has against that one
            std::vector<label> up(first[nRuns]); std::vector<signed char> way(first[nRuns], 1);
            for( label i = 0; i < label(up.size()); ++i ) up[i] = i;
            const auto top = [&](label i, label& w)
            {
                w = 1;
                label root = i;
                while( up[root] != root ) { w *= way[root]; root = up[root]; }
                for( label v = w; up[i] != root && i != root; )
                {
                    const label next = up[i], was = way[i];
                    up[i] = root; way[i] = (signed char)(v);
                    v *= was; i = next;
                }
                return root;
            };
            for( label r = 0; r < nRuns && !twisted; ++r )
                for( const joint& j : runs[r].joints )
                {
                    label wa, wb;
                    const label a = top(first[r] + triComp[j.a], wa), b = top(first[runOf(j.b)] + triComp[j.b], wb);
                    const label w = label(j.turned)*label(triFlip[j.a])*label(triFlip[j.b])*wa*wb;
                    if( a == b ) { if( w != 1 ) twisted = true; }
                    else if( a < b ) { up[b] = a; way[b] = (signed char)(w); }
                    else { up[a] = b; way[a] = (signed char)(w); }
                }
            compClosed.clear();
            if( !twisted )
            {
                std::vector<label> number(up.size(), -1); std::vector<signed char> turn(up.size(), 1);
                nComp = 0;
                for( label r = 0; r < nRuns; ++r )
                    for( label i = first[r]; i < first[r + 1]; ++i )
                    {
                        label w;
                        const label root = top(i, w);
                        if( root == i ) { number[i] = nComp++; compClosed.push_back(1); }
                        number[i] = number[root]; turn[i] = (signed char)(w);
                        if( !runs[r].closed[i - first[r]] ) compClosed[number[i]] = 0;
                    }
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) if( nRuns > 1 )
                # endif
                for( label r = 0; r < nRuns; ++r )
                    for( label t = label((long long)(nTri)*r/nRuns); t < label((long long)(nTri)*(r + 1)/nRuns); ++t )
                    {
                        const label i = first[r] + triComp[t];
                        triComp[t] = number[i];
                        if( turn[i] < 0 ) triFlip[t] = -triFlip[t];
                    }
            }
        }
        if( twisted )
        {
            triFlip.assign(nTri, 1); triComp.assign(nTri, -1); nComp = 0;
            std::vector<label> stack;
            compClosed.clear();
            for( label s = 0; s < nTri; ++s )
            {
                if( triComp[s] >= 0 ) continue;
                triComp[s] = nComp;
                compClosed.push_back(1);
                stack.push_back(s);
                while( !stack.empty() )
                {
                    const label tI = stack.back(); stack.pop_back();
                    for( label k = 0; k < 3; ++k )
                    {
                        const label e = triEdges(tI, k);
                        if( edgeTris.sizeOfRow(e) != 2 ) { compClosed[nComp] = 0; continue; }     // open or non-manifold edge
                        const label other = edgeTris(e, 0) == tI ? edgeTris(e, 1) : edgeTris(e, 0);
                        if( triComp[other] >= 0 ) continue;
                        label m = 0;
                        while( triEdges(other, m) != e ) ++m;
                        // same traversal direction (after my flip) means the
                        // neighbour must be flipped relative to me
                        const bool sameDir = upwards(other, m) == upwards(tI, k);
                        triFlip[other] = sameDir ? -triFlip[tI] : triFlip[tI];
                        triComp[other] = nComp;
                        stack.push_back(other);
                    }
                }
                ++nComp;
            }
        }
        // Where bodies touch along an edge, or one body touches itself, four triangles meet there or more. A piece with
        // an odd number of them goes on across it, into the others that have one too: they are one. (A turbine's hub, in
        // three sectors that stand against each other: nine open pieces, each taken for a sheet with fluid on both
        // sides, and 350 wall faces off the wall.) It is closed there if as many go one way along the edge as the other.
        {
            std::vector<label> many;
            forAll(edgeTris, e) if( edgeTris.sizeOfRow(e) != 2 ) many.push_back(e);
            if( !many.empty() )
            {
                std::vector<label> with(nComp);
                for( label c = 0; c < nComp; ++c ) with[c] = c;
                const auto first = [&](label c) { while( with[c] != c ) c = with[c] = with[with[c]]; return c; };
                bool joins = false;
                for( const label e : many )
                {
                    const label n = edgeTris.sizeOfRow(e);
                    if( n < 4 || n % 2 ) continue;
                    label to = -1;
                    for( label i = 0; i < n; ++i )
                    {
                        const label c = triComp[edgeTris(e, i)];
                        label same = 0;
                        for( label j = 0; j < n; ++j ) if( triComp[edgeTris(e, j)] == c ) ++same;
                        if( same % 2 == 0 ) continue;
                        if( to < 0 ) { to = c; continue; }
                        const label a = first(c), b = first(to);
                        if( a != b ) { with[max(a, b)] = min(a, b); joins = true; }
                    }
                }
                if( joins )
                {
                    std::vector<label> number(nComp, -1);
                    label n = 0;
                    for( label c = 0; c < nComp; ++c ) { const label r = first(c); number[c] = r == c ? n++ : number[r]; }
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
                    # endif
                    for( label t = 0; t < nTri; ++t ) triComp[t] = number[triComp[t]];
                    nComp = n;
                }
                compClosed.assign(nComp, 1);
                for( const label e : many )
                    forAllRow(edgeTris, e, i)
                    {
                        const label c = triComp[edgeTris(e, i)];
                        label n = 0, way = 0;
                        forAllRow(edgeTris, e, j)
                        {
                            const label t = edgeTris(e, j);
                            if( triComp[t] != c ) continue;
                            label k = 0;
                            while( k < 2 && triEdges(t, k) != e ) ++k;
                            ++n; way += (upwards(t, k) ? 1 : -1)*label(triFlip[t]);
                        }
                        if( n % 2 || way ) compClosed[c] = 0;
                    }
            }
        }
    }
    if( otherSurface(surf) || label(surfaceData::keptWind().size()) != nComp )
    {
        surfaceData::keptWind().clear();
        surfaceData::keptWind().resize(nComp);
    }
    sub_.next("  surf: normals");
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

    sub_.next("  surf: local size");
    // ---- local size per point: shortest edge touching it
    auto& hP = grid.hP; hP.assign(nPoints, GREAT);
    {
        // (the least of each point's edges: the same in whatever order the threads come to them)
        auto atMost = [&](const label p, scalar l)
        {
            scalar now;
            __atomic_load(&hP[p], &now, __ATOMIC_RELAXED);
            while( l < now && !__atomic_compare_exchange(&hP[p], &now, &l, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
        };
        const label nFaces = faces.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
        # endif
        for( label fI = 0; fI < nFaces; ++fI )
        {
            const face& f = faces[fI];
            forAll(f, i)
            {
                const scalar l = mag(points[f[i]] - points[f.nextLabel(i)]);
                atMost(f[i], l);
                atMost(f.nextLabel(i), l);
            }
        }
    }

    sub_.next("  surf: flat patches");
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
    std::vector<scalar> flatArea(nSurfPatches, 0);
    {
        // the plane: area-weighted mean normal through the area centroid;
        // flat when no corner is farther from it than 1e-5 of the patch
        // size (surface files carry about seven digits)
        auto& area = flatArea;   // twice the area
        std::vector<scalar> extent(nSurfPatches, 0);
        struct plane { vector normal, at; scalar area; };
        std::vector<plane> planes;
        sumByGroup(nTri, nSurfPatches, planes, plane{vector::zero, vector::zero, 0}, [&](const label t, std::vector<plane>& sums)
        {
            const label r = surf[t].region();
            if( r < 0 || r >= nSurfPatches ) return;
            const labelledTri& tri = surf[t];
            const scalar a2 = mag((sp[tri[1]] - sp[tri[0]]) ^ (sp[tri[2]] - sp[tri[0]]));
            sums[r].normal += a2*fn[t];
            sums[r].at += a2*(sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
            sums[r].area += a2;
        }, [](plane& a, const plane& b) { a.normal += b.normal; a.at += b.at; a.area += b.area; });
        for( label r = 0; r < nSurfPatches; ++r )
        {
            flatNormal[r] = planes[r].normal; flatPoint[r] = planes[r].at; area[r] = planes[r].area;
            if( area[r] < VSMALL || mag(flatNormal[r]) < 0.999999*area[r] ) continue;
            flatNormal[r] /= mag(flatNormal[r]);
            flatPoint[r] /= area[r];
            flatRegion[r] = 1;
        }
        typedef std::pair<scalar, scalar> reach;            // (from its middle, off its plane)
        std::vector<reach> reaches;
        sumByGroup(nTri, nSurfPatches, reaches, reach(0, 0), [&](const label t, std::vector<reach>& sums)
        {
            const label r = surf[t].region();
            if( r < 0 || r >= nSurfPatches || !flatRegion[r] ) return;
            for( label k = 0; k < 3; ++k )
            {
                const vector dx = sp[surf[t][k]] - flatPoint[r];
                sums[r].first = max(sums[r].first, mag(dx));
                sums[r].second = max(sums[r].second, mag(dx & flatNormal[r]));
            }
        }, [](reach& a, const reach& b) { a.first = max(a.first, b.first); a.second = max(a.second, b.second); });
        for( label r = 0; r < nSurfPatches; ++r ) { extent[r] = reaches[r].first; flatResidual[r] = reaches[r].second; }
        label nFlat = 0;
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( flatRegion[r] && flatResidual[r] > 1e-5*max(extent[r], VSMALL) ) flatRegion[r] = 0;
            if( flatRegion[r] ) ++nFlat;
        }
        Info<< "Cut cells: " << nFlat << " of " << nSurfPatches << " surface patches are flat" << endl;

        // Two of them in one plane (an inlet and the wall round it), but for the last digits of the surface file: one
        // plane for both, that of the larger. With two planes a few microns apart every face made there lay in one of
        // them alone and took its name: of a valve in a box, 70 m long, 10 000 faces of one patch were given to the
        // other, up to 33 m away. One plane where no corner of the smaller is farther from the larger's plane than the
        // corners of either are from their own.
        std::vector<label> bySize;
        for( label r = 0; r < nSurfPatches; ++r ) if( flatRegion[r] ) bySize.push_back(r);
        std::stable_sort(bySize.begin(), bySize.end(), [&](const label a, const label b) { return area[a] > area[b]; });
        scalar all = 0;
        for( label r = 0; r < nSurfPatches; ++r ) all = max(all, extent[r]);
        std::vector<char> follows(nSurfPatches, 0);
        label nShared = 0;
        for( size_t i = 1; i < bySize.size(); ++i )
            for( size_t j = 0; j < i; ++j )
            {
                const label r = bySize[i], q = bySize[j];
                if( follows[q] || mag(flatNormal[r] & flatNormal[q]) < 0.999999 ) continue;
                const scalar bar = max(flatResidual[r], flatResidual[q]) + 1e-7*all;
                if( mag((flatPoint[r] - flatPoint[q]) & flatNormal[q]) > bar ) continue;
                scalar off = 0;
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nTri)) schedule(static) reduction(max : off)
                # endif
                for( label t = 0; t < nTri; ++t )
                    if( surf[t].region() == r )
                        for( label k = 0; k < 3; ++k ) off = max(off, mag((sp[surf[t][k]] - flatPoint[q]) & flatNormal[q]));
                if( off > bar ) continue;
                follows[r] = 1;
                if( off <= 1e-8*all ) break;                // (the same plane as it is)
                flatPoint[r] -= ((flatPoint[r] - flatPoint[q]) & flatNormal[q])*flatNormal[q];
                flatNormal[r] = (flatNormal[r] & flatNormal[q]) < 0 ? vector(-flatNormal[q]) : flatNormal[q];
                flatResidual[r] = off;
                ++nShared;
                break;
            }
        if( nShared )
            Info<< "Cut cells: " << nShared << " flat patches lie in the plane of another but for the last digits of the surface"
                << " file; they share its plane" << endl;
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
    sub_.next("  surf: piece types");
    // What the patch types say of each piece of the surface: a body or the boundary of a domain, where the shares
    // below cannot tell the two apart (patchKinds.H).
    {
        surface.compKind.assign(nComp, 2);
        const objectRegistry& db = mesh_.returnTime();
        const std::vector<char> kind = patchKinds(surf,
            db.foundObject<IOdictionary>("meshDict") ? dictionary(db.lookupObject<IOdictionary>("meshDict")) : dictionary());
        sumByGroup(nTri, nComp, surface.compKind, char(2), [&](const label t, std::vector<char>& sums)
        {
            const label r = surf[t].region();
            char& c = sums[triComp[t]];
            const char k = r >= 0 && r < label(kind.size()) ? kind[r] : char(0);
            if( k < c ) c = k;
        }, [](char& a, const char& b) { if( b < a ) a = b; });
    }
    label nBodiesThrough = 0, nFarEnds = 0;
    sub_.next("  surf: flat boundaries to cut");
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
        // (the triangles of each piece, ascending; asked for only where there is more than one piece)
        std::vector<std::vector<label>> pieceTris;
        if( nComp > 1 ) listByGroup(nTri, nComp, pieceTris, [&](const label t) { return triComp[t]; });
        auto solidAngle = [&](const label c, const point& x) -> scalar
        {
            scalar w = 0;
            for( const label t : pieceTris[c] )
            {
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
            const std::vector<label>& tris = pieceTris[a];
            const label stride = max(label(1), label(tris.size()/400));
            const label nSamples = (label(tris.size()) + stride - 1)/stride;
            std::vector<char> inside(nSamples, 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
            # endif
            for( label i = 0; i < nSamples; ++i )
            {
                const labelledTri& tr = surf[tris[i*stride]];
                const point x = (sp[tr[0]] + sp[tr[1]] + sp[tr[2]])/3.0;
                if( x.x() < bMin.x() || x.y() < bMin.y() || x.z() < bMin.z()
                 || x.x() > bMax.x() || x.y() > bMax.y() || x.z() > bMax.z() ) continue;
                inside[i] = solidAngle(b, x) >= pi2;
            }
            // (summed in the order of the triangles: the same with any number of threads)
            scalar in = 0, all = 0;
            for( label i = 0; i < nSamples; ++i )
            {
                const labelledTri& tr = surf[tris[i*stride]];
                const scalar ar = mag((sp[tr[1]] - sp[tr[0]]) ^ (sp[tr[2]] - sp[tr[0]]));
                all += ar;
                if( inside[i] ) in += ar;
            }
            return all > VSMALL ? in/all : scalar(0);
        };
        // The piece each patch lies in (-1: none, -2: several), and whether some of the surface lies
        // farther than tol below and above the plane of patch r. The second is asked of every flat
        // patch: of the whole surface, or of one piece. A car body has hundreds of flat patches with
        // the surface on both sides of nearly all of them: a few triangles from all over it show
        // that. (Every triangle looked at, on one thread, three times per patch: minutes on the
        // DrivAer body, 294 flat patches and 8.5 million triangles.)
        std::vector<label> patchPiece;
        const auto alsoIn = [](label& c, const label& d) { if( c == -1 ) c = d; else if( d != -1 && c != d ) c = -2; };
        sumByGroup(nTri, nSurfPatches, patchPiece, label(-1), [&](const label t, std::vector<label>& sums)
        {
            const label r = surf[t].region();
            if( r >= 0 && r < nSurfPatches ) alsoIn(sums[r], triComp[t]);
        }, alsoIn);
        auto sidesOf = [&](const label r, const scalar tol, const std::vector<label>* tris, bool& below, bool& above)
        {
            below = above = false;
            const label n = tris ? label(tris->size()) : nTri;
            auto look = [&](const label i, bool& b, bool& a)
            {
                const labelledTri& tr = surf[tris ? (*tris)[i] : i];
                for( label k = 0; k < 3; ++k )
                {
                    const scalar d = (sp[tr[k]] - flatPoint[r]) & flatNormal[r];
                    if( d < -tol ) b = true;
                    if( d > tol ) a = true;
                }
            };
            for( label i = 0; i < n && !(below && above); i += max(label(1), n/1000) ) look(i, below, above);
            if( below && above ) return;
            bool anyBelow = below, anyAbove = above;
            # ifdef USE_OMP
            # pragma omp parallel for if( n > 20000 ) num_threads(threadBudget::requested()) schedule(static) \
              reduction(|| : anyBelow, anyAbove)
            # endif
            for( label i = 0; i < n; ++i ) look(i, anyBelow, anyAbove);
            below = anyBelow;
            above = anyAbove;
        };
        auto& compEnclosure = surface.compEnclosure;       // (per body found here: its enclosing piece)
        surfaceFacts::ofPairs& shares = theFacts().shares;     // (enclosure, body): the two shares
        auto& farEnd = theFacts().farEnd;
        auto bodiesThrough = [&](const label r, const scalar tol, vector& normalIn) -> bool
        {
            const label own = patchPiece[r];
            if( own < 0 || !compClosed[own] ) return false;
            {
                bool below, above;
                sidesOf(r, tol, nComp > 1 ? &pieceTris[own] : nullptr, below, above);
                if( below && above ) return false;
            }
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
                if( it->second.first <= 0 ) return false;
                if( it->second.second > 0.5*it->second.first && !surface.bodyByTypes(c, own) ) return false;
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
        std::vector<point> pieceMin(nComp), pieceMax(nComp);
        {
            typedef std::pair<point, point> bounds;
            std::vector<bounds> of;
            sumByGroup(nTri, nComp, of, bounds(point(GREAT, GREAT, GREAT), point(-GREAT, -GREAT, -GREAT)),
                [&](const label t, std::vector<bounds>& sums)
                {
                    bounds& b = sums[triComp[t]];
                    for( label k = 0; k < 3; ++k ) { b.first = min(b.first, sp[surf[t][k]]); b.second = max(b.second, sp[surf[t][k]]); }
                }, [](bounds& a, const bounds& b) { a.first = min(a.first, b.first); a.second = max(a.second, b.second); });
            for( label c = 0; c < nComp; ++c ) { pieceMin[c] = of[c].first; pieceMax[c] = of[c].second; }
        }
        auto farEndOfBody = [&](const label r) -> bool
        {
            const label own = patchPiece[r];
            if( own < 0 || !compClosed[own] || nComp < 2 ) return false;
            std::vector<label> mine;
            for( const label t : pieceTris[own] ) if( surf[t].region() == r ) mine.push_back(t);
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
        // At the intersection with a symmetry plane triangulation can leave
        // a sliver of the wall flat in that plane. It must not disable the
        // plane cut like a real flat plate. Only on a failed taper, and
        // only for coplanar fragments negligible even in one edge cell.
        if( offsetLayers && layerPartFraction_ > 0 && !layerRetreatSpots().empty()
         && layerEdgeFans_ && !layerEdgeFansOblique_ )
        {
            const auto& ef = surf.edgeFacets();
            const auto& edges = surf.edges();
            std::vector<taperSegment> candidates;
            forAll(edges, e)
            {
                if( ef.sizeOfRow(e) != 2 ) continue;
                const label a = ef(e, 0), b = ef(e, 1);
                const label A = surf[a].region(), B = surf[b].region();
                if( !layeredRegion[A] || !layeredRegion[B] || (fn[a] & fn[b]) > -0.5 ) continue;
                const label u = edges[e][0], v = edges[e][1];
                const label leaf = octree_.findLeafContainingVertex(0.5*(sp[u] + sp[v]));
                if( leaf < 0 ) continue;
                const scalar h = octree_.returnLeaf(leaf).size(octree_.rootBox());
                if( max(thick[A], thick[B]) <= h ) continue;
                candidates.push_back({u, v, h, max(thick[A], thick[B])});
            }
            failedLayerEdges(surf, candidates, layerEdgeSlope_);
            for( const auto& e : candidates )
            {
                if( !e.recover ) continue;
                const scalar h = e.h;
                for( label v : {e.a, e.b} )
                    for( label r = 0; r < nSurfPatches; ++r )
                    {
                        if( !flatRegion[r] || layeredRegion[r] || flatArea[r] < sqr(h)
                         || surf.patches()[r].geometricType() != "symmetryPlane"
                         || mag((sp[v] - flatPoint[r]) & flatNormal[r]) > surface.clipTol ) continue;
                        surface.taperAtPlane = true;
                        for( label q = 0; q < nSurfPatches; ++q )
                        {
                            if( !flatRegion[q] || flatArea[q] > 1e-5*sqr(h)
                             || mag(flatPoint[q] - sp[v]) > h
                             || mag(flatNormal[q] & flatNormal[r]) < 1 - 1e-8
                             || mag((flatPoint[q] - flatPoint[r]) & flatNormal[r]) > surface.clipTol ) continue;
                            layeredRegion[q] = false;
                            thick[q] = 0;
                            cutRegion[q] = false;
                            flatRegion[q] = 0;   // clip once with the parent plane
                        }
                    }
            }
        }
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
            const scalar tol = max(10*flatResidual[r], 1e-6*surfSize);
            bool below, above;
            sidesOf(r, tol, nullptr, below, above);
            if( !below || !above )
            {
                const auto known = farEnd.find(r);
                const bool far = known != farEnd.end() ? known->second : (farEnd[r] = farEndOfBody(r));
                if( far ) { ++nFarEnds; continue; }
                clipNormal[r] = !below ? flatNormal[r] : vector(-flatNormal[r]);
            }
            else if( bodiesThrough(r, tol, clipNormal[r]) ) ++nBodiesThrough;
            else continue;                  // the surface lies on both sides: an ordinary patch
            clipRegion[r] = 1;
            cutRegion[r] = false;
            ++nClipPlanes;
        }
        // A patch of needle triangles in the plane of such a boundary: what the boundary's own triangulation
        // left along its edge with a wall (a far field cut by a plane 1e-6 m off a fuselage's root: needles
        // 2 mm long and 2e-8 m wide with a point 8.5e-8 m off the plane). A needle's normal is whatever its
        // three points give, and the feature edges make it a patch of its own for that, which is not flat
        // with the boundary. Left in the distance field, it is the nearest triangle of the grid points
        // beside it, nearer than the wall's own triangles at the same edge by its width, and their side
        // went by its normal: a grid point 24 mm behind a tail tip, with its cells of 4 mm, came out inside
        // the body, a pocket of the layers' outer edge stood there with one column 27 mm long down to the
        // tip, and the faces round it had no column. Such a patch belongs to the plane: it takes no part in
        // the distance field and is cut with the boundary. Only needles (no triangle wider than 1e-4 of its
        // length) with every point in the plane: a wall next to the plane keeps its side.
        label nInPlane = 0;
        if( nClipPlanes )
        {
            std::vector<label> clips;
            for( label r = 0; r < nSurfPatches; ++r ) if( clipRegion[r] ) clips.push_back(r);
            const label nC = label(clips.size());
            std::vector<scalar> off(size_t(nSurfPatches)*nC, -1);
            std::vector<char> needles(nSurfPatches, 1);
            for( label t = 0; t < nTri; ++t )
            {
                const label q = surf[t].region();
                if( q < 0 || q >= nSurfPatches || !cutRegion[q] || !needles[q] ) continue;
                const point& a = sp[surf[t][0]]; const point& b = sp[surf[t][1]]; const point& c = sp[surf[t][2]];
                const scalar len = max(mag(b - a), max(mag(c - b), mag(a - c)));
                if( mag((b - a) ^ (c - a)) > 1e-4*sqr(len) ) { needles[q] = 0; continue; }
                for( label k = 0; k < nC; ++k )
                {
                    scalar& o = off[size_t(q)*nC + k];
                    for( label j = 0; j < 3; ++j )
                        o = max(o, mag((sp[surf[t][j]] - flatPoint[clips[k]]) & flatNormal[clips[k]]));
                }
            }
            for( label q = 0; q < nSurfPatches; ++q )
            {
                if( !cutRegion[q] || !needles[q] ) continue;
                for( label k = 0; k < nC; ++k )
                {
                    const scalar o = off[size_t(q)*nC + k];
                    if( o < 0 || o > max(10*flatResidual[clips[k]], 1e-6*surfSize) ) continue;
                    layeredRegion[q] = false;
                    thick[q] = 0;
                    cutRegion[q] = false;
                    flatRegion[q] = 0;
                    ++nInPlane;
                    break;
                }
            }
        }
        sub_.next("  surf: seams");
        if( nClipPlanes )
        {
            for( label t = 0; t < nTri; ++t )
            {
                const label r = surf[t].region();
                clipTri[t] = (r >= 0 && r < nSurfPatches && !cutRegion[r]) ? 1 : 0;
            }
            const VRWGraph& edgeTris = surface.edgeTris;
            const auto& edges = surf.edges();
            forAll(edgeTris, e)
            {
                char kind = 0;       // 1 clipped, 2 other, 3 both
                forAllRow(edgeTris, e, i) kind |= clipTri[edgeTris(e, i)] ? 1 : 2;
                if( kind != 3 ) continue;
                const label a = edges[e].start(), b = edges[e].end();
                seamEdge.insert(edgeKey(a, b));
                seamVertex[a] = 1;
                seamVertex[b] = 1;
            }
            sub_.next("  surf: sharp edges on seams");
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
            sub_.next("  surf: normals");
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
        if( nInPlane )
            Info<< "Cut cells: " << nInPlane << " more patches are needle triangles in the plane of such a boundary that face"
                << " another way (left along its edge with a wall by the boundary's triangulation): they belong to"
                << " the plane and do not decide on which side of a wall a point lies" << endl;
    }

    sub_.next("  surf: open boundaries inside");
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
    // patch that face each other (a bore, a slot) count too: such a wall is
    // its own partner.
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
            auto mark = [](char& c)
            { if( !__atomic_load_n(&c, __ATOMIC_RELAXED) ) __atomic_store_n(&c, char(1), __ATOMIC_RELAXED); };
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
            # endif
            for( label l = 0; l < nLeaves; ++l )
            {
                const meshOctreeCubeBasic& leaf = octree_.returnLeaf(l);
                if( !(leaf.cubeType() & meshOctreeCubeBasic::INSIDE) ) continue;
                const point c = leaf.centre(rb);
                const scalar h = leaf.size(rb);
                for( size_t k = 0; k < open.size(); ++k )
                {
                    const scalar d = (c - flatPoint[open[k]]) & flatNormal[open[k]];
                    if( d > h ) mark(above[k]); else if( d < -h ) mark(below[k]);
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

    sub_.next("  surf: push off planes");
    // grid points close to an exactly cut flat boundary are pushed off its
    // plane (as they are pushed off the surface below), so no slab thinner
    // than the push distance is left; points past a plane are marked
    auto& beyondPlane = grid.beyondPlane; beyondPlane.assign(nPoints, 0);
    if( nClipPlanes )
    {
        // (a surface can have thousands of patches: only those that are cut are gone through at each point)
        std::vector<label> clips;
        for( label r = 0; r < nSurfPatches; ++r ) if( clipRegion[r] ) clips.push_back(r);
        label nPlanePushed = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096) reduction(+ : nPlanePushed)
        # endif
        for( label p = 0; p < nPoints; ++p )
            for( const label r : clips )
            {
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
