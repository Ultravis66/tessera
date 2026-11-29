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
    layerEdgeSlope_(mesher.layerEdgeSlope_)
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
    return false;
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
    return edgeLimit(foot, T);
}

// distance to the nearest layered wall minus its layer thickness there,
// given the nearest triangle of the whole surface (tri, or -1) and the
// distance s to it; nearestL comes in as the nearest surface point.
// thickL: the thickness used (the patch's, or less in a gap)
scalar cutCellMesher::surfaceData::layerDistance(const point& x, const label tri, const scalar s,
                                                point& nearestL, label& patchL, scalar* thickL) const
{
    if( tri >= 0 && layeredRegion[surf[tri].region()] )
    {
        patchL = surf[tri].region();
        // (with flat boundaries cut exactly, s past the wall's edge is
        // the distance to the wall continued straight on; the layers
        // need the distance to the wall itself)
        const scalar dW = nClipPlanes ? mag(x - nearestL) : mag(s);
        const scalar T = limitedThickness(x, nearestL, dW, patchL);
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
    const scalar T = limitedThickness(x, nearestL, std::sqrt(d2), region);
    if( thickL ) *thickL = T;
    return std::sqrt(d2) - T;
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
    if( exactFlatBoundaries_ )
    {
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
            if( lo >= -tol ) clipNormal[r] = flatNormal[r];
            else if( hi <= tol ) clipNormal[r] = -flatNormal[r];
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
            surface.buildNormals();
        }
        Info<< "Cut cells: " << nClipPlanes << " flat boundaries are cut exactly by their plane" << endl;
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
