/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 3b of cutCellMesher::cut(): points put into the cut lines. A cut line
    runs straight across a grid face from one cut point to the next. Where it
    passes from one patch to another a junction point is put in, moved onto the
    sharp edge between the patches; with cutCell/recoverSharpEdges the line is
    followed along the surface triangles and a point put in at every sharp edge
    it crosses, inside a patch as well.

    Included by cutCellMesher.C (at namespace level): the region queries
    (surfaceData::regionAt, regionPlane, cutLineData::pointRegion), then the stage,
    cutCellMesher::cutLinePoints. It changes the clipped faces and adds points to
    the cut mesh, and fills the cut-line data (cutLineData, cutCellStages.H).
\*---------------------------------------------------------------------------*/


// ---- patch junctions: where a cut line inside a face runs from one
// surface patch to another (blade into hub, ...), the junction point is
// inserted there, so cut faces can be split along the junction below
// With offset layers the cut surface is the boundary or the layers'
// outer edge (their cap), whichever is nearer. The cap counts as a
// region of its own, nSurfPatches (one for all layered patches: where
// the caps of two patches meet there is nothing to recover): where it runs into a
// boundary without layers (a symmetry plane, an inlet) there is a
// junction like the one between two patches. Without it the cut line
// from the cap to that boundary cut the corner off, the layer columns
// next to the boundary leaned out of it, and a flat symmetry plane was
// left dented all along the layered wall.
label cutCellMesher::surfaceData::regionAt(const point& x) const
{
    point nr; scalar d2; label tri, region;
    octree_.findNearestSurfacePoint(nr, d2, tri, region, x, 10, false, nClipPlanes ? &cutRegion : nullptr);
    if( offsetLayers && region >= 0 )
    {
        const scalar dSurf = std::sqrt(d2);
        label pl = -1, nearL = -1;
        const scalar b = layerDistance(x, tri, dSurf, nr, pl, nullptr, &nearL);
        if( pl >= 0 && mag(b) < dSurf ) return nSurfPatches;
        // On a layered wall where its layers have thinned to nothing (beside the rim it shares
        // with a wall that has none): no region, so no junction point is made on a cut line that
        // starts or ends there. Towards the layers' outer edge a junction point would stand on
        // the straight cut line, off the wall and off the outer edge, and divide the face in which
        // the layers end (the two halves: a wall face off the wall, and a column with its side
        // open). Towards the bare wall it would put the rim back as a sharp edge; the cell
        // wrapped round it then has a wall face it sees from behind, merging does not help, and
        // the repair absorbed such cells whole (Rotor 37 with a bare tip: 266 cells, each a pit
        // one cell deep). Without layers to carry it, the rim is cut straight across, as a sharp
        // edge inside a patch is.
        if( nearL >= 0 && nearL == region ) return -1;
    }
    return region;
}

// the plane of a region near x: a point on it and its unit normal.
// A patch: the nearest point of the patch and its triangle's normal.
// A cap: the nearest point of the wall moved out by the layer thickness,
// in front of the wall also where x lies behind it. (The normal is the way
// from that point to x, and from a point behind the wall the plane was put
// behind it, as far as the layers are thick: a junction point of the outer
// edge and a wall without layers is found in steps from point to point, and
// a step can go behind the wall. Measured on 71 meshes with offset layers,
// most of them layered walls that run into walls without layers: 68 the
// same, three with 1 to 10 percent fewer faces off the surface, the farthest
// point as far or nearer.)
bool cutCellMesher::surfaceData::regionPlane(const label r, const point& x, point& onIt, vector& n, scalar& distToIt) const
{
    point pw; scalar d2; label t;
    if( r < nSurfPatches )
    {
        octree_.findNearestSurfacePointInRegion(pw, d2, t, r, x);
        if( t < 0 || t >= nTri ) return false;
        n = fn[t];
        if( mag(n) < VSMALL ) return false;
        n /= mag(n);
        onIt = pw;
        distToIt = std::sqrt(d2);
        return true;
    }
    label pl = -1;
    octree_.findNearestSurfacePoint(pw, d2, t, pl, x, 10, true, &layeredRegion);
    if( pl < 0 ) return false;
    n = x - pw;
    if( mag(n) < VSMALL ) return false;
    n /= mag(n);
    // (behind the wall: by the pseudo-normal of the nearest feature, which faces the domain)
    bool behind = false;
    if( t >= 0 && t < nTri )
    {
        label feature = 0;
        const labelledTri& tt = surf[t];
        closestOnTriangle(x, sp[tt[0]], sp[tt[1]], sp[tt[2]], feature);
        if( (n & pseudoNormal(t, feature)) < 0 ) { n = -n; behind = true; }
    }
    const scalar tl = limitedThickness(x, pw, t, pl);
    onIt = pw + tl*n;
    distToIt = behind ? std::sqrt(d2) + tl : mag(std::sqrt(d2) - tl);
    return true;
}

// the region of a point of the cut mesh (remembered)
label cutCellMesher::cutLineData::pointRegion(const label v)
{
    const auto it = regionOfPoint.find(v);
    if( it != regionOfPoint.end() ) return it->second;
    const label r = surface.regionAt(P[v]);
    regionOfPoint[v] = r;
    return r;
}


void cutCellMesher::cutLinePoints
(
    const surfaceData& surface,
    const gridData& grid,
    cutMeshData& cutMesh,
    cutLineData& cutLines
)
{
    // reads
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;
    const bool offsetLayers = surface.offsetLayers;
    const label nClipPlanes = surface.nClipPlanes;
    const boolList& cutRegion = surface.cutRegion;
    const std::vector<vector>& fn = surface.fn;
    const faceListPMG& faces = grid.faces;
    const label nPoints = grid.nPoints;
    const label nFaces = grid.nFaces;
    const std::vector<scalar>& hP = grid.hP;
    // changes: the points and the clipped faces of the cut mesh
    std::vector<point>& P = cutMesh.P;
    std::vector<poly>& clipped = cutMesh.clipped;
    std::map<label, poly>& clipped2 = cutMesh.clipped2;
    // fills: the cut-line data
    label& nTraced = cutLines.nTraced;
    label& nTraceCorners = cutLines.nTraceCorners;
    label& nTraceFailed = cutLines.nTraceFailed;
    auto& sharpAt = cutLines.sharpAt;
    auto& sharpPointNormal = cutLines.sharpPointNormal;
    auto& sharpEdgeOfPoint = cutLines.sharpEdgeOfPoint;
    auto& isJunction = cutLines.isJunction;
    label& nJunctionPoints = cutLines.nJunctionPoints;
    label& nJunctionRecovered = cutLines.nJunctionRecovered;
    label& nJNotOnSurface = cutLines.nJNotOnSurface;
    label& nJParallel = cutLines.nJParallel;
    label& nJNoPlane = cutLines.nJNoPlane;
    label& nJTooFar = cutLines.nJTooFar;
    label& nJOutsideFace = cutLines.nJOutsideFace;

    // ---- sharp edges (cutCell/recoverSharpEdges): the cut line across a
    // grid face, from one cut point to the next, is straight. Where the
    // surface turns a sharp edge between the two, the straight line cuts
    // the edge off; between two patches the junction point below puts it
    // back, but inside one patch nothing did (a box given as one patch had
    // every edge chamfered one cell wide), and nothing did where a thin
    // part ends inside the face (a trailing edge, the rim of a plate).
    // Here the line the surface really draws on the face is followed from
    // triangle to triangle, and a point is put in wherever it crosses a
    // sharp edge of the surface: one between two triangles more than 30
    // degrees apart or of two patches.
    // Trace only cut lines on the recovered bare walls. Endpoints
    // already held on the edge are grid vertices, skipped below.
    const bool taper = offsetLayers && !surface.taperPiece.empty();
    // With offset layers the walls that have none keep their edges as well: there the cut lies on the input. (A box given
    // as one patch had all its edges chamfered half a cell wide, one percent of its volume with coarse cells.)
    const label nSurfPatches = surface.nSurfPatches;
    const auto isBare = [&](const label r) { return r >= 0 && r < nSurfPatches && !surface.layeredRegion[r]; };
    const bool bare = offsetLayers && bareSharpEdges_;
    const bool sharpEdges = cutLines.sharpEdges = (recoverSharpEdges_ && !offsetLayers) || taper || bare;
    std::unordered_set<unsigned long long> sharpEdge;            // surface edges, by their two points
    if( sharpEdges )
    {
        // (with tapers only the edges near one count, see below: the others need no place in the table. A car of
        // 8.5 million triangles: 6 s of one thread in every round for a few hundred edges)
        std::vector<unsigned char> nearIt(taper || bare ? nTri : label(0), 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 1024) if( taper || bare )
        # endif
        for( label t = 0; t < label(nearIt.size()); ++t )
        {
            if( bare && isBare(surf[t].region()) ) { nearIt[t] = 7; continue; }
            for( label k = 0; k < 3 && taper; ++k )
                if( surface.nearTaper(0.5*(sp[surf[t][k]] + sp[surf[t][(k + 1) % 3]])) ) nearIt[t] |= 1 << k;
        }
        const auto counts = [&](const label t, const label k) { return nearIt.empty() || (nearIt[t] >> k & 1); };
        std::unordered_map<unsigned long long, std::pair<label, label>> trisOfEdge;
        if( !taper && !bare ) trisOfEdge.reserve(2*nTri);
        std::unordered_set<unsigned long long> crowded;           // more than two triangles
        for( label t = 0; t < nTri; ++t )
            for( label k = 0; k < 3; ++k )
            {
                if( !counts(t, k) ) continue;
                const unsigned long long key = edgeKey(surf[t][k], surf[t][(k + 1) % 3]);
                auto it = trisOfEdge.find(key);
                if( it == trisOfEdge.end() ) trisOfEdge[key] = std::make_pair(t, label(-1));
                else if( it->second.second < 0 ) it->second.second = t;
                else crowded.insert(key);
            }
        for( label t = 0; t < nTri; ++t )
            for( label k = 0; k < 3; ++k )
            {
                const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                if( a > b || !counts(t, k) ) continue;            // once per edge
                const unsigned long long key = edgeKey(a, b);
                const auto& tt = trisOfEdge[key];
                if( tt.second < 0 || crowded.count(key) ) continue;
                const scalar m = mag(fn[tt.first])*mag(fn[tt.second]);
                const bool sharp = surf[tt.first].region() != surf[tt.second].region()
                    || (m > VSMALL && (fn[tt.first] & fn[tt.second]) < 0.866*m);
                if( !sharp ) continue;
                if( offsetLayers && !(bare && isBare(surf[tt.first].region()) && isBare(surf[tt.second].region()))
                    && !(taper && surface.layeredRegion[surf[tt.first].region()]
                            && surface.layeredRegion[surf[tt.second].region()]
                            && surface.nearTaper(0.5*(sp[a] + sp[b]), 0, tt.first)) ) continue;
                sharpEdge.insert(key);
                sharpAt[a].push_back(b);
                sharpAt[b].push_back(a);
            }
        std::vector<char> isSharp(sharpAt.empty() ? 0 : sp.size(), 0);
        for( const auto& s : sharpAt ) isSharp[s.first] = 1;
        for( label t = 0; t < (sharpAt.empty() ? label(0) : nTri); ++t )
        {
            if( !isSharp[surf[t][0]] && !isSharp[surf[t][1]] && !isSharp[surf[t][2]] ) continue;
            const scalar m = mag(fn[t]);
            if( m < VSMALL ) continue;
            for( label k = 0; k < 3; ++k )
                if( isSharp[surf[t][k]] )
                {
                    auto it = sharpPointNormal.find(surf[t][k]);
                    if( it == sharpPointNormal.end() ) sharpPointNormal[surf[t][k]] = fn[t]/m;
                    else it->second += fn[t]/m;
                }
        }
    }
    // the points where the cut line of face fI from cut point u to v crosses
    // sharp edges, in order, each with its surface edge
    auto traceCorners = [&]
    (
        const label fI, const label u, const label v,
        std::vector<std::pair<point, unsigned long long>>& corners
    ) -> bool
    {
        corners.clear();
        const face& of = faces[fI];
        poly ofp(of.begin(), of.end());
        vector nF; point cF;
        polyGeometry(ofp, P, nF, cF);
        if( mag(nF) < VSMALL ) return false;
        nF /= mag(nF);
        scalar R = 0, h = 0;
        forAll(of, i)
        {
            R = max(R, mag(P[of[i]] - cF));
            h = max(h, mag(P[of.nextLabel(i)] - P[of[i]]));
        }
        // (how far off the triangles a cut point may lie; it must stay well
        // under the thickness of a thin part, or the line from one side
        // of it counts as arrived at the other at once)
        const scalar tol = 1e-3*h;
        auto insideFace = [&](const point& x, const scalar margin) -> bool
        {
            forAll(of, i)
            {
                const point& q0 = P[of[i]];
                const point& q1 = P[of.nextLabel(i)];
                if( (((q1 - q0) ^ (x - q0)) & nF) < margin*h*mag(q1 - q0) ) return false;
            }
            return true;
        };
        // The plane the line is followed in: through both cut points and
        // as near the face's own as that allows. (The face's points have
        // been pushed off the surface, so it is not flat, and a cut point
        // on one of its edges can lie 0.06 of the cell off its mean plane.)
        vector nP = nF;
        {
            const vector uv = P[v] - P[u];
            if( mag(uv) > VSMALL )
            {
                nP -= (nP & uv)*uv/magSqr(uv);
                if( mag(nP) < 0.5 ) return false;
                nP /= mag(nP);
            }
        }
        const point pP = P[u];
        vector shift = taper ? surface.taperShift(pP, h) : vector::zero;
        if( mag(shift ^ nP) > 1e-8*mag(shift) ) shift = vector::zero;
        // where each triangle near the face crosses that plane: a segment
        // between two of its edges
        struct seg { unsigned long long k[2]; point x[2]; };
        std::vector<seg> segs;
        std::unordered_map<unsigned long long, std::pair<label, label>> segsOfEdge;
        {
            const vector half(1.01*R, 1.01*R, 1.01*R);
            const boundBox bb(cF + shift - half, cF + shift + half);
            DynList<label> tris;
            octree_.findTrianglesInBox(bb, tris);
            std::vector<label> ts;
            forAll(tris, i) ts.push_back(tris[i]);
            std::sort(ts.begin(), ts.end());
            ts.erase(std::unique(ts.begin(), ts.end()), ts.end());
            for( const label t : ts )
            {
                if( t < 0 || t >= nTri ) continue;
                if( nClipPlanes && !cutRegion[surf[t].region()] ) continue;
                scalar d[3];
                for( label k = 0; k < 3; ++k )
                {
                    d[k] = (sp[surf[t][k]] - pP - shift) & nP;
                    if( d[k] == 0 ) d[k] = VSMALL;      // a corner in the plane counts as above it
                }
                seg sg;
                label n = 0;
                for( label k = 0; k < 3 && n < 2; ++k )
                {
                    const label k1 = (k + 1) % 3;
                    if( (d[k] > 0) == (d[k1] > 0) ) continue;
                    sg.k[n] = edgeKey(surf[t][k], surf[t][k1]);
                    sg.x[n] = sp[surf[t][k]] - shift + (d[k]/(d[k] - d[k1]))*(sp[surf[t][k1]] - sp[surf[t][k]]);
                    ++n;
                }
                if( n != 2 ) continue;
                const label id = segs.size();
                segs.push_back(sg);
                for( label e = 0; e < 2; ++e )
                {
                    auto it = segsOfEdge.find(sg.k[e]);
                    if( it == segsOfEdge.end() ) segsOfEdge[sg.k[e]] = std::make_pair(id, label(-1));
                    else if( it->second.second < 0 ) it->second.second = id;
                    else return false;                  // three triangles on one edge
                }
            }
        }
        auto distToSeg = [&](const point& x, const point& a, const point& b) -> scalar
        {
            const vector ab = b - a;
            const scalar l2 = magSqr(ab);
            const scalar s = l2 > VSMALL ? min(max(((x - a) & ab)/l2, scalar(0)), scalar(1)) : 0;
            return mag(x - (a + s*ab));
        };
        // the segment the first cut point lies on
        label s0 = -1;
        scalar best = tol;
        for( size_t i = 0; i < segs.size(); ++i )
        {
            const scalar dd = distToSeg(P[u], segs[i].x[0], segs[i].x[1]);
            if( dd < best ) { best = dd; s0 = i; }
        }
        if( s0 < 0 ) return false;
        // followed both ways round; one of them leaves the face, the other
        // reaches the second cut point
        for( label way = 0; way < 2; ++way )
        {
            corners.clear();
            point last = P[u];
            label sI = s0, e = way;
            bool reached = false;
            for( label step = 0; step < 200; ++step )
            {
                const seg& sg = segs[sI];
                if( distToSeg(P[v], last, sg.x[e]) < tol ) { reached = true; break; }
                if( !insideFace(sg.x[e], -1e-3) ) break;
                last = sg.x[e];
                if( sharpEdge.count(sg.k[e]) ) corners.push_back(std::make_pair(last, sg.k[e]));
                const auto it = segsOfEdge.find(sg.k[e]);
                if( it == segsOfEdge.end() ) break;
                const label next = it->second.first == sI ? it->second.second : it->second.first;
                if( next < 0 ) break;
                e = segs[next].k[0] == sg.k[e] ? 1 : 0;
                sI = next;
            }
            if( !reached ) continue;
            // a crossing on top of a cut point or of the crossing before it
            // is no point of its own
            std::vector<std::pair<point, unsigned long long>> kept;
            for( const auto& cr : corners )
            {
                if( mag(cr.first - P[u]) < 1e-3*h || mag(cr.first - P[v]) < 1e-3*h ) continue;
                if( !kept.empty() && mag(cr.first - kept.back().first) < 1e-3*h ) continue;
                if( !insideFace(cr.first, 1e-3) ) continue;
                kept.push_back(cr);
            }
            corners.swap(kept);
            return true;
        }
        corners.clear();
        return false;
    };
    // the triangle normal at a cut point
    auto normalAt = [&](const label p) -> vector
    {
        point nr; label tri;
        if( surface.rawSigned(P[p], nr, tri) >= GREAT || tri < 0 ) return vector::zero;
        const scalar m = mag(fn[tri]);
        return m > VSMALL ? vector(fn[tri]/m) : vector::zero;
    };
    // the cut-line points on sharp edges: their surface edge
    // why a junction point stayed on the straight cut line
    if( splitAtJunctions_ )
    {
        std::unordered_map<unsigned long long, label> junctionOf;
        std::vector<std::pair<label, poly*>> secondParts;
        for( auto& kv : clipped2 ) secondParts.push_back(std::make_pair(kv.first, &kv.second));
        // What a cut line from cut point u to cut point v across face fI
        // needs: the corners where it crosses sharp edges, or the junction
        // point where it passes from one patch to another. This is the work
        // of the stage (surface searches, a few per line), and it reads only
        // what is there before the loop below: it is done for all lines at
        // once on the threads there are, and the loop then puts the points
        // in, face by face in its order, so that the points get the numbers
        // they always had. (The loop used to do both, on one thread: 7 of 66
        // seconds of a Rotor 37 mesh on 16 threads.)
        struct junctionCounts { label noPlane = 0, notOnSurface = 0, parallel = 0, tooFar = 0, outsideFace = 0, recovered = 0, ontoWall = 0, nearRim = 0, rimOutside = 0; };
        struct lineItem
        {
            bool follow = false, traced = false, junction = false;
            std::vector<std::pair<point, unsigned long long>> corners;
            point xJ;
            junctionCounts d;
            // between the layers' outer edge and a wall without layers that is not one plane (rim), there:
            // on the line where the two meet (onRim), the normal of the grid face, and how near another
            // such point of the same cell makes the two one point
            bool rim = false, onRim = false;
            vector nFace = vector::zero;
            scalar mergeTol = 0, offPlane = 0;
            // taken outside the grid face (rimOut): across which edge of it, and how far; not to be (noOutside)
            bool rimOut = false, noOutside = false;
            unsigned long long outEdge = 0;
            scalar outBy = 0;
            // the line where the two meet passes outside the grid face across this edge of it (0: inside);
            // put onto the wall instead of onto that line
            unsigned long long rimBeyond = 0;
            bool placedOnWall = false;
        };
        // (the region of every cut point on a cut line, found once here: the
        // look-up keeps what it finds, which only one thread may do)
        {
            std::vector<label> ask;
            std::vector<char> seen(P.size(), 0);
            for( label k = 0; k < nFaces + label(secondParts.size()); ++k )
            {
                const poly& pf = k < nFaces ? clipped[k] : *secondParts[k - nFaces].second;
                for( size_t i = 0; i < pf.size(); ++i )
                {
                    const label u = pf[i], v = pf[(i + 1) % pf.size()];
                    if( u < nPoints || v < nPoints ) continue;
                    for( const label w : {u, v} )
                        if( !seen[w] ) { seen[w] = 1; if( !cutLines.regionOfPoint.count(w) ) ask.push_back(w); }
                }
            }
            std::vector<label> found(ask.size(), -1);
            const label nAsk = ask.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < nAsk; ++i ) found[i] = surface.regionAt(P[ask[i]]);
            for( label i = 0; i < nAsk; ++i ) cutLines.regionOfPoint[ask[i]] = found[i];
        }
        const std::unordered_map<label, label>& regionOfPoint = cutLines.regionOfPoint;
        const bool junctionOntoWall = offsetLayers && !std::getenv("CFMESH_NO_JUNCTION_HAIRS");
        auto junctionPoint = [&](const label fI, const label u, const label v, const label ru, const label rv,
                                 const label prevU, const label nextV, lineItem& R) -> point
        {
            junctionCounts& d = R.d;
            // between the layers' outer edge and a wall without layers that is not one plane
            label rimWall = -1;
            if( junctionOntoWall && (ru == surface.nSurfPatches) != (rv == surface.nSurfPatches) )
            {
                const label rw = ru == surface.nSurfPatches ? rv : ru;
                if( rw >= 0 && rw < surface.nSurfPatches && !surface.layeredRegion[rw] && !surface.flatRegion[rw] ) rimWall = rw;
            }
            // bisection on the nearest patch along the segment
            scalar a = 0, b = 1;
            for( label it2 = 0; it2 < 12; ++it2 )
            {
                const scalar m = 0.5*(a + b);
                (surface.regionAt(P[u] + m*(P[v] - P[u])) == ru ? a : b) = m;
            }
            const scalar m = min(max(0.5*(a + b), scalar(0.05)), scalar(0.95));
            point xJ = P[u] + m*(P[v] - P[u]);
            const point xLine = xJ;
            // Recover the sharp edge. The straight cut line from u
            // to v cuts the corner off (a chamfer one cell wide along
            // every edge between two patches). Where both ends lie on
            // the surface itself, the junction point goes to where
            // the two patches meet in the plane of this face: the
            // point on the tangent planes of both patches and on the
            // face plane, found in a few steps (curved patches).
            // Smooth junctions (planes nearly parallel) and points
            // that would leave the face stay on the straight line.
            {
                const face& of = faces[fI];
                poly ofp(of.begin(), of.end());
                vector nF; point cF;
                polyGeometry(ofp, P, nF, cF);
                const scalar L = mag(P[v] - P[u]);
                point pu, pv; vector nu, nv; scalar du = GREAT, dv = GREAT;
                const bool haveU = surface.regionPlane(ru, P[u], pu, nu, du);
                const bool haveV = surface.regionPlane(rv, P[v], pv, nv, dv);
                // (an end may sit off its surface by the distance cuts are
                // kept away from the ends of a grid edge)
                const scalar tol = max(0.02*L, 0.75*snapFraction_*max(hP[of[0]], L));
                // (the point where the two surfaces meet, as found below, whether or not it could be taken)
                bool haveRim = false;
                point xRim = xJ;
                if( !(haveU && haveV) ) ++d.noPlane;
                else if( !(du < tol && dv < tol) ) ++d.notOnSurface;
                if
                (
                    mag(nF) > VSMALL && L > VSMALL
                 && haveU && haveV && du < tol && dv < tol
                )
                {
                    nF /= mag(nF);
                    const point x0 = xJ;
                    point x = xJ;
                    bool ok = true;
                    for( label it3 = 0; it3 < 4 && ok; ++it3 )
                    {
                        point pa, pb; vector na, nb; scalar da, db;
                        if( !surface.regionPlane(ru, x, pa, na, da) || !surface.regionPlane(rv, x, pb, nb, db) ) { ok = false; ++d.noPlane; break; }
                        // na.x = na.pa, nb.x = nb.pb, nF.x = nF.x0
                        // Where the line the two surfaces meet in runs
                        // along the grid face (no single crossing), the
                        // third plane is the one across that line through
                        // the straight-line point: the nearest point of
                        // the line.
                        vector nT = nF;
                        scalar det = na & (nb ^ nT);
                        if( mag(det) < 0.17 )
                        {
                            nT = na ^ nb;
                            if( mag(nT) < 0.17 ) { ok = false; ++d.parallel; break; }
                            nT /= mag(nT);
                            det = na & (nb ^ nT);
                        }
                        const scalar ra = na & pa, rb = nb & pb, rf = nT & x0;
                        x = (ra*(nb ^ nT) + rb*(nT ^ na) + rf*(na ^ nb))/det;
                    }
                    if( ok ) { haveRim = true; xRim = x; }
                    if( ok && mag(x - x0) <= L )
                    {
                        // inside the (convex) face it lies in
                        scalar outBy = 0;
                        label outI = 0;
                        forAll(of, i)
                        {
                            const point& q0 = P[of[i]];
                            const point& q1 = P[of.nextLabel(i)];
                            const scalar o = -(((q1 - q0) ^ (x - q0)) & nF)/max(mag(q1 - q0), VSMALL);
                            if( o > outBy ) { outBy = o; outI = i; }
                        }
                        bool inside = outBy <= 1e-3*L;
                        if( !inside ) R.rimBeyond = edgeKey(of[outI], of.nextLabel(outI));
                        // Between the layers' outer edge and a wall without layers the line where the two
                        // meet mostly passes just outside the face, across an edge of it that is not cut:
                        // grid points near the surface are pushed off it by up to snapFraction of the
                        // local size, which draws the edges of their faces in (a sphere through a
                        // spherical far field: 37 such points, the line 0.1 to 6 mm outside faces of
                        // 45 mm). Within that distance the point is taken all the same, as long as the
                        // clipped face stays convex at the two cut points: it lies where the grid face
                        // was before its corner moved, in nobody else's part of the plane. (Brought back
                        // into the face and put onto the wall there instead, it stands above the outer
                        // edge by a few millimetres, and a small face of the outer edge between such a
                        // point and one on the meeting line stands so steeply that its column is turned
                        // over.)
                        if( !inside && rimWall >= 0 && !R.noOutside && outBy <= snapFraction_*hP[of[0]] && prevU >= 0 && nextV >= 0 )
                        {
                            const scalar way = ((P[u] - P[prevU]) ^ (P[v] - P[u])) & nF;
                            const scalar atU = ((P[u] - P[prevU]) ^ (x - P[u])) & nF;
                            const scalar atV = ((P[v] - x) ^ (P[nextV] - P[v])) & nF;
                            if( way != 0 && atU*way >= 0 && atV*way >= 0 )
                            {
                                inside = true;
                                ++d.rimOutside;
                                R.rimOut = true;
                                R.outBy = outBy;
                                R.outEdge = edgeKey(of[outI], of.nextLabel(outI));
                            }
                        }
                        if( inside ) { xJ = x; ++d.recovered; }
                        else ++d.outsideFace;
                    }
                    else if( ok ) ++d.tooFar;
                }
                // Left on the straight line, between the layers' outer edge and a wall without layers
                // that is not one plane (a flat one is cut by its plane): the point stands where the
                // two are equally far, off both. The outer edge is no boundary of the mesh, the wall
                // is: the piece of the cut face on the wall's side of the point is a face of that
                // wall which stands off it there, with nothing under it, and the layer column beside
                // it has its side open (a sphere through a spherical far field, five layers 0.75 of
                // a cell thick: 13 of 58 such points, the two surfaces meeting outside the grid face,
                // 126 boundary faces up to 29 mm off: a ring of wall as high as the layers). So the
                // point goes onto the wall, in the plane of this face: the wall's faces then lie on
                // the wall, and the outer edge runs up to it (its column ends on the wall:
                // cutLayerColumns, junctionFoot).
                // Where on the wall: as near the line where the two meet as this face allows. That
                // line mostly passes just outside the face (grid points near the surface are pushed
                // off it, which draws the face's edge in: on the sphere 37 such points, the line 0.1
                // to 6 mm outside faces of 45 mm), so the point found above is brought back along the
                // way to it, to just inside the face and no farther than the cut line is long, and
                // from there onto the wall. (Put onto the wall straight from the cut line instead,
                // the point lay up to 23 mm above the outer edge, where that is 33 mm from its wall:
                // the piece of cut face between such a point and one on the meeting line stood on
                // end, counted as a face of the wall by its centre, and no column fits under a face
                // that stands on end.)
                if( rimWall >= 0 && !d.recovered && mag(nF) > VSMALL && L > VSMALL )
                {
                    const label rw = rimWall;
                    {
                        const vector nFu = nF/mag(nF);
                        const point x0 = xJ;
                        // from a point of the face onto the wall, across the line the wall draws in the
                        // face's plane; false if that leaves the face or the reach of the cut line
                        auto ontoWall = [&](point x, point& at) -> bool
                        {
                            for( label it3 = 0; it3 < 4; ++it3 )
                            {
                                point pa; vector na; scalar da;
                                if( !surface.regionPlane(rw, x, pa, na, da) ) return false;
                                const vector t = na - (na & nFu)*nFu;
                                const scalar den = na & t;
                                // (the wall all but lies in the grid face: no line across it)
                                if( den < 0.03 ) return false;
                                x += ((na & (pa - x))/den)*t;
                            }
                            if( mag(x - x0) > L ) return false;
                            forAll(of, i)
                            {
                                const point& q0 = P[of[i]];
                                const point& q1 = P[of.nextLabel(i)];
                                if( (((q1 - q0) ^ (x - q0)) & nFu) < -1e-3*L*mag(q1 - q0) ) return false;
                            }
                            at = x;
                            return true;
                        };
                        bool placed = false;
                        if( haveRim )
                        {
                            scalar t = 1;
                            const scalar reach = mag(xRim - x0);
                            if( reach > 0.95*L ) t = 0.95*L/reach;
                            forAll(of, i)
                            {
                                const point& q0 = P[of[i]];
                                const vector e = P[of.nextLabel(i)] - q0;
                                const scalar a0 = (e ^ (x0 - q0)) & nFu, a1 = (e ^ (xRim - q0)) & nFu;
                                if( a1 < 0 ) t = min(t, a0 > 0 ? 0.95*a0/(a0 - a1) : scalar(0));
                            }
                            for( label k = 0; k < 4 && !placed && t > 0; ++k )
                            {
                                point at;
                                if( ontoWall(x0 + (1 - 0.2*k)*t*(xRim - x0), at) ) { xJ = at; placed = true; ++d.ontoWall; ++d.nearRim; R.placedOnWall = true; }
                            }
                        }
                        if( !placed )
                        {
                            point at;
                            if( ontoWall(x0, at) ) { xJ = at; ++d.ontoWall; R.placedOnWall = true; }
                        }
                    }
                }
                if( rimWall >= 0 && mag(nF) > VSMALL )
                {
                    R.rim = true;
                    R.onRim = d.recovered > 0;
                    R.nFace = nF/mag(nF);
                    R.mergeTol = 0.05*hP[of[0]];
                    R.offPlane = mag((xJ - xLine) & R.nFace);
                }
            }
            return xJ;
        };
        const label nLineFaces = nFaces + label(secondParts.size());
        std::vector<std::vector<lineItem>> lineItems(nLineFaces);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
        # endif
        for( label k = 0; k < nLineFaces; ++k )
        {
            const label fI = k < nFaces ? k : secondParts[k - nFaces].first;
            const poly& pf = k < nFaces ? clipped[fI] : *secondParts[k - nFaces].second;
            if( pf.empty() ) continue;
            std::vector<lineItem>& items = lineItems[k];
            for( size_t i = 0; i < pf.size(); ++i )
            {
                const label u = pf[i], v = pf[(i + 1) % pf.size()];
                if( u < nPoints || v < nPoints ) continue;
                if( items.empty() ) items.resize(pf.size());
                lineItem& R = items[i];
                const label ru = regionOfPoint.at(u), rv = regionOfPoint.at(v);
                const bool onBare = bare && isBare(ru) && isBare(rv);
                if( sharpEdges && (!offsetLayers || onBare || cutMesh.thinPair(u, v) || (taper && ru < 0 && rv < 0
                     && surface.nearTaper(P[u]) && surface.nearTaper(P[v]))) )
                {
                    R.follow = cutMesh.thinPair(u, v);
                    if( !R.follow ) R.follow = ru != rv;
                    if( !R.follow )
                    {
                        const vector nu = normalAt(u), nv = normalAt(v);
                        R.follow = (nu & nv) < 0.94;
                    }
                    if( R.follow )
                    {
                        R.traced = traceCorners(fI, u, v, R.corners);
                        // (a corner under the outer edge of layers beside it is not on the cut)
                        if( onBare && R.traced )
                            for( const auto& cr : R.corners ) if( !isBare(surface.regionAt(cr.first)) ) R.traced = false;
                        if( !R.traced ) R.corners.clear();
                        if( R.traced ) continue;
                    }
                }
                if( cutMesh.thinPair(u, v) ) continue;          // along a grid edge, through the solid
                if( ru < 0 || rv < 0 || ru == rv ) continue;
                R.junction = true;
                R.xJ = junctionPoint(fI, u, v, ru, rv, pf[(i + pf.size() - 1) % pf.size()], pf[(i + 2) % pf.size()], R);
            }
        }
        // Two such points of one cell, each taken outside its grid face across the edge the two faces
        // share, on cut lines that do not meet at a cut point: they have passed each other on the line
        // where the outer edge meets the wall, and the cell's cut face is folded between them (a bar
        // leaning through a spherical far field: a face of the outer edge folded over 4 mm at its
        // corner, whose column is not valid). Both are found again without leaving their faces.
        if( junctionOntoWall )
        {
            std::map<unsigned long long, std::vector<std::pair<label, label>>> byEdge;
            for( label k = 0; k < nLineFaces; ++k )
            {
                const std::vector<lineItem>& items = lineItems[k];
                for( size_t i = 0; i < items.size(); ++i )
                    if( items[i].junction && items[i].rimOut ) byEdge[items[i].outEdge].push_back({k, label(i)});
            }
            auto ends = [&](const std::pair<label, label>& ki, label& u, label& v)
            {
                const label fI = ki.first < nFaces ? ki.first : secondParts[ki.first - nFaces].first;
                const poly& pf = ki.first < nFaces ? clipped[fI] : *secondParts[ki.first - nFaces].second;
                u = pf[ki.second];
                v = pf[(ki.second + 1) % pf.size()];
            };
            std::set<unsigned long long> again;
            for( const auto& kv : byEdge )
            {
                const auto& at = kv.second;
                for( size_t a = 0; a < at.size(); ++a )
                    for( size_t b = a + 1; b < at.size(); ++b )
                    {
                        const lineItem& A = lineItems[at[a].first][at[a].second];
                        const lineItem& B = lineItems[at[b].first][at[b].second];
                        // (two faces of one cell, across each other at that edge)
                        if( mag(A.nFace & B.nFace) > 0.5 ) continue;
                        label uA, vA, uB, vB;
                        ends(at[a], uA, vA);
                        ends(at[b], uB, vB);
                        if( uA == uB || uA == vB || vA == uB || vA == vB ) continue;
                        again.insert(edgeKey(uA, vA));
                        again.insert(edgeKey(uB, vB));
                    }
            }
            if( !again.empty() )
                for( label k = 0; k < nLineFaces; ++k )
                {
                    const label fI = k < nFaces ? k : secondParts[k - nFaces].first;
                    const poly& pf = k < nFaces ? clipped[fI] : *secondParts[k - nFaces].second;
                    std::vector<lineItem>& items = lineItems[k];
                    for( size_t i = 0; i < items.size(); ++i )
                    {
                        lineItem& R = items[i];
                        const label u = pf[i], v = pf[(i + 1) % pf.size()];
                        if( !R.junction || !R.rimOut || !again.count(edgeKey(u, v)) ) continue;
                        R.d = junctionCounts();
                        R.rim = R.onRim = R.rimOut = R.placedOnWall = false;
                        R.rimBeyond = 0;
                        R.noOutside = true;
                        R.xJ = junctionPoint(fI, u, v, regionOfPoint.at(u), regionOfPoint.at(v), pf[(i + pf.size() - 1) % pf.size()], pf[(i + 2) % pf.size()], R);
                        ++cutLines.nJCrossed;
                    }
                }
        }
        // Two junction points between the layers' outer edge and a wall without layers, on the two cut
        // lines that leave one cut point across two faces of one cell: one point, where the piece of
        // that cell's cut face between them and the cut point has no area (the two lie within a
        // twentieth of the cell size), is turned over, or lies outside the cell (below).
        // Both stand on the line where the outer edge meets the wall, or beside it. Where that line
        // runs along one of the two faces (no crossing in its plane) the point of that face is the
        // nearest point of the line, off the face's plane, and it can lie where the point of the other
        // face is, or beyond it: the outer edge only touches the cell there. The piece of cut face is
        // then a needle of the outer edge without area, or one that faces away from its wall; such a
        // wall face is not valid, no merge of cells takes it away, and the cell was absorbed into the
        // wall: a pit in the wall at the layers' outer edge, whose faces no column fits under (a
        // sphere through a spherical far field: two such cells, 19 boundary faces up to 12 mm off).
        // As one point the piece is gone: the two cut lines to it from the cut point are one edge, of
        // the two faces, and the cell's cut face is a face of the other surface alone.
        struct rimPoint { unsigned long long key; label u, v; const lineItem* item; };
        std::vector<rimPoint> rimPoints;
        std::unordered_map<unsigned long long, label> rimMergedInto;     // line -> rimPoints index of the line whose point it takes
        if( junctionOntoWall )
        {
            std::unordered_map<unsigned long long, label> seen;
            std::unordered_map<label, std::vector<label>> atCut;
            for( label k = 0; k < nLineFaces; ++k )
            {
                const label fI = k < nFaces ? k : secondParts[k - nFaces].first;
                const poly& pf = k < nFaces ? clipped[fI] : *secondParts[k - nFaces].second;
                const std::vector<lineItem>& items = lineItems[k];
                if( pf.empty() || items.empty() ) continue;
                for( size_t i = 0; i < pf.size(); ++i )
                {
                    const lineItem& R = items[i];
                    if( !R.junction || !R.rim ) continue;
                    const label u = pf[i], v = pf[(i + 1) % pf.size()];
                    const unsigned long long key = edgeKey(u, v);
                    if( seen.count(key) ) continue;
                    seen[key] = rimPoints.size();
                    atCut[u].push_back(rimPoints.size());
                    atCut[v].push_back(rimPoints.size());
                    rimPoints.push_back({key, u, v, &R});
                }
            }
            std::vector<label> root(rimPoints.size());
            std::iota(root.begin(), root.end(), 0);
            std::function<label(label)> rootOf = [&](label x) { while( root[x] != x ) x = root[x] = root[root[x]]; return x; };
            // (in the order of the cut points' numbers: the same on every run)
            std::vector<label> cuts;
            for( const auto& kv : atCut ) if( kv.second.size() > 1 ) cuts.push_back(kv.first);
            std::sort(cuts.begin(), cuts.end());
            for( const label c : cuts )
            {
                const std::vector<label>& at = atCut[c];
                for( size_t a = 0; a < at.size(); ++a )
                    for( size_t b = a + 1; b < at.size(); ++b )
                    {
                        const rimPoint& A = rimPoints[at[a]];
                        const rimPoint& B = rimPoints[at[b]];
                        const lineItem& RA = *A.item;
                        const lineItem& RB = *B.item;
                        // (two faces of one cell at the grid edge of the cut point: not in one plane)
                        if( mag(RA.nFace & RB.nFace) > 0.5 ) continue;
                        bool one = mag(RA.xJ - RB.xJ) <= min(RA.mergeTol, RB.mergeTol);
                        // The line where the two meet passes outside both faces, across the edge they
                        // share (where the cut point is): it runs past that corner of the cell, outside
                        // it, and the piece of cut face between the two points and the cut point lies
                        // beyond it, standing on end (a bar leaning through a spherical far field: one
                        // such piece, a face of the outer edge 0.4 mm wide and 20 mm long, its column
                        // not valid).
                        if( !one && RA.rimBeyond && RA.rimBeyond == RB.rimBeyond ) one = true;
                        if( !one )
                        {
                            // The cell the two faces share lies, for each, on the side the other face
                            // is on: its owner's side is behind the face's normal. In that cell's own
                            // order one face runs from the cut point to its junction point and the
                            // other from its junction point to the cut point; the cut face, which
                            // closes the cell, runs the other way: junction point of the first, cut
                            // point, junction point of the second. It must face the solid: away from
                            // the flow side of the surface the cut point lies on.
                            const label otherA = A.u == c ? A.v : A.u, otherB = B.u == c ? B.v : B.u;
                            const bool ownA = ((P[otherB] - P[c]) & RA.nFace) < 0;
                            const bool ownB = ((P[otherA] - P[c]) & RB.nFace) < 0;
                            const bool outA = (A.u == c) == ownA, outB = (B.u == c) == ownB;
                            const auto ir = regionOfPoint.find(c);
                            if( outA != outB && ir != regionOfPoint.end() && ir->second >= 0 )
                            {
                                const point& first = outA ? RA.xJ : RB.xJ;
                                const point& last = outA ? RB.xJ : RA.xJ;
                                const vector nT = (P[c] - first) ^ (last - first);
                                point on; vector n0; scalar d0;
                                if( surface.regionPlane(ir->second, P[c], on, n0, d0) && (nT & n0) >= 0 ) one = true;
                            }
                        }
                        if( !one ) continue;
                        const label ra = rootOf(at[a]), rb = rootOf(at[b]);
                        if( ra == rb ) continue;
                        // the one on the meeting line stays, else one on the wall; of two such, the one
                        // in the plane of its face
                        const lineItem& Ka = *rimPoints[ra].item;
                        const lineItem& Kb = *rimPoints[rb].item;
                        const label rankA = Ka.onRim ? 2 : Ka.placedOnWall ? 1 : 0;
                        const label rankB = Kb.onRim ? 2 : Kb.placedOnWall ? 1 : 0;
                        const bool keepB = rankA != rankB ? rankB > rankA : Kb.offPlane < Ka.offPlane;
                        if( keepB ) root[ra] = rb; else root[rb] = ra;
                    }
            }
            for( size_t i = 0; i < rimPoints.size(); ++i )
            {
                const label r = rootOf(i);
                if( r != label(i) ) { rimMergedInto[rimPoints[i].key] = r; ++cutLines.nJMerged; }
            }
        }
        // the junction point of a cut line, made the first time the line comes
        auto makeJunctionPoint = [&](const unsigned long long key, const lineItem& R, const label u, const label v) -> label
        {
            const point xJ = R.xJ;
            nJNoPlane += R.d.noPlane; nJNotOnSurface += R.d.notOnSurface; nJParallel += R.d.parallel;
            nJTooFar += R.d.tooFar; nJOutsideFace += R.d.outsideFace; nJunctionRecovered += R.d.recovered;
            cutLines.nJOntoWall += R.d.ontoWall;
            cutLines.nJNearRim += R.d.nearRim;
            cutLines.nJRimOutside += R.d.rimOutside;
            // a junction point that lands on an end of its cut line
            // (the end already lies on the edge between the patches)
            // is that end: a second point there leaves faces without
            // area and cells that do not close
            const scalar Lj = mag(P[v] - P[u]);
            label id = -1;
            if( mag(xJ - P[u]) < 1e-6*Lj ) id = u;
            else if( mag(xJ - P[v]) < 1e-6*Lj ) id = v;
            else
            {
                id = P.size();
                P.push_back(xJ);
            }
            junctionOf.emplace(key, id);
            ++nJunctionPoints;
            return id;
        };
        for( label k = 0; k < nFaces + label(secondParts.size()); ++k )
        {
            const label fI = k < nFaces ? k : secondParts[k - nFaces].first;
            poly& pf = k < nFaces ? clipped[fI] : *secondParts[k - nFaces].second;
            if( pf.empty() ) continue;
            poly out;
            bool changed = false;
            for( size_t i = 0; i < pf.size(); ++i )
            {
                const label u = pf[i], v = pf[(i + 1) % pf.size()];
                out.push_back(u);
                // cut lines join two cut points (new points)
                if( u < nPoints || v < nPoints ) continue;
                const lineItem& R = lineItems[k][i];
                if( sharpEdges && R.follow )
                {
                    if( R.traced )
                    {
                        ++nTraced;
                        for( const auto& cr : R.corners )
                        {
                            sharpEdgeOfPoint[P.size()] = cr.second;
                            out.push_back(P.size());
                            P.push_back(cr.first);
                            ++nTraceCorners;
                        }
                        if( !R.corners.empty() ) changed = true;
                        continue;
                    }
                    ++nTraceFailed;
                }
                if( !R.junction ) continue;                     // a thin pair, or one region
                const unsigned long long k = edgeKey(u, v);
                auto it = junctionOf.find(k);
                if( it == junctionOf.end() )
                {
                    // (the first face of the two at this line gives the point)
                    const auto mi = rimMergedInto.find(k);
                    if( mi != rimMergedInto.end() )
                    {
                        // one point with that of another line of the same cell (made here if that line has not come yet)
                        const rimPoint& other = rimPoints[mi->second];
                        const auto io = junctionOf.find(other.key);
                        const label id = io != junctionOf.end() ? io->second : makeJunctionPoint(other.key, *other.item, other.u, other.v);
                        junctionOf.emplace(k, id);
                    }
                    else makeJunctionPoint(k, R, u, v);
                    it = junctionOf.find(k);
                }
                if( it->second != u && it->second != v ) out.push_back(it->second);
                changed = true;
            }
            if( changed ) pf.swap(out);
        }
        isJunction.assign(P.size(), 0);
        for( const auto& kv : junctionOf ) isJunction[kv.second] = 1;
    }
}
