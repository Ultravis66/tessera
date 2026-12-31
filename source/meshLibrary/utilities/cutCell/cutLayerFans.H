/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Part of stage 5 of cutCellMesher::cut() (offset layers), before the columns:
    the faces on the layers' outer edge are cut along the rays of the fan round
    every sharp convex edge of the layered walls.

    Round such an edge the points of the outer edge that are nearest to the edge
    itself form a fan. Its columns can only be good cells if hairs leave the edge
    where the fan begins and ends (square to each of the two walls) and, round a
    knife edge, in the middle as well: then the last column on each wall is
    square at the edge, and the fan between them is made of wedges, as in an
    O-grid. Where the grid puts the points of the outer edge is chance (round a
    thin trailing edge often a single point behind it, whose hair then lies
    behind one of the walls), so the points are made: every edge of an outer-edge
    face that crosses one of those rays gets a point there, and the face is
    divided along the ray. The cut cell outside keeps its shape (the new points
    lie on its edges, its face is in two pieces).

    Included by cutCellMesher.C (at namespace level); cutLayerColumns calls it
    before the columns. Reads the surface data (the knife and concave edges);
    changes the new mesh in cutMeshData (outer-edge faces divided, points added)
    and fills the feet the columns must stand on (layerFanData).
\*---------------------------------------------------------------------------*/

// the smallest pyramid from the cell's centre to a face, as a share of an even split of its volume
static scalar fanCellPyramid
(
    const std::vector<poly>& nf,
    const std::vector<point>& P,
    const std::vector<std::pair<label, bool>>& faces
)
{
    const label n = faces.size();
    std::vector<vector> A(n); std::vector<point> C(n);
    point est = Zero;
    for( label i = 0; i < n; ++i )
    {
        polyGeometry(nf[faces[i].first], P, A[i], C[i]);
        if( !faces[i].second ) A[i] = -A[i];
        est += C[i];
    }
    est /= scalar(max(n, label(1)));
    scalar v3 = 0; vector sVC = Zero;
    for( label i = 0; i < n; ++i )
    {
        const scalar v = A[i] & (C[i] - est);
        v3 += v; sVC += v*(0.75*C[i] + 0.25*est);
    }
    if( v3 <= VSMALL ) return -1;
    const point ctr = sVC/v3;
    scalar worst = GREAT;
    for( label i = 0; i < n; ++i ) worst = min(worst, A[i] & (C[i] - ctr));
    return worst*n/v3;
}

//- gatherInOrder (parallelLists.H) for items with much work each, a search of the surface or the like:
//  worth all threads from a few hundred items on, where gatherInOrder stays on one below 50000
template<class T, class List, class Add>
static void gatherSlowOnes(const label n, List& out, const Add& add)
{
    const label size = 64;
    if( n >= 50000 || n < 4*size ) { gatherInOrder<T>(n, out, add); return; }
    std::vector<std::vector<T>> of((n + size - 1)/size);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
    # endif
    for( label b = 0; b < label(of.size()); ++b )
    {
        std::vector<T> mine;
        for( label i = b*size; i < min(n, (b + 1)*size); ++i ) add(i, mine);
        of[b].swap(mine);
    }
    joinLists(of, out);
}


void cutCellMesher::cutLayerFans(const surfaceData& surface, cutMeshData& cutMesh, layerFanData& fans)
{
    // reads
    const auto& layeredRegion = surface.layeredRegion;
    const auto& maxThick = surface.maxThick; const auto& keA = surface.keA; const auto& keB = surface.keB;
    const auto& keN1 = surface.keN1; const auto& keN2 = surface.keN2; const auto& ceA = surface.ceA;
    const auto& ceB = surface.ceB; const auto& ceMid = surface.ceMid; const auto& ceOut = surface.ceOut;
    const auto& ceH = surface.ceH; const auto& ceThick = surface.ceThick;
    const auto& ceLine = surface.ceLine; const auto& ceGrid = surface.ceGrid;
    const auto& ceCell = surface.ceCell; const auto& ceOrigin = surface.ceOrigin;
    const auto& keS1 = surface.keS1; const auto& keS2 = surface.keS2; const auto& keMid = surface.keMid;
    const auto& keBisect = surface.keBisect; const auto& keFan = surface.keFan;
    const auto& keLine = surface.keLine; const auto& keLineLength = surface.keLineLength;
    const auto& keLineTotal = surface.keLineTotal;
    const auto& keLineStep = surface.keLineStep; const auto& keLineCorner0 = surface.keLineCorner0;
    const auto& keLineCorner1 = surface.keLineCorner1;
    const auto& keLineBands = surface.keLineBands; const auto& keGrid = surface.keGrid;
    const auto& keCell = surface.keCell; const auto& keOrigin = surface.keOrigin;
    // changes: the new mesh
    std::vector<point>& P = cutMesh.P;
    std::vector<poly>& nf = cutMesh.nf;
    std::vector<label>& nfOwn = cutMesh.nfOwn;
    std::vector<label>& nfNei = cutMesh.nfNei;
    std::vector<char>& nfBoundary = cutMesh.nfBoundary;
    std::vector<label>& nfPatch = cutMesh.nfPatch;
    std::vector<char>& capFace = cutMesh.capFace;
    // fills: forcedFoot, fanAt, ridgeFoot of layerFanData (below)
    {

        // an outer-edge point made or chosen here -> its foot on the sharp edge
        auto& forcedFoot = fans.forcedFoot;
        auto& carriedFoot = fans.carriedFoot;
        // The fans in blocks (edges that do not run along the grid): every
        // point of the layers' outer edge near such an edge gets, once, its
        // place in the fan: along the line in steps (the planes across the
        // edge are at whole numbers) and round it in bands (the rays are at
        // whole numbers, 0 and keBands the normals of the two walls). Every
        // cut is made from these stored numbers, a new point has the number
        // of its ray or plane exactly, and a point close to a ray or plane
        // is put on it by changing its number, not by a tolerance at each
        // use. So the lines of the lattice are exact, they cross in one
        // point, and every face lies in one cell of the lattice. (Cut from
        // positions, each use had its own idea of where a point lay; the
        // faces left across a line, or beside the crossing of two, broke
        // the blocks.)
        typedef layerFanData::fanCoord fanCoord;
        auto& fanAt = fans.fanAt;
        sectionTimer fanSub_;
        sectionTimer finer_;
        fanSub_.next("cols f: fan rays");
        label nFanCuts = 0, nFanSnapped = 0, nFanSplits = 0, nFanMoved = 0, nFanMovedBack = 0;
        // the points moved out onto the layers' outer edge, with where they were made
        std::vector<std::pair<label, point>> fanMoved;
        bool anyFanEdge = false;
        for( const char c : keFan ) if( c ) anyFanEdge = true;
        // The faces of the layers' outer edge and their points are gone over several times here: they are
        // listed once, and faces divided and points made are added. (Every pass over the rays went through
        // all faces and points of the mesh on one thread, 35 million faces for a million of the outer edge.)
        // capFaces: those faces; capPts: their points; nearFaces: all faces of the mesh with such a point,
        // found when a crossing first needs them. Each ascending.
        std::vector<label> capFaces, capPts, nearFaces;
        rawList<char> isCap;
        bool capsKnown = false, nearKnown = false;
        auto findCaps = [&]()
        {
            if( capsKnown ) return;
            capFaces.clear(); capPts.clear();
            gatherInOrder<label>(label(nf.size()), capFaces, [&](const label f, std::vector<label>& mine) { if( capFace[f] ) mine.push_back(f); });
            fillList(isCap, P.size(), char(0));
            const label n = capFaces.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
            # endif
            for( label k = 0; k < n; ++k )
                for( const label v : nf[capFaces[k]] ) __atomic_store_n(&isCap[v], char(1), __ATOMIC_RELAXED);
            gatherInOrder<label>(label(P.size()), capPts, [&](const label v, std::vector<label>& mine) { if( isCap[v] ) mine.push_back(v); });
            capsKnown = true; nearKnown = false;
        };
        auto findNear = [&]()
        {
            findCaps();
            if( nearKnown ) return;
            nearFaces.clear();
            gatherInOrder<label>(label(nf.size()), nearFaces, [&](const label f, std::vector<label>& mine)
            {
                for( const label v : nf[f] ) if( isCap[v] ) { mine.push_back(f); return; }
            });
            nearKnown = true;
        };
        // a face cut off a face of the outer edge: at the end of the lists, as it is in the mesh
        auto addCap = [&](const label f) { capFaces.push_back(f); if( nearKnown ) nearFaces.push_back(f); };
        // a point made on an edge of these faces (onCap: one of them is of the outer edge)
        auto addPoint = [&](const label v, const bool onCap) { isCap.push_back(onCap); if( onCap ) capPts.push_back(v); };
        // the number of a point among some that are looked for (-1: none of them; put back after use)
        rawList<label> numberOf;
        auto growNumbers = [&]()
        {
            if( numberOf.empty() ) fillList(numberOf, P.size(), label(-1));
            else if( numberOf.size() < P.size() ) numberOf.resize(P.size(), label(-1));
        };
        // the faces at each of these points of the outer edge, ascending
        std::vector<std::vector<label>> facesAt;
        auto findFacesAt = [&](const std::vector<label>& points)
        {
            findNear();
            growNumbers();
            facesAt.clear();
            for( const label v : points ) if( numberOf[v] < 0 ) { numberOf[v] = facesAt.size(); facesAt.emplace_back(); }
            struct pointFace { label number, f; };
            std::vector<pointFace> all;
            gatherInOrder<pointFace>(label(nearFaces.size()), all, [&](const label k, std::vector<pointFace>& mine)
            {
                for( const label v : nf[nearFaces[k]] ) if( numberOf[v] >= 0 ) mine.push_back(pointFace{numberOf[v], nearFaces[k]});
            });
            for( const pointFace& x : all ) facesAt[x.number].push_back(x.f);
        };
        // the faces at the edge a b, and where a point on it goes in each (from: the end whose faces were found)
        auto facesAtEdge = [&](const label from, const label a, const label b, std::vector<std::pair<label, label>>& at)
        {
            at.clear();
            for( const label f : facesAt[numberOf[from]] )
            {
                const poly& L = nf[f];
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label u = L[i], w = L[(i + 1) % L.size()];
                    if( (u == a && w == b) || (u == b && w == a) ) { at.push_back(std::make_pair(f, label(i + 1))); break; }
                }
            }
        };
        // The faces of the outer edge that a line of points enters and leaves once, divided along it.
        // onLine: the line of each point, + 1 (0: none). Up to turns times each: one face may be crossed
        // by several lines. Only the faces with two such points are looked at.
        auto divideAlong = [&](const rawList<label>& onLine, const label turns, label& nDivided)
        {
            std::vector<label> todo;
            gatherInOrder<label>(label(capFaces.size()), todo, [&](const label k, std::vector<label>& mine)
            {
                label n = 0;
                for( const label v : nf[capFaces[k]] ) if( onLine[v] ) ++n;
                if( n > 1 ) mine.push_back(capFaces[k]);
            });
            for( size_t m = 0; m < todo.size(); ++m )
            {
                const label f = todo[m];
                for( label again = 0; again < turns; ++again )
                {
                    const poly L = nf[f];
                    const label n = L.size();
                    label i0 = -1, i1 = -1;
                    for( label i = 0; i < n && i1 < 0; ++i )
                    {
                        if( !onLine[L[i]] ) continue;
                        label j = -1, cnt = 0;
                        for( label k = 0; k < n; ++k ) if( onLine[L[k]] == onLine[L[i]] ) { ++cnt; if( k != i ) j = k; }
                        if( cnt != 2 || j < i ) continue;
                        if( j - i < 2 || i + n - j < 2 ) continue;
                        i0 = i; i1 = j;
                    }
                    if( i1 < 0 ) break;
                    poly A(L.begin() + i0, L.begin() + i1 + 1), B(L.begin() + i1, L.end());
                    B.insert(B.end(), L.begin(), L.begin() + i0 + 1);
                    nf[f] = A;
                    const label g = nf.size();
                    nf.push_back(B); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                    nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                    addCap(g);
                    todo.push_back(g);
                    ++nDivided;
                }
            }
        };
        if( anyFanEdge )
        {
            // the nearest sharp edge of a point within reach of the hash grid, and the point on it
            auto knifeNear = [&](const point& x, point& E) -> label
            {
                const vector g = (x - keOrigin)/keCell;
                const auto it = keGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
                if( it == keGrid.end() ) return -1;
                label best = -1; scalar bestD = GREAT;
                for( const label e : it->second )
                {
                    const vector ab = keB[e] - keA[e];
                    const scalar u = max(scalar(0), min(scalar(1), ((x - keA[e]) & ab)/max(ab & ab, VSMALL)));
                    const point q = keA[e] + u*ab;
                    const scalar d = mag(x - q);
                    if( d < bestD ) { bestD = d; best = e; E = q; }
                }
                return best;
            };
            // the ray function of pass k at x, against the line of edge e: 0 and 1 change sign
            // where the fan begins on wall 1 and 2 (negative in the fan), 2 in the middle of the fan
            auto rayValue = [&](const point& x, const label e, const int k, vector& r) -> scalar
            {
                vector t = keB[e] - keA[e];
                t /= max(mag(t), VSMALL);
                r = (x - keA[e]) - (((x - keA[e]) & t))*t;
                return k == 0 ? (r & keS1[e]) : (k == 1 ? (r & keS2[e]) : (r & keMid[e]));
            };
            const scalar snapT = 0.15;
            findCaps();
            // the sharp edge that each point of the outer edge is within reach of (-1: none)
            rawList<label> seg;
            fillList(seg, P.size(), label(-1));
            auto edgeInReach = [&](const label v) -> label
            {
                point E;
                const label e = knifeNear(P[v], E);
                return e >= 0 && mag(P[v] - E) <= keCell ? e : label(-1);
            };
            {
                const label n = capPts.size();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(n < 512 ? 1 : threadBudget::requested()) schedule(dynamic, 256)
                # endif
                for( label k = 0; k < n; ++k ) seg[capPts[k]] = edgeInReach(capPts[k]);
            }
            // the line of sharp edges whose ray a point lies on, + 1 (0 again after each pass)
            rawList<label> onRay;
            fillList(onRay, P.size(), label(0));
            // (the fans in blocks, keFan 2, are cut further down, by stored coordinates)
            for( const int pass : {0, 1, 2} )
            {
                finer_.next("cols f: rays, crossings");
                // the sharp edge whose ray may cross the edge a b, and whether the two ends lie on its two sides
                auto edgeFor = [&](const label a, const label b) -> label { return seg[a] >= 0 ? seg[a] : seg[b]; };
                auto crossed = [&](const label a, const label b) -> bool
                {
                    const label e = edgeFor(a, b);
                    if( e < 0 || keFan[e] != 1 || (pass == 2 && !keBisect[e]) ) return false;
                    vector r;
                    return !(rayValue(P[a], e, pass, r)*rayValue(P[b], e, pass, r) >= 0);
                };
                // The edges that a ray may cross, found on all threads, then each once, the way round that
                // its first face has it. (An edge whose ends are nearest to two different sharp edges is
                // tried by the one its first point is nearest to; it is listed here if either way crosses.)
                struct capEdge { label a, b; };
                std::vector<capEdge> edges;
                gatherSlowOnes<capEdge>(label(capFaces.size()), edges, [&](const label k, std::vector<capEdge>& mine)
                {
                    const poly& L = nf[capFaces[k]];
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label a = L[i], b = L[(i + 1) % L.size()];
                        if( seg[a] < 0 && seg[b] < 0 ) continue;
                        if( crossed(a, b) || crossed(b, a) ) mine.push_back(capEdge{a, b});
                    }
                });
                label nEdges = 0;
                {
                    std::unordered_set<unsigned long long> seen;
                    for( const capEdge& x : edges ) if( seen.insert(edgeKey(x.a, x.b)).second ) edges[nEdges++] = x;
                }

                // where an edge crosses the ray: valid if the crossing lies in the fan's own
                // reach, on the flow side, and its nearest wall point is on the sharp edge
                struct crossing { label a, b; scalar t; point x, foot; vector r; label line; };
                auto crossingAt = [&](const label a, const label b, crossing& c) -> bool
                {
                    if( !crossed(a, b) ) return false;
                    const label e = edgeFor(a, b);
                    vector ra, rb;
                    const scalar ga = rayValue(P[a], e, pass, ra), gb = rayValue(P[b], e, pass, rb);
                    c.a = a; c.b = b; c.t = ga/(ga - gb);
                    c.x = P[a] + c.t*(P[b] - P[a]);
                    vector rc;
                    rayValue(c.x, e, pass, rc);
                    const scalar dist = mag(rc);
                    const label ec = knifeNear(c.x, c.foot);
                    if( ec < 0 || keFan[ec] != 1 || dist < VSMALL || dist > 1.5*surface.edgeLimit(c.foot, maxThick) ) return false;
                    if( pass == 0 && (rc & keN1[e]) < 0.5*dist ) return false;
                    if( pass == 1 && (rc & keN2[e]) < 0.5*dist ) return false;
                    if( pass == 2 && ((rc & keS1[e]) > 1e-6*dist || (rc & keS2[e]) > 1e-6*dist) ) return false;
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, c.x, 10, true, &layeredRegion);
                    if( region < 0 || mag(nl - c.foot) > 0.1*dist ) return false;
                    c.r = rc/dist;
                    c.line = keLine[e];
                    return true;
                };
                std::vector<crossing> found(nEdges);
                {
                    std::vector<char> valid(nEdges, 0);
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(nEdges < 32 ? 1 : threadBudget::requested()) schedule(dynamic, 8)
                    # endif
                    for( label k = 0; k < nEdges; ++k ) valid[k] = crossingAt(edges[k].a, edges[k].b, found[k]);
                    label n = 0;
                    for( label k = 0; k < nEdges; ++k ) if( valid[k] ) { if( n != k ) found[n] = found[k]; ++n; }
                    found.resize(n);
                }
                if( found.empty() ) continue;
                finer_.next("cols f: rays, points made");
                // a crossing close to an end of its edge takes that point for the ray
                for( const crossing& c : found )
                {
                    const label v = c.t < snapT ? c.a : (c.t > 1 - snapT ? c.b : -1);
                    if( v < 0 || onRay[v] ) continue;
                    onRay[v] = c.line + 1;
                    point E;
                    if( knifeNear(P[v], E) >= 0 ) forcedFoot[v] = E;
                    ++nFanSnapped;
                }
                // the others get a point, in every face at that edge
                // (not where an end of the edge was taken for a ray, any ray: cutting on at a corner where two
                // lines' rays meet left an open cell on a plate and on a box at the domain's wall)
                auto notCut = [&](const crossing& c) -> bool { return onRay[c.a] || onRay[c.b]; };
                std::vector<label> ends;
                for( const crossing& c : found ) ends.push_back(seg[c.a] >= 0 ? c.a : c.b);
                findFacesAt(ends);
                const label nP0 = P.size();
                // The crossing lies on a straight edge of the outer-edge
                // faces, inside the rounded outer edge they stand for
                // (round a thin edge that is a few faces only): the wedges
                // of the fan would have sides of unequal length and lean.
                // The point goes out along the ray onto the layers' outer
                // edge itself, within the plane of the grid face its edge
                // lies in, so that face stays flat. (moved: it was moved out.
                // Reads the faces at the edge that are not of the outer edge,
                // and writes nothing.)
                auto pointAt = [&](const crossing& c, const std::vector<std::pair<label, label>>& at, bool& moved) -> point
                {
                    moved = false;
                    point x = c.x;
                    vector nF = vector::zero;
                    bool any = false, flat = true;
                    for( const auto& fi : at )
                    {
                        if( capFace[fi.first] ) continue;
                        vector a; point ctr;
                        polyGeometry(nf[fi.first], P, a, ctr);
                        if( mag(a) < VSMALL ) continue;
                        a /= mag(a);
                        if( !any ) { nF = a; any = true; }
                        else if( mag(a & nF) < 0.999 ) flat = false;
                    }
                    vector m = c.r - (c.r & nF)*nF;
                    // the point moves into the cut cells outside: at most
                    // a third of the way across the grid face it lies in
                    // (a small face would fold over)
                    scalar room = GREAT;
                    if( any && flat && mag(m) > 0.5 )
                    {
                        m /= mag(m);
                        for( const auto& fi : at )
                        {
                            if( capFace[fi.first] ) continue;
                            const poly& L = nf[fi.first];
                            const label n = L.size();
                            for( label i = 0; i < n; ++i )
                            {
                                const label u = L[i], w = L[(i + 1) % n];
                                if( (u == c.a && w == c.b) || (u == c.b && w == c.a) ) continue;
                                // where the line c.x + lambda m meets the edge u-w, in the face's plane
                                const vector d = P[w] - P[u];
                                const vector k = nF ^ d;
                                const scalar den = m & k;
                                if( mag(den) < VSMALL ) continue;
                                const scalar lambda = ((P[u] - c.x) & k)/den;
                                const scalar s = ((c.x + lambda*m - P[u]) & d)/max(d & d, VSMALL);
                                if( lambda > 0 && s >= -1e-9 && s <= 1 + 1e-9 ) room = min(room, lambda);
                            }
                        }
                    }
                    if( any && flat && mag(m) > 0.5 && room < GREAT )
                    {
                        auto outside = [&](const scalar lambda) -> scalar
                        {
                            point nl; label pl;
                            return surface.layerDistance(c.x + lambda*m, -1, 2*maxThick, nl, pl);
                        };
                        scalar lo = 0, hi = min(mag(P[c.a] - P[c.b]), room/3.0);
                        if( outside(lo) < 0 )
                        {
                            if( outside(hi) > 0 )
                                for( label it = 0; it < 40; ++it )
                                {
                                    const scalar mid = 0.5*(lo + hi);
                                    if( outside(mid) > 0 ) hi = mid; else lo = mid;
                                }
                            x = c.x + hi*m;
                            moved = true;
                        }
                    }
                    return x;
                };
                // Each crossing's point worked out first, together, from the faces as they are
                // before any point is put in. Putting a point in changes only the faces at its own
                // edge (each edge has one crossing at most): a crossing takes the point worked out
                // so unless a face at its edge that is not of the outer edge got a point earlier
                // in the loop, and works it out again then, in turn.
                const label nFound = found.size();
                std::vector<point> placeOf(nFound);
                std::vector<char> movedOf(nFound, 0);
                std::unordered_set<label> gotPoint;
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nFound < 16 ? 1 : threadBudget::requested()) schedule(dynamic, 4)
                # endif
                for( label k = 0; k < nFound; ++k )
                {
                    const crossing& c = found[k];
                    if( notCut(c) ) continue;
                    std::vector<std::pair<label, label>> at;
                    facesAtEdge(ends[k], c.a, c.b, at);
                    bool moved = false;
                    placeOf[k] = pointAt(c, at, moved);
                    movedOf[k] = moved;
                }
                std::vector<std::pair<label, label>> at;
                for( label k = 0; k < nFound; ++k )
                {
                    const crossing& c = found[k];
                    if( notCut(c) ) continue;
                    facesAtEdge(ends[k], c.a, c.b, at);
                    bool again = false, onCap = false;
                    for( const auto& fi : at )
                    {
                        if( capFace[fi.first] ) onCap = true;
                        else if( gotPoint.count(fi.first) ) again = true;
                    }
                    bool moved = movedOf[k];
                    const point x = again ? pointAt(c, at, moved) : placeOf[k];
                    if( moved ) fanMoved.push_back(std::make_pair(label(P.size()), c.x));
                    const label nw = P.size();
                    P.push_back(x);
                    addPoint(nw, onCap);
                    seg.push_back(onCap ? edgeInReach(nw) : label(-1));
                    onRay.push_back(c.line + 1);
                    {
                        point E;
                        forcedFoot[nw] = knifeNear(x, E) >= 0 ? E : c.foot;
                    }
                    ++nFanCuts;
                    for( const auto& fi : at )
                    {
                        nf[fi.first].insert(nf[fi.first].begin() + fi.second, nw);
                        if( !capFace[fi.first] ) gotPoint.insert(fi.first);
                    }
                }
                finer_.next("cols f: rays, faces divided");
                // a face a ray enters and leaves once is divided along it;
                // one face may be crossed by the rays of several edges (a
                // thin plate's edge is two sharp edges side by side)
                divideAlong(onRay, 8, nFanSplits);
                for( const label v : ends ) numberOf[v] = -1;
                for( const crossing& c : found ) onRay[c.a] = onRay[c.b] = 0;
                for( label v = nP0; v < label(P.size()); ++v ) onRay[v] = 0;
            }
            finer_.stop();
            fanSub_.next("cols f: fans in blocks");
            // ---- the fans in blocks
            bool anyBlockEdge = false;
            for( const char c : keFan ) if( c == 2 ) anyBlockEdge = true;
            label nBlockCuts = 0, nBlockSplits = 0, nBlockOnLine = 0;
            if( anyBlockEdge )
            {
                capsKnown = false;          // (these add faces and points of their own)
                // whether line has a plane across it at step k (an open line: at its ends only in a corner)
                auto planeAt = [&](const label line, const label k) -> bool
                {
                    if( keLineLength[line] > 0 ) return true;
                    const label n = max(label(1), label(std::floor(keLineTotal[line]/keLineStep[line] + 0.5)));
                    return (k > 0 && k < n) || (k == 0 && keLineCorner0[line]) || (k == n && keLineCorner1[line]);
                };
                // whether point v, off bands outside the fan of edge e over a wall (E: its nearest point of the
                // edge), lies within a third of the cell size there of the fan's first or last ray
                auto nearRay = [&](const label e, const label v, const point& E, const scalar off) -> bool
                {
                    const scalar band = surface.kePhi[e]/scalar(max(surface.keBands[e], label(1)));
                    return mag(P[v] - E)*std::sin(min(off*band, scalar(1.5))) < 0.33*surface.keH[e];
                };
                // ---- The corners: a vertex of the surface where lines with a fan in blocks end among
                // three sharp edges or more (a corner of a box). Each fan ends there at the plane across
                // its line through the corner. Beyond the planes of all of them the nearest wall point is
                // the corner itself: the points of the outer edge there stand on the corner, and their
                // faces are cones from it. So the outer edge round a corner has, for each line, its fan,
                // the walls beside its two end rays, and the cone; they are divided by lines of the
                // lattice like any other: the end of each fan (an arc from its first ray to its last),
                // and the end rays. At the point over the corner on each wall four of them meet: the
                // ends of two fans and an end ray of each; the end of the one fan is continued by the end
                // ray of the other. That point is a point of the lattice (made where a face holds it).
                // (Before, a point beyond the end was held at the end of whichever line was found for
                // it and counted as a point of that fan; the rays of that fan cut on through the cone, a
                // face with points of two lines was cut by neither, and the faces at a corner lay across
                // the first four planes of three lines: 68 of 95 failed blocks of a box turned against
                // the grid, with layers eight cells thick, stood at its corners.)
                struct lineEnd { label line, end, e, v, bands; scalar tEnd; point at; vector n1, n2, dir; };
                std::unordered_map<label, std::vector<lineEnd>> cornerLines;        // vertex -> the lines that end there
                std::vector<std::vector<label>> lineCorner(keLineTotal.size());     // line -> the corners it ends in
                for( label line = 0; line < label(keLineTotal.size()); ++line )
                {
                    if( keLineLength[line] > 0 || label(surface.keLineEdges.size()) <= line || surface.keLineEdges[line].empty() ) continue;
                    for( label end = 0; end < 2; ++end )
                    {
                        if( !(end == 0 ? keLineCorner0[line] : keLineCorner1[line]) ) continue;
                        const label e = end == 0 ? surface.keLineEdges[line].front() : surface.keLineEdges[line].back();
                        if( keFan[e] != 2 ) continue;
                        // (the line runs from A to B along an edge that is not flipped)
                        const bool atA = (end == 0) != bool(surface.keFlip[e]);
                        lineEnd le;
                        le.line = line; le.end = end; le.e = e; le.bands = keLineBands[line];
                        le.v = atA ? surface.keVa[e] : surface.keVb[e];
                        le.tEnd = end == 0 ? scalar(0) : scalar(max(label(1), label(std::floor(keLineTotal[line]/keLineStep[line] + 0.5))));
                        le.at = atA ? keA[e] : keB[e];
                        le.n1 = atA ? surface.keN1a[e] : surface.keN1b[e];
                        le.n2 = atA ? surface.keN2a[e] : surface.keN2b[e];
                        le.n1 /= max(mag(le.n1), VSMALL); le.n2 /= max(mag(le.n2), VSMALL);
                        // (from the corner along the line)
                        le.dir = atA ? keB[e] - keA[e] : keA[e] - keB[e];
                        le.dir /= max(mag(le.dir), VSMALL);
                        cornerLines[le.v].push_back(le);
                        lineCorner[line].push_back(le.v);
                    }
                }
                // how far along the line a place lies from its end there, in steps (negative: beyond the end)
                auto fromEnd = [](const lineEnd& le, const scalar t) -> scalar { return le.end == 0 ? t : le.tEnd - t; };
                auto beyondEnd = [&](const label line, const scalar t) -> bool
                {
                    for( const label cv : lineCorner[line] )
                        for( const lineEnd& le : cornerLines.find(cv)->second )
                            if( le.line == line && fromEnd(le, t) < -1e-6 ) return true;
                    return false;
                };
                // the place of x against the end of a line: round the line's edge there, and along that
                // edge continued beyond the end (not held at it)
                auto rawPlace = [&](const lineEnd& le, const point& x, fanCoord& c)
                {
                    scalar held;
                    c.line = le.line; c.e = le.e; c.corner = -1;
                    surface.fanPlace(le.e, x, c.a, held);
                    c.t = surface.lineParam(le.e, x)/keLineStep[le.line];
                };
                // the end ray (0 or the last) of the fan at line end a that lies on the wall it shares with the
                // fan at line end b of the same corner, or -1
                auto rayTo = [](const lineEnd& a, const lineEnd& b) -> label
                {
                    scalar best = 0.9; label r = -1;
                    for( const vector& m : {b.n1, b.n2} )
                    {
                        if( (a.n1 & m) > best ) { best = a.n1 & m; r = 0; }
                        if( (a.n2 & m) > best ) { best = a.n2 & m; r = a.bands; }
                    }
                    return r;
                };
                // Where the ends of two fans meet on the wall between them, a step along the one line is a
                // turn round the other. A point is the point over the corner there only if it is within reach
                // of it by the measures of both lines: a twentieth of a step along each, and a twenty-fifth
                // of a band round each. (Taken as that point by the reach of one line alone - a twenty-fifth
                // of a band is 4.7 mm under layers 0.15 m thick - a point stood 1.8 mm beyond the end of the
                // other line and counted as on it: the face of that fan beside it crossed itself, and two
                // points 1.9 mm apart were both that point, with a sliver inside out between them.)
                // le: a line end, m: its end ray, x: a point. 1: it is that point, 0: it is not, -1: no fan
                // in blocks ends on the other edge of that wall.
                auto meetsAt = [&](const lineEnd& le, const label m, const point& x) -> int
                {
                    const lineEnd* lo = nullptr;
                    for( const lineEnd& o : cornerLines.find(le.v)->second )
                        if( o.line != le.line && rayTo(le, o) == m && rayTo(o, le) >= 0 ) lo = &o;
                    if( !lo ) return -1;
                    const scalar T = mag(x - le.at);
                    const vector d = x - (le.at + T*(m == 0 ? le.n1 : le.n2));
                    const scalar bandX = surface.kePhi[le.e]/scalar(max(surface.keBands[le.e], label(1)));
                    const scalar bandY = surface.kePhi[lo->e]/scalar(max(surface.keBands[lo->e], label(1)));
                    return
                    (
                        mag(d & le.dir) <= min(0.05*keLineStep[le.line], 0.04*bandY*T)
                     && mag(d & lo->dir) <= min(0.05*keLineStep[lo->line], 0.04*bandX*T)
                    ) ? 1 : 0;
                };
                // that point of each wall of each corner, once it is there: one point, and no second beside it
                std::map<std::array<label, 3>, label> meetPoint;
                auto meetSlot = [&](const lineEnd& le, const label m) -> label*
                {
                    for( const lineEnd& o : cornerLines.find(le.v)->second )
                        if( o.line != le.line && rayTo(le, o) == m && rayTo(o, le) >= 0 )
                            return &meetPoint.emplace(std::array<label, 3>{{le.v, min(le.line, o.line), max(le.line, o.line)}}, label(-1)).first->second;
                    return nullptr;
                };
                // close to a ray: on it; in the fan and close to a plane: on it
                auto snapPlace = [&](const label v, const point& E, fanCoord& c, const bool planes, const bool count)
                {
                    const label nB = keLineBands[c.line];
                    const scalar m = std::floor(c.a + 0.5);
                    if( m >= 0 && m <= nB && mag(c.a - m) < 0.04 ) { c.a = m; if( count ) ++nBlockOnLine; }
                    // (a point over a wall up to a third of a band outside the fan: on the fan's
                    // first or last ray. Cut there instead, the strip between the ray and such a
                    // point is a column too narrow for layers, all along the fan.)
                    // (And no further from that ray than a third of the cell size at the edge. A third of
                    // a band is 15 degrees: under layers eight cells thick, two cells to the side of the
                    // ray. A point put on the ray from there has a hair that leans 15 degrees to the edge,
                    // beside a point just out of reach whose hair stands straight, their feet two cells
                    // apart: the side between those two hairs turns by 57 degrees on its way up, and the
                    // columns between the ray and the wall, with most points on the ray and a few on the
                    // wall, had no valid first cell: 17 such faces along the edges of a box.)
                    else if( c.a < 0 && c.a > -0.33 && nearRay(c.e, v, E, -c.a) ) { c.a = 0; if( count ) ++nBlockOnLine; }
                    else if( c.a > nB && c.a < nB + 0.33 && nearRay(c.e, v, E, c.a - nB) ) { c.a = nB; if( count ) ++nBlockOnLine; }
                    if( !planes ) return;
                    const scalar k = std::floor(c.t + 0.5);
                    if( c.a >= 0 && c.a <= nB && mag(c.t - k) < 0.05 && planeAt(c.line, label(k)) ) { c.t = k; if( count ) ++nBlockOnLine; }
                };
                label nCornerPoints = 0, nEndCuts = 0, nEndSplits = 0, nCornerMade = 0, nSnapBack = 0, nCornerTwice = 0;
                // ---- Where a point stands by its place. A point put on a line of the lattice stays where it
                // is; its place says that it stands on the line, so by its place it stands elsewhere than it
                // does: by up to a twenty-fifth of a band round the edge, or a third of a cell beside a ray
                // over a wall. Its place on another line (at a corner) is the place of where it stands by its
                // own; and a point made on an edge stands, by its place, between where the edge's two ends
                // stand by theirs. So each point has one position that all its places agree with.
                // (The places on another line were taken from where the point is, each put on that line's
                // rays and planes again by that line's reach. A point of a wall put on the end ray of one
                // fan stood 1.4 mm beyond the end of the next fan by its place there: the face it was a
                // corner of was cut by none of that fan's rays, and the point made where an edge to it
                // crossed that fan's end got a place in the fan while it stood over the wall, 1.4 mm on the
                // other side of the ray. A box turned 10 and 35 degrees: a face at a corner without a column.)
                std::unordered_map<label, point> standsAt;          // (only the points that do not stand where they are)
                auto stands = [&](const label v) -> point
                {
                    const auto it = standsAt.find(v);
                    return it != standsAt.end() ? it->second : P[v];
                };
                // x moved round edge e by da bands and along its line by dt steps
                auto movedBy = [&](const label e0, const point& x, const scalar da, const scalar dt) -> point
                {
                    if( da == 0 && dt == 0 ) return x;
                    label e = e0;
                    if( surface.keFan[e0] == 2 && surface.fanTurns(e0) )
                    {
                        // On a line that turns at its vertices: x by its share along the edge, its distance
                        // from the edge and its place round it, in the plane across the line there; then the
                        // point with that distance at the new place, in the plane across the line there.
                        scalar u, beyond;
                        surface.fanShare(e, x, u, beyond);
                        if( beyond == 0 )
                        {
                            const label nB = max(keLineBands[keLine[e]], label(1));
                            auto frame = [&](const label ee, const scalar uu, vector& n1, vector& ax, scalar& phi)
                            {
                                n1 = (1 - uu)*surface.keN1a[ee] + uu*surface.keN1b[ee];
                                vector n2 = (1 - uu)*surface.keN2a[ee] + uu*surface.keN2b[ee];
                                ax = (1 - uu)*surface.keAxA[ee] + uu*surface.keAxB[ee];
                                n1 /= max(mag(n1), VSMALL); n2 /= max(mag(n2), VSMALL); ax /= max(mag(ax), VSMALL);
                                phi = std::atan2((n1 ^ n2) & ax, n1 & n2);
                                if( phi < 0 ) phi += 2*constant::mathematical::pi;
                            };
                            vector n1, ax; scalar phi;
                            frame(e, u, n1, ax, phi);
                            const vector ab = keB[e] - keA[e];
                            vector r = x - (keA[e] + u*ab);
                            r -= (r & ax)*ax;
                            scalar a = std::atan2(r & (ax ^ n1), r & n1);
                            if( a < -0.5*(2*constant::mathematical::pi - phi) ) a += 2*constant::mathematical::pi;
                            const scalar bands = a*scalar(nB)/max(phi, VSMALL);
                            const scalar t = surface.keT0[e] + (surface.keFlip[e] ? 1 - u : u)*surface.keLen[e] + dt*keLineStep[keLine[e]];
                            label e2 = e; scalar u2, past;
                            surface.lineAt(e2, t, u2, past);
                            vector m1, ax2; scalar phi2;
                            frame(e2, u2, m1, ax2, phi2);
                            vector d1 = m1 - (m1 & ax2)*ax2;
                            d1 /= max(mag(d1), VSMALL);
                            const scalar th = (bands + da)*phi2/scalar(nB);
                            const vector ab2 = keB[e2] - keA[e2];
                            // (beyond the end of the line: along its last edge, as on a straight line)
                            return keA[e2] + u2*ab2 + mag(r)*(std::cos(th)*d1 + std::sin(th)*(ax2 ^ d1))
                                 + (past*(surface.keFlip[e2] ? scalar(-1) : scalar(1))/max(surface.keLen[e2], VSMALL))*ab2;
                        }
                        // (held at the end of the line: as on a straight line, by this edge)
                    }
                    const vector ab = keB[e] - keA[e];
                    const scalar len = max(mag(ab), VSMALL);
                    const scalar u = max(scalar(0), min(scalar(1), ((x - keA[e]) & ab)/(len*len)));
                    vector n1 = (1 - u)*surface.keN1a[e] + u*surface.keN1b[e], n2 = (1 - u)*surface.keN2a[e] + u*surface.keN2b[e];
                    vector ax = (1 - u)*surface.keAxA[e] + u*surface.keAxB[e];
                    n1 /= max(mag(n1), VSMALL); n2 /= max(mag(n2), VSMALL); ax /= max(mag(ax), VSMALL);
                    scalar phi = std::atan2((n1 ^ n2) & ax, n1 & n2);
                    if( phi < 0 ) phi += 2*constant::mathematical::pi;
                    const scalar th = da*phi/scalar(max(keLineBands[keLine[e]], label(1)));
                    const point E = keA[e] + u*ab;
                    vector r = x - E;
                    const scalar along = r & ax;
                    r -= along*ax;
                    // (the place round the edge grows from the normal of wall 1 towards axis ^ normal)
                    return E + along*ax + std::cos(th)*r + std::sin(th)*(ax ^ r)
                         + (dt*keLineStep[keLine[e]]*(surface.keFlip[e] ? scalar(-1) : scalar(1))/max(surface.keLen[e], VSMALL))*ab;
                };
                // (a place that is whole but for rounding is whole)
                auto whole = [](scalar& x) { const scalar k = std::floor(x + 0.5); if( mag(x - k) < 1e-6 ) x = k; };
                std::unordered_map<label, fanCoord> unsnapped;      // (the place of a point before it was put on a line)
                // diagnostics: CFMESH_FAN_TRACE=<point>,<point>,...: what is done with the faces that hold all of these points
                std::vector<label> tracePts;
                if( const char* s = getenv("CFMESH_FAN_TRACE") )
                {
                    std::string str(s);
                    for( size_t i = 0; i < str.size(); )
                    {
                        size_t j = str.find(',', i);
                        if( j == std::string::npos ) j = str.size();
                        if( j > i ) tracePts.push_back(label(std::atol(str.substr(i, j - i).c_str())));
                        i = j + 1;
                    }
                }
                auto traced = [&](const poly& L) -> bool
                {
                    if( tracePts.empty() ) return false;
                    for( const label v : tracePts ) if( std::find(L.begin(), L.end(), v) == L.end() ) return false;
                    return true;
                };
                auto traceFace = [&](const char* what, const label f, const poly& L, const label line, const scalar at, const std::vector<int>* cls)
                {
                    Info<< "trace: " << what << " face " << f << " line " << line << " at " << at << ":";
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const auto it = fanAt.find(L[i]);
                        Info<< "  " << L[i];
                        if( cls ) Info<< "[" << label((*cls)[i]) << "]";
                        if( it != fanAt.end() )
                            Info<< "(" << it->second.line << " t " << it->second.t << " a " << it->second.a << (it->second.corner >= 0 ? " corner" : "") << ")";
                    }
                    Info<< endl;
                };
                // A: the place of every point near such an edge
                {
                    std::vector<char> isCap(P.size(), 0);
                    for( label f = 0; f < label(nf.size()); ++f )
                        if( capFace[f] ) for( const label v : nf[f] ) isCap[v] = 1;
                    for( label v = 0; v < label(P.size()); ++v )
                    {
                        if( !isCap[v] ) continue;
                        point E;
                        const label e = knifeNear(P[v], E);
                        if( e < 0 || mag(P[v] - E) > 2.5*surface.edgeLimit(E, maxThick) ) continue;
                        // (the nearest point of all sharp edges is a corner where such lines end: beyond the end
                        // of every fan there, unless it lies on the plane across the end of one, between its end rays)
                        {
                            const vector ab = keB[e] - keA[e];
                            const scalar uRaw = ((P[v] - keA[e]) & ab)/max(ab & ab, VSMALL);
                            const auto ic = (uRaw <= 0 || uRaw >= 1) ? cornerLines.find(uRaw <= 0 ? surface.keVa[e] : surface.keVb[e]) : cornerLines.end();
                            if( ic != cornerLines.end() )
                            {
                                // (beyond the ends: its place in the cone)
                                fanCoord cone;
                                {
                                    const lineEnd& le = ic->second.front();
                                    rawPlace(le, P[v], cone);
                                    cone.t = le.tEnd; cone.corner = ic->first;
                                }
                                fanCoord c;
                                bool onEnd = false;
                                for( const lineEnd& le : ic->second )
                                {
                                    rawPlace(le, P[v], c);
                                    if( -fromEnd(le, c.t) >= 0.05 ) continue;
                                    const scalar aRaw = c.a, tRaw = c.t;
                                    snapPlace(v, le.at, c, false, false);
                                    // (on an end ray there it is the point where two ends meet: only within reach of
                                    // that, and only the first)
                                    if( c.a == 0 || c.a == le.bands )
                                    {
                                        const int at = meetsAt(le, label(c.a), P[v]);
                                        label* slot = at == 1 ? meetSlot(le, label(c.a)) : nullptr;
                                        if( at == 0 || (slot && *slot >= 0) ) c.a = aRaw;
                                        else if( slot ) *slot = v;
                                    }
                                    if( c.a < 0 || c.a > le.bands ) continue;
                                    c.t = le.tEnd; onEnd = true; ++nBlockOnLine;
                                    standsAt[v] = movedBy(le.e, P[v], c.a - aRaw, le.tEnd - tRaw);
                                    unsnapped[v] = cone;
                                    break;
                                }
                                if( !onEnd ) { c = cone; ++nCornerPoints; }
                                fanAt[v] = c;
                                continue;
                            }
                        }
                        if( keFan[e] != 2 ) continue;
                        fanCoord c;
                        c.line = keLine[e]; c.e = e;
                        surface.fanPlace(e, P[v], c.a, c.t);
                        const fanCoord raw = c;
                        const scalar tRaw = c.t;
                        snapPlace(v, E, c, true, true);
                        // (on an end ray at the end of the fan in a corner: the point where the ends of two fans
                        // meet on the wall between them, if it is within reach of that by both lines; if not, a
                        // point of the ray short of the end)
                        if( c.a == 0 || c.a == keLineBands[c.line] )
                            for( const label cv : lineCorner[c.line] )
                                for( const lineEnd& le : cornerLines.find(cv)->second )
                                {
                                    if( le.line != c.line || fromEnd(le, c.t) > 1 ) continue;
                                    const int at = meetsAt(le, label(c.a), P[v]);
                                    label* slot = at == 1 ? meetSlot(le, label(c.a)) : nullptr;
                                    if( slot && *slot < 0 ) { *slot = v; if( c.t != le.tEnd ) { c.t = le.tEnd; ++nBlockOnLine; } }
                                    else if( at != -1 && c.t == le.tEnd ) c.t = tRaw;
                                }
                        if( c.a != raw.a || c.t != raw.t )
                        {
                            standsAt[v] = movedBy(e, P[v], c.a - raw.a, c.t - raw.t);
                            unsnapped[v] = raw;
                        }
                        fanAt[v] = c;
                    }
                }
                // A point is not put on a line where a face would stand turned over, or with less than a fifth
                // of its area, by the places of its points: there the point that was moved farthest keeps the
                // place of where it is. (A face narrower than the reach of a line, with every point within
                // that reach: all its points on the line, a face without area by their places that no line
                // divides and whose column stands on the edge alone.)
                {
                    auto turned = [&](const poly& L) -> bool
                    {
                        vector aP = vector::zero, aQ = vector::zero;
                        const point p0 = P[L[0]], q0 = stands(L[0]);
                        for( size_t i = 1; i + 1 < L.size(); ++i )
                        {
                            aP += (P[L[i]] - p0) ^ (P[L[i + 1]] - p0);
                            aQ += (stands(L[i]) - q0) ^ (stands(L[i + 1]) - q0);
                        }
                        return (aQ & aP) < 0.2*(aP & aP);
                    };
                    for( label round = 0; round < 20; ++round )
                    {
                        label nBack = 0;
                        for( label f = 0; f < label(nf.size()); ++f )
                        {
                            if( !capFace[f] ) continue;
                            const poly& L = nf[f];
                            bool any = false;
                            for( const label v : L ) if( standsAt.count(v) ) { any = true; break; }
                            if( !any || !turned(L) ) continue;
                            label worst = -1; scalar far = -1;
                            for( const label v : L )
                            {
                                const auto it = standsAt.find(v);
                                if( it != standsAt.end() && unsnapped.count(v) && mag(it->second - P[v]) > far ) { far = mag(it->second - P[v]); worst = v; }
                            }
                            if( worst < 0 ) continue;
                            fanAt[worst] = unsnapped[worst];
                            standsAt.erase(worst); unsnapped.erase(worst);
                            for( auto& kv : meetPoint ) if( kv.second == worst ) kv.second = -1;
                            if( fanAt[worst].corner >= 0 ) ++nCornerPoints;
                            ++nBack; ++nSnapBack;
                        }
                        if( !nBack ) break;
                    }
                }
                // The cut cells outside, by their centre (the mean of their
                // faces' centres, before anything is cut). A face of the
                // layers' outer edge is not flat where that edge is round;
                // divided, one piece may face away from the cell it bounds.
                // A division that would leave a piece seeing less than a
                // fifth of what the whole face saw of that centre is not made.
                std::unordered_map<label, point> outerCentre;
                {
                    std::unordered_map<label, std::pair<point, label>> sum;
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] || nfOwn[f] < 0 ) continue;
                        bool has = false;
                        for( const label v : nf[f] ) if( fanAt.count(v) ) { has = true; break; }
                        if( has ) sum[nfOwn[f]] = std::make_pair(point(Zero), label(0));
                    }
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        vector a; point c;
                        for( const label cell : {nfOwn[f], nfNei[f]} )
                        {
                            if( cell < 0 ) continue;
                            const auto it = sum.find(cell);
                            if( it == sum.end() ) continue;
                            polyGeometry(nf[f], P, a, c);
                            it->second.first += c; ++it->second.second;
                        }
                    }
                    for( const auto& kv : sum )
                        if( kv.second.second > 0 ) outerCentre[kv.first] = kv.second.first/scalar(kv.second.second);
                }
                label nBlockKeptWhole = 0;
                auto mayDivide = [&](const label f, const poly& whole, const poly& A, const poly& B) -> bool
                {
                    const auto it = outerCentre.find(nfOwn[f]);
                    if( it == outerCentre.end() ) return true;
                    auto height = [&](const poly& L) -> scalar
                    {
                        vector a; point c;
                        polyGeometry(L, P, a, c);
                        return mag(a) > VSMALL ? (a & (c - it->second))/mag(a) : GREAT;
                    };
                    const scalar h0 = height(whole);
                    if( h0 <= 0 ) return true;                     // (it was no better whole)
                    if( min(height(A), height(B)) >= 0.2*h0 ) return true;
                    // (counted only: left whole, the face lies across a line of the lattice
                    // and breaks the blocks on both sides, which is worse; the repair merges
                    // the cut cell outside with a neighbour instead)
                    ++nBlockKeptWhole;
                    return true;
                };
                // the faces at the points that have a place
                std::unordered_map<label, std::vector<label>> facesAt;
                auto gatherFaces = [&]()
                {
                    facesAt.clear();
                    for( label f = 0; f < label(nf.size()); ++f )
                        for( const label v : nf[f] ) if( fanAt.count(v) ) facesAt[v].push_back(f);
                };
                // new points on the edge a-b, in order from a, into every face at that edge
                auto insertOnEdge = [&](const label a, const label b, const std::vector<label>& made)
                {
                    const auto it = facesAt.find(a);
                    if( it == facesAt.end() ) return;
                    for( const label f : it->second )
                    {
                        poly& L = nf[f];
                        for( size_t i = 0; i < L.size(); ++i )
                        {
                            const label u = L[i], w = L[(i + 1) % L.size()];
                            if( u == a && w == b ) { L.insert(L.begin() + i + 1, made.begin(), made.end()); break; }
                            if( u == b && w == a ) { L.insert(L.begin() + i + 1, made.rbegin(), made.rend()); break; }
                        }
                    }
                };
                // the edges of the faces on the layers' outer edge whose two ends have a place
                auto capEdges = [&]() -> std::vector<std::pair<label, label>>
                {
                    std::unordered_map<unsigned long long, char> seen;
                    std::vector<std::pair<label, label>> edges;
                    const label nF = nf.size();
                    for( label f = 0; f < nF; ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly& L = nf[f];
                        for( size_t i = 0; i < L.size(); ++i )
                        {
                            const label a = L[i], b = L[(i + 1) % L.size()];
                            if( !fanAt.count(a) || !fanAt.count(b) ) continue;
                            if( seen.emplace(edgeKey(a, b), 1).second ) edges.push_back(std::make_pair(a, b));
                        }
                    }
                    return edges;
                };
                // the two ends' places along a closed line, on the same turn
                auto sameTurn = [&](const label line, const scalar ta, scalar& tb)
                {
                    if( keLineLength[line] <= 0 ) return;
                    // (a closed line has a whole number of steps: the place of its start is whole on every turn)
                    const scalar n = std::floor(keLineLength[line]/keLineStep[line] + 0.5);
                    tb -= n*std::floor((tb - ta)/n + 0.5);
                };
                label maxBands = 0;
                for( label e = 0; e < label(keFan.size()); ++e ) if( keFan[e] == 2 ) maxBands = max(maxBands, keLineBands[keLine[e]]);
                // The place of a point on a line: its own, or at a corner the place there of where it stands by
                // its own (a point over the wall between two lines has a place round each; a point of one fan
                // lies beyond the end of the other).
                auto placeOn = [&](const label v, const label line, fanCoord& c) -> bool
                {
                    const auto it = fanAt.find(v);
                    if( it == fanAt.end() ) return false;
                    const fanCoord s = it->second;
                    if( s.line == line && s.corner < 0 ) { c = s; return true; }
                    for( const label cv : lineCorner[line] )
                    {
                        const std::vector<lineEnd>& ends = cornerLines.find(cv)->second;
                        const lineEnd* mine = nullptr; const lineEnd* its = nullptr;
                        for( const lineEnd& le : ends )
                        {
                            if( le.line == line ) mine = &le;
                            if( le.line == s.line ) its = &le;
                        }
                        if( !mine ) continue;
                        if( s.corner >= 0 ? s.corner != cv : !its ) continue;
                        if( mag(P[v] - mine->at) > 2.5*surface.edgeLimit(mine->at, maxThick) ) continue;
                        rawPlace(*mine, stands(v), c);
                        whole(c.a); whole(c.t);
                        return true;
                    }
                    return false;
                };
                // Which side of the end of a fan in a corner a point lies on. The end of the fan is the arc
                // across its line between its two end rays; past each end ray it is continued by the end ray
                // of the next line on that wall. 1: the fan's side (the fan and the walls beside it), -1: beyond
                // (the cone, the other fans), 0: on it, 9: not known. kind, for a point on it: 1 on the arc,
                // 2 where an end ray meets it, 0 on the next line's end ray (other: that line's end at the corner).
                auto endSide = [&](const lineEnd& le, const label v, label& kind, label& other) -> int
                {
                    kind = -1; other = -1;
                    const auto it = fanAt.find(v);
                    if( it == fanAt.end() ) return 9;
                    const fanCoord& s = it->second;
                    if( s.corner >= 0 ) return s.corner == le.v ? -1 : 9;
                    const std::vector<lineEnd>& ends = cornerLines.find(le.v)->second;
                    if( s.line == le.line )
                    {
                        if( s.t != le.tEnd || s.a < 0 || s.a > le.bands ) return 1;
                        kind = 1;
                        if( s.a == 0 || s.a == le.bands )
                            for( label k = 0; k < label(ends.size()); ++k )
                                if( ends[k].line != le.line && rayTo(le, ends[k]) >= 0 && s.a == scalar(rayTo(le, ends[k])) ) { kind = 2; other = k; }
                        return 0;
                    }
                    for( label k = 0; k < label(ends.size()); ++k )
                    {
                        const lineEnd& lo = ends[k];
                        if( lo.line != s.line ) continue;
                        const label r = rayTo(lo, le);
                        if( r < 0 ) return 9;
                        if( s.a == scalar(r) ) { kind = s.t == lo.tEnd ? 2 : 0; other = k; return 0; }
                        return (r == 0 ? s.a < 0 : s.a > r) ? 1 : -1;
                    }
                    return 9;
                };
                // the nearest edge of a line to x, where no edge of another line is nearer (by more than a thousandth)
                auto knifeNearOn = [&](const point& x, const label line, point& E) -> label
                {
                    const vector g = (x - keOrigin)/keCell;
                    const auto it = keGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
                    if( it == keGrid.end() ) return -1;
                    label best = -1; scalar bestD = GREAT, allD = GREAT;
                    for( const label e : it->second )
                    {
                        const vector ab = keB[e] - keA[e];
                        const scalar u = max(scalar(0), min(scalar(1), ((x - keA[e]) & ab)/max(ab & ab, VSMALL)));
                        const point q = keA[e] + u*ab;
                        const scalar d = mag(x - q);
                        allD = min(allD, d);
                        if( keLine[e] == line && d < bestD ) { bestD = d; best = e; E = q; }
                    }
                    return bestD <= allD*1.001 ? best : label(-1);
                };
                // E: the ends of the fans in the corners. An edge that leaves a fan through the plane across its
                // end, between its end rays, gets a point there: where the edge crosses the plane by where its
                // ends stand, at the place round the line of where that is.
                // Only at the corner: the nearest point of all sharp edges to it is the corner itself. (The plane
                // across the end of a line goes on through the whole mesh. On a tetrahedron it crossed the
                // layers' outer edge over the opposite wall, within the fan's turn: points made there, 171 mm
                // from the corner with their feet on it, left 8 faces without a column.)
                for( label round = 0; round < 3 && !cornerLines.empty(); ++round )
                {
                    gatherFaces();
                    const label before = nEndCuts;
                    for( const auto& ab : capEdges() )
                    {
                        const label a = ab.first, b = ab.second;
                        const fanCoord sa = fanAt[a], sb = fanAt[b];
                        if( sa.corner >= 0 && sb.corner >= 0 ) continue;
                        label cvs[2] = {-1, -1};
                        if( sa.corner >= 0 ) cvs[0] = sa.corner;
                        else if( sb.corner >= 0 ) cvs[0] = sb.corner;
                        else
                        {
                            if( sa.line == sb.line ) continue;
                            label k = 0;
                            for( const label cv : lineCorner[sa.line] )
                                if( k < 2 && std::find(lineCorner[sb.line].begin(), lineCorner[sb.line].end(), cv) != lineCorner[sb.line].end() ) cvs[k++] = cv;
                        }
                        const point qa = stands(a), qb = stands(b);
                        // the first end the edge passes through, between its end rays
                        const lineEnd* bestLe = nullptr;
                        scalar bestS = GREAT, bestA = 0, bestT = 0;
                        for( const label cv : cvs )
                        {
                            if( cv < 0 ) continue;
                            for( const lineEnd& le : cornerLines.find(cv)->second )
                            {
                                fanCoord ca, cb;
                                if( !placeOn(a, le.line, ca) || !placeOn(b, le.line, cb) ) continue;
                                const scalar da = fromEnd(le, ca.t), db = fromEnd(le, cb.t);
                                if( !((da < 0 && db > 0) || (da > 0 && db < 0)) ) continue;
                                const scalar s = da/(da - db);
                                if( s >= bestS ) continue;
                                const point x = qa + s*(qb - qa);
                                point E;
                                if( knifeNear(x, E) < 0 || mag(E - le.at) > 1e-4*mag(x - le.at)
                                 || mag(x - le.at) > 1.5*surface.edgeLimit(le.at, maxThick) ) continue;
                                fanCoord cx;
                                rawPlace(le, x, cx);
                                whole(cx.a);
                                if( cx.a < 0 || cx.a > le.bands ) continue;
                                bestLe = &le; bestS = s; bestA = cx.a; bestT = cx.t;
                            }
                        }
                        if( !bestLe ) continue;
                        const lineEnd& le = *bestLe;
                        const point x = qa + bestS*(qb - qa);
                        fanCoord c;
                        c.line = le.line; c.e = le.e; c.t = le.tEnd; c.a = bestA;
                        point q = movedBy(le.e, x, 0, le.tEnd - bestT);
                        // (within the reach of a plane from a ray: on the ray, as a point made on a ray within that
                        // reach of a plane is on the plane. An end ray: the point where the ends of two fans meet,
                        // which is one point)
                        label* slot = nullptr;
                        const scalar m = std::floor(c.a + 0.5);
                        const bool endRay = m == 0 || m == le.bands;
                        if( m >= 0 && m <= le.bands )
                        {
                            const scalar band = surface.kePhi[le.e]/scalar(max(surface.keBands[le.e], label(1)));
                            bool put = c.a == m || mag(c.a - m)*band*mag(x - le.at) <= 0.05*keLineStep[le.line];
                            if( put && endRay )
                            {
                                const int at = meetsAt(le, label(m), x);
                                if( at == 1 ) { slot = meetSlot(le, label(m)); put = slot && *slot < 0; }
                                else if( at == 0 ) put = false;
                            }
                            // (on an end ray by where it stands, and that point is there already)
                            if( !put && c.a == m && endRay ) { ++nCornerTwice; continue; }
                            if( put ) { q = movedBy(le.e, q, m - c.a, 0); c.a = m; } else slot = nullptr;
                        }
                        const label nw = P.size();
                        P.push_back(P[a] + bestS*(P[b] - P[a]));
                        fanAt[nw] = c;
                        if( mag(q - P[nw]) > 0 ) standsAt[nw] = q;
                        if( slot ) *slot = nw;
                        insertOnEdge(a, b, std::vector<label>(1, nw));
                        ++nEndCuts;
                    }
                    if( nEndCuts == before ) break;
                }
                // the edges with both ends placed, each with the two ends' places on a line one of them is on.
                // (fn returns whether it cut the edge: its pieces are edges of the next sweep)
                auto forEdgesOn = [&](const std::function<bool(label, label, const fanCoord&, const fanCoord&)>& fn)
                {
                    for( const auto& ab : capEdges() )
                    {
                        const fanCoord sa = fanAt[ab.first], sb = fanAt[ab.second];
                        if( sa.corner >= 0 || sb.corner >= 0 ) continue;
                        const label lines[2] = {sa.line, sa.line == sb.line ? label(-1) : sb.line};
                        for( const label line : lines )
                        {
                            if( line < 0 ) continue;
                            fanCoord ca, cb;
                            if( !placeOn(ab.first, line, ca) || !placeOn(ab.second, line, cb) ) continue;
                            if( fn(ab.first, ab.second, ca, cb) ) break;
                        }
                    }
                };
                // B: the rays. An edge that crosses ray m of a line gets a point there.
                auto cutAtRay = [&](const label m) -> label
                {
                    label nNow = 0;
                    gatherFaces();
                    forEdgesOn([&](const label a, const label b, const fanCoord& ca, const fanCoord& cb) -> bool
                    {
                        const label line = ca.line;
                        if( m > keLineBands[line] || (ca.a - m)*(cb.a - m) >= 0 ) return false;
                        const scalar s = (ca.a - m)/(ca.a - cb.a);
                        scalar tb = cb.t;
                        sameTurn(line, ca.t, tb);
                        scalar tx = ca.t + s*(tb - ca.t);
                        // (beyond the end of the fan in a corner the ray is not: there the end of another fan lies;
                        // at the end, the point is the one where the two fans and the wall meet)
                        const point x = P[a] + s*(P[b] - P[a]);
                        // (where it stands by the places of the edge's two ends)
                        const point xq = stands(a) + s*(stands(b) - stands(a));
                        const scalar tMade = tx;
                        bool nearEnd = false;
                        label* regSlot = nullptr;
                        for( const label cv : lineCorner[line] )
                            for( const lineEnd& le : cornerLines.find(cv)->second )
                            {
                                if( le.line != line ) continue;
                                const scalar d = fromEnd(le, tx);
                                if( d < -1e-6 ) return false;
                                if( d >= 0.05 ) continue;
                                nearEnd = true;
                                // (an end ray: the point where two ends meet, if within reach of that by both
                                // lines and not there yet; if not, a point of the ray short of the end)
                                const int at = (m == 0 || m == le.bands) ? meetsAt(le, m, xq) : -1;
                                label* slot = at == 1 ? meetSlot(le, m) : nullptr;
                                if( at == -1 || (slot && *slot < 0) ) { tx = le.tEnd; regSlot = slot; }
                                else if( d <= 1e-6 ) { ++nCornerTwice; return false; }
                            }
                        // (a point within a twentieth of a step of a plane across the edge is on that plane, as an
                        // existing point there is: the plane then makes no second point a fraction of a millimetre
                        // beside it, and no side face that narrow in the columns along the ray)
                        if( !nearEnd )
                        {
                            const scalar k = std::floor(tx + 0.5);
                            if( mag(tx - k) < 0.05 && planeAt(line, label(k)) ) tx = k;
                        }
                        point E;
                        const label e2 = knifeNearOn(xq, line, E);
                        const scalar dist = e2 >= 0 ? mag(xq - E) : scalar(0);
                        if( e2 < 0 || keFan[e2] != 2 || dist < VSMALL || dist > 1.5*surface.edgeLimit(E, maxThick) ) return false;
                        // (the first and last ray: where the fan begins, the nearest wall point is the edge itself)
                        // (within a quarter of the distance: the ray is the smoothed one, a few degrees
                        // off the normal of the facet at hand)
                        if( m == 0 || m == keLineBands[line] )
                        {
                            point nl; scalar d2; label t2, region;
                            octree_.findNearestSurfacePoint(nl, d2, t2, region, xq, 10, true, &layeredRegion);
                            if( region < 0 || mag(nl - E) > 0.25*dist ) return false;
                        }
                        fanCoord c;
                        c.line = line; c.e = e2; c.a = m; c.t = tx;
                        const label nw = P.size();
                        P.push_back(x);
                        fanAt[nw] = c;
                        // (it stands on the ray, and on the plane or at the end it was put on)
                        {
                            scalar aq, held;
                            surface.fanPlace(e2, xq, aq, held);
                            const point q = movedBy(e2, xq, m - aq, tx - tMade);
                            if( mag(q - x) > 0 ) standsAt[nw] = q;
                        }
                        if( regSlot ) *regSlot = nw;
                        insertOnEdge(a, b, std::vector<label>(1, nw));
                        ++nBlockCuts; ++nNow;
                        return true;
                    });
                    return nNow;
                };
                // Where a line of the lattice crosses a face: the two points on the line that the face is divided
                // between. cls: the side of each point of the face (-1, 0: on the line, 1). The points on the
                // side -1 are one run, between p before it and q after it, both on the line.
                // Several points on the line in a row: the face has an edge along the line there and lies to
                // one side of it, and those points go with the piece on that side: where that is the side -1,
                // the cut starts at the far end of the row. (Cut at the near end, that edge was a spur of the
                // line with the other side on both its sides, and the point at its far end a point of the line
                // that the line did not pass: a box, at a corner of a wall between the ends of two fans, where
                // the piece of wall left over had a spike 12 mm long and 1.4 mm wide and no valid cell.)
                // along, across: the place of each point along the line and across it (across with the sign of
                // cls), by which the side the face lies on is told; kinds: the cut moves on only between points
                // on the line of one kind.
                auto chordEnds = [&]
                (
                    const std::vector<int>& cls, const std::vector<scalar>& along, const std::vector<scalar>& across,
                    const std::vector<label>* kinds, const std::vector<label>* endKind, label& p, label& q
                ) -> bool
                {
                    const label n = cls.size();
                    const bool placed = along.size() == size_t(n) && across.size() == size_t(n);
                    // (which way round the face runs, in these places)
                    scalar area = 0;
                    if( placed ) for( label i = 0; i < n; ++i ) area += along[i]*across[(i + 1) % n] - along[(i + 1) % n]*across[i];
                    auto alike = [&](const label i, const label j) -> bool { return !kinds || (*kinds)[i] == (*kinds)[j]; };
                    // Each run of points on the side -1 between two points on the line. (One run was looked for.
                    // A face at a corner of an octahedron reached beyond the end of a fan twice, with a point
                    // of the cone past the arc and with points of the next fan past that fan's end ray: it
                    // was not divided, and got no column.)
                    for( label s = 0; s < n; ++s )
                    {
                        if( cls[s] != 0 || cls[(s + 1) % n] >= 0 ) continue;
                        label e = (s + 1) % n;
                        while( e != s && cls[e] < 0 ) e = (e + 1) % n;
                        if( e == s || cls[e] != 0 ) continue;
                        p = s; q = e;
                        if( placed && area != 0 )
                        {
                            // the row of points on the line before p (it ends at a point on the side 1), and after q
                            label p1 = p, q1 = q;
                            while( cls[(p1 + n - 1) % n] == 0 && (p1 + n - 1) % n != q && alike(p1, (p1 + n - 1) % n) ) p1 = (p1 + n - 1) % n;
                            if( p1 != p && cls[(p1 + n - 1) % n] > 0 && area*(along[p] - along[p1]) < 0 ) p = p1;
                            while( cls[(q1 + 1) % n] == 0 && (q1 + 1) % n != p && alike(q1, (q1 + 1) % n) ) q1 = (q1 + 1) % n;
                            if( q1 != q && cls[(q1 + 1) % n] > 0 && area*(along[q1] - along[q]) < 0 ) q = q1;
                        }
                        if( p == q ) continue;
                        // (between two points of the next line's end ray: that is a division along that ray)
                        if( endKind && (*endKind)[p] == 0 && (*endKind)[q] == 0 ) continue;
                        return true;
                    }
                    p = -1; q = -1;
                    return false;
                };
                // Whether a cut of face L from its point p to its point q (by way of mid, if any) runs inside
                // the face, seen along the face's normal: it crosses none of the face's edges, and its middle
                // lies in the face. (The places of the points say where to cut; whether the face is such
                // that the cut can be made is a matter of where the points are.)
                label nCutRefused = 0;
                auto cutRunsInside = [&](const poly& L, const label p, const label q, const label mid, const bool midOfFace) -> bool
                {
                    const label n = L.size();
                    vector a = vector::zero;
                    for( label i = 1; i + 1 < n; ++i ) a += (P[L[i]] - P[L[0]]) ^ (P[L[i + 1]] - P[L[0]]);
                    if( mag(a) < VSMALL ) return false;
                    const scalar whole = mag(a);
                    a /= mag(a);
                    // (a piece without area, or turned over: the cut would run along an edge of the face, or
                    // outside it. Three points made on one edge of a cut cell, two of them on the end of a fan:
                    // a "face" of the three, without area and without a column, 19 faces off the surface.)
                    if( !midOfFace )
                    {
                        std::vector<point> A, B;
                        for( label i = p; ; i = (i + 1) % n ) { A.push_back(P[L[i]]); if( i == q ) break; }
                        for( label i = q; ; i = (i + 1) % n ) { B.push_back(P[L[i]]); if( i == p ) break; }
                        if( mid >= 0 ) { A.push_back(P[mid]); B.push_back(P[mid]); }
                        vector sA = vector::zero, sB = vector::zero;
                        for( size_t i = 1; i + 1 < A.size(); ++i ) sA += (A[i] - A[0]) ^ (A[i + 1] - A[0]);
                        for( size_t i = 1; i + 1 < B.size(); ++i ) sB += (B[i] - B[0]) ^ (B[i + 1] - B[0]);
                        if( min(sA & a, sB & a) < 1e-6*whole ) return false;
                    }
                    vector e1 = P[L[q]] - P[L[p]];
                    e1 -= (e1 & a)*a;
                    if( mag(e1) < VSMALL ) return false;
                    e1 /= mag(e1);
                    const vector e2 = a ^ e1;
                    typedef std::pair<scalar, scalar> xy;
                    auto at = [&](const point& x) -> xy { return xy((x - P[L[p]]) & e1, (x - P[L[p]]) & e2); };
                    auto turn = [](const xy& o, const xy& u, const xy& w) -> scalar
                    {
                        return (u.first - o.first)*(w.second - o.second) - (u.second - o.second)*(w.first - o.first);
                    };
                    std::vector<xy> X(n);
                    for( label i = 0; i < n; ++i ) X[i] = at(P[L[i]]);
                    std::vector<xy> path(1, X[p]);
                    if( mid >= 0 ) path.push_back(at(P[mid]));
                    path.push_back(X[q]);
                    for( size_t s = 0; s + 1 < path.size(); ++s )
                        for( label i = 0; i < n; ++i )
                        {
                            const label j = (i + 1) % n;
                            // (the edges at p and q meet the cut at its ends)
                            if( i == p || j == p || i == q || j == q ) continue;
                            if( turn(path[s], path[s + 1], X[i])*turn(path[s], path[s + 1], X[j]) < 0
                             && turn(X[i], X[j], path[s])*turn(X[i], X[j], path[s + 1]) < 0 ) return false;
                        }
                    // (by way of a point of the face itself: on its edge)
                    if( midOfFace ) return true;
                    const xy M = mid >= 0 ? path[1] : xy(0.5*(X[p].first + X[q].first), 0.5*(X[p].second + X[q].second));
                    bool in = false;
                    for( label i = 0, j = n - 1; i < n; j = i++ )
                        if( (X[i].second > M.second) != (X[j].second > M.second)
                         && M.first < (X[j].first - X[i].first)*(M.second - X[i].second)/(X[j].second - X[i].second) + X[i].first ) in = !in;
                    return in;
                };
                // The chords of a face along a line of the lattice: between two points of the face on the line,
                // next to each other along it, where the line runs inside the face between them, by the places
                // of its points (along the line, and across it with the sign of the side). A face may touch the
                // line with a corner from one side (no chord there), or lie on one side of it in two parts
                // that meet at a point on the line (two chords, one to each side of that point).
                // (One chord was looked for, between the two ends of the one run of points on a side. A point of
                // a wall put on the first ray of a fan, in a face with two points made on that ray already: three
                // points on the ray, the wall's part of the face in two pieces that meet at the middle one, and
                // the face was left whole, with points of the wall and of the fan. A tetrahedron, a prism and a
                // box turned 33, 30 and 20 degrees: a face without a column each, far from any corner.)
                auto chordsAlong = [&](const std::vector<int>& cls, const std::vector<scalar>& along, const std::vector<scalar>& across)
                    -> std::vector<std::pair<label, label>>
                {
                    const label n = cls.size();
                    std::vector<std::pair<label, label>> chords;
                    std::vector<label> on;
                    for( label i = 0; i < n; ++i ) if( cls[i] == 0 ) on.push_back(i);
                    std::sort(on.begin(), on.end(), [&](const label i, const label j) { return along[i] < along[j]; });
                    for( size_t k = 0; k + 1 < on.size(); ++k )
                    {
                        const label i = on[k], j = on[k + 1];
                        if( (i + 1) % n == j || (j + 1) % n == i ) continue;          // (an edge of the face)
                        if( !(along[j] > along[i]) ) continue;
                        // (the middle between them lies in the face: an odd number of edges pass over it)
                        const scalar x0 = 0.5*(along[i] + along[j]);
                        bool in = false;
                        for( label u = 0; u < n; ++u )
                        {
                            const label w = (u + 1) % n;
                            if( (along[u] > x0) == (along[w] > x0) ) continue;
                            if( across[u] + (x0 - along[u])/(along[w] - along[u])*(across[w] - across[u]) > 0 ) in = !in;
                        }
                        if( in ) chords.push_back(std::make_pair(i, j));
                    }
                    return chords;
                };
                // a face divided along its chords on a line, each cut made if it runs inside the piece it divides
                auto divideByChords = [&](const label f, const poly& L, const std::vector<std::pair<label, label>>& chords, const bool count) -> label
                {
                    std::vector<poly> pieces(1, L);
                    for( const auto& ch : chords )
                    {
                        const label u = L[ch.first], w = L[ch.second];
                        for( size_t k = 0; k < pieces.size(); ++k )
                        {
                            const poly X = pieces[k];
                            const label nx = X.size();
                            label iu = -1, iw = -1;
                            for( label i = 0; i < nx; ++i ) { if( X[i] == u ) iu = i; if( X[i] == w ) iw = i; }
                            if( iu < 0 || iw < 0 ) continue;
                            if( (iu + 1) % nx == iw || (iw + 1) % nx == iu ) break;
                            poly A, B;
                            for( label i = iu; ; i = (i + 1) % nx ) { A.push_back(X[i]); if( i == iw ) break; }
                            for( label i = iw; ; i = (i + 1) % nx ) { B.push_back(X[i]); if( i == iu ) break; }
                            if( A.size() < 3 || B.size() < 3 ) break;
                            mayDivide(f, X, A, B);
                            if( !cutRunsInside(X, iu, iw, -1, false) )
                            {
                                if( count ) ++nCutRefused;
                                if( traced(L) ) Info<< "trace:   cut refused, " << u << " to " << w << endl;
                                break;
                            }
                            pieces[k] = A; pieces.push_back(B);
                            break;
                        }
                    }
                    if( pieces.size() < 2 ) return 0;
                    nf[f] = pieces[0];
                    for( size_t k = 1; k < pieces.size(); ++k )
                    {
                        nf.push_back(pieces[k]); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                        nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                    }
                    nBlockSplits += label(pieces.size()) - 1;
                    return label(pieces.size()) - 1;
                };
                // A point beyond the end of a line in a corner by way of the next line on a wall (a point of that
                // line's fan, or past it): -1 by the wall of the first ray, 1 by the wall of the last; 0: not
                // beyond; 9: beyond some other way.
                auto beyondBy = [&](const label line, const label v) -> int
                {
                    const auto it = fanAt.find(v);
                    if( it == fanAt.end() ) return 9;
                    if( it->second.corner >= 0 ) return 9;
                    if( it->second.line == line ) return 0;
                    for( const label cv : lineCorner[line] )
                    {
                        const std::vector<lineEnd>& ends = cornerLines.find(cv)->second;
                        for( const lineEnd& le : ends )
                        {
                            if( le.line != line ) continue;
                            label kind, other;
                            if( endSide(le, v, kind, other) != -1 ) continue;
                            for( const lineEnd& lo : ends )
                                if( lo.line == it->second.line )
                                {
                                    const label r = rayTo(le, lo);
                                    return r < 0 ? 9 : (r == 0 ? -1 : 1);
                                }
                            return 9;
                        }
                    }
                    return 0;
                };
                // a face that ray m of a line crosses is divided along it (one division of a face each time)
                auto divideAtRay = [&](const label m)
                {
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly L = nf[f];
                        const label n = L.size();
                        label lines[3] = {-1, -1, -1}, nLines = 0;
                        bool placed = true;
                        for( const label v : L )
                        {
                            const auto it = fanAt.find(v);
                            if( it == fanAt.end() || it->second.corner >= 0 ) { placed = false; break; }
                            const label ln = it->second.line;
                            if( ln == lines[0] || ln == lines[1] || ln == lines[2] ) continue;
                            if( nLines == 3 ) { placed = false; break; }
                            lines[nLines++] = ln;
                        }
                        if( !placed ) continue;
                        bool again = false;
                        for( label li = 0; li < nLines; ++li )
                        {
                            const label line = lines[li];
                            if( m > keLineBands[line] ) continue;
                            // A point of the next fan on a wall lies beyond the end of this line: it is on that
                            // wall's side of every ray of this line. (A face with such a point was left for the
                            // division along the end; that divides only where the face has a point on the arc
                            // across the end. A face over a wall beside a corner, from one fan across the wall
                            // into the next and short of the point where their ends meet, was divided along
                            // neither fan's ray: a prism, a cube and a tetrahedron, a face without a column each.)
                            std::vector<int> cls(n);
                            std::vector<scalar> along(n), across(n);
                            bool ok = true, below = false, above = false;
                            for( label i = 0; i < n; ++i )
                            {
                                fanCoord c;
                                if( !placeOn(L[i], line, c) ) { ok = false; break; }
                                cls[i] = c.a < m ? -1 : (c.a > m ? 1 : 0);
                                along[i] = c.t; across[i] = c.a - m;
                                const int w = beyondBy(line, L[i]);
                                if( w == 9 ) { ok = false; break; }
                                if( w != 0 ) { cls[i] = w; across[i] = w*max(mag(across[i]), scalar(1e-3)); }
                                below = below || cls[i] < 0; above = above || cls[i] > 0;
                                if( i > 0 ) sameTurn(line, along[0], along[i]);
                            }
                            if( traced(L) ) traceFace(!ok ? "ray: a point without a place" : ((!below || !above) ? "ray: not crossed" : "ray: crossed"), f, L, line, m, ok ? &cls : nullptr);
                            if( !ok || !below || !above ) continue;
                            std::vector<std::pair<label, label>> chords = chordsAlong(cls, along, across);
                            // (the points on the ray at one place along the line, as beyond a vertex where the
                            // line turns: the one run of points to one side, between two points on the ray)
                            if( chords.empty() )
                            {
                                label p, q;
                                if( chordEnds(cls, along, across, nullptr, nullptr, p, q) ) chords.push_back(std::make_pair(p, q));
                            }
                            if( chords.empty() ) { if( traced(L) ) Info<< "trace:   no two points to cut between" << endl; continue; }
                            const label made = divideByChords(f, L, chords, true);
                            if( traced(L) )
                                Info<< "trace:   " << made << " cuts made of " << label(chords.size()) << ", the first from " << L[chords[0].first]
                                    << " to " << L[chords[0].second] << endl;
                            if( !made ) continue;
                            // (the piece left in its place again: the ray of another line may cross it too. One
                            // division of a face each time left a face over a wall between two fans divided along
                            // the one fan's ray and not along the other's: a pentagonal prism and an octahedron.)
                            again = true;
                            break;
                        }
                        if( again ) --f;
                    }
                };
                // A face that the end of a fan crosses in a corner is divided along it; where the way from the
                // arc to the next line's end ray passes the point over the corner on the wall between them,
                // that point is made (the two lines of the lattice bend there).
                auto divideAtEnd = [&](const lineEnd& le) -> label
                {
                    label nDone = 0;
                    const std::vector<lineEnd>& ends = cornerLines.find(le.v)->second;
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly L = nf[f];
                        const label n = L.size();
                        std::vector<int> cls(n);
                        std::vector<label> kind(n), other(n);
                        bool ok = true, in = false, out = false, atArc = false;
                        for( label i = 0; i < n; ++i )
                        {
                            cls[i] = endSide(le, L[i], kind[i], other[i]);
                            if( cls[i] == 9 ) { ok = false; break; }
                            in = in || cls[i] > 0; out = out || cls[i] < 0;
                            atArc = atArc || (cls[i] == 0 && kind[i] >= 1);
                        }
                        if( traced(L) ) traceFace(!ok ? "end: a point of unknown side" : ((!in || !out) ? "end: not crossed" : (!atArc ? "end: no point on the arc" : "end: crossed")), f, L, le.line, le.tEnd, ok ? &cls : nullptr);
                        if( !ok || !in || !out || !atArc ) continue;
                        // (along the end: the place round the line, which goes on over the wall along the next
                        // line's end ray; the cut moves on along the arc or along that ray, and not past the
                        // point where they meet)
                        std::vector<scalar> along(n), across(n);
                        std::vector<label> kinds(n, 0);
                        for( label i = 0; i < n; ++i )
                        {
                            fanCoord c;
                            if( !placeOn(L[i], le.line, c) ) { along.clear(); across.clear(); break; }
                            along[i] = c.a; across[i] = fromEnd(le, c.t);
                            if( cls[i] == 0 ) { across[i] = 0; kinds[i] = kind[i] == 2 ? label(-1 - i) : kind[i]; }
                        }
                        label p, q;
                        if( !chordEnds(cls, along, across, &kinds, &kind, p, q) ) { if( traced(L) ) Info<< "trace:   no two points to cut between" << endl; continue; }
                        if( traced(L) ) Info<< "trace:   cut from " << L[p] << " (kind " << kind[p] << ") to " << L[q] << " (kind " << kind[q] << ")" << endl;
                        label mid = -1;
                        bool oldMid = false;
                        label* slot = nullptr;
                        if( (kind[p] == 0) != (kind[q] == 0) )
                        {
                            const label g = kind[p] == 0 ? q : p, c0 = kind[p] == 0 ? p : q;
                            const lineEnd& lo = ends[other[c0]];
                            const label r = rayTo(le, lo);
                            if( r < 0 ) continue;
                            // (the point on the arc is not that point already)
                            if( !(kind[g] == 2 && other[g] == other[c0]) )
                            {
                                slot = meetSlot(le, r);
                                if( slot && *slot >= 0 )
                                {
                                    // (that point is there already: the cut runs by way of it, if this face has it)
                                    mid = *slot; oldMid = true;
                                    if( std::find(L.begin(), L.end(), mid) == L.end() ) { ++nCutRefused; continue; }
                                }
                                else
                                {
                                    // By its place it stands over the corner on the wall. It is put on the straight
                                    // way from the one point to the other, as far along it as it stands along the end
                                    // between them: there it lies in the face. (Put where it stands by its place it
                                    // lay 2 mm outside a face whose point on the next line's end ray had been put on
                                    // that ray from 3 mm beside it: the cut was not made, and the face, with pieces
                                    // of two fans, the wall and the corner, got no column.)
                                    const point C = le.at + mag(P[L[g]] - le.at)*(r == 0 ? le.n1 : le.n2);
                                    const scalar dg = mag(stands(L[g]) - C), dc = mag(stands(L[c0]) - C);
                                    mid = P.size();
                                    P.push_back(P[L[g]] + (dg/max(dg + dc, VSMALL))*(P[L[c0]] - P[L[g]]));
                                    fanCoord c;
                                    c.line = le.line; c.e = le.e; c.t = le.tEnd; c.a = r;
                                    fanAt[mid] = c;
                                    standsAt[mid] = C;
                                }
                            }
                        }
                        // the piece beyond the end, and the rest: one piece, or by way of a point of the face two
                        std::vector<poly> pieces(1);
                        for( label i = p; ; i = (i + 1) % n ) { pieces[0].push_back(L[i]); if( i == q ) break; }
                        if( mid >= 0 ) pieces[0].push_back(mid);
                        if( !oldMid )
                        {
                            poly B;
                            for( label i = q; ; i = (i + 1) % n ) { B.push_back(L[i]); if( i == p ) break; }
                            if( mid >= 0 ) B.push_back(mid);
                            pieces.push_back(B);
                        }
                        else
                        {
                            poly B1, B2;
                            bool past = false;
                            for( label i = q; ; i = (i + 1) % n )
                            {
                                if( !past ) B1.push_back(L[i]);
                                if( L[i] == mid ) past = true;
                                if( past ) B2.push_back(L[i]);
                                if( i == p ) break;
                            }
                            if( B1.size() >= 3 ) pieces.push_back(B1);
                            if( B2.size() >= 3 ) pieces.push_back(B2);
                        }
                        bool good = pieces.size() >= 2;
                        for( const poly& X : pieces ) if( X.size() < 3 ) good = false;
                        if( good && !cutRunsInside(L, p, q, mid, oldMid) ) { good = false; ++nCutRefused; }
                        if( !good )
                        {
                            if( traced(L) ) Info<< "trace:   not made (mid " << mid << (oldMid ? ", there already" : "") << ")" << endl;
                            if( mid >= 0 && !oldMid ) { fanAt.erase(mid); standsAt.erase(mid); P.pop_back(); }
                            continue;
                        }
                        if( traced(L) ) Info<< "trace:   made (mid " << mid << (oldMid ? ", there already" : "") << ")" << endl;
                        if( mid >= 0 && !oldMid ) { ++nCornerMade; if( slot ) *slot = mid; }
                        nf[f] = pieces[0];
                        for( size_t k = 1; k < pieces.size(); ++k )
                        {
                            nf.push_back(pieces[k]); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                            nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                        }
                        ++nEndSplits; ++nDone;
                    }
                    return nDone;
                };
                // the points on the rays first (the ends of the fans are continued by end rays), then the faces at
                // the ends, then the points on the rays again (on the new edges along the ends) and the faces along the rays
                for( label m = 0; m <= maxBands; ++m )
                    for( label sweep = 0; sweep < 3; ++sweep ) if( !cutAtRay(m) ) break;
                for( label round = 0; round < 4 && !cornerLines.empty(); ++round )
                {
                    label nDone = 0;
                    for( const auto& cl : cornerLines )
                        for( const lineEnd& le : cl.second ) nDone += divideAtEnd(le);
                    if( !nDone ) break;
                }
                for( label m = 0; m <= maxBands; ++m )
                {
                    for( label sweep = 0; sweep < 3; ++sweep ) if( !cutAtRay(m) ) break;
                    divideAtRay(m);
                }
                // A point of the wall that was put on the first or last ray of a fan (it stood within reach of
                // it) and that the ray then passed by: no face of the fan has it as a corner. It is a point of
                // the wall after all. Left on the ray it would stand on the edge, like the points of the ray
                // beside it, and the piece of wall between it and the ray would be a column that stands on a
                // line; and the edge from it to a point of the ray would count as a piece of the ray, and get
                // its own points on the planes beside the ray's. (A box: the face at a corner of a wall,
                // between the ends of two fans, had every foot on the two edges and got no column.)
                label nRimBack = 0;
                {
                    std::unordered_map<label, char> used;
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly& L = nf[f];
                        for( const label v : L )
                        {
                            const auto it = fanAt.find(v);
                            if( it == fanAt.end() || it->second.corner >= 0 ) continue;
                            const fanCoord& s = it->second;
                            const label nB = keLineBands[s.line];
                            if( s.a != 0 && s.a != nB ) continue;
                            char& u = used.emplace(v, 0).first->second;
                            if( u ) continue;
                            // (the point where the ends of two fans meet on a wall is made for that)
                            for( const label cv : lineCorner[s.line] )
                                for( const lineEnd& le : cornerLines.find(cv)->second )
                                    if( le.line == s.line && s.t == le.tEnd ) u = 1;
                            for( size_t i = 0; i < L.size() && !u; ++i )
                            {
                                if( L[i] == v ) continue;
                                const auto io = fanAt.find(L[i]);
                                if( io == fanAt.end() ) continue;
                                // (a point beyond the ends of the fans in a corner is no point of the wall)
                                if( io->second.corner >= 0 ) { u = 1; break; }
                                fanCoord c;
                                if( !placeOn(L[i], s.line, c) ) continue;
                                if( s.a == 0 ? (c.a > 0 && nB > 0) : c.a < nB ) u = 1;
                            }
                        }
                    }
                    for( const auto& vu : used )
                    {
                        if( vu.second ) continue;
                        fanCoord& s = fanAt[vu.first];
                        scalar a, held;
                        surface.fanPlace(s.e, P[vu.first], a, held);
                        // (one that stands inside the fan stands on the edge whichever it is called)
                        if( a >= 0 && a <= keLineBands[s.line] ) continue;
                        s.a = a;
                        standsAt.erase(vu.first);
                        ++nRimBack;
                    }
                }
                // C: the planes across the edge, in the fan (between the first and the last ray)
                gatherFaces();
                forEdgesOn([&](const label a, const label b, const fanCoord& ca, const fanCoord& cb) -> bool
                {
                    const label line = ca.line;
                    if( ca.a < 0 || cb.a < 0 || ca.a > keLineBands[line] || cb.a > keLineBands[line] ) return false;
                    if( beyondEnd(line, ca.t) || beyondEnd(line, cb.t) ) return false;
                    scalar tb = cb.t;
                    sameTurn(line, ca.t, tb);
                    const scalar lo = min(ca.t, tb), hi = max(ca.t, tb);
                    std::vector<label> made;
                    std::vector<scalar> at;
                    for( label k = label(std::floor(lo)) + 1; k < hi; ++k )
                        if( k > lo && planeAt(line, k) ) at.push_back(k);
                    if( at.empty() ) return false;
                    if( tb < ca.t ) std::reverse(at.begin(), at.end());
                    for( const scalar k : at )
                    {
                        const scalar s = (k - ca.t)/(tb - ca.t);
                        const point x = P[a] + s*(P[b] - P[a]);
                        const point xq = stands(a) + s*(stands(b) - stands(a));
                        point E;
                        const label e2 = knifeNear(xq, E);
                        if( e2 < 0 || keFan[e2] != 2 || mag(xq - E) > 1.5*surface.edgeLimit(E, maxThick) ) continue;
                        fanCoord c;
                        c.line = line; c.e = e2; c.t = k; c.a = ca.a + s*(cb.a - ca.a);
                        if( ca.a == cb.a ) c.a = ca.a;
                        const label nw = P.size();
                        P.push_back(x);
                        fanAt[nw] = c;
                        if( mag(xq - x) > 0 ) standsAt[nw] = xq;
                        made.push_back(nw);
                        ++nBlockCuts;
                    }
                    if( !made.empty() ) insertOnEdge(a, b, made);
                    return !made.empty();
                });
                // (a face may be crossed by several planes: one division each time round)
                for( label round = 0; round < 4; ++round )
                {
                    const label before = nBlockSplits;
                    // (each face is divided at the lowest plane inside it)
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly L = nf[f];
                        const label n = L.size();
                        label line = -1;
                        for( const label v : L )
                        {
                            const auto it = fanAt.find(v);
                            if( it != fanAt.end() && it->second.corner < 0 && it->second.a > 0 && it->second.a < keLineBands[it->second.line] ) { line = it->second.line; break; }
                        }
                        // (no point inside a fan: the line of the first point)
                        if( line < 0 )
                        {
                            const auto it = fanAt.find(L[0]);
                            if( it == fanAt.end() || it->second.corner >= 0 ) continue;
                            line = it->second.line;
                        }
                        bool ok = true;
                        scalar t0 = 0, lo = GREAT, hi = -GREAT;
                        std::vector<scalar> ts(n), as(n);
                        for( label i = 0; i < n && ok; ++i )
                        {
                            fanCoord c;
                            if( !placeOn(L[i], line, c) || c.a < 0 || c.a > keLineBands[line] || beyondEnd(line, c.t) ) { ok = false; break; }
                            scalar t = c.t;
                            if( i == 0 ) t0 = t; else sameTurn(line, t0, t);
                            ts[i] = t; as[i] = c.a; lo = min(lo, t); hi = max(hi, t);
                        }
                        if( traced(L) ) traceFace(ok ? "plane: all points in the fan" : "plane: a point outside the fan, beyond its end or without a place", f, L, line, ok ? std::floor(lo) + 1 : scalar(-1), nullptr);
                        if( !ok ) continue;
                        const scalar k = std::floor(lo) + 1;
                        if( !(k > lo && k < hi) ) continue;
                        std::vector<int> cls(n);
                        std::vector<scalar> across(n);
                        for( label i = 0; i < n; ++i ) { cls[i] = ts[i] < k ? -1 : (ts[i] > k ? 1 : 0); across[i] = ts[i] - k; }
                        std::vector<std::pair<label, label>> chords = chordsAlong(cls, as, across);
                        if( chords.empty() )
                        {
                            label p, q;
                            if( chordEnds(cls, as, across, nullptr, nullptr, p, q) ) chords.push_back(std::make_pair(p, q));
                        }
                        if( chords.empty() ) continue;
                        divideByChords(f, L, chords, round == 0);
                    }
                    if( nBlockSplits == before ) break;
                }
                // D: every point in a fan stands on the edge at its own place along it; a point beyond the
                // ends of the fans in a corner stands on the corner
                for( const auto& vc : fanAt )
                {
                    const fanCoord& c = vc.second;
                    if( c.corner >= 0 ) { forcedFoot[vc.first] = cornerLines.find(c.corner)->second.front().at; continue; }
                    if( c.a < 0 || c.a > keLineBands[c.line] ) continue;
                    forcedFoot[vc.first] = surface.linePoint(c.line, c.t*keLineStep[c.line]);
                }
                // E: beside the first or the last ray of a fan whose line turns, the points over the wall.
                // A point of the ray stands on the line at its place, between the planes that halve the
                // turns: along the line from the wall's nearest point to it (at a vertex of a rim where
                // the wall has a blunt edge: all of the ray over that edge is nearest the vertex, and its
                // points stand to both sides of it along the rim). A point over the wall beside the ray
                // stands as far along the line from its own nearest point, less with its depth below the
                // ray, nothing from the layers' thickness on.
                // (With its nearest point each: a prism of 12 sides under layers 0.1 m thick, the points of
                // the ray stood 3 and 5 mm along the rim from a vertex and the points of the wall below
                // them 5 and 8 mm down the edge under the vertex; the four feet were a quadrilateral that
                // crosses itself and the column had cells inside out: 5 faces without a column.)
                label nCarried = 0;
                for( const auto& vc : fanAt )
                {
                    const fanCoord& c = vc.second;
                    if( c.corner >= 0 || keFan[c.e] != 2 ) continue;
                    const label nB = keLineBands[c.line];
                    if( c.a >= 0 && c.a <= nB ) continue;
                    label e = c.e;
                    scalar u, past;
                    surface.lineAt(e, c.t*keLineStep[c.line], u, past);
                    if( past != 0 || !surface.fanTurns(e) ) continue;
                    const point x = stands(vc.first);
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, x, 10, true, &layeredRegion);
                    if( region < 0 ) continue;
                    const point F0 = nl;
                    const scalar h = mag(x - F0);
                    // (the ray's point at that place, as far from the line as x is from the wall)
                    vector ns = c.a > nB ? vector((1 - u)*surface.keN2a[e] + u*surface.keN2b[e]) : vector((1 - u)*surface.keN1a[e] + u*surface.keN1b[e]);
                    ns /= max(mag(ns), VSMALL);
                    const point Lt = keA[e] + u*(keB[e] - keA[e]);
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, Lt + h*ns, 10, true, &layeredRegion);
                    if( region < 0 ) continue;
                    const vector along = Lt - nl;
                    if( mag(along) <= 1e-6*h ) continue;
                    point E;
                    if( knifeNear(x, E) < 0 ) continue;
                    const scalar w = 1 - mag(F0 - E)/max(surface.edgeLimit(E, maxThick), VSMALL);
                    if( w <= 0 ) continue;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, F0 + w*along, 10, true, &layeredRegion);
                    if( region < 0 ) continue;
                    carriedFoot[vc.first] = nl;
                    ++nCarried;
                }
                if( nCarried )
                    Info<< "Offset layers: fans in blocks: " << nCarried << " points over a wall beside a fan whose line turns stand"
                        << " along the line as the points of the fan's ray beside them" << endl;
                if( nRimBack )
                    Info<< "Offset layers: fans in blocks: " << nRimBack << " points put on the first or last ray of a fan that the ray"
                        << " passed by are points of the wall again" << endl;
                if( nCutRefused )
                    Info<< "Offset layers: fans in blocks: " << nCutRefused << " cuts along a line of the lattice not made, they would"
                        << " have left their face" << endl;
                if( nSnapBack || nCornerTwice )
                    Info<< "Offset layers: fans in blocks: " << nSnapBack << " points within reach of a line of the lattice not put on"
                        << " it, a face would stand turned over or without area by the places of its points; " << nCornerTwice
                        << " points not made where the ends of two fans meet, that point was there" << endl;
                if( !cornerLines.empty() )
                    Info<< "Offset layers: fans in blocks: " << label(cornerLines.size()) << " corners where such fans end: " << nCornerPoints
                        << " points beyond the ends stand on the corner, " << nEndCuts << " points made on the ends of the fans and " << nCornerMade
                        << " where two ends meet on a wall, " << nEndSplits << " faces divided along the ends" << endl;
                Info<< "Offset layers: fans in blocks round sharp edges that do not run along the grid: " << nBlockCuts
                    << " points made on rays and on planes across the edge, " << nBlockOnLine << " existing points put on one, "
                    << nBlockSplits << " faces divided (" << nBlockKeptWhole
                    << " of them with a piece that faces away from the cut cell outside)" << endl;
            }

            fanSub_.next("cols f: moved points");
            // A point moved out lies inside the cut cells that had it on
            // an edge. Where such a cell is the worse for it (a small cell,
            // or a small piece of a divided face beside the point, folds
            // over), its points go back to where they were made.
            nFanMoved = fanMoved.size();
            if( nFanMoved )
            {
                findCaps();
                growNumbers();
                for( label k = 0; k < nFanMoved; ++k ) numberOf[fanMoved[k].first] = k;
                std::unordered_map<label, std::vector<std::pair<label, bool>>> cellFaces;   // cell -> (face, as owner)
                {
                    std::vector<label> theirs;
                    gatherInOrder<label>(label(capFaces.size()), theirs, [&](const label k, std::vector<label>& mine)
                    {
                        const label f = capFaces[k];
                        if( nfOwn[f] < 0 ) return;
                        for( const label v : nf[f] ) if( numberOf[v] >= 0 ) { mine.push_back(nfOwn[f]); return; }
                    });
                    rawList<char> asked;
                    fillList(asked, cutMesh.nNewCells, char(0));
                    for( const label c : theirs ) { cellFaces[c]; asked[c] = 1; }
                    struct faceOf { label c, f; bool own; };
                    std::vector<faceOf> all;
                    gatherInOrder<faceOf>(label(nf.size()), all, [&](const label f, std::vector<faceOf>& mine)
                    {
                        if( nfOwn[f] >= 0 && asked[nfOwn[f]] ) mine.push_back(faceOf{nfOwn[f], f, true});
                        if( nfNei[f] >= 0 && asked[nfNei[f]] ) mine.push_back(faceOf{nfNei[f], f, false});
                    });
                    for( const faceOf& x : all ) cellFaces.find(x.c)->second.push_back(std::make_pair(x.f, x.own));
                }
                std::vector<const std::vector<std::pair<label, bool>>*> cells;
                for( const auto& cf : cellFaces ) cells.push_back(&cf.second);
                const label nCells = cells.size();
                std::vector<scalar> before(nCells), now(nCells);
                auto measure = [&](std::vector<scalar>& to)
                {
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(nCells < 64 ? 1 : threadBudget::requested()) schedule(dynamic, 16)
                    # endif
                    for( label k = 0; k < nCells; ++k ) to[k] = fanCellPyramid(nf, P, *cells[k]);
                };
                for( auto& m : fanMoved ) std::swap(P[m.first], m.second);
                measure(before);
                for( auto& m : fanMoved ) std::swap(P[m.first], m.second);
                // (backIn: the round a point went back in, + 1. The cells are measured together at the start of
                // a round, and one with a point that went back earlier in the same round again, in its turn)
                std::vector<label> backIn(nFanMoved, 0);
                for( label round = 0; round < 8; ++round )
                {
                    label nBack = 0;
                    measure(now);
                    for( label k = 0; k < nCells; ++k )
                    {
                        scalar q = now[k];
                        if( nBack )
                        {
                            bool changed = false;
                            for( const auto& fo : *cells[k] )
                                for( const label v : nf[fo.first] )
                                    if( numberOf[v] >= 0 && backIn[numberOf[v]] == round + 1 ) { changed = true; break; }
                            if( changed ) q = fanCellPyramid(nf, P, *cells[k]);
                        }
                        if( q >= 0.1 || q >= before[k] - 1e-9 ) continue;
                        for( const auto& fo : *cells[k] )
                            for( const label v : nf[fo.first] )
                            {
                                const label m = numberOf[v];
                                if( m < 0 || backIn[m] ) continue;
                                backIn[m] = round + 1;
                                P[v] = fanMoved[m].second;
                                point E;
                                if( knifeNear(P[v], E) >= 0 ) forcedFoot[v] = E;
                                ++nBack;
                            }
                    }
                    nFanMovedBack += nBack;
                    if( !nBack ) break;
                }
                for( const auto& m : fanMoved ) numberOf[m.first] = -1;
            }
            Info<< "Offset layers: fans round sharp convex edges: " << nFanCuts << " points made on the layers' outer edge where"
                << " the rays of a fan cross it (square to each wall, and midway round a knife edge), " << nFanSnapped
                << " existing points taken for a ray, " << nFanSplits << " faces divided along a ray; " << nFanMoved
                << " of the new points moved out onto the layers' outer edge (" << nFanMovedBack
                << " put back, the cut cell there would fold)" << endl;
        }

        fanSub_.next("cols f: concave edges");
        // ---- sharp concave edges. The layers' outer edge has a crease over
        // such an edge, midway between the two walls, and the cut cuts it
        // off: a face of the outer edge runs across the corner, with feet on
        // both walls. Its wall face then runs straight from one wall to the
        // other and the mesh's wall cuts the corner off (a shaft meeting a
        // hub's face on a propeller: a chamfer 10 mm wide, the wall up to a
        // layer thickness off the surface). So every edge of the outer-edge
        // faces that crosses the plane midway between the walls gets a point
        // there (or its nearer end is taken), the faces are divided along
        // that plane, and those points stand on the concave edge itself: each
        // column then stands on one wall, up to the edge. (Wang and Chen,
        // AIAA 99-3300, do the same for their projected front.)
        // ridgeFoot: an outer-edge point -> its foot on the concave edge
        auto& ridgeFoot = fans.ridgeFoot;
        label nRidgeCuts = 0, nRidgeSnapped = 0, nRidgeSplits = 0;
        if( !ceA.empty() )
        {
            // the nearest concave edge of x, the point on it
            auto ridgeNear = [&](const point& x, point& E) -> label
            {
                const vector g = (x - ceOrigin)/ceCell;
                const auto it = ceGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
                if( it == ceGrid.end() ) return -1;
                label best = -1; scalar bestD = GREAT;
                for( const label e : it->second )
                {
                    const vector ab = ceB[e] - ceA[e];
                    const scalar u = max(scalar(0), min(scalar(1), ((x - ceA[e]) & ab)/max(ab & ab, VSMALL)));
                    const point q = ceA[e] + u*ab;
                    const scalar d = mag(x - q);
                    if( d < bestD ) { bestD = d; best = e; E = q; }
                }
                return best;
            };
            // x lies over the edge e, in the corner between its walls: within reach, not past the
            // line's end, on the flow side
            auto overRidge = [&](const point& x, const label e, const point& E) -> bool
            {
                const vector r = x - E;
                const scalar dist = mag(r);
                if( dist < VSMALL || dist > 2.2*ceThick[e] + 1.5*ceH[e] ) return false;
                vector t = ceB[e] - ceA[e];
                t /= max(mag(t), VSMALL);
                if( mag(r & t) > 0.3*dist ) return false;
                return (r & ceOut[e]) > 0.5*dist;
            };
            // Not where the concave edge runs into a sharp convex one (a blade's leading or trailing edge
            // at its root): the hairs of the convex edge's fan and those of the corner cross there, the
            // cells between them fail, and the repair leaves more of the wall off the surface than the
            // corner cut off did (propeller: 8 -> 24 absorbed cells before this limit).
            auto nearKnife = [&](const point& E, const scalar within) -> bool
            {
                if( keA.empty() || keCell <= 0 ) return false;
                const vector g = (E - keOrigin)/keCell;
                const label n = max(label(1), label(std::ceil(within/keCell)));
                const label gi = label(std::floor(g.x())), gj = label(std::floor(g.y())), gk = label(std::floor(g.z()));
                for( label i = gi - n; i <= gi + n; ++i )
                    for( label j = gj - n; j <= gj + n; ++j )
                        for( label k = gk - n; k <= gk + n; ++k )
                        {
                            const auto it = keGrid.find(surface.keKey(i, j, k));
                            if( it == keGrid.end() ) continue;
                            for( const label e : it->second )
                            {
                                const vector ab = keB[e] - keA[e];
                                const scalar u = max(scalar(0), min(scalar(1), ((E - keA[e]) & ab)/max(ab & ab, VSMALL)));
                                if( mag(E - (keA[e] + u*ab)) < within ) return true;
                            }
                        }
                return false;
            };
            findCaps();
            // the concave edge that each point of the outer edge is within reach of (-1: none)
            rawList<label> seg;
            fillList(seg, P.size(), label(-1));
            {
                const label n = capPts.size();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(n < 512 ? 1 : threadBudget::requested()) schedule(dynamic, 256)
                # endif
                for( label k = 0; k < n; ++k )
                {
                    const label v = capPts[k];
                    point E;
                    const label e = ridgeNear(P[v], E);
                    if( e >= 0 && mag(P[v] - E) <= 2.2*ceThick[e] + 1.5*ceH[e] ) seg[v] = e;
                }
            }
            struct crossing { label a, b; scalar t; point x, foot; label line; };
            // CFMESH_LAYER_DEBUG: <file>.ridge, every outer-edge edge looked at and what became of it
            std::ofstream ridgeDbg;
            if( getenv("CFMESH_LAYER_DEBUG") ) ridgeDbg.open((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".ridge").c_str());
            const bool noteAll = ridgeDbg.is_open();
            // whether the edge a b has its two ends on the two sides of the plane midway between the walls of
            // the concave edge nearest to its middle (e; ga, gb: how far; ra, rb: from the edge). The same
            // both ways round. Returns nothing if it has, else what the diagnostics call it.
            auto notAcross = [&](const label a, const label b, label& e, scalar& ga, scalar& gb, vector& ra, vector& rb) -> const char*
            {
                point Em;
                e = ridgeNear(0.5*(P[a] + P[b]), Em);
                if( e < 0 ) return "noEdge";
                vector t = ceB[e] - ceA[e];
                t /= max(mag(t), VSMALL);
                ra = (P[a] - ceA[e]) - ((P[a] - ceA[e]) & t)*t;
                rb = (P[b] - ceA[e]) - ((P[b] - ceA[e]) & t)*t;
                ga = ra & ceMid[e]; gb = rb & ceMid[e];
                return ga*gb >= 0 ? "sameSide" : nullptr;
            };
            auto crossingAt = [&](const label a, const label b, crossing& c) -> const char*
            {
                label e; scalar ga, gb; vector ra, rb;
                if( const char* what = notAcross(a, b, e, ga, gb, ra, rb) ) return what;
                c.a = a; c.b = b; c.t = ga/(ga - gb);
                c.x = P[a] + c.t*(P[b] - P[a]);
                const label e2 = ridgeNear(c.x, c.foot);
                if( e2 < 0 || !overRidge(c.x, e2, c.foot) ) return e2 < 0 ? "noEdgeAtCrossing" : "notOverRidge";
                if( nearKnife(c.foot, 2.5*ceThick[e2] + ceH[e2]) ) return "nearKnife";
                // both ends in the corner as well (not a face that passes the edge's line behind a wall)
                if( (ra & ceOut[e]) <= 0 || (rb & ceOut[e]) <= 0 ) return "endBehindWall";
                c.line = ceLine[e2];
                return nullptr;
            };
            // the edges that cross such a plane, on all threads; then each once, as its first face has it
            struct capEdge { label a, b; };
            std::vector<capEdge> edges;
            gatherSlowOnes<capEdge>(label(capFaces.size()), edges, [&](const label k, std::vector<capEdge>& mine)
            {
                const poly& L = nf[capFaces[k]];
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label a = L[i], b = L[(i + 1) % L.size()];
                    if( seg[a] < 0 && seg[b] < 0 ) continue;
                    label e; scalar ga, gb; vector ra, rb;
                    if( noteAll || !notAcross(a, b, e, ga, gb, ra, rb) ) mine.push_back(capEdge{a, b});
                }
            });
            label nEdges = 0;
            {
                std::unordered_set<unsigned long long> seen;
                for( const capEdge& x : edges ) if( seen.insert(edgeKey(x.a, x.b)).second ) edges[nEdges++] = x;
            }
            std::vector<crossing> found(nEdges);
            {
                std::vector<const char*> what(nEdges, nullptr);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nEdges < 64 ? 1 : threadBudget::requested()) schedule(dynamic, 16)
                # endif
                for( label k = 0; k < nEdges; ++k ) what[k] = crossingAt(edges[k].a, edges[k].b, found[k]);
                label n = 0;
                for( label k = 0; k < nEdges; ++k )
                {
                    const label a = edges[k].a, b = edges[k].b;
                    if( noteAll )
                        ridgeDbg << a << ' ' << b << ' ' << P[a].x() << ' ' << P[a].y() << ' ' << P[a].z() << ' '
                                 << P[b].x() << ' ' << P[b].y() << ' ' << P[b].z() << ' ' << (what[k] ? what[k] : "crossing") << "\n";
                    if( !what[k] ) { if( n != k ) found[n] = found[k]; ++n; }
                }
                found.resize(n);
            }
            // a crossing close to an end of its edge takes that point
            const scalar snapT = 0.15;
            rawList<label> onRay;
            fillList(onRay, P.size(), label(0));
            for( const crossing& c : found )
            {
                const label v = c.t < snapT ? c.a : (c.t > 1 - snapT ? c.b : -1);
                if( v < 0 || onRay[v] ) continue;
                point E;
                const label e = ridgeNear(P[v], E);
                if( e < 0 ) continue;
                onRay[v] = c.line + 1;
                ridgeFoot[v] = E;
                ++nRidgeSnapped;
            }
            // the others get a point, in every face at that edge
            if( !found.empty() )
            {
                std::vector<label> ends;
                for( const crossing& c : found ) ends.push_back(seg[c.a] >= 0 ? c.a : c.b);
                findFacesAt(ends);
                std::vector<std::pair<label, label>> at;
                for( size_t k = 0; k < found.size(); ++k )
                {
                    const crossing& c = found[k];
                    if( onRay[c.a] || onRay[c.b] ) continue;
                    facesAtEdge(ends[k], c.a, c.b, at);
                    if( at.empty() ) continue;
                    const label nw = P.size();
                    P.push_back(c.x);
                    onRay.push_back(c.line + 1);
                    ridgeFoot[nw] = c.foot;
                    ++nRidgeCuts;
                    for( const auto& fi : at ) nf[fi.first].insert(nf[fi.first].begin() + fi.second, nw);
                }
                // a face the plane enters and leaves once is divided along it
                divideAlong(onRay, 4, nRidgeSplits);
            }
            Info<< "Offset layers: sharp concave edges: " << nRidgeCuts << " points made on the layers' outer edge midway between"
                << " the two walls, " << nRidgeSnapped << " existing points taken, " << nRidgeSplits
                << " faces divided there; those points stand on the edge" << endl;
        }
    }
}

// At the last station of an aligned fan a cap can span both skins and
// the end wall. Moving one of its feet to the corner folds a side of
// the column. Continue the middle ray to the opposite cap edge instead.
// Split both caps there, so the two skins and end wall have a common
// vertex. Only handle an unambiguous pair of five-sided caps. Each
// becomes two quads. Other junctions keep their original columns.
void cutCellMesher::cutFanEnds(const surfaceData& surface, cutMeshData& cut, layerFanData& fans)
{
    if( !surface.keLimit || surface.tipFans.empty() ) return;

    auto& P = cut.P;
    auto& nf = cut.nf;
    const label n = nf.size();
    auto middleOf = [&](const label f, const label a, const label b) -> label
    {
        const poly& q = nf[f];
        if( q.size() != 5 ) return -1;
        for( label j = 0; j < 5; ++j )
            if( q[j] == a && q[(j+1)%5] == b ) return q[(j+3)%5];
        return -1;
    };
    // Make a trial pair. The new edge must stay inside the cap and
    // neither half may turn over or collapse against the outside cell.
    auto divide = [&](label f, label a, label b, label mid, poly& x, poly& y) -> bool
    {
        const label v = P.size() - 1;
        const poly& q = nf[f];
        if( middleOf(f, a, b) != mid ) return false;
        const label j = std::find(q.begin(), q.end(), a) - q.begin();
        x = {v, b, q[(j+2)%5], mid};
        y = {mid, q[(j+4)%5], a, v};
        vector A; point c;
        polyGeometry(q, P, A, c);
        if( mag(A) <= VSMALL ) return false;
        for( const poly* piece : {&x, &y} )
        {
            const poly& L = *piece;
            vector a1; point c1;
            polyGeometry(L, P, a1, c1);
            if( (a1 & A) < 0.1*magSqr(A) ) return false;
            for( label k = 0; k < 4; ++k )
                if( (((P[L[k]] - P[L[(k+3)%4]]) ^ (P[L[(k+1)%4]] - P[L[k]])) & a1) <= 0 ) return false;
        }
        return true;
    };
    auto keep = [&](label f, poly& x, poly& y)
    {
        nf[f].swap(x);
        nf.push_back(y);
        cut.nfOwn.push_back(cut.nfOwn[f]); cut.nfNei.push_back(cut.nfNei[f]);
        cut.nfBoundary.push_back(cut.nfBoundary[f]); cut.nfPatch.push_back(cut.nfPatch[f]);
        cut.capFace.push_back(1);
    };

    std::set<label> done;
    for( label f = 0; f < n; ++f )
    {
        if( !cut.capFace[f] || nf[f].size() != 5 ) continue;
        const poly q = nf[f];
        for( label j = 0; j < 5; ++j )
        {
            const label m = q[j], a = q[(j+2)%5], b = q[(j+3)%5];
            const auto foot = fans.forcedFoot.find(m);
            if( foot == fans.forcedFoot.end() || fans.forcedFoot.count(a) || fans.forcedFoot.count(b) ) continue;
            const label e = surface.fanEdgeAt(foot->second, 1e-6*mag(P[m] - foot->second));
            if( e < 0 || surface.keFan[e] != 1 || !surface.keBisect[e] ) continue;
            const scalar h = surface.keH[e];
            const vector& mid = surface.keMid[e];
            const vector& out = surface.keOut[e];
            const vector ray = P[m] - foot->second;
            if( (ray & out) <= 0 || mag(ray & mid) > 1e-6*h ) continue;
            const label end = mag(foot->second - surface.keA[e]) < mag(foot->second - surface.keB[e])
                ? surface.keVa[e] : surface.keVb[e];
            const auto it = surface.tipAtVertex.find(end);
            if( it == surface.tipAtVertex.end() || done.count(end) || surface.tipFans[it->second] != e ) continue;
            const auto& tip = taperTips_[it->second];
            const vector& N = tip.normal;
            const scalar gap = (tip.x - foot->second) & N;
            if( gap <= tip.tol || gap > h ) continue;
            const vector u = P[a] - tip.x, w = P[b] - tip.x;
            if( (u & N)*(w & N) >= 0 || (u & out) >= 0 || (w & out) >= 0 ) continue;
            const scalar da = u & mid, db = w & mid;
            if( da*db >= 0 ) continue;
            const scalar t = da/(da-db);
            if( t < 0.15 || t > 0.85 ) continue;
            const point p = (1-t)*P[a] + t*P[b];
            const vector d = p - tip.x;
            if( mag(d) > h || (d & N) < std::sin(20.0*constant::mathematical::pi/180.0)*mag(d) ) continue;

            // Exactly one other cap across this edge. The new ray
            // runs from the end wall to the fan, across the end rim.
            label g = -1;
            std::vector<std::pair<label, label>> insert;
            bool ok = true;
            for( label k = 0; k < label(nf.size()); ++k )
            {
                const poly& L = nf[k];
                for( label i = 0; i < label(L.size()); ++i )
                {
                    const label v = L[i], r = L[(i+1)%L.size()];
                    if( edgeKey(v, r) != edgeKey(a, b) ) continue;
                    if( !cut.capFace[k] )
                    {
                        if( cut.nfBoundary[k] ) ok = false;
                        insert.emplace_back(k, i+1);
                    }
                    else if( k != f )
                    {
                        if( g >= 0 ) ok = false;
                        g = k;
                    }
                }
            }
            if( !ok || g < 0 || cut.nfOwn[f] < 0 || cut.nfOwn[g] < 0 ) continue;
            const label rim = middleOf(g, b, a);
            if( rim < 0 || fans.forcedFoot.count(rim) ) continue;
            const vector r = P[rim] - tip.x;
            if( (r & N) <= 0 || (r & out) >= (d & out) || (r & mid)*((u & N) > 0 ? db : da) <= 0 ) continue;
            const label v = P.size();
            P.push_back(p);
            poly x, y, z, btm;
            if( !divide(f, a, b, m, x, y) || !divide(g, b, a, rim, z, btm) )
            {
                P.pop_back();
                continue;
            }
            // Check all faces of the affected outside cells with
            // the same volume-weighted centre as a moved fan point.
            // Include the new subdivision on the internal faces too.
            const label oldSize = nf.size();
            const poly other = nf[g];
            std::map<label, std::vector<std::pair<label, bool>>> cells;
            cells[cut.nfOwn[f]];
            cells[cut.nfOwn[g]];
            for( const auto& pos : insert )
            {
                poly& L = nf[pos.first];
                L.insert(L.begin() + pos.second, v);
                if( cut.nfOwn[pos.first] >= 0 ) cells[cut.nfOwn[pos.first]];
                if( cut.nfNei[pos.first] >= 0 ) cells[cut.nfNei[pos.first]];
            }
            keep(f, x, y);
            keep(g, z, btm);
            for( label k = 0; k < label(nf.size()); ++k )
            {
                auto io = cells.find(cut.nfOwn[k]);
                if( io != cells.end() ) io->second.emplace_back(k, true);
                auto in = cells.find(cut.nfNei[k]);
                if( in != cells.end() ) in->second.emplace_back(k, false);
            }
            for( const auto& cell : cells )
            {
                if( fanCellPyramid(nf, P, cell.second) < 0.05 ) ok = false;
            }
            if( !ok )
            {
                for( const auto& pos : insert )
                {
                    poly& L = nf[pos.first];
                    L.erase(L.begin() + pos.second);
                }
                nf[f] = q;
                nf[g] = other;
                nf.resize(oldSize); cut.nfOwn.resize(oldSize); cut.nfNei.resize(oldSize);
                cut.nfBoundary.resize(oldSize); cut.nfPatch.resize(oldSize); cut.capFace.resize(oldSize);
                P.pop_back();
                continue;
            }
            fans.endFoot.emplace(v, tip.x);
            done.insert(end);
            break;
        }
    }
    if( !done.empty() ) Info<< "Offset layers: divided paired caps at " << done.size() << " physical fan ends" << endl;
}
