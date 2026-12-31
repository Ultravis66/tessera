/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 3e of cutCellMesher::cut(), with cutCell/recoverSharpEdges: a cell left
    wrapped round a sharp edge of the solid is split in two along the edge.

    Included by cutCellMesher.C (at namespace level). Reads the points on sharp
    edges (cutLineData); changes the new mesh in cutMeshData (adds points, faces
    and cells).
\*---------------------------------------------------------------------------*/

void cutCellMesher::cutEdgeCells(const cutLineData& cutLines, cutMeshData& cutMesh)
{
    // reads
    const bool sharpEdges = cutLines.sharpEdges;
    const auto& sharpEdgeOfPoint = cutLines.sharpEdgeOfPoint;
    const auto& pointOfSurfacePoint = cutLines.pointOfSurfacePoint;
    // changes: the new mesh
    std::vector<point>& P = cutMesh.P;
    label& nNewCells = cutMesh.nNewCells;
    std::vector<scalar>& refVol = cutMesh.refVol;
    std::vector<poly>& nf = cutMesh.nf;
    std::vector<label>& nfOwn = cutMesh.nfOwn;
    std::vector<label>& nfNei = cutMesh.nfNei;
    std::vector<char>& nfBoundary = cutMesh.nfBoundary;
    label& nReflexSplits = cutMesh.nReflexSplits;
    label& nReflexKept = cutMesh.nReflexKept;
    label& nEdgePointsMade = cutMesh.nEdgePointsMade;


    // ---- cells that turn a sharp edge of the solid (cutCell/recoverSharpEdges)
    // With the edge put back, the cell that wraps round it is L-shaped: the
    // grid cell less the solid's corner. Where the corner takes most of the
    // grid cell, the centre of what is left lies outside it and the cell is
    // invalid; merging it with a neighbour does not help, and the repair
    // ended by absorbing it, sharp edge and all. Such a cell is split in two
    // along the edge: by a face from the edge, in the direction midway
    // between its two walls, to points the cell already has. Each half is an
    // ordinary cut cell.
    if( sharpEdges && !sharpEdgeOfPoint.empty() )
    {
        // (bit 1: a point on a sharp edge, bit 2: one of the cut lines there. The points made below are neither)
        const label nPointsWere = P.size();
        std::vector<char> pointKind;
        fillList(pointKind, nPointsWere, char(0));
        for( const auto& kv : sharpEdgeOfPoint ) pointKind[kv.first] = 3;
        for( const auto& kv : pointOfSurfacePoint ) pointKind[kv.second] |= 1;
        const auto isSharp = [&](const label p) { return p < nPointsWere && (pointKind[p] & 1); };
        const auto onCutLine = [&](const label p) { return p < nPointsWere && (pointKind[p] & 2); };
        // the cells with a wall face along a sharp edge, and their faces
        const label nCellsWere = nNewCells, nFacesWere = nf.size();
        rawList<label> placeOf;                             // per cell: its place among them
        std::vector<label> along;
        {
            std::vector<char> marked;
            fillList(marked, nCellsWere, char(0));
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nFacesWere)) schedule(static)
            # endif
            for( label f = 0; f < nFacesWere; ++f )
            {
                if( !nfBoundary[f] ) continue;
                label k = 0;
                for( const label p : nf[f] ) if( isSharp(p) ) ++k;
                if( k >= 2 ) __atomic_store_n(&marked[nfOwn[f]], char(1), __ATOMIC_RELAXED);
            }
            numberInOrder(placeOf, nCellsWere, [&](const label c) { return marked[c] != 0; });
            gatherInOrder<label>(nCellsWere, along, [&](const label c, std::vector<label>& mine) { if( marked[c] ) mine.push_back(c); });
        }
        const label nAlong = along.size();
        flatLists<label> facesOfAlong;
        facesOfAlong.make
        (
            nAlong, nFacesWere,
            [&](const label f, const auto& put)
            {
                if( placeOf[nfOwn[f]] >= 0 ) put(placeOf[nfOwn[f]], f);
                if( !nfBoundary[f] && placeOf[nfNei[f]] >= 0 ) put(placeOf[nfNei[f]], f);
            },
            [](const label x, const label y) { return x < y; }
        );
        auto unit = [](const vector& a) { const scalar m = mag(a); return m > VSMALL ? vector(a/m) : vector(vector::zero); };
        // the wall faces of a cell by their directed edges
        typedef std::map<std::pair<label, label>, label> facesByEdge;
        const auto wallsByEdge = [&](const auto& fs, facesByEdge& wallOfEdge)
        {
            for( const label f : fs )
            {
                if( !nfBoundary[f] ) continue;
                const poly& q = nf[f];
                for( size_t i = 0; i < q.size(); ++i ) wallOfEdge[{q[i], q[(i + 1) % q.size()]}] = f;
            }
        };
        // the edges between two walls where the fluid turns by more than 180 + 20 degrees
        struct redge { label u, v, f1, f2; };
        const auto reflexEdges = [&](const facesByEdge& wallOfEdge, std::vector<redge>& reflex)
        {
            for( const auto& kv : wallOfEdge )
            {
                const label u = kv.first.first, v = kv.first.second;
                if( u > v || !isSharp(u) || !isSharp(v) ) continue;
                const auto o = wallOfEdge.find({v, u});
                if( o == wallOfEdge.end() || o->second == kv.second ) continue;
                vector a1, a2; point c1, c2;
                polyGeometry(nf[kv.second], P, a1, c1);
                polyGeometry(nf[o->second], P, a2, c2);
                // (the second wall lies behind the plane of the first: the
                // fluid turns by more than 180 degrees. Also a knife edge,
                // where the two walls are back to back and it turns by
                // nearly 360.)
                const vector e = unit(P[v] - P[u]);
                vector d = c2 - P[u];
                d -= (d & e)*e;
                if( (d & unit(a1)) < 0.02*mag(d) || (unit(a1) & unit(a2)) > 0.94 ) continue;
                reflex.push_back({u, v, kv.second, o->second});
            }
        };
        // Which of the cells have such an edge at all: only they are split. (Asked for all of them at once; the walls of
        // a cell do not change when another is split, but for a point more on an edge.)
        // For the log, the cells with two walls along a sharp edge: of those that are never split, here.
        const auto hasEdge = [&](const auto& fs)
        {
            std::set<std::pair<label, label>> seen;
            for( const label f : fs )
            {
                if( !nfBoundary[f] ) continue;
                const poly& q = nf[f];
                for( size_t i = 0; i < q.size(); ++i )
                {
                    const label u = q[i], v = q[(i + 1) % q.size()];
                    if( !isSharp(u) || !isSharp(v) ) continue;
                    if( seen.count({v, u}) ) return true;
                    seen.insert({u, v});
                }
            }
            return false;
        };
        std::vector<char> toSplit(nAlong, 0);
        label nWhole = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nAlong < 256 ? 1 : threadBudget::requested()) schedule(dynamic, 64) reduction(+ : nWhole)
        # endif
        for( label k = 0; k < nAlong; ++k )
        {
            facesByEdge wallOfEdge;
            std::vector<redge> reflex;
            wallsByEdge(facesOfAlong[k], wallOfEdge);
            reflexEdges(wallOfEdge, reflex);
            if( !reflex.empty() ) toSplit[k] = 1;
            else if( hasEdge(facesOfAlong[k]) ) ++nWhole;
        }
        std::unordered_map<label, std::vector<label>> facesOf;
        std::vector<label> work;
        for( label k = nAlong; k-- > 0; )
        {
            if( !toSplit[k] ) continue;
            work.push_back(along[k]);                       // (the highest label first)
            facesOf[along[k]].assign(facesOfAlong[k].begin(), facesOfAlong[k].end());
        }
        // the faces at each point of those cells (every face of the mesh
        // that has the point): a new point on a grid edge goes into all
        // the faces along that edge, in whichever cells they are
        std::unordered_map<label, std::vector<label>> facesAt;
        {
            for( const label c : work )
                for( const label f : facesOf[c] )
                    for( const label x : nf[f] ) pointKind[x] |= 4;
            std::vector<label> there;
            gatherInOrder<label>(nFacesWere, there, [&](const label f, std::vector<label>& mine)
            {
                for( const label x : nf[f] ) if( pointKind[x] & 4 ) { mine.push_back(f); return; }
            });
            for( const label f : there )
                for( const label x : nf[f] ) if( pointKind[x] & 4 ) facesAt[x].push_back(f);
        }
        auto noteFace = [&](const label f)
        {
            for( const label x : nf[f] )
            {
                const auto it = facesAt.find(x);
                if( it != facesAt.end() && std::find(it->second.begin(), it->second.end(), f) == it->second.end() )
                    it->second.push_back(f);
            }
        };
        label nEdgePoints = 0;
        // a new point at x on the edge from A to B
        auto pointOnEdge = [&](const label A, const label B, const point& x) -> label
        {
            const auto at = facesAt.find(A);
            if( at == facesAt.end() ) return -1;
            const std::vector<label> fsA = at->second;
            const label X = P.size();
            P.push_back(x);
            std::vector<label>& fX = facesAt[X];
            for( const label f : fsA )
            {
                poly& q = nf[f];
                const label nq = q.size();
                for( label k = 0; k < nq; ++k )
                {
                    const label u = q[k], v = q[(k + 1) % nq];
                    if( !((u == A && v == B) || (u == B && v == A)) ) continue;
                    q.insert(q.begin() + k + 1, X);
                    fX.push_back(f);
                    break;
                }
            }
            ++nEdgePoints;
            return X;
        };
        // one split of cell c; true if it was made (the new cell is the last)
        auto splitAtSharpEdge = [&](const label c) -> bool
        {
            const std::vector<label> fs = facesOf[c];       // (a copy: the map grows below)
            // the cell's faces as seen from it: pointing out
            auto outward = [&](const label f) -> poly
            {
                poly q = nf[f];
                if( nfOwn[f] != c ) std::reverse(q.begin(), q.end());
                return q;
            };
            facesByEdge wallOfEdge;                         // wall faces by their directed edges
            wallsByEdge(fs, wallOfEdge);
            std::vector<redge> reflex;
            reflexEdges(wallOfEdge, reflex);
            std::map<label, std::vector<label>> atPoint;     // point -> its reflex edges
            for( size_t i = 0; i < reflex.size(); ++i )
            {
                atPoint[reflex[i].u].push_back(i);
                atPoint[reflex[i].v].push_back(i);
            }
            if( reflex.empty() ) return false;
            // a line of them from a cut-line point to where it ends. At a
            // corner of the solid, where three meet, the line takes two of
            // them; the third is left for the next split.
            std::vector<label> chain;                        // its points
            label eFirst = -1, eLast = -1, corner = -1;
            for( const auto& kv : atPoint )
            {
                if( kv.second.size() != 1 || !onCutLine(kv.first) ) continue;
                chain.assign(1, kv.first);
                label e = kv.second[0];
                eFirst = e;
                corner = -1;
                bool ok = true;
                for( label step = 0; step < 32; ++step )
                {
                    const label next = reflex[e].u == chain.back() ? reflex[e].v : reflex[e].u;
                    chain.push_back(next);
                    eLast = e;
                    const std::vector<label>& at = atPoint[next];
                    if( at.size() == 1 ) break;
                    if( at.size() > 3 || (at.size() == 3 && corner >= 0) ) { ok = false; break; }
                    if( at.size() == 3 ) corner = next;
                    e = at[0] == e ? at[1] : at[0];
                }
                if( ok && chain.size() >= 2 && atPoint[chain.back()].size() == 1 ) break;
                chain.clear();
            }
            if( chain.size() < 2 ) return false;
            // from an end r of the line: the point of the cell to cut to,
            // and the grid face to cut (-1: it is cut there already)
            auto target = [&](const label r, const redge& re, const bool newPoints, label& a, label& g) -> bool
            {
                vector a1, a2; point c1, c2;
                polyGeometry(nf[re.f1], P, a1, c1);
                polyGeometry(nf[re.f2], P, a2, c2);
                // the direction to cut in: away from both walls, midway
                // between them. From the walls' own directions off the edge
                // (at a knife edge the normals cancel); from the normals
                // where those are nearly opposite (a shallow turn).
                vector b;
                {
                    const vector e = unit(P[re.v] - P[re.u]);
                    vector d1 = c1 - P[re.u], d2 = c2 - P[re.u];
                    d1 -= (d1 & e)*e;
                    d2 -= (d2 & e)*e;
                    const vector bw = -(unit(d1) + unit(d2));
                    b = mag(bw) >= 0.5 ? unit(bw) : unit(-(unit(a1) + unit(a2)));
                }
                if( mag(b) < 0.5 ) return false;
                std::vector<label> at;
                for( const label f : fs )
                    if( !nfBoundary[f] && std::find(nf[f].begin(), nf[f].end(), r) != nf[f].end() ) at.push_back(f);
                if( at.size() == 2 )
                {
                    // cut already (by the cell on the other side): the edge
                    // the two parts share
                    label found = -1;
                    for( const label x : nf[at[0]] )
                    {
                        if( x == r || std::find(nf[at[1]].begin(), nf[at[1]].end(), x) == nf[at[1]].end() ) continue;
                        const poly& q = nf[at[0]];
                        const size_t ir = std::find(q.begin(), q.end(), r) - q.begin();
                        if( q[(ir + 1) % q.size()] != x && q[(ir + q.size() - 1) % q.size()] != x ) continue;
                        if( wallOfEdge.count({r, x}) || wallOfEdge.count({x, r}) ) continue;
                        if( found >= 0 ) return false;
                        found = x;
                    }
                    if( found < 0 ) return false;
                    a = found; g = -1;
                    return true;
                }
                if( at.size() != 1 ) return false;
                g = at[0];
                const poly& q = nf[g];
                const label nq = q.size();
                const label ir = std::find(q.begin(), q.end(), r) - q.begin();
                vector aq; point cq;
                polyGeometry(q, P, aq, cq);
                // (the direction as it lies in the face: the sharp edge
                // need not cross the face squarely)
                vector bF = b - (b & unit(aq))*unit(aq);
                if( mag(bF) < 0.2 )
                {
                    // the sharp edge leaves the cell nearly along this face:
                    // midway between the walls' own lines in the face then.
                    // (Left whole, such a cell at the thin rim of a blade
                    // had its centre behind one of its two walls.)
                    const vector n1 = unit(P[q[(ir + 1) % nq]] - P[r]);
                    const vector n2 = unit(P[q[(ir + nq - 1) % nq]] - P[r]);
                    if( ((n1 ^ n2) & aq) >= 0 ) return false;   // (the face does not turn in here)
                    bF = -(n1 + n2);
                    if( mag(bF) < 0.2 ) return false;
                }
                bF /= mag(bF);
                // any point the cut can go to that leaves neither half of
                // the face turned in at r: the cut then lies within 180
                // degrees of both edges of the face at r. Of those, the
                // nearest to the midway direction.
                const vector nq1 = unit(aq);
                const vector eNext = unit(P[q[(ir + 1) % nq]] - P[r]);
                const vector ePrev = unit(P[q[(ir + nq - 1) % nq]] - P[r]);
                // where the midway direction leaves the face: at a point it
                // has (within a fifth of the edge it meets), or else at a
                // new point on that edge, if it is an edge of the grid
                {
                    scalar tHit = GREAT, sHit = 0;
                    label kHit = -1;
                    for( label k = 0; k < nq; ++k )
                    {
                        const label k1 = (k + 1) % nq;
                        if( k == ir || k1 == ir ) continue;
                        const vector ab = P[q[k1]] - P[q[k]];
                        const scalar den = (bF ^ ab) & nq1;
                        if( mag(den) <= 1e-9*mag(ab) ) continue;
                        const scalar t = (((P[q[k]] - P[r]) ^ ab) & nq1)/den;
                        const scalar sE = (((P[q[k]] - P[r]) ^ bF) & nq1)/den;
                        if( t > 0 && sE > -1e-6 && sE < 1 + 1e-6 && t < tHit ) { tHit = t; sHit = sE; kHit = k; }
                    }
                    if( kHit >= 0 )
                    {
                        const label A = q[kHit], B = q[(kHit + 1) % nq];
                        const bool wallEdge = wallOfEdge.count({A, B}) || wallOfEdge.count({B, A});
                        const label near = sHit < 0.2 ? A : (sHit > 0.8 ? B : label(-1));
                        const label kNear = sHit < 0.2 ? kHit : (kHit + 1) % nq;
                        if( near >= 0 && kNear != ir && (kNear + 1) % nq != ir && (ir + 1) % nq != kNear )
                        {
                            a = near;
                            return true;
                        }
                        if( near < 0 && newPoints && !wallEdge )
                        {
                            a = pointOnEdge(A, B, P[A] + sHit*(P[B] - P[A]));
                            if( a >= 0 ) return true;
                        }
                    }
                }
                scalar best = -2;
                a = -1;
                for( label i = 0; i < nq; ++i )
                {
                    if( i == ir || (i + 1) % nq == ir || (ir + 1) % nq == i ) continue;
                    const vector dir = unit(P[q[i]] - P[r]);
                    const bool convex = ((eNext ^ dir) & nq1) >= -0.1 && ((dir ^ ePrev) & nq1) >= -0.1;
                    // (failing that, one within 60 degrees of midway: the
                    // halves are still better cells than the whole)
                    if( !convex && (dir & bF) <= 0.5 ) continue;
                    const scalar sc = (dir & bF) + (convex ? 2 : 0);
                    if( sc <= best ) continue;
                    // both parts must be faces the same way up as the whole
                    poly A, B;
                    for( label k = ir; ; k = (k + 1) % nq ) { A.push_back(q[k]); if( k == i ) break; }
                    for( label k = i; ; k = (k + 1) % nq ) { B.push_back(q[k]); if( k == ir ) break; }
                    vector aA, aB; point cA, cB;
                    polyGeometry(A, P, aA, cA);
                    polyGeometry(B, P, aB, cB);
                    if( (aA & aq) <= 1e-6*magSqr(aq) || (aB & aq) <= 1e-6*magSqr(aq) ) continue;
                    best = sc; a = q[i];
                }
                return a >= 0;
            };
            label a1 = -1, a2 = -1, g1 = -1, g2 = -1;
            if( !target(chain.front(), reflex[eFirst], corner < 0, a1, g1) ) return false;
            if( !target(chain.back(), reflex[eLast], corner < 0, a2, g2) ) return false;
            if( g1 >= 0 && g1 == g2 ) return false;
            // from a1 to a2: one point, an edge of the cell, or across one
            // of its grid faces. Round a corner of the solid: by way of the
            // point of the cell next to both that lies furthest from the
            // corner (the third split then goes from the corner to it).
            label g3 = -1, via = -1;
            if( a1 != a2 && corner >= 0 )
            {
                vector away(vector::zero);
                for( const label e : atPoint[corner] )
                {
                    vector aw; point cw;
                    polyGeometry(nf[reflex[e].f1], P, aw, cw); away -= unit(aw);
                    polyGeometry(nf[reflex[e].f2], P, aw, cw); away -= unit(aw);
                }
                std::set<label> n1, n2;
                for( const label f : fs )
                {
                    const poly& q = nf[f];
                    const label nq = q.size();
                    for( label k = 0; k < nq; ++k )
                    {
                        const label x = q[k], y = q[(k + 1) % nq];
                        if( x == a1 ) n1.insert(y);
                        if( y == a1 ) n1.insert(x);
                        if( x == a2 ) n2.insert(y);
                        if( y == a2 ) n2.insert(x);
                    }
                }
                if( !n1.count(a2) )
                {
                    scalar best = 0;
                    for( const label x : n1 )
                    {
                        if( !n2.count(x) || isSharp(x) ) continue;
                        const scalar sc = (P[x] - P[corner]) & away;
                        if( sc > best ) { best = sc; via = x; }
                    }
                }
            }
            // otherwise: an edge of the cell, across one of its grid faces,
            // or along a few of its edges (the shortest way that keeps
            // clear of the sharp edges)
            std::vector<label> way;                          // points between a1 and a2
            if( a1 != a2 && via >= 0 ) way.push_back(via);
            if( a1 != a2 && via < 0 )
            {
                bool isEdge = false;
                for( const label f : fs )
                {
                    const poly& q = nf[f];
                    const auto i1 = std::find(q.begin(), q.end(), a1), i2 = std::find(q.begin(), q.end(), a2);
                    if( i1 == q.end() || i2 == q.end() ) continue;
                    const label k1 = i1 - q.begin(), k2 = i2 - q.begin(), nq = q.size();
                    if( (k1 + 1) % nq == k2 || (k2 + 1) % nq == k1 ) { isEdge = true; break; }
                    if( !nfBoundary[f] && f != g1 && f != g2 ) g3 = f;
                }
                if( isEdge ) g3 = -1;
                else if( g3 < 0 )
                {
                    std::map<label, std::vector<label>> next;
                    for( const label f : fs )
                    {
                        if( nfBoundary[f] ) continue;
                        const poly& q = nf[f];
                        for( size_t k = 0; k < q.size(); ++k )
                        {
                            const label x = q[k], y = q[(k + 1) % q.size()];
                            if( (isSharp(x) && x != a1 && x != a2) || (isSharp(y) && y != a1 && y != a2) ) continue;
                            if( wallOfEdge.count({x, y}) || wallOfEdge.count({y, x}) ) continue;
                            next[x].push_back(y);
                            next[y].push_back(x);
                        }
                    }
                    std::map<label, label> cameFrom;
                    std::vector<label> front(1, a1);
                    cameFrom[a1] = a1;
                    for( label depth = 0; depth < 4 && !cameFrom.count(a2); ++depth )
                    {
                        std::vector<label> nextFront;
                        for( const label x : front )
                            for( const label y : next[x] )
                                if( cameFrom.emplace(y, x).second ) nextFront.push_back(y);
                        front.swap(nextFront);
                    }
                    if( !cameFrom.count(a2) ) return false;
                    for( label x = cameFrom[a2]; x != a1; x = cameFrom[x] ) way.push_back(x);
                    std::reverse(way.begin(), way.end());
                }
            }
            // the ring of points the new face goes through
            poly ring;
            ring.push_back(chain.front());
            ring.push_back(a1);
            for( const label x : way ) ring.push_back(x);
            if( a2 != a1 ) ring.push_back(a2);
            for( size_t i = chain.size(); i-- > 1; ) ring.push_back(chain[i]);
            if( ring.size() < 3 ) return false;
            std::set<std::pair<label, label>> ringEdge;
            for( size_t i = 0; i < ring.size(); ++i )
            {
                const label x = ring[i], y = ring[(i + 1) % ring.size()];
                ringEdge.insert({min(x, y), max(x, y)});
            }
            // the cell's faces with the cut ones in two parts
            struct part { poly q; label f; bool second; };
            std::vector<part> parts;
            auto cutAt = [&](const label f, label& x, label& y) -> bool
            {
                if( f == g1 ) { x = chain.front(); y = a1; return true; }
                if( f == g2 ) { x = chain.back(); y = a2; return true; }
                if( f == g3 ) { x = a1; y = a2; return true; }
                return false;
            };
            for( const label f : fs )
            {
                const poly q = outward(f);
                label x, y;
                if( !cutAt(f, x, y) ) { parts.push_back({q, f, false}); continue; }
                const label nq = q.size();
                const label ix = std::find(q.begin(), q.end(), x) - q.begin();
                const label iy = std::find(q.begin(), q.end(), y) - q.begin();
                if( ix == nq || iy == nq ) return false;
                poly A, B;
                for( label k = ix; ; k = (k + 1) % nq ) { A.push_back(q[k]); if( k == iy ) break; }
                for( label k = iy; ; k = (k + 1) % nq ) { B.push_back(q[k]); if( k == ix ) break; }
                if( A.size() < 3 || B.size() < 3 ) return false;
                parts.push_back({A, f, false});
                parts.push_back({B, f, true});
            }
            // the two sides of the ring
            const label nParts = parts.size();
            std::vector<label> side(nParts, -1);
            {
                std::map<std::pair<label, label>, std::vector<label>> partsOfEdge;
                for( label i = 0; i < nParts; ++i )
                {
                    const poly& q = parts[i].q;
                    for( size_t k = 0; k < q.size(); ++k )
                    {
                        const label x = q[k], y = q[(k + 1) % q.size()];
                        partsOfEdge[{min(x, y), max(x, y)}].push_back(i);
                    }
                }
                for( const auto& kv : partsOfEdge ) if( kv.second.size() != 2 ) return false;
                label nSides = 0;
                for( label i = 0; i < nParts; ++i )
                {
                    if( side[i] >= 0 ) continue;
                    if( nSides == 2 ) return false;
                    std::vector<label> stack(1, i);
                    side[i] = nSides;
                    while( !stack.empty() )
                    {
                        const label j = stack.back();
                        stack.pop_back();
                        const poly& q = parts[j].q;
                        for( size_t k = 0; k < q.size(); ++k )
                        {
                            const label x = q[k], y = q[(k + 1) % q.size()];
                            const std::pair<label, label> key(min(x, y), max(x, y));
                            if( ringEdge.count(key) ) continue;
                            for( const label o : partsOfEdge[key] )
                                if( side[o] < 0 ) { side[o] = nSides; stack.push_back(o); }
                        }
                    }
                    ++nSides;
                }
                if( nSides != 2 ) return false;
            }
            // both halves must have volume. The ring closes each of them;
            // as a face of side 0 it points from where side 0's faces lie
            // to where side 1's do. At a knife edge the two sides fold
            // round each other and that fails (one half comes out with
            // no volume): the other direction is tried then.
            scalar V[2] = {0, 0};
            point mid[2] = {point::zero, point::zero};
            label cnt[2] = {0, 0};
            for( label i = 0; i < nParts; ++i )
            {
                vector a; point ctr;
                polyGeometry(parts[i].q, P, a, ctr);
                V[side[i]] += (a & ctr)/3.0;
                mid[side[i]] += ctr; ++cnt[side[i]];
            }
            vector aR; point cR;
            polyGeometry(ring, P, aR, cR);
            const scalar x = (aR & cR)/3.0;
            const scalar Vsum = V[0] + V[1];
            bool flip = (aR & (mid[1]/cnt[1] - mid[0]/cnt[0])) < 0;
            if( min(V[0] + (flip ? -x : x), V[1] - (flip ? -x : x)) <= 1e-4*Vsum ) flip = !flip;
            V[0] += flip ? -x : x;
            V[1] -= flip ? -x : x;
            if( V[0] <= 1e-4*Vsum || V[1] <= 1e-4*Vsum ) return false;

            // ---- make it
            const label cNew = nNewCells++;
            refVol.push_back(refVol[c]);
            std::vector<label> mine, theirs;
            // (the cells of a cut face as they were: its first part may
            // change hands before its second is made)
            std::map<label, std::pair<label, label>> cellsWere;
            for( label i = 0; i < nParts; ++i )
                cellsWere[parts[i].f] = std::make_pair(nfOwn[parts[i].f], nfNei[parts[i].f]);
            for( label i = 0; i < nParts; ++i )
            {
                label f = parts[i].f;
                if( parts[i].second )
                {
                    // the second part of a cut face: a new face beside the first
                    const label fNew = nf.size();
                    const std::pair<label, label> on = cellsWere[f];
                    nf.push_back(poly()); nfOwn.push_back(on.first); nfNei.push_back(on.second); nfBoundary.push_back(nfBoundary[f]);
                    const label other = on.first == c ? on.second : on.first;
                    if( other >= 0 )
                    {
                        const auto it = facesOf.find(other);
                        if( it != facesOf.end() ) it->second.push_back(fNew);
                    }
                    f = fNew;
                }
                // stored pointing out of its owner
                poly q = parts[i].q;
                if( nfOwn[f] != c ) std::reverse(q.begin(), q.end());
                nf[f] = q;
                if( parts[i].second ) noteFace(f);
                if( side[i] == 0 ) { mine.push_back(f); continue; }
                theirs.push_back(f);
                if( nfOwn[f] == c )
                {
                    if( nfBoundary[f] ) nfOwn[f] = cNew;
                    else
                    {
                        // the new cell has the highest label: it is the neighbour
                        nfOwn[f] = nfNei[f]; nfNei[f] = cNew;
                        std::reverse(nf[f].begin(), nf[f].end());
                    }
                }
                else nfNei[f] = cNew;
            }
            poly ringOut = ring;
            if( flip ) std::reverse(ringOut.begin(), ringOut.end());
            const label fRing = nf.size();
            nf.push_back(ringOut); nfOwn.push_back(c); nfNei.push_back(cNew); nfBoundary.push_back(0);
            noteFace(fRing);
            mine.push_back(fRing); theirs.push_back(fRing);
            facesOf[c] = mine;
            facesOf[cNew] = theirs;
            return true;
        };
        while( !work.empty() )
        {
            const label c = work.back();
            work.pop_back();
            if( splitAtSharpEdge(c) )
            {
                ++nReflexSplits;
                work.push_back(c);
                work.push_back(nNewCells - 1);
            }
        }
        nEdgePointsMade = nEdgePoints;
        // (cells still wrapped round a sharp edge: counted for the log)
        nReflexKept += nWhole;
        for( const auto& kv : facesOf ) if( hasEdge(kv.second) ) ++nReflexKept;
    }
}
