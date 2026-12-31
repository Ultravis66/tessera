/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 3c of cutCellMesher::cut(): how the cut face of a cell is split. Along
    the line between two junction points (one face per patch), at a corner of
    three surfaces, and, with cutCell/recoverSharpEdges, along the sharp edges and
    through the corner points of the surface inside the cell. Only the functions
    (members of cutLineData, cutCellStages.H); they are used when the cells are
    closed (cutCloseCells.H).

    Included by cutCellMesher.C (at namespace level).
\*---------------------------------------------------------------------------*/


// a cut face with exactly two junction points is split along the line
// between them, one face per patch
// A cut face with points on sharp edges is split along those edges as
// they run through its cell c: from each such point along the sharp
// edge to the point where it leaves the cell again, or to the corner
// of the surface where sharp edges meet inside the cell and on from
// there. One face per flat (or smooth) part of the surface in the cell.
bool cutCellMesher::cutLineData::splitAlongSharpEdges(const poly& loop, const label c, std::vector<poly>& out)
{
    out.clear();
    const label n = loop.size();
    // inside grid cell c (convex)
    auto inCell = [&](const point& x) -> bool
    {
        forAll(cells[c], s)
        {
            const face& f = faces[cells[c][s]];
            poly pf(f.begin(), f.end());
            vector a; point ctr;
            polyGeometry(pf, P, a, ctr);
            if( own[cells[c][s]] != c ) a = -a;
            if( ((x - ctr) & a) > 1e-9*mag(a)*std::sqrt(mag(a)) ) return false;
        }
        return true;
    };
    // nodes: the loop's points 0 .. n-1, then the surface's corner
    // points inside the cell
    std::vector<label> surfPointOfNode(n, -1);
    std::vector<std::vector<label>> nb(n);              // along sharp edges
    std::unordered_map<unsigned long long, std::vector<label>> onEdge;
    for( label i = 0; i < n; ++i )
    {
        const auto it = sharpEdgeOfPoint.find(loop[i]);
        if( it != sharpEdgeOfPoint.end() ) onEdge[it->second].push_back(i);
    }
    if( onEdge.empty() ) return false;
    std::unordered_map<label, label> nodeOf;             // surface point -> node
    std::vector<label> todo;
    auto nodeOfSurfacePoint = [&](const label sv) -> label
    {
        const auto it = nodeOf.find(sv);
        if( it != nodeOf.end() ) return it->second;
        const label id = nb.size();
        nodeOf[sv] = id;
        nb.push_back(std::vector<label>());
        surfPointOfNode.push_back(sv);
        todo.push_back(sv);
        return id;
    };
    auto connect = [&](const label a, const label b)
    {
        if( std::find(nb[a].begin(), nb[a].end(), b) == nb[a].end() ) nb[a].push_back(b);
        if( std::find(nb[b].begin(), nb[b].end(), a) == nb[b].end() ) nb[b].push_back(a);
    };
    for( const auto& kv : onEdge )
    {
        const std::vector<label>& js = kv.second;
        if( js.size() > 2 ) return false;
        if( js.size() == 2 )
        {
            // the edge enters and leaves the cell: a straight line (not
            // one that is an edge of the face already)
            if( (js[0] + 1) % n == js[1] || (js[1] + 1) % n == js[0] ) continue;
            connect(js[0], js[1]);
            continue;
        }
        // to the end of the edge that lies in the cell
        const label a = label(kv.first >> 32), b = label(kv.first & 0xffffffffULL);
        const bool ia = inCell(sp[a]), ib = inCell(sp[b]);
        if( ia == ib ) return false;
        connect(js[0], nodeOfSurfacePoint(ia ? a : b));
    }
    while( !todo.empty() )
    {
        const label sv = todo.back();
        todo.pop_back();
        if( nb.size() > size_t(n + 16) ) return false;
        const label me = nodeOf[sv];
        const auto sa = sharpAt.find(sv);
        if( sa == sharpAt.end() ) return false;
        for( const label w : sa->second )
        {
            const auto oe = onEdge.find(edgeKey(sv, w));
            if( oe != onEdge.end() )
            {
                if( oe->second.size() != 1 ) return false;
                connect(me, oe->second[0]);
            }
            else if( inCell(sp[w]) ) connect(me, nodeOfSurfacePoint(w));
            else return false;      // leaves the cell where no cut line has its point
        }
    }
    const label nNodes = nb.size();
    for( label i = 0; i < n; ++i ) if( nb[i].size() > 1 ) return false;
    // the corner points: their neighbours in order round the surface
    // normal, anticlockwise seen from inside the solid (the side the cut
    // faces are seen from: they point out of the fluid)
    std::vector<point> X(nNodes);
    for( label i = 0; i < n; ++i ) X[i] = P[loop[i]];
    for( label i = n; i < nNodes; ++i ) X[i] = sp[surfPointOfNode[i]];
    for( label i = n; i < nNodes; ++i )
    {
        if( nb[i].size() < 2 ) return false;
        vector view = -sharpPointNormal[surfPointOfNode[i]];
        if( mag(view) < 0.05 ) return false;
        view /= mag(view);
        vector e1 = X[nb[i][0]] - X[i];
        e1 -= (e1 & view)*view;
        if( mag(e1) < VSMALL ) return false;
        e1 /= mag(e1);
        const vector e2 = view ^ e1;
        std::vector<std::pair<scalar, label>> ang;
        for( const label j : nb[i] )
        {
            const vector d = X[j] - X[i];
            ang.push_back(std::make_pair(std::atan2(d & e2, d & e1), j));
        }
        std::sort(ang.begin(), ang.end());
        for( size_t k = 0; k < ang.size(); ++k ) nb[i][k] = ang[k].second;
    }
    // the faces: each keeps the surface on its left, walking the loop
    // forwards; at a point on a sharp edge it turns in along the edge,
    // at a corner point it leaves by the next edge clockwise
    std::vector<char> usedLoop(n, 0);
    std::set<std::pair<label, label>> usedSharp;
    label nSharpHalf = 0;
    for( label i = 0; i < nNodes; ++i ) if( i >= n || !nb[i].empty() ) nSharpHalf += nb[i].size();
    std::vector<label> newPoints;
    auto trace = [&]() -> bool
    {
        for( label start = 0; start < n; ++start )
        {
            if( usedLoop[start] ) continue;
            std::vector<label> nodes(1, start);
            usedLoop[start] = 1;
            label from = start, cur = (start + 1) % n;
            bool alongLoop = true;
            for( label step = 0; cur != start; ++step )
            {
                if( step > 4*nNodes + 8 ) return false;
                nodes.push_back(cur);
                label next;
                bool nextAlongLoop;
                if( cur < n )
                {
                    if( alongLoop && !nb[cur].empty() ) { next = nb[cur][0]; nextAlongLoop = false; }
                    else
                    {
                        if( usedLoop[cur] ) return false;
                        usedLoop[cur] = 1;
                        next = (cur + 1) % n;
                        nextAlongLoop = true;
                    }
                }
                else
                {
                    const std::vector<label>& r = nb[cur];
                    const size_t k = std::find(r.begin(), r.end(), from) - r.begin();
                    if( k == r.size() ) return false;
                    next = r[(k + r.size() - 1) % r.size()];
                    nextAlongLoop = false;
                }
                if( !nextAlongLoop && !usedSharp.insert(std::make_pair(cur, next)).second ) return false;
                from = cur; cur = next; alongLoop = nextAlongLoop;
            }
            if( nodes.size() < 3 ) return false;
            poly q;
            for( const label i : nodes )
            {
                if( i < n ) { q.push_back(loop[i]); continue; }
                // the surface's corner point: one mesh point, made once
                const label sv = surfPointOfNode[i];
                auto it = pointOfSurfacePoint.find(sv);
                if( it == pointOfSurfacePoint.end() )
                {
                    it = pointOfSurfacePoint.emplace(sv, label(P.size())).first;
                    P.push_back(sp[sv]);
                    newPoints.push_back(sv);
                }
                q.push_back(it->second);
            }
            out.push_back(q);
        }
        return true;
    };
    if( !trace() ) return false;
    if( label(usedSharp.size()) != nSharpHalf )
    {
        // (the points made for this face stay unused)
        out.clear();
        return false;
    }
    // No face passes a point twice. Where the surface's normal at a corner point looks the other way than
    // the cut face (a corner between a wing and a fuselage, where concave and convex edges meet), the walk
    // leaves the corner by the wrong edge each time, comes back to it by every edge and ends as one face
    // through all of them: the faces of the three parts one after the other in one list, the corner in it
    // three times. (CRM-HL: one such face in 51 million, "faces with invalid vertex labels" in the mesh
    // check.) The edges at the corners the other way round then.
    auto twice = [&]() -> bool
    {
        for( const poly& q : out )
        {
            poly srt(q);
            std::sort(srt.begin(), srt.end());
            if( std::adjacent_find(srt.begin(), srt.end()) != srt.end() ) return true;
        }
        return false;
    };
    if( twice() )
    {
        for( label i = n; i < nNodes; ++i ) std::reverse(nb[i].begin(), nb[i].end());
        out.clear();
        std::fill(usedLoop.begin(), usedLoop.end(), 0);
        usedSharp.clear();
        if( !trace() || label(usedSharp.size()) != nSharpHalf || twice() ) { out.clear(); return false; }
    }
    nFeatureVertices += newPoints.size();
    return true;
}

bool cutCellMesher::cutLineData::splitsAt(const poly& loop) const
{
    for( const label p : loop )
        if( (p < label(isJunction.size()) && isJunction[p]) || (!sharpEdgeOfPoint.empty() && sharpEdgeOfPoint.count(p)) ) return true;
    return false;
}

// the cut face (loop) of cell cellI as one face per patch or flat part
std::vector<poly> cutCellMesher::cutLineData::splitJunction(const poly& loop, const label cellI)
{
    std::vector<poly> out;
    if( !sharpEdgeOfPoint.empty() )
    {
        bool any = false;
        for( const label p : loop ) if( sharpEdgeOfPoint.count(p) ) { any = true; break; }
        if( any )
        {
            if( splitAlongSharpEdges(loop, cellI, out) ) { ++nFeatureSplits; return out; }
            ++nFeatureKept;
            out.clear();
            out.push_back(loop);
            return out;
        }
    }
    if( isJunction.empty() ) { out.push_back(loop); return out; }
    std::vector<size_t> js;
    for( size_t i = 0; i < loop.size(); ++i )
        if( loop[i] < label(isJunction.size()) && isJunction[loop[i]] ) js.push_back(i);
    if( js.empty() ) { out.push_back(loop); return out; }
    // three junction points: a corner where three surfaces meet inside
    // the cell (two boundaries of a box-shaped domain and a third, or
    // the layers' outer edge at an edge of the domain). The corner point
    // is where the three meet; the cut face becomes three faces, one per
    // surface, each from one junction point over the corner to the next.
    // (Left whole, the cut face cut the corner off: at an inlet's corner
    // that closed part of the inlet and sent a slow streak down the edge.)
    if( js.size() == 3 )
    {
        label reg[3] = {-1, -1, -1};
        bool okC = true;
        for( label k = 0; k < 3 && okC; ++k )
        {
            // a point of the part from junction k to the next one
            const size_t i0 = js[k], i1 = js[(k + 1) % 3];
            const size_t i = (i0 + 1) % loop.size();
            if( i == i1 ) { okC = false; break; }
            reg[k] = pointRegion(loop[i]);
            if( reg[k] < 0 ) okC = false;
        }
        if( okC && (reg[0] == reg[1] || reg[1] == reg[2] || reg[0] == reg[2]) ) okC = false;
        point x = Zero;
        scalar Lc = 0;
        if( okC )
        {
            for( label k = 0; k < 3; ++k ) x += P[loop[js[k]]]/3.0;
            for( label k = 0; k < 3; ++k ) Lc = max(Lc, mag(P[loop[js[k]]] - P[loop[js[(k + 1) % 3]]]));
            const point x0 = x;
            for( label it = 0; it < 4 && okC; ++it )
            {
                point q[3]; vector nq[3]; scalar dq;
                for( label k = 0; k < 3 && okC; ++k )
                    if( !surface.regionPlane(reg[k], x, q[k], nq[k], dq) ) okC = false;
                if( !okC ) break;
                const scalar det = nq[0] & (nq[1] ^ nq[2]);
                if( mag(det) < 0.17 ) { okC = false; break; }
                x = ((nq[0] & q[0])*(nq[1] ^ nq[2]) + (nq[1] & q[1])*(nq[2] ^ nq[0])
                   + (nq[2] & q[2])*(nq[0] ^ nq[1]))/det;
            }
            if( okC && mag(x - x0) > 1.5*Lc ) okC = false;
        }
        if( okC )
        {
            const label corner = P.size();
            P.push_back(x);
            for( label k = 0; k < 3; ++k )
            {
                poly q;
                for( size_t i = js[k]; ; i = (i + 1) % loop.size() ) { q.push_back(loop[i]); if( i == js[(k + 1) % 3] ) break; }
                q.push_back(corner);
                out.push_back(q);
            }
            ++nJunctionCorners;
            return out;
        }
    }
    if( js.size() != 2 ) { out.push_back(loop); ++nJunctionKept; return out; }
    poly a, b;
    for( size_t i = js[0]; ; i = (i + 1) % loop.size() ) { a.push_back(loop[i]); if( i == js[1] ) break; }
    for( size_t i = js[1]; ; i = (i + 1) % loop.size() ) { b.push_back(loop[i]); if( i == js[0] ) break; }
    if( a.size() < 3 || b.size() < 3 ) { out.push_back(loop); ++nJunctionKept; return out; }
    out.push_back(a);
    out.push_back(b);
    ++nJunctionSplits;
    return out;
}
