/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Clips a polyhedral mesh by a half-space (clipMeshByPlane): how the flat boundaries
    are cut exactly (cutCell/exactFlatBoundaries).

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/

//- Clip a polyhedral mesh by a half-space: what lies on the side
//- n.(x - p0) >= 0 is kept. The plane is cut exactly: the points made lie on
//- it to rounding, the faces that close the cut cells lie in it, and a face
//- the plane crosses keeps its own plane (a wall face cut by the plane ends on
//- a straight edge in the plane: the edge between the wall and the flat
//- boundary is sharp by construction, with no corner face to hand to either).
//- A point closer to the plane than snapTol x its longest edge is put on it
//- (moved within the earlier planes it already lies on).
struct planeClipStats
{
    label cutFaces = 0, removedCells = 0, caps = 0, snapped = 0, unclosed = 0, holes = 0;
};

void clipMeshByPlane
(
    std::vector<point>& P,
    std::vector<poly>& nf, std::vector<label>& nfOwn, std::vector<label>& nfNei,
    std::vector<char>& nfBoundary, label& nCells, std::vector<scalar>& cellRef,
    const point& p0, const vector& n,
    const label planeI, const std::vector<vector>& planeNormals,   // normals of the planes by index
    std::vector<unsigned>& onPlanes,                               // per point: the planes it lies on
    const scalar snapTol,
    planeClipStats& st
)
{
    const label nP0 = P.size();
    const label nF = nf.size();
    onPlanes.resize(nP0, 0u);
    const unsigned bit = 1u << planeI;

    // longest edge at each point; side of each point
    std::vector<scalar> hV(nP0, 0);
    std::vector<char> usedPt(nP0, 0);
    for( label f = 0; f < nF; ++f )
    {
        const poly& pf = nf[f];
        for( size_t i = 0; i < pf.size(); ++i )
        {
            const label a = pf[i], b = pf[(i + 1) % pf.size()];
            const scalar l = mag(P[a] - P[b]);
            hV[a] = max(hV[a], l);
            hV[b] = max(hV[b], l);
            usedPt[a] = 1;
        }
    }
    std::vector<scalar> s(nP0, 0), s0(nP0, 0);
    std::vector<char> snapped(nP0, 0);
    std::vector<point> before;
    std::vector<label> beforeOf(nP0, -1);
    for( label v = 0; v < nP0; ++v )
    {
        if( !usedPt[v] ) continue;
        s[v] = n & (P[v] - p0);
        if( s[v] == 0 ) { onPlanes[v] |= bit; continue; }
        if( mag(s[v]) > snapTol*hV[v] ) continue;
        // onto the plane, staying in the planes the point already lies on
        vector d = n;
        label nOn = 0;
        for( size_t j = 0; j < planeNormals.size(); ++j )
            if( label(j) != planeI && (onPlanes[v] & (1u << j)) ) { d -= (d & planeNormals[j])*planeNormals[j]; ++nOn; }
        const scalar dn = d & n;
        if( nOn > 1 || dn < 0.1 ) continue;        // held by a corner, or the planes nearly coincide
        beforeOf[v] = before.size();
        before.push_back(P[v]);
        s0[v] = s[v];
        P[v] -= (s[v]/dn)*d;
        s[v] = 0;
        snapped[v] = 1;
    }
    // an edge whose two ends were put on the plane and has no length left:
    // the end that was farther from the plane goes back
    for( label f = 0; f < nF; ++f )
    {
        const poly& pf = nf[f];
        for( size_t i = 0; i < pf.size(); ++i )
        {
            const label a = pf[i], b = pf[(i + 1) % pf.size()];
            if( !(snapped[a] || snapped[b]) || s[a] != 0 || s[b] != 0 ) continue;
            if( mag(P[a] - P[b]) > 1e-3*max(hV[a], hV[b]) ) continue;
            const label v = (snapped[a] && (!snapped[b] || mag(s0[a]) >= mag(s0[b]))) ? a : b;
            if( !snapped[v] ) continue;
            P[v] = before[beforeOf[v]];
            s[v] = s0[v];
            snapped[v] = 0;
        }
    }
    for( label v = 0; v < nP0; ++v )
        if( snapped[v] ) { onPlanes[v] |= bit; ++st.snapped; }

    // the point where the plane crosses an edge (shared by all its faces)
    std::unordered_map<unsigned long long, label> cutOf;
    auto cutPoint = [&](const label a, const label b) -> label
    {
        const unsigned long long k = edgeKey(a, b);
        const auto it = cutOf.find(k);
        if( it != cutOf.end() ) return it->second;
        const scalar t = s[a]/(s[a] - s[b]);
        const label id = P.size();
        P.push_back(P[a] + t*(P[b] - P[a]));
        onPlanes.push_back((onPlanes[a] & onPlanes[b]) | bit);
        cutOf.emplace(k, id);
        return id;
    };

    // every face: 0 untouched, 1 clipped, 2 gone, 3 lies in the plane
    std::vector<char> state(nF, 0);
    std::vector<char> alive(nCells, 0), touched(nCells, 0);
    for( label f = 0; f < nF; ++f )
    {
        const poly& pf = nf[f];
        bool pos = false, neg = false;
        for( const label v : pf ) { if( s[v] > 0 ) pos = true; else if( s[v] < 0 ) neg = true; }
        if( pos )
        {
            alive[nfOwn[f]] = 1;
            if( !nfBoundary[f] ) alive[nfNei[f]] = 1;
        }
        if( !neg ) { state[f] = pos ? 0 : 3; continue; }
        touched[nfOwn[f]] = 1;
        if( !nfBoundary[f] ) touched[nfNei[f]] = 1;
        if( !pos ) { state[f] = 2; continue; }
        poly out;
        scalar hMax = 0;
        for( size_t i = 0; i < pf.size(); ++i )
        {
            const label a = pf[i], b = pf[(i + 1) % pf.size()];
            hMax = max(hMax, hV[a]);
            if( s[a] >= 0 ) out.push_back(a);
            if( (s[a] > 0 && s[b] < 0) || (s[a] < 0 && s[b] > 0) ) out.push_back(cutPoint(a, b));
        }
        poly clean;
        for( const label v : out )
            if( clean.empty() || clean.back() != v ) clean.push_back(v);
        while( clean.size() > 1 && clean.front() == clean.back() ) clean.pop_back();
        vector a; point ctr;
        if( clean.size() >= 3 ) polyGeometry(clean, P, a, ctr);
        if( clean.size() < 3 || mag(a) < 1e-10*sqr(hMax) ) { state[f] = 2; continue; }
        nf[f].swap(clean);
        state[f] = 1;
        ++st.cutFaces;
    }

    // close the cut cells: the open edges of a cell lie in the plane and
    // bound its cap(s)
    std::vector<std::vector<std::pair<label, bool>>> cf(nCells);
    for( label f = 0; f < nF; ++f )
    {
        if( state[f] == 2 ) continue;
        if( touched[nfOwn[f]] && alive[nfOwn[f]] ) cf[nfOwn[f]].push_back({f, false});
        if( !nfBoundary[f] && touched[nfNei[f]] && alive[nfNei[f]] ) cf[nfNei[f]].push_back({f, true});
    }
    std::vector<poly> capFaces;
    std::vector<label> capOwn;
    const vector m = -n;                    // caps face out of the kept side
    for( label c = 0; c < nCells; ++c )
    {
        if( !touched[c] || !alive[c] ) continue;
        std::map<std::pair<label, label>, label> dir;
        for( const auto& x : cf[c] )
        {
            const poly& pf = nf[x.first];
            for( size_t i = 0; i < pf.size(); ++i )
            {
                label u = pf[i], v = pf[(i + 1) % pf.size()];
                if( x.second ) std::swap(u, v);
                ++dir[{u, v}];
            }
        }
        // cap edges: the reverse of every edge that has no partner
        std::vector<std::pair<label, label>> ce;
        for( const auto& kv : dir )
        {
            const auto it = dir.find({kv.first.second, kv.first.first});
            const label have = it == dir.end() ? 0 : it->second;
            for( label k = have; k < kv.second; ++k ) ce.push_back({kv.first.second, kv.first.first});
        }
        if( ce.empty() ) continue;
        std::map<label, std::vector<label>> from;
        for( size_t e = 0; e < ce.size(); ++e ) from[ce[e].first].push_back(e);
        std::vector<char> usedE(ce.size(), 0);
        std::vector<poly> loops;
        bool closed = true;
        for( size_t e0 = 0; e0 < ce.size() && closed; ++e0 )
        {
            if( usedE[e0] ) continue;
            poly loop;
            size_t e = e0;
            for( ;; )
            {
                usedE[e] = 1;
                loop.push_back(ce[e].first);
                const label w = ce[e].second;
                if( w == ce[e0].first ) break;
                const auto it = from.find(w);
                label nextE = -1;
                scalar bestTurn = -GREAT;
                if( it != from.end() )
                    for( const label g : it->second )
                    {
                        if( usedE[g] ) continue;
                        // where loops touch at a point: the sharpest turn to
                        // the left keeps each loop simple
                        const vector din = P[w] - P[ce[e].first];
                        const vector dout = P[ce[g].second] - P[w];
                        const scalar turn = std::atan2((din ^ dout) & m, din & dout);
                        if( turn > bestTurn ) { bestTurn = turn; nextE = g; }
                    }
                if( nextE < 0 ) { closed = false; break; }
                e = nextE;
            }
            if( closed ) loops.push_back(loop);
        }
        if( !closed )
        {
            // cannot be closed: the cell goes (counted; its faces to the
            // cells next to it become boundary)
            alive[c] = 0;
            ++st.unclosed;
            continue;
        }
        // a loop that passes a point twice (two caps touching at a point)
        // is two loops; none may keep a repeated point
        std::vector<poly> simple;
        while( !loops.empty() )
        {
            poly loop = loops.back();
            loops.pop_back();
            bool split = false;
            std::map<label, size_t> at;
            for( size_t i = 0; i < loop.size() && !split; ++i )
            {
                const auto it = at.find(loop[i]);
                if( it == at.end() ) { at[loop[i]] = i; continue; }
                loops.push_back(poly(loop.begin() + it->second, loop.begin() + i));
                poly rest(loop.begin(), loop.begin() + it->second);
                rest.insert(rest.end(), loop.begin() + i, loop.end());
                loops.push_back(rest);
                split = true;
            }
            if( !split ) simple.push_back(loop);
        }
        // every cap must have area and face out of the kept side; a cell
        // whose cap has a hole (or folds) cannot be closed with flat faces
        bool good = true;
        scalar hC = 0;
        for( const auto& x : cf[c] ) for( const label v : nf[x.first] ) if( v < nP0 ) hC = max(hC, hV[v]);
        std::vector<poly> caps;
        for( const poly& loop : simple )
        {
            if( loop.size() < 3 ) continue;
            vector a; point ctr;
            polyGeometry(loop, P, a, ctr);
            if( mag(a) < 1e-10*sqr(hC) ) continue;          // a line: the cell closes along it
            if( (a & m) < 0 ) { good = false; ++st.holes; break; }
            caps.push_back(loop);
        }
        if( !good )
        {
            alive[c] = 0;
            ++st.unclosed;
            continue;
        }
        for( const poly& loop : caps )
        {
            capFaces.push_back(loop);
            capOwn.push_back(c);
        }
    }

    // the new mesh
    std::vector<label> remap(nCells, -1);
    label nNew = 0;
    for( label c = 0; c < nCells; ++c ) if( alive[c] ) remap[c] = nNew++;
    st.removedCells += nCells - nNew;
    std::vector<poly> nf2; std::vector<label> o2, n2; std::vector<char> b2;
    nf2.reserve(nF); o2.reserve(nF); n2.reserve(nF); b2.reserve(nF);
    for( label f = 0; f < nF; ++f )
    {
        if( state[f] == 2 ) continue;
        const label a = remap[nfOwn[f]];
        const label b = nfBoundary[f] ? label(-1) : remap[nfNei[f]];
        if( a < 0 && b < 0 ) continue;
        if( a >= 0 && b >= 0 ) { nf2.push_back(nf[f]); o2.push_back(a); n2.push_back(b); b2.push_back(0); }
        else if( a >= 0 ) { nf2.push_back(nf[f]); o2.push_back(a); n2.push_back(-1); b2.push_back(1); }
        else
        {
            poly pf = nf[f];
            std::reverse(pf.begin(), pf.end());
            nf2.push_back(pf); o2.push_back(b); n2.push_back(-1); b2.push_back(1);
        }
    }
    for( size_t i = 0; i < capFaces.size(); ++i )
    {
        const label c = remap[capOwn[i]];
        if( c < 0 ) continue;
        nf2.push_back(capFaces[i]); o2.push_back(c); n2.push_back(-1); b2.push_back(1);
        ++st.caps;
    }
    nf.swap(nf2); nfOwn.swap(o2); nfNei.swap(n2); nfBoundary.swap(b2);
    {
        std::vector<scalar> r2(nNew, 0);
        for( label c = 0; c < nCells; ++c )
            if( remap[c] >= 0 && c < label(cellRef.size()) ) r2[remap[c]] = cellRef[c];
        cellRef.swap(r2);
    }
    nCells = nNew;
}
