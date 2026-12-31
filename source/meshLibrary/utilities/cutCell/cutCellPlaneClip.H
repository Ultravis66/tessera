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
    const int nThr = listThreads(nF);
    const unsigned bit = 1u << planeI;

    sectionTimer sub_;
    sub_.next("  plane: lengths, snap");
    // longest edge at each point; side of each point
    // (the faces in parallel: the longest edge is a maximum, the same in
    // any order; kept as the bits of the length, which for a length, never
    // negative, order as the lengths do, so a compare-and-swap keeps it)
    static_assert(sizeof(scalar) == sizeof(unsigned long long), "scalar: 8 bytes");
    rawList<scalar> hV(nP0);
    rawList<char> usedPt;
    fillList(usedPt, nP0, char(0));
    {
        rawList<unsigned long long> hBits;
        fillList(hBits, nP0, 0ULL);                          // (the bits of 0.0)
        auto raise = [&](const label v, const scalar l)
        {
            unsigned long long nb;
            std::memcpy(&nb, &l, sizeof(nb));
            unsigned long long cur = __atomic_load_n(&hBits[v], __ATOMIC_RELAXED);
            while( nb > cur && !__atomic_compare_exchange_n(&hBits[v], &cur, nb, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
        };
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(dynamic, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            const poly& pf = nf[f];
            for( size_t i = 0; i < pf.size(); ++i )
            {
                const label a = pf[i], b = pf[(i + 1) % pf.size()];
                const scalar l = mag(P[a] - P[b]);
                raise(a, l);
                raise(b, l);
                __atomic_store_n(&usedPt[a], char(1), __ATOMIC_RELAXED);
            }
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static)
        # endif
        for( label v = 0; v < nP0; ++v ) std::memcpy(&hV[v], &hBits[v], sizeof(scalar));
    }
    rawList<scalar> s;
    fillList(s, nP0, scalar(0));
    rawList<char> snapped;
    fillList(snapped, nP0, char(0));
    // the points put onto the plane, by label: where each was, and its distance from the plane
    struct movedPoint { point x; scalar s; };
    std::unordered_map<label, movedPoint> before;
    // (the side of every point in parallel; the few near the plane are then
    // put onto it in their order, as before)
    std::vector<label> nearPlane;
    gatherInOrder<label>(nP0, nearPlane, [&](const label v, std::vector<label>& mine)
    {
        if( !usedPt[v] ) return;
        s[v] = n & (P[v] - p0);
        if( s[v] == 0 ) { onPlanes[v] |= bit; return; }
        if( mag(s[v]) > snapTol*hV[v] ) return;
        mine.push_back(v);
    });
    label nSnapped = 0;
    for( const label v : nearPlane )
    {
        // onto the plane, staying in the planes the point already lies on
        vector d = n;
        label nOn = 0;
        for( size_t j = 0; j < planeNormals.size(); ++j )
            if( label(j) != planeI && (onPlanes[v] & (1u << j)) ) { d -= (d & planeNormals[j])*planeNormals[j]; ++nOn; }
        const scalar dn = d & n;
        if( nOn > 1 || dn < 0.1 ) continue;        // held by a corner, or the planes nearly coincide
        before[v] = movedPoint{P[v], s[v]};
        P[v] -= (s[v]/dn)*d;
        s[v] = 0;
        snapped[v] = 1;
        ++nSnapped;
    }
    // an edge whose two ends were put on the plane and has no length left:
    // the end that was farther from the plane goes back
    // (nothing to look for where no point was put onto the plane; the faces with such an edge are
    // found in parallel: a point that goes back is off the plane again, which only takes edges away)
    auto noLength = [&](const label a, const label b)
    {
        return (snapped[a] || snapped[b]) && s[a] == 0 && s[b] == 0 && !(mag(P[a] - P[b]) > 1e-3*max(hV[a], hV[b]));
    };
    std::vector<label> shortEdged;
    if( nSnapped )
        gatherInOrder<label>(nF, shortEdged, [&](const label f, std::vector<label>& mine)
        {
            const poly& pf = nf[f];
            for( size_t i = 0; i < pf.size(); ++i )
                if( noLength(pf[i], pf[(i + 1) % pf.size()]) ) { mine.push_back(f); return; }
        });
    for( const label f : shortEdged )
    {
        const poly& pf = nf[f];
        for( size_t i = 0; i < pf.size(); ++i )
        {
            const label a = pf[i], b = pf[(i + 1) % pf.size()];
            if( !noLength(a, b) ) continue;
            const label v = (snapped[a] && (!snapped[b] || mag(before.at(a).s) >= mag(before.at(b).s))) ? a : b;
            P[v] = before.at(v).x;
            s[v] = before.at(v).s;
            snapped[v] = 0;
        }
    }
    for( const label v : nearPlane )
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

    sub_.next("  plane: faces");
    // every face: 0 untouched, 1 clipped, 2 gone, 3 lies in the plane
    rawList<char> state(nF), alive, touched;
    fillList(alive, nCells, char(0));
    fillList(touched, nCells, char(0));
    // (which sides of the plane each face reaches: in parallel; those that the plane crosses are
    // then divided in their order, which makes the new points)
    auto mark = [](char& c) { if( !__atomic_load_n(&c, __ATOMIC_RELAXED) ) __atomic_store_n(&c, char(1), __ATOMIC_RELAXED); };
    std::vector<label> crossed;
    gatherInOrder<label>(nF, crossed, [&](const label f, std::vector<label>& mine)
    {
        bool pos = false, neg = false;
        for( const label v : nf[f] ) { if( s[v] > 0 ) pos = true; else if( s[v] < 0 ) neg = true; }
        for( const label c : {nfOwn[f], nfBoundary[f] ? label(-1) : nfNei[f]} )
        {
            if( c < 0 ) continue;
            if( pos ) mark(alive[c]);
            if( neg ) mark(touched[c]);
        }
        state[f] = neg ? 2 : pos ? 0 : 3;
        if( pos && neg ) mine.push_back(f);
    });
    for( const label f : crossed )
    {
        const poly& pf = nf[f];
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

    sub_.next("  plane: caps");
    // close the cut cells: the open edges of a cell lie in the plane and
    // bound its cap(s)
    std::vector<label> cutCells;
    gatherInOrder<label>(nCells, cutCells, [&](const label c, std::vector<label>& mine) { if( touched[c] && alive[c] ) mine.push_back(c); });
    const label nCutCells = cutCells.size();
    rawList<label> cutCellAt;                               // per cell: its place in cutCells
    fillList(cutCellAt, nCells, label(-1));
    for( label k = 0; k < nCutCells; ++k ) cutCellAt[cutCells[k]] = k;
    typedef std::pair<label, bool> cellFaceSide;
    flatLists<cellFaceSide> cf;                             // the faces of each of them (and whether it is the neighbour)
    cf.make
    (
        nCutCells, nF,
        [&](const label f, const auto& put)
        {
            if( state[f] == 2 ) return;
            const label k = cutCellAt[nfOwn[f]], k2 = nfBoundary[f] ? label(-1) : cutCellAt[nfNei[f]];
            if( k >= 0 ) put(k, cellFaceSide(f, false));
            if( k2 >= 0 ) put(k2, cellFaceSide(f, true));
        },
        [](const cellFaceSide& x, const cellFaceSide& y) { return x.first < y.first; }
    );
    const vector m = -n;                    // caps face out of the kept side
    // (each cell by itself, in parallel, its caps kept apart until all are done)
    std::vector<std::vector<poly>> capsOf(nCutCells);
    label nUnclosed = 0, nHoles = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nCutCells < 1000 ? 1 : nThr) schedule(dynamic, 64) reduction(+ : nUnclosed, nHoles)
    # endif
    for( label k = 0; k < nCutCells; ++k )
    {
        const label c = cutCells[k];
        const auto facesOfCell = cf[k];
        std::map<std::pair<label, label>, label> dir;
        for( const auto& x : facesOfCell )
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
            ++nUnclosed;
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
        for( const auto& x : facesOfCell ) for( const label v : nf[x.first] ) if( v < nP0 ) hC = max(hC, hV[v]);
        std::vector<poly> caps;
        for( const poly& loop : simple )
        {
            if( loop.size() < 3 ) continue;
            vector a; point ctr;
            polyGeometry(loop, P, a, ctr);
            if( mag(a) < 1e-10*sqr(hC) ) continue;          // a line: the cell closes along it
            if( (a & m) < 0 ) { good = false; ++nHoles; break; }
            caps.push_back(loop);
        }
        if( !good )
        {
            alive[c] = 0;
            ++nUnclosed;
            continue;
        }
        capsOf[k].swap(caps);
    }
    st.unclosed += nUnclosed;
    st.holes += nHoles;

    sub_.next("  plane: new mesh");
    // the new mesh
    rawList<label> remap;
    const label nNew = numberInOrder(remap, nCells, [&](const label c) { return alive[c] != 0; });
    st.removedCells += nCells - nNew;
    facesToCells(nf, nfOwn, nfNei, nfBoundary, remap, [&](const label f) { return state[f] == 2; });
    for( label k = 0; k < nCutCells; ++k )
    {
        const label c = remap[cutCells[k]];
        if( c < 0 ) continue;
        for( poly& loop : capsOf[k] )
        {
            nf.push_back(std::move(loop)); nfOwn.push_back(c); nfNei.push_back(-1); nfBoundary.push_back(1);
            ++st.caps;
        }
    }
    keepNumbered(cellRef, remap, nNew, scalar(0));
    nCells = nNew;
}
