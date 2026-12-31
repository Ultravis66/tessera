/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    cutCellMesher::meshPiece: the cells of a mesh, or of the window it was made on, kept apart from it; and
    the whole mesh put together from the last whole one and the windows made after it.

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/



// ---- Work in pieces at once, with results that do not depend on the number of threads

// fn(k, lo, hi) for the k-th of n pieces of [0, size), in a row
template<class F> static void inPieces(const size_t size, const int n, const F& fn)
{
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(n) schedule(static, 1)
    # endif
    for( int k = 0; k < n; ++k ) fn(k, size*k/n, size*(k + 1)/n);
}


// v[i] += v[i - 1] for each i in turn
static void runningSum(std::vector<label>& v, const int nThr)
{
    const size_t n = v.size();
    if( nThr < 2 || n < (size_t(1) << 18) ) { for( size_t i = 1; i < n; ++i ) v[i] += v[i - 1]; return; }
    std::vector<label> sum(nThr + 1, 0);
    inPieces(n, nThr, [&](const int k, const size_t lo, const size_t hi) { label s = 0; for( size_t i = lo; i < hi; ++i ) s += v[i]; sum[k + 1] = s; });
    for( int k = 0; k < nThr; ++k ) sum[k + 1] += sum[k];
    inPieces(n, nThr, [&](const int k, const size_t lo, const size_t hi) { label s = sum[k]; for( size_t i = lo; i < hi; ++i ) { s += v[i]; v[i] = s; } });
}


// The i < n with keep(i), in their order
template<class Keep> static std::vector<label> whichOf(const size_t n, const int nThr, const Keep& keep)
{
    std::vector<std::vector<label>> got(nThr);
    inPieces(n, nThr, [&](const int k, const size_t lo, const size_t hi) { for( size_t i = lo; i < hi; ++i ) if( keep(label(i)) ) got[k].push_back(i); });
    std::vector<size_t> at(nThr + 1, 0);
    for( int k = 0; k < nThr; ++k ) at[k + 1] = at[k] + got[k].size();
    std::vector<label> out(at[nThr]);
    inPieces(nThr, nThr, [&](const int k, size_t, size_t) { std::copy(got[k].begin(), got[k].end(), out.begin() + at[k]); std::vector<label>().swap(got[k]); });
    return out;
}


// The items in each row, ascending as one loop over the items puts them: each(i, add) calls add(r) for the rows r of item i
template<class Each> static void rowsOf
(
    const label nItems, const label nRows, const int nThr, const Each& each, std::vector<label>& start, std::vector<label>& item
)
{
    start.assign(nRows + 1, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label i = 0; i < nItems; ++i ) each(i, [&](const label r) { __atomic_fetch_add(&start[r + 1], 1, __ATOMIC_RELAXED); });
    runningSum(start, nThr);
    item.resize(start[nRows]);
    {
        std::vector<label> at(start.begin(), start.end() - 1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label i = 0; i < nItems; ++i ) each(i, [&](const label r) { item[__atomic_fetch_add(&at[r], 1, __ATOMIC_RELAXED)] = i; });
    }
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label r = 0; r < nRows; ++r ) if( start[r + 1] - start[r] > 1 ) std::sort(item.begin() + start[r], item.begin() + start[r + 1]);
}


// v sorted as std::sort does it (elements that are equal are alike): cut into ranges of value by a sample, each sorted apart
template<class T> static void sortApart(std::vector<T>& v, const int nThr)
{
    const size_t n = v.size();
    if( nThr < 2 || n < (size_t(1) << 16) ) { std::sort(v.begin(), v.end()); return; }
    const size_t nB = 8*size_t(nThr), nS = 16*nB;
    std::vector<T> cut(nS);
    for( size_t i = 0; i < nS; ++i ) cut[i] = v[(n - 1)*i/(nS - 1)];
    std::sort(cut.begin(), cut.end());
    for( size_t b = 1; b < nB; ++b ) cut[b - 1] = cut[b*nS/nB];
    cut.resize(nB - 1);
    const auto rangeOf = [&](const T& x) { return size_t(std::upper_bound(cut.begin(), cut.end(), x) - cut.begin()); };
    std::vector<size_t> at(nThr*nB, 0), from(nB + 1, 0);
    inPieces(n, nThr, [&](const int k, const size_t lo, const size_t hi) { for( size_t i = lo; i < hi; ++i ) ++at[k*nB + rangeOf(v[i])]; });
    size_t s = 0;
    for( size_t b = 0; b < nB; ++b )
    {
        from[b] = s;
        for( int k = 0; k < nThr; ++k ) { const size_t c = at[k*nB + b]; at[k*nB + b] = s; s += c; }
    }
    from[nB] = s;
    std::vector<T> out(n);
    inPieces(n, nThr, [&](const int k, const size_t lo, const size_t hi) { for( size_t i = lo; i < hi; ++i ) out[at[k*nB + rangeOf(v[i])]++] = v[i]; });
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(dynamic, 1)
    # endif
    for( size_t b = 0; b < nB; ++b ) std::sort(out.begin() + from[b], out.begin() + from[b + 1]);
    v.swap(out);
}


// Faces k < nF one after the other, of points pointOf(k, i), i < sizeOf(k): their start and pts, the points numbered in
// the order one loop over the faces first comes to them; used: those points, in that order. (first: an entry for each
// point, all -1, and left so)
template<class SizeOf, class PointOf> static void numberFirstUse
(
    const label nF, const SizeOf& sizeOf, const PointOf& pointOf, const int nThr,
    std::vector<label>& start, std::vector<label>& pts, std::vector<label>& used, std::vector<label>& first
)
{
    start.assign(nF + 1, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < nF; ++k ) start[k + 1] = sizeOf(k);
    runningSum(start, nThr);
    pts.resize(start[nF]);
    // (the place in the faces where each point first comes)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < nF; ++k )
        for( label i = 0, at = start[k]; at < start[k + 1]; ++i, ++at )
        {
            const label v = pointOf(k, i);
            pts[at] = v;
            label now = __atomic_load_n(&first[v], __ATOMIC_RELAXED);
            while( (now < 0 || now > at) && !__atomic_compare_exchange_n(&first[v], &now, at, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
        }
    std::vector<label> nNew(nThr + 1, 0);
    inPieces(pts.size(), nThr, [&](const int k, const size_t lo, const size_t hi)
    {
        label c = 0;
        for( size_t i = lo; i < hi; ++i ) c += first[pts[i]] == label(i);
        nNew[k + 1] = c;
    });
    for( int k = 0; k < nThr; ++k ) nNew[k + 1] += nNew[k];
    used.resize(nNew[nThr]);
    inPieces(pts.size(), nThr, [&](const int k, const size_t lo, const size_t hi)
    {
        label c = nNew[k];
        for( size_t i = lo; i < hi; ++i ) if( first[pts[i]] == label(i) ) used[c++] = pts[i];
    });
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label j = 0; j < label(used.size()); ++j ) first[used[j]] = j;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label i = 0; i < label(pts.size()); ++i ) pts[i] = first[pts[i]];
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label j = 0; j < label(used.size()); ++j ) first[used[j]] = -1;
}


std::shared_ptr<cutCellMesher::meshPiece> cutCellMesher::takePiece(const polyMeshGen& mesh, const remeshWindow* w)
{
    scopeTimer timer_("window: the mesh kept");
    const int nThr = threadBudget::requested();
    std::shared_ptr<meshPiece> out(new meshPiece);
    meshPiece& q = *out;
    if( w ) q.window = *w;
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const PtrList<boundaryPatch>& bnd = mesh.boundaries();
    const label nF = faces.size(), nInt = mesh.nInternalFaces(), nC = mesh.cells().size();
    forAll(bnd, p) { q.names.append(bnd[p].patchName()); q.types.append(bnd[p].patchType()); }
    std::vector<label> patchOf(nF - nInt, -1);
    forAll(bnd, p)
        for( label f = bnd[p].patchStart(); f < bnd[p].patchStart() + bnd[p].patchSize(); ++f ) patchOf[f - nInt] = p;
    // of a window: the cells with a point where the walls have their layers (the rest is its open rim)
    std::vector<label> cellId(nC, -1), kept;
    if( w )
    {
        std::vector<char> in(points.size(), 0), take(nC, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(dynamic, 4096)
        # endif
        for( label v = 0; v < points.size(); ++v ) in[v] = w->inLayers(points[v]);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            bool any = false;
            forAll(faces[f], i) if( in[faces[f][i]] ) { any = true; break; }
            if( !any ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            take[own[f]] = 1;
            if( f >= nInt ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            take[nei[f]] = 1;
        }
        for( label c = 0; c < nC; ++c ) if( take[c] ) cellId[c] = q.nCells++;
        kept = whichOf(nF, nThr, [&](const label f) { return take[own[f]] || (f < nInt && take[nei[f]]); });
    }
    else
    {
        std::iota(cellId.begin(), cellId.end(), 0);
        q.nCells = nC;
    }
    // the faces with a cell kept, in their order, turned where only the neighbour is: their points by first use
    const label nK = w ? label(kept.size()) : nF;
    const auto faceAt = [&](const label k) { return w ? kept[k] : k; };
    {
        std::vector<label> used, first(points.size(), -1);
        numberFirstUse
        (
            nK, [&](const label k) { return label(faces[faceAt(k)].size()); },
            [&](const label k, const label i)
            {
                const face& g = faces[faceAt(k)];
                return cellId[own[faceAt(k)]] >= 0 ? g[i] : g[g.size() - 1 - i];
            },
            nThr, q.start, q.pts, used, first
        );
        q.P.resize(used.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label j = 0; j < label(used.size()); ++j ) q.P[j] = points[used[j]];
    }
    q.own.resize(nK); q.nei.resize(nK); q.patch.resize(nK);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < nK; ++k )
    {
        const label f = faceAt(k), a = cellId[own[f]], b = f < nInt ? cellId[nei[f]] : label(-1);
        // (patch: -1 inside, -2 a face whose other cell is not kept)
        q.own[k] = a >= 0 ? a : b;
        q.nei[k] = a >= 0 ? b : label(-1);
        q.patch[k] = f >= nInt ? patchOf[f - nInt] : (a >= 0 && b >= 0 ? label(-1) : label(-2));
    }
    return out;
}


// The middle of each cell's box (cfStart, cf: the faces of each cell)
static std::vector<point> boxMiddles
(
    const cutCellMesher::meshPiece& q, const std::vector<label>& cfStart, const std::vector<label>& cf, const int nThr
)
{
    std::vector<point> mid(q.nCells);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label c = 0; c < q.nCells; ++c )
    {
        point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT);
        for( label k = cfStart[c]; k < cfStart[c + 1]; ++k )
            for( label i = q.start[cf[k]]; i < q.start[cf[k] + 1]; ++i )
            {
                lo = min(lo, q.P[q.pts[i]]);
                hi = max(hi, q.P[q.pts[i]]);
            }
        mid[c] = 0.5*(lo + hi);
    }
    return mid;
}


// Volume of the cells with on[c], from their faces. (The share of each triangle apart, all at once; summed in the order
// of one loop over them, so the sum is the same whatever the threads.)
static scalar volumeOf(const cutCellMesher::meshPiece& q, const std::vector<char>& on, const int nThr)
{
    scalar sum = 0;
    if( q.P.empty() ) return sum;
    const point o = q.P[0];
    const auto signOf = [&](const label f) { return int(on[q.own[f]] != 0) - int(q.nei[f] >= 0 && on[q.nei[f]] != 0); };
    const std::vector<label> rim = whichOf(q.own.size(), nThr, [&](const label f) { return signOf(f) != 0; });
    std::vector<label> at(rim.size() + 1, 0);
    for( size_t k = 0; k < rim.size(); ++k ) at[k + 1] = max(q.start[rim[k] + 1] - q.start[rim[k]] - 2, label(0));
    runningSum(at, nThr);
    std::vector<scalar> share(at.back());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 1024)
    # endif
    for( label k = 0; k < label(rim.size()); ++k )
    {
        const label f = rim[k];
        const int sign = signOf(f);
        const point a = q.P[q.pts[q.start[f]]];
        for( label i = q.start[f] + 1, j = at[k]; i + 1 < q.start[f + 1]; ++i, ++j )
            share[j] = sign*((a - o) & ((q.P[q.pts[i]] - o) ^ (q.P[q.pts[i + 1]] - o)))/6;
    }
    for( const scalar x : share ) sum += x;
    return sum;
}


// A face of the window and the face of the piece it is, the same way round or not
struct spliceSeam { label fw, fa; bool sameWay; };

// What putWindowInto found: the cells of the piece that go, those of the window that come in, the faces where they meet
struct spliceResult
{
    std::vector<char> gone, take;
    std::vector<spliceSeam> seam;
    std::vector<label> seamAt, twin;            // (of a face of the piece its place in seam; of a point of the window the one of the piece)
    label nGrown = 0;
    bool none = false;                          // (a window without edges: nothing done)
};


// The cells of the window w take the place of those of a: the ones in the window's core, and as many round
// them as it takes to come to faces both have. Two points are the same where they are nearer to each other
// than a share of the edges there: the smoothing of the layers reaches from the places into all of the window
// and fades, and at the seam still moves points by a thousandth of a cell, near sharp edges by a fourteenth. (So the cells of a that go
// are not told by where they lie - one at the edge of the core could be inside in one piece and outside in the
// other - but by the faces: all that is enclosed by the faces the two have in common.)
static bool putWindowInto(const cutCellMesher::meshPiece& a, const cutCellMesher::meshPiece& w, spliceResult& out)
{
    const int nThr = threadBudget::requested();
    const label nFa = a.own.size(), nFw = w.own.size();
    std::vector<char>& take = out.take;
    std::vector<label>& twin = out.twin;
    out.gone.assign(a.nCells, 0); take.assign(w.nCells, 0); out.seam.clear(); out.seamAt.assign(nFa, -1); out.nGrown = 0;
    // ---- lists: the faces at each point of a, the cells at each point of w, the points of a by place
    std::vector<label> pfStart, pf, wpStart, wpf;
    rowsOf(nFa, label(a.P.size()), nThr, [&](const label f, const auto& add) { for( label i = a.start[f]; i < a.start[f + 1]; ++i ) add(a.pts[i]); }, pfStart, pf);
    rowsOf(nFw, label(w.P.size()), nThr, [&](const label f, const auto& add) { for( label i = w.start[f]; i < w.start[f + 1]; ++i ) add(w.pts[i]); }, wpStart, wpf);
    // (the box of the search from the mean edge: the edges' lengths in pieces, summed in the order of one loop)
    scalar sum = 0; label nEdges = 0;
    {
        std::vector<scalar> l;
        for( label f0 = 0; f0 < nFw; f0 += 1 << 16 )
        {
            const label f1 = min(nFw, f0 + (1 << 16)), i0 = w.start[f0];
            l.resize(w.start[f1] - i0);
            label n = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 1024) reduction(+: n)
            # endif
            for( label f = f0; f < f1; ++f )
            {
                if( w.start[f] < w.start[f + 1] ) l[w.start[f] - i0] = 0;          // (+0 where a face begins: no change)
                for( label i = w.start[f] + 1; i < w.start[f + 1]; ++i ) { l[i - i0] = mag(w.P[w.pts[i]] - w.P[w.pts[i - 1]]); ++n; }
            }
            for( const scalar x : l ) sum += x;
            nEdges += n;
        }
    }
    if( !nEdges ) { out.none = true; return true; }
    const scalar box = max(scalar(0.5)*sum/nEdges, VSMALL);
    const auto keyOf = [](const long long i, const long long j, const long long k) -> unsigned long long
    {
        return (unsigned long long)(i)*73856093ULL ^ (unsigned long long)(j)*19349663000003ULL
             ^ (unsigned long long)(k)*83492791998244353ULL;
    };
    const auto boxOf = [&](const scalar x) { return (long long)(std::floor(x/box)); };
    std::vector<std::pair<unsigned long long, label>> byPlace(a.P.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label v = 0; v < label(a.P.size()); ++v )
        byPlace[v] = {keyOf(boxOf(a.P[v][0]), boxOf(a.P[v][1]), boxOf(a.P[v][2])), v};
    sortApart(byPlace, nThr);
    // (a table from each key to where its points begin in byPlace)
    std::vector<label> groupAt = whichOf(byPlace.size(), nThr, [&](const label k) { return k == 0 || byPlace[k].first != byPlace[k - 1].first; });
    groupAt.push_back(byPlace.size());
    int bits = 1;
    while( (size_t(1) << bits) < 2*groupAt.size() ) ++bits;
    const size_t mask = (size_t(1) << bits) - 1;
    const auto slotOf = [bits](const unsigned long long key) { return size_t((key*0x9e3779b97f4a7c15ULL) >> (64 - bits)); };
    std::vector<unsigned long long> slotKey(mask + 1, 0);
    std::vector<label> slotGroup(mask + 1, -1);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label g = 0; g < label(groupAt.size()) - 1; ++g )
    {
        const unsigned long long key = byPlace[groupAt[g]].first;
        for( size_t s = slotOf(key); ; s = (s + 1) & mask )
        {
            label e = -1;
            if( __atomic_compare_exchange_n(&slotGroup[s], &e, g, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) { slotKey[s] = key; break; }
        }
    }
    const auto groupOf = [&](const unsigned long long key) -> label
    {
        for( size_t s = slotOf(key); ; s = (s + 1) & mask )
        {
            if( slotGroup[s] < 0 ) return -1;
            if( slotKey[s] == key ) return slotGroup[s];
        }
    };

    const label unknown = -2;
    twin.assign(w.P.size(), unknown);           // the point of a that is a point of w, -1: none
    const auto twinAt = [&](const label v) -> label
    {
        label r = -1;
        const point& x = w.P[v];
        // (nearer than a quarter of the shortest edge there: no other point can be meant)
        scalar shortest = GREAT;
        for( label k = wpStart[v]; k < wpStart[v + 1]; ++k )
        {
            const label g = wpf[k], m = w.start[g + 1] - w.start[g];
            const label* p = &w.pts[w.start[g]];
            for( label i = 0; i < m; ++i )
                if( p[i] == v ) shortest = min(shortest, min(mag(w.P[p[(i + 1)%m]] - x), mag(w.P[p[(i + m - 1)%m]] - x)));
        }
        const scalar reach = min(scalar(0.25)*shortest, box);
        scalar best = sqr(reach);
        const long long c[3] = {boxOf(x[0]), boxOf(x[1]), boxOf(x[2])};
        // (the boxes next to this one only where one so near can be in them)
        bool lo[3], hi[3];
        for( int d = 0; d < 3; ++d )
        {
            const scalar t = x[d]/box - scalar(c[d]), q = reach/box*(1 + 1e-6) + 1e-6;
            lo[d] = t <= q; hi[d] = 1 - t <= q;
        }
        for( int i = -1; i < 2; ++i ) for( int j = -1; j < 2; ++j ) for( int k = -1; k < 2; ++k )
        {
            if( (i < 0 && !lo[0]) || (i > 0 && !hi[0]) || (j < 0 && !lo[1]) || (j > 0 && !hi[1]) || (k < 0 && !lo[2]) || (k > 0 && !hi[2]) ) continue;
            const label g = groupOf(keyOf(c[0] + i, c[1] + j, c[2] + k));
            if( g < 0 ) continue;
            for( label it = groupAt[g]; it < groupAt[g + 1]; ++it )
                if( magSqr(a.P[byPlace[it].second] - x) <= best ) { r = byPlace[it].second; best = magSqr(a.P[r] - x); }
        }
        return r;
    };
    const auto twinOf = [&](const label v) -> label
    {
        label& r = twin[v];
        if( r == unknown ) r = twinAt(v);
        return r;
    };
    // (the twins of these points not yet known, all at once)
    const auto twinsOf = [&](std::vector<label>& v)
    {
        size_t n = 0;
        for( const label x : v ) if( twin[x] == unknown ) { twin[x] = -3; v[n++] = x; }        // (-3: each once)
        v.resize(n);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(dynamic, 256)
        # endif
        for( label k = 0; k < label(v.size()); ++k ) twin[v[k]] = twinAt(v[k]);
    };

    // A point without one, next to one that has: the neighbours slide together, and the edge between the two is
    // the same edge in both pieces. (In layers a hundredth as thick as their cells are wide, a slide of a few
    // hundredths of a cell is several layers: from the thicker ones further out, down the column.)
    // Of v from its neighbour u whose twin is b: the nearest point of a next to b by the edge u-v, o (the first of them)
    const auto fromNeighbour = [&](const label v, const label u, const label b, label& o) -> scalar
    {
        const vector e = w.P[v] - w.P[u];
        scalar nearest = GREAT;
        o = -1;
        for( label k = pfStart[b]; k < pfStart[b + 1]; ++k )
        {
            const label g = pf[k], m = a.start[g + 1] - a.start[g];
            const label* p = &a.pts[a.start[g]];
            for( label i = 0; i < m; ++i )
                if( p[i] == b )
                    for( const label x : {p[(i + 1)%m], p[(i + m - 1)%m]} )
                    {
                        const scalar off = mag(a.P[x] - a.P[b] - e);
                        if( off < nearest ) { nearest = off; o = x; }
                    }
        }
        return nearest;
    };
    // Of v from the neighbours to (each in it once or more, in the order of nextTo): the first of the nearest, its
    // offset and place among them, -1: none (it only reads, the twins of the neighbours from twinRead). (A neighbour
    // again offers the same, and only one nearer wins: each once.)
    const auto slideFrom = [&]
    (
        const label v, const label* to, const label n, const auto& twinRead, std::vector<label>& us, scalar& bestOff, label& pos
    ) -> label
    {
        scalar shortest = GREAT;
        us.clear();
        for( label i = 0; i < n; ++i )
        {
            shortest = min(shortest, mag(w.P[to[i]] - w.P[v]));
            if( std::find(us.begin(), us.end(), to[i]) == us.end() ) us.push_back(to[i]);
        }
        label best = -1;
        bestOff = 0.3*shortest; pos = -1;
        for( label j = 0; j < label(us.size()); ++j )
        {
            const label b = twinRead(us[j]);
            if( b < 0 ) continue;
            label o;
            const scalar off = fromNeighbour(v, us[j], b, o);
            if( off < bestOff ) { bestOff = off; best = o; pos = j; }
        }
        return best;
    };

    // ---- the cells taken from w, until all the faces round them are faces of a
    std::vector<label> wcStart, wcf;
    rowsOf(nFw, w.nCells, nThr, [&](const label f, const auto& add) { add(w.own[f]); if( w.nei[f] >= 0 ) add(w.nei[f]); }, wcStart, wcf);
    std::vector<char> heart(w.nCells, 0), out_(w.nCells, 0);
    {
        const std::vector<point> middle = boxMiddles(w, wcStart, wcf, nThr);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(dynamic, 4096)
        # endif
        for( label c = 0; c < w.nCells; ++c )
        {
            take[c] = w.window.inCore(middle[c]);
            heart[c] = take[c] && w.window.inHeart(middle[c]);
        }
        // (the cells at the rim of the piece cannot come in)
        for( label f = 0; f < nFw; ++f ) if( w.patch[f] == -2 ) { out_[w.own[f]] = 1; take[w.own[f]] = 0; }
    }
    // Points without a twin: from the nearest that have one, down or along the columns
    const auto nextTo = [&](const label v, std::vector<label>& to)
    {
        to.clear();
        for( label k = wpStart[v]; k < wpStart[v + 1]; ++k )
        {
            const label g = wpf[k], m = w.start[g + 1] - w.start[g];
            const label* p = &w.pts[w.start[g]];
            for( label i = 0; i < m; ++i ) if( p[i] == v ) { to.push_back(p[(i + 1)%m]); to.push_back(p[(i + m - 1)%m]); }
        }
    };
    // (of each point of w, in one place as they are read together: when it was last tried in todo, when a neighbour
    // last got a twin there (one tried since is not tried again, it would find none), its place among those asked
    // at once, seen in the rings, got a twin in todo (then when it was tried). Kept between the calls, reset where
    // used)
    struct pointMark { label tried = -1, met = -1, asked = -1; char seen = 0, got = 0; };
    std::vector<pointMark> mark;
    std::vector<label> touched;
    const auto findTwins = [&](const std::vector<label>& faces)
    {
        if( mark.empty() ) mark.assign(w.P.size(), pointMark());
        std::vector<label> to, front, todo, all;
        for( const label f : faces ) all.insert(all.end(), w.pts.begin() + w.start[f], w.pts.begin() + w.start[f + 1]);
        twinsOf(all);
        const auto see = [&](const label v) { if( mark[v].seen ) return false; mark[v].seen = 1; touched.push_back(v); return true; };
        for( const label f : faces )
            for( label i = w.start[f]; i < w.start[f + 1]; ++i )
                if( twinOf(w.pts[i]) < 0 && see(w.pts[i]) ) front.push_back(w.pts[i]);
        for( label ring = 0; ring < 30 && front.size(); ++ring )
        {
            // (the points next to each of the front, in pieces; their twins)
            const int nP = front.size() < 2048 ? 1 : nThr;
            std::vector<std::vector<label>> nbOf(nP), nbSize(nP);
            inPieces(front.size(), nP, [&](const int p, const size_t lo, const size_t hi)
            {
                std::vector<label> x;
                for( size_t j = lo; j < hi; ++j ) { nextTo(front[j], x); nbSize[p].push_back(x.size()); nbOf[p].insert(nbOf[p].end(), x.begin(), x.end()); }
            });
            all.clear();
            for( const auto& x : nbOf ) all.insert(all.end(), x.begin(), x.end());
            twinsOf(all);
            std::vector<label> further;
            for( int p = 0, j = 0; p < nP; ++p )
                for( size_t k = 0, at = 0; k < nbSize[p].size(); at += nbSize[p][k++], ++j )
                {
                    const label v = front[j], *o = nbOf[p].data() + at, n = nbSize[p][k];
                    bool known = false;
                    for( label i = 0; i < n; ++i ) if( twin[o[i]] >= 0 ) known = true;
                    if( known ) todo.push_back(v);
                    for( label i = 0; i < n; ++i ) if( twin[o[i]] < 0 && see(o[i]) ) further.push_back(o[i]);
                }
            front.swap(further);
        }
        // (one after the other, in the order of the list. What each finds is found for a stretch of it at once, from
        // the twins as they are at its start; where a neighbour got one since, only that neighbour is looked at again)
        std::vector<label> asked, nbLen, specPos, specBest, us;
        std::vector<const label*> nbAt;
        std::vector<scalar> specOff;
        for( size_t i = 0; i < todo.size(); )
        {
            const size_t from = i, end = todo.size();
            {
                // (those of the stretch without a twin, each once: taken by the piece that comes to it first)
                const int nQ = end - from < 65536 ? 1 : nThr;
                std::vector<std::vector<label>> got(nQ);
                inPieces(end - from, nQ, [&](const int p, const size_t lo, const size_t hi)
                {
                    for( size_t k = from + lo; k < from + hi; ++k )
                    {
                        const label v = todo[k];
                        label e = -1;
                        if( twin[v] == -1 && __atomic_compare_exchange_n(&mark[v].asked, &e, -2, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) got[p].push_back(v);
                    }
                });
                asked.clear();
                for( const auto& x : got ) asked.insert(asked.end(), x.begin(), x.end());
            }
            const label nA = asked.size();
            const int nP = nA < 256 ? 1 : nThr;
            specOff.resize(nA); specPos.resize(nA); specBest.resize(nA); nbAt.resize(nA); nbLen.resize(nA);
            std::vector<std::vector<label>> pNb(nP), pUnknown(nP);
            inPieces(nA, nP, [&](const int p, const size_t lo, const size_t hi)
            {
                std::vector<label> x, y;
                const auto twinRead = [&](const label u)
                {
                    if( twin[u] != unknown ) return twin[u];
                    pUnknown[p].push_back(u);
                    return twinAt(u);
                };
                for( size_t k = lo; k < hi; ++k )
                {
                    mark[asked[k]].asked = k;
                    nextTo(asked[k], x);
                    nbLen[k] = pNb[p].size(); pNb[p].insert(pNb[p].end(), x.begin(), x.end());
                    specBest[k] = slideFrom(asked[k], x.data(), x.size(), twinRead, y, specOff[k], specPos[k]);
                }
                // (where the neighbours of each are: their list is whole now)
                for( size_t k = lo; k < hi; ++k ) nbAt[k] = pNb[p].data() + nbLen[k];
                for( size_t k = lo; k < hi; ++k ) nbLen[k] = (k + 1 < hi ? nbAt[k + 1] : pNb[p].data() + pNb[p].size()) - nbAt[k];
            });
            all.clear();
            for( const auto& x : pUnknown ) all.insert(all.end(), x.begin(), x.end());
            twinsOf(all);
            for( ; i < end; ++i )
            {
                // (what the next ones read, on its way: the list jumps about in memory)
                if( i + 16 < end ) __builtin_prefetch(&mark[todo[i + 16]]);
                const label v = todo[i];
                // (all in the list were without a twin when they came into it)
                if( mark[v].got || (mark[v].tried >= 0 && mark[v].met < mark[v].tried) ) continue;
                if( mark[v].tried < 0 ) touched.push_back(v);
                mark[v].tried = i;
                const label k = mark[v].asked;
                const label* x = k >= 0 ? nbAt[k] : nullptr;
                label n = k >= 0 ? nbLen[k] : 0, best;
                if( k < 0 )
                {
                    nextTo(v, to);
                    x = to.data(); n = to.size();
                    scalar off; label pos;
                    best = slideFrom(v, x, n, twinOf, us, off, pos);
                }
                else
                {
                    best = specBest[k];
                    if( mark[v].met >= label(from) )
                    {
                        // (with the neighbours that got one since)
                        scalar bestOff = specOff[k];
                        label pos = specPos[k];
                        us.clear();
                        for( label j = 0; j < n; ++j ) if( std::find(us.begin(), us.end(), x[j]) == us.end() ) us.push_back(x[j]);
                        for( label j = 0; j < label(us.size()); ++j )
                        {
                            if( !mark[us[j]].got || mark[us[j]].tried < label(from) ) continue;
                            label o;
                            const scalar off = fromNeighbour(v, us[j], twin[us[j]], o);
                            if( off < bestOff || (off == bestOff && pos >= 0 && j < pos) ) { bestOff = off; best = o; pos = j; }
                        }
                    }
                }
                if( best < 0 ) continue;
                twin[v] = best;
                mark[v].got = 1;
                for( label j = 0; j < n; ++j )
                {
                    const label o = x[j];
                    if( mark[o].met < 0 ) touched.push_back(o);
                    mark[o].met = i;
                    if( twinOf(o) < 0 ) todo.push_back(o);
                }
            }
            for( const label v : asked ) mark[v].asked = -1;
        }
        for( const label v : touched ) mark[v] = pointMark();
        touched.clear();
    };
    // The face of a that is face f of w, -1: none. (The twins of its points are known: it reads them only, and may run
    // in threads.)
    std::vector<char> notMet(nFw, 0);                       // (faces taken for unlike although a has them, see below)
    label nNotMet = 0;
    const auto faceOf = [&](const label f, bool& sameWay) -> label
    {
        if( notMet[f] ) return -1;
        const label n = w.start[f + 1] - w.start[f];
        const label* q = &w.pts[w.start[f]];
        for( label i = 0; i < n; ++i ) if( twin[q[i]] < 0 ) return -1;
        const label first = twin[q[0]];
        for( label k = pfStart[first]; k < pfStart[first + 1]; ++k )
        {
            const label g = pf[k];
            if( a.patch[g] != -1 || a.start[g + 1] - a.start[g] != n ) continue;
            const label* p = &a.pts[a.start[g]];
            label at = 0;
            while( at < n && p[at] != first ) ++at;
            bool fwd = true, bwd = true;
            for( label i = 0; i < n && (fwd || bwd); ++i )
            {
                if( p[(at + i)%n] != twin[q[i]] ) fwd = false;
                if( p[(at + n - i)%n] != twin[q[i]] ) bwd = false;
            }
            if( fwd || bwd ) { sameWay = fwd; return g; }
        }
        return -1;
    };

    std::vector<spliceSeam>& seam = out.seam;
    label nGrown = 0;
    for( label round = 0; ; ++round )
    {
        seam.clear();
        std::vector<label> faces = whichOf(nFw, nThr, [&](const label f) { return w.patch[f] == -1 && bool(take[w.own[f]]) != bool(take[w.nei[f]]); });
        std::vector<label> single;
        findTwins(faces);
        {
            std::vector<label> g(faces.size());
            std::vector<char> way(faces.size(), 1);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 1024)
            # endif
            for( label k = 0; k < label(faces.size()); ++k ) { bool sameWay = true; g[k] = faceOf(faces[k], sameWay); way[k] = sameWay; }
            for( size_t k = 0; k < faces.size(); ++k )
                if( g[k] >= 0 ) seam.push_back(spliceSeam{faces[k], g[k], way[k] != 0}); else single.push_back(faces[k]);
        }
        // (the seam ends at the walls: an edge of it that only one of its faces has must lie on the boundary of
        // a too. It does not where one of the two lacks a cell at the wall, and what lies behind is not enclosed)
        {
            // (the edges with the seam's face they are in, -1: in a face without a partner; sorted, those once in the seam alone)
            const auto edgeId = [](label p, label q) { if( p > q ) std::swap(p, q); return (unsigned long long)(p) << 32 | (unsigned int)(q); };
            std::vector<std::pair<unsigned long long, label>> e;
            for( size_t s = 0; s < seam.size(); ++s )
            {
                const label f = seam[s].fw, n = w.start[f + 1] - w.start[f];
                for( label i = 0; i < n; ++i ) e.push_back({edgeId(w.pts[w.start[f] + i], w.pts[w.start[f] + (i + 1)%n]), label(s)});
            }
            for( const label f : single )
            {
                const label n = w.start[f + 1] - w.start[f];
                for( label i = 0; i < n; ++i ) e.push_back({edgeId(w.pts[w.start[f] + i], w.pts[w.start[f] + (i + 1)%n]), label(-1)});
            }
            sortApart(e, nThr);
            const std::vector<label> once = whichOf(e.size(), nThr, [&](const label k)
            {
                return e[k].second >= 0 && (k == 0 || e[k - 1].first != e[k].first)
                    && (k + 1 == label(e.size()) || e[k + 1].first != e[k].first);
            });
            std::vector<char> open(seam.size(), 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 1024)
            # endif
            for( label k = 0; k < label(once.size()); ++k )
            {
                const auto& x = e[once[k]];
                const label p = twin[label(x.first >> 32)], q = twin[label(x.first & 0xffffffffULL)];
                bool wall = false;
                for( label j = pfStart[p]; j < pfStart[p + 1] && !wall; ++j )
                {
                    const label g = pf[j], n = a.start[g + 1] - a.start[g];
                    if( a.patch[g] < 0 ) continue;
                    const label* y = &a.pts[a.start[g]];
                    for( label i = 0; i < n && !wall; ++i ) wall = y[i] == p && (y[(i + 1)%n] == q || y[(i + n - 1)%n] == q);
                }
                if( !wall ) __atomic_store_n(&open[x.second], char(1), __ATOMIC_RELAXED);
            }
            if( std::find(open.begin(), open.end(), char(1)) != open.end() )
            {
                std::vector<spliceSeam> still;
                for( size_t s = 0; s < seam.size(); ++s )
                    if( open[s] ) { notMet[seam[s].fw] = 1; ++nNotMet; single.push_back(seam[s].fw); } else still.push_back(seam[s]);
                seam.swap(still);
            }
        }
        if( single.empty() ) break;
        nGrown += single.size();
        // The cells on the two sides of a face without a partner, and those beyond the next such faces of
        // theirs: each clump of them comes in or stays out as a whole. In with what the place itself changes,
        // out with the rim, else by where most of it was.
        std::unordered_map<label, label> up;
        const auto top = [&](label c) { while( up[c] != c ) c = up[c] = up[up[c]]; return c; };
        std::vector<label> front;
        const auto together = [&](const label c, const label o)
        {
            for( const label x : {c, o} ) if( up.emplace(x, x).second && !heart[x] && !out_[x] ) front.push_back(x);
            const label x = top(c), y = top(o);
            if( x != y ) up[max(x, y)] = min(x, y);
        };
        for( const label f : single ) together(w.own[f], w.nei[f]);
        std::unordered_set<label> asked(single.begin(), single.end());
        while( front.size() )
        {
            faces.clear();
            for( const label c : front )
                for( label k = wcStart[c]; k < wcStart[c + 1]; ++k )
                    if( w.patch[wcf[k]] == -1 && asked.insert(wcf[k]).second ) faces.push_back(wcf[k]);
            front.clear();
            findTwins(faces);
            bool sameWay;
            for( const label f : faces ) if( faceOf(f, sameWay) < 0 ) together(w.own[f], w.nei[f]);
        }
        struct clump { label in = 0, all = 0; bool heart = false, rim = false; };
        std::map<label, clump> clumps;
        for( const auto& x : up )
        {
            clump& q = clumps[top(x.first)];
            ++q.all; q.in += take[x.first] != 0;
            q.heart = q.heart || heart[x.first]; q.rim = q.rim || out_[x.first];
        }
        label nStuck = 0, most = 0;
        for( const auto& q : clumps ) { if( q.second.heart && q.second.rim ) ++nStuck; most = max(most, q.second.all); }
        if( nStuck || round > 30 )
        {
            Info<< "Remesh window: the window and the mesh round it do not meet at " << label(single.size())
                << " faces (the first at " << w.P[w.pts[w.start[single[0]]]] << ")" << endl;
            return false;
        }
        for( const auto& x : up )
        {
            const clump& q = clumps[top(x.first)];
            take[x.first] = q.heart || (!q.rim && 2*q.in >= q.all);
        }
    }
    out.nGrown = nGrown;
    // (the lists of the search are done with)
    for( std::vector<label>* x : {&pfStart, &pf, &wpStart, &wpf, &wcStart, &wcf, &groupAt, &slotGroup} ) std::vector<label>().swap(*x);
    std::vector<unsigned long long>().swap(slotKey);
    std::vector<std::pair<unsigned long long, label>>().swap(byPlace);

    // ---- the cells of a that go: from the inner side of those faces as far as one gets without crossing them
    std::vector<label> cfStart, cf;
    rowsOf(nFa, a.nCells, nThr, [&](const label f, const auto& add) { add(a.own[f]); if( a.nei[f] >= 0 ) add(a.nei[f]); }, cfStart, cf);
    std::vector<label>& seamAt = out.seamAt;
    std::vector<char>& gone = out.gone;
    std::vector<label> front;
    for( size_t s = 0; s < seam.size(); ++s )
    {
        const spliceSeam& x = seam[s];
        if( seamAt[x.fa] >= 0 ) return false;
        seamAt[x.fa] = s;
        const label inner = bool(take[w.own[x.fw]]) == x.sameWay ? a.own[x.fa] : a.nei[x.fa];
        if( !gone[inner] ) { gone[inner] = 1; front.push_back(inner); }
    }
    // (front by front, each in pieces: the cells reached are the same in any order)
    bool open = false;
    while( front.size() && !open )
    {
        const int nP = front.size() < 4096 ? 1 : nThr;
        std::vector<std::vector<label>> next(nP);
        inPieces(front.size(), nP, [&](const int p, const size_t lo, const size_t hi)
        {
            for( size_t j = lo; j < hi; ++j )
            {
                const label c = front[j];
                for( label k = cfStart[c]; k < cfStart[c + 1]; ++k )
                {
                    const label f = cf[k];
                    if( a.patch[f] >= 0 || seamAt[f] >= 0 ) continue;
                    const label o = a.own[f] == c ? a.nei[f] : a.own[f];
                    if( o < 0 ) { __atomic_store_n(&open, true, __ATOMIC_RELAXED); continue; }
                    if( !__atomic_load_n(&gone[o], __ATOMIC_RELAXED) && !__atomic_exchange_n(&gone[o], char(1), __ATOMIC_RELAXED) ) next[p].push_back(o);
                }
            }
        });
        front.clear();
        for( const auto& x : next ) front.insert(front.end(), x.begin(), x.end());
    }
    if( open ) { Info<< "Remesh window: the faces the window and the mesh have in common do not enclose it" << endl; return false; }
    std::vector<label>().swap(cfStart); std::vector<label>().swap(cf);
    for( const spliceSeam& x : seam )
        if( gone[a.own[x.fa]] == gone[a.nei[x.fa]] )
        {
            Info<< "Remesh window: the faces the window and the mesh have in common do not enclose it" << endl;
            return false;
        }
    {
        // (two points of the window must not have come to be one)
        std::vector<std::pair<label, label>> back;
        for( const spliceSeam& x : seam )
            for( label i = w.start[x.fw]; i < w.start[x.fw + 1]; ++i ) back.push_back({twin[w.pts[i]], w.pts[i]});
        sortApart(back, nThr);
        back.erase(std::unique(back.begin(), back.end()), back.end());
        for( size_t k = 1; k < back.size(); ++k )
            if( back[k].first == back[k - 1].first )
            {
                Info<< "Remesh window: two points of the window lie at one of the mesh round it" << endl;
                return false;
            }
    }
    const scalar vOut = volumeOf(a, gone, nThr), vIn = volumeOf(w, take, nThr);
    if( mag(vOut - vIn) > 0.02*max(mag(vOut), mag(vIn)) )
    {
        Info<< "Remesh window: the cells of the window fill " << vIn << " m3, those in their place " << vOut << endl;
        return false;
    }
    return true;
}


// The lists of the whole mesh while the windows are put in: those of b, and after them the faces and points added,
// in lists of their own (so that b's, most of the memory, are never copied to grow). Face f >= nF0 is face f - nF0
// of these, point v >= nP0 point v - nP0.
struct wholeLists
{
    cutCellMesher::meshPiece& b;
    const label nF0, nP0;
    std::vector<label> start, pts, own, nei, patch;
    std::vector<point> P;
    explicit wholeLists(cutCellMesher::meshPiece& whole)
    : b(whole), nF0(whole.own.size()), nP0(whole.P.size()), start(1, 0) {}
    label nFaces() const { return nF0 + label(own.size()); }
    label nPoints() const { return nP0 + label(P.size()); }
    label size(const label f) const { return f < nF0 ? b.start[f + 1] - b.start[f] : start[f - nF0 + 1] - start[f - nF0]; }
    const label* pointsOf(const label f) const { return f < nF0 ? b.pts.data() + b.start[f] : pts.data() + start[f - nF0]; }
    label* pointsOf(const label f) { return f < nF0 ? b.pts.data() + b.start[f] : pts.data() + start[f - nF0]; }
    label ownOf(const label f) const { return f < nF0 ? b.own[f] : own[f - nF0]; }
    label neiOf(const label f) const { return f < nF0 ? b.nei[f] : nei[f - nF0]; }
    label& ownOf(const label f) { return f < nF0 ? b.own[f] : own[f - nF0]; }
    label& neiOf(const label f) { return f < nF0 ? b.nei[f] : nei[f - nF0]; }
    label patchOf(const label f) const { return f < nF0 ? b.patch[f] : patch[f - nF0]; }
    const point& pointAt(const label v) const { return v < nP0 ? b.P[v] : P[v - nP0]; }
};




bool cutCellMesher::splicePieces
(
    polyMeshGen& mesh, meshPiece& b, const std::vector<std::shared_ptr<meshPiece>>& windows
)
{
    scopeTimer timer_("window: the whole mesh put together");
    if( windows.empty() ) return false;
    sectionTimer sub_;
    const int nThr = threadBudget::requested();
    // Window after window, in the lists of the whole mesh: the cells round one are copied into a piece of their own,
    // the window is put into it, and the lists of the whole are changed in place: the cells of the piece that stay
    // and those of the window that come in get new numbers after the others, the faces of the piece are changed
    // where they are, the window's added. Cells and faces that are gone stay in the lists, without a cell (own -1),
    // to the end.
    // The faces keep the order the piece used to give them when it was copied back (the mesh written depends on
    // it): those round a window behind all others, in their order, then the window's. order[k]: the face k-th in
    // it (-1: none any more), at[f]: the place of face f in it.
    wholeLists L(b);
    label nCells = b.nCells;
    std::vector<char> gone(nCells, 0);
    std::vector<label> order, at, first, idNear, nFrom;
    std::vector<char> in, near;                 // (kept from window to window: reset only where set)
    {
        // (room for all the windows could add: only what is used is memory)
        size_t nF = 0, nPts = 0, nP = 0;
        for( const auto& w : windows ) { nF += w->own.size(); nPts += w->pts.size(); nP += w->P.size(); }
        L.start.reserve(nF + 1); L.pts.reserve(nPts); L.own.reserve(nF); L.nei.reserve(nF); L.patch.reserve(nF); L.P.reserve(nP);
        size_t nC = 0;
        for( const auto& w : windows ) nC += w->nCells;
        order.reserve(L.nF0 + 3*nF); at.reserve(L.nF0 + nF); first.reserve(L.nP0 + nP); in.reserve(L.nP0 + nP);
        gone.reserve(nCells + 3*nC); near.reserve(nCells + 3*nC); idNear.reserve(nCells + 3*nC);
        order.resize(L.nF0); at.resize(L.nF0); first.resize(L.nP0, -1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label f = 0; f < L.nF0; ++f ) order[f] = at[f] = f;
    }
    label nSeam = 0, nGrown = 0;
    for( const auto& w : windows )
    {
        sub_.next("  together: round the window");
        const label nF = L.nFaces(), nC = nCells;
        in.resize(L.nPoints()); near.resize(nC, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label v = 0; v < L.nPoints(); ++v ) in[v] = w->window.inLayers(L.pointAt(v));
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            const label o = L.ownOf(f);
            if( o < 0 ) continue;
            bool any = false;
            const label* p = L.pointsOf(f);
            for( label i = 0, n = L.size(f); i < n && !any; ++i ) any = in[p[i]];
            if( !any ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            near[o] = 1;
            if( L.neiOf(f) < 0 ) continue;
            # ifdef USE_OMP
            # pragma omp atomic write
            # endif
            near[L.neiOf(f)] = 1;
        }
        // the piece: the cells near in their order, the faces at them in theirs, each turned to have one of them as owner
        std::vector<label> faces = whichOf(order.size(), nThr, [&](const label k)
        {
            const label f = order[k];
            if( f < 0 ) return false;
            const label o = L.ownOf(f), n = L.neiOf(f);
            return o >= 0 && (near[o] || (n >= 0 && near[n]));
        });
        const label nNF = faces.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label k = 0; k < nNF; ++k ) faces[k] = order[faces[k]];
        const std::vector<label> nearCells = whichOf(nC, nThr, [&](const label c) { return near[c] != 0; });
        idNear.resize(nC, -1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label j = 0; j < label(nearCells.size()); ++j ) idNear[nearCells[j]] = j;
        meshPiece part;
        part.names = b.names; part.types = b.types;
        part.nCells = nearCells.size();
        std::vector<label> used;            // (the point of the whole of each of the piece)
        first.resize(L.nPoints(), -1);
        numberFirstUse
        (
            nNF, [&](const label k) { return L.size(faces[k]); },
            [&](const label k, const label i)
            {
                const label f = faces[k];
                return L.pointsOf(f)[idNear[L.ownOf(f)] >= 0 ? i : L.size(f) - 1 - i];
            },
            nThr, part.start, part.pts, used, first
        );
        part.P.resize(used.size());
        part.own.resize(nNF); part.nei.resize(nNF); part.patch.resize(nNF);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label j = 0; j < label(used.size()); ++j ) part.P[j] = L.pointAt(used[j]);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label k = 0; k < nNF; ++k )
        {
            const label f = faces[k], x = idNear[L.ownOf(f)], y = L.neiOf(f) >= 0 ? idNear[L.neiOf(f)] : label(-1);
            part.own[k] = x >= 0 ? x : y; part.nei[k] = x >= 0 ? y : label(-1);
            part.patch[k] = L.patchOf(f) >= 0 ? L.patchOf(f) : (x >= 0 && y >= 0 ? label(-1) : label(-2));
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label j = 0; j < label(nearCells.size()); ++j ) idNear[nearCells[j]] = -1;

        sub_.next("  together: the window into it");
        spliceResult r;
        if( !putWindowInto(part, *w, r) ) { Info<< "Remesh window: making the whole mesh" << endl; return false; }
        if( r.none ) { r.gone.assign(part.nCells, 0); r.take.assign(w->nCells, 0); }

        sub_.next("  together: back into the whole");
        // the cells: of the piece those that stay, then of the window those that come in
        std::vector<label> idA(part.nCells, -1), idW(w->nCells, -1);
        label nA = 0, nW = 0;
        for( label c = 0; c < part.nCells; ++c ) if( !r.gone[c] ) idA[c] = nC + nA++;
        for( label c = 0; c < w->nCells; ++c ) if( r.take[c] ) idW[c] = nC + nA + nW++;
        std::vector<label> patchW(w->names.size(), -1);
        if( !r.none )
            forAll(w->names, p)
            {
                forAll(b.names, i) if( b.names[i] == w->names[p] ) patchW[p] = i;
                if( patchW[p] < 0 ) { patchW[p] = b.names.size(); b.names.append(w->names[p]); b.types.append(w->types[p]); }
            }
        // the faces of the piece where they are: 0 one between it and the rest, 1 to the end of the order, 2 gone
        std::vector<char> kind(nNF, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label k = 0; k < nNF; ++k )
        {
            const label f = faces[k];
            if( part.patch[k] == -2 )
            {
                // (as it was, with the new number of the cell on this side)
                const label c = idA[part.own[k]];
                if( c >= 0 ) (near[L.ownOf(f)] ? L.ownOf(f) : L.neiOf(f)) = c;
                continue;
            }
            label own = idA[part.own[k]], nei = part.nei[k] >= 0 ? idA[part.nei[k]] : label(-1);
            bool turn = false;
            if( r.seamAt[k] >= 0 )
            {
                const spliceSeam& x = r.seam[r.seamAt[k]];
                const label in = r.take[w->own[x.fw]] ? idW[w->own[x.fw]] : idW[w->nei[x.fw]];
                if( own < 0 ) { own = nei; turn = true; }
                nei = in;
            }
            else if( own < 0 ) { L.ownOf(f) = -1; kind[k] = 2; continue; }
            L.ownOf(f) = own; L.neiOf(f) = nei;
            if( turn ) std::reverse(L.pointsOf(f), L.pointsOf(f) + L.size(f));
            kind[k] = 1;
        }
        const std::vector<label> moved = whichOf(nNF, nThr, [&](const label k) { return kind[k] == 1; });
        const std::vector<label> wFaces = whichOf(w->own.size(), nThr, [&](const label f)
        {
            const label o = idW[w->own[f]], n = w->nei[f] >= 0 ? idW[w->nei[f]] : label(-1);
            return o >= 0 && !(w->patch[f] < 0 && n < 0);
        });
        const label base = order.size(), nM = moved.size(), nWF = wFaces.size();
        order.resize(base + nM + nWF);
        at.resize(nF + nWF);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label k = 0; k < nNF; ++k ) if( kind[k] == 2 ) order[at[faces[k]]] = -1;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label j = 0; j < nM; ++j )
        {
            const label f = faces[moved[j]];
            order[at[f]] = -1; order[base + j] = f; at[f] = base + j;
        }
        // the points of the window: at the seam those of the whole, the others new, in the window's order
        std::vector<label> pW(w->P.size(), -1);
        for( const spliceSeam& x : r.seam ) for( label i = w->start[x.fw]; i < w->start[x.fw + 1]; ++i ) pW[w->pts[i]] = used[r.twin[w->pts[i]]];
        {
            std::vector<char> isNew(w->P.size(), 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
            # endif
            for( label j = 0; j < nWF; ++j )
                for( label i = w->start[wFaces[j]]; i < w->start[wFaces[j] + 1]; ++i )
                    if( pW[w->pts[i]] < 0 ) __atomic_store_n(&isNew[w->pts[i]], char(1), __ATOMIC_RELAXED);
            const std::vector<label> newW = whichOf(w->P.size(), nThr, [&](const label v) { return isNew[v] != 0; });
            const label nP = L.nPoints(), nP1 = L.P.size();
            L.P.resize(nP1 + newW.size());
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
            # endif
            for( label j = 0; j < label(newW.size()); ++j ) { pW[newW[j]] = nP + j; L.P[nP1 + j] = w->P[newW[j]]; }
        }
        // the window's faces, at the end
        {
            const label nF1 = L.own.size();
            std::vector<label> s(nWF + 1, 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
            # endif
            for( label j = 0; j < nWF; ++j ) s[j + 1] = w->start[wFaces[j] + 1] - w->start[wFaces[j]];
            s[0] = L.start[nF1];
            runningSum(s, nThr);
            L.start.resize(nF1 + nWF + 1);
            L.pts.resize(s[nWF]);
            L.own.resize(nF1 + nWF); L.nei.resize(nF1 + nWF); L.patch.resize(nF1 + nWF);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
            # endif
            for( label j = 0; j < nWF; ++j )
            {
                const label f = wFaces[j], g = nF1 + j;
                L.start[g + 1] = s[j + 1];
                for( label i = w->start[f], k = s[j]; i < w->start[f + 1]; ++i, ++k ) L.pts[k] = pW[w->pts[i]];
                L.own[g] = idW[w->own[f]];
                L.nei[g] = w->nei[f] >= 0 ? idW[w->nei[f]] : label(-1);
                L.patch[g] = w->patch[f] >= 0 ? patchW[w->patch[f]] : label(-1);
                order[base + nM + j] = nF + j; at[nF + j] = base + nM + j;
            }
        }
        for( const label c : nearCells ) { gone[c] = 1; near[c] = 0; }
        nCells += nA + nW;
        gone.resize(nCells, 0);
        nFrom.push_back(nW); nSeam += r.seam.size(); nGrown += r.nGrown;
    }

    sub_.next("  together: the lists");
    std::vector<label> row = whichOf(order.size(), nThr, [&](const label k) { return order[k] >= 0 && L.ownOf(order[k]) >= 0; });
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < label(row.size()); ++k ) row[k] = order[row[k]];
    { std::vector<label>().swap(order); std::vector<label>().swap(at); std::vector<label>().swap(first); }
    // (the points in one list)
    if( L.P.size() )
    {
        std::vector<point> all(L.nPoints());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label v = 0; v < L.nPoints(); ++v ) all[v] = L.pointAt(v);
        b.P.swap(all);
        std::vector<point>().swap(L.P);
    }
    std::vector<label> idCell(nCells, -1);
    label nLive = 0;
    for( label c = 0; c < nCells; ++c ) if( !gone[c] ) idCell[c] = nLive++;
    std::vector<poly> nf(row.size());
    std::vector<label> nfOwn(row.size()), nfNei(row.size()), nfPatch(row.size());
    std::vector<char> nfBoundary(row.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( size_t k = 0; k < row.size(); ++k )
    {
        const label f = row[k], patch = L.patchOf(f);
        nf[k].assign(L.pointsOf(f), L.pointsOf(f) + L.size(f));
        label x = idCell[L.ownOf(f)], y = patch < 0 ? idCell[L.neiOf(f)] : label(-1);
        if( patch < 0 && y < x ) { std::swap(x, y); std::reverse(nf[k].begin(), nf[k].end()); }
        nfOwn[k] = x; nfNei[k] = y; nfBoundary[k] = patch >= 0; nfPatch[k] = max(patch, label(-1));
    }
    sub_.next("  together: written");
    label nNewPoints = 0, nInternal = 0, nBnd = 0;
    if( !writeMesh(mesh, b.P, nf, nfOwn, nfNei, nfBoundary, nfPatch, nLive, b.names, nNewPoints, nInternal, nBnd) ) return false;
    PtrList<boundaryPatch>& bnd = polyMeshGenModifier(mesh).boundariesAccess();
    forAll(bnd, p) forAll(b.names, i) if( b.names[i] == bnd[p].patchName() ) bnd[p].patchType() = b.types[i];
    Info<< "Remesh window: the whole mesh put together, " << nLive << " cells; from the windows, one after the other:";
    for( const label n : nFrom ) Info<< " " << n;
    Info<< "; joined at " << nSeam << " faces";
    if( nGrown ) Info<< ", after going round " << nGrown << " the two did not have in common";
    Info<< endl;
    return true;
}
