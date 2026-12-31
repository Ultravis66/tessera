/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 4 of cutCellMesher::cut(): the flat boundaries clipped by their planes,
    boundary faces given their patches (facePatches), and the local repair.

    Included by cutCellMesher.C (at namespace level). Reads the surface data and
    the distance field; changes the new mesh in cutMeshData (clips, merges,
    moves, drops) and gives every face its patch (nfPatch, capFace, patchNames).
\*---------------------------------------------------------------------------*/

void cutCellMesher::cutPlanesAndRepair
(
    const surfaceData& surface, const gridData& grid, cutMeshData& cutMesh,
    const cutLineData& cutLines,
    const bool physicalCoordinates
)
{
    // reads
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;
    const label nSurfPatches = surface.nSurfPatches;
    const bool offsetLayers = surface.offsetLayers;
    const label nClipPlanes = surface.nClipPlanes;
    const scalar surfSize = surface.surfSize;
    const scalar clipTol = surface.clipTol;

    const auto& clipTri = surface.clipTri; const auto& cutRegion = surface.cutRegion;
    const auto& seamEdge = surface.seamEdge; const auto& clipRegion = surface.clipRegion;
    const auto& clipNormal = surface.clipNormal; const auto& layeredRegion = surface.layeredRegion;
    const auto& thick = surface.thick; const auto& flatRegion = surface.flatRegion;
    const auto& flatPoint = surface.flatPoint; const auto& flatNormal = surface.flatNormal;
    const auto& flatResidual = surface.flatResidual;
    const label nPoints = grid.nPoints;
    const std::vector<scalar>& hP = grid.hP;
    const std::vector<scalar>& phi = grid.phi;
    const std::vector<scalar>& raw = grid.raw;
    // changes: the new mesh
    std::vector<point>& P = cutMesh.P;
    label& nNewCells = cutMesh.nNewCells;
    std::vector<scalar>& refVol = cutMesh.refVol;
    std::vector<poly>& nf = cutMesh.nf;
    std::vector<label>& nfOwn = cutMesh.nfOwn;
    std::vector<label>& nfNei = cutMesh.nfNei;
    std::vector<char>& nfBoundary = cutMesh.nfBoundary;
    // fills: the patches
    wordList& patchNames = cutMesh.patchNames;
    std::vector<label>& nfPatch = cutMesh.nfPatch;
    std::vector<char>& capFace = cutMesh.capFace;

    // ---- points of the cut that all but coincide (cutThinParts and
    // recoverSharpEdges only). Where a sharp edge of the body passes a grid
    // edge at a hair's breadth, the point on the grid edge, the point where
    // the sharp edge crosses the grid face and the corner of the divided
    // cut face lie within a fraction of a percent of a cell of each other.
    // Between them stands a cell without volume whose faces cannot be told
    // front from back; merged into a neighbour by the repair, that
    // neighbour no longer closes (a cube turned against the grid: one open
    // cell, checkMesh fails). Such points become one point (the one made
    // first stays where it is), faces that lose their area go, and a cell
    // left with fewer than four faces is folded into a neighbour.
    sectionTimer sub_;
    sub_.next("  planes: weld");
    // (with offset layers: only at the edges of the walls that have none)
    const bool weldAtEdges = offsetLayers && bareSharpEdges_ && !recoverSharpEdges_ && !cutThinParts_;
    if( cutThinParts_ || recoverSharpEdges_ || (weldAtEdges && !cutLines.sharpEdgeOfPoint.empty()) )
    {
        const label nGridPoints = nPoints;
        const label nP = P.size();
        const label nFaces = nf.size();
        // the size of the cells at each new point: that of the smallest (any order gives the same)
        std::vector<scalar> hAt(nP, GREAT);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nFaces)) schedule(static, 4096)
        # endif
        for( label f = 0; f < nFaces; ++f )
        {
            if( weldAtEdges && std::none_of(nf[f].begin(), nf[f].end(), [&](const label v)
                { return v >= nGridPoints && cutLines.sharpEdgeOfPoint.count(v); }) ) continue;
            scalar h = -1;                          // (reckoned at the first new point: most faces have none)
            for( const label v : nf[f] )
            {
                if( v < nGridPoints ) continue;
                if( h < 0 )
                {
                    h = GREAT;
                    for( const label c : {nfOwn[f], nfBoundary[f] ? label(-1) : nfNei[f]} )
                        if( c >= 0 && c < label(refVol.size()) && refVol[c] > 0 ) h = min(h, std::cbrt(refVol[c]));
                }
                scalar now;
                __atomic_load(&hAt[v], &now, __ATOMIC_RELAXED);
                while( h < now && !__atomic_compare_exchange(&hAt[v], &now, &h, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
            }
        }
        scalar hMin = GREAT, hMax = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nP - nGridPoints)) schedule(static) reduction(min : hMin) reduction(max : hMax)
        # endif
        for( label v = nGridPoints; v < nP; ++v )
            if( hAt[v] < GREAT ) { hMin = min(hMin, hAt[v]); hMax = max(hMax, hAt[v]); }
        const scalar weld = 0.02;                   // of the cell size
        std::vector<label> rep(nP);
        countList(rep, nP);
        label nWelded = 0;
        if( hMin < GREAT )
        {
            // Points in boxes of the largest tolerance, the boxes in slots by a hash of their place (two boxes in one
            // slot cost a look at a few points more, no more: the distance decides). Each point looks at the boxes its
            // own tolerance reaches into, and is joined to the points before it that are near enough: the sets are the
            // same whatever the order, and the lowest point stands for each.
            const label nNew = nP - nGridPoints;
            const scalar box = weld*hMax;
            size_t nSlots = 1024;
            while( nSlots < 2*size_t(nNew) ) nSlots *= 2;
            const auto slot = [&](const long long i, const long long j, const long long k) -> label
            {
                unsigned long long x = static_cast<unsigned long long>(i)*0x9E3779B97F4A7C15ULL
                    ^ static_cast<unsigned long long>(j)*0xC2B2AE3D27D4EB4FULL ^ static_cast<unsigned long long>(k)*0x165667B19E3779F9ULL;
                x ^= x >> 31; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 29;
                return label(x & (nSlots - 1));
            };
            const auto at = [&](const scalar x) { return static_cast<long long>(std::floor(x/box)); };
            flatLists<label> inSlot;
            inSlot.make
            (
                label(nSlots), nNew,
                [&](const label i, const auto& put)
                {
                    const label v = nGridPoints + i;
                    if( hAt[v] < GREAT ) put(slot(at(P[v].x()), at(P[v].y()), at(P[v].z())), v);
                },
                [](const label x, const label y) { return x < y; }
            );
            joinedSets sets(nNew);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nNew)) schedule(dynamic, 1024)
            # endif
            for( label v = nGridPoints; v < nP; ++v )
            {
                if( hAt[v] >= GREAT ) continue;
                const scalar reach = 1.000001*weld*hAt[v];
                const point& p = P[v];
                for( long long i = at(p.x() - reach); i <= at(p.x() + reach); ++i )
                    for( long long j = at(p.y() - reach); j <= at(p.y() + reach); ++j )
                        for( long long k = at(p.z() - reach); k <= at(p.z() + reach); ++k )
                            for( const label w : inSlot[slot(i, j, k)] )
                            {
                                if( w >= v ) break;
                                if( mag(p - P[w]) <= weld*min(hAt[v], hAt[w]) ) sets.join(v - nGridPoints, w - nGridPoints);
                            }
            }
            const auto& roots = sets.roots();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nNew)) schedule(static) reduction(+ : nWelded)
            # endif
            for( label i = 0; i < nNew; ++i )
            {
                rep[nGridPoints + i] = nGridPoints + roots[i];
                if( roots[i] != i ) ++nWelded;
            }
        }
        if( nWelded )
        {
            // faces: the same point once, at least three points
            label nFacesGone = 0;
            std::vector<char> keepFace;
            fillList(keepFace, nFaces, char(1));
            // (only those with such a point, or that come twice to a point already)
            std::vector<label> touched;
            gatherInOrder<label>(nFaces, touched, [&](const label f, std::vector<label>& mine)
            {
                const poly& w = nf[f];
                bool any = w.size() < 3;
                for( size_t i = 0; i < w.size() && !any; ++i )
                {
                    any = rep[w[i]] != w[i];
                    for( size_t j = i + 1; j < w.size() && !any; ++j ) any = w[i] == w[j];
                }
                if( any ) mine.push_back(f);
            });
            for( const label f : touched )
            {
                poly q;
                for( const label v : nf[f] ) { const label r = rep[v]; if( q.empty() || q.back() != r ) q.push_back(r); }
                while( q.size() > 1 && q.front() == q.back() ) q.pop_back();
                // a point that comes twice with others between: the loop is
                // pinched there. Each part with three points or more is a
                // face of its own, between the same two cells.
                std::vector<poly> parts(1, q);
                for( size_t k = 0; k < parts.size(); ++k )
                {
                    bool again = true;
                    while( again && parts[k].size() >= 3 )
                    {
                        again = false;
                        const poly w = parts[k];
                        for( size_t i = 0; i < w.size() && !again; ++i )
                            for( size_t j = i + 2; j < w.size() && !again; ++j )
                                if( w[i] == w[j] && !(i == 0 && j + 1 == w.size()) )
                                {
                                    poly a(w.begin() + i, w.begin() + j), b(w.begin() + j, w.end());
                                    b.insert(b.end(), w.begin(), w.begin() + i);
                                    parts[k] = a;
                                    parts.push_back(b);
                                    again = true;
                                }
                    }
                }
                bool first = true;
                for( const poly& part : parts )
                {
                    if( part.size() < 3 ) continue;
                    if( first ) { nf[f] = part; first = false; }
                    else
                    {
                        nf.push_back(part); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]); nfBoundary.push_back(nfBoundary[f]);
                        keepFace.push_back(1);
                    }
                }
                if( first ) { keepFace[f] = 0; ++nFacesGone; }
            }
            if( nFacesGone ) compactFaces(keepFace, nf, nfOwn, nfNei, nfBoundary, nullptr, nullptr);
            // cells left with fewer than four faces: into the neighbour across their largest face
            label nFolded = 0;
            for( label round = 0; round < 4; ++round )
            {
                const label nNow_ = nf.size();
                std::vector<label> nFacesOf;
                fillList(nFacesOf, nNewCells, label(0));
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(nNow_)) schedule(static)
                # endif
                for( label f = 0; f < nNow_; ++f )
                {
                    __atomic_fetch_add(&nFacesOf[nfOwn[f]], 1, __ATOMIC_RELAXED);
                    if( !nfBoundary[f] ) __atomic_fetch_add(&nFacesOf[nfNei[f]], 1, __ATOMIC_RELAXED);
                }
                std::vector<label> ofFew;           // the faces of such cells
                gatherInOrder<label>(nNow_, ofFew, [&](const label f, std::vector<label>& mine)
                {
                    if( !nfBoundary[f] && (nFacesOf[nfOwn[f]] < 4) != (nFacesOf[nfNei[f]] < 4) ) mine.push_back(f);
                });
                if( ofFew.empty() ) break;
                std::vector<label> into(nNewCells, -1);
                std::vector<scalar> best(nNewCells, -1);
                for( const label f : ofFew )
                {
                    vector a; point c;
                    polyGeometry(nf[f], P, a, c);
                    for( int side = 0; side < 2; ++side )
                    {
                        const label me = side ? nfNei[f] : nfOwn[f], other = side ? nfOwn[f] : nfNei[f];
                        if( nFacesOf[me] < 4 && nFacesOf[other] >= 4 && mag(a) > best[me] ) { best[me] = mag(a); into[me] = other; }
                    }
                }
                std::vector<label> newId(nNewCells, -1);
                label n = 0, nNow = 0;
                for( label c = 0; c < nNewCells; ++c ) if( !(nFacesOf[c] < 4 && into[c] >= 0) ) newId[c] = n++;
                for( label c = 0; c < nNewCells; ++c ) if( newId[c] < 0 ) { newId[c] = newId[into[c]]; ++nNow; }
                if( !nNow ) break;
                nFolded += nNow;
                remapCells(nf, nfOwn, nfNei, nfBoundary, nNewCells, newId, n, nullptr, nullptr, &refVol);
            }
            Info<< "Cut cells: " << nWelded << " points of the cut within " << weld << " of a cell of another became one with it; "
                << nFacesGone << " faces without area removed, " << nFolded << " cells without volume folded into a neighbour" << endl;
        }
    }

    // ---- the exactly cut flat boundaries: clip by each plane in turn
    sub_.next("  planes: clip by planes");
    std::vector<unsigned> onClipPlanes;             // per point: the planes it lies on
    if( nClipPlanes )
    {
        std::vector<vector> planeN;
        std::vector<label> planeR;
        for( label r = 0; r < nSurfPatches; ++r )
            if( clipRegion[r] ) { planeN.push_back(clipNormal[r]); planeR.push_back(r); }
        planeClipStats cs;
        const label nBefore = nNewCells;
        for( size_t k = 0; k < planeR.size(); ++k )
            clipMeshByPlane
            (
                P, nf, nfOwn, nfNei, nfBoundary, nNewCells, refVol,
                flatPoint[planeR[k]], planeN[k], label(k), planeN, onClipPlanes, 0.02, cs
            );
        Info<< "Cut cells: clipped by " << label(planeR.size()) << " flat boundaries: "
            << cs.cutFaces << " faces cut, " << cs.caps << " faces made in the planes, "
            << nBefore - nNewCells << " cells past a plane removed, " << cs.snapped
            << " points within 0.02 of their longest edge put onto a plane; "
            << cs.unclosed << " cells that could not be closed dropped (" << cs.holes
            << " of them with a hole in the face that would close them)" << endl;

        // ---- the rim. Where a wall meets an exactly cut flat boundary the
        // clip made its points where the plane crosses an edge of a cut
        // face: on a chord of the wall, inside the wall's true edge by the
        // chord's sagitta (a cylinder of radius 0.35 in cells of 0.05:
        // 1.2 mm). The edge of the flat boundary was then a polygon inside
        // the true rim: the same rim cut from two sides (a sliding
        // interface: the turning region inside the cylinder, the standing
        // one outside) did not fit, 0.37 of some faces covered. These points
        // go onto the rim itself, the edges where the surface in the
        // distance field stops at the plane; they stay in the plane. Not
        // where the wall has offset layers: the cut there is the layers'
        // outer edge, which is not the wall's.
        sub_.next("  planes: rim and foot");
        if( !seamEdge.empty() )
        {
            std::vector<point> segA, segB;
            std::vector<label> segPlane;
            for( label t = 0; t < nTri; ++t )
            {
                if( clipTri[t] ) continue;
                const label r = surf[t].region();
                if( offsetLayers && r >= 0 && r < nSurfPatches && layeredRegion[r] ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                    if( !seamEdge.count(edgeKey(a, b)) ) continue;
                    // the plane the edge lies in
                    for( size_t q = 0; q < planeR.size(); ++q )
                        if( mag((sp[a] - flatPoint[planeR[q]]) & planeN[q]) <= 100*clipTol
                         && mag((sp[b] - flatPoint[planeR[q]]) & planeN[q]) <= 100*clipTol )
                        {
                            segA.push_back(sp[a]); segB.push_back(sp[b]); segPlane.push_back(label(q));
                        }
                }
            }
            // the points on one plane that a face of the cut (not a face in a plane) uses
            std::vector<char> rim(P.size(), 0);
            std::vector<scalar> hMin(P.size(), GREAT);
            for( size_t f = 0; f < nf.size(); ++f )
            {
                const poly& pf = nf[f];
                unsigned common = ~0u;
                for( size_t i = 0; i < pf.size(); ++i )
                {
                    const label a = pf[i], b = pf[(i + 1) % pf.size()];
                    const scalar l = mag(P[a] - P[b]);
                    hMin[a] = min(hMin[a], l);
                    hMin[b] = min(hMin[b], l);
                    common &= (size_t(a) < onClipPlanes.size() ? onClipPlanes[a] : 0u);
                }
                if( nfBoundary[f] && !common ) for( const label v : pf ) rim[v] = 1;
            }
            label nRim = 0;
            scalar maxRim = 0;
            const label nSeg = segA.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) reduction(+:nRim) reduction(max:maxRim)
            # endif
            for( label v = 0; v < label(P.size()); ++v )
            {
                if( !rim[v] || size_t(v) >= onClipPlanes.size() ) continue;
                const unsigned m = onClipPlanes[v];
                if( !m || (m & (m - 1)) ) continue;          // on two planes: where they meet the wall, a point already
                label k = 0;
                while( !((m >> k) & 1u) ) ++k;
                scalar best = GREAT;
                point q = P[v];
                for( label i = 0; i < nSeg; ++i )
                {
                    if( segPlane[i] != k ) continue;
                    const vector d = segB[i] - segA[i];
                    const scalar dd = d & d;
                    const scalar t = dd > VSMALL ? max(scalar(0), min(scalar(1), ((P[v] - segA[i]) & d)/dd)) : 0;
                    const point c = segA[i] + t*d;
                    const scalar e = magSqr(c - P[v]);
                    if( e < best ) { best = e; q = c; }
                }
                if( best >= GREAT ) continue;
                // The rim of the surface lies in the plane only as closely as the
                // surface's points do (an edge counts within 100 clipTol of it), the
                // plane itself is exact: the point goes to the rim's place in the
                // plane. Left on the rim it was a point off the plane, and every face
                // of the flat boundary that uses it was then given to the wall beside
                // it (a compressor sector with periodic sides whose surface points are
                // 1e-6 off their planes: 7 % of each side became hub, casing or blade
                // and the sides no longer covered each other). A rim exactly in the
                // plane is left as it is, to the last bit.
                {
                    const scalar off = (q - flatPoint[planeR[k]]) & planeN[k];
                    if( mag(off) > 1e-12*surfSize ) q -= off*planeN[k];
                }
                const scalar move = std::sqrt(magSqr(q - P[v]));
                // (a point already on the rim stays as it is, to the last bit; one farther than
                // a part of its shortest edge is not a point of this rim)
                if( move <= 1e-9*surfSize || move > 0.3*hMin[v] ) continue;
                // not near a wall with layers. Over a wall without layers beside a
                // layered one (the floor ahead of a flat plate) the layers' outer
                // edge comes down to that wall, and its points in the plane lie a
                // fraction of the layers' thickness above the wall's rim, the last
                // of them where the layers end: none of these is moved (twice the
                // layers' thickness covers their rounded end).
                if( offsetLayers )
                {
                    bool nearLayers = false;
                    for( label r = 0; r < nSurfPatches && !nearLayers; ++r )
                        nearLayers = layeredRegion[r] && octree_.regionWithinDistance(q, r, 2*thick[r]);
                    if( nearLayers ) continue;
                }
                P[v] = q;
                ++nRim;
                maxRim = max(maxRim, move);
            }
            if( nRim )
                Info<< "Cut cells: " << nRim << " points where a wall meets an exactly cut flat boundary put onto the wall's edge"
                    << " (they lay on chords of the wall, up to " << maxRim << " inside it)" << endl;
        }

        // ---- the foot of a sharp edge. A wall that meets an exactly cut flat
        // boundary ends in its plane, and so do the wall's sharp edges (the
        // corners of a blade standing on a floor). In the cell where such an
        // edge ends, the cut
        // face has the edge's point on the grid face above, but none below:
        // the surface stops inside the cell, so the face was not divided
        // along the edge, and the clip then ended it on one straight line in
        // the plane, across the corner. That left one wall face folded round
        // the edge, overhanging the flat boundary at its foot (a blade of 4 mm
        // on a floor, layers on both: the sheet of layers stood on that face
        // and 28 of its cells came out inside out; 4 mesh checks failed).
        // Here the edge is followed along the surface from its point on the
        // face down to the plane; the point where it arrives is put into the
        // face's edge in the plane, and the face is divided along the sharp
        // edge, from the one point to the other. The face in the plane gets
        // the same point: its outline turns the corner where the wall does.
        // Only where the flat boundary itself gets a sheet of layers: that
        // sheet and the wall's meet along the wall's foot, and it is there
        // that the folded face cannot carry them. Under a flat boundary
        // without layers the fold is left as it was. (On NASA Rotor 37 the
        // blades cross the periodic sides; with their edges recovered there,
        // one cell was left wrapped round an edge and inside out, and the
        // quality loop needed passes it had not needed. Such a cell would
        // have to be divided along the edge as cutEdgeCells.H does before
        // the clip.)
        bool anySheetPlane = false;
        for( size_t k = 0; k < planeR.size(); ++k )
            if( planeR[k] < label(sheetLayered_.size()) && sheetLayered_[planeR[k]] ) anySheetPlane = true;
        if( anySheetPlane && cutLines.sharpEdges && !cutLines.sharpEdgeOfPoint.empty() )
        {
            const auto& sharpEdgeOfPoint = cutLines.sharpEdgeOfPoint;
            const auto& sharpAt = cutLines.sharpAt;
            onClipPlanes.resize(P.size(), 0u);
            // where the sharp edge that mesh point s lies on reaches plane k,
            // no farther than reach from s (the edges of the surface are
            // followed while they run on as one line: two sharp edges at a point)
            auto footOf = [&](const label s, const label k, const scalar reach, point& X) -> bool
            {
                const auto it = sharpEdgeOfPoint.find(s);
                if( it == sharpEdgeOfPoint.end() ) return false;
                label a = label(it->second >> 32), b = label(it->second & 0xffffffffULL);
                const point& p0 = flatPoint[planeR[k]];
                const vector& n = planeN[k];
                const scalar tolP = 100*clipTol;
                for( label step = 0; step < 8; ++step )
                {
                    scalar da = (sp[a] - p0) & n, db = (sp[b] - p0) & n;
                    if( da > db ) { std::swap(a, b); std::swap(da, db); }    // a: the end nearer the plane, or past it
                    if( da <= tolP )
                    {
                        if( db <= tolP ) return false;                      // an edge that lies in the plane
                        // (an end in the plane as closely as the surface's points
                        // are: its place in the plane; the plane itself is exact)
                        X = da >= -tolP ? point(sp[a] - da*n) : point(sp[a] + (da/(da - db))*(sp[b] - sp[a]));
                        return mag(X - P[s]) <= reach;
                    }
                    if( mag(sp[a] - P[s]) > reach ) return false;
                    const auto sa = sharpAt.find(a);
                    if( sa == sharpAt.end() || sa->second.size() != 2 ) return false;
                    const label next = sa->second[0] == b ? sa->second[1] : sa->second[0];
                    b = a;
                    a = next;
                }
                return false;
            };
            label nFootSplits = 0, nFootKept = 0;
            for( label round = 0; round < 3; ++round )
            {
                const label nFacesNow = nf.size();
                // the faces at every edge that lies in a plane, and the faces of every cell
                std::unordered_map<unsigned long long, std::vector<label>> facesOfEdge;
                std::vector<std::vector<label>> facesOfCell(nNewCells);
                for( label f = 0; f < nFacesNow; ++f )
                {
                    const poly& pf = nf[f];
                    facesOfCell[nfOwn[f]].push_back(f);
                    if( !nfBoundary[f] ) facesOfCell[nfNei[f]].push_back(f);
                    for( size_t i = 0; i < pf.size(); ++i )
                    {
                        const label a = pf[i], b = pf[(i + 1) % pf.size()];
                        if( onClipPlanes[a] & onClipPlanes[b] ) facesOfEdge[edgeKey(a, b)].push_back(f);
                    }
                }
                // (a face or a cell changed in this round waits for the next:
                // the lists above are those of the round's start)
                std::vector<char> touched(nFacesNow, 0), cellTouched(nNewCells, 0);
                label nNow = 0;
                for( label f = 0; f < nFacesNow; ++f )
                {
                    if( !nfBoundary[f] || touched[f] ) continue;
                    const poly pf = nf[f];
                    const label n = pf.size();
                    // a face of the wall (not one in a plane) with a point on a sharp edge
                    unsigned common = ~0u;
                    scalar hf = 0;
                    std::vector<label> sharpIdx;
                    for( label i = 0; i < n; ++i )
                    {
                        common &= onClipPlanes[pf[i]];
                        hf = max(hf, mag(P[pf[(i + 1) % n]] - P[pf[i]]));
                        if( !onClipPlanes[pf[i]] && sharpEdgeOfPoint.count(pf[i]) ) sharpIdx.push_back(i);
                    }
                    if( common || sharpIdx.empty() ) continue;
                    const label c = nfOwn[f];
                    if( cellTouched[c] ) continue;
                    bool split = false;
                    for( label i = 0; i < n && !split; ++i )
                    {
                        // its edge in one plane
                        const label u = pf[i], v = pf[(i + 1) % n];
                        const unsigned m = onClipPlanes[u] & onClipPlanes[v];
                        if( !m || (m & (m - 1)) ) continue;
                        label k = 0;
                        while( !((m >> k) & 1u) ) ++k;
                        if( !(planeR[k] < label(sheetLayered_.size()) && sheetLayered_[planeR[k]]) ) continue;
                        const vector uv = P[v] - P[u];
                        const scalar L2 = magSqr(uv);
                        if( L2 < VSMALL ) continue;
                        for( const label j : sharpIdx )
                        {
                            point X;
                            if( !footOf(pf[j], k, 3*hf, X) ) continue;
                            // between the two ends of that edge, and no point the face has already
                            const scalar t = ((X - P[u]) & uv)/L2;
                            if( t < 1e-3 || t > 1 - 1e-3 || mag(X - (P[u] + t*uv)) > std::sqrt(L2) ) continue;
                            bool there = false;
                            for( const label q : pf ) if( mag(P[q] - X) < 1e-6*hf ) { there = true; break; }
                            if( there ) continue;
                            // the other face at the edge: the one in the plane, of the same cell
                            const auto fe = facesOfEdge.find(edgeKey(u, v));
                            if( fe == facesOfEdge.end() || fe->second.size() != 2 ) { ++nFootKept; continue; }
                            const label g = fe->second[0] == f ? fe->second[1] : fe->second[0];
                            if( g == f || touched[g] || !nfBoundary[g] || nfOwn[g] != c ) { ++nFootKept; continue; }
                            const label x = P.size();
                            P.push_back(X);
                            // the wall face as two: from the foot round to the edge's point, and on round to the foot
                            poly A(1, x), B, G;
                            for( label q = (i + 1) % n; ; q = (q + 1) % n ) { A.push_back(pf[q]); if( q == j ) break; }
                            for( label q = j; ; q = (q + 1) % n ) { B.push_back(pf[q]); if( q == i ) break; }
                            B.push_back(x);
                            const poly& pg = nf[g];
                            for( size_t q = 0; q < pg.size(); ++q )
                            {
                                G.push_back(pg[q]);
                                const label w = pg[(q + 1) % pg.size()];
                                if( (pg[q] == v && w == u) || (pg[q] == u && w == v) ) G.push_back(x);
                            }
                            // The cell must stay a cell. It is closed as it was (the new point
                            // is in both faces at the edge, the wall face is divided along a
                            // chord); the face in the plane must keep its sense and cross itself
                            // nowhere, the two wall faces must have area, and the cell must keep
                            // a volume. (Not: every face seen from the middle of the cell. A cell
                            // that turns the wall's edge does not see all its faces from there.)
                            bool ok = A.size() >= 3 && B.size() >= 3 && G.size() == pg.size() + 1;
                            if( ok )
                            {
                                vector aG0, aG1, a; point ctr;
                                polyGeometry(pg, P, aG0, ctr);
                                polyGeometry(G, P, aG1, ctr);
                                if( (aG1 & aG0) <= 0 ) ok = false;
                                for( const poly* q : {&A, &B} )
                                {
                                    polyGeometry(*q, P, a, ctr);
                                    if( mag(a) < 1e-8*hf*hf ) ok = false;
                                }
                                // the cell's volume before and after
                                const point& o = P[u];
                                scalar V0 = 0, V1 = 0;
                                for( const label fc : facesOfCell[c] )
                                {
                                    polyGeometry(nf[fc], P, a, ctr);
                                    const scalar w = (nfOwn[fc] == c ? 1.0 : -1.0)*((ctr - o) & a);
                                    V0 += w;
                                    if( fc != f && fc != g ) V1 += w;
                                }
                                for( const poly* q : {&A, &B, &G} )
                                {
                                    polyGeometry(*q, P, a, ctr);
                                    V1 += (ctr - o) & a;
                                }
                                if( !(V0 > 0 && V1 > 0.1*V0 && V1 < 2*V0) ) ok = false;
                                // (the two new edges of the outline against every edge that is not next to them)
                                const vector& nk = planeN[k];
                                auto cross = [&](const point& p1, const point& p2, const point& q1, const point& q2) -> bool
                                {
                                    const scalar d1 = ((p2 - p1) ^ (q1 - p1)) & nk, d2 = ((p2 - p1) ^ (q2 - p1)) & nk;
                                    const scalar d3 = ((q2 - q1) ^ (p1 - q1)) & nk, d4 = ((q2 - q1) ^ (p2 - q1)) & nk;
                                    return d1*d2 < 0 && d3*d4 < 0;
                                };
                                const label ng = G.size();
                                for( label q = 0; q < ng && ok; ++q )
                                {
                                    const label w0 = G[q], w1 = G[(q + 1) % ng];
                                    if( w0 == x || w1 == x ) continue;
                                    if( w0 != u && w1 != u && cross(P[u], X, P[w0], P[w1]) ) ok = false;
                                    if( w0 != v && w1 != v && cross(P[v], X, P[w0], P[w1]) ) ok = false;
                                }
                            }
                            if( !ok )
                            {
                                P.pop_back();
                                ++nFootKept;
                                continue;
                            }
                            onClipPlanes.push_back(m);
                            nf[f] = A;
                            nf[g] = G;
                            nf.push_back(B); nfOwn.push_back(c); nfNei.push_back(nfNei[f]); nfBoundary.push_back(1);
                            touched[f] = touched[g] = 1;
                            cellTouched[c] = 1;
                            ++nFootSplits;
                            ++nNow;
                            split = true;
                            break;
                        }
                    }
                }
                if( !nNow ) break;
            }
            if( nFootSplits || nFootKept )
                Info<< "Cut cells: " << nFootSplits << " wall faces divided along a sharp edge of the wall down to where it"
                    << " ends on an exactly cut flat boundary (" << nFootKept << " left whole)" << endl;
        }
    }

    sub_.next("  planes: cells of two bodies");
    separateBodies("Cut cells", P, nf, nfOwn, nfNei, nfBoundary, nNewCells, nullptr, &refVol);

    sub_.next("  planes: fragments");
    // disconnected fragments (pockets sealed off by the cut): keep every
    // connected region of at least 1000 cells (or 0.1% of the mesh)
    {
        const label nF = nf.size();
        joinedSets sets(nNewCells);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
            if( !nfBoundary[f] ) sets.join(nfOwn[f], nfNei[f]);
        const rawList<label>& region = sets.roots();
        const rawList<label> size = sets.sizes();
        const label keepMin = min(label(1000), max(label(1), nNewCells/1000));
        rawList<label> remap;
        const label n = numberInOrder(remap, nNewCells, [&](const label c) { return size[region[c]] >= keepMin; });
        const label nFragCells = nNewCells - n;
        label nFrag = 0;
        if( nFragCells )
        {
            for( label c = 0; c < nNewCells; ++c ) if( region[c] == c && size[c] < keepMin ) ++nFrag;
            // (owner < neighbour)
            facesToCells(nf, nfOwn, nfNei, nfBoundary, remap, [](const label) { return false; });
            keepNumbered(refVol, remap, n, scalar(0));
            nNewCells = n;
        }
        Info<< "Cut cells: " << nFrag << " disconnected fragments removed (" << nFragCells
            << " cells)" << endl;
    }

    // the wall must be a closed 2-manifold for the boundary layers: where
    // two wall sheets touch along an edge (geometry thinner than a cell, two
    // surfaces closer than a cell), the smallest cell owning a wall face at
    // that edge is dropped, until every wall edge has exactly two wall faces
    sub_.next("  planes: manifold");
    label nManifoldDropped = 0, nManifoldLeft = 0, nRimsOpened = 0, openRounds = 0;
    for( label round = 0; round < 7; ++round )
    {
        // the wall faces at each edge, by the edge's lower point: (its other point, face) sorted, so
        // the faces of an edge come together and in the order of the faces
        typedef std::pair<label, label> edgeFace;
        const label nF = nf.size();
        flatLists<edgeFace> eu;
        eu.make
        (
            P.size(), nF,
            [&](const label f, const auto& put)
            {
                if( !nfBoundary[f] ) return;
                const poly& pf = nf[f];
                for( size_t i = 0; i < pf.size(); ++i )
                {
                    const label a = pf[i], b = pf[(i + 1) % pf.size()];
                    put(min(a, b), edgeFace(max(a, b), f));
                }
            },
            [](const edgeFace& x, const edgeFace& y) { return x < y; }
        );
        // the edges with another number of them than two: their faces, one edge after the other
        std::vector<std::pair<label, label>> badEdge;           // (the edge's lower point, a face)
        std::vector<label> badStart, badOther;                  // (where each begins; the edge's other point)
        {
            struct badFace { label at, other, face; bool first; };
            std::vector<badFace> found;
            gatherInOrder<badFace>(P.size(), found, [&](const label v, std::vector<badFace>& mine)
            {
                const auto e = eu[v];
                for( size_t i0 = 0; i0 < e.size(); )
                {
                    size_t i1 = i0 + 1;
                    while( i1 < e.size() && e[i1].first == e[i0].first ) ++i1;
                    if( i1 - i0 != 2 ) for( size_t i = i0; i < i1; ++i ) mine.push_back(badFace{v, e[i].first, e[i].second, i == i0});
                    i0 = i1;
                }
            });
            for( const badFace& b : found )
            {
                if( b.first ) { badStart.push_back(badEdge.size()); badOther.push_back(b.other); }
                badEdge.push_back(std::make_pair(b.at, b.face));
            }
            badStart.push_back(badEdge.size());
        }
        const label nBadEdges = label(badStart.size()) - 1;
        // The rim of a part thinner than a cell: past the last line where its two walls are apart, both are cut on the
        // same points, and the two wall faces there lie on each other. The part has no thickness left in them: the pair
        // becomes one inner face (or nothing, with one cell on both sides), and the part ends at that line, under half
        // a cell short. (A lens-shaped disc: 56 cells dropped round its rim, and its wall up to 1.4 cells off.)
        if( nBadEdges && openRounds < 4 )
        {
            std::vector<char> keepFace;
            label nNow = 0;
            const auto sortedPoints = [&](const label f) { poly p(nf[f]); std::sort(p.begin(), p.end()); return p; };
            for( label e = 0; e < nBadEdges; ++e )
            {
                const label b0 = badStart[e], b1 = badStart[e + 1];
                if( b1 - b0 < 4 ) continue;
                const point& a = P[badEdge[b0].first];
                const vector ab = P[badOther[e]] - a;
                for( label i = b0; i < b1; ++i )
                    for( label j = i + 1; j < b1; ++j )
                    {
                        const label f = badEdge[i].second, g = badEdge[j].second;
                        if( nf[f].size() != nf[g].size() || !nfBoundary[f] || !nfBoundary[g] ) continue;
                        if( keepFace.size() && (!keepFace[f] || !keepFace[g]) ) continue;
                        if( sortedPoints(f) != sortedPoints(g) ) continue;
                        const label cf = nfOwn[f], cg = nfOwn[g];
                        scalar deep = 0;
                        for( const label v : nf[f] )
                            deep = max(deep, mag((P[v] - a) - (((P[v] - a) & ab)/max(magSqr(ab), VSMALL))*ab));
                        if( deep > 0.5*std::cbrt(min(refVol[cf], refVol[cg])) ) continue;
                        if( keepFace.empty() ) fillList(keepFace, label(nf.size()), char(1));
                        if( cf == cg ) keepFace[f] = keepFace[g] = 0;
                        else
                        {
                            const label k = cf < cg ? f : g;
                            nfNei[k] = max(cf, cg);
                            nfBoundary[k] = 0;
                            keepFace[k == f ? g : f] = 0;
                        }
                        ++nNow;
                    }
            }
            if( nNow )
            {
                compactFaces(keepFace, nf, nfOwn, nfNei, nfBoundary, nullptr, nullptr);
                nRimsOpened += nNow;
                ++openRounds;
                --round;
                continue;
            }
        }
        std::vector<char> drop(nNewCells, 0);
        if( nBadEdges && round < 6 )
        {
            // the volumes of the cells there (rough: divergence over faces, summed in the order of the faces)
            for( const auto& b : badEdge ) drop[nfOwn[b.second]] = 1;
            std::vector<label> theirFaces;
            gatherInOrder<label>(nF, theirFaces, [&](const label f, std::vector<label>& mine)
            {
                if( drop[nfOwn[f]] || (!nfBoundary[f] && drop[nfNei[f]]) ) mine.push_back(f);
            });
            for( const auto& b : badEdge ) drop[nfOwn[b.second]] = 0;
            std::unordered_map<label, scalar> vol;
            for( const label f : theirFaces )
            {
                vector a; point ctr;
                polyGeometry(nf[f], P, a, ctr);
                const scalar v = (a & ctr)/3.0;
                vol[nfOwn[f]] += v;
                if( !nfBoundary[f] ) vol[nfNei[f]] -= v;
            }
            for( label e = 0; e < nBadEdges; ++e )
            {
                label worst = -1;
                for( label i = badStart[e]; i < badStart[e + 1]; ++i )
                {
                    const label c = nfOwn[badEdge[i].second];
                    if( worst < 0 || vol[c] < vol[worst] ) worst = c;
                }
                if( worst >= 0 ) drop[worst] = 1;
            }
        }
        if( !nBadEdges ) break;
        if( round == 6 ) { nManifoldLeft = nBadEdges; break; }   // counted only
        rawList<label> remap;
        const label n = numberInOrder(remap, nNewCells, [&](const label c) { return !drop[c]; });
        nManifoldDropped += nNewCells - n;
        facesToCells(nf, nfOwn, nfNei, nfBoundary, remap, [](const label) { return false; });
        // (the grid-cell volume of each cell follows the renumbering:
        // left as it was, every cell after a dropped one was measured
        // against another cell's grid cell in the small-cell rule)
        keepNumbered(refVol, remap, n, scalar(0));
        nNewCells = n;
    }
    Info<< "Cut cells: " << nManifoldDropped << " cells dropped where wall sheets touched along an edge" << endl;
    if( nRimsOpened )
        Info<< "Cut cells: " << nRimsOpened << " pairs of wall faces that lay on each other at the rim of a thin part were"
            << " opened (the part ends under half a cell short there)" << endl;
    if( nManifoldLeft )
        Info<< "Cut cells: WARNING: " << nManifoldLeft << " wall edges still have more than two"
            << " wall faces; boundary layers may fail there (geometry thinner than a cell?)" << endl;

    // ---- cells that do not close because one of their faces is written
    // the wrong way round (seen with recoverSharpEdges, where a cell is
    // divided round a sharp edge: a small face beside a point added on a
    // grid edge). The faces of a closed cell sum to no area; a face the
    // wrong way round leaves twice its own area. A boundary face belongs
    // to its cell alone and is turned when that closes the cell; a face
    // between two cells is turned when that closes both.
    auto turnWrongFaces = [&]()
    {
        const label nF = nf.size();
        rawList<vector> sum(nNewCells), area(nF);
        rawList<scalar> mags(nNewCells);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            point c;
            polyGeometry(nf[f], P, area[f], c);
        }
        cellFaceLists cf;
        cf.make
        (
            nNewCells, nF,
            [&](const label f, const auto& put)
            {
                put(nfOwn[f], cellFace{f, true});
                if( !nfBoundary[f] ) put(nfNei[f], cellFace{f, false});
            },
            [](const cellFace& x, const cellFace& y) { return x.first < y.first; }
        );
        {
            // (summed cell by cell, for each in the order of the faces)
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nNewCells)) schedule(static)
            # endif
            for( label c = 0; c < nNewCells; ++c )
            {
                vector s = vector::zero;
                scalar m = 0;
                for( const cellFace& x : cf[c] )
                {
                    if( x.second ) s += area[x.first]; else s -= area[x.first];
                    m += mag(area[x.first]);
                }
                sum[c] = s; mags[c] = m;
            }
        }
        // whether turning face f closes its cells as they are now. (The opening counts from far below the 1e-6
        // of checkMesh, which measures it direction by direction: a triangle of 0.2 by 0.000004 mm between two
        // cells of 0.3 mm was the wrong way round, 7e-7 of the cell's whole area and 2e-6 in the direction of
        // the triangle. A closed cell sums to some 1e-13.)
        const scalar closed = 1e-10;
        auto closes = [&](const label f) -> bool
        {
            const label c = nfOwn[f];
            const scalar open = mag(sum[c]);
            if( open <= closed*mags[c] ) return false;
            // turning the face takes twice its area off the owner's sum (and adds it to the neighbour's)
            if( mag(sum[c] - 2*area[f]) >= 0.05*open ) return false;
            if( nfBoundary[f] ) return true;
            const label d = nfNei[f];
            const scalar openD = mag(sum[d]);
            return !(openD <= closed*mags[d] || mag(sum[d] + 2*area[f]) >= 0.05*openD);
        };
        label nTurned = 0;
        auto turnFace = [&](const label f)
        {
            if( !nfBoundary[f] ) sum[nfNei[f]] += 2*area[f];
            std::reverse(nf[f].begin(), nf[f].end());
            sum[nfOwn[f]] -= 2*area[f];
            area[f] = -area[f];
            ++nTurned;
        };
        // A face with next to no area (three points in a line) closes its cells either way round, and nothing here or
        // in checkMesh tells. A later step moves one of its points, and there are two open cells (at a turbine's hub, in
        // every pass). Its edges tell: the two faces of a cell at an edge run along it in opposite directions.
        {
            std::vector<label> flat;
            gatherInOrder<label>(nF, flat, [&](const label f, std::vector<label>& mine)
            {
                scalar l = 0;
                const poly& q = nf[f];
                for( size_t i = 0; i < q.size(); ++i ) l = max(l, magSqr(P[q[(i + 1) % q.size()]] - P[q[i]]));
                if( mag(area[f]) < 1e-3*l ) mine.push_back(f);
            });
            // 1: every face of the cell beside it says it is the wrong way round, 0: none does, -1: they do not agree
            const auto wrongIn = [&](const label f, const label c)
            {
                label nSame = 0, nOther = 0;
                const poly& q = nf[f];
                for( size_t i = 0; i < q.size(); ++i )
                {
                    const label u = q[i], v = q[(i + 1) % q.size()];
                    label n = 0;
                    bool same = false;
                    for( const cellFace& x : cf[c] )
                    {
                        if( x.first == f ) continue;
                        const poly& w = nf[x.first];
                        for( size_t k = 0; k < w.size(); ++k )
                        {
                            const label a = w[k], b = w[(k + 1) % w.size()];
                            if( !((a == u && b == v) || (a == v && b == u)) ) continue;
                            ++n;
                            same = (a == u) == (x.second == (nfOwn[f] == c));
                        }
                    }
                    if( n == 1 ) ++(same ? nSame : nOther);
                }
                return nSame && !nOther ? 1 : nOther && !nSame ? 0 : -1;
            };
            std::vector<char> turn(flat.size(), 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(flat.size() < 256 ? 1 : threadBudget::requested()) schedule(dynamic, 64)
            # endif
            for( label i = 0; i < label(flat.size()); ++i )
            {
                const label f = flat[i];
                const int own = wrongIn(f, nfOwn[f]), nei = nfBoundary[f] ? -1 : wrongIn(f, nfNei[f]);
                turn[i] = (own == 1 || nei == 1) && own != 0 && nei != 0;
            }
            for( size_t i = 0; i < flat.size(); ++i ) if( turn[i] ) turnFace(flat[i]);
            if( nTurned ) Info<< "Cut cells: " << nTurned << " faces without area turned to run against the faces beside them" << endl;
            nTurned = 0;
        }
        // (none to begin with, on nearly every mesh: then there is nothing to do)
        label nClosing = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static) reduction(+ : nClosing)
        # endif
        for( label f = 0; f < nF; ++f ) if( closes(f) ) ++nClosing;
        std::vector<label> openCells;
        gatherInOrder<label>(nNewCells, openCells, [&](const label c, std::vector<label>& mine) { if( mag(sum[c]) > closed*mags[c] ) mine.push_back(c); });
        if( !nClosing && openCells.empty() ) return;
        if( nClosing ) for( label f = 0; f < nF; ++f ) if( closes(f) ) turnFace(f);
        // A cell with several of them: no one face closes it. Two faces that share an edge run along it in
        // opposite directions, so from one face to the next all of the cell's faces are put the same way
        // round, outwards by the sign of the volume. A face that both its cells have the other way is turned.
        // (Not every open cell is mended by this: one to three at a car's wheels on the road stay open in the
        // first mesh, and go when it is meshed again there.)
        std::unordered_map<label, int> against;             // per face: the cells that have it the other way
        for( const label c : openCells )
        {
            if( mag(sum[c]) <= closed*mags[c] ) continue;
            const auto faces = cf[c];
            std::map<std::pair<label, label>, std::vector<std::pair<label, bool>>> at;  // per edge: place in faces, whether from the smaller point
            for( size_t i = 0; i < faces.size(); ++i )
            {
                const poly& q = nf[faces[i].first];
                for( size_t k = 0; k < q.size(); ++k )
                {
                    const label u = q[k], v = q[(k + 1) % q.size()];
                    at[{min(u, v), max(u, v)}].push_back({label(i), (u < v) == faces[i].second});
                }
            }
            std::vector<std::vector<std::pair<label, bool>>> next(faces.size());        // the other face, and whether it runs the other way
            bool whole = true;
            for( const auto& e : at )
            {
                if( e.second.size() != 2 ) { whole = false; break; }
                const auto& x = e.second[0]; const auto& y = e.second[1];
                next[x.first].push_back({y.first, x.second != y.second});
                next[y.first].push_back({x.first, x.second != y.second});
            }
            if( !whole ) continue;
            std::vector<int> way(faces.size(), 0);
            std::vector<label> todo(1, 0);
            way[0] = 1;
            while( whole && todo.size() )
            {
                const label i = todo.back(); todo.pop_back();
                for( const auto& x : next[i] )
                {
                    const int w = x.second ? way[i] : -way[i];
                    if( !way[x.first] ) { way[x.first] = w; todo.push_back(x.first); }
                    else if( way[x.first] != w ) whole = false;
                }
            }
            scalar volume = 0;
            const point& ref = P[nf[faces[0].first][0]];
            for( size_t i = 0; whole && i < faces.size(); ++i )
            {
                if( !way[i] ) { whole = false; break; }
                vector a; point ctr;
                polyGeometry(nf[faces[i].first], P, a, ctr);
                volume += (faces[i].second ? 1 : -1)*way[i]*(a & (ctr - ref));
            }
            if( !whole || volume == 0 ) continue;
            const int out = volume > 0 ? 1 : -1;
            for( size_t i = 0; i < faces.size(); ++i ) if( way[i] != out ) ++against[faces[i].first];
        }
        std::vector<label> both;
        for( const auto& x : against ) if( x.second == (nfBoundary[x.first] ? 1 : 2) ) both.push_back(x.first);
        std::sort(both.begin(), both.end());
        for( const label f : both ) turnFace(f);
        if( nTurned )
            Info<< "Cut cells: " << nTurned << " faces that were written the wrong way round turned (their cells did not close)" << endl;
    };
    sub_.next("  planes: turn wrong faces");
    turnWrongFaces();

    // patch of every boundary face: that of the surface triangle nearest
    // to the face centre
    // (cap: with offset layers, the faces on a layer's outer edge; they take
    // the patch of their wall)
    point capDebugAt(Zero); scalar capDebugR = 0;
    if( const char* e = std::getenv("CFMESH_CAP_DEBUG") )
    {
        double x = 0, y = 0, z = 0, r = 0;
        if( std::sscanf(e, "%lf %lf %lf %lf", &x, &y, &z, &r) == 4 ) { capDebugAt = point(x, y, z); capDebugR = r; }
    }
    std::vector<label> notFlat;
    for( label r = 0; r < nSurfPatches; ++r )
        if( !flatRegion[r] && cutRegion[r] ) notFlat.push_back(r);      // (no needles in the plane of a flat boundary)
    const nearestOfRegions nearestNotFlat(octree_);
    const auto reachSq = [&](const poly& pts, const point& from)
    {
        scalar far = 0;
        for( const label v : pts ) far = max(far, magSqr(P[v] - from));
        return far;
    };
    // the planes of the exactly cut flat boundaries in which other patches have triangles as well
    // (no needles: they are left over along the edge of the boundary itself; and not the underside of a closed body that
    // stands on the boundary: no flow reaches it)
    const scalar sharedTol = 100*clipTol;
    std::vector<std::vector<label>> piecesOf(nClipPlanes ? nSurfPatches : 0);      // of a flat boundary: the pieces of the surface it is in
    if( nClipPlanes )
        for( label t = 0; t < nTri; ++t )
        {
            const label r = surf[t].region();
            if( r < 0 || r >= nSurfPatches || !clipRegion[r] ) continue;
            auto& in = piecesOf[r];
            if( std::find(in.begin(), in.end(), surface.triComp[t]) == in.end() ) in.push_back(surface.triComp[t]);
        }
    const auto liesIn = [&](const label t, const label r)
    {
        const auto& in = piecesOf[r];
        if( surface.compClosed[surface.triComp[t]] && std::find(in.begin(), in.end(), surface.triComp[t]) == in.end() ) return false;
        const point& a = sp[surf[t][0]]; const point& b = sp[surf[t][1]]; const point& c = sp[surf[t][2]];
        for( const point* q : {&a, &b, &c} )
            if( mag((*q - flatPoint[r]) & clipNormal[r]) > sharedTol + flatResidual[r] ) return false;
        const vector n = (b - a) ^ (c - a);         // (no needle, and flat in the plane: a triangle smaller than the tolerance may stand on it)
        return mag(n) > 1e-4*max(magSqr(b - a), max(magSqr(c - b), magSqr(a - c))) && mag(n & clipNormal[r]) > 0.98*mag(n);
    };
    std::vector<char> shared(nSurfPatches, 0);
    if( nClipPlanes )
    {
        std::vector<label> clips;
        for( label r = 0; r < nSurfPatches; ++r ) if( clipRegion[r] ) clips.push_back(r);
        const label nC = label(clips.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
        # endif
        for( label k = 0; k < nC; ++k )
            for( label t = 0; t < nTri && !shared[clips[k]]; ++t )
            {
                const label q = surf[t].region();
                if( q >= 0 && q < nSurfPatches && !clipRegion[q] && liesIn(t, clips[k]) ) shared[clips[k]] = 1;
            }
        label nShared = 0;
        for( const label r : clips ) nShared += shared[r];
        if( nShared )
            Info<< "Cut cells: in the planes of " << nShared << " flat boundaries lie parts of other patches; the faces there go"
                << " to the patch under them" << endl;
    }
    auto facePatches = [&](std::vector<label>& patch, std::vector<char>* cap = nullptr)
    {
        patch.assign(nf.size(), -1);
        if( cap ) cap->assign(nf.size(), 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            vector a; point ctr;
            polyGeometry(nf[f], P, a, ctr);
            point nr; scalar d2; label tri, region;
            if( nClipPlanes )
            {
                // a face in the plane of an exactly cut flat boundary
                // belongs to it; every other face to the nearest of the rest
                // (looked for only then: a face in the middle of a large
                // flat side is far from every other patch, and that search
                // took nine tenths of the meshing time of a wing between
                // two side planes)
                label rIn = -1, nIn = 0;
                boolList inPlane(nSurfPatches, false);
                for( label r = 0; r < nSurfPatches; ++r )
                {
                    if( !clipRegion[r] ) continue;
                    scalar worst = 0;
                    for( const label v : nf[f] ) worst = max(worst, mag((P[v] - flatPoint[r]) & clipNormal[r]));
                    if( worst <= clipTol ) { rIn = r; inPlane[r] = true; ++nIn; }
                }
                if( nIn > 1 )
                {
                    // several patches share the plane (an inlet and the wall
                    // around it): the nearest of them
                    point nq; scalar dq; label tq, rq = -1;
                    octree_.findNearestSurfacePoint(nq, dq, tq, rq, ctr, 10, false, &inPlane);
                    if( rq >= 0 ) rIn = rq;
                }
                if( rIn >= 0 )
                {
                    patch[f] = rIn;
                    if( shared[rIn] )
                    {
                        // Another patch has triangles in this plane but is not cut by it (it lies on both sides of its own
                        // plane, or only a part of it is flat): the face is that one's where the surface under it is. Given
                        // to a patch the plane cuts, a third of a cooling plate's wall became the wall of the fins beside it.
                        point nq; scalar dq; label tq = -1, rq = -1;
                        octree_.findNearestSurfacePoint(nq, dq, tq, rq, ctr);
                        if( rq >= 0 && rq < nSurfPatches && tq >= 0 && !clipRegion[rq] && dq <= sqr(sharedTol) && liesIn(tq, rIn) )
                            patch[f] = rq;
                    }
                    continue;
                }
                octree_.findNearestSurfacePoint(nr, d2, tri, region, ctr, 10, false, &cutRegion);
                if( region < 0 ) octree_.findNearestSurfacePoint(nr, d2, tri, region, ctr);
            }
            else octree_.findNearestSurfacePoint(nr, d2, tri, region, ctr, 10, false, nullptr);
            patch[f] = region >= 0 ? region : 0;
            // A flat patch holds only faces that lie in its plane. Where the
            // cut left the corner between a flat patch and a wall cut off
            // (the sharp edge was not recovered), the face across the corner
            // has points off the plane: it goes to the wall, so the flat
            // patch stays exactly flat (periodic sides must be, to couple).
            // (Not a face at the outer edge of a flat wall's layers, or in
            // their stack where a column is missing: it lies off the wall's
            // plane by the layers' thickness and belongs to that wall. Sent
            // to the nearest patch that is not flat, 79 faces round a flat
            // paddle with layers became part of the sliding interface
            // 0.15 m away; round a body in a box they would have become
            // inlet or far field.)
            if( region >= 0 && region < nSurfPatches && flatRegion[region] && !(offsetLayers && layeredRegion[region]) )
            {
                const scalar tolF = max(1e-3*std::sqrt(max(mag(a), VSMALL)), 10*flatResidual[region]);
                scalar worst = tolF; label vWorst = -1;
                for( const label v : nf[f] )
                {
                    const scalar d = mag((P[v] - flatPoint[region]) & flatNormal[region]);
                    if( d > worst ) { worst = d; vWorst = v; }
                }
                if( vWorst >= 0 )
                {
                    // the nearest patch other than a flat one, seen from the
                    // point farthest off the plane
                    point pw; scalar best;
                    const label rBest = nearestNotFlat.find(notFlat, P[vWorst], pw, best);
                    // (only one within the face's reach: across the corner between two flat patches there is none. The
                    // faces along the ridge of a spike with flat sides became part of the symmetry plane 0.14 m away.)
                    if( rBest >= 0 && best <= 4*reachSq(nf[f], P[vWorst]) ) { patch[f] = rBest; region = rBest; }
                }
            }
            if( offsetLayers && region >= 0 )
            {
                const scalar dSurf = std::sqrt(d2);
                label pl = -1;
                label nearL = -1;
                const scalar b = surface.layerDistance(ctr, tri, dSurf, nr, pl, nullptr, &nearL);
                const bool capDbg = capDebugR > 0 && mag(ctr - capDebugAt) < capDebugR;
                if( capDbg )
                {
                    # ifdef USE_OMP
                    # pragma omp critical
                    # endif
                    {
                        Info<< "CAPDEBUG face " << f << " centre " << ctr << " area " << mag(a) << " region " << region << " pl " << pl
                            << " nearL " << nearL << " dSurf " << dSurf << " b " << b << " nearest " << nr << " points";
                        for( const label v : nf[f] ) Info<< " " << P[v];
                        Info<< endl;
                    }
                }
                if( pl >= 0 && mag(b) < dSurf )
                {
                    patch[f] = pl;
                    // (In a mesh round the places where the last one failed, a face of the grid that nothing has
                    // cut and that lies well off the layers' outer edge is the open rim, not that edge. A cell of
                    // 20 mm at the rim reaches into the part where the walls get their layers, 2.5 mm cells wide:
                    // its face 26 mm off a turbine blade got a column of layers down to one point of the trailing
                    // edge, a horn whose sides counted as wall 23 mm off the blade.)
                    bool rim = false;
                    if( window().active() && sqr(4*b) > mag(a) )
                    {
                        rim = true;
                        for( const label v : nf[f] ) if( v >= grid.nPoints ) { rim = false; break; }
                    }
                    if( cap && !rim ) (*cap)[f] = 1;
                }
                else if( layerCapByPoints_ && (pl >= 0 || nearL >= 0) && dSurf > VSMALL )
                {
                    // A face across a thin edge: its points lie on the layers' outer edge on the two sides of
                    // the edge, its centre near the edge itself, nearer the wall than the outer edge. Judged
                    // by its centre it was a wall face, standing the layers' thickness off the wall with nothing
                    // under it (a propeller's blade edges on cells coarser than the layers: hollow lumps of
                    // wall beyond the edge). Every point nearer the outer edge than the wall: a face of that edge.
                    // (The wall nearest each point, not an exactly cut flat boundary the point lies on: a
                    // point in the plane of a periodic side is at no distance from that side, and a face
                    // across a blade's tip edge where the blade runs out through the side was never taken.)
                    // And a face where the layers end: some of its points on the outer edge, the rest on a
                    // wall (the layered wall itself where its layers have thinned to nothing, or a wall
                    // without layers next to it). It is the outer edge too, coming down to the wall: its
                    // column is a wedge that closes there (cutLayerColumns: a point on a wall is its own
                    // foot). Left a wall face, it stood off the wall at its points on the outer edge, and
                    // the sides of the columns next to it stood open. Not across a gap, from the outer
                    // edge of one wall to the wall facing it: that face closes the gap either way.
                    const scalar onWall = 1e-3*surface.maxThick;
                    bool all = true;
                    label nEdge = 0, pEdge = -1;
                    std::vector<label> walls;
                    for( const label v : nf[f] )
                    {
                        point nv; scalar dv2; label tv, rv;
                        octree_.findNearestSurfacePoint(nv, dv2, tv, rv, P[v], 10, false, nClipPlanes ? &cutRegion : nullptr);
                        if( rv < 0 ) { all = false; break; }
                        const scalar dv = std::sqrt(dv2);
                        label pv = -1;
                        const scalar bv = surface.layerDistance(P[v], tv, dv, nv, pv);
                        if( capDbg )
                        {
                            # ifdef USE_OMP
                            # pragma omp critical
                            # endif
                            Info<< "CAPDEBUG  face " << f << " point " << P[v] << " region " << rv << " dv " << dv << " pv " << pv << " bv " << bv << endl;
                        }
                        if( pv >= 0 && mag(bv) < dv ) { ++nEdge; if( pEdge < 0 ) pEdge = pv; }
                        else if( dv <= onWall && rv < nSurfPatches && (layeredRegion[rv] || surface.gapPartner[rv]) )
                        {
                            if( std::find(walls.begin(), walls.end(), rv) == walls.end() ) walls.push_back(rv);
                        }
                        else { all = false; if( !capDbg ) break; }
                    }
                    if( all && nEdge > 0 )
                        for( const label rv : walls )
                            if( !layeredRegion[rv] && (surface.keepClear[pEdge][rv] || surface.keepClear[rv][pEdge]) )
                                all = false;
                    if( all && nEdge > 0 )
                    {
                        patch[f] = (walls.empty() && pl >= 0) ? pl : pEdge;
                        if( cap ) (*cap)[f] = 1;
                    }
                }
            }
        }
    };

    // targeted repair (see repairCutMesh): bad faces are removed by merging
    // cells, moving free grid points or absorbing small wall cells into the
    // wall, each checked locally with checkMesh's formulas
    {
        // grid points may move up to half their distance from the surface
        // (so they stay on their side), cut points stay on the surface
        std::vector<scalar> maxMove(P.size(), 0);
        if( repair_.moves )
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nPoints)) schedule(static)
            # endif
            for( label p = 0; p < nPoints; ++p )
                if( phi[p] > 0 && raw[p] < GREAT ) maxMove[p] = min(0.5*phi[p], 0.3*hP[p]);
        }
        for( size_t p = 0; p < onClipPlanes.size() && p < maxMove.size(); ++p )
            if( onClipPlanes[p] ) maxMove[p] = 0;
        // patches before the repair, so it never combines faces of two
        // patches into one (they are assigned again afterwards)
        std::vector<label> patchBefore;
        sub_.next("  planes: face patches");
        facePatches(patchBefore);
        sub_.next("  planes: the repair call");
        repairStats st;
        // a flat patch (periodic side, inlet, outlet, symmetry plane) keeps
        // its shape: no cell is absorbed into it (that leaves a dent)
        std::vector<char> absorbInto(nSurfPatches + 1, 2);
        for( label r = 0; r < nSurfPatches; ++r ) if( flatRegion[r] ) absorbInto[r] = 0;
        repairSettings rsCut(repair_);
        if( rsCut.maxWallRepairDistance > 0 )
        {
            Info<< "Cut repair: replacement wall distance limit "
                << rsCut.maxWallRepairDistance << " m"
                << (physicalCoordinates ? "" : " (transformed coordinates: wall removals disabled)") << endl;
            rsCut.withinWallDistance = [&](const point& x, label r, scalar tolerance)
            {
                // Offset columns start at a constructed envelope. No physical
                // wall distance can justify removing one of its backing cells.
                return physicalCoordinates && r >= 0 && r < nSurfPatches && !(offsetLayers && layeredRegion[r])
                    && octree_.regionWithinDistance(x, r, tolerance);
            };
        }
        else if( !offsetLayers && physicalCoordinates && keepWallCells() && keepWallPlaces().empty() )
        {
            // the mesh before had dents: once more, taking out at the wall only the cells that leave none.
            // (None at all taken out, a coarse propeller kept 5 cells with a face the wrong way round.)
            rsCut.limitDents = true;
            rsCut.absorbFraction = rsCut.askedAbsorb;
            rsCut.absorbInvalidFraction = rsCut.askedAbsorbInvalid;
            rsCut.withinWallDistance = [&](const point& x, label, scalar)
            {
                const label leaf = octree_.findLeafContainingVertex(x);
                if( leaf < 0 ) return false;
                point nearest; scalar distSq; label tri, region;
                octree_.findNearestSurfacePoint(nearest, distSq, tri, region, x);
                return region >= 0 && distSq <= sqr(0.45*octree_.returnLeaf(leaf).size(octree_.rootBox()));
            };
        }
        rsCut.convexBoundaryCombines = offsetLayers;
        rsCut.keepSharpEdges = offsetLayers ? bareSharpEdges_ : recoverSharpEdges_;
        if( offsetLayers )
        {
            rsCut.sharpOn.assign(nSurfPatches + 1, 0);
            for( label r = 0; r < nSurfPatches; ++r ) rsCut.sharpOn[r] = !layeredRegion[r];
        }
        repairCutMeshLocal(P, nf, nfOwn, nfNei, nfBoundary, nNewCells, maxMove, rsCut, st, &patchBefore, nullptr, &absorbInto, &refVol);
        separateBodies("Cut cells", P, nf, nfOwn, nfNei, nfBoundary, nNewCells, &patchBefore, &refVol);
        // (layers are grown on this wall next: every method but offsetLayers)
        if( std::find(sheetLayered_.begin(), sheetLayered_.end(), char(1)) != sheetLayered_.end() )
            if( const label nFolds = cancelFolds(P, nf, nfOwn, nfNei, nfBoundary, nNewCells, &refVol) )
                Info<< "Cut cells: " << nFolds << " folds of no thickness taken out (two faces of a cell on the same points)" << endl;
        lastCutFailures() = st.failCheckMesh;
        Info<< "Cut cells: repair: " << st.merges << " merges of two cells, " << st.groupMerges
            << " of three or more, " << st.chainMerges << " chain merges up a layer stack, "
        << st.splits << " pyramid splits behind a wall face, "
        << st.moves << " point moves, " << st.combined
            << " faces combined with a coplanar neighbour, " << st.absorbed
            << " small wall cells absorbed into the wall, " << st.dropped
            << " tiny inverted cells dropped, " << st.isolated
            << " isolated cells removed (" << st.rounds << " rounds)" << nl
            << "Cut cells: after repair: " << st.badInternal << " internal faces above target ("
            << st.badSkew << " skewness, " << st.badOrtho << " non-orthogonality, " << st.badPyr
            << " cells inverted), " << st.badWall << " wall faces above target; "
            << st.failCheckMesh << " would fail checkMesh; max skewness " << st.maxSkew
            << ", max non-orthogonality " << st.maxOrtho << ", max aspect ratio " << st.maxAspect << endl;
        if( st.slices )
            Info<< "Cut cells: " << st.slices << " cells that wrap round a sharp edge of the surface were cut in two along it" << endl;
        if( st.joins )
            Info<< "Cut cells: " << st.joins << " pairs of points a few hundredths of a cell apart were joined" << endl;
    }

    // (again after the repair: a merge can bring such a face to light)
    sub_.next("  planes: after the repair");
    turnWrongFaces();

    // ---- only the flow region. Cells that are not joined to the main
    // region through any face are removed: the pocket inside two bodies
    // that overlap (whether a point is in the flow goes by the nearest
    // triangle, and next to a part of one body's surface that lies inside
    // the other the answer is "outside"), and a closed cavity inside a
    // body. They pass checkMesh and no flow reaches them, but their walls
    // count as walls (two overlapping spheres: wall area 39 % too large; a
    // hollow sphere: 96 %). cutCell/keepDisconnectedRegions keeps them, for
    // a case that is meant to have several flow regions.
    if( !keepDisconnectedRegions_ && nNewCells > 1 )
    {
        const label nF = nf.size();
        joinedSets sets(nNewCells);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
            if( !nfBoundary[f] ) sets.join(nfOwn[f], nfNei[f]);
        const rawList<label>& region = sets.roots();
        auto top = [&](const label c) -> label { return region[c]; };
        label nJoined = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nNewCells)) schedule(static) reduction(+ : nJoined)
        # endif
        for( label c = 0; c < nNewCells; ++c ) if( region[c] != c ) ++nJoined;
        // (all in one, as most meshes are: nothing to remove)
        if( nNewCells - nJoined > 1 )
        {
        // (the regions numbered by their lowest cells)
        rawList<label> number;
        const label nRegions = numberInOrder(number, nNewCells, [&](const label c) { return region[c] == c; });
        std::vector<scalar> size;
        sumByGroup(nNewCells, nRegions, size, scalar(0),
            [&](const label c, std::vector<scalar>& to) { to[number[top(c)]] += c < label(refVol.size()) ? refVol[c] : scalar(1); },
            [](scalar& to, const scalar x) { to += x; });
        scalar total = 0;
        label main = 0;
        for( label r = 0; r < nRegions; ++r ) { total += size[r]; if( size[r] > size[main] ) main = r; }
        // A mesh made round the places where the last one failed (remeshWindow) is as many islands as there are
        // groups of such places: every region with a face on the open rim, a face of the grid that nothing has
        // cut, is one, and stays. (Only the largest was kept: 1.46 of 2.17 million cells went, the places on
        // them never failed again, and did so in the whole mesh made at the end.)
        std::vector<char> stays(nRegions, 0);
        stays[main] = 1;
        if( window().active() )
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
            # endif
            for( label f = 0; f < nF; ++f )
            {
                if( !nfBoundary[f] || nf[f].size() < 3 ) continue;
                char& mine = stays[number[top(nfOwn[f])]];
                if( __atomic_load_n(&mine, __ATOMIC_RELAXED) ) continue;
                bool uncut = true;
                for( const label v : nf[f] ) if( v >= grid.nPoints ) { uncut = false; break; }
                if( uncut ) __atomic_store_n(&mine, char(1), __ATOMIC_RELAXED);
            }
        }
        label nStay = 0;
        for( const char yes : stays ) nStay += yes;
        if( nRegions > nStay )
        {
            rawList<label> newId;
            const label n = numberInOrder(newId, nNewCells, [&](const label c) { return bool(stays[number[top(c)]]); });
            const label nGone = nNewCells - n;
            scalar largestGone = 0;
            for( label r = 0; r < nRegions; ++r ) if( !stays[r] ) largestGone = max(largestGone, size[r]);
            remapCells(nf, nfOwn, nfNei, nfBoundary, nNewCells, newId, n, nullptr, nullptr, &refVol);
            Info<< "Cut cells: " << nGone << " cells in " << nRegions - nStay << " regions that are not joined to the main flow"
                << " region removed (the largest of them " << 100*largestGone/max(total, VSMALL) << " % of the mesh by the volume of"
                << " their grid cells): pockets inside overlapping bodies, closed cavities" << endl;
            if( largestGone > 0.05*total )
                Info<< "Cut cells: WARNING: a region of " << 100*largestGone/max(total, VSMALL) << " % of the mesh was removed because no"
                    << " face joins it to the main flow region. If the case is meant to have several separate flow regions, set"
                    << " cutCell/keepDisconnectedRegions yes." << endl;
        }
        }
    }

    // boundary faces take the patch of the nearest surface triangle
    const label nPatches = surf.patches().size();
    patchNames.setSize(nPatches);
    forAll(surf.patches(), pI) patchNames[pI] = surf.patches()[pI].name();
    facePatches(nfPatch, &capFace);
    // (a mesh round the places where the last one failed: no layers near its open rim. The columns there ran
    // into the rim and failed by the thousand, and every failed column is tried with each of its neighbours:
    // 100 s of a window's 200 on a propeller, 6 in the whole mesh)
    if( window().active() )
        for( size_t f = 0; f < capFace.size(); ++f )
            if( capFace[f] && !window().inLayers(P[nf[f][0]]) ) capFace[f] = 0;
}
