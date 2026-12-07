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
    if( cutThinParts_ || recoverSharpEdges_ )
    {
        const label nGridPoints = nPoints;
        const label nP = P.size();
        // the size of the cells at each new point
        std::vector<scalar> hAt(nP, GREAT);
        for( size_t f = 0; f < nf.size(); ++f )
        {
            scalar h = GREAT;
            for( const label c : {nfOwn[f], nfBoundary[f] ? label(-1) : nfNei[f]} )
                if( c >= 0 && c < label(refVol.size()) && refVol[c] > 0 ) h = min(h, std::cbrt(refVol[c]));
            for( const label v : nf[f] ) if( v >= nGridPoints ) hAt[v] = min(hAt[v], h);
        }
        scalar hMin = GREAT;
        for( label v = nGridPoints; v < nP; ++v ) if( hAt[v] < GREAT ) hMin = min(hMin, hAt[v]);
        const scalar weld = 0.02;                   // of the cell size
        std::vector<label> rep(nP);
        std::iota(rep.begin(), rep.end(), 0);
        label nWelded = 0;
        if( hMin < GREAT )
        {
            // a hash grid of the largest tolerance
            scalar hMax = 0;
            for( label v = nGridPoints; v < nP; ++v ) if( hAt[v] < GREAT ) hMax = max(hMax, hAt[v]);
            const scalar box = weld*hMax;
            auto key = [&](const point& x, const label dx, const label dy, const label dz) -> unsigned long long
            {
                const long long i = static_cast<long long>(std::floor(x.x()/box)) + dx;
                const long long j = static_cast<long long>(std::floor(x.y()/box)) + dy;
                const long long k = static_cast<long long>(std::floor(x.z()/box)) + dz;
                return (static_cast<unsigned long long>(i & 0x1fffff) << 42) | (static_cast<unsigned long long>(j & 0x1fffff) << 21)
                     | static_cast<unsigned long long>(k & 0x1fffff);
            };
            std::unordered_map<unsigned long long, std::vector<label>> bins;
            std::function<label(label)> top = [&](label v) { while( rep[v] != v ) { rep[v] = rep[rep[v]]; v = rep[v]; } return v; };
            for( label v = nGridPoints; v < nP; ++v )
            {
                if( hAt[v] >= GREAT ) continue;
                for( label dx = -1; dx <= 1; ++dx )
                    for( label dy = -1; dy <= 1; ++dy )
                        for( label dz = -1; dz <= 1; ++dz )
                        {
                            const auto it = bins.find(key(P[v], dx, dy, dz));
                            if( it == bins.end() ) continue;
                            for( const label w : it->second )
                            {
                                if( mag(P[v] - P[w]) > weld*min(hAt[v], hAt[w]) ) continue;
                                const label a = top(v), b = top(w);
                                if( a != b ) { rep[max(a, b)] = min(a, b); ++nWelded; }
                            }
                        }
                bins[key(P[v], 0, 0, 0)].push_back(v);
            }
            for( label v = nGridPoints; v < nP; ++v ) rep[v] = top(v);
        }
        if( nWelded )
        {
            // faces: the same point once, at least three points
            label nFacesGone = 0;
            const size_t nFacesBefore = nf.size();
            std::vector<char> keepFace(nFacesBefore, 1);
            for( size_t f = 0; f < nFacesBefore; ++f )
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
            if( nFacesGone )
            {
                size_t k = 0;
                for( size_t f = 0; f < nf.size(); ++f )
                {
                    if( !keepFace[f] ) continue;
                    if( k != f ) { nf[k].swap(nf[f]); nfOwn[k] = nfOwn[f]; nfNei[k] = nfNei[f]; nfBoundary[k] = nfBoundary[f]; }
                    ++k;
                }
                nf.resize(k); nfOwn.resize(k); nfNei.resize(k); nfBoundary.resize(k);
            }
            // cells left with fewer than four faces: into the neighbour across their largest face
            label nFolded = 0;
            for( label round = 0; round < 4; ++round )
            {
                std::vector<label> nFacesOf(nNewCells, 0), into(nNewCells, -1);
                std::vector<scalar> best(nNewCells, -1);
                for( size_t f = 0; f < nf.size(); ++f )
                {
                    ++nFacesOf[nfOwn[f]];
                    if( !nfBoundary[f] ) ++nFacesOf[nfNei[f]];
                }
                for( size_t f = 0; f < nf.size(); ++f )
                {
                    if( nfBoundary[f] ) continue;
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

    // disconnected fragments (pockets sealed off by the cut): keep every
    // connected region of at least 1000 cells (or 0.1% of the mesh)
    {
        std::vector<label> comp(nNewCells);
        std::iota(comp.begin(), comp.end(), 0);
        std::function<label(label)> findR = [&](label x) { while( comp[x] != x ) x = comp[x] = comp[comp[x]]; return x; };
        for( size_t f = 0; f < nf.size(); ++f )
            if( !nfBoundary[f] ) comp[findR(nfOwn[f])] = findR(nfNei[f]);
        std::vector<label> size(nNewCells, 0);
        for( label c = 0; c < nNewCells; ++c ) ++size[findR(c)];
        const label keepMin = min(label(1000), max(label(1), nNewCells/1000));
        std::vector<label> remap(nNewCells, -1);
        label n = 0, nFragCells = 0, nFrag = 0;
        for( label c = 0; c < nNewCells; ++c )
        {
            if( size[findR(c)] >= keepMin ) remap[c] = n++;
            else { ++nFragCells; if( findR(c) == c ) ++nFrag; }
        }
        if( nFragCells )
        {
            std::vector<poly> nf2; std::vector<label> o2, n2; std::vector<char> b2;
            for( size_t f = 0; f < nf.size(); ++f )
            {
                const label a = remap[nfOwn[f]];
                const label b = nfBoundary[f] ? label(-1) : remap[nfNei[f]];
                if( a < 0 && b < 0 ) continue;
                poly pf = nf[f];
                if( a >= 0 && b >= 0 ) { nf2.push_back(pf); o2.push_back(a); n2.push_back(b); b2.push_back(0); }
                else if( a >= 0 ) { nf2.push_back(pf); o2.push_back(a); n2.push_back(-1); b2.push_back(1); }
                else { std::reverse(pf.begin(), pf.end()); nf2.push_back(pf); o2.push_back(b); n2.push_back(-1); b2.push_back(1); }
            }
            nf.swap(nf2); nfOwn.swap(o2); nfNei.swap(n2); nfBoundary.swap(b2);
            {
                std::vector<scalar> r2(n, 0);
                for( label c = 0; c < nNewCells; ++c ) if( remap[c] >= 0 ) r2[remap[c]] = refVol[c];
                refVol.swap(r2);
            }
            nNewCells = n;
            // keep owner < neighbour
            for( size_t f = 0; f < nf.size(); ++f )
                if( !nfBoundary[f] && nfOwn[f] > nfNei[f] )
                {
                    std::swap(nfOwn[f], nfNei[f]);
                    std::reverse(nf[f].begin(), nf[f].end());
                }
        }
        Info<< "Cut cells: " << nFrag << " disconnected fragments removed (" << nFragCells
            << " cells)" << endl;
    }

    // the wall must be a closed 2-manifold for the boundary layers: where
    // two wall sheets touch along an edge (geometry thinner than a cell, two
    // surfaces closer than a cell), the smallest cell owning a wall face at
    // that edge is dropped, until every wall edge has exactly two wall faces
    label nManifoldDropped = 0, nManifoldLeft = 0;
    for( label round = 0; round < 7; ++round )
    {
        std::unordered_map<unsigned long long, std::vector<label>> eu;
        for( size_t f = 0; f < nf.size(); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const poly& pf = nf[f];
            for( size_t i = 0; i < pf.size(); ++i )
                eu[edgeKey(pf[i], pf[(i + 1) % pf.size()])].push_back(label(f));
        }
        // cell volumes (rough: divergence over faces)
        std::vector<scalar> vol(nNewCells, 0);
        for( size_t f = 0; f < nf.size(); ++f )
        {
            vector a; point ctr;
            polyGeometry(nf[f], P, a, ctr);
            const scalar v = (a & ctr)/3.0;
            vol[nfOwn[f]] += v;
            if( !nfBoundary[f] ) vol[nfNei[f]] -= v;
        }
        std::vector<char> drop(nNewCells, 0);
        label nBadEdges = 0;
        for( const auto& kv : eu )
        {
            if( kv.second.size() == 2 ) continue;
            ++nBadEdges;
            label worst = -1;
            for( const label f : kv.second )
                if( worst < 0 || vol[nfOwn[f]] < vol[worst] ) worst = nfOwn[f];
            if( worst >= 0 ) drop[worst] = 1;
        }
        if( !nBadEdges ) break;
        if( round == 6 ) { nManifoldLeft = nBadEdges; break; }   // counted only
        std::vector<label> remap(nNewCells, -1);
        label n = 0;
        for( label c = 0; c < nNewCells; ++c ) if( !drop[c] ) remap[c] = n++;
        nManifoldDropped += nNewCells - n;
        std::vector<poly> nf2; std::vector<label> o2, n2; std::vector<char> b2;
        for( size_t f = 0; f < nf.size(); ++f )
        {
            const label a = remap[nfOwn[f]];
            const label b = nfBoundary[f] ? label(-1) : remap[nfNei[f]];
            if( a < 0 && b < 0 ) continue;
            poly pf = nf[f];
            if( a >= 0 && b >= 0 ) { if( a < b ) { nf2.push_back(pf); o2.push_back(a); n2.push_back(b); } else { std::reverse(pf.begin(), pf.end()); nf2.push_back(pf); o2.push_back(b); n2.push_back(a); } b2.push_back(0); }
            else if( a >= 0 ) { nf2.push_back(pf); o2.push_back(a); n2.push_back(-1); b2.push_back(1); }
            else { std::reverse(pf.begin(), pf.end()); nf2.push_back(pf); o2.push_back(b); n2.push_back(-1); b2.push_back(1); }
        }
        nf.swap(nf2); nfOwn.swap(o2); nfNei.swap(n2); nfBoundary.swap(b2);
        {
            // (the grid-cell volume of each cell follows the renumbering:
            // left as it was, every cell after a dropped one was measured
            // against another cell's grid cell in the small-cell rule)
            std::vector<scalar> r2(n, 0);
            for( label c = 0; c < nNewCells; ++c )
                if( remap[c] >= 0 && c < label(refVol.size()) ) r2[remap[c]] = refVol[c];
            refVol.swap(r2);
        }
        nNewCells = n;
    }
    Info<< "Cut cells: " << nManifoldDropped << " cells dropped where wall sheets touched along an edge" << endl;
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
        std::vector<vector> sum(nNewCells, vector::zero);
        std::vector<scalar> mags(nNewCells, 0);
        std::vector<vector> area(nf.size());
        for( size_t f = 0; f < nf.size(); ++f )
        {
            point c;
            polyGeometry(nf[f], P, area[f], c);
            sum[nfOwn[f]] += area[f]; mags[nfOwn[f]] += mag(area[f]);
            if( !nfBoundary[f] ) { sum[nfNei[f]] -= area[f]; mags[nfNei[f]] += mag(area[f]); }
        }
        label nTurned = 0;
        for( size_t f = 0; f < nf.size(); ++f )
        {
            const label c = nfOwn[f];
            const scalar open = mag(sum[c]);
            if( open <= 1e-6*mags[c] ) continue;
            // turning the face takes twice its area off the owner's sum (and adds it to the neighbour's)
            if( mag(sum[c] - 2*area[f]) >= 0.05*open ) continue;
            if( !nfBoundary[f] )
            {
                const label d = nfNei[f];
                const scalar openD = mag(sum[d]);
                if( openD <= 1e-6*mags[d] || mag(sum[d] + 2*area[f]) >= 0.05*openD ) continue;
                sum[d] += 2*area[f];
            }
            std::reverse(nf[f].begin(), nf[f].end());
            sum[c] -= 2*area[f];
            area[f] = -area[f];
            ++nTurned;
        }
        if( nTurned )
            Info<< "Cut cells: " << nTurned << " faces that were written the wrong way round turned (their cells did not close)" << endl;
    };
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
                if( rIn >= 0 ) { patch[f] = rIn; continue; }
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
                    scalar best = GREAT; label rBest = -1;
                    for( label r = 0; r < nSurfPatches; ++r )
                    {
                        if( r == region || flatRegion[r] ) continue;
                        point pw; scalar dd; label tt;
                        octree_.findNearestSurfacePointInRegion(pw, dd, tt, r, P[vWorst]);
                        if( tt >= 0 && dd < best ) { best = dd; rBest = r; }
                    }
                    if( rBest >= 0 ) { patch[f] = rBest; region = rBest; }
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
                    if( cap ) (*cap)[f] = 1;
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
            for( label p = 0; p < nPoints; ++p )
                if( phi[p] > 0 && raw[p] < GREAT ) maxMove[p] = min(0.5*phi[p], 0.3*hP[p]);
        for( size_t p = 0; p < onClipPlanes.size() && p < maxMove.size(); ++p )
            if( onClipPlanes[p] ) maxMove[p] = 0;
        // patches before the repair, so it never combines faces of two
        // patches into one (they are assigned again afterwards)
        std::vector<label> patchBefore;
        facePatches(patchBefore);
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
        rsCut.convexBoundaryCombines = offsetLayers;
        rsCut.keepSharpEdges = recoverSharpEdges_ && !offsetLayers;
        repairCutMeshLocal(P, nf, nfOwn, nfNei, nfBoundary, nNewCells, maxMove, rsCut, st, &patchBefore, nullptr, &absorbInto, &refVol);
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
    }

    // (again after the repair: a merge can bring such a face to light)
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
        std::vector<label> region(nNewCells);
        std::iota(region.begin(), region.end(), 0);
        std::function<label(label)> top = [&](label c) { while( region[c] != c ) { region[c] = region[region[c]]; c = region[c]; } return c; };
        for( size_t f = 0; f < nf.size(); ++f )
            if( !nfBoundary[f] )
            {
                const label a = top(nfOwn[f]), b = top(nfNei[f]);
                if( a != b ) region[max(a, b)] = min(a, b);
            }
        std::vector<scalar> size(nNewCells, 0);
        scalar total = 0;
        for( label c = 0; c < nNewCells; ++c )
        {
            const scalar v = c < label(refVol.size()) ? refVol[c] : scalar(1);
            size[top(c)] += v; total += v;
        }
        label main = 0, nRegions = 0;
        for( label c = 0; c < nNewCells; ++c )
            if( top(c) == c ) { ++nRegions; if( size[c] > size[main] || top(main) != main ) main = c; }
        if( nRegions > 1 )
        {
            std::vector<label> newId(nNewCells, -1);
            label n = 0, nGone = 0;
            scalar largestGone = 0;
            for( label c = 0; c < nNewCells; ++c )
            {
                if( top(c) == main ) newId[c] = n++;
                else { ++nGone; largestGone = max(largestGone, size[top(c)]); }
            }
            remapCells(nf, nfOwn, nfNei, nfBoundary, nNewCells, newId, n, nullptr, nullptr, &refVol);
            Info<< "Cut cells: " << nGone << " cells in " << nRegions - 1 << " regions that are not joined to the main flow"
                << " region removed (the largest of them " << 100*largestGone/max(total, VSMALL) << " % of the mesh by the volume of"
                << " their grid cells): pockets inside overlapping bodies, closed cavities" << endl;
            if( largestGone > 0.05*total )
                Info<< "Cut cells: WARNING: a region of " << 100*largestGone/max(total, VSMALL) << " % of the mesh was removed because no"
                    << " face joins it to the main flow region. If the case is meant to have several separate flow regions, set"
                    << " cutCell/keepDisconnectedRegions yes." << endl;
        }
    }

    // boundary faces take the patch of the nearest surface triangle
    const label nPatches = surf.patches().size();
    patchNames.setSize(nPatches);
    forAll(surf.patches(), pI) patchNames[pI] = surf.patches()[pI].name();
    facePatches(nfPatch, &capFace);
}
