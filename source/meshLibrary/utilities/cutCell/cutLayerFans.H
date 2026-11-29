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
    const auto& keH = surface.keH; const auto& keLineTotal = surface.keLineTotal;
    const auto& keLineStep = surface.keLineStep; const auto& keLineCorner0 = surface.keLineCorner0;
    const auto& keLineCorner1 = surface.keLineCorner1; const auto& keAxis = surface.keAxis;
    const auto& kePhi = surface.kePhi; const auto& keBands = surface.keBands;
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
        // for the fans in blocks: the place a point was made for, along the
        // edge (on a plane across it) and round it (on a ray). The point
        // itself is moved a little afterwards; the block a face belongs to
        // goes by these.
        std::unordered_map<label, scalar> nominalT, nominalA;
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
        label nFanCuts = 0, nFanSnapped = 0, nFanSplits = 0, nFanMoved = 0, nFanMovedBack = 0;
        // the points moved out onto the layers' outer edge, with where they were made
        std::vector<std::pair<label, point>> fanMoved;
        bool anyFanEdge = false;
        for( const char c : keFan ) if( c ) anyFanEdge = true;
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
            // Pass 3, round edges that do not run along the grid: the faces
            // of the fan are also cut by planes across the edge, about a cell
            // apart. The wedges between two such planes and two rays are
            // then built as one block (cutLayerColumns.H): every face
            // between two blocks lies in a ray or in a plane across the edge.
            // (Each wedge on its own has faces that run obliquely along the
            // edge, and near the edge its cells are needles sheared along it.)
            // Passes 11 to 13, the same edges: more rays inside the fan, so
            // that no block turns by more than 45 degrees.
            std::unordered_map<unsigned long long, label> stationId;
            // (Pass 4: the planes of the line at the edge's other end, where
            // an edge of a face runs from one line's fan to another's, across
            // a corner.)
            for( const int pass : {0, 1, 2} )
            {
                const label nF = nf.size();
                std::vector<label> seg(P.size(), -1);
                {
                    std::vector<char> isCap(P.size(), 0);
                    for( label f = 0; f < nF; ++f )
                        if( capFace[f] ) for( const label v : nf[f] ) isCap[v] = 1;
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
                    # endif
                    for( label v = 0; v < label(P.size()); ++v )
                    {
                        if( !isCap[v] ) continue;
                        point E;
                        const label e = knifeNear(P[v], E);
                        if( e >= 0 && mag(P[v] - E) <= keCell ) seg[v] = e;
                    }
                }
                std::unordered_map<label, std::vector<label>> facesAt;
                for( label f = 0; f < nF; ++f )
                    for( const label v : nf[f] ) if( seg[v] >= 0 ) facesAt[v].push_back(f);

                // where an edge crosses the ray: valid if the crossing lies in the fan's own
                // reach, on the flow side, and its nearest wall point is on the sharp edge
                // (stationFoot: for a crossing with a plane across the edge, the point where
                // that plane meets the edge: the foot of every point in the plane, so the
                // face between two blocks is flat down to the edge)
                struct crossing { label a, b; scalar t; point x, foot; vector r; label line; bool atStation; point stationFoot; scalar snap;
                                  bool block; scalar place; };
                std::vector<crossing> found;
                std::unordered_map<unsigned long long, char> seen;
                for( label f = 0; f < nF; ++f )
                {
                    if( !capFace[f] ) continue;
                    const poly& L = nf[f];
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label a = L[i], b = L[(i + 1) % L.size()];
                        if( !seen.emplace(edgeKey(a, b), 1).second ) continue;
                        label e = seg[a] >= 0 ? seg[a] : seg[b];
                        if( pass == 4 )
                        {
                            if( seg[a] < 0 || seg[b] < 0 || keLine[seg[a]] == keLine[seg[b]] ) continue;
                            e = seg[b];
                        }
                        // (the fans in blocks are cut further down, by stored coordinates)
                        if( e < 0 || keFan[e] != 1 || (pass == 2 && !keBisect[e]) ) continue;
                        vector ra, rb;
                        scalar ga, gb;
                        label station = -1;
                        scalar place = 0;                    // the angle of the ray, or the place of the plane along the line
                        point stationFoot = Zero;
                        vector rayDir = vector::zero;
                        if( pass < 3 ) { ga = rayValue(P[a], e, pass, ra); gb = rayValue(P[b], e, pass, rb); place = pass == 1 ? kePhi[e] : 0; }
                        else if( pass > 10 )
                        {
                            const label m = pass - 10;
                            if( m >= keBands[e] ) continue;
                            const scalar alpha = m*kePhi[e]/scalar(keBands[e]);
                            place = alpha;
                            rayDir = std::cos(alpha)*keN1[e] + std::sin(alpha)*(keAxis[e] ^ keN1[e]);
                            const vector across = keAxis[e] ^ rayDir;
                            rayValue(P[a], e, 0, ra); rayValue(P[b], e, 0, rb);
                            ga = ra & across; gb = rb & across;
                        }
                        else
                        {
                            const label line = keLine[e];
                            const scalar step = keLineStep[line], len = keLineLength[line];
                            scalar ta = surface.lineParam(e, P[a]), tb = surface.lineParam(e, P[b]);
                            if( len > 0 && mag(ta - tb) > 0.5*len ) { if( ta < tb ) ta += len; else tb += len; }
                            const label k = label(std::floor(0.5*(ta + tb)/step + 0.5));
                            // (an open line has a plane at an end only where it ends in a corner)
                            const label nSteps = max(label(1), label(std::floor(keLineTotal[line]/step + 0.5)));
                            if( len <= 0 && (k < 0 || k > nSteps || (k == 0 && !keLineCorner0[line]) || (k == nSteps && !keLineCorner1[line])) ) continue;
                            ga = ta - k*step; gb = tb - k*step;
                            const label nK = max(label(1), label(std::floor(keLineTotal[line]/step + 0.5)));
                            const unsigned long long key = (static_cast<unsigned long long>(line) << 32)
                                                         | static_cast<unsigned long long>(len > 0 ? k % nK : k);
                            const auto ins = stationId.emplace(key, label(keLineLength.size() + stationId.size()));
                            station = ins.first->second;
                            stationFoot = surface.linePoint(line, k*step);
                            place = k*step;
                        }
                        if( ga*gb >= 0 ) continue;
                        crossing c;
                        c.a = a; c.b = b; c.t = ga/(ga - gb);
                        c.x = P[a] + c.t*(P[b] - P[a]);
                        vector rc;
                        rayValue(c.x, e, min(pass, 2), rc);
                        const scalar dist = mag(rc);
                        const label ec = knifeNear(c.x, c.foot);
                        if( ec < 0 || keFan[ec] != 1 || dist < VSMALL || dist > 1.5*surface.edgeLimit(c.foot, maxThick) ) continue;
                        if( pass == 0 && (rc & keN1[e]) < 0.5*dist ) continue;
                        if( pass == 1 && (rc & keN2[e]) < 0.5*dist ) continue;
                        if( pass == 2 && ((rc & keS1[e]) > 1e-6*dist || (rc & keS2[e]) > 1e-6*dist) ) continue;
                        if( pass > 10 && (rc & rayDir) < 0.5*dist ) continue;
                        point nl; scalar d2; label t2, region;
                        octree_.findNearestSurfacePoint(nl, d2, t2, region, c.x, 10, true, &layeredRegion);
                        if( region < 0 || mag(nl - c.foot) > 0.1*dist ) continue;
                        c.r = rc/dist;
                        c.line = (pass == 3 || pass == 4) ? station : keLine[e];
                        c.atStation = pass == 3 || pass == 4;
                        // (a fan in blocks is cut exactly, an existing point taken only within a
                        // hundredth of a cell: a small face is no harm inside a block, but a point
                        // taken from beside a ray or plane kinks that line, and where two such
                        // lines cross the kinks leave small faces between the wrong blocks)
                        c.snap = keFan[e] == 2 ? min(scalar(0.45), 0.01*keH[e]/max(mag(P[a] - P[b]), VSMALL)) : snapT;
                        c.block = keFan[e] == 2;
                        c.place = place;
                        c.stationFoot = stationFoot;
                        found.push_back(c);
                    }
                }
                // a crossing close to an end of its edge takes that point for the ray
                // (onRay: the line of sharp edges whose ray it is, + 1)
                std::vector<label> onRay(P.size(), 0);
                for( const crossing& c : found )
                {
                    const label v = c.t < c.snap ? c.a : (c.t > 1 - c.snap ? c.b : -1);
                    if( v < 0 || onRay[v] ) continue;
                    onRay[v] = c.line + 1;
                    if( c.block ) { if( c.atStation ) nominalT[v] = c.place; else nominalA[v] = c.place; }
                    point E;
                    if( c.atStation ) forcedFoot[v] = c.stationFoot;
                    else if( (!c.block || !forcedFoot.count(v)) && knifeNear(P[v], E) >= 0 ) forcedFoot[v] = E;
                    ++nFanSnapped;
                }
                // the others get a point, in every face at that edge
                for( const crossing& c : found )
                {
                    // (not where an end of the edge was taken for a ray. For a fan in blocks: for
                    // this same ray or plane; taken for another one, the edge is still cut here.
                    // The ordinary fans keep their rule, any ray: cutting on at a corner where two
                    // lines' rays meet left an open cell on a plate and on a box at the domain's wall.)
                    if( c.block ? (onRay[c.a] == c.line + 1 || onRay[c.b] == c.line + 1) : (onRay[c.a] || onRay[c.b]) ) continue;
                    // the faces at the edge, and where the point goes in each
                    std::vector<std::pair<label, label>> at;
                    {
                        const auto it = facesAt.find(seg[c.a] >= 0 ? c.a : c.b);
                        if( it != facesAt.end() )
                            for( const label f : it->second )
                            {
                                const poly& L = nf[f];
                                for( size_t i = 0; i < L.size(); ++i )
                                {
                                    const label u = L[i], w = L[(i + 1) % L.size()];
                                    if( (u == c.a && w == c.b) || (u == c.b && w == c.a) ) { at.push_back(std::make_pair(f, label(i + 1))); break; }
                                }
                            }
                    }
                    // The crossing lies on a straight edge of the outer-edge
                    // faces, inside the rounded outer edge they stand for
                    // (round a thin edge that is a few faces only): the wedges
                    // of the fan would have sides of unequal length and lean.
                    // The point goes out along the ray onto the layers' outer
                    // edge itself, within the plane of the grid face its edge
                    // lies in, so that face stays flat.
                    point x = c.x;
                    {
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
                                fanMoved.push_back(std::make_pair(label(P.size()), c.x));
                            }
                        }
                    }
                    const label nw = P.size();
                    P.push_back(x);
                    onRay.push_back(c.line + 1);
                    if( c.block ) { if( c.atStation ) nominalT[nw] = c.place; else nominalA[nw] = c.place; }
                    {
                        point E;
                        forcedFoot[nw] = c.atStation ? c.stationFoot : (knifeNear(x, E) >= 0 ? E : c.foot);
                    }
                    ++nFanCuts;
                    for( const auto& fi : at ) nf[fi.first].insert(nf[fi.first].begin() + fi.second, nw);
                }
                // a face a ray enters and leaves once is divided along it;
                // one face may be crossed by the rays of several edges (a
                // thin plate's edge is two sharp edges side by side)
                for( label f = 0; f < label(nf.size()); ++f )
                {
                    if( !capFace[f] ) continue;
                    for( label again = 0; again < 8; ++again )
                    {
                        const poly L = nf[f];
                        const label n = L.size();
                        label i0 = -1, i1 = -1;
                        for( label i = 0; i < n && i1 < 0; ++i )
                        {
                            if( !onRay[L[i]] ) continue;
                            label j = -1, cnt = 0;
                            for( label k = 0; k < n; ++k ) if( onRay[L[k]] == onRay[L[i]] ) { ++cnt; if( k != i ) j = k; }
                            if( cnt != 2 || j < i ) continue;
                            if( j - i < 2 || i + n - j < 2 ) continue;
                            i0 = i; i1 = j;
                        }
                        if( i1 < 0 ) break;
                        poly A(L.begin() + i0, L.begin() + i1 + 1), B(L.begin() + i1, L.end());
                        B.insert(B.end(), L.begin(), L.begin() + i0 + 1);
                        nf[f] = A;
                        nf.push_back(B); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                        nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                        ++nFanSplits;
                    }
                }
            }
            // ---- the fans in blocks
            bool anyBlockEdge = false;
            for( const char c : keFan ) if( c == 2 ) anyBlockEdge = true;
            label nBlockCuts = 0, nBlockSplits = 0, nBlockOnLine = 0;
            if( anyBlockEdge )
            {
                // whether line has a plane across it at step k (an open line: at its ends only in a corner)
                auto planeAt = [&](const label line, const label k) -> bool
                {
                    if( keLineLength[line] > 0 ) return true;
                    const label n = max(label(1), label(std::floor(keLineTotal[line]/keLineStep[line] + 0.5)));
                    return (k > 0 && k < n) || (k == 0 && keLineCorner0[line]) || (k == n && keLineCorner1[line]);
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
                        if( e < 0 || keFan[e] != 2 || mag(P[v] - E) > 2.5*surface.edgeLimit(E, maxThick) ) continue;
                        fanCoord c;
                        c.line = keLine[e]; c.e = e;
                        surface.fanPlace(e, P[v], c.a, c.t);
                        // close to a ray: on it; in the fan and close to a plane: on it
                        const scalar m = std::floor(c.a + 0.5);
                        if( m >= 0 && m <= keLineBands[c.line] && mag(c.a - m) < 0.04 ) { c.a = m; ++nBlockOnLine; }
                        // (a point over a wall up to a third of a band outside the fan: on the fan's
                        // first or last ray. Cut there instead, the strip between the ray and such a
                        // point is a column too narrow for layers, all along the fan.)
                        else if( c.a < 0 && c.a > -0.33 ) { c.a = 0; ++nBlockOnLine; }
                        else if( c.a > keLineBands[c.line] && c.a < keLineBands[c.line] + 0.33 ) { c.a = keLineBands[c.line]; ++nBlockOnLine; }
                        const scalar k = std::floor(c.t + 0.5);
                        if( c.a >= 0 && c.a <= keLineBands[c.line] && mag(c.t - k) < 0.05 && planeAt(c.line, label(k)) ) { c.t = k; ++nBlockOnLine; }
                        fanAt[v] = c;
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
                // a face that a line of the lattice crosses is divided along it. side(v): -1, 0 (on the
                // line), +1, or 9 for a point without a place on this line
                auto divideFaces = [&](const std::function<int(label, label&)>& side)
                {
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] ) continue;
                        for( label again = 0; again < 6; ++again )
                        {
                            const poly L = nf[f];
                            const label n = L.size();
                            std::vector<int> cls(n);
                            label line = -1;
                            bool ok = true, below = false, above = false;
                            for( label i = 0; i < n && ok; ++i )
                            {
                                label ln = -1;
                                cls[i] = side(L[i], ln);
                                if( cls[i] == 9 || (line >= 0 && ln != line) ) ok = false;
                                line = ln;
                                below = below || cls[i] < 0; above = above || cls[i] > 0;
                            }
                            if( !ok || !below || !above ) break;
                            // the run of points below the line, between two points on it
                            label p = -1, q = -1, runs = 0;
                            for( label i = 0; i < n; ++i )
                            {
                                if( cls[i] == 0 && cls[(i + 1) % n] < 0 ) { p = i; ++runs; }
                                if( cls[i] == 0 && cls[(i + n - 1) % n] < 0 ) q = i;
                            }
                            if( runs != 1 || p < 0 || q < 0 || p == q ) break;
                            bool clean = true;                        // nothing above inside that run
                            for( label i = (p + 1) % n; i != q; i = (i + 1) % n ) if( cls[i] >= 0 ) { clean = false; break; }
                            if( !clean ) break;
                            poly A, B;
                            for( label i = p; ; i = (i + 1) % n ) { A.push_back(L[i]); if( i == q ) break; }
                            for( label i = q; ; i = (i + 1) % n ) { B.push_back(L[i]); if( i == p ) break; }
                            if( A.size() < 3 || B.size() < 3 || !mayDivide(f, L, A, B) ) break;
                            nf[f] = A;
                            nf.push_back(B); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                            nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                            ++nBlockSplits;
                            break;          // (one line at a time: the caller comes back for the next)
                        }
                    }
                };
                // the edges of the faces on the layers' outer edge whose two ends have a place on the same line
                auto forEdges = [&](const std::function<void(label, label, const fanCoord&, const fanCoord&)>& fn)
                {
                    std::unordered_map<unsigned long long, char> seen;
                    const label nF = nf.size();
                    std::vector<std::pair<label, label>> edges;
                    for( label f = 0; f < nF; ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly& L = nf[f];
                        for( size_t i = 0; i < L.size(); ++i )
                        {
                            const label a = L[i], b = L[(i + 1) % L.size()];
                            if( seen.emplace(edgeKey(a, b), 1).second ) edges.push_back(std::make_pair(a, b));
                        }
                    }
                    for( const auto& ab : edges )
                    {
                        const auto ia = fanAt.find(ab.first), ib = fanAt.find(ab.second);
                        if( ia == fanAt.end() || ib == fanAt.end() || ia->second.line != ib->second.line ) continue;
                        const fanCoord ca = ia->second, cb = ib->second;
                        fn(ab.first, ab.second, ca, cb);
                    }
                };
                // the two ends' places along a closed line, on the same turn
                auto sameTurn = [&](const label line, const scalar ta, scalar& tb)
                {
                    if( keLineLength[line] <= 0 ) return;
                    const scalar n = keLineLength[line]/keLineStep[line];
                    tb -= n*std::floor((tb - ta)/n + 0.5);
                };
                label maxBands = 0;
                for( label e = 0; e < label(keFan.size()); ++e ) if( keFan[e] == 2 ) maxBands = max(maxBands, keLineBands[keLine[e]]);
                // B: the rays
                for( label m = 0; m <= maxBands; ++m )
                {
                    gatherFaces();
                    forEdges([&](const label a, const label b, const fanCoord& ca, const fanCoord& cb)
                    {
                        if( m > keLineBands[ca.line] || (ca.a - m)*(cb.a - m) >= 0 ) return;
                        const scalar s = (ca.a - m)/(ca.a - cb.a);
                        const point x = P[a] + s*(P[b] - P[a]);
                        point E;
                        const label e2 = knifeNear(x, E);
                        const scalar dist = mag(x - E);
                        if( e2 < 0 || keFan[e2] != 2 || keLine[e2] != ca.line || dist < VSMALL || dist > 1.5*surface.edgeLimit(E, maxThick) ) return;
                        // (the first and last ray: where the fan begins, the nearest wall point is the edge itself)
                        // (within a quarter of the distance: the ray is the smoothed one, a few degrees
                        // off the normal of the facet at hand)
                        if( m == 0 || m == keLineBands[ca.line] )
                        {
                            point nl; scalar d2; label t2, region;
                            octree_.findNearestSurfacePoint(nl, d2, t2, region, x, 10, true, &layeredRegion);
                            if( region < 0 || mag(nl - E) > 0.25*dist ) return;
                        }
                        scalar tb = cb.t;
                        sameTurn(ca.line, ca.t, tb);
                        fanCoord c;
                        c.line = ca.line; c.e = e2; c.a = m; c.t = ca.t + s*(tb - ca.t);
                        const label nw = P.size();
                        P.push_back(x);
                        fanAt[nw] = c;
                        insertOnEdge(a, b, std::vector<label>(1, nw));
                        ++nBlockCuts;
                    });
                    divideFaces([&](const label v, label& line) -> int
                    {
                        const auto it = fanAt.find(v);
                        if( it == fanAt.end() ) return 9;
                        line = it->second.line;
                        return it->second.a < m ? -1 : (it->second.a > m ? 1 : 0);
                    });
                }
                // C: the planes across the edge, in the fan (between the first and the last ray)
                gatherFaces();
                forEdges([&](const label a, const label b, const fanCoord& ca, const fanCoord& cb)
                {
                    if( ca.a < 0 || cb.a < 0 || ca.a > keLineBands[ca.line] || cb.a > keLineBands[cb.line] ) return;
                    scalar tb = cb.t;
                    sameTurn(ca.line, ca.t, tb);
                    const scalar lo = min(ca.t, tb), hi = max(ca.t, tb);
                    std::vector<label> made;
                    std::vector<scalar> at;
                    for( label k = label(std::floor(lo)) + 1; k < hi; ++k )
                        if( k > lo && planeAt(ca.line, k) ) at.push_back(k);
                    if( at.empty() ) return;
                    if( tb < ca.t ) std::reverse(at.begin(), at.end());
                    for( const scalar k : at )
                    {
                        const scalar s = (k - ca.t)/(tb - ca.t);
                        const point x = P[a] + s*(P[b] - P[a]);
                        point E;
                        const label e2 = knifeNear(x, E);
                        if( e2 < 0 || keFan[e2] != 2 || mag(x - E) > 1.5*surface.edgeLimit(E, maxThick) ) continue;
                        fanCoord c;
                        c.line = ca.line; c.e = e2; c.t = k; c.a = ca.a + s*(cb.a - ca.a);
                        if( ca.a == cb.a ) c.a = ca.a;
                        const label nw = P.size();
                        P.push_back(x);
                        fanAt[nw] = c;
                        made.push_back(nw);
                        ++nBlockCuts;
                    }
                    if( !made.empty() ) insertOnEdge(a, b, made);
                });
                // (a face may be crossed by several planes: one division each time round)
                for( label round = 0; round < 4; ++round )
                {
                    const label before = nBlockSplits;
                    // (the general form above takes one line; here each face is divided at the lowest plane inside it)
                    for( label f = 0; f < label(nf.size()); ++f )
                    {
                        if( !capFace[f] ) continue;
                        const poly L = nf[f];
                        const label n = L.size();
                        bool ok = true;
                        label line = -1;
                        scalar t0 = 0, lo = GREAT, hi = -GREAT;
                        std::vector<scalar> ts(n);
                        for( label i = 0; i < n && ok; ++i )
                        {
                            const auto it = fanAt.find(L[i]);
                            if( it == fanAt.end() || (line >= 0 && it->second.line != line)
                             || it->second.a < 0 || it->second.a > keLineBands[it->second.line] ) { ok = false; break; }
                            line = it->second.line;
                            scalar t = it->second.t;
                            if( i == 0 ) t0 = t; else sameTurn(line, t0, t);
                            ts[i] = t; lo = min(lo, t); hi = max(hi, t);
                        }
                        if( !ok ) continue;
                        const scalar k = std::floor(lo) + 1;
                        if( !(k > lo && k < hi) ) continue;
                        std::vector<int> cls(n);
                        for( label i = 0; i < n; ++i ) cls[i] = ts[i] < k ? -1 : (ts[i] > k ? 1 : 0);
                        label p = -1, q = -1, runs = 0;
                        for( label i = 0; i < n; ++i )
                        {
                            if( cls[i] == 0 && cls[(i + 1) % n] < 0 ) { p = i; ++runs; }
                            if( cls[i] == 0 && cls[(i + n - 1) % n] < 0 ) q = i;
                        }
                        if( runs != 1 || p < 0 || q < 0 || p == q ) continue;
                        bool clean = true;
                        for( label i = (p + 1) % n; i != q; i = (i + 1) % n ) if( cls[i] >= 0 ) { clean = false; break; }
                        if( !clean ) continue;
                        poly A, B;
                        for( label i = p; ; i = (i + 1) % n ) { A.push_back(L[i]); if( i == q ) break; }
                        for( label i = q; ; i = (i + 1) % n ) { B.push_back(L[i]); if( i == p ) break; }
                        if( A.size() < 3 || B.size() < 3 || !mayDivide(f, L, A, B) ) continue;
                        nf[f] = A;
                        nf.push_back(B); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                        nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                        ++nBlockSplits;
                    }
                    if( nBlockSplits == before ) break;
                }
                // D: every point in the fan stands on the edge at its own place along it
                for( const auto& vc : fanAt )
                {
                    const fanCoord& c = vc.second;
                    if( c.a < 0 || c.a > keLineBands[c.line] ) continue;
                    forcedFoot[vc.first] = surface.linePoint(c.line, c.t*keLineStep[c.line]);
                }
                Info<< "Offset layers: fans in blocks round sharp edges that do not run along the grid: " << nBlockCuts
                    << " points made on rays and on planes across the edge, " << nBlockOnLine << " existing points put on one, "
                    << nBlockSplits << " faces divided (" << nBlockKeptWhole
                    << " of them with a piece that faces away from the cut cell outside)" << endl;
            }

            // A point moved out lies inside the cut cells that had it on
            // an edge. Where such a cell is the worse for it (a small cell,
            // or a small piece of a divided face beside the point, folds
            // over), its points go back to where they were made.
            nFanMoved = fanMoved.size();
            if( !fanMoved.empty() )
            {
                std::unordered_map<label, label> movedAt;
                for( label k = 0; k < label(fanMoved.size()); ++k ) movedAt[fanMoved[k].first] = k;
                std::unordered_map<label, std::vector<std::pair<label, bool>>> cellFaces;   // cell -> (face, as owner)
                for( label f = 0; f < label(nf.size()); ++f )
                {
                    if( !capFace[f] ) continue;
                    bool has = false;
                    for( const label v : nf[f] ) if( movedAt.count(v) ) { has = true; break; }
                    if( has && nfOwn[f] >= 0 ) cellFaces[nfOwn[f]];
                }
                for( label f = 0; f < label(nf.size()); ++f )
                {
                    auto io = cellFaces.find(nfOwn[f]);
                    if( io != cellFaces.end() ) io->second.push_back(std::make_pair(f, true));
                    if( nfNei[f] >= 0 )
                    {
                        auto in = cellFaces.find(nfNei[f]);
                        if( in != cellFaces.end() ) in->second.push_back(std::make_pair(f, false));
                    }
                }
                // the smallest pyramid from the cell's centre to a face, as a share of an even split of its volume
                auto worstPyramid = [&](const std::vector<std::pair<label, bool>>& faces) -> scalar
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
                };
                std::unordered_map<label, scalar> before;
                {
                    std::vector<point> now(fanMoved.size());
                    for( label k = 0; k < label(fanMoved.size()); ++k ) { now[k] = P[fanMoved[k].first]; P[fanMoved[k].first] = fanMoved[k].second; }
                    for( const auto& cf : cellFaces ) before[cf.first] = worstPyramid(cf.second);
                    for( label k = 0; k < label(fanMoved.size()); ++k ) P[fanMoved[k].first] = now[k];
                }
                std::vector<char> back(fanMoved.size(), 0);
                for( label round = 0; round < 8; ++round )
                {
                    label nBack = 0;
                    for( const auto& cf : cellFaces )
                    {
                        const scalar q = worstPyramid(cf.second);
                        if( q >= 0.1 || q >= before[cf.first] - 1e-9 ) continue;
                        for( const auto& fo : cf.second )
                            for( const label v : nf[fo.first] )
                            {
                                const auto im = movedAt.find(v);
                                if( im == movedAt.end() || back[im->second] ) continue;
                                back[im->second] = 1;
                                P[v] = fanMoved[im->second].second;
                                point E;
                                // (a point of a plane across the edge keeps that plane's foot)
                                if( !nominalT.count(v) && knifeNear(P[v], E) >= 0 ) forcedFoot[v] = E;
                                ++nBack;
                            }
                    }
                    nFanMovedBack += nBack;
                    if( !nBack ) break;
                }
            }
            Info<< "Offset layers: fans round sharp convex edges: " << nFanCuts << " points made on the layers' outer edge where"
                << " the rays of a fan cross it (square to each wall, and midway round a knife edge), " << nFanSnapped
                << " existing points taken for a ray, " << nFanSplits << " faces divided along a ray; " << nFanMoved
                << " of the new points moved out onto the layers' outer edge (" << nFanMovedBack
                << " put back, the cut cell there would fold)" << endl;
        }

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
            const label nF = nf.size();
            std::vector<label> seg(P.size(), -1);
            {
                std::vector<char> isCap(P.size(), 0);
                for( label f = 0; f < nF; ++f )
                    if( capFace[f] ) for( const label v : nf[f] ) isCap[v] = 1;
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
                # endif
                for( label v = 0; v < label(P.size()); ++v )
                {
                    if( !isCap[v] ) continue;
                    point E;
                    const label e = ridgeNear(P[v], E);
                    if( e >= 0 && mag(P[v] - E) <= 2.2*ceThick[e] + 1.5*ceH[e] ) seg[v] = e;
                }
            }
            std::unordered_map<label, std::vector<label>> facesAt;
            for( label f = 0; f < nF; ++f )
                for( const label v : nf[f] ) if( seg[v] >= 0 ) facesAt[v].push_back(f);
            struct crossing { label a, b; scalar t; point x, foot; label line; };
            std::vector<crossing> found;
            std::unordered_map<unsigned long long, char> seen;
            // CFMESH_LAYER_DEBUG: <file>.ridge, every outer-edge edge looked at and what became of it
            std::ofstream ridgeDbg;
            if( getenv("CFMESH_LAYER_DEBUG") ) ridgeDbg.open((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".ridge").c_str());
            auto ridgeNote = [&](const label a, const label b, const char* what)
            {
                if( !ridgeDbg.is_open() ) return;
                ridgeDbg << a << ' ' << b << ' ' << P[a].x() << ' ' << P[a].y() << ' ' << P[a].z() << ' '
                         << P[b].x() << ' ' << P[b].y() << ' ' << P[b].z() << ' ' << what << "\n";
            };
            for( label f = 0; f < nF; ++f )
            {
                if( !capFace[f] ) continue;
                const poly& L = nf[f];
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label a = L[i], b = L[(i + 1) % L.size()];
                    if( seg[a] < 0 && seg[b] < 0 ) continue;
                    if( !seen.emplace(edgeKey(a, b), 1).second ) continue;
                    point Em;
                    const label e = ridgeNear(0.5*(P[a] + P[b]), Em);
                    if( e < 0 ) { ridgeNote(a, b, "noEdge"); continue; }
                    vector t = ceB[e] - ceA[e];
                    t /= max(mag(t), VSMALL);
                    const vector ra = (P[a] - ceA[e]) - ((P[a] - ceA[e]) & t)*t;
                    const vector rb = (P[b] - ceA[e]) - ((P[b] - ceA[e]) & t)*t;
                    const scalar ga = ra & ceMid[e], gb = rb & ceMid[e];
                    if( ga*gb >= 0 ) { ridgeNote(a, b, "sameSide"); continue; }
                    crossing c;
                    c.a = a; c.b = b; c.t = ga/(ga - gb);
                    c.x = P[a] + c.t*(P[b] - P[a]);
                    const label e2 = ridgeNear(c.x, c.foot);
                    if( e2 < 0 || !overRidge(c.x, e2, c.foot) ) { ridgeNote(a, b, e2 < 0 ? "noEdgeAtCrossing" : "notOverRidge"); continue; }
                    if( nearKnife(c.foot, 2.5*ceThick[e2] + ceH[e2]) ) { ridgeNote(a, b, "nearKnife"); continue; }
                    // both ends in the corner as well (not a face that passes the edge's line behind a wall)
                    if( (ra & ceOut[e]) <= 0 || (rb & ceOut[e]) <= 0 ) { ridgeNote(a, b, "endBehindWall"); continue; }
                    c.line = ceLine[e2];
                    ridgeNote(a, b, "crossing");
                    found.push_back(c);
                }
            }
            // a crossing close to an end of its edge takes that point
            const scalar snapT = 0.15;
            std::vector<label> onRay(P.size(), 0);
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
            for( const crossing& c : found )
            {
                if( onRay[c.a] || onRay[c.b] ) continue;
                std::vector<std::pair<label, label>> at;
                const auto it = facesAt.find(seg[c.a] >= 0 ? c.a : c.b);
                if( it != facesAt.end() )
                    for( const label f : it->second )
                    {
                        const poly& L = nf[f];
                        for( size_t i = 0; i < L.size(); ++i )
                        {
                            const label u = L[i], w = L[(i + 1) % L.size()];
                            if( (u == c.a && w == c.b) || (u == c.b && w == c.a) ) { at.push_back(std::make_pair(f, label(i + 1))); break; }
                        }
                    }
                if( at.empty() ) continue;
                const label nw = P.size();
                P.push_back(c.x);
                onRay.push_back(c.line + 1);
                ridgeFoot[nw] = c.foot;
                ++nRidgeCuts;
                for( const auto& fi : at ) nf[fi.first].insert(nf[fi.first].begin() + fi.second, nw);
            }
            // a face the plane enters and leaves once is divided along it
            for( label f = 0; f < label(nf.size()); ++f )
            {
                if( !capFace[f] ) continue;
                for( label again = 0; again < 4; ++again )
                {
                    const poly L = nf[f];
                    const label n = L.size();
                    label i0 = -1, i1 = -1;
                    for( label i = 0; i < n && i1 < 0; ++i )
                    {
                        if( !onRay[L[i]] ) continue;
                        label j = -1, cnt = 0;
                        for( label k = 0; k < n; ++k ) if( onRay[L[k]] == onRay[L[i]] ) { ++cnt; if( k != i ) j = k; }
                        if( cnt != 2 || j < i ) continue;
                        if( j - i < 2 || i + n - j < 2 ) continue;
                        i0 = i; i1 = j;
                    }
                    if( i1 < 0 ) break;
                    poly A(L.begin() + i0, L.begin() + i1 + 1), B(L.begin() + i1, L.end());
                    B.insert(B.end(), L.begin(), L.begin() + i0 + 1);
                    nf[f] = A;
                    nf.push_back(B); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                    nfBoundary.push_back(nfBoundary[f]); nfPatch.push_back(nfPatch[f]); capFace.push_back(1);
                    ++nRidgeSplits;
                }
            }
            Info<< "Offset layers: sharp concave edges: " << nRidgeCuts << " points made on the layers' outer edge midway between"
                << " the two walls, " << nRidgeSnapped << " existing points taken, " << nRidgeSplits
                << " faces divided there; those points stand on the edge" << endl;
        }
    }
}
