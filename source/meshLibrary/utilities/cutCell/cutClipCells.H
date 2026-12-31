/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 3a of cutCellMesher::cut(): the cut itself. Where every grid edge is cut
    (and, with cutCell/cutThinParts, where an edge enters and leaves a part thinner
    than the cell), and every grid face clipped once: into what is left of it in
    the fluid, or into two pieces where a thin part crosses it.

    Included by cutCellMesher.C (at namespace level). Reads the surface data and
    the grid with its distance field; starts the cut mesh's points (the grid's,
    then the cut points) and fills its clipped faces.
\*---------------------------------------------------------------------------*/

// the two cut points of one edge: the solid lies between them
bool cutCellMesher::cutMeshData::thinPair(const label u, const label v) const
{
    return u >= thinFirst && u < thinEnd && v >= thinFirst && v < thinEnd
        && (u - thinFirst)/2 == (v - thinFirst)/2;
}


void cutCellMesher::cutClipCells(const surfaceData& surface, const gridData& grid, cutMeshData& cutMesh)
{
    // reads
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;
    const bool offsetLayers = surface.offsetLayers;
    const label nClipPlanes = surface.nClipPlanes;
    const boolList& cutRegion = surface.cutRegion;
    const boolList& layeredRegion = surface.layeredRegion;
    const std::vector<scalar>& thick = surface.thick;
    const pointFieldPMG& points = grid.points;
    const faceListPMG& faces = grid.faces;
    const label nFaces = grid.nFaces;
    const std::vector<scalar>& hP = grid.hP;
    const std::vector<scalar>& phi = grid.phi;
    // fills
    std::vector<point>& P = cutMesh.P;
    std::vector<poly>& clipped = cutMesh.clipped;
    std::map<label, poly>& clipped2 = cutMesh.clipped2;
    label& nClampedCuts = cutMesh.nClampedCuts;
    label& nThinEdges = cutMesh.nThinEdges;
    label& nThinOdd = cutMesh.nThinOdd;
    label& nThinFaces = cutMesh.nThinFaces;
    label& nCutFaces = cutMesh.nCutFaces;
    label& nLineFaces = cutMesh.nLineFaces;

    sectionTimer sub_;
    sub_.next("  clip: numbering of cut edges");
    // ---- edge cut points (shared by every face using the edge)
    copyList(P, points);
    keyNumbers cutOf;
    // where the surface crosses the edge from a (inside, phi > 0) to b
    // (outside, phi < 0); only reads, so the edges are done in parallel
    // the level set that is cut: the signed distance to the surface or,
    // with offset layers, the smaller of that and the distance to the
    // layers' outer edge
    auto levelSet = [&](const point& x) -> scalar
    {
        point nr; label tri;
        const scalar sd = surface.rawSigned(x, nr, tri);
        if( !offsetLayers || sd >= GREAT ) return sd;
        // behind a layered wall the value continues from the layer side
        // (minus the thickness at the wall, not zero): a value near zero
        // there would pass for the crossing
        // (not where the layers have thinned to nothing: the wall itself is the crossing there)
        if( sd <= 0 )
            return (tri >= 0 && layeredRegion[surf[tri].region()] && !surface.thinnedOut(nr, surf[tri].region(), tri))
                 ? sd - thick[surf[tri].region()] : sd;
        label pl = -1;
        const scalar b = surface.layerDistance(x, tri, sd, nr, pl);
        return pl >= 0 ? min(sd, b) : sd;
    };
    auto cutPosition = [&](const label a, const label b, label& nClamped) -> point
    {
        // The level set at the point at fraction t of the edge, the point
        // always made as P[a] + t*(P[b] - P[a]). The search below asks for
        // the same t more than once (the ends of the bracket, the point it
        // ends at): the last few values are kept by t, bit for bit, so a
        // repeated question costs nothing and has the very same answer.
        scalar memoT[8], memoF[8];
        label nMemo = 0;
        auto levelAt = [&](const scalar t) -> scalar
        {
            const label n = min(nMemo, label(8));
            for( label k = 0; k < n; ++k )
                if( std::memcmp(&memoT[k], &t, sizeof(scalar)) == 0 ) return memoF[k];
            const scalar f = levelSet(P[a] + t*(P[b] - P[a]));
            memoT[nMemo % 8] = t; memoF[nMemo % 8] = f; ++nMemo;
            return f;
        };
        // regula falsi (Illinois) on the true signed distance along the edge
        scalar ta = 0, tb = 1, fa = phi[a], fb = phi[b];
        scalar t = fa/(fa - fb);
        for( label it2 = 0; it2 < 6; ++it2 )
        {
            scalar fx = levelAt(t);
            if( fx >= GREAT ) break;
            if( mag(fx) < 1e-9*max(hP[a], SMALL) ) break;
            if( (fx > 0) == (fa > 0) ) { ta = t; fa = fx; fb *= 0.5; }
            else { tb = t; fb = fx; fa *= 0.5; }
            t = ta + (tb - ta)*fa/(fa - fb);
            t = min(max(t, ta), tb);
        }
        // Not there yet (next to a sharp edge the distance along the grid
        // edge has a kink, and where the edge runs on beside the wall it
        // has crossed, the distance is level): close in on the crossing from
        // both sides, by the parabola through the last three points where it
        // can be trusted and by halves where not (Chandrupatla 1997). (By
        // halves alone, three edges of a car's mesh in five took twenty
        // distances each, two thirds of the time.) (The search for the nearest point
        // below went the wrong way along such a level stretch and left the
        // cut point up to 0.18 of the cell inside the solid.)
        {
            const scalar edgeLen = mag(P[b] - P[a]);
            scalar fx = levelAt(t);
            // (the ends of the bracket only where the point is not on the
            // surface: an end not moved is a search of its own, and most
            // edges are done by then)
            const bool off = fx < GREAT && mag(fx) > 1e-6*edgeLen;
            const scalar fl = off ? levelAt(ta) : GREAT, fr = off ? levelAt(tb) : GREAT;
            if( off && fl < GREAT && fr < GREAT && fl > 0 && fr < 0 )
            {
                scalar x1 = ta, f1 = fl, x2 = tb, f2 = fr, share = fl/(fl - fr);
                bool found = false;
                for( label it2 = 0; it2 < 60 && mag(x2 - x1) > 1e-9; ++it2 )
                {
                    const scalar least = min(scalar(0.5), 0.5e-9/mag(x2 - x1));
                    t = x1 + min(max(share, least), 1 - least)*(x2 - x1);
                    fx = levelAt(t);
                    if( fx >= GREAT ) break;
                    scalar x3 = x1, f3 = f1;
                    if( (fx > 0) != (f1 > 0) ) { x3 = x2; f3 = f2; x2 = x1; f2 = f1; }
                    x1 = t; f1 = fx;
                    if( (found = mag(fx) <= 1e-10*edgeLen) ) break;
                    const scalar xi = (x1 - x2)/(x3 - x2), ph = (f1 - f2)/(f3 - f2);
                    share = sqr(ph) < xi && sqr(1 - ph) < 1 - xi
                          ? f1/(f2 - f1)*f3/(f2 - f3) + (x3 - x1)/(x2 - x1)*f1/(f3 - f1)*f2/(f3 - f2)
                          : 0.5;
                }
                if( !found ) t = 0.5*(x1 + x2);
            }
        }
        // never closer to an end than half the push distance: where the
        // octree and the surface disagree about a side (thin parts, open
        // seams) the root search can run to an end and leave a zero-length edge
        const scalar tMin = max(scalar(1e-6), 0.5*snapFraction_);
        {
            // if the search did not land on the surface (the octree and the
            // surface disagree about a side), take the point of the edge
            // closest to the surface instead (golden section on the distance).
            // A crossing found nearer an end than tMin is taken tMin from that
            // end, as near it as allowed: the search below is for an edge whose
            // crossing was not found, and it starts from the best of 17 points
            // along the edge. (Begun on the whole edge it can end at the wrong
            // end of it: where the layers end at a wall without layers, a cut
            // point 9 mm off a far field, the crossing 4 mm from the far end of
            // a grid edge of 45 mm; a corner of a bar's wall 3.4 mm inside the
            // bar, the crossing 0.6 mm from the near end of one of 15 mm.)
            const scalar edgeLen = mag(P[b] - P[a]);
            const scalar dt = levelAt(t);
            const bool landed = dt < GREAT && mag(dt) <= 1e-3*edgeLen;
            const scalar dx = levelAt(min(max(t, tMin), 1 - tMin));
            if( landed && !(t > tMin && t < 1 - tMin) ) ++nClamped;
            else if( !(t > tMin && t < 1 - tMin) || dx >= GREAT || mag(dx) > 1e-3*edgeLen )
            {
                ++nClamped;
                auto dist = [&](const scalar s) { return mag(levelAt(s)); };
                scalar lo = tMin, hi = 1 - tMin;
                {
                    // (the best of 17 points, then between its neighbours)
                    const label nS = 16;
                    label bestS = 0; scalar bestD = GREAT;
                    for( label s = 0; s <= nS; ++s )
                    {
                        const scalar ds = dist(tMin + (1 - 2*tMin)*s/nS);
                        if( ds < bestD ) { bestD = ds; bestS = s; }
                    }
                    lo = tMin + (1 - 2*tMin)*max(bestS - 1, label(0))/nS;
                    hi = tMin + (1 - 2*tMin)*min(bestS + 1, nS)/nS;
                }
                const scalar g = 0.5*(std::sqrt(5.0) - 1);
                scalar x1 = hi - g*(hi - lo), x2 = lo + g*(hi - lo);
                scalar f1 = dist(x1), f2 = dist(x2);
                for( label it3 = 0; it3 < 24; ++it3 )
                {
                    if( f1 < f2 ) { hi = x2; x2 = x1; f2 = f1; x1 = hi - g*(hi - lo); f1 = dist(x1); }
                    else { lo = x1; x1 = x2; f1 = f2; x2 = lo + g*(hi - lo); f2 = dist(x2); }
                }
                t = 0.5*(lo + hi);
            }
        }
        t = min(max(t, tMin), 1 - tMin);
        return P[a] + t*(P[b] - P[a]);
    };
    // the cut edges, numbered in the order the faces meet them
    std::vector<std::pair<label, label>> cutEdges;
    typedef std::pair<label, label> twoPoints;
    const auto keyOfEdge = [](const twoPoints& e) { return edgeKey(e.first, e.second); };
    const label firstCut = P.size();
    cutOf.make(nFaces, cutEdges, [&](const label fI, std::vector<twoPoints>& mine)
    {
        const face& f = faces[fI];
        forAll(f, i)
        {
            label a = f[i], b = f.nextLabel(i);
            const bool ia = phi[a] >= 0, ib = phi[b] >= 0;
            if( ia == ib ) continue;
            if( !ia ) std::swap(a, b);
            if( phi[a] == 0 ) continue;
            mine.push_back(twoPoints(a, b));
        }
    }, keyOfEdge);
    sub_.next("  clip: cut positions");
    {
        std::vector<point> cutPts(cutEdges.size());
        const label nCutEdges = cutEdges.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nClampedCuts)
        # endif
        for( label e = 0; e < nCutEdges; ++e )
            cutPts[e] = cutPosition(cutEdges[e].first, cutEdges[e].second, nClampedCuts);
        P.insert(P.end(), cutPts.begin(), cutPts.end());
    }
    auto cutPoint = [&](const label a, const label b) -> label
    {
        // a inside (phi >= 0), b outside (phi < 0)
        return phi[a] == 0 ? a : firstCut + cutOf.find(edgeKey(a, b));
    };

    // ---- thin parts (cutCell/cutThinParts): a grid edge with both ends in
    // the fluid that enters the solid and leaves it again. The distance
    // field at the grid points does not see such a part (a plate or a
    // trailing edge thinner than the cell): it was left out of the mesh, or
    // left in pieces where a grid point happened to lie inside it. Here the
    // edge is cut against the triangles themselves: two cut points, where it
    // enters and where it leaves.
    // per edge (lower label, higher label): the cut point nearer the lower
    // label and the one nearer the higher
    std::unordered_map<unsigned long long, std::pair<label, label>> thinCutOf;
    sub_.next("  clip: thin parts");
    cutMesh.thinFirst = P.size();      // the thin cut points follow, in pairs
    // The offset surface has no triangle intersections in general.
    // On a recovered bare taper both cuts lie on the input, and so they do
    // on walls that have no layers. Where a wall has them the cut is where
    // the edge meets their outer edge, looked for before the wall
    // (cutThinParts with offset layers: thinStacks).
    const bool taper = offsetLayers && !surface.taperPiece.empty();
    const bool thinStacks = offsetLayers && cutThinParts_;
    const auto layered = [&](const label r) { return r >= 0 && r < label(surface.layeredRegion.size()) && surface.layeredRegion[r]; };
    if( cutThinParts_ || taper )
    {
        std::vector<twoPoints> cand;
        keyNumbers().make(nFaces, cand, [&](const label fI, std::vector<twoPoints>& mine)
        {
            const face& f = faces[fI];
            forAll(f, i)
            {
                const label a = min(f[i], f.nextLabel(i)), b = max(f[i], f.nextLabel(i));
                if( !(phi[a] > 0 && phi[b] > 0) ) continue;
                const scalar L = mag(P[b] - P[a]);
                if( phi[a] >= L || phi[b] >= L ) continue;
                if( taper && !thinStacks && !surface.nearTaper(0.5*(P[a] + P[b]), 0.5*L) ) continue;
                mine.push_back(twoPoints(a, b));
            }
        }, keyOfEdge);
        const label nCand = cand.size();
        // per candidate: where it enters and leaves, as fractions of the
        // edge from its lower label (-1: it does not)
        std::vector<std::pair<scalar, scalar>> span(nCand, std::make_pair(scalar(-1), scalar(-1)));
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nThinOdd)
        # endif
        for( label e = 0; e < nCand; ++e )
        {
            const point& A = P[cand[e].first];
            const point& B = P[cand[e].second];
            const vector d = B - A;
            const scalar L = mag(d);
            // (the search keeps the triangles within half the box's width
            // of its centre: a cube round the edge)
            const point mid = 0.5*(A + B);
            vector shift = taper ? surface.taperShift(mid, L) : vector::zero;
            if( mag(shift & d) > 1e-8*L*mag(shift) ) shift = vector::zero;
            const vector half(0.501*L, 0.501*L, 0.501*L);
            const boundBox bb(mid + shift - half, mid + shift + half);
            DynList<label> tris;
            octree_.findTrianglesInBox(bb, tris);
            std::vector<std::pair<scalar, char>> hit;       // where, and whether that wall has layers
            forAll(tris, i)
            {
                const label t = tris[i];
                if( t < 0 || t >= nTri ) continue;
                if( nClipPlanes && !cutRegion[surf[t].region()] ) continue;
                // segment against triangle (Moller and Trumbore)
                const point& v0 = sp[surf[t][0]];
                const vector e1 = sp[surf[t][1]] - v0, e2 = sp[surf[t][2]] - v0;
                const vector pv = d ^ e2;
                const scalar det = e1 & pv;
                if( mag(det) <= 1e-12*L*mag(e1)*mag(e2) ) continue;     // parallel, or a triangle that is a line or a point
                const vector tv = A - v0 + shift;
                const scalar u = (tv & pv)/det;
                if( u < -1e-9 || u > 1 + 1e-9 ) continue;
                const vector qv = tv ^ e1;
                const scalar v = (d & qv)/det;
                if( v < -1e-9 || u + v > 1 + 1e-9 ) continue;
                const scalar s = (e2 & qv)/det;
                if( s > 0 && s < 1 ) hit.push_back(std::make_pair(s, char(layered(surf[t].region()))));
            }
            if( hit.size() < 2 ) continue;
            std::sort(hit.begin(), hit.end());
            // a crossing on the edge between two triangles is found twice
            std::vector<scalar> h;
            for( const auto& s : hit ) if( h.empty() || s.first - h.back() > 1e-7 ) h.push_back(s.first);
            if( h.size() < 2 ) continue;
            if( h.size() % 2 ) { ++nThinOdd; continue; }
            // Never join unrelated intervals or cut a nonzero stack.
            // A zero or negative held endpoint already took the normal
            // cut path, so it cannot acquire a second pair here.
            if( offsetLayers && !thinStacks && (!taper || h.size() != 2 || !surface.bareTaper(A + h.front()*d)
                         || !surface.bareTaper(A + h.back()*d)) ) continue;
            // solid between the first two crossings and between the last two
            if( levelSet(A + 0.5*(h[0] + h[1])*d) >= 0 ) continue;
            if( levelSet(A + 0.5*(h[h.size() - 2] + h.back())*d) >= 0 ) continue;
            // (the outer edge of the layers lies between the end of the grid edge, in the flow, and the wall)
            const auto outerEdge = [&](scalar out, scalar in)
            {
                for( label i = 0; i < 40; ++i )
                {
                    const scalar mid = 0.5*(out + in);
                    (levelSet(A + mid*d) > 0 ? out : in) = mid;
                }
                return 0.5*(out + in);
            };
            const bool first = thinStacks && hit.front().second, last = thinStacks && hit.back().second;
            span[e] = std::make_pair(first ? outerEdge(0, h.front()) : h.front(), last ? outerEdge(1, h.back()) : h.back());
        }
        for( label e = 0; e < nCand; ++e )
        {
            if( span[e].first < 0 ) continue;
            // Appending the first crossing can reallocate P before the second.
            const point A = P[cand[e].first];
            const vector d = P[cand[e].second] - A;
            const label p0 = P.size();
            P.push_back(A + span[e].first*d);
            P.push_back(A + span[e].second*d);
            thinCutOf[edgeKey(cand[e].first, cand[e].second)] = std::make_pair(p0, p0 + 1);
            ++nThinEdges;
        }
    }
    cutMesh.thinEnd = P.size();
    // the second part of a face that a thin part cuts in two

    sub_.next("  clip: faces");
    // ---- clip every face once
    // (each face on its own: only reads, so the faces are done in parallel;
    // the counts are integers and the second parts go into a map by face)
    clipped.resize(nFaces);
    label nCutF = 0, nLineF = 0, nThinF = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024) reduction(+ : nCutF, nLineF, nThinF)
    # endif
    for( label fI = 0; fI < nFaces; ++fI )
    {
        const face& f = faces[fI];
        bool anyOut = false, anyIn = false, anyThin = false;
        forAll(f, i) (phi[f[i]] < 0 ? anyOut : anyIn) = true;
        if( !thinCutOf.empty() )
            forAll(f, i)
                if( phi[f[i]] > 0 && phi[f.nextLabel(i)] > 0 && thinCutOf.count(edgeKey(f[i], f.nextLabel(i))) )
                { anyThin = true; break; }
        if( !anyOut && !anyThin ) { clipped[fI].assign(f.begin(), f.end()); continue; }
        if( !anyIn ) continue;
        ++nCutF;
        // what is left of the face, walking round it; gap: the positions in
        // out after which the walk passes through the solid
        poly out;
        std::vector<label> gap;
        forAll(f, i)
        {
            const label a = f[i], b = f.nextLabel(i);
            const bool ia = phi[a] >= 0, ib = phi[b] >= 0;
            if( ia ) out.push_back(a);
            if( ia && !ib ) { out.push_back(cutPoint(a, b)); gap.push_back(out.size() - 1); }
            else if( !ia && ib ) out.push_back(cutPoint(b, a));
            else if( anyThin && phi[a] > 0 && phi[b] > 0 )
            {
                const auto it = thinCutOf.find(edgeKey(a, b));
                if( it == thinCutOf.end() ) continue;
                out.push_back(a < b ? it->second.first : it->second.second);
                gap.push_back(out.size() - 1);
                out.push_back(a < b ? it->second.second : it->second.first);
            }
        }
        scalar hMin = GREAT;
        forAll(f, i) hMin = min(hMin, hP[f[i]]);
        // a chain of points as a face: empty if it is a line (points along
        // an edge, e.g. the extra points of a refinement-level change): no
        // area, so the face is gone on both sides and each cell closes along
        // that line
        auto asFace = [&](const poly& chain) -> poly
        {
            poly clean;
            for( const label v : chain )
                if( clean.empty() || clean.back() != v ) clean.push_back(v);
            while( clean.size() > 1 && clean.front() == clean.back() ) clean.pop_back();
            if( clean.size() < 3 ) return poly();
            vector a; point ctr;
            polyGeometry(clean, P, a, ctr);
            if( mag(a) < 1e-8*sqr(hMin) ) { ++nLineF; return poly(); }
            return clean;
        };
        // A thin part that crosses the whole face leaves two separate
        // pieces of it, one on either side: the walk passes through the
        // solid twice, and the solid lies between the two chains. (Two
        // corners of the face cut off separately also give two passes, but
        // then the fluid lies between them and the face stays in one piece.)
        if( gap.size() == 2 && (anyThin || cutThinParts_ || taper) )
        {
            const label n = out.size();
            poly A, B;
            for( label k = (gap[0] + 1) % n; ; k = (k + 1) % n ) { A.push_back(out[k]); if( k == gap[1] ) break; }
            for( label k = (gap[1] + 1) % n; ; k = (k + 1) % n ) { B.push_back(out[k]); if( k == gap[0] ) break; }
            const point mid = 0.25*(P[A.front()] + P[A.back()] + P[B.front()] + P[B.back()]);
            // A hanging grid point can be inside the solid even when no
            // single edge has two hits. Test the material between the
            // two chains, before they close as one diagonal fluid cell.
            if( levelSet(mid) < 0 && (!offsetLayers || thinStacks || (taper && surface.bareTaper(mid))) )
            {
                clipped[fI] = asFace(A);
                const poly fb = asFace(B);
                if( clipped[fI].empty() ) clipped[fI] = fb;
                else if( !fb.empty() )
                {
                    # ifdef USE_OMP
                    # pragma omp critical(cutClipSecondParts)
                    # endif
                    clipped2[fI] = fb;
                    ++nThinF;
                }
                continue;
            }
        }
        clipped[fI] = asFace(out);
    }
    nCutFaces += nCutF;
    nLineFaces += nLineF;
    nThinFaces += nThinF;
}
