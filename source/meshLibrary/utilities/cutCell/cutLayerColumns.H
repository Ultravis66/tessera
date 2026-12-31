/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 5 of cutCellMesher::cut(), with offset layers only: every boundary face on
    the layers' outer edge gets a column of layer cells down to the wall. Feet of the
    columns, fans round sharp edges, which columns are built with layers, as one cell
    or not at all, and the cells and faces themselves.

    Included by cutCellMesher.C (at namespace level); cut() calls it with offset
    layers. Reads the surface data; divides the faces of the layers' outer edge
    round sharp edges first (cutLayerFans), then adds the columns to the new
    mesh in cutMeshData (points, faces, cells).
\*---------------------------------------------------------------------------*/

//- One value for each face of the layers' outer edge, read and written by the number of the face in the
//  mesh. Of 35 million faces a million are of the outer edge: some forty lists as long as the mesh were
//  made and filled on one thread for them. at: the place of each face of the mesh here, for the faces
//  that are not of the outer edge n, the last value: what they all read. Never write to one of those.
template<class T>
struct outerValues
{
    const label* at;
    std::vector<T> values;
    outerValues(const rawList<label>& at_, const label n, const T& value = T()) : at(at_.data()), values(n + 1, value) {}
    T& operator[](const label f) { return values[at[f]]; }
    const T& operator[](const label f) const { return values[at[f]]; }
};


void cutCellMesher::cutLayerColumns(const surfaceData& surface, cutMeshData& cutMesh)
{
    // (CFMESH_TIMINGS=1 lists the time of each part)
    sectionTimer colPart_;
    colPart_.next("layer columns: hairs to the wall");
    // (finer parts of the three, for CFMESH_TIMINGS)
    sectionTimer colSub_;
    sectionTimer colFine_;          // (parts of the longer ones of those)
    colSub_.next("cols h: bridges, fans, cap points");
    // reads
    const triSurf& surf = surface.surf;
    const label nSurfPatches = surface.nSurfPatches;
    const scalar surfSize = surface.surfSize;
    const scalar gapKappa = surface.gapKappa;
    const auto& fn = surface.fn; const auto& layeredRegion = surface.layeredRegion;
    const auto& thick = surface.thick; const auto& flatRegion = surface.flatRegion;
    const auto& flatPoint = surface.flatPoint; const auto& flatNormal = surface.flatNormal;
    const auto& flatResidual = surface.flatResidual; const auto& keepClear = surface.keepClear;
    const auto& keA = surface.keA; const auto& keB = surface.keB; const auto& keN1 = surface.keN1;
    const auto& keN2 = surface.keN2; const auto& keOut = surface.keOut;
    const auto& keFlip = surface.keFlip; const auto& keFan = surface.keFan;
    const auto& keLine = surface.keLine; const auto& keT0 = surface.keT0;
    const auto& keLineLength = surface.keLineLength; const auto& keLineTotal = surface.keLineTotal;
    const auto& keLineStep = surface.keLineStep; const auto& keLineEdges = surface.keLineEdges;
    const auto& kePhi = surface.kePhi; const auto& keBands = surface.keBands;
    const auto& keLineBands = surface.keLineBands; const auto& gapPartner = surface.gapPartner;
    const bool keLimit = surface.keLimit;
    // changes: the new mesh
    std::vector<point>& P = cutMesh.P;
    label& nNewCells = cutMesh.nNewCells;
    std::vector<scalar>& refVol = cutMesh.refVol;
    std::vector<poly>& nf = cutMesh.nf;
    std::vector<label>& nfOwn = cutMesh.nfOwn;
    std::vector<label>& nfNei = cutMesh.nfNei;
    std::vector<char>& nfBoundary = cutMesh.nfBoundary;
    std::vector<label>& nfPatch = cutMesh.nfPatch;
    std::vector<char>& capFace = cutMesh.capFace;
    {

        label nLay = 0; scalar ratio = 1;
        for( const layerSpec& ls : layers_ ) if( ls.n > 0 ) { nLay = ls.n; ratio = ls.ratio; }
        // level j of N lies at this fraction of the hair, from the wall
        std::vector<scalar> frac(nLay + 1, 0);
        for( label j = 0; j <= nLay; ++j )
            frac[j] = mag(ratio - 1) < 1e-9 ? scalar(j)/nLay
                    : (std::pow(ratio, j) - 1)/(std::pow(ratio, nLay) - 1);

        // ---- a layered wall that runs into a wall without layers which is not one plane (a blade on
        // a hub that has no layers, a body through a curved far field). A flat boundary cut by its
        // plane keeps the hairs of the outer edge's points that lie in it (flatOf, below), and the
        // side of the last column is part of that boundary. On any other wall without layers such a
        // point was its own foot, as where a roll over a rim comes down (onWall, below): right at a
        // rim, where the columns beside it stand on that wall too, and wrong in a concave corner,
        // where they stand on the layered wall: the wall face of the last column then ran from the
        // feet on the layered wall straight to the points on the other wall, across the corner (a
        // ramp as high as the layers, all along the junction).
        // junctionFoot: for a point x on the wall without layers r, the point J where the layered
        // wall and r meet below it, found by going to and fro between the two (each turn closes in
        // by the square of the cosine of the angle between them). True if they do meet there and the
        // hair from J to x, which lies in r, rises from the layered wall within 80 degrees of its
        // normal (boundaryLayers/maxLayerSkewAngle if that is larger; CFMESH_JUNCTION_LEAN sets
        // another), on the flow side: a concave junction. Not at a rim (the hair lies along or behind
        // the layered wall), not across a gap (the walls do not meet), not where the layers have
        // thinned to nothing.
        // (Such a hair lies in r, so it leans from the layered wall's normal by as much as the two
        // walls are from square: 9 to 12 degrees where they meet at 80 to 100 degrees, 49 where they
        // meet at 41. With maxLayerSkewAngle (45) as the limit every hair where the walls meet under
        // 45 degrees was refused, those points were their own feet, and the wall faces of the
        // columns at them stood off the wall: a sphere through a curved far field at 41 degrees, 336
        // to 1088 faces off. A column whose layer cells lean more than maxLayerSkewAngle is still
        // made as one cell. 400 turns: where the walls meet at a shallow angle each turn closes in
        // little, by 0.88 at 20 degrees.)
        const bool junctionHairs = !std::getenv("CFMESH_NO_JUNCTION_HAIRS");
        scalar thickAll = 0;
        forAll(layeredRegion, pI) thickAll = max(thickAll, thick[pI]);
        const scalar junctionLeanDeg = std::getenv("CFMESH_JUNCTION_LEAN") ? std::atof(std::getenv("CFMESH_JUNCTION_LEAN")) : scalar(80);
        const scalar cosJunctionLean = std::cos(min(max(max(layerMaxSkewDeg_, junctionLeanDeg), scalar(0)), scalar(89.9))*constant::mathematical::pi/180.0);
        auto junctionFoot = [&](const point& x, const label r, point& J) -> bool
        {
            if( r < 0 || r >= nSurfPatches || layeredRegion[r] || flatRegion[r] ) return false;
            point F; scalar dF2; label tF, rF;
            octree_.findNearestSurfacePoint(F, dF2, tF, rF, x, 10, true, &layeredRegion);
            if( rF < 0 || tF < 0 ) return false;
            const scalar hn = std::sqrt(max(dF2, scalar(0)));
            if( hn <= 0.02*thickAll ) return false;
            boolList only(surf.patches().size(), false);
            only[r] = true;
            J = F;
            label tJ = tF;
            bool met = false;
            for( label it = 0; it < 400 && !met; ++it )
            {
                point b; scalar db2; label tb, rb;
                octree_.findNearestSurfacePoint(b, db2, tb, rb, J, 10, true, &only);
                if( rb < 0 ) return false;
                point l; scalar dl2; label tl, rl;
                octree_.findNearestSurfacePoint(l, dl2, tl, rl, b, 10, true, &layeredRegion);
                if( rl < 0 || tl < 0 ) return false;
                met = dl2 <= sqr(1e-4*hn);
                // (the same point again: every turn after this one would give it too)
                if( !met && l == J ) return false;
                J = l; tJ = tl;
            }
            if( !met ) return false;
            const vector h = x - J;
            const scalar hs = mag(h), mn = mag(fn[tJ]);
            if( hs > 4*max(hn, thickAll) || mn < VSMALL ) return false;
            if( (h & fn[tJ]) < cosJunctionLean*hs*mn ) return false;
            // (the hair lies in r, not across a hollow of it)
            point m; scalar dm2; label tm, rm;
            octree_.findNearestSurfacePoint(m, dm2, tm, rm, point(J + 0.5*h), 10, true, &only);
            return rm >= 0 && dm2 <= sqr(0.1*hs);
        };
        // ---- faces of such a wall that reach from it onto the layers' outer edge. The cut puts a
        // point where its line across a grid face passes from the outer edge to the wall, on the
        // line where the two meet or else onto the wall (cutLinePoints); where it can do neither,
        // the point stays on the straight line, off both. The piece of the cut face on the wall's
        // side of that point is a wall face that stands off its wall there, with nothing under it,
        // and the column beside it has its side open (a sphere through a spherical far field, before
        // the cut put such points onto the wall: 13 of 58 points, 126 boundary faces up to 29 mm
        // off, a ring of wall as high as the layers). Such a face is a face of the outer edge as
        // well: its column goes down to the layered wall at the points of the outer edge and along
        // the wall without layers at the others, and fills the corner. Taken only if every other
        // point lies on that wall and can keep its hair in it.
        label nBridges = 0, nBridgeSplits = 0;
        if( junctionHairs && thickAll > 0 )
        {
            rawList<char> onCap;
            fillList(onCap, P.size(), char(0));
            const label nFall = nf.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nFall)) schedule(static)
            # endif
            for( label f = 0; f < nFall; ++f )
                if( capFace[f] ) for( const label v : nf[f] ) __atomic_store_n(&onCap[v], char(1), __ATOMIC_RELAXED);
            // each point of such a face: 1 on its wall (and able to keep a hair in it), 2 a point of the
            // outer edge off that wall; a face with any other point is left alone
            std::vector<label> beside;
            gatherInOrder<label>(nFall, beside, [&](const label f, std::vector<label>& mine)
            {
                if( !nfBoundary[f] || capFace[f] ) return;
                const label r = nfPatch[f];
                if( r < 0 || r >= nSurfPatches || layeredRegion[r] || flatRegion[r] ) return;
                for( const label v : nf[f] ) if( onCap[v] ) { mine.push_back(f); return; }
            });
            const label nBeside = beside.size();
            std::vector<label> takeFor(nBeside, -1);
            std::vector<std::vector<char>> kind(nBeside);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nBeside < 16 ? 1 : threadBudget::requested()) schedule(dynamic, 8)
            # endif
            for( label b = 0; b < nBeside; ++b )
            {
                const label f = beside[b], r = nfPatch[f];
                boolList only(surf.patches().size(), false);
                only[r] = true;
                bool ok = true;
                label nOff = 0, nOn = 0;
                point off = Zero;
                std::vector<char> k(nf[f].size(), 0);
                for( size_t i = 0; i < nf[f].size() && ok; ++i )
                {
                    const label v = nf[f][i];
                    point q; scalar d2; label t2, r2;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, r2, P[v], 1e-3*thickAll, &only);
                    if( r2 == r )
                    {
                        point J;
                        if( junctionFoot(P[v], r, J) ) { k[i] = 1; ++nOn; }
                        else ok = false;
                    }
                    else if( onCap[v] ) { k[i] = 2; ++nOff; off = P[v]; }
                    else ok = false;
                }
                if( !ok || !nOff || !nOn ) continue;
                point nl; scalar d2; label t2, region;
                octree_.findNearestSurfacePoint(nl, d2, t2, region, off, 10, true, &layeredRegion);
                if( region >= 0 && region < nSurfPatches ) { takeFor[b] = region; kind[b] = k; }
            }
            for( label b = 0; b < nBeside; ++b )
            {
                if( takeFor[b] < 0 ) continue;
                const label f = beside[b];
                const poly L = nf[f];
                const std::vector<char>& k = kind[b];
                const label n = L.size();
                label nOn = 0;
                for( const char c : k ) if( c == 1 ) ++nOn;
                if( nOn <= 2 )
                {
                    // nothing of the face lies on the wall alone: all of it
                    capFace[f] = 1; nfPatch[f] = takeFor[b]; ++nBridges;
                    continue;
                }
                // The face is the cell's face on the wall with a corner pulled off it: each run of
                // points off the wall, with the wall point before and the one after, is cut off as a
                // face of the outer edge; what is left lies on the wall.
                label start = 0;
                while( start < n && k[start] != 1 ) ++start;
                poly rest;
                for( label s = 0; s < n; )
                {
                    const label i = (start + s) % n;
                    if( k[i] == 1 ) { rest.push_back(L[i]); ++s; continue; }
                    poly piece;
                    piece.push_back(L[(i + n - 1) % n]);
                    label len = 0;
                    while( s + len < n && k[(start + s + len) % n] == 2 ) { piece.push_back(L[(start + s + len) % n]); ++len; }
                    piece.push_back(L[(start + s + len) % n]);
                    s += len;
                    nf.push_back(piece); nfOwn.push_back(nfOwn[f]); nfNei.push_back(nfNei[f]);
                    nfBoundary.push_back(1); nfPatch.push_back(takeFor[b]); capFace.push_back(1);
                    ++nBridges; ++nBridgeSplits;
                }
                nf[f] = rest;
            }
            if( nBridges )
                Info<< "Offset layers: " << nBridges << " faces of the layers' outer edge made where a face of a wall without"
                    << " layers reached from that wall onto the outer edge (the layered wall runs into that wall, and the"
                    << " cut left its point between the two off both); " << nBridgeSplits << " of them cut off a face that"
                    << " lies on the wall otherwise. Their columns fill the corner" << endl;
        }

        // the fans round sharp edges: the faces of the outer edge divided
        // along their rays, and the feet of the points made there
        colSub_.next("cols h: cutLayerFans");
        layerFanData fans;
        cutLayerFans(surface, cutMesh, fans);
        cutFanEnds(surface, cutMesh, fans);
        const auto& forcedFoot = fans.forcedFoot;
        const auto& carriedFoot = fans.carriedFoot;
        const auto& fanAt = fans.fanAt;
        const auto& ridgeFoot = fans.ridgeFoot;

        colSub_.next("cols h: cap points, flat, onWall");
        const label nF0 = nf.size();
        colFine_.next("cols h: points of the outer edge, flat");
        // the faces of the outer edge, and the place of each in the lists that have a value for each of them
        // (a face that loses its column below stays listed, with capFace 0)
        std::vector<label> outerFaces;
        gatherInOrder<label>(nF0, outerFaces, [&](const label f, std::vector<label>& mine) { if( capFace[f] ) mine.push_back(f); });
        const label nOuter = outerFaces.size();
        rawList<label> outerAt;
        fillList(outerAt, nF0, nOuter);
        for( label o = 0; o < nOuter; ++o ) outerAt[outerFaces[o]] = o;
        // the points of the cap faces
        rawList<label> capIndex;
        fillList(capIndex, P.size(), label(-1));
        std::vector<label> capPoints;
        for( const label f : outerFaces )
            for( const label v : nf[f] )
                if( capIndex[v] < 0 ) { capIndex[v] = capPoints.size(); capPoints.push_back(v); }
        const label nCap = capPoints.size();

        // a cap point that also lies on a boundary without layers (an inlet,
        // a periodic plane) keeps its hair in that boundary
        std::vector<label> otherPatch(nCap, -1);
        {
            // (not a face given to a layered wall: the faces across a cut-off
            // corner next to a flat patch are, and they are no boundary to
            // keep a hair in)
            struct pointPatch { label i, r; };
            std::vector<pointPatch> all;
            gatherInOrder<pointPatch>(nF0, all, [&](const label f, std::vector<pointPatch>& mine)
            {
                if( !nfBoundary[f] || capFace[f] || nfPatch[f] < 0 || layeredRegion[nfPatch[f]] ) return;
                for( const label v : nf[f] ) if( capIndex[v] >= 0 ) mine.push_back(pointPatch{capIndex[v], nfPatch[f]});
            });
            for( const pointPatch& x : all ) if( otherPatch[x.i] < 0 ) otherPatch[x.i] = x.r;
        }

        // a cap point lying in the plane of a flat patch (periodic side,
        // inlet, outlet) keeps its whole hair in that plane, whatever the
        // faces around it were given to: the side of the layer column is
        // part of the flat patch and must lie in its plane exactly
        // (A point in two such planes, at the corner of an inlet and a periodic side over a hub,
        // keeps its hair in both: on the line where they meet. Kept in the nearer one only, its
        // foot was the nearest point of the line where the wall meets that plane, which on a hub
        // that is not square to the inlet lies a little inside the domain: the corner column's
        // side leaned 10 to 20 micrometres out of the inlet plane, its faces were no part of the
        // inlet any more and became wall, as high as the layers, at every such corner.)
        std::vector<label> flatOf(nCap, -1), flatOf2(nCap, -1);
        scalar thickMax = 0;
        forAll(layeredRegion, pI) thickMax = max(thickMax, thick[pI]);
        std::vector<label> flatOnes;
        for( label r = 0; r < nSurfPatches; ++r ) if( flatRegion[r] && !layeredRegion[r] ) flatOnes.push_back(r);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nCap < 512 ? 1 : threadBudget::requested()) schedule(dynamic, 64)
        # endif
        for( label i = 0; i < nCap; ++i )
        {
            const point& x = P[capPoints[i]];
            scalar best = GREAT, second = GREAT;
            for( const label r : flatOnes )
            {
                const scalar d = mag((x - flatPoint[r]) & flatNormal[r]);
                if( d > max(1e-4*thickMax, 10*flatResidual[r]) ) continue;
                // in the plane: also near the patch itself, not its extension
                point pw; scalar d2; label t2;
                octree_.findNearestSurfacePointInRegion(pw, d2, t2, r, x);
                if( t2 < 0 || d2 > 1e-8 + 100*d*d ) continue;
                if( d2 < best )
                {
                    if( flatOf[i] >= 0 && mag(flatNormal[flatOf[i]] & flatNormal[r]) < 1 - 1e-6 ) { second = best; flatOf2[i] = flatOf[i]; }
                    best = d2; flatOf[i] = r;
                }
                else if( d2 < second && mag(flatNormal[flatOf[i]] & flatNormal[r]) < 1 - 1e-6 ) { second = d2; flatOf2[i] = r; }
            }
            if( flatOf[i] >= 0 ) otherPatch[i] = flatOf[i];
        }
        auto intoPlane = [&](const label r, const point& x) -> point
        {
            return x - ((x - flatPoint[r]) & flatNormal[r])*flatNormal[r];
        };
        // onto the line where two planes meet
        auto intoPlanes = [&](const label r1, const label r2, const point& x) -> point
        {
            const vector& n1 = flatNormal[r1]; const vector& n2 = flatNormal[r2];
            const scalar c = n1 & n2, d1 = (x - flatPoint[r1]) & n1, d2 = (x - flatPoint[r2]) & n2;
            const scalar den = 1 - c*c;
            if( den < 1e-12 ) return x - d1*n1;
            return x + ((c*d2 - d1)/den)*n1 + ((c*d1 - d2)/den)*n2;
        };
        // a cap point's place in its flat boundary, or boundaries
        auto intoFlat = [&](const label i, const point& x) -> point
        {
            return flatOf2[i] >= 0 ? intoPlanes(flatOf[i], flatOf2[i], x) : intoPlane(flatOf[i], x);
        };

        // The boundary a hair is kept in is one its wall runs into (a hub
        // under a blade's layer). A wall on the other side of a gap is not:
        // where the layers of a casing come down to the faces on a blade
        // tip, the hair still goes up to the casing. Kept in the tip, it ran
        // to the tip's rim, the column was inside out and got no cells, and
        // the columns around it stood as a pit in the casing (Rotor37: about
        // 370 such columns, 4000 pit faces).
        if( gapKappa > 0 )
        {
            label nAcross = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nCap < 512 ? 1 : threadBudget::requested()) schedule(dynamic, 64) reduction(+ : nAcross)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( otherPatch[i] < 0 || flatOf[i] >= 0 ) continue;
                point nl; scalar d2; label t2, region;
                octree_.findNearestSurfacePoint(nl, d2, t2, region, P[capPoints[i]], 10, true, &layeredRegion);
                if( region >= 0 && region < nSurfPatches && keepClear[region][otherPatch[i]] ) { otherPatch[i] = -1; ++nAcross; }
            }
            if( nAcross )
                Info<< "Offset layers: " << nAcross << " points on the layers' outer edge touch the wall across a gap;"
                    << " their hairs go to their own wall" << endl;
        }

        colFine_.next("cols h: points on a wall, seams");
        // A point of the outer edge that lies on a wall itself: there the layers end. On the
        // layered wall where its layers have thinned to nothing (beside a rim it shares with a wall
        // that has none: surfaceData::rimLimit), or on a wall without layers next to the layered
        // one. Such a point is its own foot: its hair has no length, and the columns at it close
        // in a wedge. Found by where the point is, not by the faces it shares: a point of the outer
        // edge shared with a face given to the wall without layers, but standing off that wall
        // (beside a blade, below its tip, a tenth of the layers off the blade's side), was taken
        // for one on it, and the wall face of its column stood off the wall with it. (Not a point
        // that touches the wall across a gap from its own: as above.)
        // (A point that can keep its hair in a wall without layers does so across a gap as well. Where
        // two walls meet at an acute angle they face each other across the gap that narrows towards
        // the line where they meet, the gap rule keeps the layers clear of that wall (keepClear), and
        // every point there was taken for one across a gap, its own foot: the sphere through a curved
        // far field at 41 degrees, a ramp of wall faces up to 9.6 mm off all round the ring.
        // junctionFoot's to and fro tells whether the two walls meet below the point; across a real
        // gap they do not.)
        // (In a concave corner with a wall without layers that is not one plane: the hair is kept in
        // that wall, down to the line where the two walls meet, as in a flat boundary. keptInWall:
        // that wall, keptFootAt: the foot. See junctionFoot, above.)
        std::vector<char> onWall(nCap, 0);
        std::vector<label> wallOf(nCap, -1);
        std::vector<label> keptInWall(nCap, -1);
        std::vector<point> keptFootAt(nCap, point::zero);
        label nJunctionHairs = 0, nJunctionInGap = 0, nCornerHairs = 0;
        // cornerFoot: for a point x of the outer edge in the plane of the flat boundary flatOf[i] and on the
        // wall without layers r, the point J where the layered wall, that plane and r meet below it (to and
        // fro between the three). True if they meet there and the hair from J to x, which lies in the plane,
        // runs along r and rises from the layered wall within the lean allowed for a hair kept in a wall
        // (see junctionFoot).
        auto cornerFoot = [&](const label i, const point& x, const label r, point& J) -> bool
        {
            point F; scalar dF2; label tF, rF;
            octree_.findNearestSurfacePoint(F, dF2, tF, rF, x, 10, true, &layeredRegion);
            if( rF < 0 || tF < 0 ) return false;
            const scalar hn = std::sqrt(max(dF2, scalar(0)));
            if( hn <= 0.02*thickAll ) return false;
            boolList only(surf.patches().size(), false);
            only[r] = true;
            J = intoFlat(i, F);
            label tJ = tF;
            bool met = false;
            for( label it = 0; it < 400 && !met; ++it )
            {
                point b; scalar db2; label tb, rb;
                octree_.findNearestSurfacePoint(b, db2, tb, rb, J, 10, true, &only);
                if( rb < 0 ) return false;
                point l; scalar dl2; label tl, rl;
                octree_.findNearestSurfacePoint(l, dl2, tl, rl, intoFlat(i, b), 10, true, &layeredRegion);
                if( rl < 0 || tl < 0 ) return false;
                const point Jn = intoFlat(i, l);
                tJ = tl;
                met = magSqr(Jn - J) <= sqr(1e-4*hn) && db2 <= sqr(1e-3*hn) && magSqr(Jn - l) <= sqr(1e-3*hn);
                if( !met && Jn == J ) return false;         // (as in junctionFoot)
                J = Jn;
            }
            if( !met ) return false;
            const vector h = x - J;
            const scalar hs = mag(h), mn = mag(fn[tJ]);
            if( hs > 4*max(hn, thickAll) || mn < VSMALL ) return false;
            if( (h & fn[tJ]) < cosJunctionLean*hs*mn ) return false;
            // (the hair runs along r, not across a hollow of it)
            point m; scalar dm2; label tm, rm;
            octree_.findNearestSurfacePoint(m, dm2, tm, rm, point(J + 0.5*h), 10, true, &only);
            return rm >= 0 && dm2 <= sqr(0.1*hs);
        };
        {
            boolList wallLike(surf.patches().size(), false);
            forAll(wallLike, r) wallLike[r] = r < nSurfPatches && (layeredRegion[r] || gapPartner[r]);
            label nOn = 0, nOff = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 16) \
                reduction(+ : nOn, nOff, nJunctionHairs, nJunctionInGap, nCornerHairs)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                const point& x = P[capPoints[i]];
                point q; scalar d2; label t2, r2;
                octree_.findNearestSurfacePointWithin(q, d2, t2, r2, x, 1e-3*thickMax, &wallLike);
                bool acrossGap = false;
                if( r2 >= 0 && r2 < nSurfPatches && !layeredRegion[r2] )
                {
                    point nl; scalar dd; label tt, region;
                    octree_.findNearestSurfacePoint(nl, dd, tt, region, x, 10, true, &layeredRegion);
                    if( region >= 0 && region < nSurfPatches && keepClear[region][r2] ) acrossGap = true;
                }
                if( junctionHairs && r2 >= 0 && r2 < nSurfPatches && !layeredRegion[r2] && flatOf[i] < 0
                 && junctionFoot(x, r2, keptFootAt[i]) )
                {
                    keptInWall[i] = r2; otherPatch[i] = r2; ++nJunctionHairs;
                    if( acrossGap ) ++nJunctionInGap;
                    continue;
                }
                // in the plane of a flat boundary and on a wall without layers that is not one plane: the
                // hair along the line where the two meet, down to the layered wall (cornerFoot)
                if( junctionHairs && r2 >= 0 && r2 < nSurfPatches && !layeredRegion[r2] && !flatRegion[r2]
                 && flatOf[i] >= 0 && flatOf2[i] < 0 && cornerFoot(i, x, r2, keptFootAt[i]) )
                {
                    keptInWall[i] = r2; ++nCornerHairs;
                    continue;
                }
                if( acrossGap ) r2 = -1;
                if( r2 >= 0 && r2 < nSurfPatches ) { onWall[i] = 1; wallOf[i] = r2; ++nOn; }
                else if( otherPatch[i] >= 0 && flatOf[i] < 0 && !layeredRegion[otherPatch[i]] && gapPartner[otherPatch[i]] )
                {
                    otherPatch[i] = -1; ++nOff;
                }
            }
            if( nJunctionHairs )
                Info<< "Offset layers: " << nJunctionHairs << " points of the layers' outer edge lie on a wall without layers"
                    << " that the layered wall runs into (a concave junction): their hairs are kept in that wall, down to"
                    << " the line where the two walls meet";
            if( nJunctionInGap )
                Info<< " (" << nJunctionInGap << " of them on a wall the layers keep clear of elsewhere, across a gap:"
                    << " the two walls meet below them)";
            if( nJunctionHairs ) Info<< endl;
            if( nCornerHairs )
                Info<< "Offset layers: " << nCornerHairs << " points of the layers' outer edge lie in a flat boundary and on"
                    << " a wall without layers that is not one plane: their hairs run along the line where the two meet,"
                    << " down to the layered wall" << endl;
            if( nOn || nOff )
                Info<< "Offset layers: " << nOn << " points of the layers' outer edge lie on a wall (the layers end"
                    << " there: each is its own foot); " << nOff << " share a face of a wall without layers but stand"
                    << " off it, and keep their hair to the layered wall" << endl;
        }

        auto onLayeredWall = [&](const point& x) -> point
        {
            point nl; scalar d2; label t2, region;
            octree_.findNearestSurfacePoint(nl, d2, t2, region, x, 10, true, &layeredRegion);
            return region >= 0 ? nl : x;
        };
        // ---- the line where a layered wall meets a flat boundary (its seam there): the edges of the
        // wall's triangles that lie in the boundary's plane, by flat boundary. The foot of a hair kept in
        // a flat boundary stands on that line, and nowhere else: off it, the foot is in the plane but not
        // on the wall, and the wall face of every column at that hair has a corner off the wall.
        // The foot is found by going to and fro between the wall and the plane. Each turn brings it
        // nearer the line by the square of the cosine of the angle at which wall and plane meet: at a
        // right angle the first step is there, at 45 degrees twelve turns leave a four-thousandth of
        // the way, at 18 degrees a third of it. The foot was then put into the plane where it stood
        // (Rotor 37, a blade leaving through a periodic side at 18 degrees: 247 feet off the wall, the
        // farthest by 0.14 mm, 0.3 of the layers' thickness. The wall check found the wall faces there
        // and handed the place to the retreat, and the layers thinned towards it failed in other ways,
        // a cell further along in every round.) A foot the turns leave more than a thousandth of the
        // layers' thickness off the wall now goes to the nearest point of the seam itself; where the
        // wall has no edge in the plane, the turns go on until they settle.
        struct seamSeg { point a, b; label wall; };
        std::vector<std::vector<seamSeg>> seamOf(nSurfPatches);
        {
            const pointField& spts = surf.points();
            // (only the boundaries that a point of the outer edge lies in are asked for: a car of 8.5 million
            // triangles in hundreds of patches took 15 s for all of them on one thread, in every mesh)
            std::vector<char> asked(nSurfPatches, 0);
            for( label i = 0; i < nCap; ++i ) if( flatOf[i] >= 0 ) asked[flatOf[i]] = 1;
            for( label r = 0; r < nSurfPatches; ++r )
            {
                if( !asked[r] || !flatRegion[r] || layeredRegion[r] ) continue;
                const scalar tol = max(10*flatResidual[r], 1e-6*surfSize);
                gatherInOrder<seamSeg>(label(surf.size()), seamOf[r], [&](const label t, std::vector<seamSeg>& mine)
                {
                    const label w = surf[t].region();
                    if( w < 0 || w >= nSurfPatches || !layeredRegion[w] ) return;
                    bool in[3];
                    for( label k = 0; k < 3; ++k ) in[k] = mag((spts[surf[t][k]] - flatPoint[r]) & flatNormal[r]) <= tol;
                    // (a wall lying in the plane itself has no seam with it)
                    if( in[0] && in[1] && in[2] ) return;
                    for( label k = 0; k < 3; ++k )
                        if( in[k] && in[(k + 1) % 3] )
                            mine.push_back(seamSeg{spts[surf[t][k]], spts[surf[t][(k + 1) % 3]], w});
                });
            }
        }
        // the point of the seam nearest to x, for cap point i: of that wall (any, if -1) in the point's flat
        // boundary; in two boundaries, the wall's corner where they meet. False: the wall has no edge there.
        auto seamPoint = [&](const label i, const point& x, const label wall, point& s) -> bool
        {
            const label r = flatOf[i], r2 = flatOf2[i];
            scalar best = GREAT;
            for( const seamSeg& g : seamOf[r] )
            {
                if( wall >= 0 && g.wall != wall ) continue;
                if( r2 >= 0 )
                {
                    const scalar tol2 = max(10*flatResidual[r2], 1e-6*surfSize);
                    for( const point* e : {&g.a, &g.b} )
                    {
                        if( mag((*e - flatPoint[r2]) & flatNormal[r2]) > tol2 ) continue;
                        const scalar d2 = magSqr(*e - x);
                        if( d2 < best ) { best = d2; s = *e; }
                    }
                    continue;
                }
                const vector d = g.b - g.a;
                const scalar dd = d & d;
                const scalar u = dd > VSMALL ? max(scalar(0), min(scalar(1), ((x - g.a) & d)/dd)) : scalar(0);
                const point c = g.a + u*d;
                const scalar d2 = magSqr(c - x);
                if( d2 < best ) { best = d2; s = c; }
            }
            if( best >= GREAT ) return false;
            s = intoFlat(i, s);
            return true;
        };
        // a foot kept in a flat boundary that stands off the wall: onto the seam. cap: the hair's point
        // on the layers' outer edge (its nearest wall is the hair's own). True if the foot was moved.
        auto settleFlatFoot = [&](const label i, point& w) -> bool
        {
            const scalar tol = 1e-3*thickMax;
            point nl; scalar d2; label t2, region;
            octree_.findNearestSurfacePoint(nl, d2, t2, region, w, 10, true, &layeredRegion);
            if( region < 0 || d2 <= tol*tol ) return false;
            label own = -1;
            {
                point no; scalar do2; label to;
                octree_.findNearestSurfacePoint(no, do2, to, own, P[capPoints[i]], 10, true, &layeredRegion);
            }
            point s;
            if( (own >= 0 && seamPoint(i, w, own, s)) || (region != own && seamPoint(i, w, region, s)) ) { w = s; return true; }
            // no edge of the wall in the plane: more turns. They close in by the same share each time,
            // so three feet in a row tell where they are going (a geometric series), and the turns go
            // on from there.
            point x0 = nl;
            for( label it = 0; it < 60; ++it )
            {
                const point x1 = onLayeredWall(intoFlat(i, x0));
                const point x2 = onLayeredWall(intoFlat(i, x1));
                const scalar a = mag(x1 - x0), b = mag(x2 - x1);
                x0 = x2;
                if( b <= 1e-3*tol ) break;
                if( b < 0.999*a ) x0 = onLayeredWall(x2 + (b/(a - b))*(x2 - x1));
            }
            w = intoFlat(i, x0);
            return true;
        };

        colFine_.stop();
        colSub_.next("cols h: first feet, square hairs, rims");
        std::vector<point> W(nCap);
        label nSeamFeet = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nSeamFeet)
        # endif
        for( label i = 0; i < nCap; ++i )
        {
            if( keptInWall[i] >= 0 ) { W[i] = keptFootAt[i]; continue; }
            if( onWall[i] ) { W[i] = P[capPoints[i]]; continue; }
            W[i] = onLayeredWall(P[capPoints[i]]);
            if( flatOf[i] >= 0 )
            {
                // between the wall and the plane until the image settles on
                // the line where they meet; it ends in the plane exactly
                for( label it = 0; it < 12; ++it )
                    W[i] = onLayeredWall(intoFlat(i, W[i]));
                W[i] = intoFlat(i, W[i]);
                if( settleFlatFoot(i, W[i]) ) ++nSeamFeet;
            }
            else if( otherPatch[i] >= 0 )
            {
                // alternate between the wall and the other boundary: the
                // image ends on the line where they meet
                boolList only(surf.patches().size(), false);
                only[otherPatch[i]] = true;
                for( label it = 0; it < 4; ++it )
                {
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, W[i], 10, true, &only);
                    if( region < 0 ) break;
                    W[i] = onLayeredWall(nl);
                }
            }
        }

        // beside a fan in blocks whose line turns: the feet that go with the fan's (cutLayerFans.H, E)
        std::vector<char> carried(nCap, 0);
        for( const auto& kv : carriedFoot )
        {
            const label i = capIndex[kv.first];
            if( i < 0 || keptInWall[i] >= 0 || onWall[i] || flatOf[i] >= 0 || otherPatch[i] >= 0 ) continue;
            W[i] = kv.second;
            carried[i] = 1;
        }
        // feet on a sharp convex edge with a fan (cutLayerFans.H): the points
        // made on the rays stand on the edge by construction; kf: the edge a
        // foot stands on, or -1. Such feet stay where they are, and a cap
        // face with all its feet on the edge is a wedge of the fan.
        std::vector<label> kf(nCap, -1);
        if( layerEdgeFans_ && !keA.empty() )
        {
            std::vector<std::pair<label, point>> forced(forcedFoot.begin(), forcedFoot.end());
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(getenv("CFMESH_LAYER_DEBUG") || forced.size() < 512 ? 1 : threadBudget::requested()) \
                schedule(dynamic, 64) reduction(+ : nSeamFeet)
            # endif
            for( label at = 0; at < label(forced.size()); ++at )
            {
                const std::pair<label, point>& kv = forced[at];
                const label i = capIndex[kv.first];
                if( i < 0 ) continue;
                W[i] = kv.second;
                if( getenv("CFMESH_LAYER_DEBUG") && mag(P[kv.first] - kv.second) > 2.0*thickMax )
                {
                    std::ofstream of((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".far").c_str(), std::ios::app);
                    const auto it = fanAt.find(kv.first);
                    of << "forced " << kv.first << " P " << P[kv.first].x() << ' ' << P[kv.first].y() << ' ' << P[kv.first].z() << " W " << kv.second.x() << ' ' << kv.second.y() << ' ' << kv.second.z();
                    if( it != fanAt.end() ) of << " t " << it->second.t << " a " << it->second.a;
                    of << "\n";
                }
                if( flatOf[i] >= 0 )
                {
                    // a hair kept in a flat boundary stands where the edge
                    // meets that plane (an edge oblique to the plane: the
                    // nearest point of the edge is not in it)
                    // (with the fans in blocks only; otherwise the nearest point, put into the plane)
                    const label e = layerEdgeFansOblique_ ? surface.knifeEdgeAt(kv.second, 1e-6*mag(P[kv.first] - kv.second) + VSMALL) : label(-1);
                    const vector& n = flatNormal[flatOf[i]];
                    bool done = false;
                    if( e >= 0 )
                    {
                        const vector ab = keB[e] - keA[e];
                        const scalar den = ab & n;
                        if( mag(den) > 1e-9*mag(ab) )
                        {
                            const scalar u = ((flatPoint[flatOf[i]] - keA[e]) & n)/den;
                            if( u > -0.5 && u < 1.5 ) { W[i] = keA[e] + u*ab; done = true; }
                        }
                    }
                    if( !done ) W[i] = intoFlat(i, kv.second);
                    // (the nearest point of an edge oblique to the plane, put into the plane, is off the edge
                    // and off the wall: onto the seam)
                    if( settleFlatFoot(i, W[i]) ) ++nSeamFeet;
                }
            }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( otherPatch[i] >= 0 && flatOf[i] < 0 ) continue;
                label e = surface.knifeEdgeAt(W[i], 1e-4*mag(P[capPoints[i]] - W[i]));
                // (Where a fan's line ends in a corner among edges without a fan, a wing's trailing edge
                // at a flat tip, a foot in the corner lies on all of them: it stands on the fan's edge.
                // Taken for one of the others, the columns over the corner with feet there and on the
                // trailing edge were no wedges but columns on a wall face without area, pinched: one cell
                // each, invalid, absorbed by the final repair, a lump of wall as high as the layers at a
                // tip of a wing with 12 layers.)
                if( e >= 0 && !keFan[e] )
                {
                    const label ef = surface.fanEdgeAt(W[i], 1e-4*mag(P[capPoints[i]] - W[i]));
                    if( ef >= 0 ) e = ef;
                }
                if( e >= 0 && keFan[e] ) kf[i] = e;
            }
        }

        // the points made over a sharp concave edge stand on it (cutLayerFans.H)
        for( const auto& kv : ridgeFoot )
        {
            const label i = capIndex[kv.first];
            if( i >= 0 && otherPatch[i] < 0 && flatOf[i] < 0 ) W[i] = kv.second;
        }

        // ---- a layered wall that meets a flat boundary at a shallow angle and leans over the flow (a
        // blade that leaves through a periodic side at 18 degrees). A hair kept in the boundary runs from
        // its point of the outer edge to the seam: there 3.2 times the layers' thickness long and 72
        // degrees off the wall's normal, and that at any thickness, so thinning the layers changes the
        // size of the trouble and not its shape. The column at such a hair leans as far (no layers fit:
        // one cell, or none), and a thin layer cell that ends on the boundary at that angle has its
        // boundary face far to the side of its centre: skewness about the lesser of 2.5 over the tangent
        // of the angle and width over thickness times sine times cosine, 7 at 18 degrees for the first
        // layers, where the mesh check allows 4.
        // So where the hair in the boundary would lean more than boundaryLayers/maxLayerSkewAngle, it
        // stands square to the wall like every other hair (squareHair), on its nearest point of the wall
        // (a point made over a sharp concave edge: on that edge), and the column is an ordinary one. Its
        // side under the edge of the outer edge that lies in the boundary is then no part of the
        // boundary: one closing cell per such edge fills the wedge between that side, the boundary and
        // the wall, down to the seam (built with the cells, below). seamFoot: the hair's foot in the
        // boundary, on the seam; for a point over a concave edge the corner where that edge meets the
        // boundary (the nearest point where the seams of two walls meet).
        // Not a hair in two flat boundaries, on a wall, of a fan's ray, or with a foot on a sharp convex
        // edge; and a hair goes back into the boundary where its closing cell would not be valid (below).
        // boundaryLayers/junctionCells no: every such hair stays in the boundary.
        std::vector<char> squareHair(nCap, 0);
        std::vector<point> seamFoot(nCap, point::zero);
        // (the foot the hair had, kept in the boundary: where it goes back to)
        std::vector<point> flatFoot(nCap, point::zero);
        // The wall between a square hair's foot and its foot on the seam, where it is curved: points
        // on the wall between the two, which the closing cell's wall faces and its faces at the hair
        // follow. (One flat face from the feet to the seam cuts a curved wall off: on a sphere of 16
        // times the layers' thickness that meets the boundary at 10 degrees it stands 0.09 of that
        // thickness inside the wall in the middle.) As many pieces as bring each within half of what
        // the wall faces are held to (junctionWallTol: a tenth of the hair's length), three at most:
        // the closing cell is one cell, and a fourth piece would lie so far to the side of its centre
        // that the mesh check calls the face skewed (over 4, as every small wall face on a large cell).
        std::vector<std::vector<point>> wallPath(nCap);
        auto junctionWallTol = [&](const scalar hair) { return 0.1*max(hair, 0.1*thickMax); };
        if( layerJunctionCells_ )
        {
            std::vector<std::vector<point>> seamCorners(nSurfPatches);
            for( label r = 0; r < nSurfPatches; ++r )
            {
                const std::vector<seamSeg>& G = seamOf[r];
                if( G.empty() || ridgeFoot.empty() ) continue;
                const scalar tol = max(10*flatResidual[r], 1e-6*surfSize);
                // (The segments near an end, found by their place along the seam's longest extent. Every end was
                // compared with every segment, on one thread: 29 s in each mesh of a car, whose wheels stand on
                // the road with tens of thousands of them.)
                const label nG = G.size();
                point lo = G[0].a, hi = G[0].a;
                for( const seamSeg& g : G ) { lo = min(lo, min(g.a, g.b)); hi = max(hi, max(g.a, g.b)); }
                label along = 0;
                for( label k = 1; k < 3; ++k ) if( hi[k] - lo[k] > hi[along] - lo[along] ) along = k;
                const scalar span = max(hi[along] - lo[along], VSMALL);
                label nIn = max(label(1), min(label(4096), nG/4));
                const auto bucket = [&](const scalar x) -> label
                {
                    return label(max(scalar(0), min(scalar(nIn - 1), std::floor((x - lo[along])/span*nIn))));
                };
                const auto first = [&](const seamSeg& h) { return bucket(min(h.a[along], h.b[along]) - 2*tol); };
                const auto last = [&](const seamSeg& h) { return bucket(max(h.a[along], h.b[along]) + 2*tol); };
                // (long segments lie in many buckets: fewer of them, then)
                for( ; nIn > 1; nIn /= 2 )
                {
                    long long total = 0;
                    for( const seamSeg& h : G ) total += last(h) - first(h) + 1;
                    if( total <= 16*(long long)(nG) ) break;
                }
                std::vector<std::vector<label>> in(nIn);
                for( label h = 0; h < nG; ++h ) for( label b = first(G[h]); b <= last(G[h]); ++b ) in[b].push_back(h);
                std::vector<char> corner(2*size_t(nG), 0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nG < 512 ? 1 : threadBudget::requested()) schedule(dynamic, 64)
                # endif
                for( label j = 0; j < 2*nG; ++j )
                {
                    const seamSeg& g = G[j/2];
                    const point& e = j % 2 ? g.b : g.a;
                    for( const label k : in[bucket(e[along])] )
                    {
                        const seamSeg& h = G[k];
                        if( h.wall == g.wall ) continue;
                        const vector d = h.b - h.a;
                        const scalar dd = d & d;
                        const scalar u = dd > VSMALL ? max(scalar(0), min(scalar(1), ((e - h.a) & d)/dd)) : scalar(0);
                        if( mag(e - (h.a + u*d)) <= tol ) { corner[j] = 1; break; }
                    }
                }
                for( label j = 0; j < 2*nG; ++j )
                {
                    if( !corner[j] ) continue;
                    const point& e = j % 2 ? G[j/2].b : G[j/2].a;
                    bool have = false;
                    for( const point& k : seamCorners[r] ) if( mag(k - e) <= tol ) { have = true; break; }
                    if( !have ) seamCorners[r].push_back(e);
                }
            }
            const scalar cosLean = std::cos(min(max(layerMaxSkewDeg_, scalar(0)), scalar(89.9))*constant::mathematical::pi/180.0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( flatOf[i] < 0 || flatOf2[i] >= 0 || onWall[i] || kf[i] >= 0 || keptInWall[i] >= 0 ) continue;
                const label v = capPoints[i];
                if( forcedFoot.count(v) ) continue;
                const label r = flatOf[i];
                const point& c = P[v];
                point F, S = W[i];
                const auto rf = ridgeFoot.find(v);
                if( rf != ridgeFoot.end() )
                {
                    F = rf->second;
                    scalar best = sqr(12*thickMax);
                    bool have = false;
                    for( const point& k : seamCorners[r] )
                    {
                        const scalar d2 = magSqr(k - F);
                        if( d2 < best ) { best = d2; S = k; have = true; }
                    }
                    if( !have ) continue;
                    S = intoFlat(i, S);
                }
                else F = onLayeredWall(c);
                const scalar hn = mag(c - F), hs = mag(c - S);
                if( hn <= VSMALL || hn >= cosLean*hs ) continue;
                // (the foot lies inside the domain, off the boundary, and on no sharp convex edge)
                if( mag((F - flatPoint[r]) & flatNormal[r]) <= 0.05*hn ) continue;
                if( !keA.empty() && surface.knifeEdgeAt(F, 1e-4*hn) >= 0 ) continue;
                squareHair[i] = 1;
                seamFoot[i] = S;
                flatFoot[i] = W[i];
                W[i] = F;
            }
        }

        // neighbours along cap-face edges
        std::vector<std::vector<label>> capNbr(nCap);
        for( const label f : outerFaces )
        {
            if( !capFace[f] ) continue;
            const poly& L = nf[f];
            for( size_t i = 0; i < L.size(); ++i )
            {
                const label a = capIndex[L[i]], b = capIndex[L[(i + 1) % L.size()]];
                if( std::find(capNbr[a].begin(), capNbr[a].end(), b) == capNbr[a].end() ) capNbr[a].push_back(b);
                if( std::find(capNbr[b].begin(), capNbr[b].end(), a) == capNbr[b].end() ) capNbr[b].push_back(a);
            }
        }

        // fans. Around a sharp convex edge the outer layer edge is rounded
        // and all its points have their nearest wall point on the edge: the
        // wall face under such a cap face would have no area. Their images
        // are spread over the wall on both sides of the edge by averaging
        // with their neighbours' images (and returning to the wall).
        // wall image of a cap face: its area and how well it faces the cap
        auto imageOf = [&](const poly& L, scalar& cosToCap) -> scalar
        {
            vector a = Zero, ac; point ctr;
            const point& o = W[capIndex[L[0]]];
            for( size_t i = 1; i + 1 < L.size(); ++i )
                a += 0.5*((W[capIndex[L[i]]] - o) ^ (W[capIndex[L[i + 1]]] - o));
            polyGeometry(L, P, ac, ctr);
            cosToCap = (a & ac)/max(mag(a)*mag(ac), VSMALL);
            return mag(a)/max(mag(ac), VSMALL);
        };
        // A cap point whose foot lies on the rim of the layered walls, on an
        // edge shared with a wall without layers (a blade's side against its
        // tip): there the layer rolls over the edge onto the other wall. Its
        // points stand on that wall, straight below them, and the roll ends
        // where it meets the wall; spreading their feet back over the layered
        // side would run the hairs through the solid.
        // The same where a flat boundary continues a layered flat wall in
        // its plane (the slip floor ahead of a flat plate): the layers'
        // rounded front end stands on the floor.
        boolList besideLayered(surf.patches().size(), false);
        for( label r = 0; r < nSurfPatches; ++r )
        {
            if( !flatRegion[r] || layeredRegion[r] ) continue;
            for( label q = 0; q < nSurfPatches; ++q )
                if( q != r && flatRegion[q] && layeredRegion[q]
                 && mag(flatNormal[q] & flatNormal[r]) > 1 - 1e-8
                 && mag((flatPoint[q] - flatPoint[r]) & flatNormal[r]) <= 1e-6*surfSize )
                    besideLayered[r] = true;
        }
        // (Not at a concave junction with a wall without layers, where the hairs are kept in that wall
        // (keptInWall): a point of the outer edge there whose nearest point of the layered wall is on
        // the line where the two walls meet, in the corner between them, is no part of a roll, and its
        // foot stays on that line. nearJunction: within two edges of a hair kept in such a wall.)
        std::vector<char> nearJunction(nCap, 0);
        if( nJunctionHairs || nCornerHairs )
        {
            std::vector<label> front;
            for( label i = 0; i < nCap; ++i ) if( keptInWall[i] >= 0 ) { nearJunction[i] = 1; front.push_back(i); }
            for( label ring = 0; ring < 2; ++ring )
            {
                std::vector<label> next;
                for( const label i : front )
                    for( const label j : capNbr[i] ) if( !nearJunction[j] ) { nearJunction[j] = 1; next.push_back(j); }
                front.swap(next);
            }
        }
        std::vector<char> rimFoot(nCap, 0);
        // a cap point that lies on such a wall without layers itself, where
        // the roll comes down to it: it is its own foot (a hair of no
        // length; its column ends in a wedge there). Its hair used to run
        // along that wall to the rim of the layered wall, across the feet of
        // the roll.
        std::vector<char> noHair(nCap, 0);
        std::vector<label> rimWall(nCap, -1);          // the wall without layers a roll stands on
        label nRimFeet = 0;
        for( label i = 0; i < nCap; ++i )
            if( onWall[i] )
            {
                W[i] = P[capPoints[i]];
                rimFoot[i] = 1; noHair[i] = 1; ++nRimFeet;
                if( !layeredRegion[wallOf[i]] ) rimWall[i] = wallOf[i];
            }
        {
            boolList bareWall(surf.patches().size(), false);
            bool any = false;
            forAll(bareWall, r)
            {
                bareWall[r] = !layeredRegion[r] && (gapPartner[r] || besideLayered[r]);
                any = any || bareWall[r];
            }
            if( any )
            {
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nRimFeet)
                # endif
                for( label i = 0; i < nCap; ++i )
                {
                    if( onWall[i] || keptInWall[i] >= 0 ) continue;
                    if( otherPatch[i] >= 0 )
                    {
                        const label rb = otherPatch[i];
                        bool roll = bareWall[rb];
                        // A flat boundary that continues a layered flat wall in its plane: only the layers
                        // of that wall roll onto it. A point of the layers of another wall that meets the
                        // boundary (a body standing on the slip floor beside the plate) is no end of a
                        // roll: its hair is kept in the boundary like at any other, down to that wall.
                        // (Taken for its own foot, the wall faces of the columns at it reached from the
                        // body to the layers' outer edge on the floor: a wheel cut by such a floor at 20
                        // degrees, 202 wall points up to 0.8 mm off the wheel, 2.7 times the layers.)
                        if( roll && !gapPartner[rb] )
                        {
                            point nl; scalar d2; label t2, region;
                            octree_.findNearestSurfacePoint(nl, d2, t2, region, P[capPoints[i]], 10, true, &layeredRegion);
                            roll = region >= 0 && region < nSurfPatches && flatRegion[region]
                                && mag(flatNormal[region] & flatNormal[rb]) > 1 - 1e-8
                                && mag((flatPoint[region] - flatPoint[rb]) & flatNormal[rb]) <= 1e-6*surfSize;
                        }
                        if( roll )
                        {
                            W[i] = P[capPoints[i]];
                            rimFoot[i] = 1; noHair[i] = 1; ++nRimFeet;
                            rimWall[i] = rb;
                            // (its own foot: no hair to stand square at a shallow junction)
                            squareHair[i] = 0;
                        }
                        continue;
                    }
                    point q; scalar d2; label t2, r2;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, r2, W[i], 1e-3*thickMax, &bareWall);
                    if( r2 < 0 || nearJunction[i] ) continue;
                    rimFoot[i] = 1; ++nRimFeet;
                    rimWall[i] = r2;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, r2, P[capPoints[i]], 2*thickMax, &bareWall);
                    if( r2 < 0 || d2 > magSqr(P[capPoints[i]] - W[i])*(1 + 1e-9) ) continue;
                    // The point lies on that wall itself, close beside the foot of the layered wall: the layers
                    // end there and it is its own foot, like the points on a wall above (they leave out a wall
                    // that the layers keep clear of across a gap elsewhere). Set out by the angle, as below, its
                    // foot came to stand on the point itself: a hair without length, with the points of every
                    // layer in one place. (A propeller, two points of the hub 0.011 mm beside the foot of a blade
                    // with layers of 1.2 mm: the side of the column between one of them and a point that is its
                    // own foot was a wall face of 16 points in one line, without area.)
                    if( d2 <= sqr(1e-3*thickMax) )
                    {
                        W[i] = P[capPoints[i]];
                        noHair[i] = 1; onWall[i] = 1; wallOf[i] = r2;
                        continue;
                    }
                    // Not straight below, though: the roll is a quarter
                    // circle round the rim, and where it comes down to the
                    // bare wall it stands on end, so the feet straight below
                    // its lowest faces all but coincide. Those faces got no
                    // column and stayed as wall where they were: a step of
                    // wall across the flow, ahead of a flat plate 1.7 mm
                    // high in a boundary layer 2 mm thick (skin friction 13
                    // to 35 % low along the plate, on a mesh that passed).
                    // The feet are set out evenly instead: as far from the
                    // rim as the point's angle round it, from the layer
                    // thickness at the bare wall to nothing above the rim.
                    // (The same over the rim of a blade onto its tip.
                    // Rotor37 with layers: faces without a column 2753 ->
                    // 551.)
                    const point& p = P[capPoints[i]];
                    const point rim = W[i];
                    const scalar rho = mag(q - rim), h = std::sqrt(d2), T = mag(p - rim);
                    if( rho > 1e-6*T )
                    {
                        const scalar angle = std::atan2(h, rho);
                        const point x = rim + ((q - rim)/rho)*T*(1 - angle/(0.5*constant::mathematical::pi));
                        point q2; scalar d22; label t22, r22;
                        octree_.findNearestSurfacePointWithin(q2, d22, t22, r22, x, 2*thickMax, &bareWall);
                        W[i] = r22 >= 0 ? q2 : q;
                    }
                    else W[i] = q;
                }
            }
        }
        // Layers that end at an edge with a wall that has none roll over
        // the edge onto that wall. Over the square rim of a blade onto its
        // tip that is a poor end: the columns of the roll are wedges, many
        // are made as one cell and absorbed by the repair. Said here,
        // because the cure is in the settings: layers on that wall too.
        {
            std::vector<label> nRoll(surf.patches().size(), 0);
            for( label i = 0; i < nCap; ++i )
                if( rimWall[i] >= 0 && rimWall[i] < label(nRoll.size()) && !besideLayered[rimWall[i]] ) ++nRoll[rimWall[i]];
            forAll(surf.patches(), r)
                if( nRoll[r] >= 200 )
                    Info<< "Offset layers: WARNING: the boundary layers end at their edge with patch "
                        << surf.patches()[r].name() << ", which has none, and roll over that edge onto it ("
                        << nRoll[r] << " points of the layers' outer edge). The layer cells of such a roll are"
                        << " wedges; many end as single cells, or are absorbed and leave the wall off the surface there."
                        << " Give " << surf.patches()[r].name() << " boundary layers as well (Rotor 37 with a tip gap:"
                        << " tip faces tilted more than 30 degrees 12.9 -> 0.5 % of its area, absorbed cells 1374 -> 40)." << endl;
        }
        // The nearest wall point is an uneven map on a surface of flat
        // triangles: the feet of the points over a triangle keep their
        // spacing, those over its edges and corners pile up there (sphere
        // of 4000 triangles, layers a quarter of the radius thick: the wall
        // end of a column 0.22 to 1.0 times its cap where 0.62 is exact, and
        // 1 column in 10 lost its layers). The feet are evened out over the
        // wall: each moves towards the mean of its neighbours' feet and
        // back onto the wall.
        // The sweeps below move one foot after the other, each to the mean of
        // its neighbours as they stand at that moment (the lower-numbered ones
        // already moved in this sweep) and back onto the wall: one surface
        // search per foot and sweep, 20 sweeps, on one thread 5 of the 66
        // seconds of a Rotor 37 mesh. The same result comes from moving
        // together all the feet that do not wait for one another: a foot
        // waits for its lower-numbered neighbours that move. levelsOf sorts
        // the moving feet into such sets, in the order they have to go.
        auto levelsOf = [&](const std::vector<char>& moves)
        {
            std::vector<label> level(nCap, -1);
            label nLevels = 0;
            for( label i = 0; i < nCap; ++i )
            {
                if( !moves[i] ) continue;
                label l = 0;
                for( const label j : capNbr[i] ) if( j < i && moves[j] ) l = max(l, level[j] + 1);
                level[i] = l;
                nLevels = max(nLevels, l + 1);
            }
            std::vector<std::vector<label>> sets(nLevels);
            for( label i = 0; i < nCap; ++i ) if( level[i] >= 0 ) sets[level[i]].push_back(i);
            return sets;
        };
        // The same across the sweeps as well: nSweeps sweeps, each moving the feet that move one
        // after the other (in each move a foot reads its neighbours' feet as they stand and writes
        // its own). A move in a sweep waits for its own foot's move in the sweep before, for the
        // moves of its lower-numbered neighbours in the same sweep and for those of its
        // higher-numbered neighbours in the sweep before. The moves of two neighbours so come in
        // the order the sweeps make them (each waits for the other's move before it), and every
        // move reads exactly the feet the sweeps give it: the same result.
        // sweepInOrder makes each move as soon as all it waits for are made, on several threads.
        // (Made step after step, the moves of a step together, a step waited for the slowest
        // thread and steps of a few moves ran on one thread: on a delta wing 2355 sets of feet,
        // the feet sweeps at 1.6 threads of 8 on a busy machine.) Each move has a count of the
        // moves it still waits for; the last of them to be made hands it to the threads. A move's
        // count for the next sweep is set when it is made: all it then waits for come after it.
        auto sweepInOrder = [&](const std::vector<char>& moves, const label nSweeps, const auto& move)
        {
            std::vector<label> movers;
            for( label i = 0; i < nCap; ++i ) if( moves[i] ) movers.push_back(i);
            const label nM = movers.size();
            const long long nAll = (long long)(nM)*nSweeps;
            label nT = 1;
            # ifdef USE_OMP
            if( !omp_in_parallel() ) nT = threadBudget::requested();
            # endif
            if( nT < 2 || nAll < 4096 || nAll >= labelMax )
            {
                for( label sweep = 0; sweep < nSweeps; ++sweep ) for( const label i : movers ) move(i);
                return;
            }
            std::vector<label> at(nCap, -1);
            for( label m = 0; m < nM; ++m ) at[movers[m]] = m;
            // by move: the moves of the same sweep that wait for it (higher-numbered neighbours) and
            // those of the next sweep (lower-numbered ones, and itself where it is its own neighbour),
            // as many times as capNbr has them; and how many it waits for
            std::vector<label> upStart(nM + 1, 0), nextStart(nM + 1, 0), nLow(nM, 0), nHigh(nM, 0);
            for( label m = 0; m < nM; ++m )
                for( const label j : capNbr[movers[m]] )
                {
                    if( !moves[j] ) continue;
                    if( j < movers[m] ) { ++nLow[m]; ++upStart[at[j] + 1]; }
                    else { ++nHigh[m]; ++nextStart[at[j] + 1]; }
                }
            for( label m = 0; m < nM; ++m ) { upStart[m + 1] += upStart[m]; nextStart[m + 1] += nextStart[m]; }
            std::vector<label> up(upStart[nM]), next(nextStart[nM]);
            {
                std::vector<label> pu(upStart.begin(), upStart.end() - 1), pn(nextStart.begin(), nextStart.end() - 1);
                for( label m = 0; m < nM; ++m )
                    for( const label j : capNbr[movers[m]] )
                    {
                        if( !moves[j] ) continue;
                        if( j < movers[m] ) up[pu[at[j]]++] = m;
                        else next[pn[at[j]]++] = m;
                    }
            }
            std::vector<label> waits(nM);
            std::vector<label> queue(nAll, -1);             // the moves (sweep*nM + move) in the order they are handed over
            label tail = 0, head = 0;
            for( label m = 0; m < nM; ++m )
            {
                waits[m] = nLow[m];
                if( !waits[m] ) queue[tail++] = m;
            }
            auto handOver = [&](const label node)
            {
                const label k = __atomic_fetch_add(&tail, 1, __ATOMIC_RELAXED);
                __atomic_store_n(&queue[k], node, __ATOMIC_RELEASE);
            };
            auto made = [&](const label m, const label sweep)
            {
                if( __atomic_sub_fetch(&waits[m], 1, __ATOMIC_ACQ_REL) == 0 ) handOver(sweep*nM + m);
            };
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nT)
            # endif
            {
                for( ;; )
                {
                    const label k = __atomic_fetch_add(&head, 1, __ATOMIC_RELAXED);
                    if( k >= nAll ) break;
                    label node;
                    for( label spin = 0; (node = __atomic_load_n(&queue[k], __ATOMIC_ACQUIRE)) < 0; ++spin )
                        if( spin > 64 ) sched_yield();
                    const label sweep = node/nM, m = node - sweep*nM;
                    move(movers[m]);
                    if( sweep + 1 < nSweeps )
                    {
                        // (its own next move: waits for itself and its neighbours)
                        const label w = nLow[m] + nHigh[m];
                        if( w == 0 ) handOver(node + nM);
                        else __atomic_store_n(&waits[m], w, __ATOMIC_RELEASE);
                        for( label q = nextStart[m]; q < nextStart[m + 1]; ++q ) made(next[q], sweep + 1);
                    }
                    for( label q = upStart[m]; q < upStart[m + 1]; ++q ) made(up[q], sweep);
                }
            }
        };
        colSub_.next("cols h: feet sweeps");
        {
            const label nSweeps = layerFootSweeps_;
            const scalar maxTurn = layerFootMaxTurn_;
            const std::vector<point> W0(W);
            // a foot on a real sharp edge of the wall stays: its hair is
            // more than 8 degrees from the normal of the triangle it
            // stands on (between the triangles of a smooth wall the two
            // differ by half the small angle between them). Feet dragged off a trailing edge
            // cost a wing its cells there.
            std::vector<char> held(nCap, 0);
            if( nSweeps > 0 )
            {
                const pointField& sp = surf.points();
                const scalar cosSharp = std::cos(8.0*constant::mathematical::pi/180.0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
                # endif
                for( label i = 0; i < nCap; ++i )
                {
                    if( otherPatch[i] >= 0 || rimFoot[i] || capNbr[i].empty() || carried[i] ) { held[i] = 1; continue; }
                    if( kf[i] >= 0 ) { held[i] = 2; continue; }
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, W0[i], 10, true, &layeredRegion);
                    if( region < 0 || t2 < 0 ) { held[i] = 1; continue; }
                    const labelledTri& tr = surf[t2];
                    const vector nt = (sp[tr[1]] - sp[tr[0]]) ^ (sp[tr[2]] - sp[tr[0]]);
                    const vector h = P[capPoints[i]] - W0[i];
                    if( mag(nt & h) < cosSharp*mag(nt)*mag(h) ) held[i] = 2;
                }
                // and so do the feet next to those: the feet of a fan all
                // stand on the edge and would pull them onto it
                std::vector<label> ring;
                for( label i = 0; i < nCap; ++i )
                    if( held[i] == 2 )
                        for( const label j : capNbr[i] ) if( !held[j] ) ring.push_back(j);
                for( const label j : ring ) held[j] = 1;
            }
            std::vector<std::vector<label>> sets;
            std::vector<char> moves(nCap, 0);
            if( nSweeps > 0 )
            {
                for( label i = 0; i < nCap; ++i ) moves[i] = !held[i];
                sets = levelsOf(moves);
            }
            // (the sweeps: see sweepInOrder)
            if( nSweeps > 0 )
                sweepInOrder(moves, nSweeps, [&](const label i)
                {
                    point avg = Zero;
                    for( const label j : capNbr[i] ) avg += W[j];
                    avg /= scalar(capNbr[i].size());
                    // a foot stays within a small turn of its hair (the
                    // move over the hair's length): around a real sharp
                    // edge the feet belong on the edge, and the fan below
                    // spreads the ones that need it. (Without the limit the
                    // propeller lost the layers on 9.6 % of its area
                    // instead of 3.8 %.)
                    const scalar lim = maxTurn*mag(P[capPoints[i]] - W0[i]);
                    const vector mv = avg - W0[i];
                    if( mag(mv) > lim ) avg = W0[i] + (lim/mag(mv))*mv;
                    W[i] = onLayeredWall(avg);
                    if( flatOf[i] >= 0 )
                    {
                        for( label it = 0; it < 6; ++it )
                            W[i] = onLayeredWall(intoFlat(i, W[i]));
                        W[i] = intoFlat(i, W[i]);
                    }
                });
            if( nSweeps > 0 )
                Info<< "Offset layers: the feet are evened out in " << label(sets.size())
                    << " sets of feet that move together" << endl;
        }
        colSub_.next("cols h: fan relaxation");
        std::vector<char> fanPoint(nCap, 0);
        label nFanPoints = 0, nFanFaces = 0;
        // repeat: the points of the faces whose image is small or turned
        // over join the fan, the fan is relaxed again
        // (the images are measured together first, from the feet as they stand: the loop below
        // changes no foot, only which points join the fan)
        outerValues<char> smallImage(outerAt, nOuter, 0);
        for( label round = 0; round < 6; ++round )
        {
            label nNew = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 128)
            # endif
            for( label o = 0; o < nOuter; ++o )
            {
                const label f = outerFaces[o];
                smallImage[f] = 0;
                if( !capFace[f] ) continue;
                scalar cs;
                const scalar areaRatio = imageOf(nf[f], cs);
                if( areaRatio >= 0.2 && cs >= 0.3 ) continue;
                smallImage[f] = 1;
            }
            for( const label f : outerFaces )
            {
                if( !smallImage[f] ) continue;
                if( round == 0 ) ++nFanFaces;
                for( const label v : nf[f] )
                    // (a point in a flat boundary joins too: its foot is
                    // spread within that plane. Left on the edge beside
                    // feet that were spread, it made the faces where a
                    // trailing edge meets a side plane invalid.)
                    if( (otherPatch[capIndex[v]] < 0 || flatOf[capIndex[v]] >= 0) && !rimFoot[capIndex[v]] && !fanPoint[capIndex[v]]
                     && kf[capIndex[v]] < 0 && keptInWall[capIndex[v]] < 0 ) { fanPoint[capIndex[v]] = 1; ++nFanPoints; ++nNew; }
            }
            if( !nNew ) break;
            // Which side of the edge each fan point belongs to. The sides
            // grow into the fan from the points around it, each carrying
            // the normal of the wall its foot stands on. Where two sides
            // with different normals meet (the fan of a trailing edge, met
            // from the upper and the lower surface), the point reached last
            // keeps its foot on the edge, and no foot is spread across to
            // the other side. (Spread freely, the feet over a wing's
            // trailing edge ended 2 cm up one surface and crossed over; the
            // face behind the edge got no column, all along the span.)
            std::vector<vector> sideN(nCap, vector::zero);
            std::vector<label> sideD(nCap, -1);
            std::vector<char> pinned(nCap, 0);
            {
                const pointField& spts = surf.points();
                auto wallNormalAt = [&](const point& x) -> vector
                {
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, x, 10, true, &layeredRegion);
                    if( region < 0 || t2 < 0 ) return vector::zero;
                    const labelledTri& tr = surf[t2];
                    const vector a = (spts[tr[1]] - spts[tr[0]]) ^ (spts[tr[2]] - spts[tr[0]]);
                    return a/max(mag(a), VSMALL);
                };
                std::vector<label> front;
                for( label i = 0; i < nCap; ++i )
                {
                    if( fanPoint[i] ) continue;
                    bool nextToFan = false;
                    for( const label j : capNbr[i] ) if( fanPoint[j] ) { nextToFan = true; break; }
                    if( !nextToFan ) continue;
                    sideD[i] = 0;
                    front.push_back(i);
                }
                // (each point's normal on its own: a search of the wall that writes nothing shared)
                {
                    const label nFront = front.size();
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
                    # endif
                    for( label k = 0; k < nFront; ++k ) sideN[front[k]] = wallNormalAt(W[front[k]]);
                }
                while( !front.empty() )
                {
                    std::vector<label> next;
                    for( const label i : front )
                        for( const label j : capNbr[i] )
                        {
                            if( !fanPoint[j] || pinned[j] ) continue;
                            if( sideD[j] < 0 )
                            {
                                sideD[j] = sideD[i] + 1; sideN[j] = sideN[i];
                                next.push_back(j);
                            }
                            else if( (sideN[j] & sideN[i]) < 0.866 && sideD[j] >= sideD[i] && !pinned[i] )
                                pinned[j] = 1;          // met from another side
                        }
                    front.swap(next);
                }
            }
            // 40 sweeps, each moving one fan point after the other to the mean of its neighbours'
            // feet as they stand at that moment and back onto the wall; on several threads, with
            // the same result (sweepInOrder). A move reads the feet of its neighbours
            // and writes its own foot only (settleFlatFoot, intoFlat and onLayeredWall write
            // nothing shared).
            {
                // the points that move (a point that would take no neighbour stays as it is)
                std::vector<char> moves(nCap, 0);
                for( label i = 0; i < nCap; ++i )
                {
                    if( !fanPoint[i] || pinned[i] || capNbr[i].empty() ) continue;
                    bool any = false;
                    for( const label j : capNbr[i] )
                        if( !(!pinned[j] && sideD[j] >= 0 && sideD[i] >= 0 && (sideN[j] & sideN[i]) < 0.866) ) { any = true; break; }
                    if( any ) moves[i] = 1;
                }
                auto relaxFanPoint = [&](const label i)
                {
                    point avg = Zero;
                    label nAvg = 0;
                    for( const label j : capNbr[i] )
                    {
                        // not towards a foot on another side of the edge
                        if( !pinned[j] && sideD[j] >= 0 && sideD[i] >= 0 && (sideN[j] & sideN[i]) < 0.866 ) continue;
                        avg += W[j]; ++nAvg;
                    }
                    if( !nAvg ) return;
                    W[i] = onLayeredWall(avg/scalar(nAvg));
                    // (a hair that stands square at a shallow junction is not kept in the boundary)
                    if( flatOf[i] >= 0 && !squareHair[i] )
                    {
                        for( label it = 0; it < 6; ++it )
                            W[i] = onLayeredWall(intoFlat(i, W[i]));
                        W[i] = intoFlat(i, W[i]);
                        settleFlatFoot(i, W[i]);
                    }
                };
                sweepInOrder(moves, 40, relaxFanPoint);
            }
        }
        colSub_.next("cols h: images left, pointed faces");
        label nFlatLeft = 0, nTurnedLeft = 0;
        scalar capAreaSum = 0, wallAreaSum = 0;
        {
            // (each face measured on its own, the sums taken in the order of the faces)
            outerValues<scalar> imgRatio(outerAt, nOuter, 0), imgCos(outerAt, nOuter, 0), imgCapArea(outerAt, nOuter, 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 128)
            # endif
            for( label o = 0; o < nOuter; ++o )
            {
                const label f = outerFaces[o];
                if( !capFace[f] ) continue;
                imgRatio[f] = imageOf(nf[f], imgCos[f]);
                vector a; point ctr;
                polyGeometry(nf[f], P, a, ctr);
                imgCapArea[f] = mag(a);
            }
            for( const label f : outerFaces )
            {
                if( !capFace[f] ) continue;
                const scalar cs = imgCos[f];
                const scalar areaRatio = imgRatio[f];
                if( areaRatio < 1e-3 ) ++nFlatLeft;
                else if( cs <= 0 ) ++nTurnedLeft;
                const scalar ma = imgCapArea[f];
                capAreaSum += ma; wallAreaSum += areaRatio*ma;
            }
        }
        // A face whose wall image is still turned over (facing clearly away
        // from its face), or all but without area off any fan: its hairs
        // cross or run into one line (feet nearly in line
        // along a sharp edge that has no fan). No valid cell stands on such an
        // image, alone or joined with a neighbour: its feet go to one point,
        // their mean on the wall, so the cell under the face ends in a point
        // there and has no wall face. (Two such faces were the last two
        // lumps of wall on a propeller's blade roots.)
        // Faces next to each other treated so move each other's feet: a face between two of them is
        // left with its feet at the points of its neighbours, in a line along the edge, a wall face
        // without area and with three corners. No cell stands on that either (propeller, 8 layers
        // 1.5 cells thick: one such cell, invalid, removed whole by the final repair, a lump of wall
        // as high as the layers). The faces are gone over again until none has such an image; in
        // the later rounds only an image without area, so that the feet of a whole row of faces
        // along the edge do not run together one after the other.
        // A foot on a fan's edge is shared with the fan's wedges beside the face and stays where it is:
        // a face with such feet is pointed only into a point where all of them are already and most of
        // its feet are (the corner where the fan's line ends, where the hairs meet). (At the
        // end of a wing's trailing edge at a flat tip a face reaches round the corner, with feet on
        // the edge, on the lower wall and on the tip. Its feet put into their mean, and those of a face
        // in the corner into theirs beside it, the wedges of the fan next to them had feet off the
        // edge: no column for several, a lump absorbed for another, at both tips of a wing with 12
        // layers, and the layers thinned there round after round.)
        label nPointed = 0, nPointedAgain = 0;
        if( layerJoinFailedColumns_ )
        {
        // whether face f's image calls for it in this round (from the feet as they stand)
        auto pointedImage = [&](const label f, const label pointRound, scalar& areaRatio, scalar& cs) -> bool
        {
            areaRatio = imageOf(nf[f], cs);
            // (clearly so: an image that stands on end under its face, as on the rim of a thin disc,
            // carries a valid cell and keeps its feet)
            if( pointRound == 0 ? !(areaRatio < 0.06 || cs < -0.2) : !(areaRatio < 1e-3) ) return false;
            if( pointRound > 0 )
            {
                // feet in one or two points already: the cell ends in a point or an edge, and has no wall face
                std::vector<point> distinct;
                for( const label v : nf[f] )
                {
                    const point& w = W[capIndex[v]];
                    bool isNew = true;
                    for( const point& d : distinct ) if( mag(d - w) <= 1e-9*surfSize ) { isNew = false; break; }
                    if( isNew ) distinct.push_back(w);
                }
                if( distinct.size() < 3 ) return false;
            }
            return true;
        };
        // (every face is looked at first from the feet as the round finds them, together; a face
        // with a foot moved earlier in the round is looked at again in turn)
        outerValues<char> pointedNow(outerAt, nOuter, 0);
        std::vector<char> footMoved(nCap, 0);
        outerValues<scalar> pointedRatio(outerAt, nOuter, 0), pointedCos(outerAt, nOuter, 0);
        std::vector<label> movedFeet;
        for( label pointRound = 0; pointRound < 10; ++pointRound )
        {
            label nThisRound = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 128)
            # endif
            for( label o = 0; o < nOuter; ++o )
            {
                const label f = outerFaces[o];
                pointedNow[f] = capFace[f] && pointedImage(f, pointRound, pointedRatio[f], pointedCos[f]);
            }
            for( const label i : movedFeet ) footMoved[i] = 0;
            movedFeet.clear();
            for( const label f : outerFaces )
            {
                if( !capFace[f] ) continue;
                bool moved = false;
                for( const label v : nf[f] ) if( footMoved[capIndex[v]] ) { moved = true; break; }
                if( moved ) pointedNow[f] = pointedImage(f, pointRound, pointedRatio[f], pointedCos[f]);
                if( !pointedNow[f] ) continue;
                const scalar areaRatio = pointedRatio[f], cs = pointedCos[f];
                bool onFan = true, plain = true, anyFan = false;
                point mean = Zero;
                for( const label v : nf[f] )
                {
                    const label i = capIndex[v];
                    if( kf[i] < 0 ) onFan = false;
                    // (a fan in blocks: a foot on the sharp edge is shared with the blocks beside the face
                    // and stays there, or those blocks are open)
                    else { anyFan = true; if( layerEdgeFansOblique_ ) plain = false; }
                    if( otherPatch[i] >= 0 || flatOf[i] >= 0 || rimFoot[i] || noHair[i] ) plain = false;
                    mean += W[i];
                }
                if( onFan || !plain ) continue;
                if( anyFan )
                {
                    // (the point most feet share, the first such in the face's order: every foot on the fan's
                    // edge must stand there already)
                    label shared = -1, nShared = 1;
                    for( const label va : nf[f] )
                    {
                        label n = 0;
                        for( const label v : nf[f] ) if( mag(W[capIndex[v]] - W[capIndex[va]]) <= 1e-9*surfSize ) ++n;
                        if( n > nShared ) { nShared = n; shared = capIndex[va]; }
                    }
                    bool fansStay = shared >= 0;
                    for( const label v : nf[f] )
                        if( fansStay && kf[capIndex[v]] >= 0 && mag(W[capIndex[v]] - W[shared]) > 1e-9*surfSize ) fansStay = false;
                    if( !fansStay ) continue;
                    mean = W[shared];
                }
                else mean = onLayeredWall(mean/scalar(nf[f].size()));
                if( getenv("CFMESH_LAYER_DEBUG") )
                {
                    std::ofstream oj((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".pointed").c_str(), std::ios::app);
                    vector a; point ctr;
                    polyGeometry(nf[f], P, a, ctr);
                    oj << f << " areaRatio " << areaRatio << " cos " << cs << " capArea " << mag(a) << " at " << ctr.x() << ' ' << ctr.y() << ' ' << ctr.z() << "\n";
                }
                for( const label v : nf[f] )
                {
                    W[capIndex[v]] = mean;
                    if( !footMoved[capIndex[v]] ) { footMoved[capIndex[v]] = 1; movedFeet.push_back(capIndex[v]); }
                }
                ++(pointRound == 0 ? nPointed : nPointedAgain);
                ++nThisRound;
            }
            if( !nThisRound ) break;
        }
        }
        // Inside a concave wall (a pipe) the columns widen towards the wall:
        // every wall face is larger than the grid face its column stands
        // on, and the wall is followed that much more coarsely. (Pipe of
        // radius 25 mm with layers 17 mm thick and 3 mm cells: 16 columns
        // round the pipe, wall faces 10 mm wide, cross-section 2.4 % small.)
        if( wallAreaSum > 2.25*capAreaSum )
            Warning << "Offset layers: the wall faces under the layers are on average "
                << std::sqrt(wallAreaSum/max(capAreaSum, VSMALL)) << " times as wide as the cells at the layers' outer edge"
                << " (the layers are thick against the wall's radius of curvature, on its concave side)."
                << " The wall is followed that much more coarsely: use smaller cells there, or thinner layers" << endl;

        // diagnostics: one line per column (CFMESH_LAYER_DEBUG=<file>)
        if( const char* dbg = getenv("CFMESH_LAYER_DEBUG") )
        {
            std::ofstream os(dbg);
            os << "# face x y z capArea areaRatio cosToCap minHairCos minHairLen maxHairLen patch nPts\n";
            for( const label f : outerFaces )
            {
                if( !capFace[f] ) continue;
                scalar cs;
                const scalar areaRatio = imageOf(nf[f], cs);
                vector a; point ctr;
                polyGeometry(nf[f], P, a, ctr);
                const scalar am = max(mag(a), VSMALL);
                scalar minCos = 1, minLen = GREAT, maxLen = 0;
                for( const label v : nf[f] )
                {
                    const vector h = W[capIndex[v]] - P[v];
                    const scalar l = mag(h);
                    minLen = min(minLen, l); maxLen = max(maxLen, l);
                    if( l > VSMALL ) minCos = min(minCos, (h & a)/(l*am));
                }
                os << f << ' ' << ctr.x() << ' ' << ctr.y() << ' ' << ctr.z() << ' ' << am << ' ' << areaRatio << ' ' << cs
                   << ' ' << minCos << ' ' << minLen << ' ' << maxLen << ' ' << nfPatch[f] << ' ' << nf[f].size() << "\n";
            }
        }

        // ---- the feet of the hairs kept in a flat boundary, measured: each must stand on the
        // layered wall, on the line where the wall meets that boundary. One that does not is a
        // corner of a wall face off the wall.
        colSub_.next("cols h: flat feet check, edge faces");
        {
            label nOff = 0; scalar worst = 0; point at = Zero, cap = Zero;
            const bool list = std::getenv("CFMESH_ABSORB_DEBUG");
            // (each foot's distance on its own, -1 for none; counted in order below)
            std::vector<scalar> footOff(nCap, -1);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( flatOf[i] < 0 || onWall[i] || noHair[i] || squareHair[i] ) continue;
                point nl; scalar d2; label t2, region;
                octree_.findNearestSurfacePoint(nl, d2, t2, region, W[i], 10, true, &layeredRegion);
                if( region < 0 ) continue;
                footOff[i] = std::sqrt(max(d2, scalar(0)));
            }
            for( label i = 0; i < nCap; ++i )
            {
                if( footOff[i] < 0 ) continue;
                const scalar d = footOff[i];
                if( d <= 1e-3*thickMax ) continue;
                ++nOff;
                if( list && d > 0.05*thickMax )
                    Info<< "FLATFOOT off " << d << " foot " << W[i] << " cap " << P[capPoints[i]] << " hair " << mag(P[capPoints[i]] - W[i])
                        << " fan " << label(fanPoint[i]) << " kf " << kf[i] << " two " << label(flatOf2[i] >= 0) << endl;
                if( d > worst ) { worst = d; at = W[i]; cap = P[capPoints[i]]; }
            }
            if( nSeamFeet )
                Info<< "Offset layers: " << nSeamFeet << " hairs kept in a flat boundary had their foot off the layered wall"
                    << " (a wall that meets the boundary at a shallow angle); put onto the line where the two meet" << endl;
            if( nOff )
                Info<< "Offset layers: WARNING: " << nOff << " hairs kept in a flat boundary still have their foot off the layered"
                    << " wall by more than " << 1e-3*thickMax << " (a thousandth of the layers); the farthest by " << worst
                    << " at " << at << ", its point of the outer edge at " << cap << endl;
        }

        // the other boundary face at each edge of a cap face
        // (the edges of the boundary faces with both ends on the outer edge, listed at the end that comes first
        // among its points; at each point in the order of the faces, the first other one taken)
        struct edgeFace { label i, j, f; };             // the two ends (i < j) and the face
        std::vector<edgeFace> edgeFaces;
        std::vector<label> edgesAt(nCap + 1, 0);        // where the edges of each point begin
        {
            std::vector<edgeFace> all;
            gatherInOrder<edgeFace>(nF0, all, [&](const label f, std::vector<edgeFace>& mine)
            {
                if( !nfBoundary[f] ) return;
                const poly& L = nf[f];
                for( size_t k = 0; k < L.size(); ++k )
                {
                    const label i = capIndex[L[k]], j = capIndex[L[(k + 1) % L.size()]];
                    if( i >= 0 && j >= 0 ) mine.push_back(edgeFace{min(i, j), max(i, j), f});
                }
            });
            for( const edgeFace& x : all ) ++edgesAt[x.i + 1];
            for( label i = 0; i < nCap; ++i ) edgesAt[i + 1] += edgesAt[i];
            edgeFaces.resize(all.size());
            std::vector<label> next(edgesAt.begin(), edgesAt.end() - 1);
            for( const edgeFace& x : all ) edgeFaces[next[x.i]++] = x;
        }
        outerValues<std::vector<label>> nbrFace(outerAt, nOuter);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 128)
        # endif
        for( label o = 0; o < nOuter; ++o )
        {
            const label f = outerFaces[o];
            if( !capFace[f] ) continue;
            const poly& L = nf[f];
            nbrFace[f].assign(L.size(), -1);
            for( size_t i = 0; i < L.size(); ++i )
            {
                const label a = capIndex[L[i]], b = capIndex[L[(i + 1) % L.size()]];
                const label lo = min(a, b), hi = max(a, b);
                for( label k = edgesAt[lo]; k < edgesAt[lo + 1]; ++k )
                    if( edgeFaces[k].j == hi && edgeFaces[k].f != f ) { nbrFace[f][i] = edgeFaces[k].f; break; }
            }
        }

        // geometry of a face and of a closed cell given by the corners of
        // its faces, each running the way that looks out of the cell
        typedef std::vector<point> loop;
        auto loopGeometry = [](const loop& X, vector& A, point& C)
        {
            const label n = X.size();
            point c0 = Zero;
            for( const point& x : X ) c0 += x;
            c0 /= scalar(max(n, label(1)));
            A = Zero;
            for( label i = 0; i < n; ++i ) A += 0.5*((X[i] - c0) ^ (X[(i + 1) % n] - c0));
            C = c0;
            const scalar mA = mag(A);
            if( mA < VSMALL ) return;
            const vector nh = A/mA;
            scalar sw = 0; point sc = Zero;
            for( label i = 0; i < n; ++i )
            {
                const scalar w = 0.5*(((X[i] - c0) ^ (X[(i + 1) % n] - c0)) & nh);
                sw += w; sc += w*(X[i] + X[(i + 1) % n] + c0)/3.0;
            }
            if( mag(sw) > VSMALL ) C = sc/sw;
        };
        // worstHeight: the smallest height of the centre above a face, as a
        // share of volume / surface (for a cell of many small faces, where
        // worstFace calls every small face bad)
        struct cellShape { scalar vol; point centre; scalar worstFace; scalar worstHeight; };
        // worstFace: the smallest pyramid from the centre to a face, as a
        // share of an even split of the volume (1: regular, 0 or less: the
        // face does not see the centre)
        auto shapeOf = [&](const std::vector<loop>& faces) -> cellShape
        {
            const label n = faces.size();
            std::vector<vector> A(n); std::vector<point> C(n);
            point est = Zero;
            for( label i = 0; i < n; ++i ) { loopGeometry(faces[i], A[i], C[i]); est += C[i]; }
            est /= scalar(max(n, label(1)));
            scalar v3 = 0; vector sVC = Zero; scalar aTot = 0;
            for( label i = 0; i < n; ++i )
            {
                const scalar v = A[i] & (C[i] - est);
                v3 += v; sVC += v*(0.75*C[i] + 0.25*est); aTot += mag(A[i]);
            }
            cellShape q;
            q.vol = v3/3.0; q.centre = est; q.worstFace = -1; q.worstHeight = -1;
            if( v3 <= VSMALL ) return q;
            q.centre = sVC/v3;
            scalar worst = GREAT, worstH = GREAT; label nReal = 0;
            for( label i = 0; i < n; ++i )
            {
                if( mag(A[i]) < 1e-9*aTot ) continue;
                worst = min(worst, (A[i] & (C[i] - q.centre))/3.0);
                worstH = min(worstH, (A[i] & (C[i] - q.centre))/mag(A[i]));
                ++nReal;
            }
            q.worstFace = nReal ? worst*nReal/q.vol : -1;
            q.worstHeight = nReal ? worstH*aTot/v3 : -1;
            return q;
        };
        // the skewness of a boundary face of a cell with that centre, by the mesh check's formula: how
        // far the centre lies to the side of the face, against 0.4 of its distance from the face or the
        // face's own extent that way
        auto boundarySkew = [&](const loop& X, const point& centre) -> scalar
        {
            vector a; point c;
            loopGeometry(X, a, c);
            if( mag(a) < VSMALL ) return 0;
            const vector n = a/mag(a);
            const vector Cpf = c - centre;
            const vector d = n*(n & Cpf);
            vector sv = Cpf - d;
            const scalar ms = mag(sv);
            if( ms < VSMALL ) return 0;
            sv /= ms;
            scalar fd = 0.4*mag(d) + VSMALL;
            for( const point& x : X ) fd = max(fd, mag(sv & (x - c)));
            return ms/fd;
        };

        // ---- the closing cells at shallow junctions: which hairs stay square. Every edge of the outer
        // edge that lies in a flat boundary with a square hair at an end gets a closing cell. Seen from
        // the cell, with u and v the edge's two points as its face of the outer edge has them, C the
        // point, F the hair's foot on the wall and S its foot on the seam (F and S are one point where
        // the hair is kept in the boundary):
        //   the column's side     Fu Fv Cv Cu   (the column's own side faces, one per layer)
        //   in the flat boundary  Cu Cv Sv Su
        //   on the wall           Fv Fu Su Sv
        //   at a square hair      Cv Fv Sv  and  Fu Cu Su   (shared with the closing cell of the next edge)
        // A wedge with a triangle at each end; where one hair is kept in the boundary it closes in a
        // point there. Over a curved wall the way from F to S runs over the points of wallPath, and
        // the wall face is divided there, and the faces at the hairs follow it.
        // A square hair needs a closing cell on both sides: the point must have one such edge arriving
        // and one leaving. And the cell must be valid as it stands: its centre sees every face, its
        // boundary faces pass the mesh check's skewness, and its wall faces lie on the wall. A hair
        // that fails any of these goes back into the boundary, with the foot it had there, as it was
        // before there were closing cells; and the edges are gone over again, since that changes the
        // cells of its neighbours.
        colSub_.next("cols h: junctions, same, bends, levels");
        struct junctionEdge { label f, i, u, v, r; };      // face of the outer edge, edge in it, its points, flat patch
        std::vector<junctionEdge> jEdges;
        label nSquare = 0, nSquareBack = 0;
        for( label i = 0; i < nCap; ++i ) nSquare += squareHair[i];
        if( nSquare )
        {
            const scalar tiny = 1e-9*surfSize;
            // the ways along the wall, from the feet as they now stand (a square hair's foot may have
            // been spread with a fan's since it was chosen)
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( !squareHair[i] ) continue;
                const point& F = W[i]; const point& S = seamFoot[i];
                const point mid = 0.5*(F + S);
                const scalar sag = mag(mid - onLayeredWall(mid)), tolWall = junctionWallTol(mag(P[capPoints[i]] - F));
                if( sag <= 0.5*tolWall ) continue;
                const label m = min(label(3), label(std::ceil(std::sqrt(sag/(0.5*tolWall)))));
                for( label k = 1; k < m; ++k ) wallPath[i].push_back(onLayeredWall(F + (scalar(k)/scalar(m))*(S - F)));
            }
            auto closingCellFits = [&](const junctionEdge& e) -> bool
            {
                const label iu = capIndex[e.u], iv = capIndex[e.v];
                const point& Cu = P[e.u]; const point& Cv = P[e.v];
                const point& Fu = W[iu]; const point& Fv = W[iv];
                // each hair's way along the wall from its foot to the seam (a hair kept in the boundary: its foot alone)
                std::vector<point> A{Fu}, B{Fv};
                if( squareHair[iu] ) { A.insert(A.end(), wallPath[iu].begin(), wallPath[iu].end()); A.push_back(seamFoot[iu]); }
                if( squareHair[iv] ) { B.insert(B.end(), wallPath[iv].begin(), wallPath[iv].end()); B.push_back(seamFoot[iv]); }
                const point Su = A.back(), Sv = B.back();
                const label nA = A.size(), nB = B.size();
                std::vector<loop> faces;
                auto put = [&](const std::vector<point>& pts) -> bool
                {
                    loop X;
                    for( const point& x : pts ) if( X.empty() || mag(x - X.back()) > tiny ) X.push_back(x);
                    while( X.size() > 1 && mag(X.front() - X.back()) <= tiny ) X.pop_back();
                    if( X.size() < 3 ) return false;
                    faces.push_back(X);
                    return true;
                };
                if( !put({Fu, Fv, Cv, Cu}) ) return false;
                if( !put({Cu, Cv, Sv, Su}) ) return false;
                const label iFlat = label(faces.size()) - 1;
                // on the wall: a face between each pair of pieces of the two ways, the last one taking
                // what is left of the longer way
                const label k0 = max(min(nA, nB) - 2, label(0));
                const label iWall0 = faces.size();
                for( label k = 0; k < k0; ++k ) if( !put({B[k], A[k], A[k + 1], B[k + 1]}) ) return false;
                {
                    std::vector<point> X{B[k0]};
                    for( label k = k0; k < nA; ++k ) X.push_back(A[k]);
                    for( label k = nB - 1; k > k0; --k ) X.push_back(B[k]);
                    if( !put(X) ) return false;
                }
                const label iWall1 = faces.size();
                if( squareHair[iv] ) { std::vector<point> X{Cv}; X.insert(X.end(), B.begin(), B.end()); put(X); }
                if( squareHair[iu] ) { std::vector<point> X{Fu, Cu}; for( label k = nA - 1; k >= 1; --k ) X.push_back(A[k]); put(X); }
                const cellShape q = shapeOf(faces);
                if( q.vol <= 0 || q.worstFace < 0.05 ) return false;
                if( boundarySkew(faces[iFlat], q.centre) > 3.2 ) return false;
                for( label w = iWall0; w < iWall1; ++w ) if( boundarySkew(faces[w], q.centre) > 3.2 ) return false;
                // Its wall faces reach from the feet to the seam in few pieces: the wall must be all but
                // flat under each (round a leading edge that leaves through the boundary it is not, and
                // the faces would cut the edge off). The middle of each piece of the two ways, and of
                // each face: within a tenth of the hair's length of the wall; the middle of a face may
                // be as much further off as its edges across are (the wall curving along the seam, which
                // every wall face of that width has).
                const scalar tolWall = junctionWallTol(min(mag(Cu - Fu), mag(Cv - Fv)));
                auto offWall = [&](const point& x) { return mag(x - onLayeredWall(x)); };
                for( label k = 0; k + 1 < nA; ++k ) if( offWall(0.5*(A[k] + A[k + 1])) > tolWall ) return false;
                for( label k = 0; k + 1 < nB; ++k ) if( offWall(0.5*(B[k] + B[k + 1])) > tolWall ) return false;
                for( label k = 0; k < max(nA, nB); ++k )
                {
                    const point& a0 = A[min(k, nA - 1)]; const point& b0 = B[min(k, nB - 1)];
                    const scalar across0 = offWall(0.5*(a0 + b0));
                    if( k + 1 >= max(nA, nB) ) break;
                    const point& a1 = A[min(k + 1, nA - 1)]; const point& b1 = B[min(k + 1, nB - 1)];
                    const scalar across1 = offWall(0.5*(a1 + b1));
                    if( offWall(0.25*(a0 + b0 + a1 + b1)) > tolWall + max(across0, across1) ) return false;
                }
                return true;
            };
            for( label round = 0; nSquare && round < 100; ++round )
            {
                jEdges.clear();
                std::vector<label> nIn(nCap, 0), nOut(nCap, 0);
                for( const label f : outerFaces )
                {
                    if( !capFace[f] ) continue;
                    const poly& L = nf[f];
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label u = L[i], v = L[(i + 1) % L.size()];
                        const label iu = capIndex[u], iv = capIndex[v];
                        if( !squareHair[iu] && !squareHair[iv] ) continue;
                        const label g = nbrFace[f][i];
                        if( g < 0 || capFace[g] ) continue;
                        const label r = nfPatch[g];
                        if( r < 0 || r >= nSurfPatches || !flatRegion[r] || layeredRegion[r] ) continue;
                        if( (squareHair[iu] && flatOf[iu] != r) || (squareHair[iv] && flatOf[iv] != r) ) continue;
                        const scalar tolR = max(1e-4*thickMax, 10*flatResidual[r]);
                        if( mag((P[u] - flatPoint[r]) & flatNormal[r]) > tolR || mag((P[v] - flatPoint[r]) & flatNormal[r]) > tolR ) continue;
                        // (a hair kept in the boundary at the other end must lie in this boundary)
                        if( !squareHair[iu] && mag((W[iu] - flatPoint[r]) & flatNormal[r]) > tolR ) continue;
                        if( !squareHair[iv] && mag((W[iv] - flatPoint[r]) & flatNormal[r]) > tolR ) continue;
                        jEdges.push_back(junctionEdge{f, label(i), u, v, r});
                        ++nOut[iu]; ++nIn[iv];
                    }
                }
                std::vector<char> back(nCap, 0);
                for( label i = 0; i < nCap; ++i ) if( squareHair[i] && (nIn[i] != 1 || nOut[i] != 1) ) back[i] = 1;
                for( const junctionEdge& e : jEdges )
                    if( !closingCellFits(e) ) { back[capIndex[e.u]] = 1; back[capIndex[e.v]] = 1; }
                label nBack = 0;
                for( label i = 0; i < nCap; ++i )
                    if( back[i] && squareHair[i] ) { squareHair[i] = 0; W[i] = flatFoot[i]; wallPath[i].clear(); ++nBack; }
                nSquareBack += nBack; nSquare -= nBack;
                if( !nBack ) break;
            }
            if( !nSquare ) jEdges.clear();
        }

        // The new ray at a three-wall corner belongs to the end cap.
        // Its outer point lies on the bisector, above the end plane.
        // Put the foot on the actual corner after wall relaxation, so
        // the nearest of the two skins cannot drag it across the rim.
        for( const auto& end : fans.endFoot )
        {
            const label i = capIndex[end.first];
            if( i >= 0 && flatOf[i] < 0 && !noHair[i] && !rimFoot[i] )
            {
                W[i] = end.second;
                kf[i] = -1;
            }
        }

        // images that coincide share one point
        std::vector<label> same(nCap);
        std::iota(same.begin(), same.end(), 0);
        // (a step that would write the value already there writes nothing: see where the groups are judged)
        std::function<label(label)> root = [&](label i) { while( same[i] != i ) { const label up = same[same[i]]; if( same[i] != up ) same[i] = up; i = up; } return i; };
        // Two feet on a fan's edge as near as the edge is found from (a ten-thousandth of the hair) are
        // one point too. (At the corner where a wing's trailing edge meets a flat tip, a foot of a ray
        // stood 0.00026 mm from the corner point beside it, on the edge by that test, apart by the one
        // above: the wedge between them had a face without area, neither layers nor one cell were
        // valid under it, and it got no column, a lump of wall one cell high at the corner, 12 layers
        // in cells of 3.9 mm.)
        for( label i = 0; i < nCap; ++i )
            for( const label j : capNbr[i] )
                if( j > i && (mag(W[i] - W[j]) < 1e-6*mag(P[capPoints[i]] - P[capPoints[j]])
                           || (kf[i] >= 0 && kf[j] >= 0
                            && mag(W[i] - W[j]) < 1e-4*min(mag(P[capPoints[i]] - W[i]), mag(P[capPoints[j]] - W[j])))) )
                    same[root(j)] = root(i);

        // When the layers thin at a physical tip, neighbouring cap
        // points need not cover all the rays with the same foot. The two
        // sides of a fan must subdivide its edge with the same labels.
        // Unite only coincident stations on the same aligned edge.
        std::vector<char> tipFan;
        if( keLimit && !surface.tipFans.empty() )
        {
            tipFan.resize(keA.size(), 0);
            for( const label e : surface.tipFans )
                if( keFan[e] == 1 ) tipFan[e] = 1;

            label joined = 0;
            std::map<label, std::vector<std::pair<scalar, label>>> along;
            for( label i = 0; i < nCap; ++i )
            {
                const label e = kf[i];
                if( e < 0 || !tipFan[e] || flatOf[i] >= 0 || noHair[i] || rimFoot[i] || root(i) != i ) continue;
                along[e].emplace_back(surface.lineParam(e, W[i]), i);
            }
            for( auto& entry : along )
            {
                const label e = entry.first;
                auto& stations = entry.second;
                std::sort(stations.begin(), stations.end());
                const scalar tol = 1e-9*surface.keH[e];
                label last = -1;
                for( const auto& station : stations )
                {
                    const label i = station.second;
                    if( last >= 0 && mag(W[i] - W[last]) <= tol )
                    {
                        same[i] = last;
                        ++joined;
                    }
                    else last = i;
                }
            }
            if( joined )
                Info<< "Offset layers: " << joined << " coincident feet shared on fans at physical taper tips" << endl;
        }

        // ---- a hair that stands on a sharp convex edge. The columns on
        // both sides of the edge share it, and each is valid next to the wall
        // only if the hair leaves the edge on the flow side of that column's
        // wall. The straight hair to the nearest wall point does so where
        // the walls turn by up to 270 degrees; round a sharper edge (a
        // trailing edge turns by 344) the points behind the edge have a hair
        // that lies behind the plane of one of the walls, and the column on
        // that wall is inside out for its first layers (NACA 0012: the one
        // column that reaches the trailing edge from the lower side, 14 of
        // its 22 cells, all along the span). Such a hair is bent: it leaves
        // the edge in the nearest direction both walls see by bendMargin,
        // or midway between the walls where the edge is too sharp for that,
        // and turns to its cap point.
        std::vector<vector> bend(nCap, vector::zero);
        std::vector<char> bent(nCap, 0);
        // a cap face with every foot on a sharp edge: a wedge of its fan
        outerValues<char> wedgeFace(outerAt, nOuter, 0);
        // the line of a wedge's fan, if it is one only (-1: a cone in a
        // corner, every foot on the corner point), and an edge of that line
        outerValues<label> wedgeLine(outerAt, nOuter, -1), wedgeEdge(outerAt, nOuter, -1);
        label nBent = 0, nWedges = 0;
        if( !keA.empty() )
        {
            // which of the edge's walls a hair must be seen from (1, 2 or
            // both, 3): with fans, the walls of the columns at the hair that
            // stand on a wall; a wedge asks nothing
            std::vector<char> need(nCap, 0);
            std::vector<label> edgeOf(nCap, -1);
            // Without a fan: both walls, and only where the layers thin
            // towards the edges (knifeEdgeThickness). Alone it gains nothing
            // round an oblique or curved edge (propeller: 2016 -> 1991
            // columns without layers, but 10 -> 18 cells absorbed).
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( !keLimit || noHair[i] || rimFoot[i] || kf[i] >= 0 ) continue;
                // A shared end ray already leaves the end plane with
                // the bend margin. No two-wall edge owns that ray.
                if( !fans.endFoot.empty() && fans.endFoot.count(capPoints[i]) ) continue;
                edgeOf[i] = surface.knifeEdgeAt(W[i], 1e-4*mag(P[capPoints[i]] - W[i]));
                // (an edge the layers do not thin towards - thin layers there, knifeEdgeThinFrom - bends no hair)
                if( edgeOf[i] >= 0 && surface.keTmin[edgeOf[i]] >= GREAT ) edgeOf[i] = -1;
                if( edgeOf[i] >= 0 ) need[i] = 3;
            }
            if( layerEdgeFans_ )
            {
                // (each face on its own first, together: whether it is a wedge, and the normal of the
                // wall under a face that has a foot on the edge; the feet are marked after, in the
                // order of the faces)
                outerValues<vector> wallNormal(outerAt, nOuter, vector::zero);
                outerValues<char> hasWallNormal(outerAt, nOuter, 0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 128) reduction(+ : nWedges)
                # endif
                for( label o = 0; o < nOuter; ++o )
                {
                    const label f = outerFaces[o];
                    if( !capFace[f] ) continue;
                    label onWall = -1;
                    // the lines every foot of the face lies on (a foot in a
                    // corner of the body lies on several)
                    std::vector<std::pair<label, scalar>> common, here;
                    bool first = true;
                    for( const label v : nf[f] )
                    {
                        const label i = capIndex[v];
                        if( kf[i] < 0 ) { onWall = i; break; }
                        surface.knifeLinesAt(W[i], 1e-4*mag(P[v] - W[i]), here);
                        if( first ) { common = here; first = false; continue; }
                        std::vector<std::pair<label, scalar>> keep;
                        for( const auto& a : common )
                            for( const auto& b : here ) if( a.first == b.first ) { keep.push_back(a); break; }
                        common.swap(keep);
                    }
                    // (feet on two edges that meet in a corner span a piece of
                    // wall between them: an ordinary column)
                    if( onWall < 0 )
                    {
                        if( !common.empty() )
                        {
                            wedgeFace[f] = 1; ++nWedges;
                            if( common.size() == 1 )
                            {
                                wedgeLine[f] = common[0].first;
                                for( const label v : nf[f] )
                                    if( keLine[kf[capIndex[v]]] == wedgeLine[f] ) { wedgeEdge[f] = kf[capIndex[v]]; break; }
                            }
                        }
                        continue;
                    }
                    // (a face without a foot on the edge marks none)
                    bool anyOnEdge = false;
                    for( const label v : nf[f] ) if( kf[capIndex[v]] >= 0 ) { anyOnEdge = true; break; }
                    if( !anyOnEdge ) continue;
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, W[onWall], 10, true, &layeredRegion);
                    if( region < 0 || t2 < 0 || mag(fn[t2]) < VSMALL ) continue;
                    wallNormal[f] = fn[t2]/mag(fn[t2]);
                    hasWallNormal[f] = 1;
                }
                // A foot in a corner of the body lies on several edges, and the one it is filed under need
                // not have the wall under the face as one of its own: both of its walls are then square to
                // that one, and a hair that stands straight on the wall under the face would be turned a
                // fifth of a right angle towards a wall it has nothing to do with (fans in blocks: the hair
                // over the corner on each wall, where the ends of two fans meet; a tiny cone beside it is
                // then inside out). The edge is the one at the foot with that wall.
                auto edgeWithWall = [&](const label i, const vector& nW) -> label
                {
                    label best = kf[i];
                    if( !layerEdgeFansOblique_ || keFan[best] != 2 ) return best;
                    const point& foot = W[i];
                    const scalar tol = 1e-4*mag(P[capPoints[i]] - foot);
                    const vector g = (foot - surface.keOrigin)/surface.keCell;
                    const auto it = surface.keGrid.find
                    (
                        surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z())))
                    );
                    if( it == surface.keGrid.end() ) return best;
                    scalar bestDot = max(nW & keN1[best], nW & keN2[best]);
                    for( const label e : it->second )
                    {
                        if( e == best || keFan[e] != 2 ) continue;
                        const vector ab = keB[e] - keA[e];
                        const scalar u = max(scalar(0), min(scalar(1), ((foot - keA[e]) & ab)/max(ab & ab, VSMALL)));
                        if( mag(foot - (keA[e] + u*ab)) > tol ) continue;
                        const scalar d = max(nW & keN1[e], nW & keN2[e]);
                        if( d > bestDot + 1e-6 ) { bestDot = d; best = e; }
                    }
                    return best;
                };
                for( const label f : outerFaces )
                {
                    if( !hasWallNormal[f] ) continue;
                    const vector& nW = wallNormal[f];
                    for( const label v : nf[f] )
                    {
                        const label i = capIndex[v];
                        if( kf[i] < 0 ) continue;
                        const label e = edgeWithWall(i, nW);
                        // (one edge to a hair: the first that asked)
                        if( edgeOf[i] >= 0 && edgeOf[i] != e ) continue;
                        edgeOf[i] = e;
                        need[i] |= (nW & keN1[e]) >= (nW & keN2[e]) ? 1 : 2;
                    }
                }
            }
            const scalar sinMargin = std::sin(20.0*constant::mathematical::pi/180.0);
            // A foot moved to the end of a trailing edge after fan
            // assignment can lie on three edges at once. The last nearest
            // rim may ask for a bend behind the wall of the actual column.
            // Keep the straight line if the tip and every incident wall
            // footprint see it with the usual margin. A column ending in
            // a point or a line has no wall to ask for a bend.
            if( !tipFan.empty() )
            {
                std::vector<label> endAt(nCap, -1);
                std::vector<char> seesEnd(nCap, 0);
                for( label i = 0; i < nCap; ++i )
                {
                    if( kf[i] >= 0 || need[i] != 3 || flatOf[i] >= 0 ) continue;
                    const label e = edgeOf[i];
                    const point& x = W[root(i)];
                    const vector d = P[capPoints[i]] - x;
                    for( const label v : {surface.keVa[e], surface.keVb[e]} )
                    {
                        const auto it = surface.tipAtVertex.find(v);
                        if( it == surface.tipAtVertex.end() ) continue;
                        const label t = it->second;
                        const auto& tip = taperTips_[t];
                        if( mag(x - tip.x) <= tip.tol && (d & tip.normal) > sinMargin*mag(d) )
                        {
                            endAt[i] = t;
                            break;
                        }
                    }
                }
                for( const label f : outerFaces )
                {
                    if( !capFace[f] ) continue;
                    const poly& L = nf[f];
                    bool atEnd = false;
                    for( const label v : L ) if( endAt[capIndex[v]] >= 0 ) { atEnd = true; break; }
                    if( !atEnd ) continue;
                    loop feet;
                    for( const label v : L ) feet.push_back(W[root(capIndex[v])]);
                    vector a; point c;
                    loopGeometry(feet, a, c);
                    const scalar area = mag(a);
                    if( area < VSMALL ) continue;
                    // The cap and its image face into the solid.
                    const vector n = -a/area;
                    for( const label v : L )
                    {
                        const label i = capIndex[v], t = endAt[i];
                        if( t < 0 ) continue;
                        const vector d = P[v] - W[root(i)];
                        if( (n & d) < sinMargin*mag(d) ) endAt[i] = -1;
                        else if( (n & taperTips_[t].normal) > 1 - 1e-8 ) seesEnd[i] = 1;
                    }
                }
                label nStraight = 0;
                for( label i = 0; i < nCap; ++i )
                    if( endAt[i] >= 0 && seesEnd[i] ) { need[i] = 0; ++nStraight; }
                if( nStraight )
                    Info<< "Offset layers: " << nStraight << " lines at physical taper tips see all their wall faces straight" << endl;
            }
            for( label i = 0; i < nCap; ++i )
            {
                if( !need[i] || noHair[i] || rimFoot[i] ) continue;
                const label e = edgeOf[i];
                const point& w = W[i];
                vector d = P[capPoints[i]] - w;
                const scalar len = mag(d);
                if( len < VSMALL ) continue;
                d /= len;
                const vector& n1 = keN1[e];
                const vector& n2 = keN2[e];
                // towards: midway between the walls if both must see the
                // hair, else square to the one that must
                vector to = need[i] == 3 ? keOut[e] : (need[i] == 1 ? n1 : n2);
                // (a hair kept in a flat boundary stays in it)
                if( flatOf[i] >= 0 && !squareHair[i] )
                {
                    to -= (to & flatNormal[flatOf[i]])*flatNormal[flatOf[i]];
                    if( flatOf2[i] >= 0 )
                    {
                        // (in two: along the line where they meet)
                        vector u = flatNormal[flatOf[i]] ^ flatNormal[flatOf2[i]];
                        if( mag(u) > VSMALL ) { u /= mag(u); to = (to & u)*u; }
                    }
                    if( mag(to) < 1e-6 ) continue;
                    to /= mag(to);
                }
                auto seen = [&](const vector& t) -> scalar
                {
                    return min((need[i] & 1) ? (t & n1) : GREAT, (need[i] & 2) ? (t & n2) : GREAT);
                };
                const scalar want = min(sinMargin, 0.999*seen(to));
                if( want <= 0 || seen(d) >= want ) continue;
                // the least turn that way that will do
                scalar lo = 0, hi = 1;
                for( label it = 0; it < 30; ++it )
                {
                    const scalar wgt = 0.5*(lo + hi);
                    vector t = (1 - wgt)*d + wgt*to;
                    t /= max(mag(t), VSMALL);
                    if( seen(t) >= want ) hi = wgt; else lo = wgt;
                }
                vector t = (1 - hi)*d + hi*to;
                t /= max(mag(t), VSMALL);
                bend[i] = len*t;
                bent[i] = 1;
                ++nBent;
            }
            if( nBent )
                Info<< "Offset layers: " << nBent << " hairs that stand on a sharp convex edge leave it where the walls of their"
                    << " columns see them (bent: straight to their point on the layers' outer edge they would lie behind a wall)" << endl;
            if( layerEdgeFans_ )
                Info<< "Offset layers: " << nWedges << " columns are wedges of a fan round a sharp convex edge (no wall face,"
                    << " the first cell stands on the edge and takes the first layers together)" << endl;
        }

        // ---- the levels along the hairs of a fan in blocks. The points of
        // the layers' outer edge lie on the faces the cut made of it: round
        // a sharp edge on chords, up to a fifth nearer the edge than the
        // layer thickness. With every level at its fraction of the hair,
        // each layer is a copy of those facets, and the long thin cells of
        // a block do not see their centre from a tilted facet at their far
        // end. So the levels of such a hair lie at their fraction of the
        // layer thickness there, the same distance from the edge on every
        // hair: cylinders round the edge. Only the outermost layer takes up
        // the facets; a hair too short for that keeps a seventh of the
        // last level's height for its outermost layer.
        std::vector<scalar> levelScale(nCap, 1);
        if( layerEdgeFansOblique_ && nLay > 1 )
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( kf[i] < 0 || keFan[kf[i]] != 2 || noHair[i] || rimFoot[i] ) continue;
                const point& x = P[capPoints[i]];
                const scalar len = mag(x - W[i]);
                if( len < VSMALL ) continue;
                point nl; scalar d2; label t2, region;
                octree_.findNearestSurfacePoint(nl, d2, t2, region, W[i], 10, true, &layeredRegion);
                if( region < 0 || region >= nSurfPatches ) continue;
                const scalar T = surface.limitedThickness(x, W[i], t2, region);
                levelScale[i] = min(T/len, scalar(1)/(1.15*frac[nLay - 1]));
            }
        }

        // ---- points along the hairs: level 0 on the wall, level nLay is the
        // cap point itself; made when a face first uses them
        std::vector<label> levelPoint(size_t(nCap)*(nLay + 1), -1);
        colPart_.next("layer columns: groups, fit of the layer cells");
        colSub_.next("cols g: start, which columns");
        auto levelX = [&](const label v, const label j) -> point
        {
            if( j == nLay ) return P[v];
            const point w = W[root(capIndex[v])];
            if( j == 0 ) return w;
            const scalar s = frac[j]*levelScale[capIndex[v]];
            if( bent[capIndex[v]] ) return w + (s*(1 - s))*bend[capIndex[v]] + (s*s)*(P[v] - w);
            const point x = w + s*(P[v] - w);
            const label ci = capIndex[v];
            if( keptInWall[ci] >= 0 )
            {
                // a hair kept in a wall that is not flat: its levels on that wall, not on the chord (one
                // along the line where that wall meets a flat boundary: on that line, to and fro)
                point y = x;
                for( label it = 0; it < (flatOf[ci] >= 0 ? 8 : 1); ++it )
                {
                    point pw; scalar d2; label t2;
                    octree_.findNearestSurfacePointInRegion(pw, d2, t2, keptInWall[ci], y);
                    if( t2 < 0 ) return x;
                    y = flatOf[ci] >= 0 ? intoFlat(ci, pw) : pw;
                }
                if( magSqr(y - x) <= sqr(0.1*mag(P[v] - w)) ) return y;
            }
            return x;
        };
        // ---- The faces of the columns are made on all threads (the loop over the cap faces, below).
        // A new point gets its label when a face first needs it, so the labels, and the order of the
        // faces, follow from the order of the cap faces. These are taken in blocks. A block puts its faces
        // into lists of its own; where a face needs a point that is not made yet, the block notes the point
        // and puts a stand-in into the face: -2 - the point's place among all that can be made (the levels
        // of the hairs, then the others: see otherPoint). When all blocks are done the points
        // get their labels, block by block in the order they were needed, and the faces go into the mesh
        // block by block: the points and faces, and their order, are those of one thread.
        struct columnBlock
        {
            std::vector<poly> loops;
            std::vector<label> own, nei, patch;
            std::vector<label> needs;                       // the points not made yet, in the order they were needed
            std::vector<label> noted;                       // (those noted last: most are needed several times in a row)
            struct hairSide { label hair, cell, patch; bool in; };
            std::vector<hairSide> junctions;                // the closing cells at the square hairs
            label need(const label at)
            {
                if( noted.empty() ) noted.assign(1024, -1);
                if( noted[at & 1023] != at ) { noted[at & 1023] = at; needs.push_back(at); }
                return -2 - at;
            }
        };
        static thread_local columnBlock* block_ = nullptr;  // (null: the faces and points go straight into the mesh)
        const label nLevelPoints = levelPoint.size();
        // the points other than the levels of hairs: where the label of each is kept, and where it is
        struct otherPoint { label* kept; point at; };
        std::vector<otherPoint> otherPoints;
        // the label of a point that may still have to be made, kept in a place of its own
        auto madePoint = [&](label& kept, const point& at, const label number) -> label
        {
            if( kept >= 0 ) return kept;
            if( block_ ) return block_->need(nLevelPoints + number);
            kept = P.size();
            P.push_back(at);
            return kept;
        };
        // where a point of a face is, also one with a stand-in for its label
        auto placeOf = [&](const label x) -> point
        {
            if( x >= 0 ) return P[x];
            const label at = -2 - x;
            return at < nLevelPoints ? levelX(capPoints[at/(nLay + 1)], at % (nLay + 1)) : otherPoints[at - nLevelPoints].at;
        };
        auto lp = [&](const label v, const label j) -> label
        {
            if( j == nLay ) return v;
            const label i = capIndex[v];
            if( noHair[i] ) return v;
            const size_t at = j == 0 ? size_t(root(i))*(nLay + 1) : size_t(i)*(nLay + 1) + j;
            if( levelPoint[at] < 0 )
            {
                if( block_ ) return block_->need(label(at));
                const point x = levelX(v, j);
                levelPoint[at] = P.size();
                P.push_back(x);
            }
            return levelPoint[at];
        };

        // a face loop without repeated neighbours (hairs that meet)
        // (in place: a face handed over with std::move costs no new list)
        auto compact = [](poly L) -> poly
        {
            size_t k = 0;
            for( size_t i = 0; i < L.size(); ++i ) if( k == 0 || L[k - 1] != L[i] ) L[k++] = L[i];
            L.resize(k);
            while( L.size() > 1 && L.front() == L.back() ) L.pop_back();
            return L;
        };
        // The loops of a face made from many hairs (the outline of a block, its sides). Hairs that meet share
        // points: the loop may then run out along an edge and back (a spike without area), or touch itself in a
        // point. Spikes are taken out; a loop that touches itself is divided there. Each loop left has three
        // points or more and visits none twice.
        std::function<void(poly, std::vector<poly>&)> cleanLoops = [&](poly L, std::vector<poly>& out)
        {
            bool changed = true;
            while( changed && L.size() >= 3 )
            {
                changed = false;
                // repeated neighbours (taken out in place)
                const size_t n0 = L.size();
                size_t k = 0;
                for( size_t i = 0; i < n0; ++i ) if( k == 0 || L[k - 1] != L[i] ) L[k++] = L[i];
                L.resize(k);
                while( L.size() > 1 && L.front() == L.back() ) L.pop_back();
                if( L.size() != n0 ) { changed = true; continue; }
                // a spike: a, b, a
                const label n = L.size();
                for( label i = 0; i < n; ++i )
                    if( L[(i + n - 1) % n] == L[(i + 1) % n] )
                    {
                        poly K;
                        for( label k = 0; k < n; ++k ) if( k != i && k != (i + 1) % n ) K.push_back(L[k]);
                        L.swap(K);
                        changed = true;
                        break;
                    }
            }
            if( L.size() < 3 ) return;
            // a point visited twice: two loops
            const label n = L.size();
            for( label i = 0; i < n; ++i )
                for( label j = i + 2; j < n; ++j )
                    if( L[i] == L[j] )
                    {
                        cleanLoops(poly(L.begin() + i, L.begin() + j), out);
                        poly rest(L.begin() + j, L.end());
                        rest.insert(rest.end(), L.begin(), L.begin() + i);
                        cleanLoops(rest, out);
                        return;
                    }
            out.push_back(std::move(L));
        };
        // (by value: a face handed over with std::move is not copied again)
        auto addFace = [&](poly L, const label own, const label nei, const label patch)
        {
            if( block_ )
            {
                block_->loops.push_back(std::move(L)); block_->own.push_back(own);
                block_->nei.push_back(nei); block_->patch.push_back(nei < 0 ? patch : -1);
                return;
            }
            nf.push_back(std::move(L)); nfOwn.push_back(own); nfNei.push_back(nei);
            nfBoundary.push_back(nei < 0 ? 1 : 0); nfPatch.push_back(nei < 0 ? patch : -1);
        };

        // (the other boundary face at each edge of a cap face, nbrFace: found above, before the
        // closing cells at shallow junctions)

        // ---- which columns to build, and how. A column is the stack of
        // layer cells between a cap face and its image on the wall. Three
        // things make a stack that a flow solver cannot use, though each cell
        // may pass checkMesh:
        //   - the cap face is a sliver of its grid cell (the cut leaves
        //     such faces): five cells a thousandth of their neighbours;
        //   - the image on the wall has no area or lies turned over (around
        //     a sharp edge, where a layer rolls over the rim of its wall):
        //     the cells near the wall are slivers, or inverted;
        //   - the hairs lean far from the normal (the same places): thin
        //     cells stacked askew.
        // So: columns standing on too little are merged into a neighbour
        // (they share its cells), and every column, or merged group, is
        // checked cell by cell before it is built. One that fails is made as
        // a single cell from cap to wall, without layers; if that cell is
        // not valid either, it is merged with a neighbour. Layers are lost
        // only where the stack could not have been used.
        outerValues<label> grp(outerAt, nOuter, -1);
        outerValues<std::vector<label>> members(outerAt, nOuter);
        outerValues<scalar> capArea(outerAt, nOuter, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(8*size_t(nOuter))) schedule(static)
        # endif
        for( label o = 0; o < nOuter; ++o )
        {
            const label f = outerFaces[o];
            if( !capFace[f] ) continue;
            grp[f] = f; members[f].push_back(f);
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            capArea[f] = mag(a);
        }
        std::function<label(label)> gRoot = [&](label f) { while( grp[f] != f ) { const label up = grp[grp[f]]; if( grp[f] != up ) grp[f] = up; f = up; } return f; };
        auto mergeGroups = [&](const label a, const label b) -> label
        {
            const label ra = gRoot(a), rb = gRoot(b);
            if( ra == rb ) return ra;
            const label keep = min(ra, rb), drop = max(ra, rb);
            grp[drop] = keep;
            members[keep].insert(members[keep].end(), members[drop].begin(), members[drop].end());
            members[drop].clear();
            capArea[keep] += capArea[drop];
            return keep;
        };
        // the group next to group r across its longest shared edge (or -1);
        // only: groups marked so
        auto bestNeighbour = [&](const label r, const outerValues<char>* only) -> label
        {
            std::unordered_map<label, scalar> shared;
            for( const label f : members[r] )
            {
                const poly& L = nf[f];
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label g = nbrFace[f][i];
                    if( g < 0 || !capFace[g] ) continue;
                    const label rg = gRoot(g);
                    if( rg == r || (only && !(*only)[rg]) ) continue;
                    shared[rg] += mag(P[L[i]] - P[L[(i + 1) % L.size()]]);
                }
            }
            label best = -1; scalar len = 0;
            for( const auto& kv : shared )
                if( kv.second > len || (kv.second == len && kv.first < best) ) { best = kv.first; len = kv.second; }
            return best;
        };

        colSub_.next("cols g: fan blocks");
        // ---- blocks of a fan round an edge that does not run along the
        // grid: the wedges between two planes across the edge and two rays
        // of the fan are one column (see the fans in blocks in cutLayerFans.H)
        outerValues<char> blockFace(outerAt, nOuter, 0);
        label nBlocks = 0;
        {
            outerValues<unsigned long long> blockKey(outerAt, nOuter, 0);
            for( const label f : outerFaces )
            {
                if( !capFace[f] || !wedgeFace[f] ) continue;
                const label e = wedgeEdge[f];
                if( e < 0 || keFan[e] != 2 ) continue;
                const label line = keLine[e];
                // the middle of the face's extent along the edge (by its
                // feet) and round it, each point at the place it was made for
                const scalar len = keLineLength[line];
                scalar t0 = GREAT, t1 = -GREAT, a0 = GREAT, a1 = -GREAT, tFirst = 0;
                bool first = true;
                for( const label v : nf[f] )
                {
                    // (the stored place of the point, cutLayerFans.H)
                    // (a point near a corner may have been made for another line's fan: its place there says
                    // nothing here)
                    auto it = fanAt.find(v);
                    if( it != fanAt.end() && it->second.line != line ) it = fanAt.end();
                    scalar t = it != fanAt.end() ? it->second.t*keLineStep[line] : surface.lineParam(e, W[capIndex[v]]);
                    if( len > 0 )
                    {
                        if( first ) { tFirst = t; first = false; }
                        t -= len*std::floor((t - tFirst)/len + 0.5);
                    }
                    const scalar an = it != fanAt.end() ? it->second.a : surface.fanAngle(e, P[v])*scalar(keBands[e])/max(kePhi[e], VSMALL);
                    t0 = min(t0, t); t1 = max(t1, t); a0 = min(a0, an); a1 = max(a1, an);
                }
                scalar t = 0.5*(t0 + t1);
                if( len > 0 ) t -= len*std::floor(t/len);
                const label k = max(label(0), label(std::floor(t/keLineStep[line])));
                const label band = max(label(0), min(label(keLineBands[line] - 1), label(std::floor(0.5*(a0 + a1)))));
                blockKey[f] = ((static_cast<unsigned long long>(line) + 1) << 34)
                            | (static_cast<unsigned long long>(k) << 2) | static_cast<unsigned long long>(band);
                blockFace[f] = 1;
            }
            for( const label f : outerFaces )
            {
                if( !blockFace[f] ) continue;
                for( const label g : nbrFace[f] )
                    if( g > f && g < nF0 && blockFace[g] && blockKey[g] == blockKey[f] && gRoot(g) != gRoot(f) ) mergeGroups(f, g);
            }
            // The side of a block towards the next block along the edge: every
            // point of it stands on the point where the plane between the two
            // meets the edge, whatever the cut made of it. Then that side is
            // a fan of triangles from one point, flat down to the edge, also
            // where a point lies a little off the plane (with its own foot
            // such a point makes a jog in the side, and the block's first
            // cells are inside out there).
            label nOffPlane = 0, nSameFoot = 0;
            {
                std::unordered_map<unsigned long long, label> firstAt;       // line, plane -> a point standing there
                for( const label f : outerFaces )
                {
                    if( !blockFace[f] ) continue;
                    const label line = label(blockKey[f] >> 34) - 1;
                    const label k = label((blockKey[f] >> 2) & 0xffffffffULL);
                    const poly& L = nf[f];
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label g = nbrFace[f][i];
                        if( g < 0 || g >= nF0 || !blockFace[g] || label(blockKey[g] >> 34) - 1 != line ) continue;
                        const label kg = label((blockKey[g] >> 2) & 0xffffffffULL);
                        if( kg == k ) continue;
                        // the plane between the two blocks. Neighbouring stations: the one between them. Stations that
                        // are not neighbours meet where a closed line comes round to its start (the first and the last
                        // station: plane 0), and where the line bends (a corner of a box: the stations on the two sides
                        // of the bend touch beyond it): there the plane between them that lies nearest to this edge.
                        // (Taken for the line's start, the points at a bend stood on a point far along the line, and
                        // the blocks there had faces as long as the line and were open.)
                        label ks = max(k, kg);
                        if( mag(kg - k) > 1 )
                        {
                            const label nSt = max(label(1), label(std::floor(keLineTotal[line]/keLineStep[line] + 0.5)));
                            if( keLineLength[line] > 0 && mag(kg - k) >= nSt - 1 ) ks = 0;
                            else
                            {
                                const point mid = 0.5*(P[L[i]] + P[L[(i + 1) % L.size()]]);
                                scalar bestD = GREAT;
                                for( label c = min(k, kg) + 1; c <= max(k, kg); ++c )
                                {
                                    const scalar dC = mag(surface.linePoint(line, c*keLineStep[line]) - mid);
                                    if( dC < bestD ) { bestD = dC; ks = c; }
                                }
                            }
                        }
                        const point S = surface.linePoint(line, ks*keLineStep[line]);
                        const unsigned long long key = (static_cast<unsigned long long>(line) << 32) | static_cast<unsigned long long>(ks);
                        for( const label v : {L[i], L[(i + 1) % L.size()]} )
                        {
                            const label ci = capIndex[v];
                            if( flatOf[ci] >= 0 || noHair[ci] || rimFoot[ci] ) continue;
                            // (A point that stands further than half a step from that plane's point is no point
                            // of the plane: the edge is one of a face that the plane did not divide, at a corner
                            // of a box where the faces lie across the first planes of three lines. Such a point
                            // stood in the corner with every point of the outer edge whose nearest wall point is
                            // the corner, as one point: put on the plane one step along a line, it took all of
                            // them with it, 12.5 mm off the corner, at four of the eight corners of a box.)
                            if( mag(W[root(ci)] - S) > 0.5*keLineStep[line] ) { ++nOffPlane; continue; }
                            const auto ins = firstAt.emplace(key, ci);
                            if( !ins.second && root(ci) != root(ins.first->second) ) same[root(ci)] = root(ins.first->second);
                            if( getenv("CFMESH_LAYER_DEBUG") && mag(P[v] - S) > 2.0*thickMax )
                            {
                                std::ofstream of((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".far").c_str(), std::ios::app);
                                of << "plane " << v << " P " << P[v].x() << ' ' << P[v].y() << ' ' << P[v].z() << " S " << S.x() << ' ' << S.y() << ' ' << S.z()
                                   << " line " << line << " k " << k << " kg " << kg << " ks " << ks << " len " << keLineLength[line] << " total " << keLineTotal[line] << " step " << keLineStep[line] << " f " << f << " g " << g << "\n";
                            }
                            W[ci] = S;
                            W[root(ci)] = S;
                        }
                    }
                }
            }
            // Feet on the edge of a fan in blocks that coincide are one point, also where their points
            // of the outer edge are no neighbours. (Two points made at the same place along the edge on
            // different rays, with a face between them that no plane divided there, stood on the edge at
            // one position as two points: the faces along the edge took the one or the other, a gap
            // without area between them, and the first cells of the blocks there were open, at three
            // places along one edge of a box.)
            {
                std::unordered_map<unsigned long long, std::vector<label>> at;
                const scalar q = 1e-5*thickMax;
                auto cellKey = [&](const point& x, const label dx, const label dy, const label dz) -> unsigned long long
                {
                    const unsigned long long a = static_cast<unsigned long long>(static_cast<long long>(std::floor(x.x()/q)) + dx) & 0x1fffffULL;
                    const unsigned long long b = static_cast<unsigned long long>(static_cast<long long>(std::floor(x.y()/q)) + dy) & 0x1fffffULL;
                    const unsigned long long c = static_cast<unsigned long long>(static_cast<long long>(std::floor(x.z()/q)) + dz) & 0x1fffffULL;
                    return (a << 42) | (b << 21) | c;
                };
                for( label i = 0; i < nCap; ++i )
                {
                    if( kf[i] < 0 || keFan[kf[i]] != 2 || flatOf[i] >= 0 || noHair[i] || rimFoot[i] ) continue;
                    const label r = root(i);
                    if( r != i ) continue;                         // (each foot once: the points that share it follow)
                    const point& w = W[r];
                    bool found = false;
                    for( label dx = -1; dx <= 1 && !found; ++dx )
                        for( label dy = -1; dy <= 1 && !found; ++dy )
                            for( label dz = -1; dz <= 1 && !found; ++dz )
                            {
                                const auto it = at.find(cellKey(w, dx, dy, dz));
                                if( it == at.end() ) continue;
                                for( const label j : it->second )
                                    if( mag(W[j] - w) < 0.1*q ) { same[r] = root(j); found = true; ++nSameFoot; break; }
                            }
                    if( !found ) at[cellKey(w, 0, 0, 0)].push_back(r);
                }
            }
            if( nOffPlane || nSameFoot )
                Info<< "Offset layers: fans in blocks: " << nOffPlane << " points on an edge between two blocks stand off the plane between them and stay, "
                    << nSameFoot << " feet at one place of the edge made one point" << endl;
            for( const label f : outerFaces ) if( blockFace[f] && gRoot(f) == f && members[f].size() > 1 ) ++nBlocks;
            // diagnostics: every face of such a fan, its block and its extent along and round the edge
            if( const char* dbg = getenv("CFMESH_LAYER_DEBUG") )
            {
                std::ofstream ob((std::string(dbg) + ".blocks").c_str());
                ob << "# face block line station band nPts tMin tMax (in steps) aMin aMax (in bands) area\n";
                for( const label f : outerFaces )
                {
                    if( !blockFace[f] ) continue;
                    const label e = wedgeEdge[f], line = keLine[e];
                    scalar t0 = GREAT, t1 = -GREAT, a0 = GREAT, a1 = -GREAT;
                    for( const label v : nf[f] )
                    {
                        const auto it = fanAt.find(v);
                        const scalar t = it != fanAt.end() ? it->second.t : surface.lineParam(e, W[capIndex[v]])/keLineStep[line];
                        const scalar a = it != fanAt.end() ? it->second.a : surface.fanAngle(e, P[v])*scalar(keBands[e])/max(kePhi[e], VSMALL);
                        t0 = min(t0, t); t1 = max(t1, t); a0 = min(a0, a); a1 = max(a1, a);
                    }
                    vector ar; point c;
                    polyGeometry(nf[f], P, ar, c);
                    ob << f << ' ' << gRoot(f) << ' ' << line << ' ' << label((blockKey[f] >> 2) & 0xffffffffULL) << ' ' << label(blockKey[f] & 3)
                       << ' ' << label(nf[f].size()) << ' ' << t0 << ' ' << t1 << ' ' << a0 << ' ' << a1 << ' ' << mag(ar) << "\n";
                    // every corner: place along the edge by its foot and by the point itself, angle, and what it was made for
                    ob << "#v " << f;
                    for( const label v : nf[f] )
                    {
                        const auto it = fanAt.find(v);
                        ob << " | " << surface.lineParam(e, W[capIndex[v]])/keLineStep[line] << ' ' << (it != fanAt.end() ? it->second.t : -99) << ' '
                           << (it != fanAt.end() ? it->second.a : -99) << (forcedFoot.count(v) ? " F" : " -");
                    }
                    ob << "\n";
                }
            }
            if( nBlocks )
                Info<< "Offset layers: " << nBlocks << " blocks of wedges in the fans round sharp edges that do not run along the grid" << endl;
        }

        // columns standing on a sliver join a neighbour
        outerValues<char> notWedge(outerAt, nOuter, 1);
        for( const label f : outerFaces ) if( wedgeFace[f] ) notWedge[f] = 0;
        label nSliverFaces = 0;
        outerValues<char> sliver(outerAt, nOuter, 0);
        const label maxSliverGroup = 6;
        if( layerMinColumnFraction_ > 0 )
        {
            // A column beside a block of a fan, standing on a narrow piece of a grid face that the fan's
            // side ray has cut off: it joins the column behind it (away from the fan) already when it
            // stands on less than knifeEdgeFanSideFraction of a grid face. Such a column and the block
            // divide the edge differently; with its centre close to the fan's side and most of a
            // station away along the edge, the face between the two is steep (swept wing: these were
            // the 41 faces over 70 degrees left by the fans; 26, 4, 2 at 0.25, 0.5, 0.8).
            const scalar besideFrac = layerFanSideFraction_;
            outerValues<char> besideBlock(outerAt, nOuter, 0), behind(outerAt, nOuter, 0);
            if( layerEdgeFansOblique_ && besideFrac > 0 )
                for( const label f : outerFaces )
                {
                    if( !capFace[f] || wedgeFace[f] ) continue;
                    for( const label g : nbrFace[f] )
                        if( g >= 0 && g < nF0 && blockFace[g] ) { besideBlock[f] = 1; break; }
                }
            for( const label f : outerFaces ) behind[f] = notWedge[f] && !besideBlock[f];
            // the faces smaller than that, the smallest first (a face that is not small stands in no
            // group that is). Not the wedges of a fan: they are narrow by design, and joined
            // to the column beside the fan they would spoil it.
            struct smallFace { scalar area, h2, frac; label f; };
            std::vector<smallFace> order;
            gatherInOrder<smallFace>(nOuter, order, [&](const label o, std::vector<smallFace>& mine)
            {
                const label f = outerFaces[o];
                if( !capFace[f] || wedgeFace[f] ) return;
                const label own = nfOwn[f];
                if( own < 0 || own >= label(refVol.size()) || refVol[own] <= 0 ) return;
                const scalar h2 = std::pow(refVol[own], 2.0/3.0);
                const scalar frac = besideBlock[f] ? max(besideFrac, layerMinColumnFraction_) : layerMinColumnFraction_;
                if( capArea[f] < frac*h2 ) mine.push_back(smallFace{capArea[f], h2, frac, f});
            });
            std::sort(order.begin(), order.end(), [](const smallFace& a, const smallFace& b)
                { return a.area < b.area || (a.area == b.area && a.f < b.f); });
            for( const smallFace& x : order )
            {
                const label f = x.f;
                const scalar h2 = x.h2, frac = x.frac;
                if( x.area < layerMinColumnFraction_*h2 ) sliver[f] = 1;
                label r = gRoot(f);
                // (the group as it stands: an earlier merge may have made it large enough)
                while( capArea[r] < frac*h2 && label(members[r].size()) < maxSliverGroup )
                {
                    label nb = besideBlock[f] ? bestNeighbour(r, &behind) : label(-1);
                    if( nb < 0 ) nb = bestNeighbour(r, &notWedge);
                    if( nb < 0 || label(members[r].size() + members[gRoot(nb)].size()) > maxSliverGroup ) break;
                    r = mergeGroups(r, nb);
                    ++nSliverFaces;
                }
            }
        }

        // (the geometry of a face and of a closed cell, loopGeometry and shapeOf: above, before the
        // closing cells at shallow junctions)
        // the cell between levels j0 (wall side) and j1 (cap side) of the
        // columns of a group taken together; also the area vector of its
        // wall-side faces (they look at the wall)
        // With the fans in blocks: the surface's vertices on a line of sharp edges between two feet that
        // stand on it, from the first foot to the second (the short way round a closed line). The face
        // between two hairs runs along them at the wall as it is built (withKnifePoints, below), and the
        // cell that is tested has them too. Tested with the edge taken as straight between the feet, a
        // wedge thinner than the edge bends passed and was built inside out. (A rim of 360 sides: a
        // column on a flat triangle, its three feet 10.7 mm apart on the rim and its first cell 0.25 mm
        // thick, where the rim stands 0.08 mm off the chord.)
        auto bendBetween = [&](const label u, const label v, loop& out)
        {
            if( !layerEdgeFansOblique_ || keA.empty() ) return;
            const point a = W[root(capIndex[u])], b = W[root(capIndex[v])];
            if( magSqr(a - b) < VSMALL ) return;
            std::vector<std::pair<label, scalar>> la, lb;
            surface.knifeLinesAt(a, 1e-4*mag(P[u] - a), la);
            if( la.empty() ) return;
            surface.knifeLinesAt(b, 1e-4*mag(P[v] - b), lb);
            label line = -1; scalar ta = 0, tb = 0;
            for( const auto& x : la )
            {
                for( const auto& y : lb )
                    if( x.first == y.first ) { line = x.first; ta = x.second; tb = y.second; break; }
                if( line >= 0 ) break;
            }
            if( line < 0 ) return;
            const scalar len = keLineLength[line];
            const bool round = len > 0 && mag(tb - ta) > 0.5*len;
            const scalar total = round ? len - mag(tb - ta) : mag(tb - ta);
            const bool up = round ? ta > tb : tb > ta;
            std::vector<std::pair<scalar, label>> between;
            std::vector<point> at;
            for( const label e : keLineEdges[line] )
            {
                const scalar el = surface.keLen[e];
                for( const scalar tv : {keT0[e], keT0[e] + el} )
                {
                    if( tv != keT0[e] + el && e != keLineEdges[line].front() ) continue;
                    scalar way = up ? tv - ta : ta - tv;
                    if( round && way < 0 ) way += len;
                    if( way <= 1e-9*el || way >= total - 1e-9*el ) continue;
                    const bool atA = (tv == keT0[e]) != bool(keFlip[e]);
                    between.push_back(std::make_pair(way, label(at.size())));
                    at.push_back(atA ? keA[e] : keB[e]);
                }
            }
            std::sort(between.begin(), between.end());
            for( const auto& w : between ) out.push_back(at[w.second]);
        };
        auto groupCell = [&](const label r, const label j0, const label j1, std::vector<loop>& out, vector& wallSide)
        {
            out.clear(); wallSide = Zero;
            for( const label f : members[r] )
            {
                const poly& L = nf[f];
                loop X;
                for( size_t i = 0; i < L.size(); ++i )
                {
                    X.push_back(levelX(L[i], j0));
                    if( j0 == 0 ) bendBetween(L[i], L[(i + 1) % L.size()], X);
                }
                { vector a; point c; loopGeometry(X, a, c); wallSide += a; }
                // (a wedge of a fan has no wall face: its feet lie along the
                // edge, and where the edge bends between them the faces
                // beside it follow the bend)
                // (Only for the fans in blocks. For the ordinary fans the test keeps that
                // face: where the feet enclose an area, at a corner, the column is not built;
                // built without the face it left an open cell on a plate and on a box.)
                if( !(j0 == 0 && wedgeFace[f] && layerEdgeFansOblique_) ) out.push_back(X);
                X.clear();
                for( label i = label(L.size()) - 1; i >= 0; --i ) X.push_back(levelX(L[i], j1));
                out.push_back(X);
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label g = nbrFace[f][i];
                    if( g >= 0 && capFace[g] && gRoot(g) == r ) continue;
                    const label u = L[i], v = L[(i + 1) % L.size()];
                    X.clear();
                    X.push_back(levelX(u, j1));
                    for( label j = j1; j >= j0; --j ) X.push_back(levelX(v, j));
                    if( j0 == 0 ) bendBetween(v, u, X);
                    for( label j = j0; j < j1; ++j ) X.push_back(levelX(u, j));
                    out.push_back(X);
                }
            }
        };
        // The sides of a cell of several layers (a core, a top, a whole column as one cell) as they are
        // built: one face for each layer of the column beside it, not one face from the cell's bottom to
        // its top. Each of them must see the cell's centre. (With the fans in blocks, where points of the
        // outer edge over a wall stand on the sharp edge: two hairs that end 0.4 mm apart on the edge and
        // start 7 mm apart, across the edge, have a side between them that turns by a right angle on its
        // way up. As one face it saw the centre of the first cell of six layers; of its six pieces the
        // lowest did not, and the cell was built inside out: 49 first cells of columns beside the fans of
        // a box with layers eight cells thick.)
        auto piecesSee = [&](const label r, const label j0, const label j1, const std::vector<loop>& faces, const cellShape& q, const bool always = false) -> bool
        {
            if( (!layerEdgeFansOblique_ && !always) || j1 - j0 < 2 ) return true;
            scalar aTot = 0;
            for( const loop& X : faces ) { vector a; point c; loopGeometry(X, a, c); aTot += mag(a); }
            const scalar need = 0.02*3*q.vol/max(aTot, VSMALL);
            loop X;
            for( const label f : members[r] )
            {
                const poly& L = nf[f];
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label g = nbrFace[f][i];
                    if( g >= 0 && capFace[g] && gRoot(g) == r ) continue;
                    const label u = L[i], v = L[(i + 1) % L.size()];
                    for( label j = j0; j < j1; ++j )
                    {
                        X.clear();
                        X.push_back(levelX(u, j + 1)); X.push_back(levelX(v, j + 1)); X.push_back(levelX(v, j));
                        if( j == 0 ) bendBetween(v, u, X);
                        X.push_back(levelX(u, j));
                        vector a; point c;
                        loopGeometry(X, a, c);
                        if( mag(a) <= 1e-9*aTot ) continue;
                        if( (a & (c - q.centre)) < need*mag(a) ) return false;
                    }
                }
            }
            return true;
        };
        const scalar cosMaxSkew = std::cos(min(max(layerMaxSkewDeg_, scalar(0)), scalar(89.9))*constant::mathematical::pi/180.0);
        // can the group be built as nLay layer cells?
        // why a group was not built with layers: 1 a cell without volume, 2 a
        // face that does not see its cell's centre, 3 pinched at the wall,
        // 4 leaning
        // core: the number of first layers a wedge column builds as one cell
        // (1: none joined), see where the cells are numbered; coreSet: found
        // here already, for a block
        outerValues<label> core(outerAt, nOuter, 1);
        outerValues<char> coreSet(outerAt, nOuter, 0);
        // top: the number of outermost layers a block builds as one cell (1:
        // none joined). The outermost layer of a block lies between the
        // last level, a cylinder round the edge, and the faces the cut made
        // of the layers' outer edge; where it is thin and those faces are
        // tilted, it takes the layer below with it.
        outerValues<label> top(outerAt, nOuter, 1);
        outerValues<char> why(outerAt, nOuter, 0);
        outerValues<label> whyLayer(outerAt, nOuter, -1);          // the layer it failed at (diagnostics)
        outerValues<scalar> whyValue(outerAt, nOuter, 0);
        // a column of a stack several grid cells thick: its height (volume over mean cross-section)
        // against the size of the grid cell its cap face was cut from
        // (a column with a bent hair: at a sharp edge or corner, left out of the gradual retraction, see layersFit)
        auto bentColumn = [&](const label r) -> bool
        {
            for( const label f : members[r] )
                for( const label v : nf[f] )
                    if( bent[capIndex[v]] ) return true;
            return false;
        };
        auto tallColumn = [&](const label r) -> bool
        {
            if( layerTallColumn_ <= 0 ) return false;
            const label own = nfOwn[r];
            if( own < 0 || own >= label(refVol.size()) || refVol[own] <= 0 ) return false;
            std::vector<loop> whole;
            vector ws;
            groupCell(r, 0, nLay, whole, ws);
            const cellShape qw = shapeOf(whole);
            const scalar a0 = mag(ws), a1 = capArea[r];
            return qw.vol > 0 && a1 > VSMALL && 3*qw.vol/(a0 + a1 + std::sqrt(a0*a1)) >= layerTallColumn_*std::cbrt(refVol[own]);
        };
        // A column with a point on a ray of a fan in blocks, or beyond the fans' ends in a corner: its
        // side along the fan is divided at every plane across the edge and at every point of the ray, in
        // pieces down to a twentieth of a step wide (a point nearer to a plane than that is on it). A cell
        // of many small faces as a block is, and judged as one: by the height of its centre above each
        // face, not by the share of its volume under each, which calls every small face bad. (A box, 12
        // layers 0.1 m thick: 2 columns beside a fan made as one cell for a side piece 0.6 mm wide, a 26th
        // of an even share where a 20th is asked.)
        auto onLattice = [&](const label r) -> bool
        {
            if( !layerEdgeFansOblique_ ) return false;
            for( const label f : members[r] )
                for( const label v : nf[f] )
                {
                    const auto it = fanAt.find(v);
                    if( it == fanAt.end() ) continue;
                    const auto& c = it->second;
                    if( c.corner >= 0 || (c.a >= 0 && c.a <= keLineBands[c.line]) ) return true;
                }
            return false;
        };
        // A face in triangles from one of its corners, as the mesh check takes it (face-tets): every
        // triangle must see the cell's centre, from at least a twentieth of the height the whole face
        // sees it from. all: from every corner (a side piece, whose other cell is not known here: the
        // check needs one corner that serves both cells); else from some corner. Triangles without
        // area (three points in a line) are passed over.
        // (A flat wall at a shallow junction: columns in a few cells passed with every face seeing
        // its cell's centre as a whole, and the faces between their cells, 14 corners and 0.6 mm
        // across, slightly warped, under a first cell 0.04 mm high, failed the face-tet check, as did
        // side pieces 0.24 mm by 0.03 mm: 88 failures became 104.)
        auto trianglesSee = [&](const loop& X, const point& centre, const bool all) -> bool
        {
            const label n = X.size();
            if( n < 3 ) return true;
            vector A; point C;
            loopGeometry(X, A, C);
            const scalar mA = mag(A);
            if( mA < VSMALL ) return true;
            scalar s = (A & (C - centre));
            const scalar sign = s < 0 ? -1 : 1;
            const scalar need = 0.05*mag(s)/mA;
            // (and in triangles round the face's own centre, the mesh check's other way)
            for( label i = 0; i < n; ++i )
            {
                const vector a = 0.5*((X[i] - C) ^ (X[(i + 1) % n] - C));
                const scalar ma = mag(a);
                if( ma < 1e-6*mA ) continue;
                if( sign*(a & (C - centre)) < need*ma ) return false;
            }
            bool some = false;
            for( label b = 0; b < n; ++b )
            {
                bool good = true;
                for( label i = 1; i + 1 < n && good; ++i )
                {
                    const point& x1 = X[(b + i) % n];
                    const point& x2 = X[(b + i + 1) % n];
                    const vector a = 0.5*((x1 - X[b]) ^ (x2 - X[b]));
                    const scalar ma = mag(a);
                    if( ma < 1e-6*mA ) continue;
                    if( sign*(a & (X[b] - centre)) < need*ma ) good = false;
                }
                if( good ) some = true;
                else if( all ) return false;
            }
            return some;
        };
        // A cap shared by two otherwise valid rows needs one common
        // diagonal. Also inspect the side strips with the same volume
        // centre before accepting an outer-row alternative.
        outerValues<char> clearanceState(outerAt, nOuter, 0);
        outerValues<char> outerProblem(outerAt, nOuter, 0);
        auto clearPanel = [&](const loop& x,const point& o,const point* other)
        {
            point fc;
            vector a;
            loopGeometry(x,a,fc);
            return localRepair::clearAtCentres
            (
                x.size(),[&](label i) -> const point& { return x[i]; },
                fc,o,other,1e-7*Foam::sqrt(mag(a))
            );
        };
        auto layersFit = [&](const label r) -> bool
        {
            std::vector<loop> cellFaces;
            vector wallSide;
            point below = Zero;
            bool block = members[r].size() > 1;
            for( const label f : members[r] ) if( !blockFace[f] ) { block = false; break; }
            const bool lattice = !block && onLattice(r);
            label jFirst = 0;
            if( block )
            {
                // A block follows the line of its edge, and where that line
                // is curved its innermost cells, thin wedges on the edge,
                // are thinner than the block is bent: they do not see their
                // own centre. As many of the first layers as it takes are
                // one cell (the core). That costs the wall nothing: a wedge
                // touches the wall along the edge only.
                // (Where the layer right above the core fails, or the one above that, and the cells from
                // there to the cap cannot be one either, the core takes it in and the search goes on from
                // there, as long as the core stays within the lower half of the layers: a face of the
                // block whose feet stand spread along a bent edge turns over just above the wall, where
                // the hairs' spread is less than the edge's bend. A rim of 360 sides: a block of 18 faces
                // with the second layer's floor turned over on one flat triangle 0.06 mm wide; taken
                // apart, that triangle carried no valid column of its own.)
                label m = 1, mFrom = 1, nTop = 1;
                for( ;; )
                {
                m = mFrom;
                bool found = false;
                cellShape q{0, point::zero, -1, -1};
                for( ; m <= nLay; ++m )
                {
                    groupCell(r, 0, m, cellFaces, wallSide);
                    q = shapeOf(cellFaces);
                    if( q.vol > 0 && q.worstHeight >= 0.05 && piecesSee(r, 0, m, cellFaces, q) ) { found = true; break; }
                }
                if( !found ) { why[r] = 2; whyLayer[r] = 0; whyValue[r] = q.worstHeight; return false; }
                below = q.centre;
                label jFail = -1;
                scalar failValue = 0;
                for( label j = m; j < nLay; ++j )
                {
                    groupCell(r, j, j + 1, cellFaces, wallSide);
                    const cellShape q2 = shapeOf(cellFaces);
                    bool ok = q2.vol > 0 && q2.worstHeight >= 0.05;
                    if( ok )
                    {
                        const vector d = below - q2.centre;
                        ok = (d & wallSide) >= cosMaxSkew*mag(d)*mag(wallSide);
                    }
                    if( !ok ) { jFail = j; failValue = q2.worstHeight; break; }
                    below = q2.centre;
                }
                nTop = 1;
                if( jFail >= 0 )
                {
                    bool found2 = false;
                    for( label jt = jFail; jt >= m; --jt )
                    {
                        groupCell(r, jt, nLay, cellFaces, wallSide);
                        const cellShape q2 = shapeOf(cellFaces);
                        if( q2.vol > 0 && q2.worstHeight >= 0.05 && piecesSee(r, jt, nLay, cellFaces, q2) ) { nTop = nLay - jt; found2 = true; break; }
                    }
                    if( !found2 && jFail - m < 2 && 2*(jFail + 1) <= nLay ) { mFrom = jFail + 1; continue; }
                    if( !found2 )
                    {
                        why[r] = 2; whyLayer[r] = jFail; whyValue[r] = failValue;
                        // diagnostics: the faces of the layer cell that failed, and of the top cell from there
                        if( getenv("CFMESH_LAYER_DEBUG") )
                        {
                            std::ofstream ob((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".blockcell").c_str(), std::ios::app);
                            for( int pass = 0; pass < 2; ++pass )
                            {
                                groupCell(r, jFail, pass == 0 ? jFail + 1 : nLay, cellFaces, wallSide);
                                const cellShape q2 = shapeOf(cellFaces);
                                ob << "block " << r << (pass == 0 ? " layer " : " top from layer ") << jFail << " vol " << q2.vol << " worstHeight " << q2.worstHeight
                                   << " centre " << q2.centre.x() << ' ' << q2.centre.y() << ' ' << q2.centre.z() << " faces " << label(cellFaces.size())
                                   << " below-centre lean " << ((below - q2.centre) & wallSide)/max(mag(below - q2.centre)*mag(wallSide), VSMALL)
                                   << " piecesSee " << label(piecesSee(r, jFail, pass == 0 ? jFail + 1 : nLay, cellFaces, q2)) << "\n";
                                for( const loop& X : cellFaces )
                                {
                                    vector A; point C;
                                    loopGeometry(X, A, C);
                                    if( mag(A) < VSMALL ) continue;
                                    const scalar hgt = (A & (C - q2.centre))/mag(A);
                                    ob << (hgt < 0 ? " BAD" : " ok ") << " height " << hgt << " area " << mag(A) << " :";
                                    for( const point& x : X ) ob << " (" << x.x() << ' ' << x.y() << ' ' << x.z() << ")";
                                    ob << "\n";
                                }
                            }
                        }
                        return false;
                    }
                }
                break;
                }
                core[r] = m; coreSet[r] = 1; top[r] = nTop;
                return true;
            }
            // A column many times taller than wide (a stack several cells thick) is a poor
            // single cell: twenty layer cells of each column beside it meet it at 85 degrees
            // (wing tip in fine cells, 2026-11-29: 252 such cells carried 5000 of those faces, and
            // the final repair spent its time merging the layers round them). Such a column
            // keeps its layers above a first cell that takes the first m of them, where the
            // first layers on their own have no volume or do not see their centre. (The lean
            // allowed is the same for every column: layer cells leaning 63 degrees stopped the
            // Rotor 37 flow run.)
            const bool tall = tallColumn(r);
            // Mark the first unsafe level while the original cell
            // geometry is already available. A good wall face does not
            // certify the caps farther from the wall.
            const bool checkCaps=nLay>=3 && members[r].size()==1 && !lattice
                && !wedgeFace[r] && !blockFace[r] && nf[r].size()>=4 && !bentColumn(r);
            label problem=-1, clearanceProblem=-1;
            clearanceState[r]=0;
            if( layerPreserveFirst_ ) outerProblem[r]=0;
            auto fitsFrom = [&](const label m) -> bool
            {
                for( label j = jFirst; j < nLay; ++j )
                {
                    // (the first m layers are one cell)
                    if( j == 0 && m > 1 ) { groupCell(r, 0, m, cellFaces, wallSide); }
                    else if( j > 0 && j < m ) continue;
                    else groupCell(r, j, j + 1, cellFaces, wallSide);
                    const cellShape q = shapeOf(cellFaces);
                    if( q.vol <= 0 ) { why[r] = 1; whyLayer[r] = j; return false; }
                    if( j == 0 && m > 1 && !piecesSee(r, 0, m, cellFaces, q) ) { why[r] = 2; whyLayer[r] = j; whyValue[r] = 0; return false; }
                    if( (block || lattice) ? q.worstHeight < 0.05 : q.worstFace < 0.05 )
                    {
                        why[r] = 2; whyLayer[r] = j; whyValue[r] = (block || lattice) ? q.worstHeight : q.worstFace;
                        // diagnostics: the faces of that cell that hardly see its centre
                        if( getenv("CFMESH_LAYER_DEBUG") )
                        {
                            std::ofstream ob((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".blockcell").c_str(), std::ios::app);
                            ob << "block " << r << " layer " << j << " vol " << q.vol << " centre " << q.centre.x() << ' ' << q.centre.y() << ' ' << q.centre.z()
                               << " faces " << label(cellFaces.size()) << "\n";
                            for( const loop& X : cellFaces )
                            {
                                vector A; point C;
                                loopGeometry(X, A, C);
                                if( mag(A) < VSMALL ) continue;
                                const scalar hgt = (A & (C - q.centre))/mag(A);
                                ob << (hgt < 0 ? " BAD" : " ok ") << " height " << hgt << " area " << mag(A) << " :";
                                for( const point& x : X ) ob << " (" << x.x() << ' ' << x.y() << ' ' << x.z() << ")";
                                ob << "\n";
                            }
                        }
                        return false;
                    }
                    // Both centres of this interface are now available.
                    // Side strips can still be split by the next column,
                    // so they cannot by themselves justify dropping a row.
                    if( checkCaps && m==1 && j && clearanceProblem<0
                     && !clearPanel(cellFaces[0],q.centre,&below) )
                        clearanceProblem=j;
                    if( checkCaps && m==1 && problem<0
                     && (!trianglesSee(cellFaces[0],q.centre,false)
                      || !trianglesSee(cellFaces[1],q.centre,false)) ) problem=j;
                    if( j == 0 )
                    {
                        // the wall faces: at least a quarter of the cap's area,
                        // or the cells next to the wall are slivers
                        // (a wedge of a fan stands on the edge by design)
                        bool wedge = true;
                        for( const label f : members[r] ) if( !wedgeFace[f] ) { wedge = false; break; }
                        // (a tall column narrows gently whatever it stands on: like a wedge, it may stand on a line or a point)
                        if( !wedge && !tall && mag(wallSide) < 0.25*capArea[r] ) { why[r] = 3; return false; }
                    }
                    else
                    {
                        // the faces between this cell and the one below against
                        // the line joining their centres
                        const vector d = below - q.centre;
                        if( (d & wallSide) < cosMaxSkew*mag(d)*mag(wallSide) ) { why[r] = 4; whyLayer[r] = j; return false; }
                    }
                    below = q.centre;
                }
                return true;
            };
            if( fitsFrom(1) )
            {
                const bool extra=problem<0 && clearanceProblem>=0;
                if( extra ) { problem=clearanceProblem; clearanceState[r]=1; }
                if( problem<0 ) return true;
                if( layerPreserveFirst_ ) outerProblem[r]=1;
                // Prefer a thicker last cell over changing first height.
                // The wall and the outer cap stay fixed in both cases.
                const char before = why[r];
                const label layer = whyLayer[r];
                const scalar value = whyValue[r];
                // Check every level and both sides of each internal cap.
                // Every base point has to work at a shared face. On a
                // divided side also check the actual strips of the base.
                auto visible = [&](label m, label t)
                {
                    vector lower = Zero;
                    for( label j=0, to; j<nLay; j=to )
                    {
                        to = !j ? m : j==nLay-t ? nLay : j+1;
                        groupCell(r,j,to,cellFaces,wallSide);
                        const cellShape q=shapeOf(cellFaces);
                        if( !(q.vol>0 && q.worstFace>=0.05)
                         || !trianglesSee(cellFaces[0],q.centre,j!=0)
                         || !trianglesSee(cellFaces[1],q.centre,true) ) return false;
                        if( extra && (!clearPanel(cellFaces[0],q.centre,j ? &lower : nullptr)
                            || !clearPanel(cellFaces[1],q.centre,nullptr)) ) return false;
                        if( j )
                        {
                            const vector d=lower-q.centre;
                            if( (d & wallSide)<cosMaxSkew*mag(d)*mag(wallSide) ) return false;
                        }
                        lower=q.centre;
                        if( !piecesSee(r, j, to, cellFaces, q, true) ) return false;
                        for( label k=j; k<to; ++k )
                        {
                            if( to>j+1 ) groupCell(r,k,k+1,cellFaces,wallSide);
                            for( size_t i=2; i<cellFaces.size(); ++i )
                                if( !trianglesSee(cellFaces[i],q.centre,true)
                                 || (extra && !clearPanel(cellFaces[i],q.centre,nullptr)) ) return false;
                        }
                    }
                    return true;
                };
                bool kept=false;
                for( label t=max(label(2), nLay-problem); t<nLay && t<=4; ++t )
                {
                    if( extra )
                    {
                        // Merging the outside layers can turn a modest
                        // growth ratio into a large jump. Check the actual
                        // rails, including any limited or projected hair.
                        const label k=nLay-t;
                        bool graded=true;
                        for( label v : nf[members[r][0]] )
                        {
                            const point a=levelX(v,k);
                            const scalar prev=mag(a-levelX(v,k-1));
                            const scalar last=mag(levelX(v,nLay)-a);
                            if( !(prev>VSMALL && last<=2.5*prev) ) graded=false;
                        }
                        if( !graded ) continue;
                    }
                    if( !visible(1,t) ) continue;
                    core[r]=1; top[r]=t; coreSet[r]=1;
                    if( extra ) clearanceState[r]=2;
                    kept=true;
                    break;
                }
                for( label m=max(label(2), problem+1); !extra && !kept && m<nLay && m<=4; ++m )
                {
                    if( frac[m] > 5*frac[1] ) break;
                    if( fitsFrom(m) && visible(m,1) )
                    {
                        core[r] = m;
                        coreSet[r] = 1;
                        break;
                    }
                }
                why[r] = before; whyLayer[r] = layer; whyValue[r] = value;
                return true;
            }
            // (with boundaryLayers/gradualRetraction any column keeps the layers above a first cell that
            // takes the failing ones, not only a tall one; not one pinched at the wall, which fails as
            // any first cell)
            // (nor a wedge or block of a fan or a column on a fan's ray, which have their own ways: on a
            // wing tip's sharp trailing edge cones and wedges with their first layers joined so, and the
            // cells without layers beside them, were 8 invalid cells, and the final repair took a whole
            // column into the wall for one of them)
            bool ordinary = layerRetractRatio_ > 1 && why[r] != 3 && !block && !lattice;
            if( ordinary ) for( const label f : members[r] ) if( wedgeFace[f] || blockFace[f] ) { ordinary = false; break; }
            // (nor a column with a bent hair, at a sharp edge or corner: at the corner of a wing tip's
            // trailing edge a leaning column kept four layers above a first cell of eight, and the cell
            // without layers beside it, a pyramid on the corner point that is joined with that column
            // into one cell otherwise, stood alone and inside out; the final repair took a whole column
            // into the wall for it, 39 faces up to 7.8 mm off the surface, and the retreat made it worse
            // round by round)
            if( ordinary && bentColumn(r) ) ordinary = false;
            if( why[r] == 0 || !(tall || ordinary) ) return false;
            const char why0 = why[r]; const label layer0 = whyLayer[r]; const scalar value0 = whyValue[r];
            for( label m = max(label(2), layer0 + 1); m < nLay; )
            {
                why[r] = 0; whyLayer[r] = -1;
                if( fitsFrom(m) ) { core[r] = m; coreSet[r] = 1; why[r] = 0; return true; }
                m = max(m + 1, whyLayer[r] + 1);
            }
            why[r] = why0; whyLayer[r] = layer0; whyValue[r] = value0;
            return false;
        };
        // is the group valid as one cell from cap to wall?
        auto oneCellFits = [&](const label r) -> bool
        {
            std::vector<loop> cellFaces;
            vector wallSide;
            groupCell(r, 0, nLay, cellFaces, wallSide);
            const cellShape q = shapeOf(cellFaces);
            return q.vol > 0 && (onLattice(r) ? q.worstHeight : q.worstFace) > 0.01 && piecesSee(r, 0, nLay, cellFaces, q);
        };

        // the largest skewness of the boundary faces of the group built as one
        // cell (its wall faces, and its sides that lie on the boundary), by
        // the mesh check's formula: how far the cell's centre lies to the
        // side of the face, against 0.4 of its distance from the face or the
        // face's own extent that way. A cell that leans by more than about 58
        // degrees over a small wall face fails the check (4) by that alone.
        auto oneCellSkew = [&](const label r) -> scalar
        {
            std::vector<loop> cellFaces;
            vector wallSide;
            groupCell(r, 0, nLay, cellFaces, wallSide);
            const cellShape q = shapeOf(cellFaces);
            if( q.vol <= 0 ) return GREAT;
            scalar worst = 0;
            auto faceSkew = [&](const loop& X)
            {
                vector a; point c;
                loopGeometry(X, a, c);
                if( mag(a) < VSMALL ) return;
                const vector n = a/mag(a);
                const vector Cpf = c - q.centre;
                const vector d = n*(n & Cpf);
                vector sv = Cpf - d;
                const scalar ms = mag(sv);
                if( ms < VSMALL ) return;
                sv /= ms;
                scalar fd = 0.4*mag(d) + VSMALL;
                for( const point& x : X ) fd = max(fd, mag(sv & (x - c)));
                worst = max(worst, ms/fd);
            };
            for( const label f : members[r] )
            {
                const poly& L = nf[f];
                if( !wedgeFace[f] )
                {
                    loop X;
                    for( const label v : L ) X.push_back(levelX(v, 0));
                    faceSkew(X);
                }
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label g = nbrFace[f][i];
                    if( g >= 0 && capFace[g] ) continue;
                    if( g >= 0 && nfPatch[g] != nfPatch[f] ) continue;      // (a side in another patch: strips, judged by the repair)
                    const label u = L[i], v = L[(i + 1) % L.size()];
                    loop X;
                    X.push_back(levelX(u, nLay));
                    for( label j = nLay; j >= 0; --j ) X.push_back(levelX(v, j));
                    for( label j = 0; j < nLay; ++j ) X.push_back(levelX(u, j));
                    faceSkew(X);
                }
            }
            return worst;
        };

        // 0: layers, 1: one cell, 2: no column, 3: open (no cell of its own:
        // the grid cell above the face reaches down to the wall, see below)
        // A merged group exists to carry layers on a sliver. If it cannot,
        // it is taken apart again (one cell over several faces would be a
        // giant beside the layer cells around it), and each face is decided
        // on its own; a sliver on its own never carries layers.
        // A face that fits neither way gets no column: it stays a wall face
        // where it is, the layer thickness off the wall. That fills a corner
        // of the flow with solid no larger than the face times the layer
        // thickness, and is always valid; it is the last resort, and counted.
        // (a sliver many times taller than wide: with layers, see layersFit)
        // A wedge on its own with its first layers joined for their aspect ratio, as they will be where
        // the cells are numbered: is there a number of them for which every side of the joined cell, in
        // its pieces, sees the cell's centre?
        auto wedgeCoreFits = [&](const label f) -> bool
        {
            if( !wedgeFace[f] ) return true;
            scalar hair = 0, longest = 0; label nH = 0;
            const poly& L = nf[f];
            for( size_t i = 0; i < L.size(); ++i )
            {
                hair += mag(P[L[i]] - W[root(capIndex[L[i]])]); ++nH;
                longest = max(longest, mag(P[L[i]] - P[L[(i + 1) % L.size()]]));
            }
            hair /= scalar(max(nH, label(1)));
            const scalar across = min(capArea[f]/max(longest, VSMALL), hair);
            const scalar limit = 0.5*(repair_.maxAspect > 0 ? repair_.maxAspect : scalar(900));
            label m = coreSet[f] ? core[f] : label(1);
            const label m0 = m;
            while( m < nLay && longest > limit*frac[m]*across ) ++m;
            if( m == m0 ) return true;
            std::vector<loop> cellFaces;
            vector wallSide;
            for( ; m < nLay; ++m )
            {
                groupCell(f, 0, m, cellFaces, wallSide);
                const cellShape q = shapeOf(cellFaces);
                if( q.vol > 0 && piecesSee(f, 0, m, cellFaces, q) ) return true;
            }
            return false;
        };
        // A column where the retreat (boundaryLayers/retreatFromFailedColumns) has thinned the stack
        // to little more than the first layer asked for: one cell, not all the layers squeezed into
        // that height. Thinning scales every layer alike, so a stack at a tenth or a fiftieth has
        // layer cells a tenth or a fiftieth as thick as asked on cells as wide as before, beside
        // columns that are not thinned. (A propeller, 6 layers of 0.4 to 1 mm in cells of 0.8 to
        // 3 mm: where the retreat thinned to a fiftieth the layer cells were 8 to 20 um thick beside
        // cells of 1.5 mm, volume ratio 315 across a face, and the flow solver diverged in those
        // cells within 80 iterations; with the layers thinned to a tenth at most it had 1268 faces
        // with an interpolation weight under 0.05 against 184.) As one cell the column is as high as
        // the first layer asked for, or lower: the wall keeps a cell of about the height asked for
        // there. Where one cell does not fit the layers are kept. Not the wedges and blocks of a
        // fan: at a sharp edge the retreat keeps half a cell.
        // Off by default (boundaryLayers/retreatOneCellBelow 0): the squeezed columns are counted
        // and the log says so. (Rotor 37, 5 layers of 0.05 to 0.14 mm, a tip gap of 0.36 mm: with
        // 1.5 its 5499 squeezed columns as one cell took the layers off 4 % of the blade tip and
        // changed the counts of the mesh check by under 3 %, on a mesh whose flow results are
        // validated with the layers squeezed. The propeller's squeezed layers came from a wall check
        // that counted flat end caps as off the surface, see wallCheck; with that put right it has
        // none.)
        const scalar squeezeBelow = layerRetreatOneCell_ > 0 ? layerRetreatOneCell_ : scalar(1.5);
        // And where the layers thin to nothing beside a wall without layers (surfaceData::rimLimit: a rim,
        // a wall that goes on bare, a place the fallback left bare): there the stack passes through every
        // height down to none, and its last columns held all the layers in a fraction of a micrometre. (A
        // propeller's blade root running out into a hub without layers, 14 layers of 1.2 mm: the last column
        // was 14 cells of 0.04 to 0.2 um on faces of 0.25 mm, volume ratio 12 900 to the cell beside it, and a
        // flow solver reached 7e8 m/s in exactly those cells within 10 iterations.) Under rimOneCellBelow of
        // the thickness asked for (a tenth: what the retreat thins to at most, and what ran) such a column is
        // one cell, sliver or not; where one cell does not fit there is no column, and the face of the cut
        // cell above is the wall there, off the surface by what was left of the stack. (The hub of the same
        // propeller going on as a shaft without layers: 27 columns kept their layers because one cell did not
        // fit, one of them 14 cells of 0.09 to 0.5 um, volume ratio 1.2 million, and the flow reached 5e7 m/s
        // in it.)
        outerValues<char> squeezed(outerAt, nOuter, 0), byRetreat(outerAt, nOuter, 0);
        label nRetreatOne = 0, nMixedOne = 0;
        label nSqueezed = 0, nRimSqueezed = 0, nRimSqueezedOne = 0, nRetreatLow = 0;
        const bool rimOneCell = surface.rmCell > 0 && layerRimOneCell_ > 0;
        if( (surface.rtCell > 0 || rimOneCell) && nLay > 1 )
        {
            for( label i = 0; i < nCap; ++i ) same[i] = root(i);        // (flat: finding a root writes nothing)
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) \
                reduction(+ : nSqueezed, nRimSqueezed, nRetreatLow)
            # endif
            for( label o = 0; o < nOuter; ++o )
            {
                const label f = outerFaces[o];
                if( !capFace[f] || wedgeFace[f] || blockFace[f] || nf[f].empty() ) continue;
                const label pl = nfPatch[f];
                if( pl < 0 || pl >= label(thick.size()) || thick[pl] <= 0 ) continue;
                point foot = Zero;
                for( const label v : nf[f] ) foot += W[root(capIndex[v])];
                foot /= scalar(nf[f].size());
                // (2: one cell or no column. 3: one cell, or the layers where it does not fit: the stack is
                // higher than half a grid cell there, and a column left out would leave the wall that far off the
                // surface. A stack of 1.2 mm on cells of 0.06 mm is two cells high at a tenth.)
                const scalar left = rimOneCell ? surface.rimLimit(foot, thick[pl], thick[pl]) : thick[pl];
                scalar h = GREAT;
                const scalar retreat = surface.retreatLimit(foot, thick[pl], thick[pl], &h);
                if( rimOneCell && left < layerRimOneCell_*thick[pl] )
                {
                    const scalar rimH = surface.rimCellSize(foot);
                    // Unknown spacing is not permission to omit a wall column.
                    squeezed[f] = rimH < GREAT && left < 0.5*rimH ? 2 : 3;
                    ++nRimSqueezed;
                }
                // (the same where the retreat thinned the stack to under that fraction: to 0.4 of a grid cell where
                // a tenth is more than that, to a fiftieth where the layers failed twice. 14 layers in 0.02 mm are
                // cells of 0.3 um; the flow blew up in such stacks at a blade foot)
                else if( surface.rtCell > 0 && layerRimOneCell_ > 0
                      && retreat < (1 - 1e-9)*layerRimOneCell_*thick[pl] )
                {
                    squeezed[f] = h < GREAT && retreat < 0.5*h ? 2 : 3;
                    byRetreat[f] = 1;
                    ++nRetreatLow;
                }
                else if( surface.rtCell > 0 && retreat <= squeezeBelow*frac[1]*thick[pl] )
                {
                    // (counted either way; flagged only where the rule is on)
                    if( layerRetreatOneCell_ > 0 ) squeezed[f] = 1;
                    ++nSqueezed;
                }
            }
        }
        colSub_.next("cols g: groups, fit");
        outerValues<char> mode(outerAt, nOuter, 0);
        std::vector<label> roots;
        for( const label f : outerFaces ) if( capFace[f] && gRoot(f) == f ) roots.push_back(f);
        label nTakenApart = 0, nBlockParts = 0;
        // The groups as they stand are judged first, together: a group's fit reads its own faces,
        // the feet and which neighbouring faces belong to it (which taking another group apart
        // does not change), and writes only its own entries (why, whyLayer, whyValue, core,
        // coreSet, top). firstMode: the mode of a group of one face; 0 or -1 (taken apart) for
        // a larger group. (The two unions are made flat first, so that finding a root writes
        // nothing; diagnostics on: one after the other, for the order of the files.)
        colFine_.next("cols g: fit of all groups");
        const label nRoots0 = roots.size();
        std::vector<signed char> firstMode(nRoots0, -1);
        {
            for( label i = 0; i < nCap; ++i ) same[i] = root(i);
            for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);
            const bool inTurn = getenv("CFMESH_LAYER_DEBUG");
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) if( !inTurn )
            # endif
            for( label k = 0; k < nRoots0; ++k )
            {
                const label r = roots[k];
                if( members[r].size() == 1 )
                {
                    // (at a bare end of the layers: one cell, or none; never the layers, see squeezed)
                    if( squeezed[r] == 2 )
                        firstMode[k] = oneCellFits(r) ? 1 : 2;
                    else if( squeezed[r] == 3 || (squeezed[r] && !sliver[r]) )
                        firstMode[k] = oneCellFits(r) ? 1 : (layersFit(r) ? 0 : 2);
                    else
                        firstMode[k] = (!(sliver[r] && !tallColumn(r) && !(layerRetractRatio_ > 1 && !wedgeFace[r] && !onLattice(r) && !bentColumn(r))) && layersFit(r)) ? 0 : (oneCellFits(r) ? 1 : 2);
                }
                else
                {
                    // (a merged group at a bare end of the layers: one cell where that fits, see squeezed)
                    bool bareEnd = false, low = true;
                    for( const label f : members[r] ) { if( squeezed[f] >= 2 ) bareEnd = true; if( squeezed[f] != 2 ) low = false; }
                    if( bareEnd && oneCellFits(r) ) { firstMode[k] = 1; continue; }
                    if( bareEnd && low ) { firstMode[k] = -1; continue; }
                    firstMode[k] = layersFit(r) ? 0 : -1;
                    // (gradual retraction: layers above a first cell of several, to be weighed against its faces apart)
                    if( firstMode[k] == 0 && layerRetractRatio_ > 1 && coreSet[r] && core[r] > 1 && !blockFace[r] && !onLattice(r) && !bentColumn(r) ) firstMode[k] = -2;
                }
            }
        }
        colFine_.next("cols g: groups taken apart");
        label flagged=0, prevented=0;
        for( label r : roots )
        {
            flagged+=clearanceState[r]!=0;
            prevented+=clearanceState[r]==2;
        }
        if( flagged ) Info<< "Cut layer clearance: " << flagged
            << " additional suspect columns, " << prevented
            << " alternative outer rows selected in initial fit" << endl;
        // a single face: layers, one cell or nothing. A small face (a sliver) that is not tall gets one
        // cell rather than layers. With the fans in blocks, where one cell does not fit it, the layers are
        // tried after all: beside a fan the outer points stand up to a tenth of a band off their ray and
        // their feet on the sharp edge, so a narrow column leans across its own width on its way up; as
        // one cell its lowest side pieces do not see its centre, as layers each cell sees its own. (A
        // hexagonal prism in coarse cells: a face 4.6 mm wide and 42 mm long beside a corner, 99 mm of
        // layers leaning 7 mm, just under the height of a tall column; left without a column it made a
        // hole of 45 faces in the layers, and six rounds of retreat widened it to 17 places.)
        auto modeOf = [&](const label r) -> char
        {
            const bool small = sliver[r] && !tallColumn(r);
            // (thinned by the retreat to about the first layer: one cell if it fits, see squeezed)
            if( squeezed[r] == 2 ) return oneCellFits(r) ? 1 : 2;
            if( squeezed[r] == 3 || (squeezed[r] && !sliver[r]) ) return oneCellFits(r) ? 1 : (layersFit(r) ? 0 : 2);
            // (boundaryLayers/gradualRetraction: a small face carries layers too where they fit, see below)
            if( (!small || (layerRetractRatio_ > 1 && !wedgeFace[r] && !onLattice(r) && !bentColumn(r))) && layersFit(r) ) return 0;
            if( oneCellFits(r) ) return 1;
            if( small && layerEdgeFansOblique_ && layersFit(r) ) return 0;
            return 2;
        };
        // The groups that cannot carry their layers are taken apart, all at once, and their faces judged
        // together as the groups were: what a face reads of the groups beside it, whether a neighbour is of
        // its own group, no longer changes. (One group after the other this was most of the step's time on
        // a car, 16000 groups in every pass.) Not the blocks of a fan, whose parts may join again: in turn,
        // below.
        // A group that is weighed against its faces (firstMode -2) keeps what it had, to be put back.
        struct faceState { std::vector<label> members; scalar area, whyValue; label core, top, whyLayer, grp; char coreSet, why; };
        struct partedGroup { label r; bool weigh, stays; label mG; std::vector<label> parts; std::vector<char> modes; std::vector<faceState> was; };
        const bool debugFiles = getenv("CFMESH_LAYER_DEBUG");
        auto inBlock = [&](const label r) { return blockFace[r] && layerEdgeFansOblique_; };
        auto alone = [&](const label f)
        {
            core[f] = 1; coreSet[f] = 0; top[f] = 1;
            grp[f] = f; members[f].assign(1, f);
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            capArea[f] = mag(a);
        };
        std::vector<partedGroup> parted;
        for( label k = 0; k < nRoots0; ++k )
        {
            if( firstMode[k] >= 0 || inBlock(roots[k]) ) continue;
            parted.emplace_back();
            parted.back().r = roots[k]; parted.back().weigh = firstMode[k] == -2;
        }
        const label nParted = parted.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nParted < 64 ? 1 : threadBudget::requested()) schedule(dynamic, 16)
        # endif
        for( label k = 0; k < nParted; ++k )
        {
            partedGroup& g = parted[k];
            g.parts = members[g.r]; g.mG = core[g.r]; g.stays = false;
            if( g.weigh || debugFiles )
                for( const label f : g.parts )
                    g.was.push_back(faceState{members[f], capArea[f], whyValue[f], core[f], top[f], whyLayer[f], grp[f], coreSet[f], why[f]});
            for( const label f : g.parts ) alone(f);
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nParted < 32 ? 1 : threadBudget::requested()) schedule(dynamic, 4) if( !debugFiles )
        # endif
        for( label k = 0; k < nParted; ++k )
        {
            partedGroup& g = parted[k];
            // Gradual retraction: a merged group (a small face with the face beside it) that carries
            // its layers only above a first cell of several, against its faces each on its own, a
            // small one then with layers as well. The group's wall is two faces at an angle: on a
            // curved wall its first cell is thinner than the wall bends under it, and joined with
            // the layers above until it sees its centre it is thick over the area of both faces,
            // and the columns round it step down from there. (A propeller, 14 layers from 1e-5 m,
            // largest step 3: 11245 such faces with 2 to 13 layers in the first cell, spread over
            // the blades; with the steps round them the first cell was as asked on 47 % of the
            // wall.) Apart where every face alone needs fewer layers in its first cell.
            for( const label f : g.parts )
            {
                g.modes.push_back(modeOf(f));
                if( g.weigh && (g.modes.back() == 0 ? (coreSet[f] ? label(core[f]) : label(1)) : nLay) >= g.mG ) { g.stays = true; break; }
            }
        }
        for( partedGroup& g : parted )
        {
            if( !g.stays ) continue;
            for( size_t i = 0; i < g.parts.size(); ++i )
            {
                const label f = g.parts[i];
                faceState& w = g.was[i];
                members[f].swap(w.members); capArea[f] = w.area; whyValue[f] = w.whyValue;
                core[f] = w.core; top[f] = w.top; whyLayer[f] = w.whyLayer;
                grp[f] = w.grp; coreSet[f] = w.coreSet; why[f] = w.why;
            }
        }
        label iParted = 0;
        for( size_t k = 0; k < roots.size(); ++k )
        {
            const label r = roots[k];
            if( label(k) < nRoots0 )
            {
                if( firstMode[k] >= 0 ) { mode[r] = firstMode[k]; continue; }
                if( !inBlock(r) )
                {
                    const partedGroup& g = parted[iParted++];
                    if( g.stays ) { mode[r] = 0; continue; }
                    ++nTakenApart;
                    for( size_t i = 0; i < g.parts.size(); ++i )
                    {
                        mode[g.parts[i]] = g.modes[i];
                        if( g.parts[i] != r ) roots.push_back(g.parts[i]);
                    }
                    if( debugFiles )
                    {
                        const faceState& w = g.was[std::find(g.parts.begin(), g.parts.end(), r) - g.parts.begin()];
                        std::ofstream ob((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".apart").c_str(), std::ios::app);
                        ob << "group " << r << " faces " << label(g.parts.size()) << " why " << label(w.why) << " atLayer " << w.whyLayer
                           << " value " << w.whyValue << " members";
                        for( size_t i = 0; i < g.parts.size(); ++i ) ob << ' ' << g.parts[i] << " area " << g.was[i].area;
                        ob << "\n";
                    }
                    continue;
                }
            }
            else
            {
                // (a face alone was judged when its group was taken apart)
                if( members[r].size() == 1 ) continue;
                if( layersFit(r) ) { mode[r] = 0; continue; }
            }
            // (a block of a fan that cannot carry layers is taken apart like
            // any group: as one cell it is a giant beside the thin cells of
            // the blocks next to it, 138 degrees between them on a swept wing)
            if( debugFiles )
            {
                std::ofstream ob((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".blockfail").c_str(), std::ios::app);
                ob << "block " << r << " faces " << members[r].size() << " why " << label(why[r]) << " atLayer " << whyLayer[r]
                   << " value " << whyValue[r] << "\n";
                for( const label f : members[r] )
                {
                    ob << " face " << f;
                    for( const label v : nf[f] )
                    {
                        const point w = W[root(capIndex[v])];
                        ob << " | " << P[v].x() << ' ' << P[v].y() << ' ' << P[v].z() << " -> " << w.x() << ' ' << w.y() << ' ' << w.z();
                    }
                    ob << "\n";
                }
            }
            ++nTakenApart;
            const std::vector<label> parts(members[r]);
            for( const label f : parts ) alone(f);
            // A block of a fan taken apart: a face of it that cannot carry layers on its own stays with the
            // part of the block beside it, the longest shared edge first, where the two carry layers
            // together as a smaller block. Such a face is a wedge on the sharp edge: a strip between a
            // fan's last ray and the points over the wall beside it, 0.2 to 3 mm wide under 150 mm of
            // layers, or a flat triangle with its feet spread along the edge. Its first cells are thinner
            // than the edge bends between its feet, and joined for their aspect ratio (see where the cells
            // are numbered) they have a side that looks away from the cell's centre whatever the number
            // joined. (Rims of 144 and 360 sides and a pentagonal prism: 5 first cells with a volume of
            // 1e-9 not valid as built, mended by the final repair.) Where no part beside it helps, the
            // face is decided on its own as before.
            if( parts.size() > 1 )
            {
                for( const label f : parts )
                {
                    if( gRoot(f) != f || members[f].size() != 1 || (modeOf(f) == 0 && wedgeCoreFits(f)) ) continue;
                    const poly& L = nf[f];
                    std::map<label, scalar> shared;
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label g = nbrFace[f][i];
                        if( g < 0 || !capFace[g] || std::find(parts.begin(), parts.end(), g) == parts.end() ) continue;
                        shared[gRoot(g)] += mag(P[L[i]] - P[L[(i + 1) % L.size()]]);
                    }
                    std::vector<std::pair<scalar, label>> byLength;
                    for( const auto& s : shared ) byLength.push_back(std::make_pair(-s.second, s.first));
                    std::sort(byLength.begin(), byLength.end());
                    for( const auto& c : byLength )
                    {
                        const label q = c.second;
                        const std::vector<label> mq(members[q]);
                        const scalar aq = capArea[q], af = capArea[f];
                        const label k = mergeGroups(f, q);
                        if( layersFit(k) ) { nBlockParts += members[k].size(); break; }
                        // (apart again, as the two were)
                        members[q] = mq; members[f].assign(1, f);
                        for( const label g : mq ) grp[g] = q;
                        grp[f] = f;
                        capArea[q] = aq; capArea[f] = af;
                        if( mq.size() > 1 ) layersFit(q);
                    }
                }
            }
            for( const label f : parts )
            {
                if( gRoot(f) != f ) continue;
                mode[f] = members[f].size() > 1 ? char(0) : modeOf(f);
                if( f != r ) roots.push_back(f);
            }
        }

        // A face under which neither layers nor one cell fit: together with a
        // face next to it, as one cell without layers. (Alone it would stay
        // a wall face at the layers' outer edge, with the sides of the columns
        // round it as the walls of a hollow: a lump of wall in the flow, the
        // layers' thickness high.) The neighbour gives up its layers for it.
        // Tried in this order: a neighbour that is one cell already, one with
        // layers, another failed face; the longest shared edge first; then
        // the two best together.
        // The same for a cell without layers whose boundary faces would fail
        // the mesh check's skewness: the final repair has nothing that cures
        // it (merging makes the cell larger and the face no nearer) and
        // removes the cell, which leaves a lump as well. Joined with the
        // face it leans over, its centre comes back over its wall faces. If
        // no neighbour helps it stays as it is.
        // A column that cannot carry its layers, in a few cells instead of one: the first m layers as one
        // cell, the last t as one, and the layers between them (if any) each on its own. Every cell valid,
        // with every piece of its sides seeing its centre (the sides are built in pieces, one for each layer
        // of the column beside it) and every face passing the face-tet check; the faces between the cells no steeper than 70 degrees to the line of
        // their centres; the wall faces of the first cell no more skewed than skewMax. The fewest cells, and
        // among those the split with the better worst cell. Writes nothing: m and t are returned.
        auto columnSplit = [&](const label f, const scalar skewMax, label& mOut, label& tOut) -> bool
        {
            if( nLay < 2 ) return false;
            for( const label g : members[f] )
            {
                if( wedgeFace[g] || blockFace[g] ) return false;
                for( const label v : nf[g] )
                {
                    const label ci = capIndex[v];
                    if( ci < 0 || noHair[ci] ) return false;
                }
            }
            std::vector<loop> cellFaces;
            vector wallSide;
            auto wallSkew = [&](const point& centre) -> scalar
            {
                scalar worst = 0;
                for( const label g : members[f] )
                {
                    loop X;
                    for( const label v : nf[g] ) X.push_back(levelX(v, 0));
                    vector a; point c;
                    loopGeometry(X, a, c);
                    if( mag(a) < VSMALL ) continue;
                    const vector n = a/mag(a);
                    const vector Cpf = c - centre;
                    const vector d = n*(n & Cpf);
                    vector sv = Cpf - d;
                    const scalar ms = mag(sv);
                    if( ms < VSMALL ) continue;
                    sv /= ms;
                    scalar fd = 0.4*mag(d) + VSMALL;
                    for( const point& x : X ) fd = max(fd, mag(sv & (x - c)));
                    worst = max(worst, ms/fd);
                }
                return worst;
            };
            auto tetsSee = [&](const label j0, const label j1, const point& centre) -> bool
            {
                loop X;
                for( const label g : members[f] )
                {
                    const poly& L = nf[g];
                    for( const label j : {j0, j1} )
                    {
                        X.clear();
                        for( const label v : L ) X.push_back(levelX(v, j));
                        if( !trianglesSee(X, centre, false) ) return false;
                    }
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label h = nbrFace[g][i];
                        if( h >= 0 && capFace[h] && gRoot(h) == f ) continue;
                        const label u = L[i], v = L[(i + 1) % L.size()];
                        for( label j = j0; j < j1; ++j )
                        {
                            X.clear();
                            X.push_back(levelX(u, j + 1)); X.push_back(levelX(v, j + 1));
                            X.push_back(levelX(v, j)); X.push_back(levelX(u, j));
                            if( !trianglesSee(X, centre, true) ) return false;
                        }
                    }
                }
                return true;
            };
            // the cells that may take part: first cells [0,m], last cells [nLay-t,nLay], single layers
            struct part { bool ok; scalar q; point c; vector floor; };
            auto cellOfLevels = [&](const label j0, const label j1, const bool first) -> part
            {
                part x{false, 0, point::zero, vector::zero};
                groupCell(f, j0, j1, cellFaces, wallSide);
                const cellShape s = shapeOf(cellFaces);
                x.q = s.worstFace; x.c = s.centre; x.floor = wallSide;
                x.ok = s.vol > 0 && s.worstFace > 0.01 && piecesSee(f, j0, j1, cellFaces, s, true)
                    && (!first || wallSkew(s.centre) <= skewMax) && tetsSee(j0, j1, s.centre);
                return x;
            };
            std::vector<part> A(nLay), T(nLay), S(nLay);
            std::vector<char> haveS(nLay, 0);
            for( label m = 1; m < nLay; ++m ) A[m] = cellOfLevels(0, m, true);
            for( label k = 1; k < nLay; ++k ) T[k] = cellOfLevels(nLay - k, nLay, false);
            auto upright = [&](const part& below, const part& above) -> bool
            {
                const vector d = below.c - above.c;
                return (d & above.floor) >= 0.342*mag(d)*mag(above.floor);
            };
            for( label between = 0; between <= nLay - 2; ++between )
            {
                scalar bestQ = 0; label bestM = -1;
                for( label m = 1; m + between < nLay; ++m )
                {
                    const label k = nLay - m - between;
                    if( !A[m].ok || !T[k].ok ) continue;
                    scalar q = min(A[m].q, T[k].q);
                    bool ok = true;
                    const part* below = &A[m];
                    for( label j = m; j < m + between && ok; ++j )
                    {
                        if( !haveS[j] ) { S[j] = cellOfLevels(j, j + 1, false); haveS[j] = 1; }
                        ok = S[j].ok && upright(*below, S[j]);
                        q = min(q, S[j].q);
                        below = &S[j];
                    }
                    if( !ok || !upright(*below, T[k]) ) continue;
                    if( q > bestQ ) { bestQ = q; bestM = m; }
                }
                if( bestM >= 0 ) { mOut = bestM; tOut = nLay - bestM - between; return true; }
            }
            return false;
        };
        label nJoined = 0, nJoinedSkew = 0, nSplitSkew = 0, nJoinedSplit = 0;
        const scalar skewLimit = 3.2;
        // A one-cell column that no neighbour helps, standing in front of a sharp convex edge without a fan (a
        // blade's knife-sharp leading edge slanting through the grid, a corner of its blunt trailing edge):
        // the hairs of its cap points run to the edge, the feet spread along the walls beside it, and its wall
        // face is a strip along the edge a few hundredths of a millimetre wide with the cell's centre far to
        // the side of it (Rotor 37: skewness 7 to 17 on such faces, with the cell valid otherwise; the final
        // repair removed eight such cells in the first mesh, a lump of wall as high as the layers at each, and
        // the layers were thinned there round after round). A face under which nothing fits, there, the same.
        // Where every foot lies within a tenth of its hair of one line of such edges and the feet put on that
        // line stand in one straight line, they are put on the edge: the column stands on it like a wedge of a
        // fan, one cell with no wall face, and the walls beside the edge keep their faces up to it. (Across a
        // bend of the line the wall face it goes without would have area: a cell on the propeller came out
        // open.) Its feet become points of the line, as a fan's feet are, so that every face along the edge
        // divides it the same way (see the points on a sharp edge below). The columns next to it that are one
        // cell or none and stand as near the same line go with it: such columns come in rows along the edge,
        // and each alone leaves its neighbour leaning further. Kept only if every column moved is then valid
        // with its other boundary faces within the limit, and every column that shares a foot with them is as
        // valid as it was; else everything is put back. (With layers in such a column its first cells are thin
        // wedges on the edge: three of them came out invalid in the finished mesh.) Tried after the joins, in
        // up to four sweeps.
        label edgeEnded = 0;
        std::vector<char> edgeFoot(nCap, 0);    // (a root put on the edge: a point of the line of sharp edges, as a fan's foot is)
        auto kfOnFace = [&](const label g) -> bool
        {
            for( const label v : nf[g] ) if( capIndex[v] >= 0 && kf[capIndex[v]] >= 0 ) return true;
            return false;
        };
        // the cap faces with a point at each foot, by the foot's root (made when first needed: begin and faces)
        std::vector<label> footBegin, footFaces;
        std::vector<label> edgeCandidates;
        auto findFootFaces = [&]()
        {
            if( !footBegin.empty() ) return;
            footBegin.assign(nCap + 1, 0);
            for( const label g : outerFaces )
                if( capFace[g] ) for( const label v : nf[g] ) ++footBegin[root(capIndex[v]) + 1];
            for( label i = 0; i < nCap; ++i ) footBegin[i + 1] += footBegin[i];
            footFaces.resize(footBegin[nCap]);
            std::vector<label> next(footBegin.begin(), footBegin.end() - 1);
            for( const label g : outerFaces )
                if( capFace[g] ) for( const label v : nf[g] ) footFaces[next[root(capIndex[v])]++] = g;
        };
        auto endOnKnifeEdge = [&](const label r0, std::string& note) -> label
        {
            note.clear();
            if( keA.empty() ) { note = "no sharp edge"; return 0; }
            findFootFaces();
            // The columns put on the edge together: the face, and every face next to it (sharing a foot)
            // that is one cell or none and has all its feet as near the same line of edges, so that a row
            // of them along the edge goes together (each alone leaves its neighbour leaning further).
            label line = -1;
            std::vector<label> S;
            std::vector<label> movedRoots;
            std::vector<point> movedTo;
            scalar shortest = GREAT;
            auto admit = [&](const label g, const bool first) -> bool
            {
                if( gRoot(g) != g || members[g].size() != 1 || wedgeFace[g] ) { if( first ) note = "a group or a wedge"; return false; }
                if( !first && mode[g] != 1 && mode[g] != 2 ) return false;
                std::vector<label> rs;
                std::vector<point> to;
                label gLine = line;
                scalar gShort = GREAT;
                for( const label v : nf[g] )
                {
                    const label i = capIndex[v];
                    if( i < 0 || noHair[i] || rimFoot[i] || flatOf[i] >= 0 || otherPatch[i] >= 0 || keptInWall[i] >= 0 || kf[i] >= 0
                     || bent[i] || squareHair[i] ) { if( first ) note = "a foot that is not plain"; return false; }
                    const label ri = root(i);
                    const point w = W[ri];
                    const scalar hair = mag(P[v] - w);
                    gShort = min(gShort, hair);
                    const label e = surface.knifeEdgeAt(w, 0.1*hair);
                    if( e < 0 ) { if( first ) note = "a foot off the edge"; return false; }
                    if( keFan[e] ) { if( first ) note = "an edge with a fan"; return false; }
                    if( gLine < 0 ) gLine = keLine[e];
                    else if( keLine[e] != gLine ) { if( first ) note = "feet on two lines"; return false; }
                    bool have = false;
                    for( const label x : rs ) if( x == ri ) { have = true; break; }
                    if( have ) continue;
                    const vector ab = keB[e] - keA[e];
                    const scalar u = max(scalar(0), min(scalar(1), ((w - keA[e]) & ab)/max(ab & ab, VSMALL)));
                    rs.push_back(ri);
                    to.push_back(keA[e] + u*ab);
                }
                // (distinct points along the edge: the column ends in a line, not a point)
                if( rs.size() < 2 ) { if( first ) note = "feet in one point"; return false; }
                // (a foot moved for a face taken before keeps that place)
                for( size_t k = 0; k < rs.size(); ++k )
                    for( size_t m = 0; m < movedRoots.size(); ++m )
                        if( movedRoots[m] == rs[k] ) { to[k] = movedTo[m]; break; }
                for( size_t p = 0; p < to.size(); ++p )
                    for( size_t q = p + 1; q < to.size(); ++q )
                        if( mag(to[p] - to[q]) < 1e-3*gShort ) { if( first ) note = "feet that would meet"; return false; }
                // (in one straight line: the column has no wall face, and a wall face with area left out
                // leaves the cell open. Where a curved edge bends between the feet of a face, they would
                // stand on two pieces of it: on the propeller's blades a cell came out open)
                if( to.size() > 2 )
                {
                    size_t a = 0, b = 1;
                    scalar far = -1;
                    for( size_t p = 0; p < to.size(); ++p )
                        for( size_t q = p + 1; q < to.size(); ++q )
                            if( magSqr(to[p] - to[q]) > far ) { far = magSqr(to[p] - to[q]); a = p; b = q; }
                    const scalar len = std::sqrt(max(far, scalar(0)));
                    const vector d = (to[b] - to[a])/max(len, VSMALL);
                    for( size_t p = 0; p < to.size(); ++p )
                    {
                        const vector x = to[p] - to[a];
                        if( mag(x - (x & d)*d) > 1e-9*len ) { if( first ) note = "feet on the edge not in a straight line"; return false; }
                    }
                }
                line = gLine;
                shortest = min(shortest, gShort);
                S.push_back(g);
                for( size_t k = 0; k < rs.size(); ++k )
                {
                    bool have = false;
                    for( const label x : movedRoots ) if( x == rs[k] ) { have = true; break; }
                    if( !have ) { movedRoots.push_back(rs[k]); movedTo.push_back(to[k]); }
                }
                return true;
            };
            if( !admit(r0, true) ) return 0;
            for( size_t s = 0; s < S.size() && S.size() < 64; ++s )
            {
                const label f = S[s];
                for( const label v : nf[f] )
                {
                    const label ri = root(capIndex[v]);
                    for( label k = footBegin[ri]; k < footBegin[ri + 1]; ++k )
                        if( std::find(S.begin(), S.end(), footFaces[k]) == S.end() ) admit(footFaces[k], false);
                }
            }
            // (two feet that would meet: refused, the points stay apart)
            for( size_t p = 0; p < movedTo.size(); ++p )
                for( size_t q = p + 1; q < movedTo.size(); ++q )
                    if( mag(movedTo[p] - movedTo[q]) < 1e-3*shortest ) { note = "feet that would meet"; return 0; }
            // the columns beside them that share a foot
            std::vector<label> nbrGroups;
            for( const label ri : movedRoots )
                for( label k = footBegin[ri]; k < footBegin[ri + 1]; ++k )
                {
                    const label g = footFaces[k];
                    if( std::find(S.begin(), S.end(), g) != S.end() ) continue;
                    const label rg = gRoot(g);
                    if( std::find(S.begin(), S.end(), rg) != S.end() ) continue;
                    if( blockFace[rg] || (wedgeFace[g] && (layerEdgeFansOblique_ || kfOnFace(g))) ) { note = "beside a fan"; return 0; }
                    if( std::find(nbrGroups.begin(), nbrGroups.end(), rg) == nbrGroups.end() ) nbrGroups.push_back(rg);
                }
            std::vector<scalar> skewBefore(nbrGroups.size(), 0);
            for( size_t k = 0; k < nbrGroups.size(); ++k )
                if( mode[nbrGroups[k]] == 1 ) skewBefore[k] = oneCellSkew(nbrGroups[k]);
            // (what is put back if it does not help)
            std::vector<point> from(movedRoots.size());
            for( size_t k = 0; k < movedRoots.size(); ++k ) { from[k] = W[movedRoots[k]]; W[movedRoots[k]] = movedTo[k]; }
            for( const label f : S ) wedgeFace[f] = 1;
            std::vector<label> saved(nbrGroups);
            std::vector<label> sCore, sTop, sWhyLayer;
            std::vector<char> sCoreSet, sWhy;
            std::vector<scalar> sWhyValue;
            for( const label g : saved )
            {
                sCore.push_back(core[g]); sTop.push_back(top[g]); sWhyLayer.push_back(whyLayer[g]);
                sCoreSet.push_back(coreSet[g]); sWhy.push_back(why[g]); sWhyValue.push_back(whyValue[g]);
            }
            bool ok = true;
            for( const label f : S )
            {
                const scalar sk = oneCellFits(f) ? oneCellSkew(f) : GREAT;
                if( sk > skewLimit )
                {
                    ok = false;
                    note = "a column of " + std::to_string(label(S.size())) + " not valid on the edge (skewness " + std::to_string(sk) + ")";
                    break;
                }
            }
            for( size_t k = 0; ok && k < nbrGroups.size(); ++k )
            {
                const label g = nbrGroups[k];
                scalar sk = 0;
                if( mode[g] == 0 ) ok = layersFit(g);
                else if( mode[g] == 1 )
                {
                    ok = oneCellFits(g);
                    sk = ok ? oneCellSkew(g) : GREAT;
                    if( ok ) ok = sk <= max(skewLimit, skewBefore[k]);
                }
                if( !ok )
                    note = "a column beside " + std::to_string(label(S.size())) + " would not be valid (mode " + std::to_string(label(mode[g]))
                         + " why " + std::to_string(label(why[g])) + " skewness " + std::to_string(skewBefore[k]) + " -> " + std::to_string(sk) + ")";
            }
            if( !ok )
            {
                for( size_t k = 0; k < movedRoots.size(); ++k ) W[movedRoots[k]] = from[k];
                for( const label f : S ) wedgeFace[f] = 0;
                for( size_t k = 0; k < saved.size(); ++k )
                {
                    const label g = saved[k];
                    core[g] = sCore[k]; top[g] = sTop[k]; whyLayer[g] = sWhyLayer[k];
                    coreSet[g] = sCoreSet[k]; why[g] = sWhy[k]; whyValue[g] = sWhyValue[k];
                }
                return 0;
            }
            for( const label f : S ) { mode[f] = 1; core[f] = 1; coreSet[f] = 0; top[f] = 1; }
            for( const label ri : movedRoots ) edgeFoot[ri] = 1;
            edgeEnded += S.size();
            return S.size();
        };
        // A face under which nothing fits though the layers' outer edge is sound there: where a groove is
        // narrower than the grid cells, the hairs at the two ends of one face go to its two sides, the foot of
        // one lies beyond the line from the other foot to its own cap point, and the column between them is not
        // convex by a little. Left out, it is a pocket in the wall as deep as the layers, between columns that
        // are sound (DrivAer: 340 such pockets along the rims' beads, the tread grooves and the underbody, the
        // deepest 4.5 mm, too few faces each for the wall check to call them damage). The feet are only the
        // nearest points of the wall: any other point near by does as well. So they are slid along the wall, one
        // at a time and in smaller and smaller steps, to where the column sees its centre best, until it is
        // valid as one cell and every column that shares one of these feet is valid too: with its layers, else in
        // a few cells, else as one cell. Else everything is put back. Only feet on one wall that stand on
        // nothing else (an edge with a fan, a flat boundary, a rim).
        auto wallNormal = [&](const label t) -> vector
        {
            const triSurf& surf = octree_.surface();
            const vector a = (surf.points()[surf[t][1]] - surf.points()[surf[t][0]])
                           ^ (surf.points()[surf[t][2]] - surf.points()[surf[t][0]]);
            return a/max(mag(a), VSMALL);
        };
        auto slideFeet = [&](const label r0, std::string& note, label& nLost) -> bool
        {
            note.clear();
            nLost = 0;
            std::vector<label> feet, all, wall;     // (wall: the one each foot stands on, and slides along)
            std::vector<vector> facing;             // (the way the wall faces under it)
            for( const label v : nf[r0] )
            {
                const label i = capIndex[v];
                if( i < 0 || noHair[i] ) continue;
                const label ri = root(i);
                if( std::find(all.begin(), all.end(), ri) != all.end() ) continue;
                all.push_back(ri);
                bool plain = true;
                for( label k = footBegin[ri]; k < footBegin[ri + 1] && plain; ++k )
                {
                    const label g = footFaces[k];
                    if( wedgeFace[g] || blockFace[gRoot(g)] ) { plain = false; break; }
                    for( const label u : nf[g] )
                    {
                        const label j = capIndex[u];
                        if( j < 0 || root(j) != ri ) continue;
                        if( noHair[j] || rimFoot[j] || flatOf[j] >= 0 || otherPatch[j] >= 0 || keptInWall[j] >= 0 || kf[j] >= 0
                         || bent[j] || squareHair[j] || edgeFoot[ri] ) { plain = false; break; }
                    }
                }
                if( !plain ) continue;
                point y; scalar d2; label t2, region;
                octree_.findNearestSurfacePoint(y, d2, t2, region, W[ri], 10, true, &layeredRegion);
                if( t2 < 0 || region < 0 || region >= label(nSurfPatches) || d2 > sqr(0.05)*magSqr(P[v] - W[ri]) ) continue;
                feet.push_back(ri); wall.push_back(region); facing.push_back(wallNormal(t2));
            }
            if( feet.empty() ) { note = "no foot that can move"; return false; }
            std::vector<loop> cellFaces; vector wallSide;
            // (how well the column sees its centre; and the columns beside it that a place found before would
            // have spoilt, as one cell: the worst of them all)
            std::vector<label> watched;
            auto seen = [&]() -> scalar
            {
                scalar worst = GREAT;
                for( const label g : watched )
                {
                    groupCell(g, 0, nLay, cellFaces, wallSide);
                    const cellShape q = shapeOf(cellFaces);
                    worst = min(worst, q.vol > 0 ? min(q.worstFace, 1.05 - oneCellSkew(g)/skewLimit) : scalar(-GREAT));
                }
                groupCell(r0, 0, nLay, cellFaces, wallSide);
                const cellShape q = shapeOf(cellFaces);
                return min(worst, q.vol > 0 ? q.worstFace : scalar(-GREAT));
            };
            // the columns that share a foot which may move, as they are now
            std::vector<label> beside;
            for( const label ri : feet )
                for( label k = footBegin[ri]; k < footBegin[ri + 1]; ++k )
                {
                    const label g = gRoot(footFaces[k]);
                    if( g != r0 && mode[g] < 2 && std::find(beside.begin(), beside.end(), g) == beside.end() ) beside.push_back(g);
                }
            struct state { label core, top, whyLayer; char coreSet, why, mode; scalar whyValue, skew; };
            std::vector<state> was;
            for( const label g : beside )
                was.push_back(state{core[g], top[g], whyLayer[g], coreSet[g], why[g], mode[g], whyValue[g], mode[g] == 1 ? oneCellSkew(g) : scalar(0)});
            auto putBack = [&]()
            {
                for( size_t k = 0; k < beside.size(); ++k )
                {
                    const label g = beside[k]; const state& x = was[k];
                    core[g] = x.core; top[g] = x.top; whyLayer[g] = x.whyLayer; coreSet[g] = x.coreSet; why[g] = x.why; mode[g] = x.mode;
                    whyValue[g] = x.whyValue;
                }
            };
            auto asOneCell = [&](const label g, const scalar limit) -> bool
            {
                if( !oneCellFits(g) || oneCellSkew(g) > limit ) return false;
                std::vector<loop> cf; vector ws;
                groupCell(g, 0, nLay, cf, ws);
                return piecesSee(g, 0, nLay, cf, shapeOf(cf), true);
            };
            std::vector<point> from;
            for( const label ri : feet ) from.push_back(W[ri]);
            // how far the wall face of a column stands off the wall in its middle and in the middle of its edges,
            // in grid cells: no more than half a cell, as the wall check asks of the points of a wall face. (With
            // its feet on the two sides of a groove narrower than a cell the face bridges it, as the faces beside
            // it do. Over a notch wider than that the column is valid too, and part of the notch is gone from the
            // mesh: left out, the layers are thinned there instead)
            auto bridges = [&](const label f) -> scalar
            {
                loop X;
                for( const label v : nf[f] ) X.push_back(W[root(capIndex[v])]);
                vector a; point c;
                loopGeometry(X, a, c);
                scalar far = 0;
                auto off = [&](const point& x)
                {
                    point y; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(y, d2, t2, region, x, 10, true, &layeredRegion);
                    if( t2 >= 0 ) far = max(far, d2);
                };
                off(c);
                for( size_t i = 0; i < X.size(); ++i ) off(0.5*(X[i] + X[(i + 1) % X.size()]));
                const label own = nfOwn[f];
                const scalar h = own >= 0 && own < label(refVol.size()) && refVol[own] > 0 ? std::cbrt(refVol[own]) : std::sqrt(mag(a));
                return std::sqrt(far)/max(h, VSMALL);
            };
            // (a column beside it: no farther than that either, or than it was)
            auto bridgesMore = [&](const label g) -> bool
            {
                for( const label f : members[g] )
                {
                    const scalar now = wedgeFace[f] ? scalar(0) : bridges(f);
                    if( now <= 0.5 ) continue;
                    for( size_t m = 0; m < feet.size(); ++m ) std::swap(W[feet[m]], from[m]);
                    const scalar before = bridges(f);
                    for( size_t m = 0; m < feet.size(); ++m ) std::swap(W[feet[m]], from[m]);
                    if( now > 1.01*before ) return true;
                }
                return false;
            };
            // the columns beside it with the feet where they are now
            label refused = -1;
            auto othersFit = [&](label& lost) -> bool
            {
                lost = 0;
                for( size_t k = 0; k < beside.size(); ++k )
                {
                    const label g = beside[k];
                    bool touched = false;
                    for( const label f : members[g] )
                        for( const label v : nf[f] )
                            for( size_t m = 0; m < feet.size(); ++m )
                                if( root(capIndex[v]) == feet[m] && magSqr(W[feet[m]] - from[m]) > 0 ) touched = true;
                    if( !touched ) continue;
                    if( bridgesMore(g) ) { note = "a column beside it bridges"; return false; }
                    if( mode[g] == 0 && layersFit(g) ) continue;
                    label m = -1, t = -1;
                    if( mode[g] == 1 && asOneCell(g, max(skewLimit, was[k].skew)) ) continue;
                    if( columnSplit(g, skewLimit, m, t) )
                    {
                        lost += mode[g] == 0;
                        mode[g] = 0; core[g] = m; coreSet[g] = 1; top[g] = t;
                        continue;
                    }
                    if( mode[g] == 0 && asOneCell(g, skewLimit) )
                    {
                        ++lost;
                        for( const label f : members[g] ) { core[f] = 1; coreSet[f] = 0; top[f] = 1; }
                        mode[g] = 1;
                        continue;
                    }
                    note = "a column beside it (mode " + std::to_string(label(was[k].mode)) + ")";
                    refused = g;
                    return false;
                }
                return true;
            };
            const scalar size = std::sqrt(max(capArea[r0], scalar(0)));
            const scalar first = seen(), reach = 1.5*size;
            struct trial { scalar value; label foot; point at; };
            scalar best = first;
            label tries = 0;
            for( int thorough = 0; thorough < 2; ++thorough )
            {
                if( thorough )
                {
                    if( best < -0.5 ) break;
                    watched.clear();
                    for( size_t m = 0; m < feet.size(); ++m ) W[feet[m]] = from[m];
                    best = seen();
                }
                for( label round = 0; round < 4; ++round )
                {
                    // (again from the start, with the column beside it that refused in view)
                    if( round )
                    {
                        if( refused < 0 || std::find(watched.begin(), watched.end(), refused) != watched.end() ) break;
                        watched.push_back(refused);
                        for( size_t m = 0; m < feet.size(); ++m ) W[feet[m]] = from[m];
                        best = seen();
                    }
                    refused = -1;
                    scalar step = 0.4*size;
                    label nTry = 0;
                    for( label it = 0; it < 40 && step > 0.02*size; ++it )
                    {
                        vector n = wallSide/max(mag(wallSide), VSMALL);
                        vector e1 = mag(n.x()) < 0.7 ? (n ^ vector(1, 0, 0)) : (n ^ vector(0, 1, 0));
                        e1 /= max(mag(e1), VSMALL);
                        const vector e2 = n ^ e1;
                        // (first as if the wall were flat there; then on the wall itself, the best of them until one is
                        // better than now. To find the wall under every one of them took nine tenths of the time: only for
                        // a column that this left without a place though it came near one)
                        label bestFoot = -1; point bestAt = Zero; scalar bestNow = best;
                        std::vector<trial> all;
                        for( size_t m = 0; m < feet.size(); ++m )
                        {
                            const point w = W[feet[m]];
                            for( label d = 0; d < 8; ++d )
                            {
                                const scalar a = d*constant::mathematical::pi/4;
                                const point x = w + step*(std::cos(a)*e1 + std::sin(a)*e2);
                                if( mag(x - from[m]) > reach ) continue;
                                W[feet[m]] = x;
                                all.push_back(trial{seen(), label(m), x});
                            }
                            W[feet[m]] = w;
                        }
                        std::stable_sort(all.begin(), all.end(), [](const trial& p, const trial& q) { return p.value > q.value; });
                        for( size_t i = 0; i < all.size() && i < (thorough ? 12 : 6) && (thorough || bestFoot < 0); ++i )
                        {
                            const label m = all[i].foot;
                            const point w = W[feet[m]];
                            point y; scalar d2; label t2;
                            octree_.findNearestSurfacePointInRegion(y, d2, t2, wall[m], all[i].at);
                            // (nor round a sharp edge or through a thin part, to where the wall faces another way: the two
                    // sides of a blade are one patch)
                    if( t2 < 0 || mag(y - from[m]) > reach || (wallNormal(t2) & facing[m]) < 0.5 ) continue;
                            W[feet[m]] = y;
                            const scalar now = seen();
                            if( now > bestNow + 1e-6 ) { bestNow = now; bestFoot = m; bestAt = y; }
                            W[feet[m]] = w;
                        }
                        if( bestFoot < 0 ) step *= 0.5;
                        else W[feet[bestFoot]] = bestAt;
                        // (no volume anywhere near: there is nothing to climb)
                        if( bestFoot < 0 && bestNow <= -GREAT && step < 0.15*size ) break;
                        best = seen();
                        // (one that sees its centre by less only where the search has come to its end)
                        if( (bestFoot >= 0 ? best > 0.05 : (best > 0.01 && step <= 0.02*size)) && asOneCell(r0, skewLimit) && ++nTry <= 8 )
                        {
                            label lost = 0;
                            ++tries;
                            const scalar gap = bridges(r0);
                            if( gap > 0.5 ) note = "bridges " + std::to_string(gap);
                            else if( othersFit(lost) )
                            {
                                mode[r0] = 1; core[r0] = 1; coreSet[r0] = 0; top[r0] = 1;
                                nLost = lost;
                                note = "moved, bridges " + std::to_string(gap) + ", " + std::to_string(first) + " -> "
                                     + std::to_string(best) + ", " + std::to_string(lost) + " lost layers";
                                return true;
                            }
                            putBack();
                        }
                    }
                }
            }
            for( size_t m = 0; m < feet.size(); ++m ) W[feet[m]] = from[m];
            if( note.empty() ) note = "no place found";
            note += ", " + std::to_string(first) + " -> " + std::to_string(best) + ", feet " + std::to_string(label(feet.size())) + " of " + std::to_string(label(all.size()))
                  + ", tried " + std::to_string(tries) + ", watched " + std::to_string(label(watched.size()));
            return false;
        };
        if( layerJoinFailedColumns_ )
        {
            colFine_.next("cols g: joins");
            // (skewed: a cell without layers whose wall face would be. blind: one that is valid with its
            // sides whole and has a side piece that does not see its centre: built so it is inside out there,
            // the final repair takes it into the wall and the whole mesh is made again. A propeller, 1.2
            // million columns: six such cells, and the one the repair absorbed cost a pass. And whether such
            // a cell can be made as a few: m and k)
            struct oneCell { bool skewed = false, blind = false, split = false; label m = -1, k = -1; };
            auto lookAt = [&](const label r) -> oneCell
            {
                oneCell x;
                if( mode[r] != 1 || blockFace[r] ) return x;
                x.skewed = oneCellSkew(r) > skewLimit;
                if( !x.skewed && !wedgeFace[r] && nLay >= 2 )
                {
                    std::vector<loop> cellFaces; vector wallSide;
                    groupCell(r, 0, nLay, cellFaces, wallSide);
                    const cellShape q = shapeOf(cellFaces);
                    x.blind = !(q.vol > 0 && piecesSee(r, 0, nLay, cellFaces, q, true));
                }
                if( x.skewed || x.blind ) x.split = columnSplit(r, skewLimit, x.m, x.k);
                return x;
            };
            // Every such cell is looked at first, together; one that a join has changed since is
            // looked at again in its turn. (The two unions flat, as above.)
            const label nRoots = roots.size();
            std::vector<oneCell> looked(nRoots);
            outerValues<char> regrouped(outerAt, nOuter, 0);
            for( label i = 0; i < nCap; ++i ) same[i] = root(i);
            for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nRoots < 256 ? 1 : threadBudget::requested()) schedule(dynamic, 64)
            # endif
            for( label k = 0; k < nRoots; ++k ) if( gRoot(roots[k]) == roots[k] ) looked[k] = lookAt(roots[k]);
            for( label pass = 0; pass < 2; ++pass )
                for( label k = 0; k < nRoots; ++k )
                {
                    const label r = roots[k];
                    if( gRoot(r) != r || blockFace[r] ) continue;
                    const bool failed = mode[r] == 2;
                    oneCell one;
                    if( pass == 0 && mode[r] == 1 ) one = regrouped[r] ? lookAt(r) : looked[k];
                    const bool blind = one.blind;
                    if( !failed && !one.skewed && !blind ) continue;
                    if( layerEdgeFansOblique_ )
                    {
                        // Not beside a block of a fan. The joined cell is tested with a side face per
                        // edge of its cap faces; beside a block it is built with the block's side, one
                        // face along the whole stretch they share, and a cell that passed the test by
                        // little came out with a face turned over (propeller with a thick stack: two
                        // joins accepted at 0.04 and 0.07 of the limit, one pyramid inverted and a
                        // face of skewness 5.6 in the first pass).
                        bool besideBlock = false;
                        for( const label f : members[r] )
                            for( const label g : nbrFace[f] )
                                if( g >= 0 && g < nF0 && capFace[g] && (blockFace[gRoot(g)] || wedgeFace[g]) ) besideBlock = true;
                        if( besideBlock ) continue;
                    }
                    // (A cell without layers whose wall face would be skewed: first in a few cells on its
                    // own. The first cell's centre lies low, over its wall face, and no neighbour gives up
                    // its layers. A propeller: a column with a wall face of skewness 8.0 as one cell, 0.3
                    // to 1.7 with its first one to four layers as the first cell.)
                    if( one.split )
                    {
                        mode[r] = 0; core[r] = one.m; coreSet[r] = 1; top[r] = one.k;
                        ++nSplitSkew;
                        continue;
                    }
                    // the groups next to it, with the length of the edges shared
                    std::vector<std::pair<scalar, label>> cands;
                    {
                        std::unordered_map<label, scalar> shared;
                        for( const label f : members[r] )
                        {
                            const poly& L = nf[f];
                            for( size_t i = 0; i < L.size(); ++i )
                            {
                                const label g = nbrFace[f][i];
                                if( g < 0 || !capFace[g] ) continue;
                                const label rg = gRoot(g);
                                if( rg == r || blockFace[rg] || wedgeFace[g] ) continue;
                                if( pass == 0 && mode[rg] == 2 ) continue;
                                if( !failed && mode[rg] == 2 ) continue;
                                shared[rg] += mag(P[L[i]] - P[L[(i + 1) % L.size()]]);
                            }
                        }
                        const scalar big = 1e6*thickMax;
                        for( const auto& kv : shared )
                            cands.push_back(std::make_pair((mode[kv.first] == 1 ? 2*big : (mode[kv.first] == 0 ? big : 0)) + kv.second, kv.first));
                        std::sort(cands.rbegin(), cands.rend());
                    }
                    // sets of neighbours to try: each alone, then the best two, the best three
                    std::vector<std::vector<label>> tries;
                    for( const auto& c : cands ) tries.push_back(std::vector<label>(1, c.second));
                    if( cands.size() >= 2 ) tries.push_back({cands[0].second, cands[1].second});
                    if( cands.size() >= 3 ) tries.push_back({cands[0].second, cands[1].second, cands[2].second});
                    if( failed && cands.size() >= 4 )
                    {
                        std::vector<label> all4;
                        for( const auto& c : cands ) all4.push_back(c.second);
                        tries.push_back(all4);
                    }
                    if( failed && getenv("CFMESH_LAYER_DEBUG") )
                    {
                        std::ofstream oj((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".join").c_str(), std::ios::app);
                        oj << "pass " << pass << " face " << r << " why " << label(why[r]) << " edges " << label(nf[r].size()) << " neighbours:";
                        for( size_t i = 0; i < nf[r].size(); ++i )
                        {
                            const label g = nbrFace[r][i];
                            if( g < 0 ) { oj << " none"; continue; }
                            if( !capFace[g] ) { oj << " wall"; continue; }
                            oj << " [mode " << label(mode[gRoot(g)]) << " size " << label(members[gRoot(g)].size()) << (wedgeFace[g] ? " wedge" : "")
                               << (blockFace[gRoot(g)] ? " block" : "") << "]";
                        }
                        oj << "; candidates " << label(cands.size()) << "\n";
                    }
                    // (First a join whose cell sees every piece of its sides, the sides as they are built, one
                    // piece for each layer of the column beside it; only where there is none, any that passes
                    // as one cell. The first neighbour that passed was taken: a sliver of a column joined to
                    // the face beside it stuck out of the joined cell, and the lowest pieces of its far side
                    // looked away from the cell's centre by up to 1.8 mm. A propeller with a thick stack: 29
                    // of 44 cells not valid as built were such joins.)
                    bool joined = false;
                    for( int strict = 1; strict >= (blind ? 1 : 0) && !joined; --strict )
                    for( const std::vector<label>& with : tries )
                    {
                        // (kept to put back)
                        std::vector<label> all(1, r);
                        all.insert(all.end(), with.begin(), with.end());
                        std::vector<std::vector<label>> mem;
                        std::vector<scalar> area;
                        std::vector<char> md;
                        for( const label x : all ) { mem.push_back(members[x]); area.push_back(capArea[x]); md.push_back(mode[x]); }
                        label keep = r;
                        for( const label x : with ) keep = mergeGroups(keep, x);
                        // (a face under which nothing fits: in the second pass any valid cell will do)
                        if( failed && !strict && getenv("CFMESH_LAYER_DEBUG") )
                        {
                            std::vector<loop> cellFaces; vector wallSide;
                            groupCell(keep, 0, nLay, cellFaces, wallSide);
                            const cellShape q = shapeOf(cellFaces);
                            std::ofstream oj((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".join").c_str(), std::ios::app);
                            oj << "   with " << label(with.size()) << ": vol " << q.vol << " worstFace " << q.worstFace << " skew " << oneCellSkew(keep) << "\n";
                        }
                        bool fits = oneCellFits(keep);
                        if( fits && strict )
                        {
                            std::vector<loop> cellFaces; vector wallSide;
                            groupCell(keep, 0, nLay, cellFaces, wallSide);
                            fits = piecesSee(keep, 0, nLay, cellFaces, shapeOf(cellFaces), true);
                        }
                        if( fits && ((failed && pass == 1) || oneCellSkew(keep) <= skewLimit) )
                        {
                            mode[keep] = 1; regrouped[keep] = 1;
                            for( const label f : members[keep] ) { core[f] = 1; coreSet[f] = 0; top[f] = 1; }
                            ++(failed ? nJoined : nJoinedSkew);
                            joined = true;
                            break;
                        }
                        // (or the two together in a few cells)
                        if( strict && !fits )
                        {
                            label m = -1, k = -1;
                            if( columnSplit(keep, skewLimit, m, k) )
                            {
                                for( const label f : members[keep] ) { core[f] = 1; coreSet[f] = 0; top[f] = 1; }
                                mode[keep] = 0; regrouped[keep] = 1; core[keep] = m; coreSet[keep] = 1; top[keep] = k;
                                ++nJoinedSplit;
                                joined = true;
                                break;
                            }
                        }
                        for( size_t i = 0; i < all.size(); ++i )
                        {
                            const label x = all[i];
                            members[x] = mem[i]; capArea[x] = area[i]; mode[x] = md[i];
                            for( const label f : members[x] ) grp[f] = x;
                        }
                    }
                    // (a failed face: once the second round of joins found nothing)
                    if( !joined && (!failed || pass == 1) && members[r].size() == 1 ) edgeCandidates.push_back(r);
                }
            // (in sweeps: a row of such columns along the edge, each refused while its neighbour leans)
            for( label sweep = 0; sweep < 4; ++sweep )
            {
                label nNow = 0;
                for( const label r : edgeCandidates )
                {
                    if( gRoot(r) != r || members[r].size() != 1 || wedgeFace[r] ) continue;
                    const bool failed = mode[r] == 2;
                    if( !failed && !(mode[r] == 1 && oneCellSkew(r) > skewLimit) ) continue;
                    std::string note;
                    const scalar skew0 = failed ? scalar(-1) : oneCellSkew(r);
                    const label got = endOnKnifeEdge(r, note);
                    nNow += got > 0;
                    if( getenv("CFMESH_LAYER_DEBUG") )
                    {
                        vector a; point c;
                        polyGeometry(nf[r], P, a, c);
                        std::ofstream os((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".edgeend").c_str(), std::ios::app);
                        os << r << ' ' << c.x() << ' ' << c.y() << ' ' << c.z() << " sweep " << sweep << " failed " << label(failed) << " skew " << skew0
                           << " got " << got << " " << note << "\n";
                    }
                }
                if( !nNow ) break;
            }
            colFine_.next("cols g: feet moved");
            // On all threads, with the result of one: a column reads and writes only the columns that share a foot
            // with it, and waits for those before it that have one of these in common. Those that wait for no other
            // go at the same time. (The unions flat, as above)
            label nSlid = 0, nSlidLost = 0;
            std::vector<label> toMove;
            for( const label r : roots )
                if( gRoot(r) == r && mode[r] == 2 && members[r].size() == 1 && !wedgeFace[r] && !blockFace[r] ) toMove.push_back(r);
            lastMovedColumns().clear();
            columnsNotMoved().clear();
            if( !keepFeetSpots().empty() )
                toMove.erase(std::remove_if(toMove.begin(), toMove.end(), [&](const label r)
                {
                    vector a; point c;
                    polyGeometry(nf[r], P, a, c);
                    for( const layerRetreat& s : keepFeetSpots() )
                        if( magSqr(c - s.at) < sqr(s.clear) )
                        {
                            columnsNotMoved().push_back(s);
                            columnsNotMoved().back().at = c;
                            columnsNotMoved().back().clear = 0;
                            return true;
                        }
                    return false;
                }), toMove.end());
            if( toMove.size() )
            {
                findFootFaces();
                for( label i = 0; i < nCap; ++i ) same[i] = root(i);
                for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);
                outerValues<label> turnOf(outerAt, nOuter, 0);
                std::vector<std::vector<label>> turns;
                for( label i = 0; i < label(toMove.size()); ++i )
                {
                    label turn = 0;
                    for( int set = 0; set < 2; ++set )
                        for( const label v : nf[toMove[i]] )
                        {
                            const label ri = root(capIndex[v]);
                            for( label k = footBegin[ri]; k < footBegin[ri + 1]; ++k )
                            {
                                label& t = turnOf[gRoot(footFaces[k])];
                                if( set ) t = turn + 1; else turn = max(turn, t);
                            }
                        }
                    if( turn >= label(turns.size()) ) turns.resize(turn + 1);
                    turns[turn].push_back(i);
                }
                std::vector<std::string> notes(toMove.size());
                std::vector<label> lost(toMove.size(), 0);
                std::vector<char> slid(toMove.size(), 0);
                for( const auto& now : turns )
                {
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(now.size() < 4 ? 1 : threadBudget::requested()) schedule(dynamic, 1)
                    # endif
                    for( label k = 0; k < label(now.size()); ++k ) slid[now[k]] = slideFeet(toMove[now[k]], notes[now[k]], lost[now[k]]);
                }
                for( size_t i = 0; i < toMove.size(); ++i )
                {
                    nSlid += slid[i]; nSlidLost += lost[i];
                    if( !slid[i] ) continue;
                    vector a; point c;
                    polyGeometry(nf[toMove[i]], P, a, c);
                    lastMovedColumns().push_back(c);
                }
                if( const char* dbg = getenv("CFMESH_LAYER_DEBUG") )
                {
                    std::ofstream os((std::string(dbg) + ".slide").c_str(), std::ios::app);
                    for( size_t i = 0; i < toMove.size(); ++i )
                    {
                        const label r = toMove[i];
                        vector a; point c;
                        polyGeometry(nf[r], P, a, c);
                        os << r << ' ' << c.x() << ' ' << c.y() << ' ' << c.z() << " size " << std::sqrt(mag(a)) << " mode " << label(mode[r]) << ' ' << notes[i] << "\n";
                    }
                }
            }
            if( nSlid )
                Info<< "Offset layers: " << nSlid << " columns that did not fit were made by moving their feet along the wall ("
                    << nSlidLost << " columns beside them have fewer layers for it)" << endl;
        }

        if( const char* dbg = getenv("CFMESH_LAYER_DEBUG") )
        {
            // the first invalid single cells, face by face: cap corners and their feet
            std::ofstream ob((std::string(dbg) + ".bad").c_str());
            label nOut = 0;
            for( const label r : roots )
            {
                if( gRoot(r) != r || mode[r] != 2 || nOut >= 40 ) continue;
                ++nOut;
                std::vector<loop> cellFaces; vector wallSide;
                groupCell(r, 0, nLay, cellFaces, wallSide);
                const cellShape q = shapeOf(cellFaces);
                ob << "group " << r << " faces " << members[r].size() << " vol " << q.vol << " worstFace " << q.worstFace
                   << " patch " << nfPatch[r] << "\n";
                for( const label f : members[r] )
                {
                    ob << " face " << f << " n " << nf[f].size();
                    for( const label v : nf[f] )
                    {
                        const point w = W[root(capIndex[v])];
                        ob << " | " << P[v].x() << ' ' << P[v].y() << ' ' << P[v].z() << " -> " << w.x() << ' ' << w.y() << ' ' << w.z()
                           << " o" << otherPatch[capIndex[v]] << " r" << label(rimFoot[capIndex[v]]) << " f" << label(fanPoint[capIndex[v]]);
                    }
                    ob << "\n";
                }
            }
            // the first columns made as one cell, the same way, with the reason
            std::ofstream o1((std::string(dbg) + ".single").c_str());
            nOut = 0;
            for( const label r : roots )
            {
                if( gRoot(r) != r || mode[r] != 1 || nOut >= 200 ) continue;
                ++nOut;
                o1 << "group " << r << " faces " << members[r].size() << " why " << label(why[r]) << " atLayer " << whyLayer[r]
                   << " value " << whyValue[r] << " patch " << nfPatch[r] << "\n";
                for( const label f : members[r] )
                {
                    o1 << " face " << f << " n " << nf[f].size();
                    for( const label v : nf[f] )
                    {
                        const point w = W[root(capIndex[v])];
                        o1 << " | " << P[v].x() << ' ' << P[v].y() << ' ' << P[v].z() << " -> " << w.x() << ' ' << w.y() << ' ' << w.z()
                           << " o" << otherPatch[capIndex[v]] << " r" << label(rimFoot[capIndex[v]]) << " f" << label(fanPoint[capIndex[v]])
                           << " k" << kf[capIndex[v]] << " b" << label(bent[capIndex[v]]);
                    }
                    o1 << " wedge " << label(wedgeFace[f]) << " sliver " << label(sliver[f]) << "\n";
                }
            }
            std::ofstream os((std::string(dbg) + ".groups").c_str());
            os << "# face x y z capArea patch root groupSize mode why\n";
            for( const label f : outerFaces )
            {
                if( !capFace[f] ) continue;
                vector a; point c;
                polyGeometry(nf[f], P, a, c);
                const label r = gRoot(f);
                os << f << ' ' << c.x() << ' ' << c.y() << ' ' << c.z() << ' ' << mag(a) << ' ' << nfPatch[f] << ' ' << r
                   << ' ' << members[r].size() << ' ' << label(mode[r]) << ' ' << label(why[r]) << "\n";
            }
            // every face of the layers' outer edge with its corners: point, position, foot, the sharp edge the
            // foot stands on, and the place the point was made for in a fan in blocks (line, band, step)
            std::ofstream oc((std::string(dbg) + ".caps").c_str());
            oc << "# f face root groupSize mode why whyLayer wedge block wedgeEdge line patch core top | v x y z wx wy wz kf fanLine fanA fanT bent levelScale corner footRoot ...\n";
            for( const label f : outerFaces )
            {
                if( !capFace[f] ) continue;
                const label r = gRoot(f);
                const label we = wedgeFace[f] ? wedgeEdge[f] : label(-1);
                oc << "f " << f << ' ' << r << ' ' << members[r].size() << ' ' << label(mode[r]) << ' ' << label(why[r]) << ' ' << whyLayer[r]
                   << ' ' << label(wedgeFace[f]) << ' ' << label(blockFace[f]) << ' ' << we << ' ' << (we >= 0 ? keLine[we] : label(-1))
                   << ' ' << nfPatch[f] << ' ' << core[r] << ' ' << top[r];
                for( const label v : nf[f] )
                {
                    const label ci = capIndex[v];
                    const point w = W[root(ci)];
                    const auto it = fanAt.find(v);
                    oc << " | " << v << ' ' << P[v].x() << ' ' << P[v].y() << ' ' << P[v].z() << ' ' << w.x() << ' ' << w.y() << ' ' << w.z()
                       << ' ' << kf[ci] << ' ' << (it != fanAt.end() ? it->second.line : label(-1)) << ' '
                       << (it != fanAt.end() ? it->second.a : scalar(-99)) << ' ' << (it != fanAt.end() ? it->second.t : scalar(-99))
                       << ' ' << label(bent[ci]) << ' ' << levelScale[ci] << ' ' << (it != fanAt.end() ? it->second.corner : label(-1))
                       << ' ' << root(ci);
                }
                oc << "\n";
            }
        }

        colFine_.stop();
        colSub_.next("cols g: cells");
        // ---- cells: a group with layers has nLay cells, cell j (0 at the
        // wall) with label base + nLay - 1 - j, so the labels rise towards
        // the wall; a single-cell group has one
        // The layers of a wedge of a fan narrow to nothing at the edge: its
        // innermost cells are as long as the grid along the edge and a
        // fraction of the first layer across (22 layers from 1e-5: aspect
        // ratio 9000, refused by checkMesh, and the repair that merges them
        // afterwards spoils the fan). The first layers of a wedge are one
        // cell: as many as it takes for that cell to be no more than half
        // the repair's aspect ratio limit longer than it is across (none
        // where the first layer is not that thin: joined without need they
        // cost quality, 1 -> 101 faces over 70 degrees on an airfoil with 8
        // layers). core: the number of layers in that cell (1: none joined).
        // A column without layers is one cell from the wall to the layers' outer edge, and each of its sides
        // is built in pieces, one for each layer of the column beside it. Narrow at the wall and wide above,
        // or leaning, such a cell has its centre high up, and the lowest pieces, the thin first layers of its
        // neighbour, look away from it: the cell is inside out there. The final repair mends most of them
        // and takes the others into the wall, a lump as high as the layers, from which the layers then
        // retreat in another meshing pass. (A propeller with 8 layers 6.6 mm thick on 3.1 mm cells: 44 of
        // 3637 such cells not valid as built, 11 of them absorbed, three meshing passes; in cells half the
        // size with 3.3 mm of layers, 23 absorbed and six passes.) Such a column is two cells, the first m
        // layers and the rest (or with single layers between them, see columnSplit), where every cell is
        // valid with every piece of its sides seeing its own centre: the lower cell's centre lies low. The
        // first cell's wall faces no more skewed than the limit for a cell without layers or than they were.
        label nTwoCells = 0;
        {
            std::vector<label> ones;
            for( const label f : outerFaces )
            {
                if( !capFace[f] || gRoot(f) != f || mode[f] != 1 || nLay < 2 ) continue;
                bool plain = true;
                for( const label g : members[f] )
                {
                    for( const label v : nf[g] )
                    {
                        const label ci = capIndex[v];
                        if( ci >= 0 && edgeFoot[root(ci)] ) { plain = false; break; }
                    }
                    if( !plain ) break;
                }
                if( plain ) ones.push_back(f);
            }
            std::vector<label> splitM(ones.size(), -1), splitT(ones.size(), -1);
            for( label i = 0; i < nCap; ++i ) same[i] = root(i);
            for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 16)
            # endif
            for( label k = 0; k < label(ones.size()); ++k )
            {
                const label f = ones[k];
                std::vector<loop> cellFaces;
                vector wallSide;
                groupCell(f, 0, nLay, cellFaces, wallSide);
                const cellShape whole = shapeOf(cellFaces);
                if( whole.vol > 0 && piecesSee(f, 0, nLay, cellFaces, whole, true) ) continue;
                label m = -1, kk = -1;
                if( columnSplit(f, max(skewLimit, oneCellSkew(f)), m, kk) ) { splitM[k] = m; splitT[k] = kk; }
            }
            for( size_t k = 0; k < ones.size(); ++k )
            {
                if( splitM[k] < 0 ) continue;
                const label f = ones[k];
                mode[f] = 0; core[f] = splitM[k]; coreSet[f] = 1; top[f] = splitT[k];
                ++nTwoCells;
            }
        }
        label nCoreCells = 0, nCoreGrown = 0;
        for( const label f : outerFaces )
        {
            if( !capFace[f] || gRoot(f) != f || mode[f] != 0 ) continue;
            bool wedge = true;
            for( const label g : members[f] ) if( !wedgeFace[g] ) { wedge = false; break; }
            if( !wedge ) { if( !coreSet[f] ) core[f] = 1; else if( core[f] > 1 ) ++nCoreCells; continue; }
            scalar hair = 0, longest = 0; label nH = 0;
            for( const label g : members[f] )
            {
                const poly& L = nf[g];
                for( size_t i = 0; i < L.size(); ++i )
                {
                    hair += mag(P[L[i]] - W[root(capIndex[L[i]])]); ++nH;
                    longest = max(longest, mag(P[L[i]] - P[L[(i + 1) % L.size()]]));
                }
            }
            hair /= scalar(max(nH, label(1)));
            const scalar across = min(capArea[f]/max(longest, VSMALL), hair);
            const scalar limit = 0.5*(repair_.maxAspect > 0 ? repair_.maxAspect : scalar(900));
            label m = coreSet[f] ? core[f] : label(1);
            const label m0 = m;
            while( m < nLay && longest > limit*frac[m]*across ) ++m;
            // (With the fans in blocks, the cell joined here as it is built: its sides are one face for each
            // layer of the column beside it, down to the sharp edge and along its bend, and each must see the
            // cell's centre; where one does not, the next layers join as well. The layers were tested one by
            // one before this. A strip 0.2 to 3 mm wide beside a fan's last ray on a rim of 144 sides, its
            // first two layers joined for their aspect ratio: 15 mm long and 0.04 mm across where the rim
            // stands 0.17 mm off the chord, one of the two lowest side pieces looked away from the centre.)
            if( layerEdgeFansOblique_ && m > m0 )
            {
                std::vector<loop> cellFaces;
                vector wallSide;
                const label mMax = nLay - max(top[f], label(1));
                label mm = m;
                for( ; mm <= mMax; ++mm )
                {
                    groupCell(f, 0, mm, cellFaces, wallSide);
                    const cellShape q = shapeOf(cellFaces);
                    if( q.vol > 0 && piecesSee(f, 0, mm, cellFaces, q) ) break;
                }
                if( mm <= mMax && mm > m ) { m = mm; ++nCoreGrown; }
            }
            core[f] = m;
            if( m > 1 ) ++nCoreCells;
        }
        // A plain column that the retreat or a rim thinned, where one cell in place of the layers did not fit:
        // all the layers in a fraction of the height asked for, on a face as wide as before, and the lowest a
        // wafer (1 mm wide and 1 um thick on a car's brake disc: aspect ratio 1010, which checkMesh rejects over
        // 1000, no later step can mend, and the retreat goes round again for). Its first layers join until the
        // lowest cell is within that. Not where the layers are as high as asked for: thin ones were asked for there.
        if( nLay > 1 )
        {
            for( label i = 0; i < nCap; ++i ) same[i] = root(i);
            for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);
            label nWafers = 0, nWafersLeft = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nWafers, nWafersLeft)
            # endif
            for( label o = 0; o < nOuter; ++o )
            {
                const label f = outerFaces[o];
                if( !capFace[f] || gRoot(f) != f || mode[f] != 0 || wedgeFace[f] || blockFace[f] ) continue;
                const label pl = nfPatch[f];
                if( pl < 0 || pl >= label(thick.size()) || thick[pl] <= 0 ) continue;
                scalar hair = 0, longest = 0;
                label nH = 0;
                for( const label g : members[f] )
                {
                    const poly& L = nf[g];
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        hair += mag(P[L[i]] - W[root(capIndex[L[i]])]); ++nH;
                        longest = max(longest, mag(P[L[i]] - P[L[(i + 1) % L.size()]]));
                    }
                }
                hair /= scalar(max(nH, label(1)));
                const label m = core[f], mMax = nLay - max(top[f], label(1));
                if( hair <= 0 || hair >= 0.5*thick[pl] || longest <= 900*frac[m]*hair ) continue;
                std::vector<loop> cellFaces;
                vector wallSide;
                label mm = m + 1;
                for( ; mm <= mMax; ++mm )
                {
                    if( longest > 900*frac[mm]*hair ) continue;
                    groupCell(f, 0, mm, cellFaces, wallSide);
                    const cellShape q = shapeOf(cellFaces);
                    if( q.vol > 0 && piecesSee(f, 0, mm, cellFaces, q) ) break;
                }
                if( mm > mMax ) { ++nWafersLeft; continue; }
                core[f] = mm; coreSet[f] = 1;
                ++nWafers;
            }
            nCoreCells += nWafers;
            if( nWafers || nWafersLeft )
                Info<< "Cut cells: layers: at " << nWafers << " thinned columns the first layers were joined, as the lowest cell"
                    << " would have an aspect ratio over 900" << (nWafersLeft ? "; not possible at " : "")
                    << (nWafersLeft ? Foam::name(nWafersLeft) : word("")).c_str() << endl;
        }
        // A damaged cap in the middle of the stack cannot be removed by
        // joining just the first or last few rows. Try a different partition
        // BEFORE propagating a tall first cell to neighbouring columns.
        // A bit at k keeps the interface between rows k-1 and k. Zero uses
        // the usual core/top representation. The rails, wall and cap stay put.
        using rowMask = unsigned long long;
        std::unordered_map<label,rowMask> rowCuts;
        auto countCuts = [](rowMask bits)
        {
            label n = 0;
            for( ; bits; bits &= bits-1 ) ++n;
            return n;
        };
        // Only plain columns participate. Each candidate is evaluated
        // with the individual side strips emitted at a transition. An
        // aggregate side can hide an inverted strip or a shifted centre.
        auto bandFaces = [&](label f,label a,label b,std::vector<loop>& faces,vector& area)
        {
            groupCell(f,a,a+1,faces,area);
            for( label j=a+1; j<b; ++j )
            {
                vector ignored;
                std::vector<loop> strip;
                groupCell(f,j,j+1,strip,ignored);
                faces[1].swap(strip[1]);
                faces.insert(faces.end(),strip.begin()+2,strip.end());
            }
        };
        if( layerPreserveFirst_ && nLay >= 3 && nLay < 63 )
        {
            std::vector<label> damaged;
            for( const label f : outerFaces )
            {
                if( !capFace[f] || gRoot(f)!=f || members[f].size()!=1
                 || mode[f]<0 || mode[f]>2 || squeezed[f]
                 || wedgeFace[f] || blockFace[f] || nf[f].size()<3 ) continue;
                if( mode[f]==0 && core[f]<=1 && (!outerProblem[f] || top[f]>1) ) continue;
                if( onLattice(f) || bentColumn(f)
                 || (sliver[f] && layerRetractRatio_<=1 && !tallColumn(f)) ) continue;
                bool plain=true;
                for( const label v : nf[f] )
                {
                    const label i=capIndex[v];
                    if( noHair[i] || keptInWall[i]>=0 || onWall[i] || squareHair[i]
                     || edgeFoot[root(i)] ) { plain=false; break; }
                }
                if( plain ) damaged.push_back(f);
            }
            // A pair of original rows is ratio*(1+ratio) times the
            // previous one on an unmodified rail. A fixed 2.5 limit
            // would exclude every join even at nominal 1.2 growth.
            const scalar nominalPair=ratio*(1+ratio)*scalar(1.000001);
            const scalar maxStep=min(scalar(3.5),max(scalar(2.5),nominalPair));
            auto partition = [&](const label f) -> rowMask
            {
                // Retain as many rows as possible, then maximise the worst
                // face score. Only the last band affects the next interface.
                // Try the original height and joins up to three rows wide.
                struct band
                {
                    point centre=Zero;
                    label count=0;
                    rowMask cuts=0;
                    scalar score=0;
                };
                const label width=3;
                std::vector<band> best((nLay+1)*width);
                std::vector<loop> faces;
                band result;
                for( label a=0; a<nLay; ++a )
                {
                    bool reachable=!a;
                    for( label k=0; k<width; ++k ) reachable |= best[width*a+k].count>0;
                    if( !reachable ) continue;
                    for( label b=a+1; b<=min(nLay,a+(a ? width : label(1))); ++b )
                    {
                        vector area;
                        bandFaces(f,a,b,faces,area);
                        const cellShape q=shapeOf(faces);
                        if( !(q.vol>0 && q.worstFace>=0.05) || mag(area)<=VSMALL
                         || !trianglesSee(faces[0],q.centre,a!=0)
                         || !trianglesSee(faces[1],q.centre,true) ) continue;
                        if( !a && (boundarySkew(faces[0],q.centre)>skewLimit
                         || (mag(area)<0.25*capArea[f] && !tallColumn(f))
                         || !clearPanel(faces[0],q.centre,nullptr)) ) continue;
                        if( b==nLay && !clearPanel(faces[1],q.centre,nullptr) ) continue;
                        bool ok=true;
                        for( size_t i=2; i<faces.size(); ++i )
                        {
                            const label g=nbrFace[f][(i-2)%nf[f].size()];
                            if( !trianglesSee(faces[i],q.centre,true)
                             || !clearPanel(faces[i],q.centre,nullptr)
                             || ((g<0 || !capFace[g]) && boundarySkew(faces[i],q.centre)>skewLimit) )
                            { ok=false; break; }
                        }
                        if( !ok ) continue;
                        band& next=best[width*b+(b-a-1)];
                        next.centre=q.centre;
                        if( !a ) { next.count=1; next.score=q.worstFace; continue; }
                        for( label k=0; k<width; ++k )
                        {
                            const band& prev=best[width*a+k];
                            if( !prev.count || prev.count+1<next.count ) continue;
                            const scalar score=min(prev.score,q.worstFace);
                            if( prev.count+1==next.count && score<=next.score ) continue;
                            const vector d=prev.centre-q.centre;
                            if( (d & area)<cosMaxSkew*mag(d)*mag(area)
                             || !clearPanel(faces[0],q.centre,&prev.centre) ) continue;
                            // Check actual distances along each rail. A
                            // compressed outer row must still be graded.
                            bool graded=true;
                            for( const label v : nf[f] )
                            {
                                const point x=levelX(v,a);
                                const scalar h0=mag(x-levelX(v,a-k-1)), h1=mag(levelX(v,b)-x);
                                if( !(h0>VSMALL && h1<=maxStep*h0 && h0<=maxStep*h1) )
                                { graded=false; break; }
                            }
                            if( !graded ) continue;
                            next.count=prev.count+1;
                            next.score=score;
                            next.cuts=prev.cuts | (1ULL<<a);
                        }
                        if( b==nLay && (next.count>result.count
                         || (next.count==result.count && next.score>result.score)) ) result=next;
                    }
                }
                return result.cuts;
            };
            std::vector<rowMask> candidate(damaged.size(),0);
            for( label i=0; i<nCap; ++i ) same[i]=root(i);
            for( const label f : outerFaces ) if( capFace[f] ) grp[f]=gRoot(f);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic,16) if(damaged.size()>32)
            # endif
            for( label k=0; k<label(damaged.size()); ++k ) candidate[k]=partition(damaged[k]);
            // Reuse the flag array for fast lookup. Store masks only
            // for changed columns, not for all faces of the volume.
            std::fill(outerProblem.values.begin(), outerProblem.values.end(), char(0));
            label restored=0, joined=0;
            for( size_t k=0; k<damaged.size(); ++k )
            {
                const label f=damaged[k];
                if( !candidate[k] ) continue;
                const label dropped=nLay-countCuts(candidate[k])-1;
                if( !dropped && mode[f]==0 && core[f]==1 ) continue;
                if( mode[f]!=0 || core[f]>1 ) ++restored;
                if( dropped )
                {
                    outerProblem[f]=1;
                    rowCuts.emplace(f,candidate[k]);
                    joined+=dropped;
                }
                mode[f]=0; coreSet[f]=1; core[f]=1; top[f]=1;
            }
            Info<< "Offset layers: first-row preservation tried " << label(damaged.size())
                << " columns, restored " << restored << " before neighbour grading, joined "
                << joined << " outer rows" << endl;
        }
        auto hasCuts = [&](label r) { return !rowCuts.empty() && outerProblem[r]; };
        auto columnCount = [&](label r) -> label
        {
            return hasCuts(r) ? 1+countCuts(rowCuts.at(r)) : nLay-core[r]-top[r]+2;
        };
        // ---- gradual retraction (boundaryLayers/gradualRetraction R, above 1). A column made as one
        // cell stands as high as the whole stack beside columns whose first cell is the first layer:
        // with 14 layers from 0.01 mm to a stack of 4 mm that is a cell 400 times as high as the one
        // next to it, its side in 14 strips, each to a cell a fraction of its size. (A propeller with
        // that stack: 7.5 % of the wall under such cells, volume ratios down to 4e-6 across a face,
        // 15 000 faces over 70 degrees between the centres, and a flow run that diverged in a few of
        // them at a blade root within 30 iterations.) Here the columns round such a cell take their
        // first layers together, fewer of them from column to column: the first cell of a column is
        // at most R times as high as that of the column beside it, down to the first layer asked for.
        // The same round a column whose first cell takes several layers, and round a face without a
        // column. Above its first cell a column keeps its layers as they are, so the stack's outer
        // edge and the cells outside it are untouched. A first cell is taken only where it is valid
        // as layersFit asks of one (volume, every side piece sees its centre, no small face, the cell
        // above it within the lean allowed); where no number of layers fits, the column stays as it
        // is, and that is counted. Fan wedges and blocks stand on the edge. Only the
        // aligned wedges at a protected physical tip can take part, as below.
        label nRampColumns = 0, nRampFailed = 0, nRampLayersJoined = 0;
        label nFirst[5] = {0, 0, 0, 0, 0};
        if( layerRetractRatio_ > 1 && nLay > 1 )
        {
            auto firstTakes = [&](const label r) -> label
            {
                if( mode[r] != 0 ) return nLay;
                return (nLay - core[r] - top[r] + 2 <= 1) ? nLay : min(max(core[r], label(1)), nLay);
            };
            auto plain = [&](const label r) -> bool
            {
                for( const label m : members[r] ) if( wedgeFace[m] || blockFace[m] ) return false;
                return !bentColumn(r);
            };
            // the fewest first layers that are together within the ratio of the first m
            auto lowerOf = [&](const label m) -> label
            {
                label k = m;
                while( k > 1 && frac[m] <= layerRetractRatio_*frac[k - 1] ) --k;
                return k;
            };
            // A wedge on a protected taper has no wall area. It may take
            // the first layers together beside a taller cell, but never
            // ask an ordinary wall column to give up its first layers.
            auto tipWedge = [&](const label r) -> bool
            {
                if( tipFan.empty() ) return false;
                for( const label f : members[r] )
                {
                    const label e = wedgeEdge[f];
                    if( e < 0 || !tipFan[e] || blockFace[f] ) return false;
                }
                return true;
            };
            auto firstCellFits = [&](const label r, const label m) -> bool
            {
                std::vector<loop> cellFaces;
                vector wallSide;
                // Only retract to a surviving interface. Never recreate
                // a cap the outer-row search had to remove.
                label j1 = (m >= nLay - top[r]) ? nLay : m + 1;
                if( hasCuts(r) )
                {
                    if( !(rowCuts.at(r) & (1ULL<<m)) ) return false;
                    while( j1<nLay && !(rowCuts.at(r) & (1ULL<<j1)) ) ++j1;
                }
                if( hasCuts(r) ) bandFaces(r,0,m,cellFaces,wallSide);
                else groupCell(r, 0, m, cellFaces, wallSide);
                const cellShape q = shapeOf(cellFaces);
                if( q.vol <= 0 || (onLattice(r) ? q.worstHeight : q.worstFace) < 0.05 ) return false;
                if( hasCuts(r) )
                {
                    if( boundarySkew(cellFaces[0],q.centre)>skewLimit ) return false;
                    for( size_t i=0; i<cellFaces.size(); ++i )
                        if( !trianglesSee(cellFaces[i],q.centre,i!=0)
                         || !clearPanel(cellFaces[i],q.centre,nullptr) ) return false;
                    bandFaces(r,m,j1,cellFaces,wallSide);
                }
                else
                {
                    if( !piecesSee(r,0,m,cellFaces,q,tipWedge(r)) ) return false;
                    groupCell(r,m,j1,cellFaces,wallSide);
                }
                const cellShape q2 = shapeOf(cellFaces);
                if( q2.vol <= 0 || (hasCuts(r) && !clearPanel(cellFaces[0],q2.centre,&q.centre)) ) return false;
                const vector d = q.centre - q2.centre;
                return (d & wallSide) >= cosMaxSkew*mag(d)*mag(wallSide);
            };
            outerValues<label> want(outerAt, nOuter, 0);
            label nFanRamped = 0;
            outerValues<char> rampFailed(outerAt, nOuter, 0), ramped(outerAt, nOuter, 0);
            std::vector<label> queue;
            for( const label f : outerFaces )
            {
                if( !capFace[f] || gRoot(f) != f ) continue;
                want[f] = firstTakes(f);
                // A column closing on the bare end has no neighbouring
                // column there to start gradual retraction. Use the same
                // step as beside an unlayered cell, subject to the same
                // volume and skew checks. Otherwise every thin layer
                // would run all the way into the last wedge.
                if( !surface.partCap.empty() && surface.rmCell > 0 && mode[f] == 0
                 && want[f] < lowerOf(nLay) && plain(f) )
                {
                    bool ends = false;
                    for( label m : members[f] )
                        for( label v : nf[m] )
                        {
                            const label i = capIndex[v], r = nfPatch[m];
                            if( !noHair[i] || r < 0 || r >= nSurfPatches || !layeredRegion[r] ) continue;
                            if( surface.rimLimit(P[v], thick[r], thick[r]) <= surface.noLayers(r)
                             && surface.knifeEdgeAt(P[v], surface.keCell) >= 0 ) ends = true;
                        }
                    if( ends )
                        for( label k = lowerOf(nLay); k <= nLay - max(top[f], label(1)); ++k )
                            if( firstCellFits(f, k) )
                            {
                                ramped[f] = 1;
                                ++nRampColumns;
                                nRampLayersJoined += k - want[f];
                                core[f] = want[f] = k;
                                coreSet[f] = 1;
                                break;
                            }
                }
                if( want[f] > 1 && (mode[f] != 0 || plain(f) || tipWedge(f)) ) queue.push_back(f);
            }
            for( size_t h = 0; h < queue.size(); ++h )
            {
                const label r = queue[h];
                const label need = lowerOf(want[r]);
                if( need <= 1 ) continue;
                for( const label m : members[r] )
                    for( size_t i = 0; i < nf[m].size(); ++i )
                    {
                        const label g = nbrFace[m][i];
                        if( g < 0 || !capFace[g] ) continue;
                        const label q = gRoot(g);
                        if( q == r || mode[q] != 0 || want[q] >= need ) continue;
                        const bool wedge = tipWedge(q);
                        if( !wedge && (!plain(q) || (mode[r] == 0 && tipWedge(r))) ) continue;
                        label got = -1;
                        label lastLayer = nLay - max(top[q], label(1));
                        // A fan may not pull up the wall column beside it.
                        // Respect the same ratio in the opposite direction.
                        if( wedge )
                        {
                            for( const label w : members[q] )
                                for( const label j : nbrFace[w] )
                                {
                                    if( j < 0 || !capFace[j] || wedgeFace[j] ) continue;
                                    const scalar limit = layerRetractRatio_*frac[want[gRoot(j)]];
                                    while( lastLayer >= need && frac[lastLayer] > limit ) --lastLayer;
                                }
                        }
                        for( label k = need; k <= lastLayer; ++k )
                            if( firstCellFits(q, k) ) { got = k; break; }
                        if( got < 0 )
                        {
                            if( !rampFailed[q] ) { rampFailed[q] = 1; ++nRampFailed; }
                            continue;
                        }
                        if( !ramped[q] )
                        {
                            ramped[q] = 1;
                            ++nRampColumns;
                            if( wedge ) ++nFanRamped;
                        }
                        if( rampFailed[q] ) { rampFailed[q] = 0; --nRampFailed; }
                        nRampLayersJoined += got - want[q];
                        core[q] = got; coreSet[q] = 1; want[q] = got;
                        queue.push_back(q);
                    }
            }
            if( nFanRamped )
                Info<< "Offset layers: " << nFanRamped << " wedges retracted at physical taper tips" << endl;
            for( const label f : outerFaces )
            {
                if( !capFace[f] || gRoot(f) != f || mode[f] > 1 ) continue;
                if( hasCuts(f) && core[f]>1 ) rowCuts.at(f) &= ~((1ULL<<core[f])-1);
                const label m = firstTakes(f);
                ++nFirst[m >= nLay ? 4 : (m >= 9 ? 3 : (m >= 5 ? 2 : (m >= 2 ? 1 : 0)))];
            }
        }
        // A face under which neither layers nor one cell fit: open. The face
        // itself goes, and the grid cell above it takes the space down to the
        // wall: the column's wall face and its sides become that cell's. The
        // wall then stands where the surface is. (Left as a wall face, the
        // layers' thickness off the wall, such a face and the sides of the
        // columns round it are a lump of wall in the flow: seen on a
        // propeller's blade edges.) What is under the face is not a valid
        // cell by itself; together with the grid cell it usually is, and the
        // repair that follows has a whole cell to work on.
        outerValues<char> deadFace(outerAt, nOuter, 0);
        label nOpen = 0;
        scalar areaOpen = 0;
        if( layerOpenFailedColumns_ )
            for( const label f : outerFaces )
                if( capFace[f] && gRoot(f) == f && mode[f] == 2 && members[f].size() == 1 )
                {
                    mode[f] = 3; deadFace[f] = 1; ++nOpen; areaOpen += capArea[f];
                }
        // ---- Two columns that meet along a hair only. The layers' outer edge is a closed surface, but a face
        // without a column between two with one, and another across the hair, leave two parts of the flow that
        // touch along that hair from the outer edge to the wall: every edge of it is in four wall faces. The mesh
        // check passes that; a boundary with such edges is no surface, and the last repairs could open only half
        // of them. (On the first mesh of the JBC hull at 7 points of the outer edge, of the TC1 high-lift wing at 205,
        // where the layers run out at an edge thinner than the cells.) One of the two parts gives up its columns at
        // that hair: the one that leaves the fewest new hairs of this kind, of these the smaller one. A face without
        // a column is always valid.
        label nTouching = 0, nTouchDropped = 0;
        {
            auto flows = [&](const label f) { return f >= 0 && capFace[f] && mode[gRoot(f)] != 2; };
            for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);     // (flat: finding a root writes nothing)
            std::vector<label> begin(nCap + 1, 0), facesAt;
            for( const label f : outerFaces )
                if( capFace[f] ) for( const label v : nf[f] ) ++begin[capIndex[v] + 1];
            for( label i = 0; i < nCap; ++i ) begin[i + 1] += begin[i];
            facesAt.resize(begin[nCap]);
            {
                std::vector<label> next(begin.begin(), begin.end() - 1);
                for( const label f : outerFaces )
                    if( capFace[f] ) for( const label v : nf[f] ) facesAt[next[capIndex[v]]++] = f;
            }
            // the parts of the flow round a hair: its faces with a column, joined across the edges at the hair
            auto partsAt = [&](const label i, std::vector<label>& at, std::vector<label>& part) -> label
            {
                at.clear();
                for( label k = begin[i]; k < begin[i + 1]; ++k )
                    if( flows(facesAt[k]) ) at.push_back(facesAt[k]);
                part.assign(at.size(), -1);
                const label v = capPoints[i];
                label n = 0;
                std::vector<label> todo;
                for( size_t k = 0; k < at.size(); ++k )
                {
                    if( part[k] >= 0 ) continue;
                    part[k] = n;
                    todo.assign(1, label(k));
                    while( !todo.empty() )
                    {
                        const label f = at[todo.back()];
                        todo.pop_back();
                        const poly& L = nf[f];
                        for( size_t e = 0; e < L.size(); ++e )
                        {
                            if( L[e] != v && L[(e + 1) % L.size()] != v ) continue;
                            const label g = nbrFace[f][e];
                            for( size_t j = 0; j < at.size(); ++j )
                                if( part[j] < 0 && (at[j] == g || gRoot(at[j]) == gRoot(f)) ) { part[j] = n; todo.push_back(label(j)); }
                        }
                    }
                    ++n;
                }
                return n;
            };
            auto stands = [&](const label i) { return magSqr(P[capPoints[i]] - W[root(i)]) > VSMALL; };
            std::set<label> todo;
            {
                std::vector<char> touching(nCap, 0);
                for( label i = 0; i < nCap; ++i ) same[i] = root(i);
                # ifdef USE_OMP
                # pragma omp parallel num_threads(threadBudget::requested())
                # endif
                {
                    std::vector<label> at, part;
                    # ifdef USE_OMP
                    # pragma omp for schedule(dynamic, 1024)
                    # endif
                    for( label i = 0; i < nCap; ++i )
                    {
                        // (only where a face without a column, or none at all, stands beside one with)
                        bool open = false;
                        for( label k = begin[i]; k < begin[i + 1] && !open; ++k )
                        {
                            const label f = facesAt[k];
                            if( !flows(f) ) { open = true; break; }
                            const poly& L = nf[f];
                            for( size_t e = 0; e < L.size() && !open; ++e )
                                if( (L[e] == capPoints[i] || L[(e + 1) % L.size()] == capPoints[i]) && !flows(nbrFace[f][e]) ) open = true;
                        }
                        if( open && stands(i) && partsAt(i, at, part) > 1 ) touching[i] = 1;
                    }
                }
                for( label i = 0; i < nCap; ++i ) if( touching[i] ) { todo.insert(i); ++nTouching; }
            }
            std::vector<label> at, part, at2, part2;
            while( !todo.empty() )
            {
                const label i = *todo.begin();
                const label n = partsAt(i, at, part);
                if( n < 2 ) { todo.erase(todo.begin()); continue; }
                // what each part would cost: hairs of this kind it leaves, then the space given up
                label best = -1, bestNew = 0; scalar bestCost = GREAT;
                for( label p = 0; p < n; ++p )
                {
                    std::set<label> groups, hairs;
                    for( size_t k = 0; k < at.size(); ++k ) if( part[k] == p ) groups.insert(gRoot(at[k]));
                    scalar cost = 0;
                    for( const label r : groups )
                        for( const label f : members[r] )
                        {
                            scalar h = 0;
                            for( const label v : nf[f] ) { const label j = capIndex[v]; hairs.insert(j); h += mag(P[v] - W[root(j)]); }
                            cost += capArea[f]*h/scalar(nf[f].size());
                            // (a wedge or block of a fan last: its neighbours lean on it)
                            if( wedgeFace[f] || blockFace[f] ) cost += 1e6*sqr(h);
                        }
                    std::vector<std::pair<label, char>> was;
                    for( const label r : groups ) { was.push_back(std::make_pair(r, mode[r])); mode[r] = 2; }
                    label nNew = 0;
                    for( const label j : hairs ) if( stands(j) && partsAt(j, at2, part2) > 1 ) ++nNew;
                    for( const auto& w : was ) mode[w.first] = w.second;
                    if( best < 0 || nNew < bestNew || (nNew == bestNew && cost < bestCost) ) { best = p; bestNew = nNew; bestCost = cost; }
                }
                std::set<label> groups;
                for( size_t k = 0; k < at.size(); ++k ) if( part[k] == best ) groups.insert(gRoot(at[k]));
                for( const label r : groups )
                {
                    mode[r] = 2;
                    ++nTouchDropped;
                    for( const label f : members[r] )
                        // (a face opened above has a wall again: left marked, its cell had a hole there)
                        if( deadFace[f] ) { deadFace[f] = 0; --nOpen; areaOpen -= capArea[f]; }
                    for( const label f : members[r] )
                        for( const label v : nf[f] ) if( stands(capIndex[v]) ) todo.insert(capIndex[v]);
                }
            }
            if( nTouching )
                Info<< "Offset layers: " << nTouching << " points of the layers' outer edge had columns that met along one line only,"
                    << " between faces without a column: " << nTouchDropped << " columns there are left out" << endl;
        }
        outerValues<label> colBase(outerAt, nOuter, -1);
        label nColumns = 0, nLayerCells = 0, nSingle = 0, nSingleFaces = 0, nNoColumn = 0;
        label nSingleWhy[6] = {0, 0, 0, 0, 0, 0};
        label nSqueezedOne = 0;
        scalar areaAll = 0, areaSingle = 0, areaNone = 0;
        for( const label f : outerFaces )
        {
            if( !capFace[f] || gRoot(f) != f ) continue;
            areaAll += capArea[f];
            if( mode[f] == 2 )
            {
                ++nNoColumn; areaNone += capArea[f];
                // (noted where the lump it leaves is tall against the face: the caller can thin the layers there)
                point foot = Zero; scalar hair = 0;
                for( const label v : nf[f] ) { const point& w = W[root(capIndex[v])]; foot += w; hair += mag(P[v] - w); }
                foot /= scalar(nf[f].size()); hair /= scalar(nf[f].size());
                if( std::getenv("CFMESH_ABSORB_DEBUG") )
                    Info<< "NOCOLUMN foot " << foot << " hair " << hair << " sqrtArea " << std::sqrt(max(capArea[f], scalar(0)))
                        << " members " << label(members[f].size()) << " why " << label(why[f]) << endl;
                // (boundaryLayers/retreatClear: as low as the wall check counts a face off the surface)
                if( hair >= (layerRetreatClear() ? 0.05 : 0.1)*std::sqrt(max(capArea[f], scalar(0))) )
                    failedLayerSpots().push_back(layerRetreat{foot, hair,
                        (nfPatch[f] >= 0 && nfPatch[f] < label(thick.size())) ? thick[nfPatch[f]] : scalar(0), 0, 0, 1});
                continue;
            }
            if( mode[f] == 3 ) { colBase[f] = nfOwn[f]; continue; }
            colBase[f] = nNewCells;
            if( mode[f] == 0 )
            {
                // (a core that reaches the joined top: one cell)
                if( core[f] - 1 > nLay - top[f] ) top[f] = nLay - core[f] + 1;
                const label nC = columnCount(f);
                nNewCells += nC; nLayerCells += nC; ++nColumns;
            }
            else
            {
                cutMesh.singleColumns.push_back(std::make_pair(nNewCells, nfOwn[f]));
                cutMesh.singleColumnThickness.push_back
                (
                    (nfPatch[f] >= 0 && nfPatch[f] < label(thick.size())) ? thick[nfPatch[f]] : scalar(0)
                );
                nNewCells += 1; ++nSingle; nSingleFaces += members[f].size(); areaSingle += capArea[f];
                bool rim = false, retreat = false;
                for( const label g : members[f] )
                    if( squeezed[g] >= 2 )
                    {
                        if( byRetreat[g] ) retreat = true;
                        else rim = true;
                    }
                if( rim && retreat ) ++nMixedOne;
                else if( rim ) ++nRimSqueezedOne;
                else if( retreat ) ++nRetreatOne;
                else if( squeezed[f] && !sliver[f] && members[f].size() == 1 ) ++nSqueezedOne;
                else ++nSingleWhy[sliver[f] ? 5 : min(max(label(why[f]), label(0)), label(4))];
            }
        }
        colSub_.next("cols g: closing cells");
        // ---- the closing cells at shallow junctions (see where the square hairs are chosen): one per
        // edge of the outer edge in a flat boundary with a square hair at an end, under a face that
        // has a column. Their labels follow those of the columns' cells.
        // junctionAt: face of the outer edge and edge in it -> the cell; seamPoint_: the point on the
        // seam of each square hair, made when a face first uses it. Two square hairs with one foot on
        // the seam share that point, and a square hair whose foot on the seam is the foot of the hair
        // next to it, kept in the boundary, takes that hair's point on the wall.
        std::unordered_map<unsigned long long, label> junctionAt;
        auto junctionKey = [](const label f, const label i) -> unsigned long long
        {
            return (static_cast<unsigned long long>(f) << 16) | static_cast<unsigned long long>(i & 0xffff);
        };
        std::vector<label> seamOwner(nCap, -1);        // square hair -> the square hair whose seam point it shares
        std::vector<label> seamAlias(nCap, -1);        // square hair -> a point of the outer edge whose foot it takes
        std::vector<label> seamPoint_(nCap, -1);
        label nJunctionCells = 0;
        if( !jEdges.empty() )
        {
            for( label i = 0; i < nCap; ++i ) if( squareHair[i] ) seamOwner[i] = i;
            std::function<label(label)> owner = [&](label i) { while( seamOwner[i] != i ) { seamOwner[i] = seamOwner[seamOwner[i]]; i = seamOwner[i]; } return i; };
            for( const junctionEdge& e : jEdges )
            {
                const label iu = capIndex[e.u], iv = capIndex[e.v];
                if( squareHair[iu] && squareHair[iv] && mag(seamFoot[iu] - seamFoot[iv]) < 1e-6*mag(P[e.u] - P[e.v]) )
                    seamOwner[max(owner(iu), owner(iv))] = min(owner(iu), owner(iv));
            }
            for( const junctionEdge& e : jEdges )
            {
                const label iu = capIndex[e.u], iv = capIndex[e.v];
                if( squareHair[iu] == squareHair[iv] ) continue;
                const label sq = squareHair[iu] ? iu : iv, in = squareHair[iu] ? iv : iu;
                if( mag(seamFoot[sq] - W[root(in)]) < 1e-6*mag(P[e.u] - P[e.v]) ) seamAlias[owner(sq)] = capPoints[in];
            }
            for( label i = 0; i < nCap; ++i ) if( squareHair[i] ) seamOwner[i] = owner(i);
            const bool list = std::getenv("CFMESH_ABSORB_DEBUG");
            for( const junctionEdge& e : jEdges )
            {
                if( mode[gRoot(e.f)] == 2 ) continue;
                junctionAt[junctionKey(e.f, e.i)] = nNewCells++;
                ++nJunctionCells;
                if( list )
                {
                    const label iu = capIndex[e.u], iv = capIndex[e.v];
                    const point& Su = squareHair[iu] ? seamFoot[iu] : W[iu];
                    const point& Sv = squareHair[iv] ? seamFoot[iv] : W[iv];
                    Info<< "JUNCTION " << 0.25*(P[e.u] + P[e.v] + Su + Sv) << " cap " << P[e.u] << " " << P[e.v]
                        << " feet " << W[iu] << " " << W[iv] << " seam " << Su << " " << Sv
                        << " square " << label(squareHair[iu]) << label(squareHair[iv])
                        << " mode " << label(mode[gRoot(e.f)]) << endl;
                }
            }
        }
        // a face without a column is not a cap face any more: a wall face.
        // Where it stands over a wall without layers (in a roll over the
        // rim of the layered walls), it is a face of that wall's patch: over
        // a slip floor it must not be a piece of no-slip wall.
        colPart_.next("layer columns: building the cells");
        colSub_.next("cols b: start, fan points");
        label nNoColumnOnBare = 0;
        for( const label f : outerFaces )
        {
            if( !capFace[f] || mode[gRoot(f)] != 2 ) continue;
            capFace[f] = 0;
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            point q; scalar d2; label t2, r2;
            octree_.findNearestSurfacePoint(q, d2, t2, r2, c);
            if( r2 >= 0 && r2 < nSurfPatches && !layeredRegion[r2] && (gapPartner[r2] || besideLayered[r2]) )
            {
                nfPatch[f] = r2;
                ++nNoColumnOnBare;
            }
        }
        // the patch of a column's wall face: that of the wall its feet stand
        // on (a roll over the rim of the layered walls stands on the wall
        // next to them)
        auto wallPatchOf = [&](const poly& L, const label layeredPatch) -> label
        {
            point c = Zero;
            for( const label v : L ) c += W[root(capIndex[v])];
            c /= scalar(L.size());
            point q; scalar d2; label t2, r2;
            octree_.findNearestSurfacePoint(q, d2, t2, r2, c);
            return (r2 >= 0 && r2 < nSurfPatches && (gapPartner[r2] || besideLayered[r2])) ? r2 : layeredPatch;
        };
        auto layered = [&](const label f) { return mode[gRoot(f)] == 0; };
        auto cellOf = [&](const label f, const label j) -> label
        {
            const label r = gRoot(f);
            // Cells are numbered from the cap down. Count the retained
            // interfaces above this row, including any intervening joins.
            if( hasCuts(r) ) return colBase[r]+countCuts(rowCuts.at(r)>>(j+1));
            // (layer j from the wall: the core takes the first core[r], the top the last top[r])
            return mode[r] == 0 ? colBase[r] + (nLay - core[r] - top[r] + 1)
                                - (max(min(j, nLay - top[r]), core[r] - 1) - (core[r] - 1)) : colBase[r];
        };

        // ---- the points on a sharp edge with a fan. The feet of a fan's
        // hairs lie along the edge, and so does an edge of every face that
        // joins two of them: the wall faces of the columns beside the fan and
        // the lowest side faces. Each such face edge takes every foot that
        // lies between its ends, so all faces divide the line the same way
        // and the wedges need no wall face (it would have no area). The same
        // for the feet of the columns put on a sharp edge without a fan
        // (endOnKnifeEdge): with the line divided at their feet by the
        // column's side faces and kept whole by a face beside it, cells were
        // open by topology and edges of the wall in one face only (Rotor 37:
        // 11 cells and 36 edges).
        std::unordered_map<label, std::vector<std::pair<label, scalar>>> knifeT;   // level-0 point -> its lines, place along each
        std::vector<std::vector<std::pair<scalar, label>>> knifeLinePts(keLineLength.size());
        std::vector<point> knifeVertex;
        std::vector<label> knifeLabel;                  // their labels once a face has needed them
        if( (layerEdgeFans_ || edgeEnded > 0) && !keA.empty() )
        {
            for( const label f : outerFaces )
            {
                if( !capFace[f] || mode[gRoot(f)] == 2 ) continue;
                for( const label v : nf[f] )
                {
                    const label i = capIndex[v], r = root(i);
                    if( ((kf[i] < 0 || kf[r] < 0) && !edgeFoot[r]) || noHair[i] ) continue;
                    const label p0 = lp(v, 0);
                    if( knifeT.count(p0) ) continue;
                    std::vector<std::pair<label, scalar>>& lines = knifeT[p0];
                    surface.knifeLinesAt(W[r], 1e-4*mag(P[v] - W[r]), lines);
                    for( const auto& lt : lines ) knifeLinePts[lt.first].push_back(std::make_pair(lt.second, p0));
                }
            }
            // The line of sharp edges is a polygon of the surface's own
            // vertices; between two feet on different edges of it the wall
            // bends. Those vertices are points of the line too (made when a
            // face first needs one: label -2 - index into knifeVertex), so
            // the faces along the sharp edge follow it exactly and a wedge's
            // missing wall face has no area.
            for( label line = 0; line < label(knifeLinePts.size()); ++line )
            {
                if( knifeLinePts[line].empty() ) continue;
                std::vector<std::pair<scalar, label>>& pts = knifeLinePts[line];
                std::sort(pts.begin(), pts.end());
                std::vector<std::pair<scalar, label>> extra;
                for( const label e : keLineEdges[line] )
                {
                    // the end of each edge further along the line (and the line's start)
                    const scalar len = surface.keLen[e];
                    for( const scalar t : {keT0[e], keT0[e] + len} )
                    {
                        if( t != keT0[e] + len && e != keLineEdges[line].front() ) continue;
                        const auto it = std::lower_bound(pts.begin(), pts.end(), std::make_pair(t - 1e-9*len, label(-1000000000)));
                        if( it != pts.end() && it->first < t + 1e-9*len ) continue;           // a foot stands there
                        const bool atA = (t == keT0[e]) != bool(keFlip[e]);
                        extra.push_back(std::make_pair(t, label(-2 - label(knifeVertex.size()))));
                        knifeVertex.push_back(atA ? keA[e] : keB[e]);
                    }
                }
                pts.insert(pts.end(), extra.begin(), extra.end());
                std::sort(pts.begin(), pts.end());
            }
        }
        knifeLabel.assign(knifeVertex.size(), -1);
        for( size_t k = 0; k < knifeVertex.size(); ++k ) otherPoints.push_back(otherPoint{&knifeLabel[k], knifeVertex[k]});
        // (all: every point between the two ends, also one the face has already. For a face whose loops
        // are cleaned afterwards, with the fans in blocks: three feet in a row on the edge may lie out of
        // order along it, the middle one moved to the point of a plane across the edge. The face then runs
        // out along the edge and back, and with every point of both ways in it the way out and back is
        // taken out as a spike. With the points it had already left out, the wall face of a column beside
        // a fan divided the edge otherwise than its side faces, and the column's first cell was open: 52
        // cells on a box with layers eight cells thick.)
        auto withKnifePoints = [&](const poly& q, const bool all = false) -> poly
        {
            if( knifeT.empty() ) return q;
            poly out;
            const label n = q.size();
            // (the label of a point of the line: the surface's vertices become points when a face needs them)
            auto labelOn = [&](const std::pair<scalar, label>& tp) -> label
            {
                const label k = -2 - tp.second;
                return k < 0 ? tp.second : madePoint(knifeLabel[k], knifeVertex[k], k);
            };
            for( label i = 0; i < n; ++i )
            {
                const label a = q[i], b = q[(i + 1) % n];
                out.push_back(a);
                const auto ia = knifeT.find(a), ib = knifeT.find(b);
                if( ia == knifeT.end() || ib == knifeT.end() ) continue;
                label line = -1; scalar ta = 0, tb = 0;
                for( const auto& la : ia->second )
                {
                    for( const auto& lb : ib->second )
                        if( la.first == lb.first ) { line = la.first; ta = la.second; tb = lb.second; break; }
                    if( line >= 0 ) break;
                }
                if( line < 0 ) continue;
                const auto& pts = knifeLinePts[line];
                // (the surface's vertices between the two feet become points now)
                for( const auto& tp : pts )
                    if( tp.second <= -2 )
                    {
                        const scalar lo = min(ta, tb), hi = max(ta, tb);
                        const bool between = keLineLength[line] > 0 && hi - lo > 0.5*keLineLength[line]
                                           ? (tp.first < lo || tp.first > hi) : (tp.first > lo && tp.first < hi);
                        if( between ) labelOn(tp);
                    }
                const scalar len = keLineLength[line];
                const bool round = len > 0 && mag(tb - ta) > 0.5*len;     // the short way crosses the line's start
                const label m = pts.size();
                // (never a point the face has already)
                auto put = [&](const std::pair<scalar, label>& tp)
                {
                    const label x = labelOn(tp);
                    if( all || (std::find(q.begin(), q.end(), x) == q.end() && std::find(out.begin(), out.end(), x) == out.end()) ) out.push_back(x);
                };
                if( !round )
                {
                    if( tb > ta ) { for( label k = 0; k < m; ++k ) if( pts[k].first > ta && pts[k].first < tb ) put(pts[k]); }
                    else { for( label k = m - 1; k >= 0; --k ) if( pts[k].first < ta && pts[k].first > tb ) put(pts[k]); }
                }
                else if( ta < tb )
                {
                    for( label k = m - 1; k >= 0; --k ) if( pts[k].first < ta ) put(pts[k]);
                    for( label k = m - 1; k >= 0; --k ) if( pts[k].first > tb ) put(pts[k]);
                }
                else
                {
                    for( label k = 0; k < m; ++k ) if( pts[k].first > ta ) put(pts[k]);
                    for( label k = 0; k < m; ++k ) if( pts[k].first < tb ) put(pts[k]);
                }
            }
            return out;
        };

        colSub_.next("cols b: block outlines");
        // ---- the outline of each block of a fan in blocks. The faces
        // between the layer cells of a block were made once per cap face of
        // the block: several pieces of one face between the same two cells,
        // each highly skewed by itself (a small piece of the face between
        // two long flat cells), which the final repair then removed by
        // merging cells along the edge; a merged cell over one that is not
        // merged gave the fan its faces over 70 degrees. A block gets one
        // face per level instead: the level's points of the hairs round the
        // block's outline. (Only where the outline is one closed loop.)
        std::unordered_map<label, poly> blockOutline;
        if( layerEdgeFansOblique_ )
        {
            for( const label r : outerFaces )
            {
                if( !capFace[r] || gRoot(r) != r || !blockFace[r] || mode[r] != 0 || members[r].size() < 2 ) continue;
                bool ok = true;
                std::set<std::pair<label, label>> E;
                for( const label g : members[r] )
                {
                    if( !blockFace[g] ) { ok = false; break; }
                    const poly& L = nf[g];
                    for( size_t i = 0; i < L.size(); ++i ) E.insert(std::make_pair(L[i], L[(i + 1) % L.size()]));
                }
                if( !ok ) continue;
                std::map<label, label> next;
                for( const auto& e : E )
                {
                    if( E.count(std::make_pair(e.second, e.first)) ) continue;      // inside the block
                    if( !next.emplace(e.first, e.second).second ) { ok = false; break; }   // the outline touches itself
                }
                if( !ok || next.size() < 3 ) continue;
                poly loop;
                label v = next.begin()->first;
                for( size_t k = 0; k < next.size(); ++k )
                {
                    loop.push_back(v);
                    const auto it = next.find(v);
                    if( it == next.end() ) { ok = false; break; }
                    v = it->second;
                    if( v == loop[0] ) break;
                }
                if( !ok || v != loop[0] || loop.size() != next.size() ) continue;   // more than one loop
                blockOutline[r] = loop;
            }
        }

        colSub_.next("cols b: corner cells");
        // ---- corner cells (boundaryLayers/cornerCells). Over a sharp concave edge between two layered
        // walls the layers' outer edge has a crease, and a face of it that lies across the crease has
        // feet on both walls: the wall face of its column runs straight from one wall to the other and
        // cuts the corner off. Along most of such an edge the faces of the outer edge are divided over
        // it first, and the points made there stand on the edge (cutLayerFans.H). Not within reach of a
        // sharp convex edge (a blade's leading or trailing edge at its root: hairs moved there cost more
        // cells than the corner was worth), nor where no crossing is found: there the wall faces stayed
        // across the corner, a skirt round the foot of every blade edge. (Rotor 37 at the published
        // sizes: 101 wall faces in 18 places with the centre 0.1 to 0.38 mm in the flow, up to 0.85 of
        // the layers; release 2.0.0 has 118. Every point of such a face lies on the surface: a measure
        // of points does not see them.)
        // Here nothing of the columns changes. The corner under such a face is a cell of its own: the
        // face is its top, inside the mesh now, between the column's cell at the wall and the corner
        // cell. An edge of the face that joins a foot on one wall with a foot on the other (its middle
        // off the wall, a concave edge within reach on the far side) has a point on that edge under it,
        // E: where the edge comes nearest to the corner. The corner cell's other faces:
        //   on the walls   the feet and the points E in the face's order, divided along the corner
        //                  between its two points on it (through the corner's own points between them,
        //                  where it bends): one piece on each wall, of that wall's patch
        //   at each end    foot, foot, E over such an edge: between the corners under the two faces at
        //                  that edge, or a wall face where the other face keeps its wall face
        // A corner cell is measured before it is made (volume, every face seen from its centre, the
        // skewness of its boundary faces, the pieces on the wall, the angle and skewness of the face
        // towards the column). One that fails, or would have under four faces (the face has two feet
        // on the corner already and no edge across it), is not made a cell: the corner is part of the
        // column's cell at the wall instead, whose wall face is then those pieces and end faces. That
        // cell is measured too, and where it fails the wall face stays as it was. An end face is
        // inside the mesh, or a boundary face where the face next to it keeps its wall face; one
        // thing is checked across faces: no edge may be in more than two of the new boundary faces
        // (see below).
        // (First built with the points E put into every face at their edge and the corner always part
        // of the column's cell: a first layer cell with a corner under it has faces a twentieth of the
        // others', which the measure of a cell's faces refuses, and each cell refused took the points
        // from the two next to it.)
        // Not under a wedge of a fan (no wall face) or an opened face.
        struct cornerWedge
        {
            label f, cell;                  // the face of the outer edge; the corner cell, or the column's cell at the wall where the corner is part of it
            bool merged;
            std::vector<poly> pieces;       // on the walls: a point of the outer edge (its foot), or -1 - index of a corner point
            std::vector<poly> endFaces;     // each end face as the cell sees it from outside: foot, foot, the point on the corner
                                            // (and the points that an edge of it takes from a piece without width)
            std::vector<label> endEdge;     // the edge of the face of the outer edge each end face stands under
            std::vector<label> endCell;     // the cell on the other side of each end face (-1: none, a boundary face)
            std::vector<char> endJunction;  // that cell is the closing cell of a shallow junction
        };
        std::vector<cornerWedge> wedges;
        // a closing cell at a shallow junction whose two hairs stand on the two walls of such a corner
        // (face of the outer edge and edge in it, as junctionAt): the corner's points from the one
        // under the edge to the one in the flat boundary
        std::unordered_map<unsigned long long, poly> junctionCorner;
        std::unordered_map<label, label> wedgeOf;       // face of the outer edge -> index into wedges
        std::vector<point> cornerX;                     // the points on concave edges, and their labels once a face uses them
        std::vector<label> cornerPt;
        auto cornerLabel = [&](const label k) -> label
        {
            return madePoint(cornerPt[k], cornerX[k], label(knifeVertex.size()) + k);
        };
        if( layerCornerCells_ && !surface.ceA.empty() )
        {
            const auto& ceA = surface.ceA; const auto& ceB = surface.ceB; const auto& ceOut = surface.ceOut; const auto& ceMid = surface.ceMid;
            const auto& ceVa = surface.ceVa; const auto& ceVb = surface.ceVb;
            const bool list = std::getenv("CFMESH_ABSORB_DEBUG");
            const bool dump = std::getenv("CFMESH_CORNER_DUMP");
            // the nearest concave edge of x, the point on it (an end of the edge exactly, where that is nearest)
            auto cornerNear = [&](const point& x, point& E) -> label
            {
                const vector g = (x - surface.ceOrigin)/surface.ceCell;
                const auto it = surface.ceGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
                if( it == surface.ceGrid.end() ) return -1;
                label best = -1; scalar bestD = GREAT;
                for( const label e : it->second )
                {
                    const vector ab = ceB[e] - ceA[e];
                    const scalar u = ((x - ceA[e]) & ab)/max(ab & ab, VSMALL);
                    const point q = u <= 0 ? ceA[e] : (u >= 1 ? ceB[e] : point(ceA[e] + u*ab));
                    const scalar d = mag(x - q);
                    if( d < bestD ) { bestD = d; best = e; E = q; }
                }
                return best;
            };
            // the point of the concave edges that the segment a b comes nearest to (-1: none within reach)
            auto cornerUnder = [&](const point& a, const point& b, point& E) -> label
            {
                label best = -1; scalar bestD = GREAT;
                const vector u = b - a;
                const scalar uu = max(u & u, VSMALL);
                bool first = true;
                auto last = surface.keKey(0, 0, 0);
                for( const point& x : {point(0.5*(a + b)), a, b} )
                {
                    const vector g = (x - surface.ceOrigin)/surface.ceCell;
                    const auto key = surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z())));
                    if( !first && key == last ) continue;
                    first = false; last = key;
                    const auto it = surface.ceGrid.find(key);
                    if( it == surface.ceGrid.end() ) continue;
                    for( const label e : it->second )
                    {
                        // the nearest points of two segments
                        const vector v = ceB[e] - ceA[e], w = a - ceA[e];
                        const scalar vv = max(v & v, VSMALL), uv = u & v, uw = u & w, vw = v & w;
                        const scalar den = uu*vv - uv*uv;
                        scalar sA = den > 1e-12*uu*vv ? max(scalar(0), min(scalar(1), (uv*vw - vv*uw)/den)) : scalar(0);
                        scalar tE = max(scalar(0), min(scalar(1), (uv*sA + vw)/vv));
                        sA = max(scalar(0), min(scalar(1), (uv*tE - uw)/uu));
                        tE = max(scalar(0), min(scalar(1), (uv*sA + vw)/vv));
                        const point q = tE <= 0 ? ceA[e] : (tE >= 1 ? ceB[e] : point(ceA[e] + tE*v));
                        const scalar d = mag(a + sA*u - q);
                        if( d < bestD ) { bestD = d; best = e; E = q; }
                    }
                }
                return best;
            };
            // the point where the concave edges meet the plane of flat boundary sp, nearest to the segment
            // a b (-1: they do not meet it within reach)
            auto cornerInPlane = [&](const point& a, const point& b, const label sp, point& E) -> label
            {
                label best = -1; scalar bestD = GREAT;
                const vector u = b - a;
                const scalar uu = max(u & u, VSMALL);
                const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                std::set<label> seen;
                for( const point& x : {point(0.5*(a + b)), a, b} )
                {
                    const vector g = (x - surface.ceOrigin)/surface.ceCell;
                    const auto it = surface.ceGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
                    if( it == surface.ceGrid.end() ) continue;
                    for( const label e : it->second )
                    {
                        if( !seen.insert(e).second ) continue;
                        const scalar dA = (ceA[e] - flatPoint[sp]) & flatNormal[sp], dB = (ceB[e] - flatPoint[sp]) & flatNormal[sp];
                        point q;
                        if( dA*dB <= 0 && mag(dA - dB) > VSMALL ) q = ceA[e] + (dA/(dA - dB))*(ceB[e] - ceA[e]);
                        else if( min(mag(dA), mag(dB)) <= tolS ) q = mag(dA) <= mag(dB) ? ceA[e] : ceB[e];
                        else continue;
                        const scalar t = max(scalar(0), min(scalar(1), ((q - a) & u)/uu));
                        const scalar d = mag(q - (a + t*u));
                        if( d < bestD ) { bestD = d; best = e; E = q; }
                    }
                }
                return best;
            };
            colFine_.next("cols b: corners, faces looked at");
            // the foot of each point of the outer edge (feet that coincide are one) and where it stands;
            // which feet lie within reach of a concave edge, and which stand on one
            // (the two unions flat, so that finding a root writes nothing)
            for( label i = 0; i < nCap; ++i ) same[i] = root(i);
            for( const label f : outerFaces ) if( capFace[f] ) grp[f] = gRoot(f);
            std::vector<label> fidOf(nCap);
            for( label i = 0; i < nCap; ++i ) fidOf[i] = noHair[i] ? i : root(i);
            auto fid = [&](const label v) -> label { return fidOf[capIndex[v]]; };
            auto footX = [&](const label i) -> point { return noHair[i] ? P[capPoints[i]] : W[i]; };
            std::vector<char> nearC(nCap, 0), onC(nCap, 0);
            const scalar tolOn = max(1e-6*surfSize, 1e-3*thickMax);
            const scalar tolLine = max(1e-6*surfSize, 1e-2*thickMax);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( fidOf[i] != i ) continue;
                point E;
                const point x = footX(i);
                if( cornerNear(x, E) < 0 ) continue;
                const scalar d = mag(x - E);
                if( d <= surface.ceCell ) nearC[i] = 1;
                if( d <= tolOn ) onC[i] = 1;
            }
            std::vector<label> cornerFeet;
            for( label i = 0; i < nCap; ++i ) if( fidOf[i] == i && onC[i] ) cornerFeet.push_back(i);
            // the feet of each face near a concave edge that has a wall face of its own, in the face's
            // order, each once; and the edges between them
            struct feetPair { label a, b; char cand, why; point E; label tok; label flat; };       // flat: the flat boundary its column's side lies in, both feet in its plane
            std::vector<feetPair> pairs;
            std::unordered_map<unsigned long long, label> pairAt;
            auto feetKey = [](const label a, const label b) -> unsigned long long
            {
                return (static_cast<unsigned long long>(min(a, b)) << 32) | static_cast<unsigned long long>(max(a, b));
            };
            // whether the edge between two feet may run across a corner: one within reach of its middle (four
            // of its lengths, see below), among those that cornerUnder and cornerInPlane look at. Only these
            // edges are kept: most of the faces near a concave edge stand on one wall beside it.
            auto mayCross = [&](const label a, const label b) -> bool
            {
                if( list || dump ) return true;             // (the diagnostics say why of every edge)
                const point wa = footX(a), wb = footX(b), m = 0.5*(wa + wb);
                const scalar reach = 4.01*mag(wa - wb) + 1e-9*surfSize;
                for( const point& x : {m, wa, wb} )
                {
                    const vector g = (x - surface.ceOrigin)/surface.ceCell;
                    const auto it = surface.ceGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
                    if( it == surface.ceGrid.end() ) continue;
                    for( const label e : it->second )
                    {
                        const vector ab = ceB[e] - ceA[e];
                        const scalar u = max(scalar(0), min(scalar(1), ((m - ceA[e]) & ab)/max(ab & ab, VSMALL)));
                        if( mag(m - (ceA[e] + u*ab)) <= reach ) return true;
                    }
                }
                return false;
            };
            // (each face on its own, together; the edges numbered after, in the order of the faces)
            struct feetEdge { label a, b, flat; };
            struct feetFace { label f; poly T; std::vector<feetEdge> edges; };
            std::vector<feetFace> feetFaces;                // ascending
            gatherSlowOnes<feetFace>(nOuter, feetFaces, [&](const label o, std::vector<feetFace>& mine)
            {
                const label f = outerFaces[o];
                if( !capFace[f] || deadFace[f] || wedgeFace[f] ) return;
                const label r = gRoot(f);
                if( mode[r] != 0 && mode[r] != 1 ) return;
                bool near = false;
                for( const label v : nf[f] ) if( nearC[fid(v)] ) { near = true; break; }
                if( !near ) return;
                feetFace x;
                x.f = f;
                poly& T = x.T;
                for( const label v : nf[f] ) if( T.empty() || fid(T.back()) != fid(v) ) T.push_back(v);
                while( T.size() > 1 && fid(T.front()) == fid(T.back()) ) T.pop_back();
                if( T.size() < 3 ) return;
                // (a face pinched in a foot: its wall face is more than one loop)
                std::vector<label> ids;
                for( const label v : T ) ids.push_back(fid(v));
                std::sort(ids.begin(), ids.end());
                if( std::adjacent_find(ids.begin(), ids.end()) != ids.end() ) return;
                const label n = T.size();
                for( label k = 0; k < n; ++k )
                {
                    const label a = fid(T[k]), b = fid(T[(k + 1) % n]);
                    if( !mayCross(a, b) ) continue;
                    label flat = -1;
                    const poly& L0 = nf[f];
                    for( size_t i = 0; i < L0.size(); ++i )
                    {
                        if( fid(L0[i]) != a || fid(L0[(i + 1) % L0.size()]) != b ) continue;
                        const label g = nbrFace[f][i];
                        if( g < 0 || capFace[g] ) break;
                        const label sp = nfPatch[g];
                        if( sp < 0 || sp >= nSurfPatches || !flatRegion[sp] || layeredRegion[sp] ) break;
                        const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                        if( mag((footX(a) - flatPoint[sp]) & flatNormal[sp]) <= tolS && mag((footX(b) - flatPoint[sp]) & flatNormal[sp]) <= tolS )
                            flat = sp;
                        break;
                    }
                    x.edges.push_back(feetEdge{a, b, flat});
                }
                mine.push_back(std::move(x));
            });
            for( const feetFace& x : feetFaces )
                for( const feetEdge& e : x.edges )
                {
                    const auto ins = pairAt.emplace(feetKey(e.a, e.b), label(pairs.size()));
                    if( ins.second ) pairs.push_back(feetPair{e.a, e.b, 0, 0, point::zero, 0, -1});
                    if( e.flat >= 0 ) pairs[ins.first->second].flat = e.flat;
                }
            const label nFeet = feetFaces.size();
            auto feetAt = [&](const label f) -> label       // (-1: not one of them)
            {
                const auto it = std::lower_bound(feetFaces.begin(), feetFaces.end(), f, [](const feetFace& x, const label y) { return x.f < y; });
                return it != feetFaces.end() && it->f == f ? label(it - feetFaces.begin()) : label(-1);
            };
            auto feetOf = [&](const label f) -> const poly& { return feetFaces[feetAt(f)].T; };
            const label nPairs = pairs.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nPairs < 64 ? 1 : threadBudget::requested()) schedule(dynamic, 16)
            # endif
            for( label k = 0; k < nPairs; ++k )
            {
                feetPair& p = pairs[k];
                const point wa = footX(p.a), wb = footX(p.b);
                const scalar len = mag(wa - wb);
                if( len < VSMALL ) { p.why = 2; continue; }
                const point m = 0.5*(wa + wb);
                // the edge's middle is off the wall: it runs across the corner, not along a wall
                if( mag(m - onLayeredWall(m)) <= max(0.05*len, 0.02*thickMax) ) { p.why = 7; continue; }
                // (two feet on sharp convex edges: the faces at that edge take the points of those edges between them)
                if( !noHair[p.a] && !noHair[p.b] && kf[p.a] >= 0 && kf[p.b] >= 0 ) { p.why = 8; continue; }
                // (an edge whose column's side lies in a flat boundary: the corner under it is the corner's
                // point in that plane, and the end face over it a face of that boundary. The nearest point
                // of a corner that crosses the plane at a slant lies inside the domain: the end face then
                // leaned in from the boundary, a wall face in the flow. Rotor 37 at the periodic planes,
                // 0.06 to 0.36 mm.)
                point E;
                label e = p.flat >= 0 ? cornerInPlane(wa, wb, p.flat, E) : label(-1);
                if( e < 0 ) e = cornerUnder(wa, wb, E);
                if( e < 0 ) { p.why = 3; continue; }
                // the corner lies within the edge's own length of its middle, which stands in the corner's opening
                // (In a corner sharper than about 50 degrees the two feet stand closer to each other
                // than to the corner: there the lines from the corner's point to the two feet must lie
                // on the walls, and the corner within four lengths. Rotor 37 with the blades through
                // the casing: a blade meets the casing at about 40 degrees on one side, and every face
                // along that side stayed across the corner. The feet must also stand on the corner's two
                // walls, one on each side of the plane midway between them: two feet on one wall whose
                // chord leaves the wall, round a trailing edge next to the blade's foot, have the corner
                // under them as well, and lines to it that lie on that wall.)
                const scalar dE = mag(m - E);
                if( dE > len )
                {
                    bool onWalls = dE <= 4*len && ((wa - E) & ceMid[e])*((wb - E) & ceMid[e]) < 0;
                    for( const point& x : {wa, wb} )
                    {
                        if( !onWalls ) break;
                        const point h = 0.5*(E + x);
                        if( mag(h - onLayeredWall(h)) > max(0.05*mag(E - x), 0.02*thickMax) ) onWalls = false;
                    }
                    if( !onWalls ) { p.why = 4; continue; }
                }
                if( ((m - E) & ceOut[e]) <= 0.3*dE ) { p.why = 5; continue; }
                if( mag(E - wa) < 0.05*len || mag(E - wb) < 0.05*len ) { p.why = 6; continue; }
                p.cand = 1; p.E = E;
            }
            // The points on the corner, as tokens: a foot that stands there already (a point of the
            // outer edge, 0 or more), or -1 - index of a point made now. One for every place: two
            // edges whose nearest point of the corner is the same end of one of its edges share it.
            std::map<std::array<scalar, 3>, label> cornerOf;
            // (the feet on the corner in boxes of some of their reach, so that a point is measured
            // against those beside it: each of thousands of points against thousands of feet took
            // longer than all else here)
            const scalar box = 8*tolOn;
            std::unordered_map<unsigned long long, std::vector<label>> feetIn;
            auto boxOf = [&](const scalar x) -> long long { return static_cast<long long>(std::floor(x/box)); };
            auto boxKey = [](const long long i, const long long j, const long long k) -> unsigned long long
            {
                return (static_cast<unsigned long long>(i & 0x1fffff) << 42) | (static_cast<unsigned long long>(j & 0x1fffff) << 21)
                     | static_cast<unsigned long long>(k & 0x1fffff);
            };
            for( const label i : cornerFeet )
            {
                const point x = footX(i);
                feetIn[boxKey(boxOf(x.x()), boxOf(x.y()), boxOf(x.z()))].push_back(i);
            }
            auto cornerToken = [&](const point& x) -> label
            {
                // (of the feet within reach the first)
                label foot = -1;
                const scalar r = 2.1*tolOn;
                for( long long bi = boxOf(x.x() - r); bi <= boxOf(x.x() + r); ++bi )
                    for( long long bj = boxOf(x.y() - r); bj <= boxOf(x.y() + r); ++bj )
                        for( long long bk = boxOf(x.z() - r); bk <= boxOf(x.z() + r); ++bk )
                        {
                            const auto it = feetIn.find(boxKey(bi, bj, bk));
                            if( it == feetIn.end() ) continue;
                            for( const label i : it->second )
                                if( mag(footX(i) - x) <= 2*tolOn ) { if( foot < 0 || i < foot ) foot = i; break; }
                        }
                if( foot >= 0 ) return capPoints[foot];
                const auto ins = cornerOf.emplace(std::array<scalar, 3>{{x.x(), x.y(), x.z()}}, label(cornerX.size()));
                if( ins.second ) { cornerX.push_back(x); cornerPt.push_back(-1); }
                return -1 - ins.first->second;
            };
            for( label k = 0; k < nPairs; ++k ) if( pairs[k].cand ) pairs[k].tok = cornerToken(pairs[k].E);
            // The corner's own way between two points on it: the ends of its edges from x1 to x2 that
            // the straight line misses by more than tolLine (none: the line is the way). false: no way
            // along the corner within three times the distance.
            // (ceAt: the edges at each of their ends, from ceBegin on, by the number of the surface's point)
            rawList<label> ceBegin;
            std::vector<label> ceAt;
            if( nFeet )
            {
                const label nCe = ceA.size();
                label nEnds = 0;
                for( label e = 0; e < nCe; ++e ) nEnds = max(nEnds, max(ceVa[e], ceVb[e]) + 1);
                fillList(ceBegin, nEnds + 2, label(0));
                for( label e = 0; e < nCe; ++e ) { ++ceBegin[ceVa[e] + 2]; ++ceBegin[ceVb[e] + 2]; }
                for( label v = 0; v < nEnds; ++v ) ceBegin[v + 2] += ceBegin[v + 1];
                ceAt.resize(2*nCe);
                for( label e = 0; e < nCe; ++e ) { ceAt[ceBegin[ceVa[e] + 1]++] = e; ceAt[ceBegin[ceVb[e] + 1]++] = e; }
            }
            auto cornerWay = [&](const point& x1, const point& x2, std::vector<point>& way) -> bool
            {
                way.clear();
                point q;
                const label e1 = cornerNear(x1, q), e2 = cornerNear(x2, q);
                if( e1 < 0 || e2 < 0 ) return false;
                if( e1 == e2 ) return true;
                const scalar limit = 3*mag(x2 - x1) + 2*tolLine;
                std::map<label, std::pair<scalar, label>> best;       // end of an edge -> its distance from x1 along the corner, the end before it
                std::map<label, point> where;
                std::set<std::pair<scalar, label>> open;
                auto relax = [&](const label v, const point& x, const scalar d, const label from)
                {
                    const auto it = best.find(v);
                    if( it != best.end() && it->second.first <= d ) return;
                    if( it != best.end() ) open.erase(std::make_pair(it->second.first, v));
                    best[v] = std::make_pair(d, from); where[v] = x;
                    open.insert(std::make_pair(d, v));
                };
                relax(ceVa[e1], ceA[e1], mag(x1 - ceA[e1]), -1);
                relax(ceVb[e1], ceB[e1], mag(x1 - ceB[e1]), -1);
                label endV = -1; scalar endD = GREAT;
                std::set<label> done;
                while( !open.empty() )
                {
                    const std::pair<scalar, label> top = *open.begin();
                    open.erase(open.begin());
                    const label v = top.second;
                    if( top.first > limit ) break;
                    if( !done.insert(v).second ) continue;
                    if( v == ceVa[e2] || v == ceVb[e2] )
                    {
                        const scalar total = top.first + mag(x2 - where[v]);
                        if( total < endD ) { endD = total; endV = v; }
                        continue;
                    }
                    for( label k = ceBegin[v]; k < ceBegin[v + 1]; ++k )
                    {
                        const label e = ceAt[k];
                        const bool fromA = ceVa[e] == v;
                        relax(fromA ? ceVb[e] : ceVa[e], fromA ? ceB[e] : ceA[e], top.first + mag(ceB[e] - ceA[e]), v);
                    }
                }
                if( endV < 0 || endD > limit ) return false;
                std::vector<point> all;
                for( label v = endV; v >= 0; v = best[v].second ) all.push_back(where[v]);
                all.push_back(x1);
                std::reverse(all.begin(), all.end());
                all.push_back(x2);
                std::vector<char> keep(all.size(), 0);
                std::function<void(label, label)> part = [&](const label i, const label j)
                {
                    if( j <= i + 1 ) return;
                    const vector ab = all[j] - all[i];
                    label far = -1; scalar farD = tolLine;
                    for( label k = i + 1; k < j; ++k )
                    {
                        const scalar u = max(scalar(0), min(scalar(1), ((all[k] - all[i]) & ab)/max(ab & ab, VSMALL)));
                        const scalar d = mag(all[k] - (all[i] + u*ab));
                        if( d > farD ) { farD = d; far = k; }
                    }
                    if( far < 0 ) return;
                    keep[far] = 1;
                    part(i, far); part(far, j);
                };
                part(0, label(all.size()) - 1);
                for( label k = 1; k + 1 < label(all.size()); ++k ) if( keep[k] ) way.push_back(all[k]);
                return true;
            };
            auto tokenX = [&](const label t) -> point { return t >= 0 ? footX(fid(t)) : cornerX[-1 - t]; };
            auto loopOf = [&](const poly& X) -> loop
            {
                loop Y;
                for( const label t : X ) Y.push_back(tokenX(t));
                return Y;
            };
            // The corner under the wall face of f, planned: the pieces on the walls and the end faces.
            // why: 1 no edge of the face runs across a corner and it has not two feet on one, 2 not two
            // points on the corner, 3 a piece without area, or none. ownCell: enough faces for a cell.
            struct edgeSplit { label u, v; poly mid; };     // the edge u v of the faces on the wall and at the ends takes the points mid, from u to v
            // flatEnd: nothing of the face is on the walls (see planFace); the end face that is the face and the other end together
            // alts: for each of splits, another edge of that piece that can take its points (none: no points)
            struct wedgePlan { std::vector<poly> pieces; std::vector<label> ends, endPair, endEdge; std::vector<edgeSplit> splits, alts; bool ownCell; label flatEnd; };
            auto idOfToken = [&](const label t) -> label { return t >= 0 ? fid(t) : t; };
            // First the face's points and the two on the corner (p, q in T; isE: a point made under an edge)
            auto planPoints = [&](const label f, wedgePlan& w, poly& T, std::vector<char>& isE, label& p, label& q, label& why) -> bool
            {
                w = wedgePlan(); w.ownCell = false; w.flatEnd = -1;
                T.clear(); isE.clear();
                const poly& F = feetOf(f);
                const label n = F.size();
                for( label k = 0; k < n; ++k )
                {
                    T.push_back(F[k]); isE.push_back(0);
                    const auto it = pairAt.find(feetKey(fid(F[k]), fid(F[(k + 1) % n])));
                    if( it == pairAt.end() || !pairs[it->second].cand ) continue;
                    const label E = pairs[it->second].tok;
                    T.push_back(E); isE.push_back(1);
                    w.ends.push_back(F[k]); w.ends.push_back(F[(k + 1) % n]); w.ends.push_back(E);
                    w.endPair.push_back(it->second);
                    // (the edge of the face itself between those two feet)
                    const poly& L = nf[f];
                    label at = -1;
                    for( size_t i = 0; i < L.size(); ++i )
                        if( fid(L[i]) == fid(F[k]) && fid(L[(i + 1) % L.size()]) == fid(F[(k + 1) % n]) ) { at = label(i); break; }
                    w.endEdge.push_back(at);
                }
                // its points on the corner: those under its edges, and feet that stand on the corner
                std::vector<label> J;
                const label m = T.size();
                for( label k = 0; k < m; ++k ) if( T[k] < 0 || onC[fid(T[k])] ) J.push_back(k);
                if( w.endPair.empty() && J.size() != 2 ) { why = 1; return false; }
                if( J.size() != 2 ) { why = 2; return false; }
                p = J[0]; q = J[1];
                // (two feet on the corner next to each other: an edge along it)
                if( w.endPair.empty() && (q - p < 2 || p + m - q < 2) ) { why = 1; return false; }
                return true;
            };
            // the points of the corner between the two (none: one point, or the line is the way)
            auto wayUnder = [&](const poly& T, const label p, const label q, std::vector<point>& way)
            {
                way.clear();
                if( T[p] != T[q] && !cornerWay(tokenX(T[p]), tokenX(T[q]), way) ) way.clear();
            };
            // Then the plan, with those points (as tokens, which are numbered one face after the other)
            auto planFace = [&](const label f, const poly& along, wedgePlan& w, label& why) -> bool
            {
                poly T;
                std::vector<char> isE;
                label p = -1, q = -1;
                if( !planPoints(f, w, T, isE, p, q, why) ) return false;
                const label m = T.size();
                // the two ways round the face from one of them to the other, each closed along the corner
                poly A, B;
                for( label k = p; k <= q; ++k ) A.push_back(T[k]);
                for( label k = q; k < m; ++k ) B.push_back(T[k]);
                for( label k = 0; k <= p; ++k ) B.push_back(T[k]);
                if( T[p] == T[q] )
                {
                    // (one point of the corner under both: the pieces meet in it)
                    A.pop_back(); B.pop_back();
                }
                else
                {
                    for( label k = label(along.size()) - 1; k >= 0; --k ) A.push_back(along[k]);
                    for( const label t : along ) B.push_back(t);
                }
                // A piece without width (its points in one line, within a hundredth of its length) is no
                // face: its normal means nothing, and the measures of the cell would be noise. Left out
                // alone, its edges would be in one face only and the cell open. So one of its edges
                // stands for it: that edge takes the piece's other points, in every face that has it (an
                // end face, the other piece, the pieces and the end face of the corner next to it), and
                // the cell is closed as before. Not an edge of the face itself (the column's faces do
                // not change): one to a point on the corner, the longest. Where a blade leaves through a
                // flat boundary, the feet on its rim there stand in one line with the corner's end; at
                // the foot of a blade's leading or trailing edge, the feet on that edge stand in one
                // line with the foot. (Rotor 37 at the published sizes: six faces.)
                std::set<std::pair<label, label>> topEdges;
                for( label i = 0; i < m; ++i )
                {
                    const label j = (i + 1) % m;
                    if( isE[i] || isE[j] ) continue;
                    const label a = idOfToken(T[i]), b = idOfToken(T[j]);
                    topEdges.insert(std::make_pair(min(a, b), max(a, b)));
                }
                for( const poly* Xp : {&A, &B} )
                {
                    const poly& X = *Xp;
                    if( X.size() < 3 ) continue;
                    const loop Y = loopOf(X);
                    const label nx = X.size();
                    label i0 = 0, i1 = 1; scalar longest = -1;
                    for( label i = 0; i < nx; ++i )
                        for( label j = i + 1; j < nx; ++j )
                            if( mag(Y[i] - Y[j]) > longest ) { longest = mag(Y[i] - Y[j]); i0 = i; i1 = j; }
                    if( longest < VSMALL ) { why = 3; return false; }
                    const vector ab = Y[i1] - Y[i0];
                    scalar width = 0;
                    for( label i = 0; i < nx; ++i )
                    {
                        const scalar u = max(scalar(0), min(scalar(1), ((Y[i] - Y[i0]) & ab)/(ab & ab)));
                        width = max(width, mag(Y[i] - (Y[i0] + u*ab)));
                    }
                    if( width > max(0.01*longest, 2*tolOn) ) { w.pieces.push_back(X); continue; }
                    // (An edge between whose ends the piece's other points lie, in their order round the
                    // piece: with them in it the edge is the same line. None such, the face itself runs
                    // out along the line and back, an edge of it over a foot between its ends, and the
                    // edge that takes the points does the same: a spike without area, as the face has.
                    // Rotor 37, where a blade leaves through a periodic plane: two feet on its rim there.)
                    label at = -1; scalar atLen = -1; bool atInOrder = false;
                    label at2 = -1; scalar at2Len = -1; bool at2InOrder = false;
                    for( label i = 0; i < nx; ++i )
                    {
                        const label a = idOfToken(X[i]), b = idOfToken(X[(i + 1) % nx]);
                        if( topEdges.count(std::make_pair(min(a, b), max(a, b))) ) continue;
                        const vector uv = Y[(i + 1) % nx] - Y[i];
                        const scalar len = mag(uv);
                        if( len < VSMALL ) continue;
                        const scalar slack = 2*tolOn/len + 1e-9;
                        bool inOrder = true; scalar last = 1;
                        for( label k = 1; k + 1 < nx && inOrder; ++k )
                        {
                            // (from the edge's end v back round the piece to its start u)
                            const scalar t = ((Y[(i + 1 + k) % nx] - Y[i]) & uv)/sqr(len);
                            if( t > last + slack || t < -slack ) inOrder = false;
                            last = min(last, t);
                        }
                        if( (inOrder && !atInOrder) || (inOrder == atInOrder && len > atLen) )
                        {
                            at2 = at; at2Len = atLen; at2InOrder = atInOrder;
                            atLen = len; at = i; atInOrder = inOrder;
                        }
                        else if( (inOrder && !at2InOrder) || (inOrder == at2InOrder && len > at2Len) ) { at2Len = len; at2 = i; at2InOrder = inOrder; }
                    }
                    if( list )
                    {
                        Info<< "CORNERFLAT width " << width << " longest " << longest << " edge " << at << " tokens";
                        for( const label t : X ) Info<< " " << t << tokenX(t);
                        Info<< nl;
                    }
                    if( at < 0 )
                    {
                        // (no such edge: a face however narrow, as it was, unless it has no area at all)
                        vector a; point c;
                        loopGeometry(Y, a, c);
                        if( mag(a) <= 1e-9*sqr(longest) ) { why = 3; return false; }
                        w.pieces.push_back(X);
                        continue;
                    }
                    // (and a second such edge: where pieces without width of two corners lie along one
                    // line, the feet going up and down it, the edge between them can take the points of
                    // one piece only)
                    for( const label e : {at, at2} )
                    {
                        edgeSplit sp;
                        sp.u = -1; sp.v = -1;
                        if( e >= 0 )
                        {
                            sp.u = X[e]; sp.v = X[(e + 1) % nx];
                            for( label i = 1; i + 1 < nx; ++i ) sp.mid.push_back(X[(e - i + nx) % nx]);
                        }
                        (e == at ? w.splits : w.alts).push_back(sp);
                        if( at2 == at ) break;
                    }
                    if( w.alts.size() < w.splits.size() ) { edgeSplit none; none.u = -1; none.v = -1; w.alts.push_back(none); }
                }
                if( w.pieces.empty() )
                {
                    // Nothing of the face on the walls: one point of the corner under two of its edges, on
                    // one side of it a single foot and on the other feet in one line with that point (a
                    // sliver of a face with two feet on a blade's leading or trailing edge, next to the
                    // edge's foot). There is no room under it: the face and one of its end faces together
                    // are the other end face. See the faces without room below.
                    if( w.endPair.size() == 2 && w.splits.size() == 1 && T[p] == T[q] )
                    {
                        const label su = idOfToken(w.splits[0].u), sv = idOfToken(w.splits[0].v);
                        for( label k = 0; k < 2; ++k )
                        {
                            label has = 0;
                            for( label j = 0; j < 3; ++j )
                            {
                                const label t = idOfToken(w.ends[3*k + j]);
                                if( t == su || t == sv ) ++has;
                            }
                            if( has == 2 ) w.flatEnd = k;
                        }
                        if( w.flatEnd >= 0 ) return true;
                    }
                    why = 3; return false;
                }
                if( w.endPair.empty() && w.pieces.size() < 2 ) { why = 3; return false; }
                w.ownCell = 1 + w.pieces.size() + w.endPair.size() >= 4;
                return true;
            };
            // The cell at the wall of group r as it is built: its faces. With mine, the corners that
            // are part of it are in: under those faces the pieces and the end faces stand for the wall
            // face (not an end face between two faces of the group: it is inside the cell). lid: the
            // face of f away from the wall.
            std::map<label, wedgePlan> mergedOf;
            auto wallCellLoops = [&](const label r, const label fNew, const wedgePlan* wNew, const bool mine, std::vector<loop>& out, loop& lid)
            {
                out.clear(); lid.clear();
                const bool single = mode[r] == 1;
                const label j1 = (single || nLay - core[r] - top[r] + 2 <= 1) ? nLay : min(max(core[r], label(1)), nLay);
                auto planOf = [&](const label m) -> const wedgePlan*
                {
                    if( !mine ) return nullptr;
                    if( m == fNew ) return wNew;
                    const auto it = mergedOf.find(m);
                    return it == mergedOf.end() ? nullptr : &it->second;
                };
                std::map<label, label> pairCount;
                for( const label m : members[r] )
                    if( const wedgePlan* w = planOf(m) ) for( const label p : w->endPair ) ++pairCount[p];
                for( const label m : members[r] )
                {
                    const poly& L = nf[m];
                    loop X;
                    if( const wedgePlan* w = planOf(m) )
                    {
                        for( const poly& piece : w->pieces ) out.push_back(loopOf(piece));
                        for( size_t k = 0; k < w->endPair.size(); ++k )
                            if( pairCount[w->endPair[k]] < 2 )
                                out.push_back(loop{tokenX(w->ends[3*k]), tokenX(w->ends[3*k + 1]), tokenX(w->ends[3*k + 2])});
                    }
                    else if( !(wedgeFace[m] && layerEdgeFansOblique_) )
                    {
                        for( const label v : L ) X.push_back(levelX(v, 0));
                        out.push_back(X);
                    }
                    X.clear();
                    for( label i = label(L.size()) - 1; i >= 0; --i ) X.push_back(levelX(L[i], j1));
                    out.push_back(X);
                    if( m == fNew ) lid = X;
                    for( size_t i = 0; i < L.size(); ++i )
                    {
                        const label g = nbrFace[m][i];
                        if( g >= 0 && capFace[g] && gRoot(g) == r ) continue;
                        const label u = L[i], v = L[(i + 1) % L.size()];
                        X.clear();
                        X.push_back(levelX(u, j1));
                        for( label j = j1; j >= 0; --j ) X.push_back(levelX(v, j));
                        for( label j = 0; j < j1; ++j ) X.push_back(levelX(u, j));
                        out.push_back(X);
                    }
                }
            };
            // (writes nothing: many threads ask)
            auto wallCellOf = [&](const label r) -> point
            {
                std::vector<loop> out; loop lid;
                wallCellLoops(r, -1, nullptr, false, out, lid);
                return shapeOf(out).centre;
            };
            // how far the wall face of f stands off the wall as it is, and the layers asked for there
            auto standsOff = [&](const label f, scalar& layers) -> scalar
            {
                vector a; point c;
                loopGeometry(loopOf(feetOf(f)), a, c);
                layers = (nfPatch[f] >= 0 && nfPatch[f] < label(thick.size()) && thick[nfPatch[f]] > 0) ? thick[nfPatch[f]] : thickMax;
                return mag(c - onLayeredWall(c));
            };
            // are the pieces on the wall, with their centres and the middle of each edge?
            auto piecesOnWall = [&](const wedgePlan& w, const scalar tolWall, scalar& value) -> bool
            {
                for( const poly& piece : w.pieces )
                {
                    const loop X = loopOf(piece);
                    vector a; point c;
                    loopGeometry(X, a, c);
                    value = mag(c - onLayeredWall(c));
                    if( value > tolWall ) return false;
                    for( size_t i = 0; i < X.size(); ++i )
                    {
                        const point m = 0.5*(X[i] + X[(i + 1) % X.size()]);
                        value = mag(m - onLayeredWall(m));
                        if( value > tolWall ) return false;
                    }
                }
                return true;
            };
            // Is the corner cell as planned one to make? why: 4 no volume, or a face that does not see
            // its centre, 5 a boundary face skewed, 6 a piece off the wall, 7 the face towards the column
            // over 75 degrees between the two centres, 8 that face skewed.
            auto wedgeFits = [&](const label f, const wedgePlan& w, const scalar off, point& centre, scalar& vol, label& why, scalar& value) -> bool
            {
                std::vector<loop> out;
                {
                    // the top: the wall face as it is, seen from the corner cell
                    const poly& F = feetOf(f);
                    loop X;
                    for( label k = label(F.size()) - 1; k >= 0; --k ) X.push_back(tokenX(F[k]));
                    out.push_back(X);
                }
                for( const poly& piece : w.pieces ) out.push_back(loopOf(piece));
                for( size_t k = 0; k < w.endPair.size(); ++k )
                    out.push_back(loop{tokenX(w.ends[3*k]), tokenX(w.ends[3*k + 1]), tokenX(w.ends[3*k + 2])});
                vector a0; point c0;
                loopGeometry(out[0], a0, c0);
                // (by the height of the centre over each face, not the pyramid's share of the volume: a
                // narrow piece on one wall is a small face of a sound cell)
                const cellShape q = shapeOf(out);
                centre = q.centre; vol = q.vol; value = q.worstHeight;
                if( q.vol <= 0 || q.worstHeight <= 0.05 )
                {
                    if( list )
                    {
                        Info<< "CORNERSHAPE vol " << q.vol << " centre " << q.centre << " pieces " << label(w.pieces.size()) << nl;
                        for( const loop& X : out )
                        {
                            vector a; point c;
                            loopGeometry(X, a, c);
                            Info<< "   face h " << (a & (c - q.centre))/max(mag(a), VSMALL) << " area " << mag(a) << " :";
                            for( const point& x : X ) Info<< " " << x;
                            Info<< nl;
                        }
                    }
                    why = 4; return false;
                }
                for( label k = 1; k < label(out.size()); ++k )
                {
                    value = boundarySkew(out[k], q.centre);
                    if( value > 3.2 ) { why = 5; return false; }
                }
                if( !piecesOnWall(w, max(0.3*off, 0.02*thickMax), value) ) { why = 6; return false; }
                // the face towards the column, between the two cells' centres
                const vector d = wallCellOf(gRoot(f)) - q.centre;
                const vector nTop = a0/max(mag(a0), VSMALL);
                const scalar dn = d & nTop;
                value = dn/max(mag(d), VSMALL);
                if( dn <= 0.2588*mag(d) ) { why = 7; return false; }
                const point x = q.centre + (((c0 - q.centre) & nTop)/dn)*d;
                vector sv = c0 - x;
                const scalar ms = mag(sv);
                if( ms > VSMALL )
                {
                    sv /= ms;
                    scalar fd = 0.2*mag(d) + VSMALL;
                    for( const point& y : out[0] ) fd = max(fd, mag(sv & (y - c0)));
                    value = ms/fd;
                    if( value > 3 ) { why = 8; return false; }
                }
                return true;
            };
            // Is the column's cell at the wall, with the corner under f part of it, one to build? Sound
            // (or no worse than it is without), its new boundary faces not skewed (or no more than its
            // wall face is), the pieces on the wall, and in a layered column the face towards the second
            // layer within 75 degrees of the line from the centre (or no further than it is). why: 14,
            // 15, 16, 17.
            auto mergedFits = [&](const label f, const wedgePlan& w, const scalar off, label& why, scalar& value) -> bool
            {
                const label r = gRoot(f);
                std::vector<loop> out0, out1; loop lid0, lid1;
                wallCellLoops(r, f, nullptr, true, out0, lid0);
                wallCellLoops(r, f, &w, true, out1, lid1);
                const cellShape q0 = shapeOf(out0), q1 = shapeOf(out1);
                value = q1.worstHeight;
                if( q1.vol <= 0 || (q1.worstHeight <= 0.05 && q1.worstHeight < q0.worstHeight - 1e-9) ) { why = 14; return false; }
                const scalar skew0 = boundarySkew(loopOf(feetOf(f)), q0.centre);
                for( const poly& piece : w.pieces )
                {
                    value = boundarySkew(loopOf(piece), q1.centre);
                    if( value > max(scalar(3.2), skew0) ) { why = 15; return false; }
                }
                for( size_t k = 0; k < w.endPair.size(); ++k )
                {
                    value = boundarySkew(loop{tokenX(w.ends[3*k]), tokenX(w.ends[3*k + 1]), tokenX(w.ends[3*k + 2])}, q1.centre);
                    if( value > max(scalar(3.2), skew0) ) { why = 15; return false; }
                }
                if( !piecesOnWall(w, max(0.3*off, 0.02*thickMax), value) ) { why = 16; return false; }
                if( mode[r] == 0 && lid1.size() >= 3 )
                {
                    vector a; point c;
                    loopGeometry(lid1, a, c);
                    const scalar cos1 = (a & (c - q1.centre))/max(mag(a)*mag(c - q1.centre), VSMALL);
                    const scalar cos0 = (a & (c - q0.centre))/max(mag(a)*mag(c - q0.centre), VSMALL);
                    value = cos1;
                    if( cos1 < 0.2588 && cos1 < cos0 - 1e-9 ) { why = 17; return false; }
                }
                return true;
            };
            // kind 1: a cell of its own, 2: part of the column's cell, 3: no room under the face, its wall
            // face a face of the corner cell under face host
            struct planned { label f; wedgePlan w; char kind; point centre; scalar vol; label host; };
            std::vector<planned> plans;
            label nLeftPoints = 0, nLeftShape = 0, nLeftFlake = 0;
            auto dumpFace = [&](const char* tag, const label f, const label why)
            {
                const poly& F = feetOf(f);
                const label n = F.size();
                Info<< tag << " f " << f << " why " << why << " mode " << label(mode[gRoot(f)]) << " n " << n;
                for( label k = 0; k < n; ++k )
                {
                    const label a = fid(F[k]), b = fid(F[(k + 1) % n]);
                    const auto it = pairAt.find(feetKey(a, b));
                    const point x = footX(a);
                    point at; scalar d2; label t2, r2;
                    octree_.findNearestSurfacePoint(at, d2, t2, r2, x);
                    Info<< " | " << x.x() << " " << x.y() << " " << x.z() << " r " << r2 << " o " << label(onC[a]) << " h " << label(noHair[a])
                        << " k " << label(kf[a] >= 0) << " y " << label(it == pairAt.end() ? -1 : label(pairs[it->second].why));
                    if( it != pairAt.end() && pairs[it->second].cand )
                    {
                        const point& E = pairs[it->second].E;
                        Info<< " E " << E.x() << " " << E.y() << " " << E.z();
                    }
                }
                Info<< endl;
            };
            auto listLeft = [&](const label f, const label why, const scalar value)
            {
                if( dump ) dumpFace("CORNERLEFTX", f, why);
                const poly& F = feetOf(f);
                point c0 = Zero;
                for( const label v0 : F ) c0 += tokenX(v0);
                c0 /= scalar(F.size());
                Info<< "CORNERLEFT " << c0 << " off " << mag(c0 - onLayeredWall(c0)) << " why " << why << " value " << value
                    << " mode " << label(mode[gRoot(f)]) << " feet";
                const label n = F.size();
                for( label k = 0; k < n; ++k )
                {
                    const label a = fid(F[k]), b = fid(F[(k + 1) % n]);
                    const auto it = pairAt.find(feetKey(a, b));
                    Info<< " " << (onC[a] ? "o" : "") << (noHair[a] ? "h" : "") << (kf[a] >= 0 ? "k" : "")
                        << label(it == pairAt.end() ? -1 : label(pairs[it->second].why))
                        << (it != pairAt.end() && pairs[it->second].cand ? "+" : "");
                }
                Info<< endl;
            };
            std::vector<std::pair<label, wedgePlan>> second, flats;
            std::map<label, label> whyOwn;
            // Every face is planned and measured on its own, together, but for the numbers of new points
            // on the corner: those are given out in between, in the order of the faces, and what is found is
            // taken in that order. (With the diagnostics on: one after the other.)
            colFine_.next("cols b: corners, planned and measured");
            // way, along: the corner's points between the face's two, and their tokens. kind: 0 not planned
            // (why), 1 a cell of its own, 2 no cell of its own (whyFit), 3 no room under the face, 9 a flake
            struct facePlan
            {
                label why = 0, whyFit = 0; char kind = 0;
                std::vector<point> way; poly along; wedgePlan w;
                scalar off = 0, vol = 0; point centre = Zero;
            };
            std::vector<facePlan> planOf;
            std::vector<label> toPlan;                      // faces with two points on a corner
            {
                std::vector<label> whyNot(nFeet, 0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nFeet < 512 ? 1 : threadBudget::requested()) schedule(dynamic, 256)
                # endif
                for( label k = 0; k < nFeet; ++k )
                {
                    wedgePlan w; poly T; std::vector<char> isE; label p = -1, q = -1;
                    planPoints(feetFaces[k].f, w, T, isE, p, q, whyNot[k]);
                }
                for( label k = 0; k < nFeet; ++k ) if( whyNot[k] != 1 ) toPlan.push_back(k);
                planOf.resize(toPlan.size());
                for( size_t k = 0; k < toPlan.size(); ++k ) planOf[k].why = whyNot[toPlan[k]];
            }
            const label nPlan = toPlan.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nPlan < 32 ? 1 : threadBudget::requested()) schedule(dynamic, 16) if( !list )
            # endif
            for( label k = 0; k < nPlan; ++k )
            {
                if( planOf[k].why ) continue;
                wedgePlan w; poly T; std::vector<char> isE; label p = -1, q = -1, why = 0;
                if( planPoints(feetFaces[toPlan[k]].f, w, T, isE, p, q, why) ) wayUnder(T, p, q, planOf[k].way);
            }
            for( facePlan& x : planOf ) for( const point& y : x.way ) x.along.push_back(cornerToken(y));
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nPlan < 32 ? 1 : threadBudget::requested()) schedule(dynamic, 8) if( !list )
            # endif
            for( label k = 0; k < nPlan; ++k )
            {
                facePlan& x = planOf[k];
                const label f = feetFaces[toPlan[k]].f;
                if( x.why || !planFace(f, x.along, x.w, x.why) ) continue;
                if( x.w.flatEnd >= 0 ) { x.kind = 3; continue; }
                scalar layers = 0, value = 0;
                x.off = standsOff(f, layers);
                // (a face that stands off the wall by under a tenth of the layers: the corner would be a flake)
                if( x.off < 0.1*layers ) { x.kind = 9; continue; }
                x.kind = x.w.ownCell && wedgeFits(f, x.w, x.off, x.centre, x.vol, x.whyFit, value) ? 1 : 2;
            }
            for( label k = 0; k < nPlan; ++k )
            {
                facePlan& x = planOf[k];
                const label f = feetFaces[toPlan[k]].f;
                if( x.kind == 0 ) { if( x.why > 1 ) { ++nLeftPoints; if( list ) listLeft(f, x.why, 0); } }
                else if( x.kind == 3 ) flats.push_back(std::make_pair(f, std::move(x.w)));
                else if( x.kind == 9 ) { ++nLeftFlake; if( list ) listLeft(f, 9, x.off); }
                else if( x.kind == 1 ) plans.push_back(planned{f, std::move(x.w), 1, x.centre, x.vol, -1});
                else { whyOwn[f] = x.w.ownCell ? x.whyFit : label(0); second.push_back(std::make_pair(f, std::move(x.w))); }
            }
            // Two corner cells with an end face between them: its angle between their centres. Over 75
            // degrees, the smaller of the two is no cell of its own.
            for( label pass = 0; pass < 20; ++pass )
            {
                std::vector<std::vector<std::pair<label, label>>> users(nPairs);       // plan, which of its ends
                for( size_t i = 0; i < plans.size(); ++i )
                    for( size_t k = 0; k < plans[i].w.endPair.size(); ++k )
                        users[plans[i].w.endPair[k]].push_back(std::make_pair(label(i), label(k)));
                label drop = -1;
                for( label p = 0; p < nPairs && drop < 0; ++p )
                {
                    if( users[p].size() != 2 ) continue;
                    const label i = users[p][0].first, j = users[p][1].first, k = users[p][0].second;
                    vector a; point c;
                    loopGeometry(loop{tokenX(plans[i].w.ends[3*k]), tokenX(plans[i].w.ends[3*k + 1]), tokenX(plans[i].w.ends[3*k + 2])}, a, c);
                    const vector d = plans[j].centre - plans[i].centre;
                    if( (d & a) > 0.2588*mag(d)*mag(a) ) continue;
                    drop = plans[i].vol < plans[j].vol ? i : j;
                }
                if( drop < 0 ) break;
                second.push_back(std::make_pair(plans[drop].f, plans[drop].w)); whyOwn[plans[drop].f] = 10;
                plans.erase(plans.begin() + drop);
            }
            // the corners that are no cells of their own: part of the column's cell, one after another
            // (each measured with those before it in its group)
            std::sort(second.begin(), second.end(), [](const std::pair<label, wedgePlan>& x, const std::pair<label, wedgePlan>& y) { return x.first < y.first; });
            struct pendingCorner { label f; wedgePlan w; label why; scalar value; };
            std::vector<pendingCorner> pending;
            // (the first corner of every group does not depend on any other: those together first)
            struct mergedFit { bool first = false, fits = false; label why = 0; scalar value = 0; };
            const label nSecond = second.size();
            std::vector<mergedFit> fitOf(nSecond);
            {
                std::set<label> groups;
                for( label k = 0; k < nSecond; ++k ) fitOf[k].first = groups.insert(gRoot(second[k].first)).second;
            }
            auto mergedFitOf = [&](const label k)
            {
                scalar layers = 0;
                const scalar off = standsOff(second[k].first, layers);
                fitOf[k].fits = mergedFits(second[k].first, second[k].second, off, fitOf[k].why, fitOf[k].value);
            };
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nSecond < 16 ? 1 : threadBudget::requested()) schedule(dynamic, 8)
            # endif
            for( label k = 0; k < nSecond; ++k ) if( fitOf[k].first ) mergedFitOf(k);
            for( label k = 0; k < nSecond; ++k )
            {
                const auto& fw = second[k];
                const label f = fw.first;
                if( !fitOf[k].first ) mergedFitOf(k);
                const label why = fitOf[k].why; const scalar value = fitOf[k].value;
                if( fitOf[k].fits )
                {
                    mergedOf[f] = fw.second;
                    plans.push_back(planned{f, fw.second, 2, Zero, 0, -1});
                    continue;
                }
                pending.push_back(pendingCorner{f, fw.second, 100*whyOwn[f] + why, value});
            }
            // A corner that is no cell by itself and cannot be part of its column's cell either: one
            // cell with the corner next to it, across an end face, where the two together pass what a
            // corner cell must (as wedgeFits), each of their faces towards a column included, and the
            // end faces towards other corner cells lie between the centres within 75 degrees. (In a
            // corner sharper than about 50 degrees the cells are long wedges side by side; the small
            // one under a triangle between two larger faces fails the 75 degrees towards them, and
            // the column's cell with such a wedge on it is no cell. Rotor 37 with the blades through
            // the casing.)
            colFine_.next("cols b: corners, shared cells");
            std::map<label, label> sharesWith;      // face -> a face whose corner cell it shares
            auto rootOf = [&](label f) -> label
            {
                for( auto it = sharesWith.find(f); it != sharesWith.end(); it = sharesWith.find(f) ) f = it->second;
                return f;
            };
            typedef std::vector<std::pair<label, const wedgePlan*>> cornerGroup;
            // the plans with an end face over each pair of feet, in their order (the plans are only added to
            // until the edges are checked, below)
            std::vector<std::vector<label>> plansAt(nPairs);
            for( size_t i = 0; i < plans.size(); ++i ) for( const label p : plans[i].w.endPair ) plansAt[p].push_back(i);
            auto groupFits = [&](const cornerGroup& ms, point& centre, scalar& vol, label& why, scalar& value) -> bool
            {
                std::map<label, label> pairCount;
                for( const auto& m : ms ) for( const label p : m.second->endPair ) ++pairCount[p];
                std::vector<loop> out;
                for( const auto& m : ms )
                {
                    // each face as it is, seen from the corner cell
                    const poly& F = feetOf(m.first);
                    loop X;
                    for( label k = label(F.size()) - 1; k >= 0; --k ) X.push_back(tokenX(F[k]));
                    out.push_back(X);
                }
                const label nTop = out.size();
                for( const auto& m : ms )
                {
                    const wedgePlan& w = *m.second;
                    for( const poly& piece : w.pieces ) out.push_back(loopOf(piece));
                    for( size_t k = 0; k < w.endPair.size(); ++k )
                        if( pairCount[w.endPair[k]] == 1 )
                            out.push_back(loop{tokenX(w.ends[3*k]), tokenX(w.ends[3*k + 1]), tokenX(w.ends[3*k + 2])});
                }
                const cellShape q = shapeOf(out);
                centre = q.centre; vol = q.vol; value = q.worstHeight;
                if( q.vol <= 0 || q.worstHeight <= 0.05 ) { why = 4; return false; }
                for( label k = nTop; k < label(out.size()); ++k )
                {
                    value = boundarySkew(out[k], q.centre);
                    if( value > 3.2 ) { why = 5; return false; }
                }
                for( const auto& m : ms )
                {
                    scalar layers = 0;
                    const scalar off = standsOff(m.first, layers);
                    if( !piecesOnWall(*m.second, max(0.3*off, 0.02*thickMax), value) ) { why = 6; return false; }
                }
                for( size_t i = 0; i < ms.size(); ++i )
                {
                    vector a0; point c0;
                    loopGeometry(out[i], a0, c0);
                    const vector d = wallCellOf(gRoot(ms[i].first)) - q.centre;
                    const vector nT = a0/max(mag(a0), VSMALL);
                    const scalar dn = d & nT;
                    value = dn/max(mag(d), VSMALL);
                    if( dn <= 0.2588*mag(d) ) { why = 7; return false; }
                    const point x = q.centre + (((c0 - q.centre) & nT)/dn)*d;
                    vector sv = c0 - x;
                    const scalar side = mag(sv);
                    if( side > VSMALL )
                    {
                        sv /= side;
                        scalar fd = 0.2*mag(d) + VSMALL;
                        for( const point& y : out[i] ) fd = max(fd, mag(sv & (y - c0)));
                        value = side/fd;
                        if( value > 3 ) { why = 8; return false; }
                    }
                }
                for( const auto& m : ms )
                {
                    const wedgePlan& w = *m.second;
                    for( size_t k = 0; k < w.endPair.size(); ++k )
                    {
                        if( pairCount[w.endPair[k]] != 1 ) continue;
                        for( const label i : plansAt[w.endPair[k]] )
                        {
                            const planned& pl = plans[i];
                            if( pl.kind != 1 ) continue;
                            bool member = false;
                            for( const auto& m2 : ms ) if( m2.first == pl.f ) { member = true; break; }
                            if( member ) continue;
                            vector a; point c;
                            loopGeometry(loop{tokenX(w.ends[3*k]), tokenX(w.ends[3*k + 1]), tokenX(w.ends[3*k + 2])}, a, c);
                            const vector d = pl.centre - q.centre;
                            value = (d & a)/max(mag(d)*mag(a), VSMALL);
                            if( (d & a) <= 0.2588*mag(d)*mag(a) ) { why = 10; return false; }
                        }
                    }
                }
                return true;
            };
            // Every corner that is left is measured with each group beside it first, together. That stands
            // until a corner joins a group at one of the same end faces: then it is measured again, in turn.
            // (joins: how many corners have joined so far; joinedAt: how many had when a group last changed
            // at that end face)
            struct sharing { label root; bool fits; point c; scalar v; label why; scalar value; label joins; };
            std::vector<std::vector<sharing>> tried(pending.size());
            std::vector<label> joinedAt(nPairs, 0);
            label joins = 0;
            std::map<label, std::vector<label>> groupPlans;         // a corner cell's first face -> its plans, in their order
            for( size_t i = 0; i < plans.size(); ++i ) if( plans[i].kind == 1 ) groupPlans[rootOf(plans[i].f)].push_back(i);
            auto measured = [&](const label root, const pendingCorner& pc) -> sharing
            {
                cornerGroup ms;
                for( const label i : groupPlans.find(root)->second ) ms.push_back(std::make_pair(plans[i].f, &plans[i].w));
                ms.push_back(std::make_pair(pc.f, &pc.w));
                sharing x{root, false, Zero, 0, 0, 0, joins};
                x.fits = groupFits(ms, x.c, x.v, x.why, x.value);
                return x;
            };
            auto stands = [&](const sharing& x, const pendingCorner& pc) -> bool
            {
                for( const label p : pc.w.endPair ) if( joinedAt[p] > x.joins ) return false;
                for( const label i : groupPlans.find(x.root)->second )
                    for( const label p : plans[i].w.endPair ) if( joinedAt[p] > x.joins ) return false;
                return true;
            };
            const label nPending = pending.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nPending < 8 ? 1 : threadBudget::requested()) schedule(dynamic, 4)
            # endif
            for( label n = 0; n < nPending; ++n )
                for( const label p : pending[n].w.endPair )
                    for( const label i : plansAt[p] )
                    {
                        if( plans[i].kind != 1 ) continue;
                        const label root = rootOf(plans[i].f);
                        bool have = false;
                        for( const sharing& x : tried[n] ) if( x.root == root ) have = true;
                        if( !have ) tried[n].push_back(measured(root, pending[n]));
                    }
            for( bool again = true; again && !pending.empty(); )
            {
                again = false;
                for( size_t n = 0; n < pending.size(); ++n )
                {
                    const label f = pending[n].f;
                    bool done = false;
                    for( size_t k = 0; k < pending[n].w.endPair.size() && !done; ++k )
                    {
                        const std::vector<label> beside(plansAt[pending[n].w.endPair[k]]);
                        for( size_t j = 0; j < beside.size() && !done; ++j )
                        {
                            if( plans[beside[j]].kind != 1 ) continue;
                            const label root = rootOf(plans[beside[j]].f);
                            size_t t = 0;
                            while( t < tried[n].size() && tried[n][t].root != root ) ++t;
                            if( t == tried[n].size() ) tried[n].push_back(measured(root, pending[n]));
                            else if( !stands(tried[n][t], pending[n]) ) tried[n][t] = measured(root, pending[n]);
                            const sharing x = tried[n][t];
                            if( !x.fits )
                            {
                                if( list ) Info<< "CORNERSHARE refused why " << x.why << " value " << x.value << " faces "
                                    << label(groupPlans[root].size() + 1) << endl;
                                continue;
                            }
                            std::vector<label>& group = groupPlans[root];
                            for( const label i : group ) { plans[i].centre = x.c; plans[i].vol = x.v; }
                            sharesWith[f] = root;
                            group.push_back(plans.size());
                            for( const label p : pending[n].w.endPair ) plansAt[p].push_back(plans.size());
                            plans.push_back(planned{f, pending[n].w, 1, x.c, x.v, -1});
                            ++joins;
                            for( const label i : group ) for( const label p : plans[i].w.endPair ) joinedAt[p] = joins;
                            done = true;
                        }
                    }
                    if( done ) { pending.erase(pending.begin() + n); tried.erase(tried.begin() + n); --n; again = true; }
                }
            }
            for( const pendingCorner& pc : pending )
            {
                ++nLeftShape;
                if( list ) listLeft(pc.f, pc.why, pc.value);
            }
            // The faces without room under them. Such a face stands in one plane with the end faces of
            // the corners on its two sides, and left as a wall face it kept those two corners apart:
            // their end faces met along one edge, four boundary faces at it, and one of the two corners
            // could not be made (Rotor 37 at the feet of the blades' leading and trailing edges: the
            // tent of a face in front of the edge stayed across the corner). Now the corner under the
            // face on the side of its longer end takes it: the face is a face between its column's
            // cell and that corner cell, its shorter end one between that cell and the corner cell on
            // its other side. Only where that corner is made, the face lies between the two cells'
            // centres within 75 degrees, and so does the shorter end. why: 18 no corner there, 19 and
            // 20 the angles.
            auto planWith = [&](const label pair, const label notF) -> label
            {
                for( const label i : plansAt[pair] ) if( plans[i].kind != 3 && plans[i].f != notF ) return i;
                return -1;
            };
            auto centreOfPlan = [&](const planned& pl) -> point
            {
                if( pl.kind == 1 ) return pl.centre;
                std::vector<loop> out; loop lid;
                wallCellLoops(gRoot(pl.f), -1, nullptr, true, out, lid);
                return shapeOf(out).centre;
            };
            for( const auto& fw : flats )
            {
                const label f = fw.first;
                const wedgePlan& w = fw.second;
                label why = 0; scalar value = 0;
                const label host = planWith(w.endPair[w.flatEnd], f);
                if( host < 0 ) why = 18;
                else
                {
                    const point ch = centreOfPlan(plans[host]);
                    const poly& F = feetOf(f);
                    loop X;
                    for( label k = label(F.size()) - 1; k >= 0; --k ) X.push_back(tokenX(F[k]));
                    vector a0; point c0;
                    loopGeometry(X, a0, c0);
                    const vector d = wallCellOf(gRoot(f)) - ch;
                    value = (d & a0)/max(mag(d)*mag(a0), VSMALL);
                    if( (d & a0) <= 0.2588*mag(d)*mag(a0) ) why = 19;
                    else
                    {
                        const label k = 1 - w.flatEnd;
                        const label other = planWith(w.endPair[k], f);
                        if( other >= 0 )
                        {
                            vector a; point c;
                            loopGeometry(loop{tokenX(w.ends[3*k]), tokenX(w.ends[3*k + 1]), tokenX(w.ends[3*k + 2])}, a, c);
                            const vector d2 = centreOfPlan(plans[other]) - ch;
                            value = (d2 & a)/max(mag(d2)*mag(a), VSMALL);
                            if( (d2 & a) <= 0.2588*mag(d2)*mag(a) ) why = 20;
                        }
                    }
                }
                if( why ) { ++nLeftPoints; if( list ) listLeft(f, why, value); continue; }
                plans.push_back(planned{f, w, 3, Zero, 0, plans[host].f});
            }
            if( list )
                for( const label f : outerFaces )
                {
                    // (a face that stands off the wall and was never looked at, or has no edge across a corner)
                    if( !capFace[f] ) continue;
                    poly T;
                    for( const label v : nf[f] ) if( T.empty() || fid(T.back()) != fid(v) ) T.push_back(v);
                    while( T.size() > 1 && fid(T.front()) == fid(T.back()) ) T.pop_back();
                    if( T.size() < 3 ) continue;
                    point c0 = Zero;
                    for( const label v : T ) c0 += tokenX(v);
                    c0 /= scalar(T.size());
                    const scalar off = mag(c0 - onLayeredWall(c0));
                    if( off < 0.2*thickMax ) continue;
                    const bool inT = feetAt(f) >= 0;
                    wedgePlan w; label why = 0;
                    if( inT )
                    {
                        poly T1, along; std::vector<char> isE; label p = -1, q = -1;
                        std::vector<point> way;
                        if( planPoints(f, w, T1, isE, p, q, why) ) wayUnder(T1, p, q, way);
                        for( const point& x : way ) along.push_back(cornerToken(x));
                        if( !why ) planFace(f, along, w, why);
                        if( why != 1 ) continue;
                    }
                    bool square = false, near = false;
                    for( const label v : nf[f] ) { if( squareHair[capIndex[v]] ) square = true; if( nearC[fid(v)] ) near = true; }
                    Info<< "CORNERSKIP " << c0 << " off " << off << " mode " << label(mode[gRoot(f)]) << " dead " << label(deadFace[f])
                        << " wedge " << label(wedgeFace[f]) << " block " << label(blockFace[f]) << " square " << label(square)
                        << " near " << label(near) << " inT " << label(inT) << " feet";
                    const label n = T.size();
                    for( label k = 0; k < n; ++k )
                    {
                        const label a = fid(T[k]), b = fid(T[(k + 1) % n]);
                        const auto it = pairAt.find(feetKey(a, b));
                        Info<< " " << (onC[a] ? "o" : "") << (noHair[a] ? "h" : "") << (kf[a] >= 0 ? "k" : "")
                            << label(it == pairAt.end() ? -1 : label(pairs[it->second].why));
                    }
                    Info<< endl;
                }
            colFine_.next("cols b: corners, edges checked");
            // No edge in more than two boundary faces, the new ones and the wall faces that stay. An end
            // face is a boundary face where the face on the other side of its edge keeps its wall
            // face. Where such a face lies between two faces whose corners are made, with one point of
            // the corner under both its edges, the two end faces meet along the edge from that point
            // to the foot between them, and so do the pieces beyond them: four boundary faces at one
            // edge, the space under the face in the middle a fin that stands on the wall (the mesh
            // check then calls the patch "multiply connected (shared edge)"; Rotor 37 coarse and at
            // the published sizes had one such edge each). One of the corners is then not made
            // either: the one whose face stands off the wall less. (Corners that are part of one cell
            // were measured together and go together.)
            // (The edges that take points, of the corners as they are made: an edge stands for a piece
            // without width, see planFace, in every face that has it. Where two pieces without width
            // would both be taken into one edge, the later of the two corners is not made: why 13.)
            typedef std::map<std::pair<label, label>, poly> splitMap;       // an edge by its two points, the smaller first -> the points between them
            auto splitsOf = [&](splitMap& sm) -> label
            {
                sm.clear();
                for( size_t i = 0; i < plans.size(); ++i )
                    for( size_t j = 0; j < plans[i].w.splits.size(); ++j )
                    {
                        bool placed = false;
                        for( const edgeSplit* sp : {&plans[i].w.splits[j], &plans[i].w.alts[j]} )
                        {
                            // (a face without room under it: its longer end is the one with the first edge)
                            if( sp->mid.empty() || (plans[i].kind == 3 && sp != &plans[i].w.splits[j]) ) continue;
                            const label a = idOfToken(sp->u), b = idOfToken(sp->v);
                            poly mid = sp->mid;
                            if( a > b ) std::reverse(mid.begin(), mid.end());
                            if( sm.emplace(std::make_pair(min(a, b), max(a, b)), mid).second ) { placed = true; break; }
                        }
                        if( !placed ) return label(i);
                    }
                return -1;
            };
            auto withSplits = [&](const splitMap& sm, const poly& X) -> poly
            {
                poly Y = X;
                if( sm.empty() ) return Y;
                // (an edge of a piece taken in may take the points of another: again, a few times)
                for( label round = 0; round < 4; ++round )
                {
                    poly Z; bool changed = false;
                    const label n = Y.size();
                    for( label i = 0; i < n; ++i )
                    {
                        Z.push_back(Y[i]);
                        const label a = idOfToken(Y[i]), b = idOfToken(Y[(i + 1) % n]);
                        const auto it = sm.find(std::make_pair(min(a, b), max(a, b)));
                        if( it == sm.end() ) continue;
                        changed = true;
                        if( a < b ) for( const label t : it->second ) Z.push_back(t);
                        else for( size_t k = it->second.size(); k-- > 0; ) Z.push_back(it->second[k]);
                    }
                    Y.swap(Z);
                    if( !changed ) break;
                }
                return Y;
            };
            label nLeftEdge = 0;
            splitMap edgeTakes;
            // The edges of the faces looked at that a corner may have a face at as well: both feet are a
            // corner's. Listed once, by their two feet. (All edges of all these faces were put into a map
            // again for every corner that was left out.)
            struct wallEdge
            {
                label a, b, f;
                bool operator<(const wallEdge& y) const { return a != y.a ? a < y.a : (b != y.b ? b < y.b : f < y.f); }
            };
            std::vector<wallEdge> wallEdges;
            if( !plans.empty() )
            {
                std::vector<char> ofCorner(nCap, 0);
                auto mark = [&](const poly& X) { for( const label t : X ) if( t >= 0 ) ofCorner[fid(t)] = 1; };
                for( const planned& pl : plans )
                {
                    mark(pl.w.ends);
                    for( const poly& piece : pl.w.pieces ) mark(piece);
                    for( const edgeSplit& sp : pl.w.splits ) mark(sp.mid);
                    for( const edgeSplit& sp : pl.w.alts ) mark(sp.mid);
                }
                gatherInOrder<wallEdge>(nFeet, wallEdges, [&](const label k, std::vector<wallEdge>& mine)
                {
                    const poly& F = feetFaces[k].T;
                    for( size_t i = 0; i < F.size(); ++i )
                    {
                        const label a = fid(F[i]), b = fid(F[(i + 1) % F.size()]);
                        if( ofCorner[a] && ofCorner[b] ) mine.push_back(wallEdge{min(a, b), max(a, b), feetFaces[k].f});
                    }
                });
                std::sort(wallEdges.begin(), wallEdges.end());
            }
            for( label pass = 0; pass <= nFeet; ++pass )
            {
                label drop = -1; scalar dropOff = GREAT; label dropWhy = 11;
                const label clash = splitsOf(edgeTakes);
                if( clash >= 0 )
                {
                    scalar layers = 0;
                    drop = clash; dropWhy = 13; dropOff = standsOff(plans[clash].f, layers);
                }
                else
                {
                    std::vector<label> usersOf(nPairs, 0);
                    for( const planned& pl : plans ) for( const label p : pl.w.endPair ) ++usersOf[p];
                    // an edge by its two points, and the plan with a boundary face at it
                    struct planEdge { label a, b, i; };
                    std::vector<planEdge> at;
                    auto note = [&](const label a, const label b, const label i) { at.push_back(planEdge{min(a, b), max(a, b), i}); };
                    // (a face as it will be: with the points its edges take, and then without the
                    // spikes and divided where it touches itself, as the faces are when they are made)
                    auto noteFace = [&](const poly& X, const label i)
                    {
                        const poly Q = withSplits(edgeTakes, X);
                        if( Q.size() == X.size() )
                        {
                            for( size_t k = 0; k < X.size(); ++k ) note(idOfToken(X[k]), idOfToken(X[(k + 1) % X.size()]), i);
                            return;
                        }
                        poly ids;
                        for( const label t : Q ) ids.push_back(idOfToken(t));
                        std::vector<poly> loops;
                        cleanLoops(ids, loops);
                        for( const poly& L : loops )
                            for( size_t k = 0; k < L.size(); ++k ) note(L[k], L[(k + 1) % L.size()], i);
                    };
                    for( size_t i = 0; i < plans.size(); ++i )
                    {
                        const wedgePlan& w = plans[i].w;
                        for( const poly& piece : w.pieces ) noteFace(piece, label(i));
                        for( size_t k = 0; k < w.endPair.size(); ++k )
                        {
                            if( usersOf[w.endPair[k]] != 1 ) continue;
                            noteFace(poly{w.ends[3*k], w.ends[3*k + 1], w.ends[3*k + 2]}, label(i));
                        }
                    }
                    // (with the wall faces that stay, of the faces looked at)
                    std::sort(at.begin(), at.end(), [](const planEdge& x, const planEdge& y)
                        { return x.a != y.a ? x.a < y.a : (x.b != y.b ? x.b < y.b : x.i < y.i); });
                    std::vector<label> made;
                    for( const planned& pl : plans ) made.push_back(pl.f);
                    std::sort(made.begin(), made.end());
                    for( size_t k = 0, end; k < at.size(); k = end )
                    {
                        end = k + 1;
                        while( end < at.size() && at[end].a == at[k].a && at[end].b == at[k].b ) ++end;
                        size_t n = end - k;
                        for( auto it = std::lower_bound(wallEdges.begin(), wallEdges.end(), wallEdge{at[k].a, at[k].b, -1});
                             it != wallEdges.end() && it->a == at[k].a && it->b == at[k].b; ++it )
                            if( !std::binary_search(made.begin(), made.end(), it->f) ) ++n;
                        if( n <= 2 ) continue;
                        for( size_t j = k; j < end; ++j )
                        {
                            scalar layers = 0;
                            const scalar off = standsOff(plans[at[j].i].f, layers);
                            if( off < dropOff ) { dropOff = off; drop = at[j].i; }
                        }
                    }
                }
                if( drop < 0 ) break;
                const label fDrop = plans[drop].f, rDrop = gRoot(fDrop);
                const bool part = plans[drop].kind == 2;
                if( list ) listLeft(fDrop, dropWhy, dropOff);
                ++nLeftEdge;
                plans.erase(plans.begin() + drop);
                if( part )
                {
                    mergedOf.erase(fDrop);
                    for( size_t i = plans.size(); i-- > 0; )
                        if( plans[i].kind == 2 && gRoot(plans[i].f) == rDrop )
                        {
                            if( list ) listLeft(plans[i].f, 12, 0);
                            ++nLeftEdge;
                            mergedOf.erase(plans[i].f);
                            plans.erase(plans.begin() + i);
                        }
                }
                // (a face without room under it goes with the corner that was to take it)
                for( bool again = true; again; )
                {
                    again = false;
                    for( size_t i = plans.size(); i-- > 0; )
                    {
                        if( plans[i].kind != 3 ) continue;
                        bool there = false;
                        for( const planned& pl : plans ) if( pl.kind != 3 && pl.f == plans[i].host ) { there = true; break; }
                        if( there ) continue;
                        if( list ) listLeft(plans[i].f, 12, 0);
                        ++nLeftEdge;
                        plans.erase(plans.begin() + i);
                        again = true;
                    }
                }
            }
            // the cells: the labels of the new ones follow those of the columns and of the closing cells
            std::sort(plans.begin(), plans.end(), [](const planned& x, const planned& y) { return x.f < y.f; });
            if( splitsOf(edgeTakes) >= 0 ) edgeTakes.clear();
            label nOwn = 0, nMerged = 0, nNoRoom = 0, nNoWidth = 0, nShared = 0;
            std::map<label, label> cellOfShared;
            for( const planned& pl : plans )
            {
                cornerWedge cw;
                cw.f = pl.f; cw.merged = pl.kind == 2;
                if( pl.kind == 1 )
                {
                    // (corners that share a cell: the first of them makes it)
                    const label root = rootOf(pl.f);
                    const auto it = cellOfShared.find(root);
                    if( it == cellOfShared.end() ) { cw.cell = nNewCells++; cellOfShared[root] = cw.cell; }
                    else { cw.cell = it->second; ++nShared; }
                }
                else cw.cell = pl.kind == 3 ? label(-1) : cellOf(pl.f, 0);
                for( const poly& piece : pl.w.pieces ) cw.pieces.push_back(withSplits(edgeTakes, piece));
                for( size_t k = 0; k < pl.w.endPair.size(); ++k )
                    cw.endFaces.push_back(withSplits(edgeTakes, poly{pl.w.ends[3*k], pl.w.ends[3*k + 1], pl.w.ends[3*k + 2]}));
                cw.endEdge = pl.w.endEdge;
                cw.endCell.assign(pl.w.endPair.size(), -1);
                cw.endJunction.assign(pl.w.endPair.size(), 0);
                nNoWidth += pl.w.splits.size();
                wedgeOf[cw.f] = wedges.size();
                wedges.push_back(cw);
                ++(pl.kind == 3 ? nNoRoom : (cw.merged ? nMerged : nOwn));
                if( dump ) dumpFace("CORNERMADE", cw.f, pl.kind);
                if( list )
                {
                    point c0 = Zero;
                    for( const label v0 : feetOf(cw.f) ) c0 += tokenX(v0);
                    c0 /= scalar(feetOf(cw.f).size());
                    Info<< "CORNER " << c0 << " off " << mag(c0 - onLayeredWall(c0)) << " kind " << label(pl.kind) << " vol " << pl.vol
                        << " pieces " << label(cw.pieces.size()) << " ends " << label(cw.endCell.size()) << " mode " << label(mode[gRoot(cw.f)]) << endl;
                }
            }
            // (a face without room under it: of the cell of the corner that takes it)
            for( size_t i = 0; i < plans.size(); ++i )
                if( plans[i].kind == 3 ) wedges[i].cell = wedges[wedgeOf[plans[i].host]].cell;
            {
                std::vector<std::vector<std::pair<label, label>>> users(nPairs);
                for( size_t i = 0; i < plans.size(); ++i )
                    for( size_t k = 0; k < plans[i].w.endPair.size(); ++k )
                        users[plans[i].w.endPair[k]].push_back(std::make_pair(label(i), label(k)));
                for( label p = 0; p < nPairs; ++p )
                {
                    if( users[p].size() != 2 ) continue;
                    wedges[users[p][0].first].endCell[users[p][0].second] = wedges[users[p][1].first].cell;
                    wedges[users[p][1].first].endCell[users[p][1].second] = wedges[users[p][0].first].cell;
                }
                if( dump )
                    for( size_t i = 0; i < plans.size(); ++i )
                        for( size_t k = 0; k < plans[i].w.endPair.size(); ++k )
                        {
                            if( users[plans[i].w.endPair[k]].size() == 2 ) continue;
                            const label f = plans[i].f;
                            const label e = plans[i].w.endEdge[k];
                            const label g = e >= 0 ? nbrFace[f][e] : label(-1);
                            Info<< "CORNEREND f " << f << " kind " << label(plans[i].kind) << " g " << g;
                            if( g >= 0 )
                            {
                                Info<< " cap " << label(capFace[g]) << " patch " << nfPatch[g];
                                if( capFace[g] )
                                    Info<< " dead " << label(deadFace[g]) << " wedge " << label(wedgeFace[g]) << " mode " << label(mode[gRoot(g)])
                                        << " inT " << label(feetAt(g) >= 0);
                            }
                            for( label j = 0; j < 3; ++j )
                            {
                                const point x = tokenX(plans[i].w.ends[3*k + j]);
                                Info<< " | " << x.x() << " " << x.y() << " " << x.z();
                            }
                            Info<< endl;
                        }
            }
            // The closing cell of a shallow junction next to such a corner. Where the edge at the end of
            // the corner lies in a flat boundary and one of its hairs stands square to the wall, the
            // wedge between the column and the boundary is a closing cell, and its wall face ran from
            // the two feet to the boundary across the corner like the face of the column did: a wall
            // face in the flow next to the corner cell, whose end face there was a wall face too.
            // (Rotor 37, where the corner of blade and hub leaves through a periodic plane: 0.17 mm.)
            // The closing cell follows the corner as well: on each wall a face from that hair's way
            // to the corner, as far as the corner's point in the boundary, which its face in the
            // boundary takes; and the corner cell's end face is the face between the two cells. Only
            // where the closing cell is then no worse than it was (its centre sees its faces, its
            // boundary faces not skewed, the new faces on the wall) and that end face lies between
            // the two centres within 75 degrees.
            label nJunctionCorners = 0;
            if( !junctionAt.empty() )
            {
                std::vector<label> usersOf(nPairs, 0);
                for( const planned& pl : plans ) for( const label p : pl.w.endPair ) ++usersOf[p];
                auto seamX = [&](const label i) -> point
                {
                    const label o = seamOwner[i];
                    return seamAlias[o] >= 0 ? levelX(seamAlias[o], 0) : seamFoot[o];
                };
                const scalar tiny = 1e-9*surfSize;
                auto put = [&](std::vector<loop>& faces, const std::vector<point>& pts) -> bool
                {
                    loop X;
                    for( const point& x : pts ) if( X.empty() || mag(x - X.back()) > tiny ) X.push_back(x);
                    while( X.size() > 1 && mag(X.front() - X.back()) <= tiny ) X.pop_back();
                    if( X.size() < 3 ) return false;
                    faces.push_back(X);
                    return true;
                };
                for( size_t i = 0; i < plans.size(); ++i )
                {
                    if( plans[i].kind == 3 ) continue;
                    const label f = plans[i].f;
                    const wedgePlan& w = plans[i].w;
                    for( size_t k = 0; k < w.endPair.size(); ++k )
                    {
                        const label e = w.endEdge[k];
                        if( usersOf[w.endPair[k]] != 1 || e < 0 ) continue;
                        const auto jc = junctionAt.find(junctionKey(f, e));
                        if( jc == junctionAt.end() ) continue;
                        const label g = nbrFace[f][e];
                        if( g < 0 || capFace[g] ) continue;
                        const label sp = nfPatch[g];
                        if( sp < 0 || sp >= nSurfPatches || !flatRegion[sp] ) continue;
                        const poly& L = nf[f];
                        const label u = L[e], v = L[(e + 1) % L.size()];
                        const label iu = capIndex[u], iv = capIndex[v];
                        const point Cu = P[u], Cv = P[v], Fu = levelX(u, 0), Fv = levelX(v, 0);
                        std::vector<point> A{Fu}, B{Fv};
                        if( squareHair[iu] ) { A.insert(A.end(), wallPath[iu].begin(), wallPath[iu].end()); A.push_back(seamX(iu)); }
                        if( squareHair[iv] ) { B.insert(B.end(), wallPath[iv].begin(), wallPath[iv].end()); B.push_back(seamX(iv)); }
                        const point Su = A.back(), Sv = B.back();
                        const label nA = A.size(), nB = B.size();
                        const label tokE = w.ends[3*k + 2];
                        const point E = tokenX(tokE);
                        label why = 0; scalar value = 0;
                        point C = Zero;
                        std::vector<point> way;
                        if( cornerInPlane(Su, Sv, sp, C) < 0 ) why = 1;
                        else if( !cornerWay(E, C, way) ) why = 2;
                        std::vector<loop> f0, f1;
                        label wall0a = 0, wall0b = 0, wall1a = 0, wall1b = 0;
                        if( !why )
                        {
                            // the closing cell as it is (as closingCellFits has it), and with the corner
                            put(f0, {Fu, Fv, Cv, Cu}); put(f0, {Cu, Cv, Sv, Su});
                            const label k0 = max(min(nA, nB) - 2, label(0));
                            wall0a = f0.size();
                            for( label j = 0; j < k0; ++j ) put(f0, {B[j], A[j], A[j + 1], B[j + 1]});
                            {
                                std::vector<point> X{B[k0]};
                                for( label j = k0; j < nA; ++j ) X.push_back(A[j]);
                                for( label j = nB - 1; j > k0; --j ) X.push_back(B[j]);
                                put(f0, X);
                            }
                            wall0b = f0.size();
                            put(f1, {Fu, Fv, Cv, Cu});
                            if( !put(f1, {Cu, Cv, Sv, C, Su}) ) why = 3;
                            wall1a = f1.size();
                            {
                                std::vector<point> X(A.begin(), A.end());
                                X.push_back(C);
                                for( size_t j = way.size(); j-- > 0; ) X.push_back(way[j]);
                                X.push_back(E);
                                put(f1, X);
                                X.clear();
                                X.push_back(B[0]); X.push_back(E);
                                for( const point& x : way ) X.push_back(x);
                                X.push_back(C);
                                for( label j = nB - 1; j >= 1; --j ) X.push_back(B[j]);
                                put(f1, X);
                            }
                            wall1b = f1.size();
                            if( wall1b == wall1a ) why = 3;
                            put(f1, {Fv, Fu, E});
                            for( std::vector<loop>* fs : {&f0, &f1} )
                            {
                                if( squareHair[iv] ) { std::vector<point> X{Cv}; X.insert(X.end(), B.begin(), B.end()); put(*fs, X); }
                                if( squareHair[iu] ) { std::vector<point> X{Fu, Cu}; for( label j = nA - 1; j >= 1; --j ) X.push_back(A[j]); put(*fs, X); }
                            }
                        }
                        if( !why )
                        {
                            const cellShape q0 = shapeOf(f0), q1 = shapeOf(f1);
                            value = q1.worstHeight;
                            if( q1.vol <= 0 || (q1.worstHeight <= 0.05 && q1.worstHeight < q0.worstHeight - 1e-9) ) why = 4;
                            scalar skew0 = boundarySkew(f0[1], q0.centre), off = 0;
                            for( label j = wall0a; j < wall0b; ++j )
                            {
                                skew0 = max(skew0, boundarySkew(f0[j], q0.centre));
                                vector a; point c;
                                loopGeometry(f0[j], a, c);
                                off = max(off, mag(c - onLayeredWall(c)));
                            }
                            if( !why )
                            {
                                value = boundarySkew(f1[1], q1.centre);
                                if( value > max(scalar(3.2), skew0) ) why = 5;
                            }
                            const scalar tolWall = max(0.3*off, 0.02*thickMax);
                            for( label j = wall1a; j < wall1b && !why; ++j )
                            {
                                value = boundarySkew(f1[j], q1.centre);
                                if( value > max(scalar(3.2), skew0) ) { why = 5; break; }
                                vector a; point c;
                                loopGeometry(f1[j], a, c);
                                value = mag(c - onLayeredWall(c));
                                if( value > tolWall ) { why = 6; break; }
                                for( size_t m = 0; m < f1[j].size(); ++m )
                                {
                                    const point x = 0.5*(f1[j][m] + f1[j][(m + 1) % f1[j].size()]);
                                    value = mag(x - onLayeredWall(x));
                                    if( value > tolWall ) { why = 6; break; }
                                }
                            }
                            if( !why )
                            {
                                vector a; point c;
                                loopGeometry(loop{Fu, Fv, E}, a, c);
                                const vector d = q1.centre - centreOfPlan(plans[i]);
                                value = (d & a)/max(mag(d)*mag(a), VSMALL);
                                if( (d & a) <= 0.2588*mag(d)*mag(a) ) why = 7;
                            }
                        }
                        if( list )
                            Info<< "JUNCTIONCORNER " << 0.5*(Fu + Fv) << " why " << why << " value " << value << " E " << E << " C " << C
                                << " square " << label(squareHair[iu]) << label(squareHair[iv]) << endl;
                        if( why ) continue;
                        poly toks;
                        toks.push_back(tokE);
                        for( const point& x : way ) toks.push_back(cornerToken(x));
                        toks.push_back(cornerToken(C));
                        junctionCorner[junctionKey(f, e)] = toks;
                        wedges[i].endCell[k] = jc->second;
                        wedges[i].endJunction[k] = 1;
                        ++nJunctionCorners;
                    }
                }
            }
            if( nJunctionCorners )
                Info<< "Offset layers: " << nJunctionCorners << " closing cells at shallow junctions next to such a corner follow the"
                    << " corner as well, to where it leaves through the flat boundary" << endl;
            if( nShared )
                Info<< "Offset layers: " << nShared << " of the corner cells are one cell with the corner cell next to them"
                    << " (too small or too skewed alone)" << endl;
            if( nNoRoom )
                Info<< "Offset layers: " << nNoRoom << " wall faces between two such corners have no room under them (their feet stand in"
                    << " one plane with the corner): each is a face inside the mesh now, between its column's cell and the corner cell next to it" << endl;
            if( !wedges.empty() || nLeftPoints || nLeftShape || nLeftEdge )
                Info<< "Offset layers: " << nOwn + nMerged << " wall faces that ran across a sharp concave edge between two walls,"
                    << " with feet on both, follow the edge now: " << nOwn << " have a corner cell under them, and under " << nMerged
                    << " the corner is part of the column's cell; " << nLeftPoints + nLeftShape + nLeftEdge << " such faces stay across the corner ("
                    << nLeftPoints << " have not two points on the corner, " << nLeftShape << " whose cell would not be valid, "
                    << nLeftEdge << " whose corner would meet another's along one edge of the wall), and "
                    << nLeftFlake << " that stand off the wall by under a tenth of the layers (boundaryLayers/cornerCells)" << endl;
            if( nNoWidth )
                Info<< "Offset layers: " << nNoWidth << " pieces of those faces on the wall have no width (their points lie in one line):"
                    << " no face is made of such a piece, an edge next to it takes its points" << endl;
        }

        colFine_.stop();
        colSub_.next("cols b: side faces prep");
        // the side faces of a column at one edge of its cap face
        outerValues<label> capWallPatch(outerAt, nOuter, -1);
        for( const label f : outerFaces ) if( capFace[f] ) capWallPatch[f] = nfPatch[f];
        // (the points of the corners, of the seams and of the ways along the wall: see otherPoints)
        for( size_t k = 0; k < cornerX.size(); ++k ) otherPoints.push_back(otherPoint{&cornerPt[k], cornerX[k]});
        std::vector<label> seamNumber(nCap, -1), pathNumber(nCap, -1);
        std::vector<poly> pathPoint_(nCap);
        for( label i = 0; i < nCap; ++i )
        {
            if( !squareHair[i] ) continue;
            const label o = seamOwner[i];
            if( seamAlias[o] < 0 && seamNumber[o] < 0 )
            {
                seamNumber[o] = otherPoints.size();
                otherPoints.push_back(otherPoint{&seamPoint_[o], seamFoot[o]});
            }
            pathNumber[i] = otherPoints.size();
            pathPoint_[i].assign(wallPath[i].size(), -1);
            for( size_t k = 0; k < wallPath[i].size(); ++k ) otherPoints.push_back(otherPoint{&pathPoint_[i][k], wallPath[i][k]});
        }
        // the point on the seam of a square hair (closing cells at shallow junctions)
        auto seamLabel = [&](const label i) -> label
        {
            const label o = seamOwner[i];
            if( seamAlias[o] >= 0 ) return lp(seamAlias[o], 0);
            return madePoint(seamPoint_[o], seamFoot[o], seamNumber[o]);
        };
        // a hair's way along the wall from its foot to the seam, as points of the mesh: its foot, the
        // points of wallPath (made when a face first uses them), its point on the seam. A hair kept in
        // the boundary: its foot alone.
        auto wallWay = [&](const label v) -> poly
        {
            const label i = capIndex[v];
            poly X;
            X.push_back(lp(v, 0));
            if( !squareHair[i] ) return X;
            for( size_t k = 0; k < wallPath[i].size(); ++k ) X.push_back(madePoint(pathPoint_[i][k], wallPath[i][k], pathNumber[i] + label(k)));
            X.push_back(seamLabel(i));
            return X;
        };
        // at each square hair: the closing cell of the edge that arrives at its point and of the one
        // that leaves it, and the wall's patch there
        std::vector<label> junctionIn(nCap, -1), junctionOut(nCap, -1), junctionPatch(nCap, -1);
        auto junctionAtHair = [&](const label hair, const label cell, const label patch, const bool in)
        {
            if( block_ ) { block_->junctions.push_back(columnBlock::hairSide{hair, cell, patch, in}); return; }
            (in ? junctionIn : junctionOut)[hair] = cell;
            junctionPatch[hair] = patch;
        };
        // ---- gradual retraction: the side between two columns is one face over the layers for which
        // both cells stay the same. A point of a hair between the ends of such a face is in it only
        // where it is a corner of another face: a level at which a column round that hair has a face
        // between two of its cells. (With every point of both hairs in, the face has points in one
        // line along two opposite sides and none of its points sees all the others off its own line:
        // the mesh check's face-tet test fails it, and the face-tet repair then divided 27 000 such
        // faces into triangles round a point, 1.8 million faces beside the wall on a propeller.) Every
        // level counts at a hair with anything else at it than ordinary columns side by side: a wedge
        // or block of a fan, a corner cell, a face without a column, the boundary beside it, a hair
        // kept in a wall. The side is divided where both hairs have such a point, see spanFaces.
        const bool hairMask = layerRetractRatio_ > 1 && nLay < 63;
        std::vector<unsigned long long> hairNeed;
        if( hairMask )
        {
            const unsigned long long all = ~0ULL;
            hairNeed.assign(nCap, 0ULL);
            auto plainFace = [&](const label f) -> bool
            {
                const label r = gRoot(f);
                if( (mode[r] != 0 && mode[r] != 1) || deadFace[f] || wedgeOf.count(f) ) return false;
                for( const label m : members[r] ) if( wedgeFace[m] || blockFace[m] ) return false;
                return true;
            };
            for( label i = 0; i < nCap; ++i )
                if( squareHair[i] || keptInWall[i] >= 0 || onWall[i] || noHair[i] || bent[i] ) hairNeed[i] = all;
            for( const auto& kv : fanAt )
                if( kv.first >= 0 && kv.first < label(capIndex.size()) && capIndex[kv.first] >= 0 ) hairNeed[capIndex[kv.first]] = all;
            for( const label f : outerFaces )
            {
                if( !capFace[f] ) continue;
                const poly& L = nf[f];
                unsigned long long bits = all;
                if( plainFace(f) && !hasCuts(gRoot(f)) )
                {
                    bits = 0ULL;
                    for( label k = 1; k < nLay; ++k ) if( cellOf(f, k) != cellOf(f, k - 1) ) bits |= (1ULL << k);
                }
                for( size_t i = 0; i < L.size(); ++i )
                {
                    const label g = nbrFace[f][i];
                    const unsigned long long b = (g < 0 || !capFace[g] || !plainFace(g)) ? all : bits;
                    hairNeed[capIndex[L[i]]] |= b;
                    hairNeed[capIndex[L[(i + 1) % L.size()]]] |= b;
                }
            }
        }
        auto needAt = [&](const label v, const label k) -> bool
        {
            return !hairMask || ((hairNeed[capIndex[v]] >> k) & 1ULL);
        };
        // the side between the hairs of u and v from level j0 to level j1, same way round as a strip:
        // divided at every level between at which both hairs have a point that is a corner of another
        // face (the points are there on both sides, as for a strip), each part with the points that
        // only one of its hairs needs. (Two faces along a diagonal where both hairs had such points
        // were tried first: on a pinched column the part along one hair looked away from the cell's
        // centre, 196 cells on a propeller, and the final repair merged or absorbed them.)
        auto spanFaces = [&](const label u, const label v, const label j0, const label j1, std::vector<poly>& out)
        {
            out.clear();
            label a = j0;
            while( a < j1 )
            {
                label b = a + 1;
                while( b < j1 && !(needAt(u, b) && needAt(v, b)) ) ++b;
                poly q;
                q.push_back(lp(u, b)); q.push_back(lp(v, b));
                for( label k = b - 1; k > a; --k ) if( needAt(v, k) ) q.push_back(lp(v, k));
                q.push_back(lp(v, a)); q.push_back(lp(u, a));
                for( label k = a + 1; k < b; ++k ) if( needAt(u, k) ) q.push_back(lp(u, k));
                q = compact(q);
                if( q.size() >= 3 ) out.push_back(q);
                a = b;
            }
        };
        // (scratch lists of the faces below, kept from face to face, a set for each thread)
        static thread_local std::vector<poly> sidePartsS, sideLoopsS, loopsS;
        static thread_local poly levS;
        auto sideFaces = [&](const label f, const size_t i, const label wallPatch)
        {
            const label u = nf[f][i], v = nf[f][(i + 1) % nf[f].size()];
            const bool fLayered = layered(f);
            const label g = nbrFace[f][i];
            const bool toColumn = g >= 0 && capFace[g];
            // A missing cap can bridge two opposite layered patches.
            // Its patch describes neither exposed side reliably. Take
            // the side's patch from the two feet of this column, keeping
            // the usual treatment for a side in an unlayered wall.
            label sidePatch = g >= 0 ? nfPatch[g] : wallPatch;
            if( !surface.partCap.empty() && !toColumn && sidePatch >= 0
             && sidePatch < nSurfPatches && layeredRegion[sidePatch] )
            {
                const point foot = 0.5*(W[root(capIndex[u])] + W[root(capIndex[v])]);
                point q; scalar d2; label t, r;
                octree_.findNearestSurfacePoint(q, d2, t, r, foot, 10, true, &layeredRegion);
                if( r >= 0 && t >= 0 && surface.partLimit(q, t, thick[r]) < thick[r] ) sidePatch = r;
            }
            if( !toColumn && !junctionAt.empty() )
            {
                const auto jc = junctionAt.find(junctionKey(f, label(i)));
                if( jc != junctionAt.end() )
                {
                    // A closing cell at a shallow junction. The column's side is inside the mesh,
                    // between the column's cells and the closing cell (which has the higher label);
                    // the closing cell's own faces follow: in the flat boundary, on the wall, and at
                    // each square hair (made after all the sides, when both cells at the hair are known).
                    const label wc = jc->second;
                    const label iu = capIndex[u], iv = capIndex[v];
                    std::vector<poly> loops;
                    if( !fLayered )
                    {
                        poly q;
                        q.push_back(lp(u, nLay));
                        for( label j = nLay; j >= 0; --j ) q.push_back(lp(v, j));
                        for( label j = 0; j < nLay; ++j ) q.push_back(lp(u, j));
                        cleanLoops(q, loops);
                        for( const poly& w : loops ) addFace(w, cellOf(f, 0), wc, -1);
                    }
                    else
                        for( label j = 0; j < nLay; ++j )
                        {
                            loops.clear();
                            cleanLoops(poly{lp(u, j + 1), lp(v, j + 1), lp(v, j), lp(u, j)}, loops);
                            for( const poly& w : loops ) addFace(w, cellOf(f, j), wc, -1);
                        }
                    // in the flat boundary: along the edge, down the second hair if it is kept in the
                    // boundary (every level: the column's side has them), along the seam, up the first
                    // (next to a corner between two walls that it follows, see junctionCorner: the
                    // corner's points from the one under the edge to the one in the boundary)
                    poly corner;
                    {
                        const auto jx = junctionCorner.find(junctionKey(f, label(i)));
                        if( jx != junctionCorner.end() )
                            for( const label t : jx->second ) corner.push_back(t >= 0 ? lp(t, 0) : cornerLabel(-1 - t));
                    }
                    poly inFlat;
                    inFlat.push_back(u); inFlat.push_back(v);
                    if( !squareHair[iv] ) for( label j = nLay - 1; j >= 1; --j ) inFlat.push_back(lp(v, j));
                    inFlat.push_back(squareHair[iv] ? seamLabel(iv) : lp(v, 0));
                    if( !corner.empty() ) inFlat.push_back(corner.back());
                    inFlat.push_back(squareHair[iu] ? seamLabel(iu) : lp(u, 0));
                    if( !squareHair[iu] ) for( label j = 1; j < nLay; ++j ) inFlat.push_back(lp(u, j));
                    loops.clear();
                    cleanLoops(inFlat, loops);
                    for( const poly& w : loops ) addFace(w, wc, -1, nfPatch[g]);
                    // on the wall: from the feet to the seam, a face between each pair of pieces of the
                    // two hairs' ways along the wall, the last one taking what is left of the longer way
                    // (the faces closingCellFits measured)
                    const poly A = wallWay(u), B = wallWay(v);
                    const label nA = A.size(), nB = B.size();
                    const label k0 = max(min(nA, nB) - 2, label(0));
                    if( !corner.empty() )
                    {
                        // on each wall: that hair's way, the corner back from the boundary to the point under the edge
                        poly onU(A), onV;
                        for( size_t k = corner.size(); k-- > 0; ) onU.push_back(corner[k]);
                        onV.push_back(B[0]);
                        for( const label x : corner ) onV.push_back(x);
                        for( label j = nB - 1; j >= 1; --j ) onV.push_back(B[j]);
                        for( const poly* q : {&onU, &onV} )
                        {
                            loops.clear();
                            cleanLoops(*q, loops);
                            for( const poly& w : loops )
                            {
                                point c = Zero;
                                for( const label x : w ) c += placeOf(x);
                                c /= scalar(w.size());
                                point at; scalar d2; label t2, r2;
                                octree_.findNearestSurfacePoint(at, d2, t2, r2, c);
                                addFace(w, wc, -1, (r2 >= 0 && r2 < nSurfPatches && (layeredRegion[r2] || gapPartner[r2] || besideLayered[r2])) ? r2 : wallPatch);
                            }
                        }
                    }
                    else
                    for( label k = 0; k <= k0; ++k )
                    {
                        poly onWall_;
                        if( k < k0 ) onWall_ = poly{B[k], A[k], A[k + 1], B[k + 1]};
                        else
                        {
                            onWall_.push_back(B[k0]);
                            for( label j = k0; j < nA; ++j ) onWall_.push_back(A[j]);
                            for( label j = nB - 1; j > k0; --j ) onWall_.push_back(B[j]);
                        }
                        loops.clear();
                        cleanLoops(onWall_, loops);
                        for( const poly& w : loops ) addFace(w, wc, -1, wallPatch);
                    }
                    if( squareHair[iv] ) junctionAtHair(iv, wc, wallPatch, true);
                    if( squareHair[iu] ) junctionAtHair(iu, wc, wallPatch, false);
                    return;
                }
            }
            if( toColumn && (g < f || gRoot(g) == gRoot(f)) ) return;   // made from the other side, or inside a group
            if( toColumn && blockOutline.count(gRoot(g)) ) return;        // made with the block's outline
            if( toColumn && !fLayered && !layered(g) )
            {
                // two single cells: one face with every point of the two hairs
                // (with gradual retraction: with the points that are a corner of another face, see spanFaces)
                // (one face as ever, with gradual retraction without the points nothing else uses. Divided
                // where both hairs keep a point, as a side between two columns is, the side between a cone
                // and a cell without layers at a wing tip's trailing edge was 12 strips of 1e-9 to 1e-7 m2
                // that looked away from the cell's centre: 8 invalid cells, one whole column absorbed.)
                std::vector<poly> parts;
                {
                    poly q;
                    q.push_back(lp(u, nLay));
                    for( label j = nLay; j >= 0; --j ) if( j == nLay || j == 0 || needAt(v, j) ) q.push_back(lp(v, j));
                    for( label j = 0; j < nLay; ++j ) if( j == 0 || needAt(u, j) ) q.push_back(lp(u, j));
                    q = compact(q);
                    if( q.size() >= 3 ) parts.push_back(std::move(q));
                }
                const label ca = cellOf(f, 0), cb = cellOf(g, 0);
                if( ca == cb ) return;              // two open faces of one grid cell
                for( size_t k = 0; k < parts.size(); ++k )
                {
                    poly& q = parts[k];
                    if( k == 0 ) q = withKnifePoints(q);
                    if( ca < cb ) addFace(q, ca, cb, -1);
                    else { std::reverse(q.begin(), q.end()); addFace(q, cb, ca, -1); }
                }
                return;
            }
            if( layerJoinFailedColumns_ && !toColumn && !fLayered )
            {
                // A cell without layers whose side lies on the boundary: one face with every point of the
                // two hairs, not a strip per layer. (The strips are as low as the layers, on a cell as high
                // as the whole stack: wall faces far to the side of the cell's centre, which the mesh check
                // refuses as skewed; the final repair then removed the cell and left a lump of wall.)
                poly q;
                q.push_back(lp(u, nLay));
                for( label j = nLay; j >= 0; --j ) q.push_back(lp(v, j));
                for( label j = 0; j < nLay; ++j ) q.push_back(lp(u, j));
                q = compact(q);
                if( q.size() < 3 ) return;
                q = withKnifePoints(q);
                label sp = sidePatch;
                bool inWall = false;
                {
                    // (between two hairs kept in a wall without layers, or one such hair and a point that is its
                    // own foot on that wall: part of that wall)
                    const label iu = capIndex[u], iv = capIndex[v];
                    const label ju = keptInWall[iu] >= 0 ? keptInWall[iu] : (onWall[iu] ? wallOf[iu] : label(-1));
                    const label jv = keptInWall[iv] >= 0 ? keptInWall[iv] : (onWall[iv] ? wallOf[iv] : label(-1));
                    if( ju >= 0 && ju == jv && (keptInWall[iu] >= 0 || keptInWall[iv] >= 0) ) { sp = ju; inWall = true; }
                }
                if( sp >= 0 && sp < nSurfPatches && flatRegion[sp] )
                {
                    const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                    for( const label w : q )
                        if( mag((placeOf(w) - flatPoint[sp]) & flatNormal[sp]) > tolS ) { sp = wallPatch; break; }
                }
                // (only where the side becomes a piece of the layered wall itself, or of a wall without layers
                // that its hairs are kept in. In a flat side plane the strips stay, as beside them: one face
                // there set the final repair off on a cylinder between two planes, 124 merges where 16 had
                // done, max non-orthogonality 78.8 -> 80.7. In a wall the hairs are kept in, as strips: those at
                // the top and the bottom of a cell as high as the whole stack lay far to the side of its centre,
                // skewness 15 to 20, and the final repair took the cell into the wall: a sphere through a curved
                // far field at 101 degrees, 12 layers, 3 of the 4 places its first pass could not keep.)
                if( sp == wallPatch || inWall )
                {
                    std::vector<poly> loops;
                    if( layerEdgeFansOblique_ ) cleanLoops(q, loops);
                    else loops.push_back(q);
                    for( const poly& w : loops ) addFace(w, cellOf(f, 0), -1, sp);
                    return;
                }
            }
            for( label j = 0, jTo = 0; j < nLay; j = jTo + 1 )
            {
                // (with gradual retraction: one face for the layers over which the two cells stay the
                // same, with every point of the two hairs, not a strip for each layer between two first
                // cells that both take several)
                jTo = j;
                if( toColumn && layerRetractRatio_ > 1 )
                {
                    const label ca = cellOf(f, j), cb = cellOf(g, j);
                    while( jTo + 1 < nLay && cellOf(f, jTo + 1) == ca && cellOf(g, jTo + 1) == cb ) ++jTo;
                }
                std::vector<poly>& parts = sidePartsS;
                parts.clear();
                if( jTo == j )
                {
                    poly q0 = compact(poly{lp(u, j + 1), lp(v, j + 1), lp(v, j), lp(u, j)});
                    if( q0.size() >= 3 ) parts.push_back(std::move(q0));
                }
                else spanFaces(u, v, j, jTo + 1, parts);
                if( parts.empty() ) continue;
                // (beside a fan in blocks hairs meet: no point twice in a face; a face pinched in a point is two)
                std::vector<poly>& loops = sideLoopsS;
                loops.clear();
                for( size_t k = 0; k < parts.size(); ++k )
                {
                    // (the feet are in the first part only)
                    if( j == 0 && k == 0 && !knifeT.empty() ) parts[k] = withKnifePoints(parts[k]);
                    if( layerEdgeFansOblique_ ) cleanLoops(std::move(parts[k]), loops);
                    else loops.push_back(std::move(parts[k]));
                }
                for( poly& q : loops )
                if( toColumn )
                {
                    const label ca = cellOf(f, j), cb = cellOf(g, j);
                    if( ca == cb ) continue;
                    if( ca < cb ) addFace(std::move(q), ca, cb, -1);
                    else { std::reverse(q.begin(), q.end()); addFace(std::move(q), cb, ca, -1); }
                }
                else
                {
                    // the side of the column lies on the boundary next
                    // to it; a flat patch takes it only if it lies in
                    // the plane, otherwise it is part of the wall
                    label sp = sidePatch;
                    {
                        // (between two hairs kept in a wall without layers, or one such hair and a point that is its
                        // own foot on that wall: part of that wall)
                        const label iu = capIndex[u], iv = capIndex[v];
                        const label ju = keptInWall[iu] >= 0 ? keptInWall[iu] : (onWall[iu] ? wallOf[iu] : label(-1));
                        const label jv = keptInWall[iv] >= 0 ? keptInWall[iv] : (onWall[iv] ? wallOf[iv] : label(-1));
                        if( ju >= 0 && ju == jv && (keptInWall[iu] >= 0 || keptInWall[iv] >= 0) ) sp = ju;
                    }
                    if( sp >= 0 && sp < nSurfPatches && flatRegion[sp] )
                    {
                        const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                        for( const label w : q )
                            if( mag((placeOf(w) - flatPoint[sp]) & flatNormal[sp]) > tolS ) { sp = wallPatch; break; }
                    }
                    addFace(std::move(q), cellOf(f, j), -1, sp);
                }
            }
        };
        // The sides of a block of a fan in blocks, made round its outline.
        // Towards another column the side is one face per pair of cells:
        // along the whole stretch of the outline the two share (the cut
        // leaves several cap edges there, and a face per edge would be
        // pieces of one face again, the narrow ones highly skewed), and over
        // all the layers that are one cell on both sides. Its points: the
        // stretch at its upper level, down the last hair, the stretch at
        // its lower level back, up the first hair; on the two hairs every
        // level between, as every other face along a hair has them.
        auto blockSides = [&](const label r, const poly& O)
        {
            const label n = O.size();
            // each edge of the outline: the cap face it belongs to, where in it, and what lies across
            std::vector<label> eFace(n, -1), eAt(n, -1), eTo(n, -1);
            for( label k = 0; k < n; ++k )
            {
                const label u = O[k], v = O[(k + 1) % n];
                for( const label m : members[r] )
                {
                    const poly& M = nf[m];
                    for( size_t i = 0; i < M.size(); ++i )
                        if( M[i] == u && M[(i + 1) % M.size()] == v ) { eFace[k] = m; eAt[k] = label(i); break; }
                    if( eFace[k] >= 0 ) break;
                }
                const label g = eFace[k] >= 0 ? nbrFace[eFace[k]][eAt[k]] : -1;
                eTo[k] = (g >= 0 && capFace[g]) ? gRoot(g) : -1;
            }
            // start where what lies across changes
            label start = 0;
            for( label k = 0; k < n; ++k )
                if( eTo[k] != eTo[(k + n - 1) % n] || eTo[k] < 0 ) { start = k; break; }
            for( label done = 0; done < n; )
            {
                const label k0 = (start + done) % n;
                const label q = eTo[k0];
                label len = 1;
                if( q >= 0 ) while( done + len < n && eTo[(k0 + len) % n] == q ) ++len;
                done += len;
                if( eFace[k0] < 0 ) continue;
                if( q < 0 )
                {
                    // the boundary next to the block: as for any column
                    sideFaces(eFace[k0], size_t(eAt[k0]), capWallPatch[eFace[k0]]);
                    continue;
                }
                if( q == r ) continue;
                if( blockOutline.count(q) && q < r ) continue;        // made with the other block
                // the hairs of the stretch
                poly H;
                for( label k = 0; k <= len; ++k ) H.push_back(O[(k0 + k) % n]);
                const label g = nbrFace[eFace[k0]][eAt[k0]];
                for( label j0 = 0; j0 < nLay; )
                {
                    const label ca = cellOf(r, j0), cb = cellOf(g, j0);
                    label j1 = j0;
                    while( j1 + 1 < nLay && cellOf(r, j1 + 1) == ca && cellOf(g, j1 + 1) == cb ) ++j1;
                    poly side;
                    for( label k = 0; k <= len; ++k ) side.push_back(lp(H[k], j1 + 1));
                    for( label j = j1; j > j0; --j ) side.push_back(lp(H[len], j));
                    for( label k = len; k >= 0; --k ) side.push_back(lp(H[k], j0));
                    for( label j = j0 + 1; j <= j1; ++j ) side.push_back(lp(H[0], j));
                    std::vector<poly> loops;
                    cleanLoops(side, loops);
                    for( poly q : loops )
                    {
                        if( j0 == 0 )
                        {
                            // (the points of the sharp edge between two feet; a loop they spoil stays without them)
                            std::vector<poly> again;
                            cleanLoops(withKnifePoints(q, layerEdgeFansOblique_), again);
                            if( again.size() == 1 ) q = again[0];
                        }
                        if( ca < cb ) addFace(q, ca, cb, -1);
                        else { std::reverse(q.begin(), q.end()); addFace(q, cb, ca, -1); }
                    }
                    j0 = j1 + 1;
                }
            }
        };

        colSub_.next("cols b: faces of the columns");
        // the patch of each column's wall face, found together first: a search of the surface
        // from the feet, by cap face (the loop below changes neither a cap face's points nor its
        // patch before it comes to that face)
        // (and whether a hair of the face points the wrong way: the cap points are not moved below)
        outerValues<label> wallPatchAt(outerAt, nOuter, -1);
        outerValues<char> crossedAt(outerAt, nOuter, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 128)
        # endif
        for( label o = 0; o < nOuter; ++o )
        {
            const label f = outerFaces[o];
            if( !capFace[f] ) continue;
            wallPatchAt[f] = wallPatchOf(nf[f], nfPatch[f]);
            vector a; point ctr;
            polyGeometry(nf[f], P, a, ctr);
            for( const label v : nf[f] )
                if( ((W[root(capIndex[v])] - P[v]) & a) <= 0 ) { crossedAt[f] = 1; break; }
        }
        label nCrossed = 0;
        std::vector<label> capFaces;
        for( const label f : outerFaces )
        {
            if( !capFace[f] ) continue;
            capFaces.push_back(f);
            if( layered(f) && crossedAt[f] ) ++nCrossed;
        }
        // (gRoot and root then only read: they shorten the ways they go)
        for( const label f : capFaces ) grp[f] = gRoot(f);
        for( label i = 0; i < nCap; ++i ) same[i] = root(i);
        // the faces of the column under one cap face, or of the columns of a block with its first
        auto facesUnder = [&](const label f)
        {
            const poly L = nf[f];
            const label wallPatch = nfPatch[f];
            const bool fLayered = layered(f);
            // faces between the layers, same way round as the cap face
            // (a block of a fan: one per level for the whole block, made
            // with its first cap face)
            const auto outline = fLayered ? blockOutline.find(gRoot(f)) : blockOutline.end();
            if( fLayered && (outline == blockOutline.end() || gRoot(f) == f) )
                for( label j = nLay - 1; j >= 1; --j )
                {
                    const poly& O = outline == blockOutline.end() ? L : outline->second;
                    levS.clear();
                    for( const label v : O ) levS.push_back(lp(v, j));
                    if( cellOf(f, j) == cellOf(f, j - 1) ) continue;
                    if( outline == blockOutline.end() )
                    {
                        poly lev = compact(levS);
                        if( lev.size() >= 3 ) addFace(std::move(lev), cellOf(f, j), cellOf(f, j - 1), -1);
                    }
                    else
                    {
                        loopsS.clear();
                        cleanLoops(levS, loopsS);
                        for( poly& q : loopsS ) addFace(std::move(q), cellOf(f, j), cellOf(f, j - 1), -1);
                    }
                }
            // the wall face
            const auto cornerCell = wedgeOf.find(f);
            if( cornerCell != wedgeOf.end() )
            {
                // across a concave corner: the face as it would be on the wall is inside the mesh, the top
                // of its corner cell (which has the higher label), and that cell's own faces follow; or
                // the corner is part of the column's cell, and those faces stand for its wall face
                const cornerWedge& cw = wedges[cornerCell->second];
                poly lev;
                for( const label v : L ) lev.push_back(lp(v, 0));
                lev = compact(lev);
                std::vector<poly> loops;
                if( !cw.merged )
                {
                    // (a face without room under it is one of the cell of the corner next to it, which
                    // may be that column's cell at the wall: the lower label owns the face; none inside one cell)
                    cleanLoops(withKnifePoints(lev, layerEdgeFansOblique_), loops);
                    const label c0 = cellOf(f, 0);
                    for( const poly& w : loops )
                    {
                        if( c0 < cw.cell ) addFace(w, c0, cw.cell, -1);
                        else if( c0 > cw.cell ) addFace(poly(w.rbegin(), w.rend()), cw.cell, c0, -1);
                    }
                }
                const label fallback = wallPatchAt[f];
                auto labelOf = [&](const label t) -> label { return t >= 0 ? lp(t, 0) : cornerLabel(-1 - t); };
                // on the walls: each piece of the patch of the wall it lies on
                for( const poly& piece : cw.pieces )
                {
                    poly q;
                    point c = Zero;
                    for( const label t : piece )
                    {
                        q.push_back(labelOf(t));
                        c += placeOf(q.back());
                    }
                    c /= scalar(q.size());
                    point at; scalar d2; label t2, r2;
                    octree_.findNearestSurfacePoint(at, d2, t2, r2, c);
                    const label patch = (r2 >= 0 && r2 < nSurfPatches && (layeredRegion[r2] || gapPartner[r2] || besideLayered[r2]))
                                      ? r2 : fallback;
                    loops.clear();
                    cleanLoops(withKnifePoints(q, layerEdgeFansOblique_), loops);
                    for( const poly& w : loops ) addFace(w, cw.cell, -1, patch);
                }
                // at each end: towards the cell with the corner under the next face (made by the one with
                // the lower label; none between two faces of one cell), or a wall face
                for( size_t k = 0; k < cw.endCell.size(); ++k )
                {
                    poly q;
                    for( const label t : cw.endFaces[k] ) q.push_back(labelOf(t));
                    loops.clear();
                    cleanLoops(withKnifePoints(q, layerEdgeFansOblique_), loops);
                    if( cw.endCell[k] < 0 )
                    {
                        // (as the side of the column over it: of the boundary next to the column there,
                        // a flat one only if the face lies in its plane; next to a column, of the wall)
                        const label g = cw.endEdge[k] >= 0 ? nbrFace[f][cw.endEdge[k]] : label(-1);
                        label sp = (g >= 0 && !capFace[g]) ? nfPatch[g] : fallback;
                        if( sp >= 0 && sp < nSurfPatches && flatRegion[sp] )
                        {
                            const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                            for( const label w : q )
                                if( mag((placeOf(w) - flatPoint[sp]) & flatNormal[sp]) > tolS ) { sp = fallback; break; }
                        }
                        for( const poly& w : loops ) addFace(w, cw.cell, -1, sp >= 0 ? sp : fallback);
                    }
                    else if( cw.endJunction[k] )
                    {
                        // (towards the closing cell of a shallow junction: the lower label owns the face)
                        for( const poly& w : loops )
                        {
                            if( cw.cell < cw.endCell[k] ) addFace(w, cw.cell, cw.endCell[k], -1);
                            else addFace(poly(w.rbegin(), w.rend()), cw.endCell[k], cw.cell, -1);
                        }
                    }
                    else if( cw.cell < cw.endCell[k] ) for( const poly& w : loops ) addFace(w, cw.cell, cw.endCell[k], -1);
                }
            }
            else
            {
                levS.clear();
                for( const label v : L ) levS.push_back(lp(v, 0));
                poly lev = compact(levS);
                if( lev.size() >= 3 && !wedgeFace[f] && !layerEdgeFansOblique_ )
                    addFace(knifeT.empty() ? std::move(lev) : withKnifePoints(lev), cellOf(f, 0), -1, wallPatchAt[f]);
                else if( lev.size() >= 3 && !wedgeFace[f] )
                {
                    // (beside a fan in blocks hairs meet: no point twice in the wall face)
                    std::vector<poly> loops;
                    cleanLoops(withKnifePoints(lev, layerEdgeFansOblique_), loops);
                    for( const poly& w : loops ) addFace(w, cellOf(f, 0), -1, wallPatchAt[f]);
                }
                else if( lev.size() >= 3 && layerEdgeFansOblique_ )
                {
                    // A wedge of a fan has no wall face: its feet lie along the sharp edge. Not so at a corner,
                    // where sharp edges meet: there the feet of one cap face lie on two edges, and what they
                    // enclose is a piece of the wall between those edges. Without it the block's first cell is open.
                    std::vector<poly> loops;
                    cleanLoops(lev, loops);
                    for( const poly& q : loops )
                    {
                        std::vector<point> at;
                        for( const label w : q ) at.push_back(placeOf(w));
                        poly all(q.size());
                        std::iota(all.begin(), all.end(), 0);
                        vector a; point ctr;
                        polyGeometry(all, at, a, ctr);
                        scalar longest = 0;
                        for( size_t i = 0; i < q.size(); ++i ) longest = max(longest, mag(at[i] - at[(i + 1) % q.size()]));
                        if( mag(a) <= 1e-9*sqr(longest) ) continue;        // feet along one straight edge: no wall there
                        // Feet that all stand on one line of sharp edges enclose no wall either, also where the line
                        // is curved (the rim of a lens): what the chords between them enclose is the line's own bend.
                        {
                            std::vector<label> common;
                            bool first = true, offLine = false;
                            for( const label w : q )
                            {
                                const auto it = knifeT.find(w);
                                if( it == knifeT.end() || it->second.empty() ) { offLine = true; break; }
                                std::vector<label> mine;
                                for( const auto& lt : it->second ) mine.push_back(lt.first);
                                std::sort(mine.begin(), mine.end());
                                if( first ) { common = mine; first = false; }
                                else
                                {
                                    std::vector<label> both;
                                    std::set_intersection(common.begin(), common.end(), mine.begin(), mine.end(), std::back_inserter(both));
                                    common.swap(both);
                                }
                            }
                            if( !offLine && !common.empty() ) continue;
                        }
                        std::vector<poly> again;
                        cleanLoops(withKnifePoints(q, layerEdgeFansOblique_), again);
                        for( const poly& w : again ) addFace(w, cellOf(f, 0), -1, wallPatchAt[f]);
                    }
                }
            }
            // side faces
            if( outline == blockOutline.end() )
                for( size_t i = 0; i < L.size(); ++i ) sideFaces(f, i, wallPatch);
            else if( gRoot(f) == f )
                blockSides(f, outline->second);
        };
        const label nCapFaces = capFaces.size();
        label nThreadsHere = nCapFaces < 5000 ? label(1) : label(threadBudget::requested());
        // (the stand-ins are labels)
        if( (long long)(nCap)*(nLay + 1) + (long long)(otherPoints.size()) > labelMax - 10 ) nThreadsHere = 1;
        if( nThreadsHere < 2 ) for( const label f : capFaces ) facesUnder(f);
        else
        {
            const label nBlocks = min(16*nThreadsHere, nCapFaces/50);
            std::vector<columnBlock> blocks(nBlocks);
            const auto from = [&](const label b) { return label((long long)(nCapFaces)*b/nBlocks); };
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThreadsHere) schedule(dynamic, 1)
            # endif
            for( label b = 0; b < nBlocks; ++b )
            {
                // (made on this thread, and kept apart from what the others write)
                columnBlock mine;
                block_ = &mine;
                for( label k = from(b); k < from(b + 1); ++k ) facesUnder(capFaces[k]);
                block_ = nullptr;
                std::vector<label>().swap(mine.noted);
                blocks[b] = std::move(mine);
            }
            // The labels of the points: a point belongs to the first block that needed it, marked in the
            // place of its label with -2 - the block; the blocks count theirs, and each gives its own
            // their labels in the order it needed them.
            const auto keptAt = [&](const label at) -> label&
            {
                return at < nLevelPoints ? levelPoint[at] : *otherPoints[at - nLevelPoints].kept;
            };
            const label seen = -2 - nBlocks;
            std::vector<label> firstLabel(nBlocks + 1, 0);
            std::vector<size_t> firstFace(nBlocks + 1, nf.size());
            firstLabel[0] = P.size();
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThreadsHere) schedule(dynamic, 1)
            # endif
            for( label b = 0; b < nBlocks; ++b )
                for( const label at : blocks[b].needs )
                {
                    label& kept = keptAt(at);
                    label was = __atomic_load_n(&kept, __ATOMIC_RELAXED);
                    while( (was == -1 || was < -2 - b) && !__atomic_compare_exchange_n(&kept, &was, -2 - b, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) );
                }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThreadsHere) schedule(dynamic, 1)
            # endif
            for( label b = 0; b < nBlocks; ++b )
            {
                size_t n = 0;
                std::vector<label>& needs = blocks[b].needs;
                for( const label at : needs )
                {
                    label& kept = keptAt(at);
                    if( __atomic_load_n(&kept, __ATOMIC_RELAXED) != -2 - b ) continue;
                    __atomic_store_n(&kept, seen, __ATOMIC_RELAXED);
                    needs[n++] = at;
                }
                needs.resize(n);
                firstLabel[b + 1] = n;
            }
            for( label b = 0; b < nBlocks; ++b )
            {
                firstLabel[b + 1] += firstLabel[b];
                firstFace[b + 1] = firstFace[b] + blocks[b].loops.size();
                for( const auto& h : blocks[b].junctions ) junctionAtHair(h.hair, h.cell, h.patch, h.in);
            }
            P.resize(firstLabel[nBlocks]);
            const size_t nAll = firstFace[nBlocks];
            nf.resize(nAll); nfOwn.resize(nAll); nfNei.resize(nAll); nfBoundary.resize(nAll); nfPatch.resize(nAll);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nThreadsHere)
            # endif
            {
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 1)
                # endif
                for( label b = 0; b < nBlocks; ++b )
                    for( size_t k = 0; k < blocks[b].needs.size(); ++k )
                    {
                        const label at = blocks[b].needs[k];
                        P[firstLabel[b] + label(k)] = placeOf(-2 - at);
                        keptAt(at) = firstLabel[b] + label(k);
                    }
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 1)
                # endif
                for( label b = 0; b < nBlocks; ++b )
                {
                    columnBlock mine(std::move(blocks[b]));
                    for( size_t k = 0; k < mine.loops.size(); ++k )
                    {
                        const size_t f = firstFace[b] + k;
                        for( label& v : mine.loops[k] ) if( v < 0 ) v = keptAt(-2 - v);
                        nf[f] = std::move(mine.loops[k]);
                        nfOwn[f] = mine.own[k]; nfNei[f] = mine.nei[k];
                        nfBoundary[f] = mine.nei[k] < 0; nfPatch[f] = mine.patch[k];
                    }
                }
            }
        }
        // the cap faces are now inside the mesh, under the columns
        // (an open one goes: dropped at the end)
        for( const label f : capFaces )
            if( !deadFace[f] )
            {
                nfBoundary[f] = 0;
                nfNei[f] = cellOf(f, nLay - 1);
                nfPatch[f] = -1;
            }
        colSub_.next("cols b: junction faces, end");
        // The face at each square hair of a shallow junction: its point of the outer edge, down the
        // hair to the wall, along the wall to the point on the seam. Between the closing cells of the
        // two edges that meet at the point; where one of them has none (its face of the outer edge got
        // no column), a wall face, like the open side of a column next to such a face.
        for( label i = 0; i < nCap; ++i )
        {
            if( !squareHair[i] || (junctionIn[i] < 0 && junctionOut[i] < 0) ) continue;
            const label v = capPoints[i];
            poly q;
            q.push_back(v);
            for( label j = nLay - 1; j >= 1; --j ) q.push_back(lp(v, j));
            for( const label x : wallWay(v) ) q.push_back(x);
            std::vector<poly> loops;
            cleanLoops(q, loops);
            const label a = junctionIn[i], b = junctionOut[i];
            for( poly w : loops )
            {
                if( a >= 0 && b >= 0 )
                {
                    if( a < b ) addFace(w, a, b, -1);
                    else { std::reverse(w.begin(), w.end()); addFace(w, b, a, -1); }
                }
                else if( a >= 0 ) addFace(w, a, -1, junctionPatch[i]);
                else { std::reverse(w.begin(), w.end()); addFace(w, b, -1, junctionPatch[i]); }
            }
        }
        if( nSquare || nSquareBack )
            Info<< "Offset layers: " << nSquare << " hairs in a flat boundary that a layered wall meets at a shallow angle, leaning"
                << " over the flow, stand square to the wall (kept in the boundary they would lean more than "
                << layerMaxSkewDeg_ << " degrees); " << nJunctionCells << " closing cells fill the wedge between their columns,"
                << " the boundary and the wall; " << nSquareBack << " more such hairs stay in the boundary, their closing cell"
                << " would not be valid (boundaryLayers/junctionCells)" << endl;
        Info<< "Offset layers: " << nColumns << " columns of " << nLay << " layer cells ("
            << nLayerCells << " cells) between the cut and the wall; " << nFanFaces
            << " cap faces around sharp convex edges had their hairs spread (" << nFanPoints
            << " points), " << nFlatLeft << " still have a wall face without area, "
            << nTurnedLeft << " a wall face turned over (" << nPointed << " such faces had their feet put in one point, and "
            << nPointedAgain << " faces between them left with feet in a line); "
            << nCrossed << " columns have a hair pointing the wrong way" << endl;
        if( nTwoCells || nSplitSkew || nJoinedSplit )
            Info<< "Offset layers: " << nTwoCells << " columns without layers are a few cells (the first layers, the last, single ones between): as one cell they had a side piece that does not see the cell's centre; "
                << nSplitSkew << " more, whose wall face would be skewed as one cell; " << nJoinedSplit
                << " joined with a neighbour and built in a few cells" << endl;
        if( nCoreGrown )
            Info<< "Offset layers: fans in blocks: " << nCoreGrown << " wedges had more of their first layers joined, a side of the joined cell did not see its centre" << endl;
        if( nBlockParts )
            Info<< "Offset layers: fans in blocks: " << nBlockParts << " faces of blocks taken apart stay together as smaller blocks, a face that carries no layers alone with the part beside it" << endl;
        if( layerRetractRatio_ > 1 )
            Info<< "Offset layers: gradual retraction: " << nRampColumns << " columns beside a cell without layers, or beside a"
                << " column whose first cell takes several layers, take their first layers together (" << nRampLayersJoined
                << " layers joined in all), so that no first cell is more than " << layerRetractRatio_
                << " times as high as the one beside it; " << nRampFailed
                << " columns stay as they are, no first cell of the height wanted is valid there. Columns by the layers"
                << " their first cell takes: 1: " << nFirst[0] << ", 2 to 4: " << nFirst[1] << ", 5 to 8: " << nFirst[2]
                << ", 9 or more: " << nFirst[3] << ", all (one cell): " << nFirst[4] << endl;
        if( nRetreatLow )
            Info<< "Offset layers: single-cell columns at retreats " << nRetreatOne
                << ", at both retreat and rim " << nMixedOne << endl;
        if( nRetreatLow )
            Info<< "Offset layers: under " << nRetreatLow << " faces the layers were thinned to under " << layerRimOneCell_
                << " of the thickness asked for, where they could not be kept (to 0.4 of a grid cell, or to a fiftieth where"
                << " they failed twice): those columns are one cell, or left out where one cell does not fit"
                << " (boundaryLayers/rimOneCellBelow; 0 keeps the layers squeezed into that height)" << endl;
        if( nRimSqueezed )
            Info<< "Offset layers: under " << nRimSqueezed << " faces the layers end beside a wall without layers and are"
                << " under " << layerRimOneCell_ << " of the thickness asked for; " << nRimSqueezedOne << " of those columns"
                << " are one cell, not all the layers squeezed into that height; the others have no column where the stack"
                << " is lower than half a grid cell (the cut cell above ends at the wall there), or keep their layers"
                << " (boundaryLayers/rimOneCellBelow; 0 keeps the layers to the end)" << endl;
        if( nSqueezed && layerRetreatOneCell_ > 0 )
            Info<< "Offset layers: under " << nSqueezed << " faces the layers were thinned towards places where they could not be"
                << " kept until the whole stack is no thicker than " << layerRetreatOneCell_ << " x the first layer asked for; "
                << nSqueezedOne << " of those columns are one cell that high, not the layers squeezed into it (the others are"
                << " slivers or joined columns, or keep their layers because one cell does not fit there;"
                << " boundaryLayers/retreatOneCellBelow 0 keeps the layers everywhere)" << endl;
        else if( nSqueezed )
            Info<< "Offset layers: under " << nSqueezed << " faces the layers were thinned towards places where they could not be"
                << " kept until the whole stack is no thicker than " << squeezeBelow << " x the first layer asked for: all the"
                << " layers are squeezed into that height there, each cell that much thinner than asked. If a flow solver"
                << " diverges in those cells, boundaryLayers/retreatOneCellBelow " << squeezeBelow
                << " makes each such column one cell" << endl;
        Info<< "Offset layers: " << nSliverFaces << " columns standing on under " << layerMinColumnFraction_
            << " of a grid face merged into a neighbour (" << nTakenApart << " merged groups taken apart again); "
            << nSingle << " columns (" << nSingleFaces << " cap faces, " << 100*areaSingle/max(areaAll, VSMALL)
            << " % of the layered area) made as one cell without layers, because their layer cells would be"
            << " invalid, pinched at the wall or lean more than " << layerMaxSkewDeg_ << " degrees ("
            << nSingleWhy[1] << " a layer cell without volume, " << nSingleWhy[2] << " a layer cell with a face that does not see its centre, "
            << nSingleWhy[3] << " pinched, " << nSingleWhy[4] << " leaning, " << nSingleWhy[5] + nSingleWhy[0] << " other); "
            << nJoined << " faces under which nothing fits, and " << nJoinedSkew << " cells without layers whose wall face"
            << " would be skewed, built as one cell with a face next to them; "
            << edgeEnded << " cells without layers that no neighbour helped, in front of a sharp convex edge, stand on the edge"
            << " instead of a sliver of wall beside it; "
            << nOpen << " faces (" << 100*areaOpen/max(areaAll, VSMALL)
            << " %) where not even one cell fits were opened: the grid cell above reaches the wall there; "
            << nNoColumn << " faces (" << 100*areaNone/max(areaAll, VSMALL)
            << " %) got no column, the wall stands at the layers' outer edge there ("
            << nNoColumnOnBare << " of them over a wall without layers, and of its patch); "
            << nRimFeet << " points of the layers' outer edge at a rim of the layered walls stand on the wall next to them" << endl;

        // CFMESH_LAYER_DEBUG: <file>.cells, every cell of the columns as it was built that is not valid (no
        // volume, a face that does not see the cell's centre, or not closed: an edge in one face only), with
        // the group it belongs to and which of the group's cells it is, counted from the wall
        if( const char* dbg = getenv("CFMESH_LAYER_DEBUG") )
        {
            std::unordered_map<label, std::pair<label, label>> cellGroup;       // cell -> (root, cells in its column)
            for( const label f : outerFaces )
            {
                if( !capFace[f] || gRoot(f) != f || colBase[f] < 0 || mode[f] > 1 ) continue;
                const label nC = mode[f] == 0 ? columnCount(f) : label(1);
                for( label k = 0; k < nC; ++k ) cellGroup[colBase[f] + k] = std::make_pair(f, nC);
            }
            std::unordered_map<label, std::vector<std::pair<label, bool>>> facesOf;   // cell -> (face, as owner)
            for( label f = 0; f < label(nf.size()); ++f )
            {
                if( f < nF0 && deadFace[f] ) continue;
                if( cellGroup.count(nfOwn[f]) ) facesOf[nfOwn[f]].push_back(std::make_pair(f, true));
                if( nfNei[f] >= 0 && cellGroup.count(nfNei[f]) ) facesOf[nfNei[f]].push_back(std::make_pair(f, false));
            }
            std::ofstream oc((std::string(dbg) + ".cells").c_str());
            oc << "# cell root fromWall cellsInColumn kind(block cone wedge column) groupFaces mode vol worstHeight openEdges nFaces x y z\n";
            label nBad = 0, nBadBlock = 0, nBadCone = 0, nBadWedge = 0, nBadColumn = 0, nOpenCells = 0;
            std::vector<label> cells;
            for( const auto& kv : facesOf ) cells.push_back(kv.first);
            std::sort(cells.begin(), cells.end());
            for( const label c : cells )
            {
                const auto& fl = facesOf[c];
                const label n = fl.size();
                std::vector<vector> A(n); std::vector<point> C(n);
                point est = Zero;
                for( label i = 0; i < n; ++i )
                {
                    polyGeometry(nf[fl[i].first], P, A[i], C[i]);
                    if( !fl[i].second ) A[i] = -A[i];
                    est += C[i];
                }
                est /= scalar(max(n, label(1)));
                scalar v3 = 0; vector sVC = Zero;
                for( label i = 0; i < n; ++i ) { const scalar v = A[i] & (C[i] - est); v3 += v; sVC += v*(0.75*C[i] + 0.25*est); }
                const point ctr = mag(v3) > VSMALL ? point(sVC/v3) : est;
                scalar worst = GREAT;
                for( label i = 0; i < n; ++i )
                    if( mag(A[i]) > VSMALL ) worst = min(worst, (A[i] & (C[i] - ctr))/mag(A[i]));
                std::unordered_map<unsigned long long, label> uses;
                for( label i = 0; i < n; ++i )
                {
                    const poly& L = nf[fl[i].first];
                    for( size_t k = 0; k < L.size(); ++k ) ++uses[edgeKey(L[k], L[(k + 1) % L.size()])];
                }
                label open = 0;
                for( const auto& u : uses ) if( u.second != 2 ) ++open;
                if( v3 > 0 && worst > 0 && open == 0 ) continue;
                const label r = cellGroup[c].first, nC = cellGroup[c].second;
                bool cone = wedgeFace[r] && wedgeLine[r] < 0;
                const char* kind = blockFace[r] ? "block" : (cone ? "cone" : (wedgeFace[r] ? "wedge" : "column"));
                ++nBad;
                if( blockFace[r] ) ++nBadBlock; else if( cone ) ++nBadCone; else if( wedgeFace[r] ) ++nBadWedge; else ++nBadColumn;
                if( open ) ++nOpenCells;
                oc << c << ' ' << r << ' ' << nC - 1 - (c - colBase[r]) << ' ' << nC << ' ' << kind << ' ' << label(members[r].size()) << ' '
                   << label(mode[r]) << ' ' << v3/3.0 << ' ' << worst << ' ' << open << ' ' << n << ' ' << ctr.x() << ' ' << ctr.y() << ' ' << ctr.z();
                if( mode[r] == 1 && !wedgeFace[r] && !blockFace[r] )
                {
                    std::vector<loop> cf; vector ws;
                    groupCell(r, 0, nLay, cf, ws);
                    const cellShape q = shapeOf(cf);
                    oc << " test: fits " << label(oneCellFits(r)) << " sees " << label(piecesSee(r, 0, nLay, cf, q, true))
                       << " vol " << q.vol << " worstFace " << q.worstFace << " centre " << q.centre.x() << ' ' << q.centre.y() << ' ' << q.centre.z()
                       << " faces " << label(cf.size());
                }
                oc << "\n";
                // (its faces: the other cell, the height of the cell's centre over the face, and the points; an
                // edge that is not in two of the cell's faces is listed after them)
                if( nBad <= 400 )
                {
                    std::ofstream of((std::string(dbg) + ".cellfaces").c_str(), nBad == 1 ? std::ios::out : std::ios::app);
                    of << "cell " << c << " root " << r << " " << kind << " faces " << n << "\n";
                    for( label i = 0; i < n; ++i )
                    {
                        const label f = fl[i].first;
                        of << " face " << f << " other " << (fl[i].second ? nfNei[f] : nfOwn[f]) << " patch " << nfPatch[f] << " height "
                           << (mag(A[i]) > VSMALL ? (A[i] & (C[i] - ctr))/mag(A[i]) : scalar(0)) << " area " << mag(A[i]) << " :";
                        for( const label v : nf[f] ) of << ' ' << v << " (" << P[v].x() << ' ' << P[v].y() << ' ' << P[v].z() << ")";
                        of << "\n";
                    }
                    for( const auto& u : uses )
                        if( u.second != 2 )
                            of << " edge " << label(u.first >> 32) << ' ' << label(u.first & 0xffffffffULL) << " in " << u.second << " faces\n";
                }
            }
            Info<< "Offset layers: (debug) " << nBad << " of " << label(cells.size()) << " cells of the columns are not valid as built: "
                << nBadBlock << " in blocks of a fan, " << nBadCone << " in cones at a corner, " << nBadWedge << " in other wedges, "
                << nBadColumn << " in columns on a wall; " << nOpenCells << " of them are not closed" << endl;
        }

        // the opened faces are gone
        if( nOpen )
        {
            label k = 0;
            for( label f = 0; f < label(nf.size()); ++f )
            {
                if( f < nF0 && deadFace[f] ) continue;
                if( k != f )
                {
                    nf[k].swap(nf[f]); nfOwn[k] = nfOwn[f]; nfNei[k] = nfNei[f];
                    nfBoundary[k] = nfBoundary[f]; nfPatch[k] = nfPatch[f];
                }
                ++k;
            }
            nf.resize(k); nfOwn.resize(k); nfNei.resize(k); nfBoundary.resize(k); nfPatch.resize(k);
        }
    }
}
