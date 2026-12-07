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

void cutCellMesher::cutLayerColumns(const surfaceData& surface, cutMeshData& cutMesh)
{
    // (CFMESH_TIMINGS=1 lists the time of each part)
    sectionTimer colPart_;
    colPart_.next("layer columns: hairs to the wall");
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

        // the fans round sharp edges: the faces of the outer edge divided
        // along their rays, and the feet of the points made there
        layerFanData fans;
        cutLayerFans(surface, cutMesh, fans);
        const auto& forcedFoot = fans.forcedFoot;
        const auto& fanAt = fans.fanAt;
        const auto& ridgeFoot = fans.ridgeFoot;

        const label nF0 = nf.size();
        // the points of the cap faces
        std::vector<label> capIndex(P.size(), -1), capPoints;
        for( label f = 0; f < nF0; ++f )
            if( capFace[f] )
                for( const label v : nf[f] )
                    if( capIndex[v] < 0 ) { capIndex[v] = capPoints.size(); capPoints.push_back(v); }
        const label nCap = capPoints.size();

        // a cap point that also lies on a boundary without layers (an inlet,
        // a periodic plane) keeps its hair in that boundary
        std::vector<label> otherPatch(nCap, -1);
        for( label f = 0; f < nF0; ++f )
            // (not a face given to a layered wall: the faces across a cut-off
            // corner next to a flat patch are, and they are no boundary to
            // keep a hair in)
            if( nfBoundary[f] && !capFace[f] && nfPatch[f] >= 0 && !layeredRegion[nfPatch[f]] )
                for( const label v : nf[f] )
                    if( capIndex[v] >= 0 && otherPatch[capIndex[v]] < 0 ) otherPatch[capIndex[v]] = nfPatch[f];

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
        for( label i = 0; i < nCap; ++i )
        {
            const point& x = P[capPoints[i]];
            scalar best = GREAT, second = GREAT;
            for( label r = 0; r < nSurfPatches; ++r )
            {
                if( !flatRegion[r] || layeredRegion[r] ) continue;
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

        // A point of the outer edge that lies on a wall itself: there the layers end. On the
        // layered wall where its layers have thinned to nothing (beside a rim it shares with a wall
        // that has none: surfaceData::rimLimit), or on a wall without layers next to the layered
        // one. Such a point is its own foot: its hair has no length, and the columns at it close
        // in a wedge. Found by where the point is, not by the faces it shares: a point of the outer
        // edge shared with a face given to the wall without layers, but standing off that wall
        // (beside a blade, below its tip, a tenth of the layers off the blade's side), was taken
        // for one on it, and the wall face of its column stood off the wall with it. (Not a point
        // that touches the wall across a gap from its own: as above.)
        std::vector<char> onWall(nCap, 0);
        std::vector<label> wallOf(nCap, -1);
        {
            boolList wallLike(surf.patches().size(), false);
            forAll(wallLike, r) wallLike[r] = r < nSurfPatches && (layeredRegion[r] || gapPartner[r]);
            label nOn = 0, nOff = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nOn, nOff)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                const point& x = P[capPoints[i]];
                point q; scalar d2; label t2, r2;
                octree_.findNearestSurfacePointWithin(q, d2, t2, r2, x, 1e-3*thickMax, &wallLike);
                if( r2 >= 0 && r2 < nSurfPatches && !layeredRegion[r2] )
                {
                    point nl; scalar dd; label tt, region;
                    octree_.findNearestSurfacePoint(nl, dd, tt, region, x, 10, true, &layeredRegion);
                    if( region >= 0 && region < nSurfPatches && keepClear[region][r2] ) r2 = -1;
                }
                if( r2 >= 0 && r2 < nSurfPatches ) { onWall[i] = 1; wallOf[i] = r2; ++nOn; }
                else if( otherPatch[i] >= 0 && flatOf[i] < 0 && !layeredRegion[otherPatch[i]] && gapPartner[otherPatch[i]] )
                {
                    otherPatch[i] = -1; ++nOff;
                }
            }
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
        std::vector<point> W(nCap);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label i = 0; i < nCap; ++i )
        {
            if( onWall[i] ) { W[i] = P[capPoints[i]]; continue; }
            W[i] = onLayeredWall(P[capPoints[i]]);
            if( flatOf[i] >= 0 )
            {
                // between the wall and the plane until the image settles on
                // the line where they meet; it ends in the plane exactly
                for( label it = 0; it < 12; ++it )
                    W[i] = onLayeredWall(intoFlat(i, W[i]));
                W[i] = intoFlat(i, W[i]);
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

        // feet on a sharp convex edge with a fan (cutLayerFans.H): the points
        // made on the rays stand on the edge by construction; kf: the edge a
        // foot stands on, or -1. Such feet stay where they are, and a cap
        // face with all its feet on the edge is a wedge of the fan.
        std::vector<label> kf(nCap, -1);
        if( layerEdgeFans_ && !keA.empty() )
        {
            for( const auto& kv : forcedFoot )
            {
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
                }
            }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
            # endif
            for( label i = 0; i < nCap; ++i )
            {
                if( otherPatch[i] >= 0 && flatOf[i] < 0 ) continue;
                const label e = surface.knifeEdgeAt(W[i], 1e-4*mag(P[capPoints[i]] - W[i]));
                if( e >= 0 && keFan[e] ) kf[i] = e;
            }
        }

        // the points made over a sharp concave edge stand on it (cutLayerFans.H)
        for( const auto& kv : ridgeFoot )
        {
            const label i = capIndex[kv.first];
            if( i >= 0 && otherPatch[i] < 0 && flatOf[i] < 0 ) W[i] = kv.second;
        }

        // neighbours along cap-face edges
        std::vector<std::vector<label>> capNbr(nCap);
        for( label f = 0; f < nF0; ++f )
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
                    if( onWall[i] ) continue;
                    if( otherPatch[i] >= 0 )
                    {
                        if( bareWall[otherPatch[i]] )
                        {
                            W[i] = P[capPoints[i]];
                            rimFoot[i] = 1; noHair[i] = 1; ++nRimFeet;
                            rimWall[i] = otherPatch[i];
                        }
                        continue;
                    }
                    point q; scalar d2; label t2, r2;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, r2, W[i], 1e-3*thickMax, &bareWall);
                    if( r2 < 0 ) continue;
                    rimFoot[i] = 1; ++nRimFeet;
                    rimWall[i] = r2;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, r2, P[capPoints[i]], 2*thickMax, &bareWall);
                    if( r2 < 0 || d2 > magSqr(P[capPoints[i]] - W[i])*(1 + 1e-9) ) continue;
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
                    if( otherPatch[i] >= 0 || rimFoot[i] || capNbr[i].empty() ) { held[i] = 1; continue; }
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
            if( nSweeps > 0 )
            {
                std::vector<char> moves(nCap, 0);
                for( label i = 0; i < nCap; ++i ) moves[i] = !held[i];
                sets = levelsOf(moves);
            }
            for( label sweep = 0; sweep < nSweeps; ++sweep )
            for( const std::vector<label>& set : sets )
            {
                const label nSet = set.size();
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if( nSet > 64 )
                # endif
                for( label k = 0; k < nSet; ++k )
                {
                    const label i = set[k];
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
                }
            }
            if( nSweeps > 0 )
                Info<< "Offset layers: the feet are evened out in " << label(sets.size())
                    << " sets of feet that move together" << endl;
        }
        std::vector<char> fanPoint(nCap, 0);
        label nFanPoints = 0, nFanFaces = 0;
        // repeat: the points of the faces whose image is small or turned
        // over join the fan, the fan is relaxed again
        for( label round = 0; round < 6; ++round )
        {
            label nNew = 0;
            for( label f = 0; f < nF0; ++f )
            {
                if( !capFace[f] ) continue;
                scalar cs;
                const scalar areaRatio = imageOf(nf[f], cs);
                if( areaRatio >= 0.2 && cs >= 0.3 ) continue;
                if( round == 0 ) ++nFanFaces;
                for( const label v : nf[f] )
                    // (a point in a flat boundary joins too: its foot is
                    // spread within that plane. Left on the edge beside
                    // feet that were spread, it made the faces where a
                    // trailing edge meets a side plane invalid.)
                    if( (otherPatch[capIndex[v]] < 0 || flatOf[capIndex[v]] >= 0) && !rimFoot[capIndex[v]] && !fanPoint[capIndex[v]]
                     && kf[capIndex[v]] < 0 ) { fanPoint[capIndex[v]] = 1; ++nFanPoints; ++nNew; }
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
                    sideN[i] = wallNormalAt(W[i]);
                    sideD[i] = 0;
                    front.push_back(i);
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
            for( label sweep = 0; sweep < 40; ++sweep )
                for( label i = 0; i < nCap; ++i )
                {
                    if( !fanPoint[i] || pinned[i] || capNbr[i].empty() ) continue;
                    point avg = Zero;
                    label nAvg = 0;
                    for( const label j : capNbr[i] )
                    {
                        // not towards a foot on another side of the edge
                        if( !pinned[j] && sideD[j] >= 0 && sideD[i] >= 0 && (sideN[j] & sideN[i]) < 0.866 ) continue;
                        avg += W[j]; ++nAvg;
                    }
                    if( !nAvg ) continue;
                    W[i] = onLayeredWall(avg/scalar(nAvg));
                    if( flatOf[i] >= 0 )
                    {
                        for( label it = 0; it < 6; ++it )
                            W[i] = onLayeredWall(intoFlat(i, W[i]));
                        W[i] = intoFlat(i, W[i]);
                    }
                }
        }
        label nFlatLeft = 0, nTurnedLeft = 0;
        scalar capAreaSum = 0, wallAreaSum = 0;
        for( label f = 0; f < nF0; ++f )
        {
            if( !capFace[f] ) continue;
            scalar cs;
            const scalar areaRatio = imageOf(nf[f], cs);
            if( areaRatio < 1e-3 ) ++nFlatLeft;
            else if( cs <= 0 ) ++nTurnedLeft;
            vector a; point ctr;
            polyGeometry(nf[f], P, a, ctr);
            capAreaSum += mag(a); wallAreaSum += areaRatio*mag(a);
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
        label nPointed = 0, nPointedAgain = 0;
        if( layerJoinFailedColumns_ )
        for( label pointRound = 0; pointRound < 10; ++pointRound )
        {
            label nThisRound = 0;
            for( label f = 0; f < nF0; ++f )
            {
                if( !capFace[f] ) continue;
                scalar cs;
                const scalar areaRatio = imageOf(nf[f], cs);
                // (clearly so: an image that stands on end under its face, as on the rim of a thin disc,
                // carries a valid cell and keeps its feet)
                if( pointRound == 0 ? !(areaRatio < 0.06 || cs < -0.2) : !(areaRatio < 1e-3) ) continue;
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
                    if( distinct.size() < 3 ) continue;
                }
                bool onFan = true, plain = true;
                point mean = Zero;
                for( const label v : nf[f] )
                {
                    const label i = capIndex[v];
                    if( kf[i] < 0 ) onFan = false;
                    // (a fan in blocks: a foot on the sharp edge is shared with the blocks beside the face
                    // and stays there, or those blocks are open)
                    else if( layerEdgeFansOblique_ ) plain = false;
                    if( otherPatch[i] >= 0 || flatOf[i] >= 0 || rimFoot[i] || noHair[i] ) plain = false;
                    mean += W[i];
                }
                if( onFan || !plain ) continue;
                mean = onLayeredWall(mean/scalar(nf[f].size()));
                if( getenv("CFMESH_LAYER_DEBUG") )
                {
                    std::ofstream oj((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".pointed").c_str(), std::ios::app);
                    vector a; point ctr;
                    polyGeometry(nf[f], P, a, ctr);
                    oj << f << " areaRatio " << areaRatio << " cos " << cs << " capArea " << mag(a) << " at " << ctr.x() << ' ' << ctr.y() << ' ' << ctr.z() << "\n";
                }
                for( const label v : nf[f] ) W[capIndex[v]] = mean;
                ++(pointRound == 0 ? nPointed : nPointedAgain);
                ++nThisRound;
            }
            if( !nThisRound ) break;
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
            for( label f = 0; f < nF0; ++f )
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

        // images that coincide share one point
        std::vector<label> same(nCap);
        std::iota(same.begin(), same.end(), 0);
        std::function<label(label)> root = [&](label i) { while( same[i] != i ) { same[i] = same[same[i]]; i = same[i]; } return i; };
        for( label i = 0; i < nCap; ++i )
            for( const label j : capNbr[i] )
                if( j > i && mag(W[i] - W[j]) < 1e-6*mag(P[capPoints[i]] - P[capPoints[j]]) )
                    same[root(j)] = root(i);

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
        std::vector<char> wedgeFace(nF0, 0);
        // the line of a wedge's fan, if it is one only (-1: a cone in a
        // corner, every foot on the corner point), and an edge of that line
        std::vector<label> wedgeLine(nF0, -1), wedgeEdge(nF0, -1);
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
                edgeOf[i] = surface.knifeEdgeAt(W[i], 1e-4*mag(P[capPoints[i]] - W[i]));
                // (an edge the layers do not thin towards - thin layers there, knifeEdgeThinFrom - bends no hair)
                if( edgeOf[i] >= 0 && surface.keTmin[edgeOf[i]] >= GREAT ) edgeOf[i] = -1;
                if( edgeOf[i] >= 0 ) need[i] = 3;
            }
            if( layerEdgeFans_ )
            {
                for( label f = 0; f < nF0; ++f )
                {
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
                    point nl; scalar d2; label t2, region;
                    octree_.findNearestSurfacePoint(nl, d2, t2, region, W[onWall], 10, true, &layeredRegion);
                    if( region < 0 || t2 < 0 || mag(fn[t2]) < VSMALL ) continue;
                    const vector nW = fn[t2]/mag(fn[t2]);
                    for( const label v : nf[f] )
                    {
                        const label i = capIndex[v], e = kf[i];
                        if( e < 0 ) continue;
                        edgeOf[i] = e;
                        need[i] |= (nW & keN1[e]) >= (nW & keN2[e]) ? 1 : 2;
                    }
                }
            }
            const scalar sinMargin = std::sin(20.0*constant::mathematical::pi/180.0);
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
                if( flatOf[i] >= 0 )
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
                const scalar T = surface.limitedThickness(x, W[i], len, region);
                levelScale[i] = min(T/len, scalar(1)/(1.15*frac[nLay - 1]));
            }
        }

        // ---- points along the hairs: level 0 on the wall, level nLay is the
        // cap point itself; made when a face first uses them
        std::vector<label> levelPoint(size_t(nCap)*(nLay + 1), -1);
        colPart_.next("layer columns: groups, fit of the layer cells");
        auto levelX = [&](const label v, const label j) -> point
        {
            if( j == nLay ) return P[v];
            const point w = W[root(capIndex[v])];
            if( j == 0 ) return w;
            const scalar s = frac[j]*levelScale[capIndex[v]];
            if( bent[capIndex[v]] ) return w + (s*(1 - s))*bend[capIndex[v]] + (s*s)*(P[v] - w);
            return w + s*(P[v] - w);
        };
        auto lp = [&](const label v, const label j) -> label
        {
            if( j == nLay ) return v;
            const label i = capIndex[v];
            if( noHair[i] ) return v;
            const size_t at = j == 0 ? size_t(root(i))*(nLay + 1) : size_t(i)*(nLay + 1) + j;
            if( levelPoint[at] < 0 )
            {
                const point x = levelX(v, j);
                levelPoint[at] = P.size();
                P.push_back(x);
            }
            return levelPoint[at];
        };

        // a face loop without repeated neighbours (hairs that meet)
        auto compact = [](poly L) -> poly
        {
            poly out;
            for( const label v : L ) if( out.empty() || out.back() != v ) out.push_back(v);
            while( out.size() > 1 && out.front() == out.back() ) out.pop_back();
            return out;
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
                // repeated neighbours
                poly M;
                for( const label v : L ) if( M.empty() || M.back() != v ) M.push_back(v);
                while( M.size() > 1 && M.front() == M.back() ) M.pop_back();
                if( M.size() != L.size() ) { L.swap(M); changed = true; continue; }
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
            out.push_back(L);
        };
        auto addFace = [&](const poly& L, const label own, const label nei, const label patch)
        {
            nf.push_back(L); nfOwn.push_back(own); nfNei.push_back(nei);
            nfBoundary.push_back(nei < 0 ? 1 : 0); nfPatch.push_back(nei < 0 ? patch : -1);
        };

        // the other boundary face at each edge of a cap face
        std::unordered_map<unsigned long long, std::vector<label>> edgeFaces;
        for( label f = 0; f < nF0; ++f )
            if( nfBoundary[f] )
                for( size_t i = 0; i < nf[f].size(); ++i )
                    edgeFaces[edgeKey(nf[f][i], nf[f][(i + 1) % nf[f].size()])].push_back(f);
        std::vector<std::vector<label>> nbrFace(nF0);
        for( label f = 0; f < nF0; ++f )
        {
            if( !capFace[f] ) continue;
            const poly& L = nf[f];
            nbrFace[f].assign(L.size(), -1);
            for( size_t i = 0; i < L.size(); ++i )
                for( const label x : edgeFaces[edgeKey(L[i], L[(i + 1) % L.size()])] )
                    if( x != f ) { nbrFace[f][i] = x; break; }
        }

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
        std::vector<label> grp(nF0, -1);
        std::vector<std::vector<label>> members(nF0);
        std::vector<scalar> capArea(nF0, 0);
        for( label f = 0; f < nF0; ++f )
        {
            if( !capFace[f] ) continue;
            grp[f] = f; members[f].push_back(f);
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            capArea[f] = mag(a);
        }
        std::function<label(label)> gRoot = [&](label f) { while( grp[f] != f ) { grp[f] = grp[grp[f]]; f = grp[f]; } return f; };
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
        auto bestNeighbour = [&](const label r, const std::vector<char>* only) -> label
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

        // ---- blocks of a fan round an edge that does not run along the
        // grid: the wedges between two planes across the edge and two rays
        // of the fan are one column (see cutLayerFans.H, pass 3)
        std::vector<char> blockFace(nF0, 0);
        label nBlocks = 0;
        {
            std::vector<unsigned long long> blockKey(nF0, 0);
            for( label f = 0; f < nF0; ++f )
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
            for( label f = 0; f < nF0; ++f )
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
            {
                std::unordered_map<unsigned long long, label> firstAt;       // line, plane -> a point standing there
                for( label f = 0; f < nF0; ++f )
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
            for( label f = 0; f < nF0; ++f ) if( blockFace[f] && gRoot(f) == f && members[f].size() > 1 ) ++nBlocks;
            // diagnostics: every face of such a fan, its block and its extent along and round the edge
            if( const char* dbg = getenv("CFMESH_LAYER_DEBUG") )
            {
                std::ofstream ob((std::string(dbg) + ".blocks").c_str());
                ob << "# face block line station band nPts tMin tMax (in steps) aMin aMax (in bands) area\n";
                for( label f = 0; f < nF0; ++f )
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
        std::vector<char> notWedge(nF0, 1);
        for( label f = 0; f < nF0; ++f ) if( wedgeFace[f] ) notWedge[f] = 0;
        label nSliverFaces = 0;
        std::vector<char> sliver(nF0, 0);
        const label maxSliverGroup = 6;
        if( layerMinColumnFraction_ > 0 )
        {
            std::vector<label> order;
            // (not the wedges of a fan: they are narrow by design, and joined
            // to the column beside the fan they would spoil it)
            for( label f = 0; f < nF0; ++f ) if( capFace[f] && !wedgeFace[f] ) order.push_back(f);
            std::sort(order.begin(), order.end(), [&](const label a, const label b)
                { return capArea[a] < capArea[b] || (capArea[a] == capArea[b] && a < b); });
            // A column beside a block of a fan, standing on a narrow piece of a grid face that the fan's
            // side ray has cut off: it joins the column behind it (away from the fan) already when it
            // stands on less than knifeEdgeFanSideFraction of a grid face. Such a column and the block
            // divide the edge differently; with its centre close to the fan's side and most of a
            // station away along the edge, the face between the two is steep (swept wing: these were
            // the 41 faces over 70 degrees left by the fans; 26, 4, 2 at 0.25, 0.5, 0.8).
            const scalar besideFrac = layerFanSideFraction_;
            std::vector<char> besideBlock(nF0, 0), behind(nF0, 0);
            if( layerEdgeFansOblique_ && besideFrac > 0 )
                for( label f = 0; f < nF0; ++f )
                {
                    if( !capFace[f] || wedgeFace[f] ) continue;
                    for( const label g : nbrFace[f] )
                        if( g >= 0 && g < nF0 && blockFace[g] ) { besideBlock[f] = 1; break; }
                }
            for( label f = 0; f < nF0; ++f ) behind[f] = notWedge[f] && !besideBlock[f];
            for( const label f : order )
            {
                const label own = nfOwn[f];
                if( own < 0 || own >= label(refVol.size()) || refVol[own] <= 0 ) continue;
                const scalar h2 = std::pow(refVol[own], 2.0/3.0);
                if( capArea[f] < layerMinColumnFraction_*h2 ) sliver[f] = 1;
                label r = gRoot(f);
                const scalar frac = besideBlock[f] ? max(besideFrac, layerMinColumnFraction_) : layerMinColumnFraction_;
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
        // the cell between levels j0 (wall side) and j1 (cap side) of the
        // columns of a group taken together; also the area vector of its
        // wall-side faces (they look at the wall)
        auto groupCell = [&](const label r, const label j0, const label j1, std::vector<loop>& out, vector& wallSide)
        {
            out.clear(); wallSide = Zero;
            for( const label f : members[r] )
            {
                const poly& L = nf[f];
                loop X;
                for( const label v : L ) X.push_back(levelX(v, j0));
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
                    for( label j = j0; j < j1; ++j ) X.push_back(levelX(u, j));
                    out.push_back(X);
                }
            }
        };
        const scalar cosMaxSkew = std::cos(min(max(layerMaxSkewDeg_, scalar(0)), scalar(89.9))*constant::mathematical::pi/180.0);
        // can the group be built as nLay layer cells?
        // why a group was not built with layers: 1 a cell without volume, 2 a
        // face that does not see its cell's centre, 3 pinched at the wall,
        // 4 leaning
        // core: the number of first layers a wedge column builds as one cell
        // (1: none joined), see where the cells are numbered; coreSet: found
        // here already, for a block
        std::vector<label> core(nF0, 1);
        std::vector<char> coreSet(nF0, 0);
        // top: the number of outermost layers a block builds as one cell (1:
        // none joined). The outermost layer of a block lies between the
        // last level, a cylinder round the edge, and the faces the cut made
        // of the layers' outer edge; where it is thin and those faces are
        // tilted, it takes the layer below with it.
        std::vector<label> top(nF0, 1);
        std::vector<char> why(nF0, 0);
        std::vector<label> whyLayer(nF0, -1);          // the layer it failed at (diagnostics)
        std::vector<scalar> whyValue(nF0, 0);
        // a column of a stack several grid cells thick: its height (volume over mean cross-section)
        // against the size of the grid cell its cap face was cut from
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
        auto layersFit = [&](const label r) -> bool
        {
            std::vector<loop> cellFaces;
            vector wallSide;
            point below = Zero;
            bool block = members[r].size() > 1;
            for( const label f : members[r] ) if( !blockFace[f] ) { block = false; break; }
            label jFirst = 0;
            if( block )
            {
                // A block follows the line of its edge, and where that line
                // is curved its innermost cells, thin wedges on the edge,
                // are thinner than the block is bent: they do not see their
                // own centre. As many of the first layers as it takes are
                // one cell (the core). That costs the wall nothing: a wedge
                // touches the wall along the edge only.
                label m = 1;
                bool found = false;
                cellShape q{0, point::zero, -1, -1};
                for( ; m <= nLay; ++m )
                {
                    groupCell(r, 0, m, cellFaces, wallSide);
                    q = shapeOf(cellFaces);
                    if( q.vol > 0 && q.worstHeight >= 0.05 ) { found = true; break; }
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
                label nTop = 1;
                if( jFail >= 0 )
                {
                    bool found2 = false;
                    for( label jt = jFail; jt >= m; --jt )
                    {
                        groupCell(r, jt, nLay, cellFaces, wallSide);
                        const cellShape q2 = shapeOf(cellFaces);
                        if( q2.vol > 0 && q2.worstHeight >= 0.05 ) { nTop = nLay - jt; found2 = true; break; }
                    }
                    if( !found2 ) { why[r] = 2; whyLayer[r] = jFail; whyValue[r] = failValue; return false; }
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
                    if( block ? q.worstHeight < 0.05 : q.worstFace < 0.05 )
                    {
                        why[r] = 2; whyLayer[r] = j; whyValue[r] = block ? q.worstHeight : q.worstFace;
                        // diagnostics: the faces of that cell that hardly see its centre
                        if( block && getenv("CFMESH_LAYER_DEBUG") )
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
            if( fitsFrom(1) ) return true;
            if( !tall || why[r] == 0 ) return false;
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
            return q.vol > 0 && q.worstFace > 0.01;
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
        std::vector<char> mode(nF0, 0);
        std::vector<label> roots;
        for( label f = 0; f < nF0; ++f ) if( capFace[f] && gRoot(f) == f ) roots.push_back(f);
        label nTakenApart = 0;
        for( size_t k = 0; k < roots.size(); ++k )
        {
            const label r = roots[k];
            if( members[r].size() == 1 )
            {
                mode[r] = (!(sliver[r] && !tallColumn(r)) && layersFit(r)) ? 0 : (oneCellFits(r) ? 1 : 2);
                continue;
            }
            if( layersFit(r) ) { mode[r] = 0; continue; }
            // (a block of a fan that cannot carry layers is taken apart like
            // any group: as one cell it is a giant beside the thin cells of
            // the blocks next to it, 138 degrees between them on a swept wing)
            if( getenv("CFMESH_LAYER_DEBUG") && blockFace[r] )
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
            for( const label f : parts )
            {
                core[f] = 1; coreSet[f] = 0; top[f] = 1;
                grp[f] = f; members[f].assign(1, f);
                vector a; point c;
                polyGeometry(nf[f], P, a, c);
                capArea[f] = mag(a);
            }
            for( const label f : parts )
            {
                mode[f] = (!(sliver[f] && !tallColumn(f)) && layersFit(f)) ? 0 : (oneCellFits(f) ? 1 : 2);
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
        label nJoined = 0, nJoinedSkew = 0;
        const scalar skewLimit = 3.2;
        if( layerJoinFailedColumns_ )
        {
            for( label pass = 0; pass < 2; ++pass )
                for( size_t k = 0; k < roots.size(); ++k )
                {
                    const label r = roots[k];
                    if( gRoot(r) != r || blockFace[r] ) continue;
                    const bool failed = mode[r] == 2;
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
                    if( !failed && !(pass == 0 && mode[r] == 1 && oneCellSkew(r) > skewLimit) ) continue;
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
                        if( failed && getenv("CFMESH_LAYER_DEBUG") )
                        {
                            std::vector<loop> cellFaces; vector wallSide;
                            groupCell(keep, 0, nLay, cellFaces, wallSide);
                            const cellShape q = shapeOf(cellFaces);
                            std::ofstream oj((std::string(getenv("CFMESH_LAYER_DEBUG")) + ".join").c_str(), std::ios::app);
                            oj << "   with " << label(with.size()) << ": vol " << q.vol << " worstFace " << q.worstFace << " skew " << oneCellSkew(keep) << "\n";
                        }
                        const bool fits = oneCellFits(keep);
                        if( fits && ((failed && pass == 1) || oneCellSkew(keep) <= skewLimit) )
                        {
                            mode[keep] = 1;
                            for( const label f : members[keep] ) { core[f] = 1; coreSet[f] = 0; top[f] = 1; }
                            ++(failed ? nJoined : nJoinedSkew);
                            break;
                        }
                        for( size_t i = 0; i < all.size(); ++i )
                        {
                            const label x = all[i];
                            members[x] = mem[i]; capArea[x] = area[i]; mode[x] = md[i];
                            for( const label f : members[x] ) grp[f] = x;
                        }
                    }
                }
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
            for( label f = 0; f < nF0; ++f )
            {
                if( !capFace[f] ) continue;
                vector a; point c;
                polyGeometry(nf[f], P, a, c);
                const label r = gRoot(f);
                os << f << ' ' << c.x() << ' ' << c.y() << ' ' << c.z() << ' ' << mag(a) << ' ' << nfPatch[f] << ' ' << r
                   << ' ' << members[r].size() << ' ' << label(mode[r]) << ' ' << label(why[r]) << "\n";
            }
        }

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
        label nCoreCells = 0;
        for( label f = 0; f < nF0; ++f )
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
            while( m < nLay && longest > limit*frac[m]*across ) ++m;
            core[f] = m;
            if( m > 1 ) ++nCoreCells;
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
        std::vector<char> deadFace(nF0, 0);
        label nOpen = 0;
        scalar areaOpen = 0;
        if( layerOpenFailedColumns_ )
            for( label f = 0; f < nF0; ++f )
                if( capFace[f] && gRoot(f) == f && mode[f] == 2 && members[f].size() == 1 )
                {
                    mode[f] = 3; deadFace[f] = 1; ++nOpen; areaOpen += capArea[f];
                }
        std::vector<label> colBase(nF0, -1);
        label nColumns = 0, nLayerCells = 0, nSingle = 0, nSingleFaces = 0, nNoColumn = 0;
        label nSingleWhy[6] = {0, 0, 0, 0, 0, 0};
        scalar areaAll = 0, areaSingle = 0, areaNone = 0;
        for( label f = 0; f < nF0; ++f )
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
                if( hair >= 0.1*std::sqrt(max(capArea[f], scalar(0))) )
                    failedLayerSpots().push_back(layerRetreat{foot, hair,
                        (nfPatch[f] >= 0 && nfPatch[f] < label(thick.size())) ? thick[nfPatch[f]] : scalar(0)});
                continue;
            }
            if( mode[f] == 3 ) { colBase[f] = nfOwn[f]; continue; }
            colBase[f] = nNewCells;
            if( mode[f] == 0 )
            {
                // (a core that reaches the joined top: one cell)
                if( core[f] - 1 > nLay - top[f] ) top[f] = nLay - core[f] + 1;
                const label nC = nLay - core[f] - top[f] + 2;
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
                ++nSingleWhy[sliver[f] ? 5 : min(max(label(why[f]), label(0)), label(4))];
            }
        }
        // a face without a column is not a cap face any more: a wall face.
        // Where it stands over a wall without layers (in a roll over the
        // rim of the layered walls), it is a face of that wall's patch: over
        // a slip floor it must not be a piece of no-slip wall.
        colPart_.next("layer columns: building the cells");
        label nNoColumnOnBare = 0;
        for( label f = 0; f < nF0; ++f )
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
            // (layer j from the wall: the core takes the first core[r], the top the last top[r])
            return mode[r] == 0 ? colBase[r] + (nLay - core[r] - top[r] + 1)
                                - (max(min(j, nLay - top[r]), core[r] - 1) - (core[r] - 1)) : colBase[r];
        };

        // ---- the points on a sharp edge with a fan. The feet of a fan's
        // hairs lie along the edge, and so does an edge of every face that
        // joins two of them: the wall faces of the columns beside the fan and
        // the lowest side faces. Each such face edge takes every foot that
        // lies between its ends, so all faces divide the line the same way
        // and the wedges need no wall face (it would have no area).
        std::unordered_map<label, std::vector<std::pair<label, scalar>>> knifeT;   // level-0 point -> its lines, place along each
        std::vector<std::vector<std::pair<scalar, label>>> knifeLinePts(keLineLength.size());
        std::vector<point> knifeVertex;
        if( layerEdgeFans_ && !keA.empty() )
        {
            for( label f = 0; f < nF0; ++f )
            {
                if( !capFace[f] || mode[gRoot(f)] == 2 ) continue;
                for( const label v : nf[f] )
                {
                    const label i = capIndex[v], r = root(i);
                    if( kf[i] < 0 || kf[r] < 0 || noHair[i] ) continue;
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
                    const scalar len = mag(keB[e] - keA[e]);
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
        auto withKnifePoints = [&](const poly& q) -> poly
        {
            if( knifeT.empty() ) return q;
            poly out;
            const label n = q.size();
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
                auto& pts = knifeLinePts[line];
                // (the surface's vertices between the two feet become points now)
                for( auto& tp : pts )
                    if( tp.second <= -2 )
                    {
                        const scalar lo = min(ta, tb), hi = max(ta, tb);
                        const bool between = keLineLength[line] > 0 && hi - lo > 0.5*keLineLength[line]
                                           ? (tp.first < lo || tp.first > hi) : (tp.first > lo && tp.first < hi);
                        if( !between ) continue;
                        const point x = knifeVertex[-2 - tp.second];
                        tp.second = P.size();
                        P.push_back(x);
                    }
                const scalar len = keLineLength[line];
                const bool round = len > 0 && mag(tb - ta) > 0.5*len;     // the short way crosses the line's start
                const label m = pts.size();
                // (never a point the face has already)
                auto put = [&](const label x)
                {
                    if( x >= 0 && std::find(q.begin(), q.end(), x) == q.end() && std::find(out.begin(), out.end(), x) == out.end() ) out.push_back(x);
                };
                if( !round )
                {
                    if( tb > ta ) { for( label k = 0; k < m; ++k ) if( pts[k].first > ta && pts[k].first < tb ) put(pts[k].second); }
                    else { for( label k = m - 1; k >= 0; --k ) if( pts[k].first < ta && pts[k].first > tb ) put(pts[k].second); }
                }
                else if( ta < tb )
                {
                    for( label k = m - 1; k >= 0; --k ) if( pts[k].first < ta ) put(pts[k].second);
                    for( label k = m - 1; k >= 0; --k ) if( pts[k].first > tb ) put(pts[k].second);
                }
                else
                {
                    for( label k = 0; k < m; ++k ) if( pts[k].first > ta ) put(pts[k].second);
                    for( label k = 0; k < m; ++k ) if( pts[k].first < tb ) put(pts[k].second);
                }
            }
            return out;
        };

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
            for( label r = 0; r < nF0; ++r )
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

        // the side faces of a column at one edge of its cap face
        std::vector<label> capWallPatch(nF0, -1);
        for( label f = 0; f < nF0; ++f ) if( capFace[f] ) capWallPatch[f] = nfPatch[f];
        auto sideFaces = [&](const label f, const size_t i, const label wallPatch)
        {
            const label u = nf[f][i], v = nf[f][(i + 1) % nf[f].size()];
            const bool fLayered = layered(f);
            const label g = nbrFace[f][i];
            const bool toColumn = g >= 0 && capFace[g];
            if( toColumn && (g < f || gRoot(g) == gRoot(f)) ) return;   // made from the other side, or inside a group
            if( toColumn && blockOutline.count(gRoot(g)) ) return;        // made with the block's outline
            if( toColumn && !fLayered && !layered(g) )
            {
                // two single cells: one face with every point of the two hairs
                poly q;
                q.push_back(lp(u, nLay));
                for( label j = nLay; j >= 0; --j ) q.push_back(lp(v, j));
                for( label j = 0; j < nLay; ++j ) q.push_back(lp(u, j));
                q = compact(q);
                if( q.size() < 3 ) return;
                q = withKnifePoints(q);
                const label ca = cellOf(f, 0), cb = cellOf(g, 0);
                if( ca == cb ) return;              // two open faces of one grid cell
                if( ca < cb ) addFace(q, ca, cb, -1);
                else { std::reverse(q.begin(), q.end()); addFace(q, cb, ca, -1); }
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
                label sp = g >= 0 ? nfPatch[g] : wallPatch;
                if( sp >= 0 && sp < nSurfPatches && flatRegion[sp] )
                {
                    const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                    for( const label w : q )
                        if( mag((P[w] - flatPoint[sp]) & flatNormal[sp]) > tolS ) { sp = wallPatch; break; }
                }
                // (only where the side becomes a piece of the layered wall itself. In a flat side plane
                // the strips stay, as beside them: one face there set the final repair off on a cylinder
                // between two planes, 124 merges where 16 had done, max non-orthogonality 78.8 -> 80.7.)
                if( sp == wallPatch )
                {
                    std::vector<poly> loops;
                    if( layerEdgeFansOblique_ ) cleanLoops(q, loops);
                    else loops.push_back(q);
                    for( const poly& w : loops ) addFace(w, cellOf(f, 0), -1, sp);
                    return;
                }
            }
            for( label j = 0; j < nLay; ++j )
            {
                poly q0 = compact(poly{lp(u, j + 1), lp(v, j + 1), lp(v, j), lp(u, j)});
                if( q0.size() < 3 ) continue;
                if( j == 0 ) q0 = withKnifePoints(q0);
                // (beside a fan in blocks hairs meet: no point twice in a face; a face pinched in a point is two)
                std::vector<poly> loops;
                if( layerEdgeFansOblique_ ) cleanLoops(q0, loops);
                else loops.push_back(q0);
                for( poly q : loops )
                if( toColumn )
                {
                    const label ca = cellOf(f, j), cb = cellOf(g, j);
                    if( ca == cb ) continue;
                    if( ca < cb ) addFace(q, ca, cb, -1);
                    else { std::reverse(q.begin(), q.end()); addFace(q, cb, ca, -1); }
                }
                else
                {
                    // the side of the column lies on the boundary next
                    // to it; a flat patch takes it only if it lies in
                    // the plane, otherwise it is part of the wall
                    label sp = g >= 0 ? nfPatch[g] : wallPatch;
                    if( sp >= 0 && sp < nSurfPatches && flatRegion[sp] )
                    {
                        const scalar tolS = max(1e-4*thickMax, 10*flatResidual[sp]);
                        for( const label w : q )
                            if( mag((P[w] - flatPoint[sp]) & flatNormal[sp]) > tolS ) { sp = wallPatch; break; }
                    }
                    addFace(q, cellOf(f, j), -1, sp);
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
                            cleanLoops(withKnifePoints(q), again);
                            if( again.size() == 1 ) q = again[0];
                        }
                        if( ca < cb ) addFace(q, ca, cb, -1);
                        else { std::reverse(q.begin(), q.end()); addFace(q, cb, ca, -1); }
                    }
                    j0 = j1 + 1;
                }
            }
        };

        label nCrossed = 0;
        for( label f = 0; f < nF0; ++f )
        {
            if( !capFace[f] ) continue;
            const poly L = nf[f];
            const label wallPatch = nfPatch[f];
            const bool fLayered = layered(f);
            if( fLayered )
            {
                vector a; point ctr;
                polyGeometry(L, P, a, ctr);
                for( const label v : L )
                    if( ((W[root(capIndex[v])] - P[v]) & a) <= 0 ) { ++nCrossed; break; }
            }

            // the cap face is now inside the mesh, under the column
            // (an open one goes: dropped at the end)
            if( !deadFace[f] )
            {
                nfBoundary[f] = 0;
                nfNei[f] = cellOf(f, nLay - 1);
                nfPatch[f] = -1;
            }
            // faces between the layers, same way round as the cap face
            // (a block of a fan: one per level for the whole block, made
            // with its first cap face)
            const auto outline = fLayered ? blockOutline.find(gRoot(f)) : blockOutline.end();
            if( fLayered && (outline == blockOutline.end() || gRoot(f) == f) )
                for( label j = nLay - 1; j >= 1; --j )
                {
                    poly lev;
                    for( const label v : (outline == blockOutline.end() ? L : outline->second) ) lev.push_back(lp(v, j));
                    if( cellOf(f, j) == cellOf(f, j - 1) ) continue;
                    if( outline == blockOutline.end() )
                    {
                        lev = compact(lev);
                        if( lev.size() >= 3 ) addFace(lev, cellOf(f, j), cellOf(f, j - 1), -1);
                    }
                    else
                    {
                        std::vector<poly> loops;
                        cleanLoops(lev, loops);
                        for( const poly& q : loops ) addFace(q, cellOf(f, j), cellOf(f, j - 1), -1);
                    }
                }
            // the wall face
            {
                poly lev;
                for( const label v : L ) lev.push_back(lp(v, 0));
                lev = compact(lev);
                if( lev.size() >= 3 && !wedgeFace[f] && !layerEdgeFansOblique_ ) addFace(withKnifePoints(lev), cellOf(f, 0), -1, wallPatchOf(L, wallPatch));
                else if( lev.size() >= 3 && !wedgeFace[f] )
                {
                    // (beside a fan in blocks hairs meet: no point twice in the wall face)
                    std::vector<poly> loops;
                    cleanLoops(withKnifePoints(lev), loops);
                    for( const poly& w : loops ) addFace(w, cellOf(f, 0), -1, wallPatchOf(L, wallPatch));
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
                        vector a; point ctr;
                        polyGeometry(q, P, a, ctr);
                        scalar longest = 0;
                        for( size_t i = 0; i < q.size(); ++i ) longest = max(longest, mag(P[q[i]] - P[q[(i + 1) % q.size()]]));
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
                        cleanLoops(withKnifePoints(q), again);
                        for( const poly& w : again ) addFace(w, cellOf(f, 0), -1, wallPatchOf(L, wallPatch));
                    }
                }
            }
            // side faces
            if( outline == blockOutline.end() )
                for( size_t i = 0; i < L.size(); ++i ) sideFaces(f, i, wallPatch);
            else if( gRoot(f) == f )
                blockSides(f, outline->second);
        }
        Info<< "Offset layers: " << nColumns << " columns of " << nLay << " layer cells ("
            << nLayerCells << " cells) between the cut and the wall; " << nFanFaces
            << " cap faces around sharp convex edges had their hairs spread (" << nFanPoints
            << " points), " << nFlatLeft << " still have a wall face without area, "
            << nTurnedLeft << " a wall face turned over (" << nPointed << " such faces had their feet put in one point, and "
            << nPointedAgain << " faces between them left with feet in a line); "
            << nCrossed << " columns have a hair pointing the wrong way" << endl;
        Info<< "Offset layers: " << nSliverFaces << " columns standing on under " << layerMinColumnFraction_
            << " of a grid face merged into a neighbour (" << nTakenApart << " merged groups taken apart again); "
            << nSingle << " columns (" << nSingleFaces << " cap faces, " << 100*areaSingle/max(areaAll, VSMALL)
            << " % of the layered area) made as one cell without layers, because their layer cells would be"
            << " invalid, pinched at the wall or lean more than " << layerMaxSkewDeg_ << " degrees ("
            << nSingleWhy[1] << " a layer cell without volume, " << nSingleWhy[2] << " a layer cell with a face that does not see its centre, "
            << nSingleWhy[3] << " pinched, " << nSingleWhy[4] << " leaning, " << nSingleWhy[5] + nSingleWhy[0] << " other); "
            << nJoined << " faces under which nothing fits, and " << nJoinedSkew << " cells without layers whose wall face"
            << " would be skewed, built as one cell with a face next to them; "
            << nOpen << " faces (" << 100*areaOpen/max(areaAll, VSMALL)
            << " %) where not even one cell fits were opened: the grid cell above reaches the wall there; "
            << nNoColumn << " faces (" << 100*areaNone/max(areaAll, VSMALL)
            << " %) got no column, the wall stands at the layers' outer edge there ("
            << nNoColumnOnBare << " of them over a wall without layers, and of its patch); "
            << nRimFeet << " points of the layers' outer edge at a rim of the layered walls stand on the wall next to them" << endl;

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
