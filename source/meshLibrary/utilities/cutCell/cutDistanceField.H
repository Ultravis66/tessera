/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Stage 2 of cutCellMesher::cut(): the signed distance of every grid point to the
    surface (to the layers' outer edge where a wall has offset layers), the thin-part
    warning, and grid points pushed off the surface.

    Included by cutCellMesher.C (at namespace level). Reads and completes the
    surface data: the orientation of each piece of the surface, the overlapping
    bodies, the walls facing each other across a gap, the knife edges and the
    concave edges of the layered walls. Fills the distance field (grid.phi,
    grid.raw) and moves grid points off the surface.
\*---------------------------------------------------------------------------*/

void cutCellMesher::cutDistanceField(surfaceData& surface, gridData& grid)
{
    // reads
    const triSurf& surf = surface.surf;
    const pointField& sp = surface.sp;
    const label nTri = surface.nTri;
    const label nSurfPatches = surface.nSurfPatches;
    const bool offsetLayers = surface.offsetLayers;
    const label nClipPlanes = surface.nClipPlanes;
    const scalar gapKappa = surface.gapKappa;
    const auto& triFlip = surface.triFlip; const auto& triComp = surface.triComp;
    const auto& compClosed = surface.compClosed; const auto& clipTri = surface.clipTri;
    const auto& fn = surface.fn; const auto& layeredRegion = surface.layeredRegion;
    const auto& thick = surface.thick; const auto& gapPartner = surface.gapFacing;      // (for finding the gaps)
    const faceListPMG& faces = grid.faces;
    const label nPoints = grid.nPoints;
    const label nFaces = grid.nFaces;
    const std::vector<scalar>& hP = grid.hP;
    const std::vector<char>& beyondPlane = grid.beyondPlane;
    // completes the surface data: orientation, overlapping bodies, gaps, knife and concave edges
    auto& nComp = surface.nComp; auto& nTriFlipped = surface.nTriFlipped;
    auto& compOrient = surface.compOrient; auto& hiddenActive = surface.hiddenActive;
    auto& maybeHidden = surface.maybeHidden; auto& compBody = surface.compBody;
    auto& compTris = surface.compTris; auto& compMin = surface.compMin; auto& compMax = surface.compMax;
    auto& compEnclosure = surface.compEnclosure;
    auto& maxThick = surface.maxThick; auto& keepClear = surface.keepClear;
    auto& hasKeepClear = surface.hasKeepClear; auto& keA = surface.keA; auto& keB = surface.keB;
    auto& keN1 = surface.keN1; auto& keN2 = surface.keN2; auto& keOut = surface.keOut;
    auto& ceA = surface.ceA; auto& ceB = surface.ceB; auto& ceMid = surface.ceMid;
    auto& ceOut = surface.ceOut; auto& ceH = surface.ceH; auto& ceThick = surface.ceThick;
    auto& ceVa = surface.ceVa; auto& ceVb = surface.ceVb; auto& ceLine = surface.ceLine;
    auto& ceGrid = surface.ceGrid; auto& ceCell = surface.ceCell; auto& ceOrigin = surface.ceOrigin;
    auto& keS1 = surface.keS1; auto& keS2 = surface.keS2; auto& keMid = surface.keMid;
    auto& keBisect = surface.keBisect; auto& keFlip = surface.keFlip; auto& keFan = surface.keFan;
    auto& keVa = surface.keVa; auto& keVb = surface.keVb; auto& keLine = surface.keLine;
    auto& keT0 = surface.keT0; auto& keLineLength = surface.keLineLength; auto& keH = surface.keH;
    auto& keLineTotal = surface.keLineTotal; auto& keLineStep = surface.keLineStep;
    auto& keThick = surface.keThick; auto& keLineCorner0 = surface.keLineCorner0;
    auto& keLineCorner1 = surface.keLineCorner1; auto& keLineEdges = surface.keLineEdges;
    auto& keAxis = surface.keAxis; auto& kePhi = surface.kePhi; auto& keBands = surface.keBands;
    auto& keN1a = surface.keN1a; auto& keN1b = surface.keN1b; auto& keN2a = surface.keN2a;
    auto& keN2b = surface.keN2b; auto& keAxA = surface.keAxA; auto& keAxB = surface.keAxB;
    auto& keLineBands = surface.keLineBands; auto& keTmin = surface.keTmin;
    auto& keLimit = surface.keLimit; auto& keGrid = surface.keGrid; auto& keCell = surface.keCell;
    auto& keOrigin = surface.keOrigin;
    // fills: the distance field (phi, raw below); moves grid points
    pointFieldPMG& points = grid.points;

    // ---- signed distance: octree inside/outside where known, else surface
    auto& phi = grid.phi; phi.assign(nPoints, 0);
    std::vector<signed char> known(nPoints, 0);     // 1 inside, -1 outside, 0 by surface
    std::vector<point> nearestP(nPoints);
    auto& raw = grid.raw; raw.resize(nPoints);
    std::vector<label> nearTri(nPoints, -1), nearFeature(nPoints, -1);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
    # endif
    for( label p = 0; p < nPoints; ++p )
    {
        const label leaf = octree_.findLeafContainingVertex(points[p]);
        if( leaf >= 0 )
        {
            const direction ct = octree_.returnLeaf(leaf).cubeType();
            if( ct & meshOctreeCubeBasic::INSIDE ) known[p] = 1;
            else if( ct & meshOctreeCubeBasic::OUTSIDE ) known[p] = -1;
        }
        // only as far as three leaf sizes (boxes of 0.75, 1.5 and 3): most
        // grid points are far from the surface and need a side, not a
        // distance; they take it from their neighbours below (farSide)
        // (with offset layers the search reaches past the layer thickness)
        label widen = 2;
        if( offsetLayers )
            widen = min(label(8), max(label(2), label(std::ceil(std::log2((maxThick/max(hP[p], VSMALL) + 1)/0.75)))));
        raw[p] = surface.rawSignedF(points[p], nearestP[p], nearTri[p], nearFeature[p], widen);
    }
    // past an exactly cut flat boundary the octree says outside, but the
    // surface continued past the plane decides there (the plane clips later)
    if( nClipPlanes )
        for( label p = 0; p < nPoints; ++p ) if( beyondPlane[p] ) known[p] = 0;
    // orientation of each patch: compare the surface sign with the octree's
    // inside/outside, using points whose nearest surface point lies inside a
    // triangle (edge and vertex pseudo-normals mix patches)
    std::vector<label> agreeC(nComp, 0), disagreeC(nComp, 0);
    for( label p = 0; p < nPoints; ++p )
    {
        if( !known[p] || raw[p] >= GREAT || mag(raw[p]) > 4*hP[p] || nearFeature[p] != 0 ) continue;
        const label c = triComp[nearTri[p]];
        ((raw[p] > 0) == (known[p] > 0)) ? ++agreeC[c] : ++disagreeC[c];
    }
    // pieces without a vote (small caps, strips between open seams): count
    // again with the points whose nearest surface point lies on an edge or
    // vertex of the piece
    for( label p = 0; p < nPoints; ++p )
    {
        if( !known[p] || raw[p] >= GREAT || mag(raw[p]) > 4*hP[p] || nearFeature[p] == 0 ) continue;
        const label c = triComp[nearTri[p]];
        if( agreeC[c] + disagreeC[c] == 0 )
            ((raw[p] > 0) == (known[p] > 0)) ? ++agreeC[c] : ++disagreeC[c];
    }
    label nNoVote = 0;
    for( label c = 0; c < nComp; ++c ) if( agreeC[c] + disagreeC[c] == 0 ) ++nNoVote;
    if( nNoVote )
        Info<< "Cut cells: WARNING: " << nNoVote << " surface pieces lie near no grid point"
            << " whose side is known; they keep the orientation of the surface file" << endl;
    for( label tI = 0; tI < nTri; ++tI ) if( triFlip[tI] < 0 ) ++nTriFlipped;
    // the triangles and bounds of each piece, whether it has a boundary cut
    // by its plane, and its volume as the file has its triangles (six times
    // it; about the first point of the surface, so far coordinates cost no digits)
    compTris.assign(nComp, std::vector<label>());
    compMin.assign(nComp, point(GREAT, GREAT, GREAT));
    compMax.assign(nComp, point(-GREAT, -GREAT, -GREAT));
    std::vector<char> hasClip(nComp, 0);
    std::vector<scalar> volFile(nComp, 0);
    for( label t = 0; t < nTri; ++t )
    {
        const label c = triComp[t];
        compTris[c].push_back(t);
        const point& a = sp[surf[t][0]];
        const point& b = sp[surf[t][1]];
        const point& d = sp[surf[t][2]];
        compMin[c] = min(compMin[c], min(a, min(b, d)));
        compMax[c] = max(compMax[c], max(a, max(b, d)));
        if( clipTri[t] ) hasClip[c] = 1;
        volFile[c] += triFlip[t]*((a - sp[0]) & ((b - sp[0]) ^ (d - sp[0])));
    }
    // ---- closed bodies that stick out through the closed piece of the
    // surface that encloses the domain: a part through a curved wall, a
    // wheel through a ground that has layers, the surfaces left as they
    // are, not trimmed against each other. (Through a flat boundary that is
    // cut by its plane, the plane does the cutting, and cutSurfaceData.H
    // has found such bodies already.) The side of a grid point goes by its
    // nearest triangle, and that is wrong on both sides of the enclosing
    // piece: past it, a point next to the body's surface is called "in the
    // flow" by the body, and inside the body a point next to the enclosing
    // piece is called "in the flow" by that piece. The octree is no help:
    // it takes the inside of such a body for flow, and the votes below then
    // turn the body the wrong way as often as not (cutSurfaceData.H). (A
    // sphere of radius 0.3 through a spherical boundary of radius 1, cut
    // cells without layers: the sphere turned inside out, 1.7 % too much
    // volume and 834 boundary faces off the surface, the farthest 0.117
    // from it, on a mesh that passes the mesh check; with layers on the
    // sphere the mesh check failed, skewness 4.40.)
    // So such a body is oriented by its own volume, its triangles facing
    // out of it. A point next to its surface that lies past the enclosing
    // piece is not in the flow, nor is a point next to the enclosing piece
    // that lies inside the body (insideOtherBody, by the winding number of
    // the one piece: 1 inside it, 0 outside). The domain is what lies
    // inside the enclosing piece and outside every body.
    // Which pieces: the enclosing piece is closed, and has a boundary cut
    // by its plane or faces inwards by the votes. The body is another
    // closed piece with part of its surface inside the enclosing piece and
    // part outside it (by the centres of its triangles), and the enclosing
    // piece holds at least twice the share of the body's surface that the
    // body holds of its (as in cutSurfaceData.H: the two cross each other,
    // and that tells which is which). A piece found to be a body encloses
    // nothing: the votes turn a body through the boundary inwards as often
    // as not, and a second body that overlaps it would pass for a body
    // through it.
    label nThroughHere = 0, nSetAside = 0;
    {
        surface.compWind.clear();
        surface.compWind.resize(nComp);
        std::vector<label> closedPieces;
        for( label c = 0; c < nComp; ++c ) if( compClosed[c] ) closedPieces.push_back(c);
        std::vector<scalar> areaC(nComp, 0);
        for( label t = 0; t < nTri; ++t )
            areaC[triComp[t]] += mag((sp[surf[t][1]] - sp[surf[t][0]]) ^ (sp[surf[t][2]] - sp[surf[t][0]]));
        auto apart = [&](const label a, const label b)
        {
            return compMin[a].x() > compMax[b].x() || compMax[a].x() < compMin[b].x()
                || compMin[a].y() > compMax[b].y() || compMax[a].y() < compMin[b].y()
                || compMin[a].z() > compMax[b].z() || compMax[a].z() < compMin[b].z();
        };
        // the area of piece a (twice it, as areaC) whose triangles have their centre inside the
        // closed piece b, and outside it. A centre on b's surface counts as neither: asked are the
        // two points a hundred-thousandth of the surface's size off the triangle on either side,
        // and they must agree. (A block standing on the floor of a box, its foot in the floor: seen
        // from a point in the plane of a triangle the solid angle of that triangle is plus or minus
        // 2 pi by the sign of a zero, the winding number came out 0 for some of the foot's triangles
        // and 1 for others, and the block passed for a body through the floor.)
        const scalar onSurface = 1e-5*surface.surfSize;
        std::vector<signed char> where;
        auto areasInOut = [&](const label a, const label b, scalar& in, scalar& out)
        {
            surface.buildPieceWinding(b);
            const std::vector<label>& T = compTris[a];
            const label n = label(T.size());
            where.assign(n, 0);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
            # endif
            for( label i = 0; i < n; ++i )
            {
                const labelledTri& tr = surf[T[i]];
                vector nrm = (sp[tr[1]] - sp[tr[0]]) ^ (sp[tr[2]] - sp[tr[0]]);
                const scalar ln = mag(nrm);
                if( ln < VSMALL ) continue;
                nrm *= onSurface/ln;
                label nIn = 0, nOut = 0;
                for( label k = 0; k < 2; ++k )
                {
                    const point x = (sp[tr[0]] + sp[tr[1]] + sp[tr[2]])/3.0 + (k ? nrm : vector(-nrm));
                    scalar w = 0;
                    if( !(x.x() < compMin[b].x() || x.y() < compMin[b].y() || x.z() < compMin[b].z()
                       || x.x() > compMax[b].x() || x.y() > compMax[b].y() || x.z() > compMax[b].z()) )
                        w = surface.pieceWinding(b, x);
                    if( w > 0.75 ) ++nIn; else if( w < 0.25 ) ++nOut;
                }
                where[i] = nIn == 2 ? 1 : (nOut == 2 ? -1 : 0);
            }
            // (summed in the order of the triangles: the same with any number of threads)
            in = 0;
            out = 0;
            for( label i = 0; i < n; ++i )
            {
                if( !where[i] ) continue;
                const labelledTri& tr = surf[T[i]];
                (where[i] > 0 ? in : out) += mag((sp[tr[1]] - sp[tr[0]]) ^ (sp[tr[2]] - sp[tr[0]]));
            }
        };
        auto turnedByVotes = [&](const label c) -> scalar
        {
            if( agreeC[c] + disagreeC[c] == 0 ) return 0;
            return (disagreeC[c] > agreeC[c] ? -1 : 1)*volFile[c];          // > 0: facing out of itself
        };
        std::vector<std::pair<label, label>> pairs;         // (enclosing piece, body)
        if( closedPieces.size() > 1 )
            for( const label e : closedPieces )
            {
                if( compEnclosure[e] >= 0 || !(hasClip[e] || turnedByVotes(e) < 0) ) continue;
                for( const label c : closedPieces )
                {
                    if( c == e || hasClip[c] || compEnclosure[c] >= 0 || apart(c, e) ) continue;
                    scalar inC, outC;
                    areasInOut(c, e, inC, outC);
                    if( inC <= 0 || outC <= 0 ) continue;
                    scalar inE, outE;
                    areasInOut(e, c, inE, outE);
                    if( inE*areaC[c] > 0.5*inC*areaC[e] ) continue;
                    pairs.push_back({e, c});
                }
            }
        std::vector<char> isBody(nComp, 0);
        for( const auto& pr : pairs ) isBody[pr.second] = 1;
        for( const auto& pr : pairs )
        {
            if( isBody[pr.first] ) { ++nSetAside; continue; }
            if( compEnclosure[pr.second] < 0 ) { compEnclosure[pr.second] = pr.first; ++nThroughHere; }
        }
        // the trees of these bodies and of their enclosing pieces stay (insideOtherBody)
        std::vector<char> keep(nComp, 0);
        for( label c = 0; c < nComp; ++c )
            if( compEnclosure[c] >= 0 ) { keep[c] = 1; keep[compEnclosure[c]] = 1; ++surface.nThroughBodies; }
        for( label c = 0; c < nComp; ++c )
        {
            if( keep[c] ) surface.buildPieceWinding(c);
            else if( !surface.compWind[c].nodes.empty() ) surface.compWind[c] = surfaceData::pieceWindingTree();
        }
        if( surface.nThroughBodies )
            Info<< "Cut cells: " << surface.nThroughBodies << " closed bodies stick out through the closed piece of the surface"
                << " that encloses the domain (" << (surface.nThroughBodies - nThroughHere) << " of them through flat boundaries"
                << " that are cut by their plane); the part of such a body past the enclosing piece takes no part in the"
                << " mesh, nor does the enclosing piece's part inside the body" << endl;
        if( nSetAside )
            Info<< "Cut cells: " << nSetAside << " more pairs of closed pieces cross with one sticking out of the other, the"
                << " other being such a body itself: it encloses nothing, and the two are bodies that overlap" << endl;
    }
    label agree = 0, disagree = 0, nFlipped = 0, nByVolume = 0;
    for( label c = 0; c < nComp; ++c )
    {
        // a closed body that sticks out through the enclosing piece: by its own volume, its triangles
        // facing out of it (the octree takes the inside of such a body for flow)
        if( compEnclosure[c] >= 0 )
        {
            ++nByVolume;
            if( volFile[c] < 0 ) { compOrient[c] = -1; ++nFlipped; }
            continue;
        }
        agree += max(agreeC[c], disagreeC[c]);
        disagree += min(agreeC[c], disagreeC[c]);
        if( disagreeC[c] > agreeC[c] ) { compOrient[c] = -1; ++nFlipped; }
    }
    Info<< "Cut cells: surface in " << nComp << " consistently oriented pieces ("
        << nTriFlipped << " triangles turned to match their neighbours); "
        << nFlipped << " pieces turned to face the domain";
    if( nByVolume )
        Info<< " (" << nByVolume << " closed bodies that stick out through the boundary of the domain face out of"
            << " themselves, whatever the octree says of their inside)";
    Info<< endl;
    if( nFlipped )
    {
        // the nearest points stay; only the sign follows the new normals
        surface.buildNormals();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
        # endif
        for( label p = 0; p < nPoints; ++p )
        {
            if( nearTri[p] < 0 ) continue;
            const vector d = points[p] - nearestP[p];
            scalar dw; bool fluid;
            if( surface.seamFeature(nearTri[p], nearFeature[p])
             && surface.seamWedgeAt(nearTri[p], nearFeature[p], points[p], nullptr, dw, fluid) ) { raw[p] = fluid ? dw : -dw; continue; }
            raw[p] = ((d & surface.pseudoNormal(nearTri[p], nearFeature[p])) >= 0) ? mag(d) : -mag(d);
        }
    }
    // ---- bodies that overlap (see insideOtherBody): which pieces are closed
    // bodies, which triangles may lie inside another body, and the grid
    // points next to such triangles that are inside one
    {
        compBody.assign(nComp, 0);
        std::vector<scalar> vol(nComp, 0);
        for( label t = 0; t < nTri; ++t )
        {
            const label c = triComp[t];
            const point& a = sp[surf[t][0]];
            const point& b = sp[surf[t][1]];
            const point& d = sp[surf[t][2]];
            // (about the first point of the surface, so far coordinates cost no digits)
            vol[c] += triFlip[t]*compOrient[c]*((a - sp[0]) & ((b - sp[0]) ^ (d - sp[0])))/6.0;
        }
        // a body: a closed piece that the votes above have oriented, with
        // its normals facing out of it. Not a piece with faces that are cut
        // exactly by their plane: those take no part in the distance field,
        // get no vote and keep the orientation of the file, and a domain
        // box seen as a body has every point of the domain inside it.
        // (A body that sticks out through the enclosing piece is one whatever its votes.)
        label nBodies = 0;
        for( label c = 0; c < nComp; ++c )
            if( (compClosed[c] && !hasClip[c] && agreeC[c] + disagreeC[c] > 0 && vol[c] > 0) || compEnclosure[c] >= 0 )
            {
                compBody[c] = 1;
                ++nBodies;
            }
        maybeHidden.assign(nTri, 0);
        label nMaybe = 0;
        if( nBodies > 1 || surface.nThroughBodies )
            for( label t = 0; t < nTri; ++t )
            {
                const point lo = min(sp[surf[t][0]], min(sp[surf[t][1]], sp[surf[t][2]]));
                const point hi = max(sp[surf[t][0]], max(sp[surf[t][1]], sp[surf[t][2]]));
                for( label c = 0; c < nComp && !maybeHidden[t]; ++c )
                {
                    if( c == triComp[t] || !compBody[c] ) continue;
                    if( lo.x() <= compMax[c].x() && hi.x() >= compMin[c].x() && lo.y() <= compMax[c].y() && hi.y() >= compMin[c].y()
                     && lo.z() <= compMax[c].z() && hi.z() >= compMin[c].z() ) { maybeHidden[t] = 1; ++nMaybe; }
                }
            }
        // every triangle of a body that sticks out through the enclosing piece: the points next to
        // it are asked whether they lie past that piece
        if( surface.nThroughBodies )
            for( label t = 0; t < nTri; ++t )
                if( !maybeHidden[t] && compEnclosure[triComp[t]] >= 0 ) { maybeHidden[t] = 1; ++nMaybe; }
        hiddenActive = nMaybe > 0;
        if( hiddenActive )
        {
            label nInside = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nInside)
            # endif
            for( label p = 0; p < nPoints; ++p )
            {
                if( nearTri[p] < 0 || raw[p] >= GREAT || raw[p] < 0 || !maybeHidden[nearTri[p]] ) continue;
                if( surface.insideOtherBody(points[p], triComp[nearTri[p]]) ) { raw[p] = -mag(raw[p]); ++nInside; }
            }
            Info<< "Cut cells: " << nBodies << " closed bodies, " << nMaybe << " triangles within the bounds of another body;"
                << " " << nInside << " grid points next to a part of one body's surface that lies inside another body are not in"
                << " the flow (overlapping bodies are meshed as their union)";
            if( surface.nThroughBodies )
                Info<< "; with the " << surface.nThroughBodies << " bodies that stick out through the enclosing piece: every"
                    << " triangle of such a body is counted, and the grid points past the enclosing piece";
            Info<< endl;
        }
    }

    // the surface decides the side; the octree only where the nearest surface
    // point lies on an open seam (there the pseudo-normal means nothing) or no
    // surface point was found. (The octree's inside/outside fill can leak
    // through open seams, e.g. into a blade: trusting it there put fluid
    // inside the blade.)
    std::unordered_map<unsigned long long, label> edgeUse;
    for( label tI = 0; tI < nTri; ++tI )
        for( label k = 0; k < 3; ++k ) ++edgeUse[edgeKey(surf[tI][k], surf[tI][(k + 1) % 3])];
    std::vector<char> openVertex(sp.size(), 0);
    for( const auto& kv : edgeUse )
        if( kv.second == 1 )
        {
            openVertex[label(kv.first >> 32)] = 1;
            openVertex[label(kv.first & 0xffffffffULL)] = 1;
        }
    auto onOpenSeam = [&](const label tri, const label feature)
    {
        if( tri < 0 || feature <= 0 ) return false;
        const labelledTri& tr = surf[tri];
        if( feature >= 4 ) return bool(openVertex[tr[feature - 4]]);
        const label a = tr[feature - 1], b = tr[feature % 3];
        const auto it = edgeUse.find(edgeKey(a, b));
        return it != edgeUse.end() && it->second == 1;
    };
    // ---- grid points whose nearest surface point lies on an open seam: their
    // side by the winding number of the whole surface. Where two patches meet
    // without sharing their points (a blade standing on a hub, each triangulated
    // on its own), each has an edge that one triangle uses, and the pseudo-normal
    // there is that triangle's own normal: it says on which side of the
    // triangle's plane a point lies, not on which side of the surface. (Rotor 37:
    // the hub's edge under the blade lies 0.08 mm inside the blade. A grid point
    // in the blade root, 0.8 mm from that edge and above the hub's plane, came out
    // in the flow, and the octree knew no side there. The cut left a pocket of
    // cells inside the blade; sheet layers grew into it and the mesh check failed
    // on a face there, skewness 4.04, with either sheet method.) The winding
    // number is the solid angle the surface fills as seen from the point, over
    // 4 pi. It does not go by the nearest triangle: with the normals facing the
    // domain it is 1 in the domain (as counted here) and another whole number
    // outside it, and a seam much narrower than the point's distance from it
    // changes it little. Far triangles are taken together, group by group (a
    // tree over the triangles: a group farther than seamWindingBeta times its
    // radius counts as one dipole at its centre of area), so a point costs the
    // triangles near it and a few groups, not the whole surface.
    std::vector<signed char> seamSide(nPoints, 0);     // 1 in the domain, -1 outside, 0 not decided here
    label nSeamPoints = 0, nSeamTurned = 0, nSeamUnclear = 0;
    {
        const char* seamEnv = std::getenv("CFMESH_SEAM_WINDING");       // 0: off; check: compare with the sum over all triangles
        const bool seamOff = seamEnv && std::string(seamEnv) == "0";
        const bool seamCheck = seamEnv && std::string(seamEnv) == "check";
        std::vector<label> seamPts;
        if( !seamOff )
            for( label p = 0; p < nPoints; ++p )
                if( raw[p] < GREAT && nearTri[p] >= 0 && !(nClipPlanes && beyondPlane[p]) && onOpenSeam(nearTri[p], nearFeature[p]) )
                    seamPts.push_back(p);
        if( !seamPts.empty() )
        {
            struct windNode { point c; scalar r2; vector dipole; label first, last, left, right; };
            const scalar pi4 = 4*constant::mathematical::pi;
            const scalar beta2 = sqr(scalar(4));
            std::vector<label> order(nTri);
            std::iota(order.begin(), order.end(), label(0));
            std::vector<point> cen(nTri);
            std::vector<vector> areaV(nTri);                // half the cross product, facing the domain
            for( label t = 0; t < nTri; ++t )
            {
                const point& a = sp[surf[t][0]];
                const point& b = sp[surf[t][1]];
                const point& c = sp[surf[t][2]];
                cen[t] = (a + b + c)/3.0;
                areaV[t] = (0.5*triFlip[t]*compOrient[triComp[t]])*((b - a) ^ (c - a));
            }
            std::vector<windNode> nodes;
            nodes.reserve(nTri/2 + 8);
            std::function<label(label, label)> build = [&](const label first, const label last) -> label
            {
                const label id = label(nodes.size());
                nodes.push_back(windNode());
                point lo(GREAT, GREAT, GREAT), hi(-GREAT, -GREAT, -GREAT), c(vector::zero);
                vector dipole(vector::zero);
                scalar areaSum = 0;
                for( label i = first; i < last; ++i )
                {
                    const label t = order[i];
                    const scalar ar = mag(areaV[t]);
                    c += ar*cen[t]; areaSum += ar; dipole += areaV[t];
                    lo = min(lo, cen[t]); hi = max(hi, cen[t]);
                }
                c = areaSum > VSMALL ? point(c/areaSum) : point(0.5*(lo + hi));
                scalar r2 = 0;
                for( label i = first; i < last; ++i )
                    for( label k = 0; k < 3; ++k ) r2 = max(r2, magSqr(sp[surf[order[i]][k]] - c));
                label left = -1, right = -1;
                if( last - first > 8 )
                {
                    const vector ext = hi - lo;
                    const direction ax = (ext.x() >= ext.y() && ext.x() >= ext.z()) ? 0 : (ext.y() >= ext.z() ? 1 : 2);
                    const label mid = (first + last)/2;
                    std::nth_element(order.begin() + first, order.begin() + mid, order.begin() + last,
                        [&](const label s, const label t) { return cen[s][ax] < cen[t][ax]; });
                    left = build(first, mid);
                    right = build(mid, last);
                }
                windNode& nd = nodes[id];
                nd.c = c; nd.r2 = r2; nd.dipole = dipole; nd.first = first; nd.last = last; nd.left = left; nd.right = right;
                return id;
            };
            if( nTri ) build(0, nTri);
            // (a triangle's solid angle is positive where its normal faces away from the point)
            auto triAngle = [&](const label t, const point& x) -> scalar
            {
                const vector a = sp[surf[t][0]] - x, b = sp[surf[t][1]] - x, c = sp[surf[t][2]] - x;
                const scalar la = mag(a), lb = mag(b), lc = mag(c);
                const scalar den = la*lb*lc + (a & b)*lc + (b & c)*la + (c & a)*lb;
                return triFlip[t]*compOrient[triComp[t]]*2*std::atan2(a & (b ^ c), den);
            };
            auto windingAt = [&](const point& x) -> scalar
            {
                if( nodes.empty() ) return 0;
                scalar w = 0;
                label stack[128];
                label n = 0;
                stack[n++] = 0;
                while( n )
                {
                    const windNode& nd = nodes[stack[--n]];
                    const vector d = nd.c - x;
                    const scalar d2 = magSqr(d);
                    if( d2 > beta2*nd.r2 ) { w += (nd.dipole & d)/(d2*std::sqrt(d2)); continue; }
                    if( nd.left < 0 || n > 124 )
                    {
                        for( label i = nd.first; i < nd.last; ++i ) w += triAngle(order[i], x);
                        continue;
                    }
                    stack[n++] = nd.left;
                    stack[n++] = nd.right;
                }
                return -w/pi4;
            };
            // does the winding number tell the sides apart on this surface? Asked of points whose side
            // is not in doubt: the octree knows it, the nearest surface point lies inside a triangle and
            // the two agree. (A piece of the surface that faces the wrong way and got no vote shifts the
            // number near it; then the seam points keep the rule they had.)
            label nAsked = 0, nRight = 0;
            {
                std::vector<label> sure;
                for( label p = 0; p < nPoints; ++p )
                    if( known[p] && raw[p] < GREAT && nearFeature[p] == 0 && mag(raw[p]) <= 4*hP[p]
                     && !(nClipPlanes && beyondPlane[p]) && ((raw[p] > 0) == (known[p] > 0)) )
                        sure.push_back(p);
                const label stride = max(label(1), label(sure.size()/400));
                std::vector<label> asked;
                for( label i = 0; i < label(sure.size()); i += stride ) asked.push_back(sure[i]);
                nAsked = label(asked.size());
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 16) reduction(+ : nRight)
                # endif
                for( label i = 0; i < nAsked; ++i )
                {
                    const label p = asked[i];
                    if( (mag(windingAt(points[p]) - 1) < 0.25) == (raw[p] > 0) ) ++nRight;
                }
            }
            const bool trusted = nAsked >= 20 && nRight >= 0.98*nAsked;
            scalar worstDiff = 0;
            if( trusted )
            {
                nSeamPoints = label(seamPts.size());
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
                # endif
                for( label i = 0; i < nSeamPoints; ++i )
                {
                    const label p = seamPts[i];
                    const scalar w = windingAt(points[p]);
                    if( mag(w - std::round(w)) < 0.25 ) seamSide[p] = mag(w - 1) < 0.25 ? 1 : -1;
                    if( seamCheck )
                    {
                        scalar all = 0;
                        for( label t = 0; t < nTri; ++t ) all += triAngle(t, points[p]);
                        # ifdef USE_OMP
                        # pragma omp critical(cutCellSeamWinding)
                        # endif
                        worstDiff = max(worstDiff, mag(w + all/pi4));
                    }
                }
                for( const label p : seamPts ) if( !seamSide[p] ) ++nSeamUnclear;
            }
            if( seamCheck )
                Info<< "Cut cells: winding number at " << nSeamPoints << " seam points: " << label(nodes.size())
                    << " groups of triangles; largest difference from the sum over all " << nTri << " triangles "
                    << worstDiff << endl;
            if( !trusted )
                Info<< "Cut cells: " << label(seamPts.size()) << " grid points have their nearest surface point on an open seam;"
                    << " the winding number of the surface does not tell the sides apart here (" << nRight << " of " << nAsked
                    << " points of known side agree with it), so they keep the side by the seam's triangle or the octree" << endl;
        }
    }
    label nSignFixed = 0, nOctreeOverruled = 0;
    auto settle = [&](const label p)
    {
        scalar d = raw[p] >= GREAT ? hP[p] : raw[p];
        if( seamSide[p] )
        {
            // (the side the old rule gave: the octree's where it knew one and disagreed, else the seam triangle's)
            const bool was = (known[p] && ((d > 0) != (known[p] > 0))) ? known[p] > 0 : d > 0;
            if( was != (seamSide[p] > 0) ) ++nSeamTurned;
            d = seamSide[p]*max(mag(d), SMALL);
            raw[p] = d;
        }
        else if( known[p] && ((d > 0) != (known[p] > 0)) )
        {
            if( raw[p] >= GREAT || onOpenSeam(nearTri[p], nearFeature[p]) )
            {
                d = known[p]*max(mag(d), SMALL);
                ++nSignFixed;
            }
            else ++nOctreeOverruled;
        }
        phi[p] = d;
    };
    std::vector<char> farPoint(nPoints, 0);
    label nFar = 0;
    for( label p = 0; p < nPoints; ++p )
    {
        if( raw[p] >= GREAT ) { farPoint[p] = 1; ++nFar; }
        else settle(p);
    }
    // far points: no triangle within three leaf sizes, so no edge at such a
    // point crosses the surface and the point lies on the same side as every
    // neighbour. The side spreads from the points next to the surface, edge
    // by edge (sweeps over the faces, forwards and backwards, until settled)
    label nFarSided = 0, nFarConflicts = 0;
    // Points that no surface separates. A grid edge whose one end lies farther
    // from every triangle than the edge is long cannot cross the surface, so
    // its two ends are on the same side; so are the ends of an edge at a far
    // point. The points joined by such edges form groups, and a group has one
    // side: that of most of its points whose own side is known from the
    // surface. A point's own side goes by the nearest triangle found and the
    // pseudo-normal of the feature the nearest point lies on, and that is
    // wrong where two features are equally near to within rounding (a wing's
    // trailing edge at the tip, its last panel 0.1 mm long: a grid point 1.4 m
    // away, 2.7 of its cell's size, took the neighbouring vertex for the
    // nearest and came out inside the wing; the cells round it were cut away
    // and left a closed pocket of wall faces in mid-air). Not with flat
    // boundaries cut exactly: the surface continued past its edges is no
    // triangle, and can pass between such points (see below).
    label nSideCorrected = 0, nSideGroups = 0;
    std::vector<signed char> groupSide;
    if( !nClipPlanes )
    {
        std::vector<label> parent(nPoints);
        for( label p = 0; p < nPoints; ++p ) parent[p] = p;
        auto root = [&](label x)
        {
            while( parent[x] != x ) { parent[x] = parent[parent[x]]; x = parent[x]; }
            return x;
        };
        for( label fI = 0; fI < nFaces; ++fI )
        {
            const face& f = faces[fI];
            forAll(f, i)
            {
                const label a = f[i], b = f.nextLabel(i);
                if( a > b ) continue;                   // (each edge of a face once; an edge comes up in several faces)
                const scalar len = 1.01*mag(points[a] - points[b]);
                if( !(farPoint[a] || farPoint[b] || mag(raw[a]) > len || mag(raw[b]) > len) ) continue;
                const label ra = root(a), rb = root(b);
                if( ra != rb ) parent[ra] = rb;
            }
        }
        std::vector<label> votes(nPoints, 0);
        for( label p = 0; p < nPoints; ++p )
            if( !farPoint[p] && phi[p] != 0 ) votes[root(p)] += phi[p] > 0 ? 1 : -1;
        groupSide.assign(nPoints, 0);
        for( label p = 0; p < nPoints; ++p )
        {
            const label r = root(p);
            if( r == p && votes[r] != 0 ) ++nSideGroups;
            const signed char sd = votes[r] > 0 ? 1 : (votes[r] < 0 ? -1 : 0);
            groupSide[p] = sd;
            if( !sd || farPoint[p] || phi[p] == 0 || (phi[p] > 0) == (sd > 0) ) continue;
            // (only a point that is itself more than an edge from the surface, or tied to one: a point
            // in a group of its own keeps its side)
            phi[p] = -phi[p];
            raw[p] = -raw[p];
            ++nSideCorrected;
        }
    }
    {
        std::vector<signed char> side(nPoints, 0);
        for( label p = 0; p < nPoints; ++p )
            if( !farPoint[p] && phi[p] != 0 ) side[p] = phi[p] > 0 ? 1 : -1;
        if( !groupSide.empty() )
            for( label p = 0; p < nPoints; ++p )
                if( farPoint[p] && groupSide[p] ) { side[p] = groupSide[p]; ++nFarSided; }
        // With flat boundaries cut exactly, the surface in the distance
        // field is continued past its edges, without limit, so it can pass
        // between two points that are far from every triangle (the floor
        // ahead of a plate continued from the plate: far points above and
        // below it are neighbours). A far point then takes its side from
        // the octree, not from its neighbours: outside only where the
        // octree says so and the point lies within every such boundary
        // (inside a thick body); everything past a boundary counts as
        // inside and is clipped away later. (Taken from the neighbours, the
        // side from below the continued floor spread upwards and 11 % of a
        // flat-plate domain was cut away.)
        if( nClipPlanes )
            for( label p = 0; p < nPoints; ++p )
                if( farPoint[p] ) side[p] = (!beyondPlane[p] && known[p] < 0) ? -1 : 1;
        // Not inside a closed body that sticks out through the enclosing
        // piece, on either side of a boundary: the octree takes the inside
        // of such a body for flow. (A core of cells was left inside the body,
        // cut off from the flow and removed as a region of its own: 378 cells
        // in a sphere over an edge of a box.)
        if( nClipPlanes && surface.nThroughBodies )
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
            # endif
            for( label p = 0; p < nPoints; ++p )
                if( farPoint[p] && side[p] > 0 && surface.insideThroughBody(points[p]) ) side[p] = -1;
        }
        bool changed = nFar > 0;
        for( label sweep = 0; changed && sweep < 100000; ++sweep )
        {
            changed = false;
            for( label k = 0; k < nFaces; ++k )
            {
                const face& f = faces[(sweep & 1) ? nFaces - 1 - k : k];
                forAll(f, i)
                {
                    const label a = f[i], b = f.nextLabel(i);
                    if( side[a] && !side[b] && farPoint[b] ) { side[b] = side[a]; changed = true; ++nFarSided; }
                    else if( side[b] && !side[a] && farPoint[a] ) { side[a] = side[b]; changed = true; ++nFarSided; }
                }
            }
        }
        for( label fI = 0; fI < nFaces; ++fI )
        {
            const face& f = faces[fI];
            forAll(f, i)
            {
                const label a = f[i], b = f.nextLabel(i);
                if( (farPoint[a] || farPoint[b]) && side[a]*side[b] < 0 ) ++nFarConflicts;
            }
        }
        // a far point is at least three times its shortest edge from the
        // surface; one that no neighbour reached keeps the octree's side
        for( label p = 0; p < nPoints; ++p )
        {
            if( !farPoint[p] ) continue;
            if( side[p] ) raw[p] = side[p]*3*hP[p];
            settle(p);
        }
    }
    if( const char* probe = std::getenv("CFMESH_CUT_PROBE") )
    {
        // debugging: "x y z;x y z;...": the grid point nearest each, with what decided its side
        std::string str(probe);
        std::size_t at = 0;
        while( at < str.size() )
        {
            std::size_t e = str.find(';', at);
            if( e == std::string::npos ) e = str.size();
            scalar x, y, z;
            if( std::sscanf(str.substr(at, e - at).c_str(), "%lf %lf %lf", &x, &y, &z) == 3 )
            {
                const point q(x, y, z);
                label best = -1; scalar bd = GREAT;
                for( label pp = 0; pp < nPoints; ++pp ) { const scalar dd = magSqr(points[pp] - q); if( dd < bd ) { bd = dd; best = pp; } }
                if( best >= 0 )
                {
                    const label pp = best;
                    Info<< "CUT_PROBE asked " << q << " grid point " << points[pp] << " h " << hP[pp] << " far " << label(farPoint[pp])
                        << " raw " << raw[pp] << " phi " << phi[pp] << " octree " << label(known[pp])
                        << " tri " << nearTri[pp] << " feature " << nearFeature[pp];
                    if( nearTri[pp] >= 0 )
                        Info<< " patch " << surf[nearTri[pp]].region() << " nearest " << nearestP[pp]
                            << " pseudoNormal " << surface.pseudoNormal(nearTri[pp], nearFeature[pp]) << " faceNormal " << fn[nearTri[pp]]
                            << " tri points " << sp[surf[nearTri[pp]][0]] << sp[surf[nearTri[pp]][1]] << sp[surf[nearTri[pp]][2]];
                    Info<< endl;
                }
            }
            at = e + 1;
        }
    }
    Info<< "Cut cells: " << nFar << " points far from the surface took their side from their"
        << " neighbours (" << nFar - nFarSided << " not reached, "
        << nFarConflicts << " edges between far points of opposite sides)" << endl;
    if( nSideCorrected )
        Info<< "Cut cells: " << nSideCorrected << " points that no surface separates from their neighbours"
            << " (farther from it than their grid edges are long) had taken the other side by their nearest"
            << " triangle: they take the side of their group of points (" << nSideGroups << " groups)" << endl;
    if( nSeamPoints )
        Info<< "Cut cells: " << nSeamPoints << " grid points have their nearest surface point on an open seam (an edge"
            << " that one triangle uses): " << nSeamPoints - nSeamUnclear << " take their side from the winding number of"
            << " the surface, " << nSeamTurned << " of them the other side than the seam's triangle or the octree gave; "
            << nSeamUnclear << " lie where the number is between sides and keep that rule" << endl;
    Info<< "Cut cells: " << nOctreeOverruled << " points where the octree's inside/outside"
        << " disagreed with the surface follow the surface" << endl;
    Info<< "Cut cells: orientation votes " << agree << " for, " << disagree
        << " against; " << nSignFixed << " point signs taken from the octree" << endl;

    // ---- parts of the surface thinner than the cells there. The cut takes
    // one crossing of the surface per grid edge, so a part thinner than a
    // cell (a blade's edges, a thin plate) is not followed: it comes out
    // blunt or with steps, on a mesh that still passes every check
    // (Rotor37 with 1 mm cells on blades 0.3 to 2 mm thick: 3 to 5 % of the
    // blade area off the surface). Measured here and reported per patch.
    // From a point half a cell behind each triangle: is another sheet of
    // the surface, facing the other way, nearer than the cell size?
    {
        const label nReg = surf.patches().size();
        std::vector<scalar> areaAll(nReg, 0), areaThin(nReg, 0), thickSum(nReg, 0), cellSum(nReg, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label t = 0; t < nTri; ++t )
        {
            const label A = surf[t].region();
            if( A < 0 || A >= nReg || mag(fn[t]) < VSMALL || clipTri[t] ) continue;
            const labelledTri& tri = surf[t];
            const point c = (sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
            const scalar area = 0.5*mag((sp[tri[1]] - sp[tri[0]]) ^ (sp[tri[2]] - sp[tri[0]]));
            const vector n = fn[t]/mag(fn[t]);          // into the flow
            const label leaf = octree_.findLeafContainingVertex(c);
            if( leaf < 0 ) continue;
            const scalar h = octree_.returnLeaf(leaf).size(octree_.rootBox());
            // behind the triangle, at a quarter and at half a cell
            scalar thickness = GREAT;
            for( const scalar depth : {0.25, 0.5} )
            {
                const point x = c - (depth*h)*n;
                point q; scalar d2; label t2, B;
                octree_.findNearestSurfacePointWithin(q, d2, t2, B, x, h);
                if( B < 0 || t2 < 0 || t2 >= nTri || t2 == t || mag(fn[t2]) < VSMALL ) continue;
                // the other side of the part: faces away from this one
                if( (fn[t2] & n) > -0.5*mag(fn[t2]) ) continue;
                const scalar th = mag(q - c);
                if( ((c - q) & n) < 0.5*th ) continue;       // not behind this triangle
                thickness = min(thickness, th);
            }
            # ifdef USE_OMP
            # pragma omp critical(cutCellThinParts)
            # endif
            {
                areaAll[A] += area;
                if( thickness < h )
                {
                    areaThin[A] += area;
                    thickSum[A] += area*thickness;
                    cellSum[A] += area*h;
                }
            }
        }
        for( label A = 0; A < nReg; ++A )
            if( areaAll[A] > VSMALL && areaThin[A] > 0.005*areaAll[A] )
                Info<< "Cut cells: WARNING: patch " << surf.patches()[A].name() << ": "
                    << 100*areaThin[A]/areaAll[A] << " % of its area is on a part thinner than the cells there"
                    << " (there the part is " << thickSum[A]/areaThin[A] << " thick on average and the cells "
                    << cellSum[A]/areaThin[A] << "). The cut cannot follow a part thinner than a cell: it comes out"
                    << " blunt or stepped, and a part well under a cell thick can vanish from the mesh altogether"
                    << (cutThinParts_ && !offsetLayers
                            ? " (cutThinParts is on: such parts are cut against the triangles and kept)."
                        : offsetLayers
                            ? ". Use cells of half that thickness or less there (localRefinement on the patch, or"
                              " edgeMeshRefinement along its thin edges): with offset layers nothing else keeps such a"
                              " part (cutCell/cutThinParts does not act together with them), and where it vanishes"
                              " the flow passes through the part."
                            : ". Use cells of half that thickness or less there (localRefinement on the patch, or"
                              " edgeMeshRefinement along its thin edges), or set cutCell/cutThinParts yes (experimental),"
                              " which keeps parts thinner than a cell.")
                    << endl;
    }

    // ---- walls that face each other across a gap (see limitedThickness)
    if( gapKappa > 0 )
    {
        const label nReg = surf.patches().size();
        const scalar reach = maxThick/gapKappa;
        std::vector<label> hits(size_t(nReg)*nReg, 0);
        std::vector<scalar> narrowest(size_t(nReg)*nReg, GREAT);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label t = 0; t < nTri; ++t )
        {
            const label A = surf[t].region();
            if( A < 0 || A >= nReg || !gapPartner[A] || mag(fn[t]) < VSMALL ) continue;
            const labelledTri& tri = surf[t];
            const point c = (sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
            const vector n = fn[t]/mag(fn[t]);          // into the flow
            boolList mask(gapPartner);
            mask[A] = false;
            // from points above the triangle: the nearest other wall, if it
            // lies ahead and faces this way
            for( label k = 1; k <= 4; ++k )
            {
                const point x = c + (0.25*k*reach)*n;
                point q; scalar d2; label t2, B;
                octree_.findNearestSurfacePointWithin(q, d2, t2, B, x, reach, &mask);
                if( B < 0 || t2 < 0 || t2 >= nTri || mag(fn[t2]) < VSMALL ) continue;
                const vector v = q - c;
                const scalar g = mag(v);
                if( g < VSMALL || (v & n) < 0.7*g || (fn[t2] & n) > -0.7*mag(fn[t2]) ) continue;
                # ifdef USE_OMP
                # pragma omp critical(cutCellGapPartners)
                # endif
                {
                    ++hits[size_t(A)*nReg + B];
                    narrowest[size_t(A)*nReg + B] = min(narrowest[size_t(A)*nReg + B], g);
                }
                break;
            }
        }
        // patches that touch: they share a surface point
        std::vector<char> touch(size_t(nReg)*nReg, 0);
        {
            std::vector<label> first(sp.size(), -1);
            std::vector<std::vector<label>> more(sp.size());
            for( label t = 0; t < nTri; ++t )
            {
                const label A = surf[t].region();
                if( A < 0 || A >= nReg ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label v = surf[t][k];
                    if( first[v] < 0 ) first[v] = A;
                    else if( first[v] != A && std::find(more[v].begin(), more[v].end(), A) == more[v].end() ) more[v].push_back(A);
                }
            }
            for( label v = 0; v < label(sp.size()); ++v )
                for( const label B : more[v] )
                {
                    touch[size_t(first[v])*nReg + B] = touch[size_t(B)*nReg + first[v]] = 1;
                    for( const label C : more[v] ) if( C != B ) touch[size_t(C)*nReg + B] = 1;
                }
        }
        std::vector<char> faces(size_t(nReg)*nReg, 0);
        for( label A = 0; A < nReg; ++A )
            for( label B = 0; B < nReg; ++B )
                if( A != B && hits[size_t(A)*nReg + B] + hits[size_t(B)*nReg + A] >= 2 )
                {
                    faces[size_t(A)*nReg + B] = 1;
                    if( A < B )
                        Info<< "Offset layers: " << surf.patches()[A].name() << " and " << surf.patches()[B].name()
                            << " face each other across a gap (narrowest "
                            << min(narrowest[size_t(A)*nReg + B], narrowest[size_t(B)*nReg + A])
                            << "): the layers of each take at most " << layerGapShare_ << " of it" << endl;
                }
        for( label A = 0; A < nSurfPatches; ++A )
        {
            if( !layeredRegion[A] ) continue;
            for( label B = 0; B < nReg; ++B )
            {
                if( B == A ) continue;
                if( faces[size_t(A)*nReg + B] ) keepClear[A][B] = true;
                if( touch[size_t(A)*nReg + B] )
                    for( label C = 0; C < nReg; ++C )
                        if( C != A && faces[size_t(B)*nReg + C] ) keepClear[A][C] = true;
            }
            forAll(keepClear[A], B) if( keepClear[A][B] ) hasKeepClear[A] = 1;
            if( hasKeepClear[A] )
            {
                Info<< "Offset layers: the layers of " << surf.patches()[A].name() << " thin out towards";
                forAll(keepClear[A], B) if( keepClear[A][B] ) Info<< ' ' << surf.patches()[B].name();
                Info<< endl;
            }
        }
    }

    // ---- knife edges of the layered walls (see edgeLimit)
    if( offsetLayers && maxThick > 0 )
    {
        const scalar cosMax = std::cos(layerEdgeAngleDeg_*constant::mathematical::pi/180.0);
        const scalar cosConcave = std::cos(layerConcaveAngleDeg_*constant::mathematical::pi/180.0);
        std::unordered_map<unsigned long long, label> firstTri;
        scalar thinnest = GREAT;
        label nLimiting = 0;
        for( label t = 0; t < nTri; ++t )
        {
            const label A = surf[t].region();
            if( A < 0 || A >= nSurfPatches || !layeredRegion[A] || mag(fn[t]) < VSMALL ) continue;
            for( label k = 0; k < 3; ++k )
            {
                const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                const auto ins = firstTri.emplace(edgeKey(a, b), t);
                if( ins.second ) continue;
                const label o = ins.first->second;
                if( o < 0 ) continue;                    // more than two triangles
                ins.first->second = -1;
                const vector n1 = fn[o]/mag(fn[o]), n2 = fn[t]/mag(fn[t]);
                const point c1 = (sp[surf[o][0]] + sp[surf[o][1]] + sp[surf[o][2]])/3.0;
                const point c2 = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0;
                if( ((c2 - c1) & n1) >= 0 )
                {
                    // the walls turn towards each other: a concave corner
                    if( !layerConcaveEdges_ || (n1 & n2) > cosConcave ) continue;
                    vector tng = sp[b] - sp[a];
                    if( mag(tng) < VSMALL ) continue;
                    tng /= mag(tng);
                    vector mid = n1 - n2; mid -= (mid & tng)*tng;
                    vector out = n1 + n2; out -= (out & tng)*tng;
                    if( mag(mid) < 1e-6 || mag(out) < 1e-6 ) continue;
                    const label leaf = octree_.findLeafContainingVertex(0.5*(sp[a] + sp[b]));
                    if( leaf < 0 ) continue;
                    ceA.push_back(sp[a]); ceB.push_back(sp[b]);
                    ceVa.push_back(a); ceVb.push_back(b);
                    ceMid.push_back(mid/mag(mid)); ceOut.push_back(out/mag(out));
                    ceH.push_back(octree_.returnLeaf(leaf).size(octree_.rootBox()));
                    ceThick.push_back(max(thick[A], thick[surf[o].region()]));
                    continue;
                }
                if( (n1 & n2) > cosMax ) continue;
                const point m = 0.5*(sp[a] + sp[b]);
                const label leaf = octree_.findLeafContainingVertex(m);
                if( leaf < 0 ) continue;
                // the thickness the layers keep at this edge: the asked number of cells; without one, a
                // cell where the layers are several cells thick (round such an edge the columns all
                // run into the edge: a stack of 4 to 17 cells at a wing's tip and trailing edge gave
                // lumps of wall at the corners and thousands of steep faces, 2026-11-29), else all of it
                const scalar hEdge = octree_.returnLeaf(leaf).size(octree_.rootBox());
                const scalar thickEdge = max(thick[A], thick[surf[o].region()]);
                // (not with the fans in blocks: they are made for thick stacks, and thinning on top of them
                // cost the lens with a curved rim 45 -> 118 faces over 70 degrees)
                const bool thinAuto = layerEdgeThickness_ <= 0 && layerEdgeThinFrom_ > 0 && !layerEdgeFansOblique_
                                   && thickEdge > layerEdgeThinFrom_*hEdge;
                const scalar tMin = layerEdgeThickness_ > 0 ? layerEdgeThickness_*hEdge : (thinAuto ? hEdge : scalar(0));
                // away from the solid, midway between the walls: against the
                // directions that run from the edge into each wall (the sum
                // of the normals vanishes at a knife edge)
                vector tng = sp[b] - sp[a];
                if( mag(tng) < VSMALL ) continue;
                tng /= mag(tng);
                vector s1 = c1 - sp[a]; s1 -= (s1 & tng)*tng;
                vector s2 = c2 - sp[a]; s2 -= (s2 & tng)*tng;
                if( mag(s1) < VSMALL || mag(s2) < VSMALL ) continue;
                vector out = -(s1/mag(s1) + s2/mag(s2));
                if( mag(out) < 1e-6 ) continue;
                out /= mag(out);
                keA.push_back(sp[a]);
                keB.push_back(sp[b]);
                keH.push_back(octree_.returnLeaf(leaf).size(octree_.rootBox()));
                keThick.push_back(max(thick[A], thick[surf[o].region()]));
                keVa.push_back(a);
                keVb.push_back(b);
                keN1.push_back(n1);
                keN2.push_back(n2);
                keOut.push_back(out);
                keS1.push_back(s1/mag(s1));
                keS2.push_back(s2/mag(s2));
                {
                    vector m = n1 - n2;
                    m -= (m & tng)*tng;
                    keMid.push_back(m/max(mag(m), VSMALL));
                }
                keBisect.push_back((n1 & n2) < std::cos(100.0*constant::mathematical::pi/180.0) ? 1 : 0);
                {
                    const vector ax = ((n1 ^ out) & tng) >= 0 ? tng : vector(-tng);
                    scalar phi = std::atan2((n1 ^ n2) & ax, n1 & n2);
                    if( phi < 0 ) phi += 2*constant::mathematical::pi;
                    keAxis.push_back(ax);
                    kePhi.push_back(phi);
                    keBands.push_back(max(label(1), label(std::ceil(phi/(0.25*constant::mathematical::pi) - 1e-6))));
                }
                keFan.push_back(layerEdgeFans_ && max(mag(tng.x()), max(mag(tng.y()), mag(tng.z()))) > 1 - 1e-8 ? 1 : 0);
                keTmin.push_back(tMin);
                if( tMin > 0 && tMin < thickEdge ) { ++nLimiting; thinnest = min(thinnest, tMin); }
                else if( layerEdgeThickness_ <= 0 ) keTmin.back() = GREAT;      // (no limit from this edge)
            }
        }
        keLimit = nLimiting > 0;
        // ---- rims: a layered wall that ends at a sharp convex edge with a wall that has no layers (the
        // side of a blade against its tip). The layers roll over such an edge onto the bare wall. At
        // their whole thickness that roll is a poor end: its cells are wedges that stand on the edge,
        // and each grid cell beside it takes a side face of every layer of several columns (13 to 28
        // faces); the final repair absorbs those cells, and each leaves a lump of wall as high as the
        // layers there. Thinning the layers at the places that failed and meshing again (the retreat)
        // moved the lumps along the rim: Rotor 37 with a tip gap, 669 places thinned, 69 columns and
        // as many grid cells absorbed in the mesh after. So the layers thin towards the whole rim
        // from the start, as they do towards the places they retreat from: a tenth of their thickness
        // at the edge, growing by knifeEdgeSlope times the distance from it. The bare wall is found
        // by its distance, not by shared points: two surfaces that meet need not share any.
        // A tenth is still an end the grid cannot follow: on cells three to ten times that size the
        // faces across the rim ran from the layers' outer edge, a tenth of the layers off the side,
        // straight onto the bare wall. They were wall faces standing off the wall, with the sides of
        // the last columns open beside them (Rotor 37 with a bare tip: 12 800 boundary faces with a
        // point off the surface, all along the two tip rims; 100 with layers on the tip). So the
        // layers thin to nothing instead and stop short of the rim: for rimClearCells cells beside
        // it the wall has none and is cut like the bare wall next to it, the rim between them
        // sharp, and from there the layers grow by the same slope. Their last columns are wedges
        // that close on the layered wall itself (cutLayerColumns: a point of the outer edge that
        // lies on a wall is its own foot).
        {
            boolList bare(layeredRegion.size());
            forAll(bare, r) bare[r] = !layeredRegion[r];
            std::vector<label> nRimOf(nSurfPatches, 0);
            label nRimTies = 0;
            for( label t = 0; t < nTri; ++t )
            {
                const label A = surf[t].region();
                if( A < 0 || A >= nSurfPatches || !layeredRegion[A] || mag(fn[t]) < VSMALL || thick[A] <= 0 ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                    const auto it = firstTri.find(edgeKey(a, b));
                    if( it == firstTri.end() || it->second < 0 ) continue;      // (layered on both sides)
                    vector tng = sp[b] - sp[a];
                    if( mag(tng) < VSMALL ) continue;
                    tng /= mag(tng);
                    const point m = 0.5*(sp[a] + sp[b]);
                    const label leaf = octree_.findLeafContainingVertex(m);
                    if( leaf < 0 ) continue;
                    const scalar h = octree_.returnLeaf(leaf).size(octree_.rootBox());
                    point q; scalar d2; label t2, B;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, B, m, 0.3*min(thick[A], h), &bare);
                    if( B < 0 || B >= nSurfPatches || t2 < 0 || t2 >= nTri || mag(fn[t2]) < VSMALL ) continue;
                    const vector n1 = fn[t]/mag(fn[t]);
                    vector s1 = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0 - m;
                    s1 -= (s1 & tng)*tng;
                    if( mag(s1) < VSMALL ) continue;
                    // convex: each wall falls away behind the other
                    auto convexWith = [&](const label tb) -> bool
                    {
                        const vector n2 = fn[tb]/mag(fn[tb]);
                        if( (n1 & n2) > cosMax ) return false;
                        vector s2 = (sp[surf[tb][0]] + sp[surf[tb][1]] + sp[surf[tb][2]])/3.0 - m;
                        s2 -= (s2 & tng)*tng;
                        if( mag(s2) < VSMALL ) return false;
                        return (n2 & s1) <= -0.17*mag(s1) && (n1 & s2) <= -0.17*mag(s2);
                    };
                    if( !convexWith(t2) ) continue;
                    // and with every other bare triangle as near: the edge may lie on several (a far field
                    // that goes on under a body trimmed to it, buried in the solid and facing out of the
                    // flow, and the far field beside the body, which faces the flow: a concave junction).
                    // (Taken with the buried one alone: a sphere trimmed to a curved far field that it
                    // meets at 101 degrees had six of its trim edges taken for rims, its layers thinned to
                    // nothing beside them, and the first pass left 28 to 109 faces off the wall there.)
                    {
                        const scalar dq = std::sqrt(max(d2, scalar(0)));
                        const scalar tie = dq + max(1e-6*h, 1e-9*surface.surfSize);
                        DynList<label> near;
                        octree_.findTrianglesInBox(boundBox(m - vector(tie, tie, tie), m + vector(tie, tie, tie)), near);
                        bool all = true;
                        forAll(near, ni)
                        {
                            const label tb = near[ni];
                            if( tb == t2 || tb < 0 || tb >= nTri ) continue;
                            const label rb = surf[tb].region();
                            if( rb < 0 || rb >= label(bare.size()) || !bare[rb] || mag(fn[tb]) < VSMALL ) continue;
                            label feature = 0;
                            const point qb = closestOnTriangle(m, sp[surf[tb][0]], sp[surf[tb][1]], sp[surf[tb][2]], feature);
                            if( mag(qb - m) > tie ) continue;
                            if( !convexWith(tb) ) { all = false; break; }
                        }
                        if( !all ) { ++nRimTies; continue; }
                    }
                    surface.rmA.push_back(sp[a]); surface.rmB.push_back(sp[b]);
                    surface.rmClear.push_back(layerRimClear_*h);
                    ++nRimOf[B];
                }
            }
            if( nRimTies )
                Info<< "Offset layers: " << nRimTies << " open edges of a layered wall look like a sharp convex edge with"
                    << " the bare wall nearest to them but meet another bare wall there as closely that they do not (a"
                    << " wall that goes on under the layered one, buried): not taken for a rim" << endl;
            if( !surface.rmA.empty() )
            {
                scalar widest = 0;
                for( const scalar w : surface.rmClear ) widest = max(widest, w);
                surface.rmCell = widest + maxThick/max(layerEdgeSlope_, scalar(0.05));
                surface.rmOrigin = sp[0];
                forAll(sp, i) surface.rmOrigin = min(surface.rmOrigin, sp[i]);
                surface.rmOrigin -= vector(2*surface.rmCell, 2*surface.rmCell, 2*surface.rmCell);
                for( label e = 0; e < label(surface.rmA.size()); ++e )
                {
                    const vector lo = (min(surface.rmA[e], surface.rmB[e]) - surface.rmOrigin)/surface.rmCell - vector(1, 1, 1);
                    const vector hi = (max(surface.rmA[e], surface.rmB[e]) - surface.rmOrigin)/surface.rmCell + vector(1, 1, 1);
                    for( label i = label(std::floor(lo.x())); i <= label(std::floor(hi.x())); ++i )
                        for( label j = label(std::floor(lo.y())); j <= label(std::floor(hi.y())); ++j )
                            for( label kk = label(std::floor(lo.z())); kk <= label(std::floor(hi.z())); ++kk )
                                surface.rmGrid[surface.keKey(i, j, kk)].push_back(e);
                }
                for( label r = 0; r < nSurfPatches; ++r )
                    if( nRimOf[r] )
                    {
                        Info<< "Offset layers: the layers end at a sharp convex edge with " << surf.patches()[r].name()
                            << ", which has none (" << nRimOf[r] << " edges of the surface): ";
                        if( layerRimClear_ > 0 )
                            Info<< "they thin to nothing towards that edge and stop " << layerRimClear_ << " cells short of it"
                                << " (boundaryLayers/rimClearCells), growing by " << layerEdgeSlope_ << " x the distance from"
                                << " there. Give " << surf.patches()[r].name() << " boundary layers as well to carry them"
                                << " round the edge" << endl;
                        else
                            Info<< "they thin towards that edge, to a tenth of their thickness there, growing by "
                                << layerEdgeSlope_ << " x the distance from it" << endl;
                    }
            }
        }
        // ---- seams: a layered wall's open rim that ends on another layered wall. Two surfaces that
        // meet without sharing points (a blade standing on a hub whose triangles do not match the
        // blade's: Rotor 37) have no edge of the triangulation between them, so the loop above does
        // not see their corner, and the layers' outer edge cuts it off as it did before concave edges
        // were followed (that blade's root: the wall up to 1.4 layer thicknesses off the surface, two
        // thirds of all such area on that mesh). An open edge with another layered wall within reach
        // of its middle, the two walls turned towards each other, is a concave edge like the others.
        // Where two rims run along each other (the hub's hole under the blade and the blade's own
        // rim), the one with the shorter edges is taken: it follows the corner more closely.
        label nSeamEdges = 0;
        if( layerConcaveEdges_ && layerSeamReach_ > 0 )
        {
            // the edges with one layered triangle; of those, the ones no other triangle uses
            std::unordered_map<unsigned long long, label> uses;
            for( const auto& kv : firstTri ) if( kv.second >= 0 ) uses.emplace(kv.first, 0);
            if( !uses.empty() )
                for( label t = 0; t < nTri; ++t )
                    for( label k = 0; k < 3; ++k )
                    {
                        const auto it = uses.find(edgeKey(surf[t][k], surf[t][(k + 1) % 3]));
                        if( it != uses.end() ) ++it->second;
                    }
            struct seamEdge { label a, b; scalar len, h, thick; vector n1, n2; };
            std::vector<seamEdge> cand;
            boolList mask(layeredRegion);
            for( label t = 0; t < nTri && !uses.empty(); ++t )
            {
                const label A = surf[t].region();
                if( A < 0 || A >= nSurfPatches || !layeredRegion[A] || mag(fn[t]) < VSMALL ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                    const auto it = uses.find(edgeKey(a, b));
                    if( it == uses.end() || it->second != 1 ) continue;
                    vector tng = sp[b] - sp[a];
                    const scalar len = mag(tng);
                    if( len < VSMALL ) continue;
                    tng /= len;
                    const point m = 0.5*(sp[a] + sp[b]);
                    const label leaf = octree_.findLeafContainingVertex(m);
                    if( leaf < 0 ) continue;
                    const scalar h = octree_.returnLeaf(leaf).size(octree_.rootBox());
                    point q; scalar d2; label t2, B;
                    mask[A] = false;
                    octree_.findNearestSurfacePointWithin(q, d2, t2, B, m, layerSeamReach_*min(thick[A], h), &mask);
                    mask[A] = true;
                    if( B < 0 || t2 < 0 || t2 >= nTri || mag(fn[t2]) < VSMALL ) continue;
                    const vector n1 = fn[t]/mag(fn[t]), n2 = fn[t2]/mag(fn[t2]);
                    if( (n1 & n2) > cosConcave ) continue;
                    // concave: this wall rises on the flow side of the other
                    vector s1 = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0 - sp[a];
                    s1 -= (s1 & tng)*tng;
                    if( mag(s1) < VSMALL || (n2 & s1) < 0.17*mag(s1) ) continue;
                    seamEdge c;
                    c.a = a; c.b = b; c.len = len; c.h = h; c.thick = max(thick[A], thick[B]); c.n1 = n1; c.n2 = n2;
                    cand.push_back(c);
                }
            }
            std::sort(cand.begin(), cand.end(), [](const seamEdge& x, const seamEdge& y)
            { return x.len < y.len || (x.len == y.len && (x.a < y.a || (x.a == y.a && x.b < y.b))); });
            for( const seamEdge& c : cand )
            {
                vector tng = sp[c.b] - sp[c.a];
                tng /= c.len;
                const point m = 0.5*(sp[c.a] + sp[c.b]);
                // not along a concave edge already there (the other wall's rim, or an edge the walls share)
                bool dup = false;
                for( size_t e = 0; e < ceA.size() && !dup; ++e )
                {
                    const vector ab = ceB[e] - ceA[e];
                    const scalar l2 = ab & ab;
                    if( l2 < VSMALL ) continue;
                    const scalar u = max(scalar(0), min(scalar(1), ((m - ceA[e]) & ab)/l2));
                    dup = mag(m - (ceA[e] + u*ab)) < ceThick[e] && mag(tng & ab) > 0.866*std::sqrt(l2);
                }
                if( dup ) continue;
                vector mid = c.n1 - c.n2; mid -= (mid & tng)*tng;
                vector out = c.n1 + c.n2; out -= (out & tng)*tng;
                if( mag(mid) < 1e-6 || mag(out) < 1e-6 ) continue;
                ceA.push_back(sp[c.a]); ceB.push_back(sp[c.b]);
                ceVa.push_back(c.a); ceVb.push_back(c.b);
                ceMid.push_back(mid/mag(mid)); ceOut.push_back(out/mag(out));
                ceH.push_back(c.h);
                ceThick.push_back(c.thick);
                ++nSeamEdges;
            }
        }
        // the concave edges: lines (edges that share an end and continue each other), and a grid to find them by
        if( !ceA.empty() )
        {
            const label nE = ceA.size();
            ceLine.resize(nE);
            for( label e = 0; e < nE; ++e ) ceLine[e] = e;
            auto root = [&](label x) { while( ceLine[x] != x ) { ceLine[x] = ceLine[ceLine[x]]; x = ceLine[x]; } return x; };
            std::unordered_map<label, std::vector<label>> at;
            for( label e = 0; e < nE; ++e ) { at[ceVa[e]].push_back(e); at[ceVb[e]].push_back(e); }
            for( const auto& kv : at )
                for( size_t i = 0; i < kv.second.size(); ++i )
                    for( size_t j = i + 1; j < kv.second.size(); ++j )
                    {
                        const label e1 = kv.second[i], e2 = kv.second[j];
                        vector t1 = ceB[e1] - ceA[e1], t2 = ceB[e2] - ceA[e2];
                        t1 /= max(mag(t1), VSMALL); t2 /= max(mag(t2), VSMALL);
                        if( mag(t1 & t2) > 0.866 ) ceLine[root(e1)] = root(e2);
                    }
            for( label e = 0; e < nE; ++e ) ceLine[e] = root(e);
            scalar reach = 0;
            for( label e = 0; e < nE; ++e ) reach = max(reach, 2.2*ceThick[e] + 1.5*ceH[e]);
            ceCell = reach;
            ceOrigin = sp[0];
            forAll(sp, i) ceOrigin = min(ceOrigin, sp[i]);
            ceOrigin -= vector(2*ceCell, 2*ceCell, 2*ceCell);
            for( label e = 0; e < nE; ++e )
            {
                const vector lo = (min(ceA[e], ceB[e]) - ceOrigin)/ceCell - vector(1, 1, 1);
                const vector hi = (max(ceA[e], ceB[e]) - ceOrigin)/ceCell + vector(1, 1, 1);
                for( label i = label(std::floor(lo.x())); i <= label(std::floor(hi.x())); ++i )
                    for( label j = label(std::floor(lo.y())); j <= label(std::floor(hi.y())); ++j )
                        for( label k = label(std::floor(lo.z())); k <= label(std::floor(hi.z())); ++k )
                            ceGrid[surface.keKey(i, j, k)].push_back(e);
            }
            Info<< "Offset layers: " << nE << " sharp concave edges between layered walls (their walls turn by "
                << layerConcaveAngleDeg_ << " degrees or more): the layers follow them into the corner";
            if( nSeamEdges > 0 )
                Info<< "; " << nSeamEdges << " of them are seams, where the open rim of one wall ends on another wall"
                    << " that shares no points with it";
            Info<< endl;
        }
        // the edges joined into lines
        {
            const label nE = keA.size();
            std::unordered_map<label, std::vector<label>> at;
            for( label e = 0; e < nE; ++e ) { at[keVa[e]].push_back(e); at[keVb[e]].push_back(e); }
            keLine.assign(nE, -1); keT0.assign(nE, 0); keFlip.assign(nE, 0);
            auto otherEnd = [&](const label e, const label v) { return keVa[e] == v ? keVb[e] : keVa[e]; };
            for( label e0 = 0; e0 < nE; ++e0 )
            {
                if( keLine[e0] >= 0 ) continue;
                label e = e0, v = keVa[e0];
                bool closed = false;
                for( label guard = 0; guard <= nE; ++guard )
                {
                    const std::vector<label>& L = at[v];
                    if( L.size() != 2 ) break;
                    const label en = L[0] == e ? L[1] : L[0];
                    if( en == e0 ) { closed = true; break; }
                    v = otherEnd(en, v); e = en;
                }
                if( closed ) { e = e0; v = keVa[e0]; }
                const label line = keLineLength.size();
                keLineCorner0.push_back(!closed && at[v].size() >= 3 ? 1 : 0);
                scalar t = 0;
                label ePrev = -1;
                for( label guard = 0; guard <= nE; ++guard )
                {
                    // which wall is the first: the same all along the line
                    // (each edge took the triangle it met first; left so, the
                    // angle round the fan runs the other way on some edges)
                    if( ePrev >= 0
                     && (keN1[e] & keN1[ePrev]) + (keN2[e] & keN2[ePrev]) < (keN1[e] & keN2[ePrev]) + (keN2[e] & keN1[ePrev]) )
                    {
                        std::swap(keN1[e], keN2[e]);
                        std::swap(keS1[e], keS2[e]);
                        keMid[e] = -keMid[e];
                        keAxis[e] = -keAxis[e];
                    }
                    ePrev = e;
                    keLine[e] = line; keT0[e] = t; keFlip[e] = keVa[e] != v ? 1 : 0;
                    if( label(keLineEdges.size()) <= line ) keLineEdges.resize(line + 1);
                    keLineEdges[line].push_back(e);
                    t += mag(keB[e] - keA[e]);
                    v = otherEnd(e, v);
                    const std::vector<label>& L = at[v];
                    if( L.size() != 2 ) break;
                    const label en = L[0] == e ? L[1] : L[0];
                    if( keLine[en] >= 0 ) break;
                    e = en;
                }
                keLineLength.push_back(closed ? t : 0);
                keLineTotal.push_back(t);
                keLineCorner1.push_back(!closed && at[v].size() >= 3 ? 1 : 0);
            }
            // a fan only along a straight run: an edge whose neighbour along
            // the line does not run the same way has none (one edge of a
            // faceted round rim can lie along the grid by chance)
            std::vector<char> keep(keFan);
            for( label e = 0; e < nE; ++e )
            {
                if( !keFan[e] ) continue;
                const vector te = keB[e] - keA[e];
                for( const label v : {keVa[e], keVb[e]} )
                {
                    const std::vector<label>& L = at[v];
                    if( L.size() != 2 ) continue;
                    const label en = L[0] == e ? L[1] : L[0];
                    const vector tn = keB[en] - keA[en];
                    if( !keFan[en] || mag(te & tn) < (1 - 1e-8)*mag(te)*mag(tn) ) keep[e] = 0;
                }
            }
            keFan.swap(keep);
            // the frame of the fan at the two ends of each edge: the mean with the next edge of its line
            keN1a = keN1; keN1b = keN1; keN2a = keN2; keN2b = keN2; keAxA = keAxis; keAxB = keAxis;
            keLineBands.assign(keLineTotal.size(), 1);
            for( label e = 0; e < nE; ++e )
            {
                keLineBands[keLine[e]] = max(keLineBands[keLine[e]], keBands[e]);
                for( int end = 0; end < 2; ++end )
                {
                    const std::vector<label>& L = at[end == 0 ? keVa[e] : keVb[e]];
                    if( L.size() != 2 ) continue;
                    const label en = L[0] == e ? L[1] : L[0];
                    if( keLine[en] != keLine[e] ) continue;
                    vector n1 = keN1[e] + keN1[en], n2 = keN2[e] + keN2[en], ax = keAxis[e] + keAxis[en];
                    if( mag(n1) < 1e-6 || mag(n2) < 1e-6 || mag(ax) < 1e-6 ) continue;
                    (end == 0 ? keN1a : keN1b)[e] = n1/mag(n1);
                    (end == 0 ? keN2a : keN2b)[e] = n2/mag(n2);
                    (end == 0 ? keAxA : keAxB)[e] = ax/mag(ax);
                }
            }
            // the other sharp edges: a fan in blocks (cutLayerFans.H), the
            // planes across each line about a cell apart
            if( layerEdgeFansOblique_ )
            {
                // Only where the layers are thick against the cells
                // (knifeEdgeFansFrom cells, on average along the line).
                // With thinner layers the old way does well (columns spread
                // over the walls beside the edge), and the layers' outer
                // edge turns round the sharp edge inside single cut cells:
                // divided along the rays, its pieces face away from those
                // cells' centres (propeller, layers 0.76 cells thick: 510
                // such cells).
                std::vector<scalar> hSum(keLineTotal.size(), 0), ratio(keLineTotal.size(), 0);
                std::vector<label> hN(keLineTotal.size(), 0);
                for( label e = 0; e < nE; ++e ) { hSum[keLine[e]] += keH[e]; ratio[keLine[e]] += keThick[e]/max(keH[e], VSMALL); ++hN[keLine[e]]; }
                for( label e = 0; e < nE; ++e )
                    if( !keFan[e] && ratio[keLine[e]] >= layerEdgeFansFrom_*hN[keLine[e]] ) keFan[e] = 2;
                keLineStep.assign(keLineTotal.size(), GREAT);
                for( label l = 0; l < label(keLineTotal.size()); ++l )
                {
                    const scalar h = hSum[l]/scalar(max(hN[l], label(1)));
                    const label n = max(label(1), label(std::floor(keLineTotal[l]/max(h, VSMALL) + 0.5)));
                    keLineStep[l] = keLineTotal[l]/scalar(n);
                }
            }
        }
        if( !keA.empty() )
        {
            // (kept for the retreat: at such an edge thinning has a floor, see nextLayerRetreat)
            for( label e = 0; e < label(keA.size()); ++e ) lastKnifeEdges().push_back(std::make_pair(keA[e], keB[e]));
            keCell = maxThick/max(layerEdgeSlope_, scalar(0.05));
            keOrigin = sp[0];
            forAll(sp, i) keOrigin = min(keOrigin, sp[i]);
            keOrigin -= vector(2*keCell, 2*keCell, 2*keCell);
            for( label e = 0; e < label(keA.size()); ++e )
            {
                const vector lo = (min(keA[e], keB[e]) - keOrigin)/keCell - vector(1, 1, 1);
                const vector hi = (max(keA[e], keB[e]) - keOrigin)/keCell + vector(1, 1, 1);
                for( label i = label(std::floor(lo.x())); i <= label(std::floor(hi.x())); ++i )
                    for( label j = label(std::floor(lo.y())); j <= label(std::floor(hi.y())); ++j )
                        for( label k = label(std::floor(lo.z())); k <= label(std::floor(hi.z())); ++k )
                            keGrid[surface.keKey(i, j, k)].push_back(e);
            }
            label nFanEdges = 0;
            for( const char c : keFan ) if( c ) ++nFanEdges;
            Info<< "Offset layers: " << label(keA.size()) << " sharp convex edges on the layered walls (their walls turn by "
                << layerEdgeAngleDeg_ << " degrees or more)";
            if( layerEdgeFans_ )
                Info<< ", " << nFanEdges << " of them along a grid direction: those get a fan of wedge columns";
            if( keLimit )
                Info<< "; the layers thin towards " << nLimiting << " of them, down to " << thinnest << " at the edge ("
                    << (layerEdgeThickness_ > 0 ? layerEdgeThickness_ : scalar(1)) << " x the cells there"
                    << (layerEdgeThickness_ > 0 ? "" : ": the layers are more than ") << (layerEdgeThickness_ > 0 ? "" : Foam::name(layerEdgeThinFrom_).c_str())
                    << (layerEdgeThickness_ > 0 ? "" : " cells thick at those edges, knifeEdgeThinFrom") << "), growing by " << layerEdgeSlope_
                    << " x the distance from it";
            Info<< endl;
        }
    }

    // ---- places where the mesh made before this one could not keep its layers (see retreatLimit).
    // (After the knife edges: at such an edge the layers keep half a cell. Thinner than that the grid
    // does not follow the layers' outer edge round the edge any more and cuts the edge off: a
    // propeller's blade tip, a knife edge in cells of 3.1 mm, with the layers thinned to a tenth
    // (0.48 mm) lost its last 0.7 mm and kept a lump 1.35 mm high beside the cut.)
    if( offsetLayers && maxThick > 0 && !layerRetreatSpots().empty() )
    {
        const std::vector<layerRetreat>& spots = layerRetreatSpots();
        scalar deepest = 0;
        for( const layerRetreat& s : spots ) if( s.clear <= 0 ) deepest = max(deepest, s.depth);
        // (a place where the layers are taken away reaches out to its radius and the slope's length beyond
        // it: it is entered in every cell of the grid within that reach, the cells no smaller than an eighth
        // of the widest reach)
        const scalar grow = maxThick/max(layerEdgeSlope_, scalar(0.05));
        scalar widest = 0;
        for( const layerRetreat& s : spots ) widest = max(widest, (s.clear > 0 ? s.clear : s.depth) + grow);
        surface.rtCell = max(deepest + grow, widest/8);
        surface.rtOrigin = sp[0];
        forAll(sp, i) surface.rtOrigin = min(surface.rtOrigin, sp[i]);
        surface.rtOrigin -= vector(2*surface.rtCell, 2*surface.rtCell, 2*surface.rtCell);
        label nAtEdge = 0, nCleared = 0;
        scalar clearMin = GREAT, clearMax = 0;
        for( const layerRetreat& s : spots )
        {
            const label e = label(surface.rtAt.size());
            scalar keep = 0;
            const label leaf = octree_.findLeafContainingVertex(s.at);
            if( leaf >= 0 && s.clear <= 0 )
            {
                const scalar h = octree_.returnLeaf(leaf).size(octree_.rootBox());
                if( surface.knifeEdgeAt(s.at, min(surface.keCell, s.depth + h)) >= 0 ) { keep = 0.5*h; ++nAtEdge; }
            }
            if( s.clear > 0 ) { ++nCleared; clearMin = min(clearMin, s.clear); clearMax = max(clearMax, s.clear); }
            surface.rtAt.push_back(s.at); surface.rtDepth.push_back(s.depth); surface.rtKeep.push_back(keep);
            surface.rtClear.push_back(s.clear);
            const vector g = (s.at - surface.rtOrigin)/surface.rtCell;
            const label n = max(label(1), label(std::ceil(((s.clear > 0 ? s.clear : s.depth) + grow)/surface.rtCell)));
            for( label i = label(std::floor(g.x())) - n; i <= label(std::floor(g.x())) + n; ++i )
                for( label j = label(std::floor(g.y())) - n; j <= label(std::floor(g.y())) + n; ++j )
                    for( label k = label(std::floor(g.z())) - n; k <= label(std::floor(g.z())) + n; ++k )
                        surface.rtGrid[surface.keKey(i, j, k)].push_back(e);
        }
        Info<< "Offset layers: the layers thin towards " << label(spots.size())
            << " places where the mesh made before this one could not keep them (a face of their outer edge"
            << " without a column, or a whole column absorbed by the final repair), to a tenth of their thickness there";
        if( nAtEdge ) Info<< " (" << nAtEdge << " of them at a sharp convex edge: to half a cell, if that is more)";
        if( nCleared )
        {
            Info<< "; at " << nCleared << " of them, where they failed next to a place thinned before, or lower than"
                << " thinning to a tenth reaches, to a fiftieth (within " << clearMin;
            if( clearMax > clearMin ) Info<< " to " << clearMax;
            Info<< " m of the place, growing by knifeEdgeSlope beyond)";
        }
        Info<< endl;
    }

    // ---- offset layers: inside the layer thickness of a layered wall the
    // point counts as outside, so the cut runs along the layers' outer edge
    std::vector<scalar> offsetOf(offsetLayers ? nPoints : 0, 0);
    std::vector<char> thinOnPurpose(offsetLayers ? nPoints : 0, 0);     // (towards a rim or a place of retreat: not warned about)
    label nOffsetPoints = 0;
    if( offsetLayers )
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nOffsetPoints)
        # endif
        for( label p = 0; p < nPoints; ++p )
        {
            if( farPoint[p] || nearTri[p] < 0 ) continue;
            if( phi[p] <= 0 )
            {
                // behind a layered wall: continue the layer side's value
                // (not where its layers have thinned to nothing: the wall is cut there, and a point
                // just behind it is pushed off it below like a point behind any other wall)
                const label r = surf[nearTri[p]].region();
                if( layeredRegion[r] && !surface.thinnedOut(nearestP[p], r) ) { phi[p] -= thick[r]; offsetOf[p] = -1; }
                continue;
            }
            point nl = nearestP[p]; label pl = -1; scalar tl = 0;
            const scalar b = surface.layerDistance(points[p], nearTri[p], raw[p], nl, pl, &tl);
            if( pl >= 0 && b < phi[p] )
            {
                phi[p] = b;
                nearestP[p] = nl;
                offsetOf[p] = tl;
                thinOnPurpose[p] = surface.thinnedOnPurpose(nl, pl);
                ++nOffsetPoints;
            }
        }
        Info<< "Offset layers: " << nOffsetPoints << " grid points lie nearer a layered wall's"
            << " outer layer edge than any other boundary" << endl;
        // the cut can follow the layers' outer edge only where the cells
        // are no larger than about the layer thickness
        scalar worst = 0; label nCoarse = 0;
        for( label p = 0; p < nPoints; ++p )
            if( offsetOf[p] > 0 && !thinOnPurpose[p] && mag(phi[p]) < hP[p] )      // (points within a cell of the layers' outer edge: the cells it cuts)
            {
                const scalar r = hP[p]/offsetOf[p];
                worst = max(worst, r);
                if( r > 1.5 ) ++nCoarse;
            }
        if( nCoarse )
            Info<< "Offset layers: WARNING: at " << nCoarse << " grid points the cells next to a layered"
                << " wall are more than 1.5 times the layer thickness (up to " << worst << " times)."
                << " Thin parts and sharp edges are not followed there: refine those walls to about"
                << " the layer thickness, or ask for thicker layers" << endl;
    }

    // ---- points close to the surface: pushed off it (default) or snapped
    // onto it. Pushing keeps every point at least snapFraction x local size
    // from the surface, so no cut is thinner than that and no point lies on
    // the surface (points on it make pinched cells and, near sharp edges,
    // cluster onto the same spot); the cut faces still lie on the surface.
    label nSnapped = 0, nPushedAgain = 0;
    for( label p = 0; p < nPoints; ++p )
    {
        const scalar lim = snapFraction_*hP[p];
        if( mag(phi[p]) >= lim || raw[p] >= GREAT ) continue;
        if( offsetLayers && offsetOf[p] < 0 ) continue;     // behind a layered wall
        if( surface.seamFeature(nearTri[p], nearFeature[p]) )
        {
            // the surface continued straight past its edge at an exactly cut
            // flat boundary: away from that plane, along its normal
            if( offsetLayers && offsetOf[p] > 0 ) continue;
            vector nHat = surface.pseudoNormal(nearTri[p], nearFeature[p]);
            nHat /= max(mag(nHat), VSMALL);
            // (where a sharp edge of the walls ends there: away from its two walls continued)
            { scalar dw; bool fluid; vector g; if( surface.seamWedgeAt(nearTri[p], nearFeature[p], points[p], nullptr, dw, fluid, &g) ) nHat = g; }
            const scalar sideE = phi[p] >= 0 ? 1 : -1;
            points[p] += (sideE*lim - phi[p])*nHat;
            phi[p] = sideE*lim;
            ++nSnapped;
            continue;
        }
        vector dir = points[p] - nearestP[p];
        const scalar d = mag(dir);
        if( d > 1e-9*hP[p] ) dir /= d;
        else
        {
            dir = fn[nearTri[p]];
            dir /= max(mag(dir), VSMALL);
        }
        const scalar side = phi[p] >= 0 ? 1 : -1;
        // dir points away from the surface on the point's own side
        if( (dir & fn[nearTri[p]])*side < 0 && d <= 1e-9*hP[p] ) dir = -dir;
        // (a point next to a layer's outer edge keeps the layer thickness
        // plus or minus the push distance from the wall)
        if( offsetLayers && offsetOf[p] > 0 ) points[p] = nearestP[p] + dir*(offsetOf[p] + side*lim);
        else points[p] = nearestP[p] + dir*lim;
        phi[p] = side*lim;
        ++nSnapped;
        // Pushed off one wall, the point can now be close to another (in
        // the corner between two): again, from the wall it is nearest to
        // now. (Left there, the cut on the grid edge towards that wall is
        // held half the push distance from the point, off the surface.)
        if( !offsetLayers )
            for( label again = 0; again < 3; ++again )
            {
                point nr; label tri;
                const scalar sd = surface.rawSigned(points[p], nr, tri);
                if( sd >= GREAT || mag(sd) >= 0.98*lim || (sd >= 0 ? 1 : -1) != side ) break;
                const vector d2 = points[p] - nr;
                if( mag(d2) < 1e-9*hP[p] ) break;
                points[p] = nr + d2*(lim/mag(d2));
                ++nPushedAgain;
            }
    }
    Info<< "Cut cells: " << nSnapped << " points closer than " << snapFraction_
        << " x local size pushed off the surface" << endl;
    if( nPushedAgain )
        Info<< "Cut cells: " << nPushedAgain << " of them pushed again, off a second wall" << endl;
}
