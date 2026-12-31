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

    sectionTimer sub_;
    sub_.next("  dist: raw distances");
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
        // The boxes go by the leaf the point lies in. Past a flat boundary that is cut exactly the leaves
        // can be far coarser than the grid, and the boundary itself is not looked for: the search then
        // finds a body on the other side of the domain, and the side goes by that body's normal. (A
        // turbine in a tank: a column of points 0.13 m past the tank's side took a blade 2 m away for the
        // nearest and came out inside it; a ridge named after the blades stood on the tank's side.)
        // Farther than the boxes reach from a leaf of the grid's own size is far.
        if
        (
            nClipPlanes && nearTri[p] >= 0
         && mag(points[p] - nearestP[p]) > 1.8*0.75*hP[p]*scalar(label(1) << widen)
        )
        {
            raw[p] = GREAT;
            nearTri[p] = -1;
            nearFeature[p] = -1;
        }
    }
    sub_.next("  dist: votes");
    // past an exactly cut flat boundary the octree says outside, but the
    // surface continued past the plane decides there (the plane clips later)
    if( nClipPlanes )
        for( label p = 0; p < nPoints; ++p ) if( beyondPlane[p] ) known[p] = 0;
    // orientation of each patch: compare the surface sign with the octree's
    // inside/outside, using points whose nearest surface point lies inside a
    // triangle (edge and vertex pseudo-normals mix patches)
    std::vector<label> agreeC(nComp, 0), disagreeC(nComp, 0);
    typedef std::pair<label, label> votes;
    std::vector<votes> votesC;
    const auto joinVotes = [](votes& a, const votes& b) { a.first += b.first; a.second += b.second; };
    sumByGroup(nPoints, nComp, votesC, votes(0, 0), [&](const label p, std::vector<votes>& sums)
    {
        if( !known[p] || raw[p] >= GREAT || mag(raw[p]) > 4*hP[p] || nearFeature[p] != 0 ) return;
        votes& v = sums[triComp[nearTri[p]]];
        ((raw[p] > 0) == (known[p] > 0)) ? ++v.first : ++v.second;
    }, joinVotes);
    for( label c = 0; c < nComp; ++c ) { agreeC[c] = votesC[c].first; disagreeC[c] = votesC[c].second; }
    // pieces without a vote (small caps, strips between open seams): count
    // again with the points whose nearest surface point lies on an edge or
    // vertex of the piece
    // (the first such point decides)
    for( label p = 0; p < nPoints; ++p )
    {
        if( !known[p] || nearFeature[p] == 0 || raw[p] >= GREAT || mag(raw[p]) > 4*hP[p] ) continue;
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
    listByGroup(nTri, nComp, compTris, [&](const label t) { return triComp[t]; });
    compMin.assign(nComp, point(GREAT, GREAT, GREAT));
    compMax.assign(nComp, point(-GREAT, -GREAT, -GREAT));
    std::vector<char> hasClip(nComp, 0);
    std::vector<scalar> volFile(nComp, 0), areaC(nComp, 0);
    {
        struct piece { point lo, hi; scalar vol, area; char clip; };
        std::vector<piece> pieces;
        const piece none{point(GREAT, GREAT, GREAT), point(-GREAT, -GREAT, -GREAT), 0, 0, 0};
        sumByGroup(nTri, nComp, pieces, none, [&](const label t, std::vector<piece>& sums)
        {
            piece& c = sums[triComp[t]];
            const point& a = sp[surf[t][0]];
            const point& b = sp[surf[t][1]];
            const point& d = sp[surf[t][2]];
            c.lo = min(c.lo, min(a, min(b, d)));
            c.hi = max(c.hi, max(a, max(b, d)));
            if( clipTri[t] ) c.clip = 1;
            c.vol += triFlip[t]*((a - sp[0]) & ((b - sp[0]) ^ (d - sp[0])));
            c.area += mag((b - a) ^ (d - a));
        }, [](piece& a, const piece& b)
        {
            a.lo = min(a.lo, b.lo); a.hi = max(a.hi, b.hi); a.vol += b.vol; a.area += b.area; if( b.clip ) a.clip = 1;
        });
        for( label c = 0; c < nComp; ++c )
        {
            compMin[c] = pieces[c].lo; compMax[c] = pieces[c].hi; volFile[c] = pieces[c].vol; areaC[c] = pieces[c].area;
            hasClip[c] = pieces[c].clip;
        }
    }
    sub_.next("  dist: bodies");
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
    label nThroughHere = 0, nSetAside = 0, nNested = 0;
    std::vector<char> nestedBody(nComp, 0);
    {
        surface.compWind.clear();
        surface.compWind.resize(nComp);
        std::vector<label> closedPieces;
        for( label c = 0; c < nComp; ++c ) if( compClosed[c] ) closedPieces.push_back(c);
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
        surfaceFacts::ofPairs& known = theFacts().inOut;
        auto areasInOut = [&](const label a, const label b, scalar& in, scalar& out)
        {
            const auto it = known.find(surfaceFacts::key(a, b));
            if( it != known.end() ) { in = it->second.first; out = it->second.second; return; }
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
            known[surfaceFacts::key(a, b)] = std::make_pair(in, out);
        };
        auto turnedByVotes = [&](const label c) -> scalar
        {
            if( agreeC[c] + disagreeC[c] == 0 ) return 0;
            return (disagreeC[c] > agreeC[c] ? -1 : 1)*volFile[c];          // > 0: facing out of itself
        };
        // ---- closed bodies wholly inside the domain that the votes turned inwards. The octree takes the
        // inside of every closed body for flow, so the votes weigh the grid points on its two sides, and
        // where bodies stand close together there are fewer outside than inside. (A tube packed with 60
        // spheres of 12 mm, cells of 0.5 mm: all 60 turned inwards, their insides meshed, 46000 wall
        // faces off the surface.) A closed piece that lies wholly inside one such piece, or three, is a body;
        // inside two it is a hollow of a body, and the votes stand. Those it crosses do not count. (A bolt in
        // the hub it holds: most of the grid points round it lie in the hub. It was taken for the wall round
        // the flow, and the hub for a body that sticks out of it.)
        if( closedPieces.size() > 1 )
            for( const label c : closedPieces )
            {
                if( hasClip[c] || compEnclosure[c] >= 0 || !(turnedByVotes(c) < 0) ) continue;
                label depth = 0;
                for( const label e : closedPieces )
                {
                    if( e == c || !(compMin[e] <= compMin[c] && compMax[e] >= compMax[c]) ) continue;
                    scalar inC, outC;
                    areasInOut(c, e, inC, outC);
                    if( inC > 0 && outC <= 0 ) ++depth;
                }
                if( depth % 2 == 1 ) { nestedBody[c] = 1; ++nNested; }
            }
        std::vector<std::pair<label, label>> pairs;         // (enclosing piece, body)
        if( closedPieces.size() > 1 )
            for( const label e : closedPieces )
            {
                if( compEnclosure[e] >= 0 || nestedBody[e] || !(hasClip[e] || turnedByVotes(e) < 0) ) continue;
                for( const label c : closedPieces )
                {
                    if( c == e || hasClip[c] || compEnclosure[c] >= 0 || apart(c, e) ) continue;
                    scalar inC, outC;
                    areasInOut(c, e, inC, outC);
                    if( inC <= 0 || outC <= 0 ) continue;
                    scalar inE, outE;
                    areasInOut(e, c, inE, outE);
                    if( inE*areaC[c] > 0.5*inC*areaC[e] && !surface.bodyByTypes(c, e) ) continue;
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
            else surface.compWind[c].reset();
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
        if( nestedBody[c] ? volFile[c] < 0 : disagreeC[c] > agreeC[c] ) { compOrient[c] = -1; ++nFlipped; }
    }
    if( nNested )
        Info<< "Cut cells: " << nNested << " closed bodies inside the domain face out of themselves, where more grid"
            << " points near them lie inside than outside" << endl;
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
        sub_.next("  dist: turned normals");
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
            // Reversing the normal changes only the sign. Outside the
            // symmetry plane keep the distance to the continued wall,
            // as in rawSignedF. The distance to the finite seam also
            // includes the overhang and can lose the last held row.
            if( surface.taperAtPlane && beyondPlane[p]
             && surface.seamFeature(nearTri[p], nearFeature[p]) )
            {
                const vector n = surface.pseudoNormal(nearTri[p], nearFeature[p]);
                if( mag(n) > VSMALL ) { raw[p] = (d & n)/mag(n); continue; }
            }
            raw[p] = ((d & surface.pseudoNormal(nearTri[p], nearFeature[p])) >= 0) ? mag(d) : -mag(d);
        }
    }
    sub_.next("  dist: overlapping bodies");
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
        // a part whose own gaps were sealed (narrowGaps::seal): it has grown over itself there
        std::vector<char> grown(nComp, 0);
        {
            const narrowGaps::sealing& sealed = narrowGaps::sealedIn(surf);
            if( label(sealed.flags.size()) == nTri )
                for( label t = 0; t < nTri; ++t )
                    if( sealed.itself(t) && compClosed[triComp[t]] && !hasClip[triComp[t]] )
                    {
                        if( !maybeHidden[t] ) ++nMaybe;
                        maybeHidden[t] = 2;
                        grown[triComp[t]] = 1;
                    }
        }
        hiddenActive = nMaybe > 0;
        if( hiddenActive )
        {
            label nInside = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
            # endif
            for( label c = 0; c < nComp; ++c ) if( grown[c] ) surface.buildPieceWinding(c);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1)
            # endif
            for( label c = 0; c < nComp; ++c )
                if( compBody[c] && surface.compTris[c].size() > 64 ) surface.buildPieceWinding(c);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256) reduction(+ : nInside)
            # endif
            for( label p = 0; p < nPoints; ++p )
            {
                if( nearTri[p] < 0 || raw[p] >= GREAT || raw[p] < 0 || !maybeHidden[nearTri[p]] ) continue;
                if( surface.insideOtherBody(points[p], nearTri[p]) ) { raw[p] = -mag(raw[p]); ++nInside; }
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

    sub_.next("  dist: open edges");
    // the surface decides the side; the octree only where the nearest surface
    // point lies on an open seam (there the pseudo-normal means nothing) or no
    // surface point was found. (The octree's inside/outside fill can leak
    // through open seams, e.g. into a blade: trusting it there put fluid
    // inside the blade.)
    const VRWGraph& triEdges = surface.triEdges; const VRWGraph& edgeTris = surface.edgeTris;
    std::vector<char> openVertex(sp.size(), 0);
    {
        const auto& edges = surf.edges();
        forAll(edgeTris, e)
            if( edgeTris.sizeOfRow(e) == 1 ) openVertex[edges[e].start()] = openVertex[edges[e].end()] = 1;
    }
    auto onOpenSeam = [&](const label tri, const label feature)
    {
        if( tri < 0 || feature <= 0 ) return false;
        const labelledTri& tr = surf[tri];
        if( feature >= 4 ) return bool(openVertex[tr[feature - 4]]);
        return edgeTris.sizeOfRow(triEdges(tri, feature - 1)) == 1;
    };
    sub_.next("  dist: seams");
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
            gatherInOrder<label>(nPoints, seamPts, [&](const label p, std::vector<label>& mine)
            {
                if( raw[p] < GREAT && nearTri[p] >= 0 && !(nClipPlanes && beyondPlane[p]) && onOpenSeam(nearTri[p], nearFeature[p]) )
                    mine.push_back(p);
            });
        // ---- grid points whose side cannot be right. Two ends of a grid edge on
        // opposite sides have the surface between them, so their distances from
        // it add up to no more than the edge's length. Where they add up to
        // more, one of the two has the wrong side. The side goes by the normal
        // at the nearest surface point, and that is wrong, as far out as the
        // point is the nearest one, where the surface passes through itself by a
        // hair or folds back (the triangles of a rounding of 0.004 mm round a
        // blade's edge crossed by 0.001 mm: points 5 mm out in the flow came out
        // inside the blade, and a pocket of wall stood there). Such points, and
        // from them every neighbour that then contradicts them, take their side
        // from the winding number of the whole surface, which a hair does not
        // change. On a sound surface there are none.
        std::vector<char> doubt(nPoints, 0);               // 1: to be asked, 2: asked
        auto sideStands = [&](const label p)               // a side that is not the nearest triangle's to give
        {
            return nearTri[p] < 0 || (nClipPlanes && beyondPlane[p]) || surface.seamFeature(nearTri[p], nearFeature[p])
                || onOpenSeam(nearTri[p], nearFeature[p]);
        };
        auto findDoubt = [&]() -> label
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            for( label fI = 0; fI < nFaces; ++fI )
            {
                const face& f = faces[fI];
                forAll(f, i)
                {
                    const label a = f[i], b = f.nextLabel(i);
                    const bool farA = raw[a] >= GREAT, farB = raw[b] >= GREAT;
                    if( farA && farB ) continue;
                    if( farA || farB )
                    {
                        // (a far point: no triangle near it; its side is the octree's, where that knows one)
                        const label n = farA ? b : a, q = farA ? a : b;
                        if( doubt[n] || !known[q] || (raw[n] > 0) == (known[q] > 0) || mag(raw[n]) < 1.01*mag(points[a] - points[b]) ) continue;
                        if( sideStands(n) ) continue;
                        # ifdef USE_OMP
                        # pragma omp atomic write
                        # endif
                        doubt[n] = 1;
                        continue;
                    }
                    if( (raw[a] > 0) == (raw[b] > 0) || (doubt[a] && doubt[b]) ) continue;
                    if( mag(raw[a]) + mag(raw[b]) <= 1.01*mag(points[a] - points[b]) ) continue;
                    if( sideStands(a) || sideStands(b) ) continue;
                    for( const label q : {a, b} )
                        if( !doubt[q] )
                        {
                            # ifdef USE_OMP
                            # pragma omp atomic write
                            # endif
                            doubt[q] = 1;
                        }
                }
            }
            label n = 0;
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) reduction(+ : n)
            # endif
            for( label p = 0; p < nPoints; ++p ) n += (doubt[p] == 1);
            return n;
        };
        const char* doubtEnv = std::getenv("CFMESH_SIDE_WINDING");      // 0: off
        label nDoubt = (doubtEnv && std::string(doubtEnv) == "0") ? label(0) : findDoubt();
        if( !seamPts.empty() || nDoubt )
        {
            struct windNode { point c; scalar r2; vector dipole; label first, last, left, right; };
            const scalar pi4 = 4*constant::mathematical::pi;
            const scalar beta2 = sqr(scalar(4));
            std::vector<label> order(nTri);
            std::iota(order.begin(), order.end(), label(0));
            std::vector<point> cen(nTri);
            std::vector<vector> areaV(nTri);                // half the cross product, facing the domain
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(nTri)) schedule(static)
            # endif
            for( label t = 0; t < nTri; ++t )
            {
                const point& a = sp[surf[t][0]];
                const point& b = sp[surf[t][1]];
                const point& c = sp[surf[t][2]];
                cen[t] = (a + b + c)/3.0;
                areaV[t] = (0.5*triFlip[t]*compOrient[triComp[t]])*((b - a) ^ (c - a));
            }
            // (the tree level by level, the groups of a level at once: a group of m triangles has the same number of
            // groups in it wherever it lies, so each knows its place)
            std::map<label, label> groupsIn;
            std::function<label(label)> groups = [&](const label m) -> label
            {
                if( m <= 8 ) return 1;
                const auto it = groupsIn.find(m);
                if( it != groupsIn.end() ) return it->second;
                const label n = 1 + groups(m/2) + groups(m - m/2);
                return groupsIn[m] = n;
            };
            std::vector<windNode> nodes(nTri ? groups(nTri) : label(0));
            struct openGroup { label id, first, last; };
            std::vector<openGroup> open, below;
            const auto build = [&](const label id, const label first, const label last, openGroup* halves)
            {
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
                    left = id + 1;
                    right = left + groupsIn.at(mid - first > 8 ? mid - first : label(0));
                    halves[0] = openGroup{left, first, mid};
                    halves[1] = openGroup{right, mid, last};
                }
                windNode& nd = nodes[id];
                nd.c = c; nd.r2 = r2; nd.dipole = dipole; nd.first = first; nd.last = last; nd.left = left; nd.right = right;
            };
            groupsIn[0] = 1;                                // (stands for all of 8 or fewer)
            if( nTri ) open.push_back(openGroup{0, 0, nTri});
            while( !open.empty() )
            {
                const label nOpen = open.size();
                below.assign(2*nOpen, openGroup{-1, 0, 0});
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(nTri < 5000 ? 1 : threadBudget::requested()) schedule(dynamic, 1 + nOpen/2000)
                # endif
                for( label i = 0; i < nOpen; ++i ) build(open[i].id, open[i].first, open[i].last, &below[2*i]);
                open.clear();
                for( const openGroup& g : below ) if( g.id >= 0 ) open.push_back(g);
            }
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
                gatherInOrder<label>(nPoints, sure, [&](const label p, std::vector<label>& mine)
                {
                    if( known[p] && raw[p] < GREAT && nearFeature[p] == 0 && mag(raw[p]) <= 4*hP[p]
                     && !(nClipPlanes && beyondPlane[p]) && ((raw[p] > 0) == (known[p] > 0)) )
                        mine.push_back(p);
                });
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
            if( nDoubt )
            {
                // the number in the domain and outside it, from points whose side is not in doubt (a piece
                // cut exactly by its planes keeps the file's orientation and can shift both by a whole number)
                std::map<label, label> in, out;
                label nIn = 0, nOut = 0;
                std::vector<label> sure;
                gatherInOrder<label>(nPoints, sure, [&](const label p, std::vector<label>& mine)
                {
                    if( known[p] && raw[p] < GREAT && nearFeature[p] == 0 && !doubt[p] && mag(raw[p]) <= 4*hP[p] && mag(raw[p]) > 0.05*hP[p]
                     && !(nClipPlanes && beyondPlane[p]) && ((raw[p] > 0) == (known[p] > 0)) ) mine.push_back(p);
                });
                const label stride = max(label(1), label(sure.size()/400));
                for( label i = 0; i < label(sure.size()); i += stride )
                {
                    const label w = label(std::lround(windingAt(points[sure[i]])));
                    if( raw[sure[i]] > 0 ) { ++in[w]; ++nIn; } else { ++out[w]; ++nOut; }
                }
                label wIn = 0, most = 0;
                for( const auto& kv : in ) if( kv.second > most ) { most = kv.second; wIn = kv.first; }
                const bool clear = nIn >= 20 && most >= 0.98*nIn && (out.count(wIn) ? out[wIn] : label(0)) <= 0.02*nOut;
                label nAskedPts = 0, nTurned = 0, rounds = 0;
                while( clear && nDoubt && rounds < 10000 )
                {
                    ++rounds;
                    std::vector<label> ask;
                    gatherInOrder<label>(nPoints, ask, [&](const label p, std::vector<label>& mine) { if( doubt[p] == 1 ) mine.push_back(p); });
                    nAskedPts += label(ask.size());
                    label turned = 0;
                    # ifdef USE_OMP
                    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) reduction(+ : turned)
                    # endif
                    for( label i = 0; i < label(ask.size()); ++i )
                    {
                        const label p = ask[i];
                        doubt[p] = 2;
                        const scalar w = windingAt(points[p]);
                        if( mag(w - std::round(w)) > 0.25 ) continue;
                        const bool fluid = mag(w - wIn) < 0.25;
                        if( fluid != (raw[p] > 0) ) { raw[p] = fluid ? max(mag(raw[p]), SMALL) : -max(mag(raw[p]), SMALL); ++turned; }
                    }
                    nTurned += turned;
                    nDoubt = turned ? findDoubt() : label(0);
                }
                if( clear )
                    Info<< "Cut cells: " << nAskedPts << " grid points contradicted a neighbour about the side of the surface they"
                        << " lie on; " << nTurned << " of them had the wrong one and take the side the winding number gives"
                        << " (the surface folds or passes through itself by a hair near them; " << rounds << " rounds)" << endl;
                else
                    Info<< "Cut cells: WARNING: " << nDoubt << " grid points contradict a neighbour about the side of the surface"
                        << " they lie on, and the winding number of the surface does not tell the sides apart" << endl;
            }
            scalar worstDiff = 0;
            if( trusted && !seamPts.empty() )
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
            if( !trusted && !seamPts.empty() )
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
    sub_.next("  dist: settle and far sides");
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

    sub_.next("  dist: thin parts");
    // Where a cell holds many small triangles of a patch, some of them stand for all: eight, evenly
    // spread, each with its share of their area. For the thin parts and the gaps below. (A car of 8.5
    // million triangles, up to 28 000 to a cell, each looked at with all those round it: seven minutes on
    // twelve threads for the thin parts alone.)
    std::vector<label> asked;
    std::vector<scalar> stands;                     // (what the area of each counts for)
    bool picked = false;
    const auto pick = [&]()
    {
        if( picked || nTri <= 100000 ) return;
        picked = true;
        const label most = 8;
        const label nLeaves = octree_.numberOfLeaves();
        std::vector<label> leafOf(nTri, -1), start(nLeaves + 1, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
        # endif
        for( label t = 0; t < nTri; ++t )
            leafOf[t] = octree_.findLeafContainingVertex((sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0);
        for( label t = 0; t < nTri; ++t ) if( leafOf[t] >= 0 ) ++start[leafOf[t] + 1];
        for( label l = 0; l < nLeaves; ++l ) start[l + 1] += start[l];
        std::vector<label> of(start[nLeaves]), at(start.begin(), start.end() - 1);
        for( label t = 0; t < nTri; ++t ) if( leafOf[t] >= 0 ) of[at[leafOf[t]]++] = t;
        std::vector<scalar> share(nTri, 0);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024)
        # endif
        for( label l = 0; l < nLeaves; ++l )
        {
            std::stable_sort(of.begin() + start[l], of.begin() + start[l + 1],
                [&](const label a, const label b) { return surf[a].region() < surf[b].region(); });
            for( label i = start[l], j; i < start[l + 1]; i = j )
            {
                for( j = i; j < start[l + 1] && surf[of[j]].region() == surf[of[i]].region(); ) ++j;
                const label n = j - i, step = max(label(1), n/most);
                scalar all = 0, some = 0;
                for( label k = i; k < j; ++k )
                {
                    if( clipTri[of[k]] ) continue;
                    all += mag(fn[of[k]]);
                    if( (k - i)%step == 0 ) some += mag(fn[of[k]]);
                }
                if( some < 1e-2*all )
                {
                    // (those picked are slivers: the largest instead)
                    const label m = min(most, n);
                    std::partial_sort(of.begin() + i, of.begin() + i + m, of.begin() + j, [&](const label a, const label b)
                    {
                        const scalar fa = clipTri[a] ? 0 : mag(fn[a]), fb = clipTri[b] ? 0 : mag(fn[b]);
                        return fa > fb || (fa == fb && a < b);
                    });
                    some = 0;
                    for( label k = i; k < i + m; ++k ) if( !clipTri[of[k]] ) some += mag(fn[of[k]]);
                    for( label k = i; k < i + m; ++k ) share[of[k]] = all/max(some, VSMALL);
                }
                else
                    for( label k = i; k < j; k += step ) share[of[k]] = step == 1 ? scalar(1) : all/max(some, VSMALL);
            }
        }
        for( label t = 0; t < nTri; ++t )
            if( share[t] > 0 ) { asked.push_back(t); stands.push_back(share[t]); }
    };
    const bool capParts = offsetLayers && layerPartFraction_ > 0 && !layerRetreatSpots().empty()
                       && layerEdgeFans_ && !layerEdgeFansOblique_;
    std::vector<scalar> measured(capParts ? sp.size() : 0, GREAT);
    std::vector<scalar> bareEnd;
    std::vector<std::pair<scalar, scalar>> stops;
    // ---- parts of the surface thinner than the cells there. The cut takes
    // one crossing of the surface per grid edge, so a part thinner than a
    // cell (a blade's edges, a thin plate) is not followed: it comes out
    // blunt or with steps, on a mesh that still passes every check
    // (Rotor37 with 1 mm cells on blades 0.3 to 2 mm thick: 3 to 5 % of the
    // blade area off the surface). Measured here and reported per patch.
    // From a point half a cell behind each triangle: is another sheet of
    // the surface, facing the other way, nearer than the cell size?
    // (A mesh made again round a few places: what the whole mesh before it found stands.)
    static label thinFor = -1;
    if( !window().active() ) thinFor = -1;
    if( capParts || thinFor != nTri || thinShare().size() != size_t(surf.patches().size()) )
    {
        thinFor = nTri;
        if( !capParts ) pick();
        const label nReg = surf.patches().size();
        const narrowGaps::sealing& sealedGaps = narrowGaps::sealedIn(surf);
        const bool some = !capParts && !asked.empty();   // (where the layers are measured, every triangle is looked at)
        const label nLooked = some ? label(asked.size()) : nTri;
        // (thick: 0 where the part is no thinner than the cells)
        struct looked { scalar area = 0, thick = 0, h = 0; };
        std::vector<looked> found(nLooked);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for( label i = 0; i < nLooked; ++i )
        {
            const label t = some ? asked[i] : i;
            const label A = surf[t].region();
            if( A < 0 || A >= nReg || mag(fn[t]) < VSMALL || clipTri[t] || sealedGaps.buried(t) ) continue;
            const labelledTri& tri = surf[t];
            const point c = (sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
            const scalar area = (some ? stands[i] : scalar(1))*0.5*mag((sp[tri[1]] - sp[tri[0]]) ^ (sp[tri[2]] - sp[tri[0]]));
            const vector n = fn[t]/mag(fn[t]);          // into the flow
            const label leaf = octree_.findLeafContainingVertex(c);
            if( leaf < 0 ) continue;
            const scalar h = octree_.returnLeaf(leaf).size(octree_.rootBox());
            // behind the triangle, at a quarter and at half a cell
            scalar thickness = GREAT;
            const bool measure = capParts && layeredRegion[A];
            label other = -1;
            auto probe = [&](const scalar depth)
            {
                const point x = c - depth*n;
                point q; scalar d2; label t2, B;
                octree_.findNearestSurfacePointWithin(q, d2, t2, B, x, max(h, depth));
                if( B < 0 || t2 < 0 || t2 >= nTri || t2 == t || mag(fn[t2]) < VSMALL || sealedGaps.buried(t2) ) return;
                // the other side of the part: faces away from this one
                if( (fn[t2] & n) > -0.5*mag(fn[t2]) ) return;
                const scalar th = mag(q - c);
                if( ((c - q) & n) < 0.5*th ) return;       // not behind this triangle
                if( th < thickness ) { thickness = th; other = t2; }
            };
            probe(0.25*h);
            probe(0.5*h);
            // (a sheet without thickness: both its sides are equally near to the probes, which may be given this
            // side again. Counted as thick, such a part could vanish from the mesh and the mesh still got PASS)
            bool noThickness = false;
            if( other < 0 )
            {
                const scalar tie = 1e-6*h;
                DynList<label> here;
                octree_.findTrianglesInBox(boundBox(c - vector(tie, tie, tie), c + vector(tie, tie, tie)), here);
                forAll(here, k)
                {
                    const label o = here[k];
                    if( o != t && o < nTri && !sealedGaps.buried(o) && (fn[o] & n) < -0.99*mag(fn[o]) && mag(fn[o]) > VSMALL )
                        noThickness = true;
                }
            }
            const scalar cellThickness = noThickness ? scalar(0) : thickness;
            // A probe a quarter cell deep can already be far past a
            // tapered end. Probe at a quarter of the shortest altitude too.
            // Where the stack is thicker than a cell, also look farther
            // behind the wall. Neither changes the thin-part warning.
            if( measure && other < 0 )
            {
                scalar longest = 0;
                for( label k = 0; k < 3; ++k )
                    longest = max(longest, mag(sp[tri[k]] - sp[tri[(k + 1)%3]]));
                const scalar altitude = 2*area/max(longest, VSMALL);
                if( altitude < h ) probe(0.25*altitude);
                const scalar reach = min(surface.surfSize, thick[A]/layerPartFraction_);
                for( scalar d = h; d < 2*reach && other < 0; d *= 2 ) probe(min(d, reach));
            }
            found[i].area = area;
            if( cellThickness < h ) { found[i].thick = max(cellThickness, VSMALL); found[i].h = h; }
            if( measure && other >= 0 )
            {
                # ifdef USE_OMP
                # pragma omp critical(cutCellThinParts)
                # endif
                if( other >= 0 && triComp[other] == triComp[t] && layeredRegion[surf[other].region()] )
                {
                    // Measure at each vertex on the finite opposite facet.
                    // Its plane can pass through a vertex far from the facet.
                    const labelledTri& o = surf[other];
                    for( label k = 0; k < 3; ++k )
                    {
                        const label v = tri[k];
                        label feature;
                        const point q = closestOnTriangle(sp[v], sp[o[0]], sp[o[1]], sp[o[2]], feature);
                        const scalar limit = 0.5*layerPartFraction_*mag(sp[v] - q);
                        if( limit < thick[A] ) measured[v] = min(measured[v], limit);
                    }
                }
            }
        }
        // (added up in the order of the triangles: these decide sizes, and the last digits of a sum in the
        // order the threads arrive in are different in every run)
        std::vector<scalar> areaAll(nReg, 0), areaThin(nReg, 0), thickSum(nReg, 0), cellSum(nReg, 0);
        for( label i = 0; i < nLooked; ++i )
        {
            const looked& l = found[i];
            if( l.area <= 0 ) continue;
            const label A = surf[some ? asked[i] : i].region();
            areaAll[A] += l.area;
            if( l.thick <= 0 ) continue;
            areaThin[A] += l.area;
            thickSum[A] += l.area*l.thick;
            cellSum[A] += l.area*l.h;
        }
        thinShare().assign(nReg, 0);
        thinCellSize().assign(nReg, 0);
        for( label A = 0; A < nReg; ++A )
        {
            if( areaAll[A] > VSMALL ) thinShare()[A] = areaThin[A]/areaAll[A];
            if( areaThin[A] > VSMALL ) thinCellSize()[A] = cellSum[A]/areaThin[A];
        }
        for( label A = 0; A < nReg; ++A )
            if( areaAll[A] > VSMALL && areaThin[A] > 0.005*areaAll[A] )
                Info<< "Cut cells: WARNING: patch " << surf.patches()[A].name() << ": "
                    << 100*areaThin[A]/areaAll[A] << " % of its area is on a part thinner than the cells there"
                    << " (there the part is " << thickSum[A]/areaThin[A] << " thick on average and the cells "
                    << cellSum[A]/areaThin[A] << "). The cut cannot follow a part thinner than a cell: it comes out"
                    << " blunt or stepped, and a part well under a cell thick can vanish from the mesh altogether"
                    << (cutThinParts_ && !(offsetLayers && layeredRegion[A])
                            ? " (cutThinParts is on: such parts are cut against the triangles and kept)."
                        : offsetLayers && layeredRegion[A]
                            ? ". Use cells of half that thickness or less there (localRefinement on the patch, or"
                              " edgeMeshRefinement along its thin edges): on a wall with offset layers nothing else keeps"
                              " such a part (cutCell/cutThinParts acts on walls without them), and where it vanishes"
                              " the flow passes through the part."
                            : ". Use cells of half that thickness or less there (localRefinement on the patch, or"
                              " edgeMeshRefinement along its thin edges), or set cutCell/cutThinParts yes (experimental),"
                              " which keeps parts thinner than a cell.")
                    << endl;
    }

    sub_.next("  dist: gaps");
    // ---- walls that face each other across a gap (see limitedThickness)
    if( gapKappa > 0 )
    {
        const label nReg = surf.patches().size();
        const scalar reach = maxThick/gapKappa;
        // (The same surface and the same thickness: the same gaps. Where the mesh is made again and again for
        // a few places, this took 13 of the 26 s of a round, on all threads.)
        static std::vector<label> hits;
        static std::vector<scalar> narrowest;
        std::vector<std::pair<label, scalar>>& ownGaps = this->ownGaps();
        static unsigned long long askedBefore = 0;
        unsigned long long askedKey = 1469598103934665603ULL;
        const auto mix = [&](const double x)
        {
            unsigned long long b;
            std::memcpy(&b, &x, sizeof(b));
            askedKey = (askedKey ^ b)*1099511628211ULL;
            askedKey ^= askedKey >> 29;
        };
        mix(nTri); mix(nReg); mix(reach);
        forAll(gapPartner, i) mix(gapPartner[i]);
        {
            // (the threads each take their run of the points and triangles; the runs do not depend on their number)
            const label nPts = label(sp.size()), run = 16384, nRuns = max(nPts, nTri)/run + 1;
            std::vector<unsigned long long> keys(nRuns);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static)
            # endif
            for( label r = 0; r < nRuns; ++r )
            {
                unsigned long long key = 1469598103934665603ULL;
                const auto add = [&](const double x)
                {
                    unsigned long long b;
                    std::memcpy(&b, &x, sizeof(b));
                    key = (key ^ b)*1099511628211ULL;
                    key ^= key >> 29;
                };
                for( label v = r*run; v < min(nPts, (r + 1)*run); ++v ) for( direction d = 0; d < 3; ++d ) add(sp[v][d]);
                for( label t = r*run; t < min(nTri, (r + 1)*run); ++t )
                {
                    for( label k = 0; k < 3; ++k ) add(surf[t][k]);
                    add(surf[t].region());
                    add(fn[t].x()); add(fn[t].y()); add(fn[t].z());
                }
                keys[r] = key;
            }
            for( const unsigned long long k : keys ) { askedKey = (askedKey ^ k)*1099511628211ULL; askedKey ^= askedKey >> 29; }
        }
        const bool known = askedKey == askedBefore && hits.size() == size_t(nReg)*nReg;
        if( !known )
        {
            hits.assign(size_t(nReg)*nReg, 0);
            narrowest.assign(size_t(nReg)*nReg, GREAT);
            askedBefore = askedKey;
            pick();
        }
        // (nearly every triangle has nothing before it but the wall it lies on: asked first, once)
        std::vector<unsigned long long> facing;
        if( !known ) octree_.searchTreeFacing(fn, facing);
        std::vector<label> nOfBit(64, 0);
        forAll(gapPartner, r) if( gapPartner[r] ) ++nOfBit[r & 63];
        # ifdef USE_OMP
        # pragma omp parallel num_threads(threadBudget::requested())
        # endif
        {
        boolList mask(gapPartner);
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 256)
        # endif
        for( label i = 0; i < (known ? label(0) : asked.empty() ? nTri : label(asked.size())); ++i )
        {
            const label t = asked.empty() ? i : asked[i];
            const label A = surf[t].region();
            if( A < 0 || A >= nReg || !gapPartner[A] || mag(fn[t]) < VSMALL ) continue;
            const labelledTri& tri = surf[t];
            const point c = (sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
            const vector n = fn[t]/mag(fn[t]);          // into the flow
            unsigned long long maskBits = 0;
            for( label b = 0; b < 64; ++b ) if( nOfBit[b] > (b == (A & 63) ? 1 : 0) ) maskBits |= 1ULL << b;
            {
                const point near = c + 0.25*reach*n, far = c + reach*n;
                const vector r(reach, reach, reach);
                if( !octree_.mayFace(boundBox(min(near, far) - r, max(near, far) + r), c, n, facing,
                                     meshOctree::facingGroupsAgainst(n, 0.7), nullptr, maskBits) ) continue;
            }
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
            mask[A] = true;
        }
        }
        // ---- a patch that faces itself across a gap: a bore, a pipe, a slot. (The search above leaves out the
        // triangle's own patch. Layers 1.07 thick in an orifice of diameter 1 closed it, and the half of the domain
        // behind it was removed, not being joined to the main flow any more.) From points above the corners of
        // each triangle, the lowest first: is the patch nearer ahead than below? Then that is the other side.
        if( !known )
        {
            const label nLooked = asked.empty() ? nTri : label(asked.size());
            std::vector<std::array<scalar, 3>> own(nLooked, {{GREAT, GREAT, GREAT}});
            # ifdef USE_OMP
            # pragma omp parallel num_threads(threadBudget::requested())
            # endif
            {
                boolList only(nReg, false);
                # ifdef USE_OMP
                # pragma omp for schedule(dynamic, 256)
                # endif
                for( label i = 0; i < nLooked; ++i )
                {
                    const label t = asked.empty() ? i : asked[i];
                    const label A = surf[t].region();
                    if( A < 0 || A >= nSurfPatches || !layeredRegion[A] || thick[A] <= 0 || mag(fn[t]) < VSMALL ) continue;
                    const labelledTri& tri = surf[t];
                    const point c = (sp[tri[0]] + sp[tri[1]] + sp[tri[2]])/3.0;
                    const vector n = fn[t]/mag(fn[t]);
                    const scalar widest = thick[A]/layerGapShare_;     // a gap as wide as this takes the layers whole
                    only[A] = true;
                    {
                        // (the points asked from below are up to 0.55 of that ahead, and look as far round them)
                        const vector r(0.56*widest, 0.56*widest, 0.56*widest), up = 0.55*widest*n;
                        const point lo = min(sp[tri[0]], min(sp[tri[1]], sp[tri[2]])), hi = max(sp[tri[0]], max(sp[tri[1]], sp[tri[2]]));
                        if( !octree_.mayFace(boundBox(min(lo, lo + up) - r, max(hi, hi + up) + r), c, n, facing,
                                             meshOctree::facingGroupsAgainst(n, 0.9), &only, 1ULL << (A & 63)) ) { only[A] = false; continue; }
                    }
                    for( label k = 0; k < 3; ++k )
                    {
                        const point from = 0.95*sp[tri[k]] + 0.05*c;
                        for( label j = 4; j >= 0; --j )
                        {
                            const scalar up = 0.55*widest/(1 << j);
                            const point x = from + up*n;
                            point q; scalar d2; label t2, B;
                            octree_.findNearestSurfacePointWithin(q, d2, t2, B, x, up, &only);
                            if( B != A || t2 < 0 || t2 >= nTri || t2 == t || mag(fn[t2]) < VSMALL ) continue;
                            const vector v = q - from;
                            const scalar g = v & n;
                            if( g < 1e-3*up || g < 0.9*mag(v) || (fn[t2] & n) > -0.9*mag(fn[t2]) ) continue;
                            if( g < widest ) own[i][k] = g;
                            break;
                        }
                    }
                    only[A] = false;
                }
            }
            ownGaps.clear();
            for( label i = 0; i < nLooked; ++i )
                for( label k = 0; k < 3; ++k )
                    if( own[i][k] < GREAT ) ownGaps.emplace_back(surf[asked.empty() ? i : asked[i]][k], own[i][k]);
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

    sub_.next("  dist: knife edges and rims");
    // ---- knife edges of the layered walls (see edgeLimit)
    if( offsetLayers && maxThick > 0 )
    {
        const scalar cosMax = std::cos(layerEdgeAngleDeg_*constant::mathematical::pi/180.0);
        const scalar cosConcave = std::cos(layerConcaveAngleDeg_*constant::mathematical::pi/180.0);
        scalar thinnest = GREAT;
        label nLimiting = 0;
        // a sharp convex edge a-b between the triangles o and t
        auto addKnife = [&](const label a, const label b, const label o, const label t)
        {
            const label A = surf[t].region();
            const vector n1 = fn[o]/mag(fn[o]), n2 = fn[t]/mag(fn[t]);
            const point c1 = (sp[surf[o][0]] + sp[surf[o][1]] + sp[surf[o][2]])/3.0;
            const point c2 = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0;
            const point m = 0.5*(sp[a] + sp[b]);
            const label leaf = octree_.findLeafContainingVertex(m);
            if( leaf < 0 ) return;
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
            if( mag(tng) < VSMALL ) return;
            tng /= mag(tng);
            vector s1 = c1 - sp[a]; s1 -= (s1 & tng)*tng;
            vector s2 = c2 - sp[a]; s2 -= (s2 & tng)*tng;
            if( mag(s1) < VSMALL || mag(s2) < VSMALL ) return;
            vector out = -(s1/mag(s1) + s2/mag(s2));
            if( mag(out) < 1e-6 ) return;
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
        };
        // the blunt convex edges (their walls turn by 40 degrees or more, and less than a sharp edge's)
        const scalar cosBlunt = std::cos(40.0*constant::mathematical::pi/180.0);
        std::vector<std::array<label, 4>> blunt;
        // (an edge counts once, at the second of its layered triangles. The threads look for the edges that count,
        // the few found are then taken in order)
        const auto layered = [&](const label t)
        {
            const label A = surf[t].region();
            return A >= 0 && A < nSurfPatches && layeredRegion[A] && mag(fn[t]) >= VSMALL;
        };
        const auto oneLayered = [&](const label e)
        {
            label n = 0;
            forAllRow(edgeTris, e, i) if( layered(edgeTris(e, i)) ) ++n;
            return n == 1;
        };
        enum edgeKind { concaveEdge, bluntEdge, sharpEdge };
        struct bend { label t, k, o; edgeKind kind; };
        const label nBends = (nTri + 4095)/4096;
        std::vector<std::vector<bend>> bends(nBends);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 4)
        # endif
        for( label part = 0; part < nBends; ++part )
            for( label t = 4096*part; t < min(nTri, 4096*(part + 1)); ++t )
            {
                if( !layered(t) ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label e = triEdges(t, k);
                    label o = -1, second = -1;
                    forAllRow(edgeTris, e, i)
                    {
                        const label u = edgeTris(e, i);
                        if( !layered(u) ) continue;
                        if( o < 0 || u < o ) { second = o; o = u; }
                        else if( second < 0 || u < second ) second = u;
                    }
                    if( second != t || o == t ) continue;
                    const vector n1 = fn[o]/mag(fn[o]), n2 = fn[t]/mag(fn[t]);
                    const point c1 = (sp[surf[o][0]] + sp[surf[o][1]] + sp[surf[o][2]])/3.0;
                    const point c2 = (sp[surf[t][0]] + sp[surf[t][1]] + sp[surf[t][2]])/3.0;
                    // the walls turn towards each other: a concave corner
                    if( ((c2 - c1) & n1) >= 0 )
                    {
                        if( layerConcaveEdges_ && (n1 & n2) <= cosConcave ) bends[part].push_back(bend{t, k, o, concaveEdge});
                    }
                    else if( (n1 & n2) > cosMax )
                    {
                        if( layerEdgeFansOblique_ && (n1 & n2) <= cosBlunt ) bends[part].push_back(bend{t, k, o, bluntEdge});
                    }
                    else bends[part].push_back(bend{t, k, o, sharpEdge});
                }
            }
        for( const auto& some : bends )
            for( const bend& e : some )
            {
                const label t = e.t, o = e.o, a = surf[t][e.k], b = surf[t][(e.k + 1) % 3];
                if( e.kind == sharpEdge ) { addKnife(a, b, o, t); continue; }
                if( e.kind == bluntEdge ) { blunt.push_back(std::array<label, 4>{{a, b, o, t}}); continue; }
                const vector n1 = fn[o]/mag(fn[o]), n2 = fn[t]/mag(fn[t]);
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
                ceThick.push_back(max(thick[surf[t].region()], thick[surf[o].region()]));
            }
        // A blunt convex edge that ends where two sharp edges meet is a sharp edge too, with the fans in blocks
        // and layers thick against the cells: the sharp edges turn a corner there, and with three sharp edges
        // the vertex is a corner of the lattice like that of a box (each fan ends at the plane across its
        // line, a cone beyond). Left blunt, the two sharp edges are one line that turns by the blunt edge's
        // angle at the vertex: no plane across it there, the points beyond held at the vertex as points of
        // one fan, and the blocks beside it stand on a point. (A hexagonal prism, its rims sharp and its six
        // side edges turning 60 degrees: 3 to 45 faces without a column at the twelve vertices and down the
        // side edges, in this version and the one before; with the side edges sharp, 0 to 2.)
        if( layerEdgeFansOblique_ && !blunt.empty() )
        {
            std::unordered_map<label, label> sharpAt;
            std::unordered_map<label, char> madeSharpAt;
            for( label e = 0; e < label(keA.size()); ++e ) { ++sharpAt[keVa[e]]; ++sharpAt[keVb[e]]; }
            std::vector<char> done(blunt.size(), 0);
            label nMadeSharp = 0;
            for( bool again = true; again; )
            {
                again = false;
                for( size_t i = 0; i < blunt.size(); ++i )
                {
                    if( done[i] ) continue;
                    const label a = blunt[i][0], b = blunt[i][1];
                    bool yes = false;
                    for( const label v : {a, b} )
                    {
                        const auto it = sharpAt.find(v);
                        // (where two sharp edges meet, or on along an edge made sharp)
                        if( (it != sharpAt.end() && it->second >= 2 && !madeSharpAt.count(v)) || (madeSharpAt.count(v) && it->second == 1) ) yes = true;
                    }
                    if( !yes ) continue;
                    // (only where the layers are thick against the cells there, as for the fans in blocks)
                    const label leaf = octree_.findLeafContainingVertex(0.5*(sp[a] + sp[b]));
                    if( leaf < 0 ) { done[i] = 1; continue; }
                    const scalar hEdge = octree_.returnLeaf(leaf).size(octree_.rootBox());
                    const scalar thickEdge = max(thick[surf[blunt[i][3]].region()], thick[surf[blunt[i][2]].region()]);
                    if( thickEdge < layerEdgeFansFrom_*hEdge ) { done[i] = 1; continue; }
                    const label before = keA.size();
                    addKnife(a, b, blunt[i][2], blunt[i][3]);
                    done[i] = 1;
                    if( label(keA.size()) == before ) continue;
                    ++sharpAt[a]; ++sharpAt[b];
                    for( const label v : {a, b} ) if( sharpAt[v] == 1 ) madeSharpAt[v] = 1;
                    ++nMadeSharp;
                    again = true;
                }
            }
            if( nMadeSharp )
                Info<< "Offset layers: " << nMadeSharp << " blunt convex edges (their walls turn by 40 degrees or more) that end where"
                    << " sharp edges meet count as sharp edges, for the fans in blocks" << endl;
        }
        keLimit = nLimiting > 0;
        if( capParts )
        {
            // Only a taper connected to a sharp convex edge between opposed
            // walls. Neither a nearby body nor a thin parallel plate is a seed.
            std::vector<taperSegment> candidates;
            std::vector<label> ids, front;
            for( label e = 0; e < label(keA.size()); ++e )
            {
                if( !keFan[e] || (keN1[e] & keN2[e]) > -0.5 || keThick[e] <= keH[e] ) continue;
                candidates.push_back({keVa[e], keVb[e], keH[e], keThick[e]});
                ids.push_back(e);
            }
            failedLayerEdges(surf, candidates, layerEdgeSlope_, &surface.seamVertex);
            // Edges at an angle to the grid keep their layers as they are:
            // say so, or the option would seem to have done its work there.
            label oblique = 0;
            for( label e = 0; e < label(keA.size()); ++e )
            {
                if( (keN1[e] & keN2[e]) > -0.5 || keThick[e] <= keH[e] ) continue;
                const vector ab = keB[e] - keA[e];
                const scalar len = mag(ab);
                if( len < VSMALL || cmptMax(cmptMag(ab)) > (1 - 1e-8)*len ) continue;
                for( const layerRetreat& s : layerRetreatSpots() )
                {
                    const vector dx = s.at - keA[e];
                    const scalar u = max(scalar(0), min(scalar(1), (dx & ab)/sqr(len)));
                    if( mag(dx - u*ab) > max(s.full, s.depth + s.h) ) continue;
                    ++oblique;
                    break;
                }
            }
            if( oblique )
                Info<< "Offset layers: knifeEdgePartFraction does not act on " << oblique
                    << " sharp edge segments where layers failed: they are not along a coordinate axis" << endl;
            label guarded = 0;
            for( label i = 0; i < label(ids.size()); ++i )
            {
                const auto& segment = candidates[i];
                const bool partial = segment.trimA > 0 || segment.trimB > 0;
                if( partial )
                {
                    ++guarded;
                    // Keep the end plane and its incident walls for the
                    // final repair. Two ends may belong to the same patch.
                    const auto& pf = surf.pointFacets();
                    const label e = ids[i];
                    const vector span = (keB[e] - keA[e])/mag(keB[e] - keA[e]);
                    // Limit this to the corner where half the solid is
                    // thinner than one full stack plus one grid cell.
                    const scalar width = max(mag(keN1[e] + keN2[e]), scalar(0.05));
                    for( label v : {segment.a, segment.b} )
                    {
                        if( (v == segment.a ? segment.trimA : segment.trimB) <= 0 ) continue;
                        const label other = v == segment.a ? segment.b : segment.a;
                        label end = -1, side1 = -1, side2 = -1;
                        vector normal = Zero;
                        forAllRow(pf, v, j)
                        {
                            const label t = pf(v, j), r = surf[t].region();
                            if( !layeredRegion[r] || mag(fn[t]) <= VSMALL ) continue;
                            const vector n = fn[t]/mag(fn[t]);
                            if( mag(n & span) > 1 - 1e-8 ) { normal = n; end = r; }
                            if( surf[t][0] == other || surf[t][1] == other || surf[t][2] == other )
                            {
                                if( side1 < 0 ) side1 = r;
                                else side2 = r;
                            }
                        }
                        if( end >= 0 && side2 >= 0 && end != side1 && end != side2 )
                        {
                            surface.tipFans.push_back(e);
                            surface.tipAtVertex.emplace(v, label(taperTips_.size()));
                            taperTips_.push_back({sp[v], normal, 2*(keThick[e] + keH[e])/width,
                                                   1e-6*keH[e], end, side1, side2});
                        }
                    }
                }
                if( !segment.recover ) continue;
                const label e = ids[i];
                // The fan remains available where this edge runs on
                // into a corner. Only the inner stretch is a bare rim.
                if( partial && layerRimClear_ <= 0 ) continue;
                // A taper thinner than the grid acts like two walls
                // ending on a bare rim. For straight walls the distance
                // between the walls at distance d along them is
                // d*|n1+n2|. Express rimClearCells across the solid, but
                // bound the reach even for nearly parallel sheets.
                if( layerRimClear_ > 0 )
                {
                    const scalar reach = keThick[e]/max(layerEdgeSlope_, scalar(0.05));
                    const scalar width = max(mag(keN1[e] + keN2[e]), VSMALL);
                    const label t = surf.pointFacets()(keVa[e], 0);
                    surface.taperPiece.push_back(surface.triComp[t]);
                    const vector axis = (keB[e] - keA[e])/mag(keB[e] - keA[e]);
                    surface.rmA.push_back(keA[e] + segment.trimA*axis);
                    surface.rmB.push_back(keB[e] - segment.trimB*axis);
                    if( bareEnd.empty() ) bareEnd.assign(keA.size(), 0);
                    if( partial )
                    {
                        if( stops.empty() ) stops.resize(keA.size());
                        stops[e] = {segment.trimA, segment.trimB};
                    }
                    bareEnd[e] = min(reach, layerRimClear_*keH[e]/width);
                    surface.rmClear.push_back(bareEnd[e]);
                }
                // The two walls meet here even if the triangle probes
                // could not resolve the vanishing thickness at the edge.
                if( !segment.trimA ) front.push_back(keVa[e]);
                if( !segment.trimB ) front.push_back(keVb[e]);
                if( !partial ) keFan[e] = 0;
            }
            if( guarded )
                Info<< "Offset layers: reserved physical corners on " << guarded
                    << " sharp taper segments; " << surface.taperPiece.size() << " bare segments remain" << endl;
            if( !front.empty() || !surface.taperPiece.empty() )
            {
                if( !surface.rmClear.empty() )
                    Info<< "Offset layers: ending both stacks at " << label(surface.rmClear.size())
                        << " sharp rim segments, leaving up to "
                        << *std::max_element(surface.rmClear.begin(), surface.rmClear.end()) << " bare" << endl;
                std::sort(front.begin(), front.end());
                front.erase(std::unique(front.begin(), front.end()), front.end());
                const label seeds = front.size();
                const VRWGraph& incident = surf.pointFacets();
                auto neighbours = [&](const label v, const auto& visit)
                {
                    forAllRow(incident, v, i)
                    {
                        const labelledTri& tri = surf[incident(v, i)];
                        if( !layeredRegion[tri.region()] ) continue;
                        for( label j = 0; j < 3; ++j ) if( tri[j] != v ) visit(tri[j]);
                    }
                };
                auto& cap = surface.partCap;
                cap.assign(sp.size(), maxThick);
                for( label v : front ) cap[v] = 0;
                for( size_t i = 0; i < front.size(); ++i )
                    neighbours(front[i], [&](const label v)
                    {
                        if( measured[v] < cap[v] )
                        {
                            cap[v] = measured[v];
                            front.push_back(v);
                        }
                    });

                // Continue the cap across the wall at no more than the
                // existing growth rate, also where a probe missed the part.
                typedef std::pair<scalar, label> entry;
                std::priority_queue<entry, std::vector<entry>, std::greater<entry>> todo;
                for( label v : front ) todo.emplace(cap[v], v);
                while( !todo.empty() )
                {
                    const entry a = todo.top(); todo.pop();
                    if( a.first > cap[a.second] ) continue;
                    neighbours(a.second, [&](const label v)
                    {
                        const scalar limit = a.first + layerEdgeSlope_*mag(sp[v] - sp[a.second]);
                        if( limit >= cap[v] ) return;
                        cap[v] = limit;
                        todo.emplace(limit, v);
                    });
                }
                Info<< "Offset layers: knifeEdgePartFraction " << layerPartFraction_
                    << " of half the part thickness at " << label(front.size()) - seeds
                    << " wall vertices, tapering to zero at " << seeds << " edge vertices" << endl;
            }
        }
        // (a limit at each vertex of the wall, spread by all threads from those in front: each value is the least over
        // the ways along the edges, whatever the order they are tried in)
        const auto spreadLimit = [&](std::vector<scalar>& limit, std::vector<label>& front)
        {
            const scalar slope = max(layerEdgeSlope_, scalar(0.05));
            const int nT = threadBudget::requested();
            std::vector<char> queued(sp.size(), 0);
            const VRWGraph& incident = surf.pointFacets();
            std::vector<std::vector<label>> nexts(nT);
            while( !front.empty() )
            {
                # ifdef USE_OMP
                # pragma omp parallel num_threads(nT) if( front.size() > 2048 )
                # endif
                {
                    # ifdef USE_OMP
                    std::vector<label>& next = nexts[omp_get_thread_num()];
                    # pragma omp for schedule(dynamic, 256)
                    # else
                    std::vector<label>& next = nexts[0];
                    # endif
                    for( label i = 0; i < label(front.size()); ++i )
                    {
                        const label v = front[i];
                        __atomic_store_n(&queued[v], char(0), __ATOMIC_SEQ_CST);
                        scalar from; __atomic_load(&limit[v], &from, __ATOMIC_SEQ_CST);
                        forAllRow(incident, v, j)
                        {
                            const labelledTri& tri = surf[incident(v, j)];
                            if( !layeredRegion[tri.region()] ) continue;
                            for( label k = 0; k < 3; ++k )
                            {
                                const label w = tri[k];
                                if( w == v ) continue;
                                scalar to = from + slope*mag(sp[w] - sp[v]), had;
                                __atomic_load(&limit[w], &had, __ATOMIC_SEQ_CST);
                                bool lower = false;
                                while( to < had && !(lower = __atomic_compare_exchange(&limit[w], &had, &to, false, __ATOMIC_SEQ_CST, __ATOMIC_SEQ_CST)) );
                                if( lower && !__atomic_exchange_n(&queued[w], char(1), __ATOMIC_SEQ_CST) ) next.push_back(w);
                            }
                        }
                    }
                }
                front.clear();
                for( auto& next : nexts ) { front.insert(front.end(), next.begin(), next.end()); next.clear(); }
            }
        };
        // ---- walls in gaps too narrow for the layers (bareInGaps): none there, and from there on they grow as beside
        // a thin edge.
        if( !bareInGaps().triangles.empty() )
        {
            scopeTimer timer_("  dist: layers left out in gaps");
            static std::vector<scalar> limit;
            static unsigned long long madeFor = 0;
            static scalar madeSlope = 0, madeThick = 0;
            const gapWalls& walls = bareInGaps();
            const scalar slope = max(layerEdgeSlope_, scalar(0.05));
            if( madeFor != walls.stamp || label(limit.size()) != label(sp.size()) || madeSlope != slope || madeThick != maxThick )
            {
                madeFor = walls.stamp; madeSlope = slope; madeThick = maxThick;
                limit.assign(sp.size(), maxThick);
                std::vector<label> front;
                for( const label t : walls.triangles )
                {
                    if( t < 0 || t >= nTri || !layeredRegion[surf[t].region()] ) continue;
                    for( label k = 0; k < 3; ++k ) if( limit[surf[t][k]] > 0 ) { limit[surf[t][k]] = 0; front.push_back(surf[t][k]); }
                }
                spreadLimit(limit, front);
            }
            auto& cap = surface.partCap;
            if( cap.empty() ) cap = limit;
            else for( size_t v = 0; v < cap.size(); ++v ) cap[v] = min(cap[v], limit[v]);
        }
        // ---- a wall that faces itself across a gap (above): its layers take the same share of it at most as those of
        // two walls do, and grow from there as beside a thin edge.
        if( !ownGaps().empty() && layerGapShare_ > 0 )
        {
            scopeTimer timer_("  dist: walls that face themselves");
            std::vector<scalar> limit(sp.size(), maxThick);
            std::vector<label> front;
            std::vector<label> nAt(nSurfPatches, 0);
            std::vector<scalar> least(nSurfPatches, GREAT);
            const VRWGraph& incident = surf.pointFacets();
            for( const auto& o : ownGaps() )
                if( layerGapShare_*o.second < limit[o.first] )
                {
                    if( limit[o.first] >= maxThick ) front.push_back(o.first);
                    limit[o.first] = layerGapShare_*o.second;
                    const label A = incident.sizeOfRow(o.first) ? surf[incident(o.first, 0)].region() : -1;
                    if( A >= 0 && A < nSurfPatches && layeredRegion[A] ) { ++nAt[A]; least[A] = min(least[A], o.second); }
                }
            spreadLimit(limit, front);
            for( label A = 0; A < nSurfPatches; ++A )
                if( nAt[A] )
                    Info<< "Offset layers: " << surf.patches()[A].name() << " faces itself across a gap (narrowest "
                        << least[A] << "): its layers take at most " << layerGapShare_ << " of it" << endl;
            auto& cap = surface.partCap;
            if( cap.empty() ) cap = limit;
            else for( size_t v = 0; v < cap.size(); ++v ) cap[v] = min(cap[v], limit[v]);
        }
        // ---- places without layers (layerBareSpots, the last resort of the caller): the retreat thinned the
        // layers there as far as it goes and the wall is still a lump, a pocket or a cut-off edge. A rim of no
        // length is put at each: the layers stop within its radius and grow back beside it like those beside a
        // bare wall, and what is left inside is cut against the triangles themselves, like a recovered taper (two
        // crossings on a grid edge, the sharp edges followed). Such a place can lie anywhere on a layered wall.
        {
            label nBare = 0;
            scalar widest = 0;
            for( const layerRetreat& s : layerBareSpots() )
            {
                point q; scalar d2; label t = -1, r = -1;
                octree_.findNearestSurfacePoint(q, d2, t, r, s.at, 10, true, &layeredRegion);
                if( t < 0 || t >= nTri || r < 0 || r >= nSurfPatches || !layeredRegion[r] ) continue;
                if( std::sqrt(d2) > s.clear ) continue;
                surface.taperPiece.push_back(surface.triComp[t]);
                surface.rmA.push_back(q);
                surface.rmB.push_back(q);
                surface.rmClear.push_back(s.clear);
                widest = max(widest, s.clear);
                ++nBare;
                // (a sharp edge whole inside the bare place has no layers to turn round it)
                for( label e = 0; e < label(keA.size()); ++e )
                    if( keFan[e] && mag(keA[e] - q) < s.clear && mag(keB[e] - q) < s.clear ) keFan[e] = 0;
            }
            if( nBare )
                Info<< "Offset layers: no layers at " << nBare << " places where they could not be kept, within up to "
                    << widest << " of each: the wall is cut on the surface itself there (boundaryLayers/layerFallback)" << endl;
        }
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
            scopeTimer timer_("  dist: rims of layered walls");
            boolList bare(layeredRegion.size());
            forAll(bare, r) bare[r] = !layeredRegion[r];
            std::vector<label> nRimOf(nSurfPatches, 0), nGoesOnOf(nSurfPatches, 0);
            label nRimTies = 0;
            struct rim { label a, b, B; scalar clear; bool sharp; };
            std::vector<std::vector<rim>> rims(nBends);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) reduction(+:nRimTies)
            # endif
            for( label part = 0; part < nBends; ++part )
            for( label t = 4096*part; t < min(nTri, 4096*(part + 1)); ++t )
            {
                const label A = surf[t].region();
                if( A < 0 || A >= nSurfPatches || !layeredRegion[A] || mag(fn[t]) < VSMALL || thick[A] <= 0 ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                    if( !oneLayered(triEdges(t, k)) ) continue;       // (layered on both sides)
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
                    // Or the wall goes on without layers, or turns away by less than a sharp edge (a blade's
                    // fillet that runs out into a hub without layers, a hub that goes on as a shaft, a strip of
                    // a wing named apart): no edge for the layers to end at, and they rolled over the line onto
                    // the bare wall at their whole thickness all the same. The cells of that roll are wedges
                    // with their thin end on the line, each beside full-size cells: a flow solver blew up in
                    // them at a propeller's blade roots, and at the line between its hub and shaft once the hub
                    // had layers too (velocity 2e7 m/s after 90 iterations, first order, relaxation 0.3/0.1).
                    // Everything but a concave junction, where the bare wall rises in front of the layers and
                    // they run into it at their thickness, ends as at a sharp rim. (boundaryLayers/taperToBareWall)
                    auto goesOnWith = [&](const label tb) -> bool
                    {
                        if( !layerTaperToBare_ ) return false;
                        // (a wall, not a flat boundary of the domain: where a layered wall runs out through an
                        // outlet at a shallow angle, or goes on as a run-in plane in front of a plate, the layers
                        // end at the plane as before)
                        const label rb = surf[tb].region();
                        if( rb < 0 || rb >= nSurfPatches
                         || (surface.flatRegion[rb] && surf.patches()[rb].geometricType() != "wall") ) return false;
                        const vector n2 = fn[tb]/mag(fn[tb]);
                        vector s2 = (sp[surf[tb][0]] + sp[surf[tb][1]] + sp[surf[tb][2]])/3.0 - m;
                        s2 -= (s2 & tng)*tng;
                        if( mag(s2) < VSMALL ) return false;
                        // (the two lie on either side of the line, not folded onto each other)
                        if( (s1 & s2) > 0 && (n1 & n2) < 0 ) return false;
                        return (n2 & s1) <= 0.17*mag(s1) && (n1 & s2) <= 0.17*mag(s2);
                    };
                    const bool sharpRim = convexWith(t2);
                    if( !sharpRim && !goesOnWith(t2) ) continue;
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
                            if( !convexWith(tb) && !goesOnWith(tb) ) { all = false; break; }
                        }
                        if( !all ) { ++nRimTies; continue; }
                    }
                    rims[part].push_back(rim{a, b, B, layerRimClear_*h, sharpRim});
                }
            }
            for( const auto& some : rims )
                for( const rim& r : some )
                {
                    surface.rmA.push_back(sp[r.a]); surface.rmB.push_back(sp[r.b]);
                    surface.rmClear.push_back(r.clear);
                    if( r.sharp ) ++nRimOf[r.B]; else ++nGoesOnOf[r.B];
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
                            {
                                const unsigned long long key = surface.keKey(i, j, kk);
                                surface.rmGrid[key].push_back(e);
                                if( e >= label(surface.taperPiece.size()) ) continue;
                                if( surface.taperBoxes.empty() ) surface.taperBoxes.assign(2048, 0);
                                const size_t box = surfaceData::taperBox(key);
                                surface.taperBoxes[box >> 6] |= 1ULL << (box & 63);
                            }
                }
                surface.boxRims();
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
                for( label r = 0; r < nSurfPatches; ++r )
                    if( nGoesOnOf[r] )
                    {
                        Info<< "Offset layers: the layered wall goes on as " << surf.patches()[r].name()
                            << ", which has no layers (" << nGoesOnOf[r] << " edges of the surface, no sharp edge between"
                            << " them): ";
                        if( layerRimClear_ > 0 )
                            Info<< "the layers thin to nothing towards that line and stop " << layerRimClear_
                                << " cells short of it (boundaryLayers/rimClearCells), growing by " << layerEdgeSlope_
                                << " x the distance from there (boundaryLayers/taperToBareWall no: they roll over the"
                                << " line at their whole thickness, as before)" << endl;
                        else
                            Info<< "the layers thin towards that line, to a tenth of their thickness there, growing by "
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
            scopeTimer timer_("  dist: seams of layered walls");
            // the edges with one layered triangle; of those, the ones no other triangle uses
            struct seamEdge { label a, b; scalar len, h, thick; vector n1, n2; };
            std::vector<seamEdge> cand;
            std::vector<std::vector<seamEdge>> found(nBends);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(threadBudget::requested())
            # endif
            {
            boolList mask(layeredRegion);
            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 1)
            # endif
            for( label part = 0; part < nBends; ++part )
            for( label t = 4096*part; t < min(nTri, 4096*(part + 1)); ++t )
            {
                const label A = surf[t].region();
                if( A < 0 || A >= nSurfPatches || !layeredRegion[A] || mag(fn[t]) < VSMALL ) continue;
                for( label k = 0; k < 3; ++k )
                {
                    const label a = surf[t][k], b = surf[t][(k + 1) % 3];
                    const label e = triEdges(t, k);
                    if( edgeTris.sizeOfRow(e) != 1 ) continue;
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
                    found[part].push_back(c);
                }
            }
            }
            for( const auto& some : found ) cand.insert(cand.end(), some.begin(), some.end());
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
            surface.keLen.assign(nE, 0);
            for( label e = 0; e < nE; ++e ) surface.keLen[e] = mag(keB[e] - keA[e]);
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
            surface.keTurnA.assign(nE, -1); surface.keTurnB.assign(nE, -1);
            auto& keTurnA = surface.keTurnA; auto& keTurnB = surface.keTurnB;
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
                    // (the line turns here: by more than rounding)
                    if( mag(keAxis[e] ^ keAxis[en]) > 1e-6 ) (end == 0 ? keTurnA : keTurnB)[e] = en;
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
                // A line along the grid that ends in a corner where a fan in blocks ends has a fan in blocks
                // too. (Its own kind of fan has three rays and no planes; at the corner the cone and the ends
                // of the two fans in blocks had no lattice to meet it. A box turned about one axis, four of
                // its edges along the grid: up to 40 cells not closed and 10 faces without a column at its
                // corners.)
                for( bool again = true; again; )
                {
                    again = false;
                    for( label e = 0; e < nE; ++e )
                    {
                        if( keFan[e] != 1 || ratio[keLine[e]] < layerEdgeFansFrom_*hN[keLine[e]] ) continue;
                        bool blocks = false;
                        for( const label v : {keVa[e], keVb[e]} )
                        {
                            const std::vector<label>& L = at[v];
                            if( L.size() < 3 ) continue;
                            for( const label en : L ) if( keFan[en] == 2 ) blocks = true;
                        }
                        if( !blocks ) continue;
                        for( label e2 = 0; e2 < nE; ++e2 ) if( keLine[e2] == keLine[e] && keFan[e2] == 1 ) keFan[e2] = 2;
                        again = true;
                    }
                }
                keLineStep.assign(keLineTotal.size(), GREAT);
                for( label l = 0; l < label(keLineTotal.size()); ++l )
                {
                    const scalar h = hSum[l]/scalar(max(hN[l], label(1)));
                    const label n = max(label(1), label(std::floor(keLineTotal[l]/max(h, VSMALL) + 0.5)));
                    keLineStep[l] = keLineTotal[l]/scalar(n);
                }
                // A line that turns at its vertices (a rim of many sides, a round rim): a plane of the lattice
                // at each vertex where it turns, the one that halves the turn. Between two such vertices the
                // line has a whole number of steps, and the lengths of its edges along the line are stretched
                // to that (vertices less than 0.6 of a step apart share a span).
                // (With the planes a step apart all along the line, a block lay across a vertex, and the feet
                // of the points of a face in it stood on both edges: three feet on a line that bends are a
                // triangle, turned over for half of such faces, and the lowest layers of the column on it had
                // no volume. A prism of 12 sides, 30 degrees a vertex: 10 such faces without a column.)
                label nTurnLines = 0, nTurnPlanes = 0;
                for( label l = 0; l < label(keLineTotal.size()); ++l )
                {
                    if( label(keLineEdges.size()) <= l || keLineEdges[l].empty() ) continue;
                    const std::vector<label>& E = keLineEdges[l];
                    bool turns = false;
                    for( const label e : E ) if( keFan[e] == 2 && (keTurnA[e] >= 0 || keTurnB[e] >= 0) ) turns = true;
                    if( !turns ) continue;
                    const scalar step = keLineStep[l];
                    std::vector<label> spanEnd;         // (the last edge of each span, by its place in E)
                    scalar acc = 0;
                    for( label i = 0; i < label(E.size()); ++i )
                    {
                        const label e = E[i];
                        acc += mag(keB[e] - keA[e]);
                        if( i + 1 == label(E.size()) )
                        {
                            if( acc < 0.6*step && !spanEnd.empty() ) spanEnd.back() = i; else spanEnd.push_back(i);
                        }
                        else if( (keFlip[e] ? keTurnA[e] : keTurnB[e]) >= 0 && acc >= 0.6*step ) { spanEnd.push_back(i); acc = 0; }
                    }
                    scalar t = 0; label i0 = 0;
                    for( const label last : spanEnd )
                    {
                        scalar S = 0;
                        for( label i = i0; i <= last; ++i ) S += mag(keB[E[i]] - keA[E[i]]);
                        const label n = max(label(1), label(std::floor(S/step + 0.5)));
                        const scalar sc = scalar(n)*step/max(S, VSMALL);
                        scalar ts = t;
                        for( label i = i0; i <= last; ++i )
                        {
                            const label e = E[i];
                            keT0[e] = ts;
                            surface.keLen[e] = i == last ? t + scalar(n)*step - ts : sc*mag(keB[e] - keA[e]);
                            ts += surface.keLen[e];
                        }
                        t += scalar(n)*step;
                        i0 = last + 1;
                        ++nTurnPlanes;
                    }
                    keLineTotal[l] = t;
                    if( keLineLength[l] > 0 ) keLineLength[l] = t;
                    ++nTurnLines;
                }
                if( nTurnLines > 0 )
                    Info<< "Offset layers: " << nTurnLines << " lines of sharp edges with fans in blocks turn at their vertices; "
                        << nTurnPlanes << " planes of the lattice at such vertices, each halving the turn there" << endl;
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

    sub_.next("  dist: retreat");
    // ---- places where the mesh made before this one could not keep its layers (see retreatLimit).
    // (After the knife edges: at such an edge the layers keep half a cell. Thinner than that the grid
    // does not follow the layers' outer edge round the edge any more and cuts the edge off: a
    // propeller's blade tip, a knife edge in cells of 3.1 mm, with the layers thinned to a tenth
    // (0.48 mm) lost its last 0.7 mm and kept a lump 1.35 mm high beside the cut.)
    if( offsetLayers && maxThick > 0 && !layerRetreatSpots().empty() )
    {
        // (boundaryLayers/retreatClear) A lump of the wall check where the layers are as thin already as
        // thinning to a tenth makes them (towards a rim they share with a wall without layers, in a narrow
        // gap): thinning there changes nothing, and the round after the next mesh takes the layers away
        // there (to a fiftieth within three quarters of a cell), where the lump stays and is under a fifth
        // of the layers' thickness asked for. They are taken away at once instead where that round is sure
        // to come and to find the lump as it is: another place of the same round thins the layers to half
        // or less, so the next mesh is made anyway, and no place of the round that is not such a lump
        // reaches as far as this one's thinning (each with its own radius and the slope back to the full
        // layers, half a cell more), so nothing changes round it before then. A group of such lumps
        // within reach of each other goes together. (Rotor 37: a face of the layers' outer edge left as
        // wall, 0.023 mm high, where the layers thin towards the rim of a blade's tip: a meshing pass for
        // it alone. A blade leaning in a gap, eight places where the gap keeps the layers at a tenth or
        // a little more: taking one of them away while the others were thinned left 814 faces off the
        // surface after three more rounds, where thinning them all and then taking them all away left
        // none. A pipe whose layered wall ends at its open ends: all four places beside its ends lie
        // where the layers thin to nothing; taking two of them away changed the walls round them, and
        // the rounds after that left 84 faces off instead of 76.) Not at a sharp convex edge, where
        // thinning keeps half a cell (below).
        label nThinAlready = 0;
        if( layerRetreatClear() )
        {
            std::vector<layerRetreat>& all = layerRetreatSpots();
            label newest = -1;
            for( const layerRetreat& s : all ) newest = max(newest, s.round);
            const scalar slope = max(layerEdgeSlope_, scalar(0.05));
            std::vector<size_t> ids;
            std::vector<char> cand;
            std::vector<scalar> reach, hOf;
            bool changes = false;
            for( size_t i = 0; newest >= 0 && i < all.size(); ++i )
            {
                const layerRetreat& s = all[i];
                if( s.round != newest ) continue;
                const label leaf = octree_.findLeafContainingVertex(s.at);
                const scalar h = s.h > 0 ? s.h : leaf >= 0 ? octree_.returnLeaf(leaf).size(octree_.rootBox()) : s.depth;
                const bool atEdge = s.clear <= 0 && surface.knifeEdgeAt(s.at, min(surface.keCell, s.depth + h)) >= 0;
                point q; scalar d2; label t = -1, r = -1;
                octree_.findNearestSurfacePoint(q, d2, t, r, s.at, 10, true);
                const bool layered = r >= 0 && r < nSurfPatches && layeredRegion[r];
                const scalar T0 = layered ? thick[r] : (s.full > 0 ? s.full : maxThick);
                // (the thickness there before any retreat: surface.rtCell is not set yet)
                const scalar T = layered ? surface.limitedThickness(q, q, t, r) : -1;
                const scalar thinTo = s.clear > 0 ? 0.02*T0 : max(0.1*T0, atEdge ? 0.5*h : scalar(0));
                if( T > 2*thinTo ) changes = true;
                const bool c = layered && leaf >= 0 && s.clear <= 0 && s.src == 0 && !atEdge && s.full > 0
                            && s.depth <= 0.2*s.full && T <= thinTo*(1 + 1e-6);
                ids.push_back(i);
                cand.push_back(c);
                hOf.push_back(h);
                reach.push_back((c ? 0.75*h : s.clear > 0 ? s.clear : s.depth) + T0/slope);
                if( std::getenv("CFMESH_ABSORB_DEBUG") )
                    Info<< "RETREAT thin already? " << s.at << " depth " << s.depth << " src " << s.src << " clear " << s.clear
                        << " T " << T << " thinned to " << thinTo << (c ? " (a candidate)" : "") << endl;
            }
            // (the groups of places within reach of each other)
            std::vector<label> grp(ids.size());
            std::iota(grp.begin(), grp.end(), 0);
            std::function<label(label)> top = [&](label k) { while( grp[k] != k ) k = grp[k] = grp[grp[k]]; return k; };
            for( size_t k = 0; changes && k < ids.size(); ++k )
                for( size_t m = k + 1; m < ids.size(); ++m )
                    if( mag(all[ids[k]].at - all[ids[m]].at) < reach[k] + reach[m] + 0.5*max(hOf[k], hOf[m]) )
                        grp[top(label(m))] = top(label(k));
            std::vector<char> mixed(ids.size(), 0);
            for( size_t k = 0; changes && k < ids.size(); ++k ) if( !cand[k] ) mixed[top(label(k))] = 1;
            for( size_t k = 0; changes && k < ids.size(); ++k )
            {
                if( !cand[k] || mixed[top(label(k))] ) continue;
                layerRetreat& s = all[ids[k]];
                s.h = hOf[k];
                s.clear = 0.75*hOf[k];
                ++nThinAlready;
            }
        }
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
            surface.rtH.push_back(leaf >= 0 ? octree_.returnLeaf(leaf).size(octree_.rootBox()) : GREAT);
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
            << " without a column, or a whole column absorbed by the final repair), to the smaller of a tenth of their thickness and 0.4 grid cells there";
        if( nAtEdge ) Info<< " (" << nAtEdge << " of them at a sharp convex edge: to half a cell, if that is more)";
        if( nCleared )
        {
            Info<< "; at " << nCleared << " of them, where they failed next to a place thinned before, or lower than"
                << " thinning to a tenth reaches";
            if( nThinAlready ) Info<< ", or (" << nThinAlready << " of them, this time) where they are as thin as a tenth already";
            Info<< ", to a fiftieth (within " << clearMin;
            if( clearMax > clearMin ) Info<< " to " << clearMax;
            Info<< " m of the place, growing by knifeEdgeSlope beyond)";
        }
        Info<< endl;
    }

    sub_.next("  dist: offset layers");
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
                if( layeredRegion[r] && !surface.thinnedOut(nearestP[p], r, nearTri[p]) ) { phi[p] -= thick[r]; offsetOf[p] = -1; }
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

    // At a bare taper both walls can cross a single grid edge. Give
    // the clipper a common zero endpoint on the sharp line and a sample
    // inside the solid behind it. A zero with only fluid neighbours
    // would still leave the last part of the edge out of the mesh.
    std::vector<char> held;
    if( !bareEnd.empty() )
    {
        held.assign(nPoints, 0);
        label nEdge = 0, nInside = 0;
        // Decide about a grid point on the edge only after the samples
        // inside the solid are known. A diagonal neighbour on a face
        // cannot supply the solid end of a cut grid edge.
        std::vector<std::pair<label, point>> edgeTargets;
        for( label p = 0; p < nPoints; ++p )
        {
            const scalar h = hP[p], tol = 0.5*h;
            if( farPoint[p] || mag(raw[p]) > tol ) continue;
            const vector g = (points[p] - keOrigin)/keCell;
            const auto it = keGrid.find(surface.keKey(label(std::floor(g.x())), label(std::floor(g.y())), label(std::floor(g.z()))));
            if( it == keGrid.end() ) continue;
            scalar best = sqr(tol), sd = 0;
            point target = points[p];
            for( label e : it->second )
            {
                if( bareEnd[e] <= 0 ) continue;
                const vector ab = keB[e] - keA[e];
                const scalar u = ((points[p] - keA[e]) & ab)/magSqr(ab);
                if( !stops.empty() && ((stops[e].first > 0 && u*mag(ab) < stops[e].first)
                    || (stops[e].second > 0 && (1-u)*mag(ab) < stops[e].second)) ) continue;
                // The distance field continues past a clipped plane. Hold
                // the next row there too, so clipping the last interval
                // gives the exact intersection with the edge.
                if( u < 0 || u > 1 )
                {
                    const label v = u < 0 ? keVa[e] : keVb[e];
                    if( !beyondPlane[p] || !surface.seamVertex[v]
                     || max(-u, u-1)*mag(ab) > 2*h ) continue;
                }
                const point q = keA[e] + u*ab;
                const scalar d = (q - points[p]) & keOut[e];
                if( d <= tol )
                {
                    const scalar r2 = magSqr(q - points[p]);
                    if( r2 < best ) { best = r2; target = q; sd = 0; }
                    continue;
                }
                // Within a cell across the solid, move towards the
                // bisector only where the actual surface confirms that
                // the new sample lies inside the unlayered part.
                if( d > bareEnd[e] || d*mag(keN1[e] + keN2[e]) >= h ) continue;
                const point mid = q - d*keOut[e];
                const scalar r2 = magSqr(mid - points[p]);
                if( r2 >= best ) continue;
                point foot; label t;
                const scalar s = surface.rawSigned(mid, foot, t);
                if( s >= 0 || t < 0 ) continue;
                const label r = surf[t].region();
                if( !layeredRegion[r] || !surface.thinnedOut(foot, r, t) ) continue;
                best = r2; target = mid; sd = s;
            }
            if( best >= sqr(tol) ) continue;
            if( sd == 0 )
            {
                edgeTargets.emplace_back(p, target);
                held[p] = 2;
                continue;
            }
            points[p] = target;
            phi[p] = raw[p] = sd;
            held[p] = 1;
            ++nInside;
        }
        // A zero with fluid on every incident grid edge shortens the
        // section. Leave that vertex on the grid so the two intersections
        // and the corner between them are found by the thin-part cut.
        if( !edgeTargets.empty() )
        {
            for( label fI = 0; fI < nFaces; ++fI )
            {
                const face& f = faces[fI];
                forAll(f, i)
                {
                    const label a = f[i], b = f.nextLabel(i);
                    if( held[a] == 2 && held[b] < 2 && phi[b] < 0 ) held[a] = 3;
                    if( held[b] == 2 && held[a] < 2 && phi[a] < 0 ) held[b] = 3;
                }
            }
            for( const auto& edge : edgeTargets )
            {
                const label p = edge.first;
                if( held[p] != 3 ) { held[p] = 0; continue; }
                points[p] = edge.second;
                phi[p] = raw[p] = 0;
                held[p] = 1;
                ++nEdge;
            }
        }
        if( nEdge < label(edgeTargets.size()) )
            Info<< "Offset layers: left " << label(edgeTargets.size()) - nEdge
                << " edge samples without a solid neighbour for the thin-part cut" << endl;
        Info<< "Offset layers: held " << nEdge << " grid points on sharp edges and "
            << nInside << " inside their bare tapers" << endl;
    }

    sub_.next("  dist: push off");
    // ---- points close to the surface: pushed off it (default) or snapped
    // onto it. Pushing keeps every point at least snapFraction x local size
    // from the surface, so no cut is thinner than that and no point lies on
    // the surface (points on it make pinched cells and, near sharp edges,
    // cluster onto the same spot); the cut faces still lie on the surface.
    label nSnapped = 0, nPushedAgain = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1024) reduction(+ : nSnapped, nPushedAgain)
    # endif
    for( label p = 0; p < nPoints; ++p )
    {
        const scalar lim = snapFraction_*hP[p];
        if( mag(phi[p]) >= lim || raw[p] >= GREAT ) continue;
        if( !held.empty() && held[p] ) continue;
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
