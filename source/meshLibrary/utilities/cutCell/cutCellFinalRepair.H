/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    cutCellMesher::finalRepair: the repair run on the finished mesh (after the boundary
    layers and after each quality pass).

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/

// schema-path: settings = /cutCell
bool cutCellMesher::finalRepair(polyMeshGen& mesh, const dictionary& settings, const dictionary* layerThickness)
{
    return finalRepair(mesh, settings, layerThickness, labelList());
}


bool cutCellMesher::finalRepair
(
    polyMeshGen& mesh, const dictionary& settings, const dictionary* layerThickness,
    const labelList& targetedPatches, const wallDistanceTest& withinDistance,
    const bool bareTaper
)
{
    scalar unusedSkew = 0;
    return finalRepairImpl(mesh, settings, layerThickness, targetedPatches, false, unusedSkew, withinDistance, bareTaper);
}


bool cutCellMesher::repairSnappedSkew
(
    polyMeshGen& mesh, const dictionary& settings, scalar& finalSkew
)
{
    // The interior topology changes would invalidate cell selections or
    // on-disk zone labels. The writer has no mapping for those selections.
    DynList<label> ids;
    mesh.cellSubsetIndices(ids);
    const Time& time = mesh.returnTime();
    const fileName constantDir(time.path()/time.constant());
    const fileName dir(constantDir/"polyMesh");
    // The mesh writer cannot preserve these dictionaries or non-conformal
    // finite-volume addressing, which depends on the old face labels.
    if
    (
        mesh.hasExtraBoundaryEntries()
     || isDir(constantDir/"fvMesh")
     || isDir(time.path()/time.name()/"fvMesh")
    )
    {
        Info<< "Skewness rescue: retaining mesh with boundary metadata "
            << "or finite-volume addressing" << endl;
        return false;
    }
    if( ids.size() || isFile(dir/"cellZones") || isFile(dir/"faceZones")
     || isFile(dir/"pointZones") )
    {
        Info<< "Skewness rescue: retaining mesh with topology selections" << endl;
        return false;
    }
    return finalRepairImpl(mesh, settings, nullptr, labelList(), true, finalSkew, {});
}


bool cutCellMesher::finalRepairImpl
(
    polyMeshGen& mesh, const dictionary& settings, const dictionary* layerThickness,
    const labelList& targetedPatches, const bool keepBoundaryFaces, scalar& finalSkew,
    const wallDistanceTest& withinDistance, const bool bareTaper
)
{
    if( !settings.lookupOrDefault<bool>("finalRepair", true) ) return false;
    scopeTimer timer_("cutCellMesher::finalRepair");
    // (CFMESH_TIMINGS=1 lists the time of each part)
    sectionTimer part_;
    part_.next("final repair: the mesh into lists, settings");
    if( Pstream::parRun() )
        FatalErrorInFunction
            << "the cut-cell repair runs in serial (OpenMP) only" << exit(FatalError);
    repairSettings rs = readRepair(settings);
    rs.withinWallDistance = withinDistance;
    rs.bareTaper = bareTaper;
    rs.acceptedSkew = min(scalar(4), acceptedSkewness());
    // (In a mesh that is made again round its bad places a cell left as it is says where, and costs a place; one
    // taken out with its column was a lump of wall, and the cells round the lump went after it: a propeller's blade
    // tips, 93 damaged wall faces before this repair and 792 after it, up to five cells deep.)
    rs.limitDents = !keepBoundaryFaces && withinDistance && rs.maxWallRepairDistance == 0 && layerThickness
        && (window().active() || label(mesh.cells().size()) >= windowsFrom());
    rs.nextMesh = rs.limitDents;
    // (without layers, where taking bad cells out left dents: only those that leave none)
    const bool dentsOnly = !keepBoundaryFaces && withinDistance && rs.maxWallRepairDistance == 0 && !layerThickness
        && keepWallCells() && keepWallPlaces().empty();
    // (without offset layers: no dents, see cartesianMeshGenerator::cutCellFinalRepair)
    if( noNewDents() && !keepBoundaryFaces && withinDistance && rs.maxWallRepairDistance == 0 ) rs.limitDents = true;
    if( dentsOnly ) rs.limitDents = true;
    if( rs.maxWallRepairDistance > 0 )
        Info<< "Final repair: replacement wall distance limit " << rs.maxWallRepairDistance
            << " m" << (withinDistance ? "" : " (no source mapping: wall removals disabled)") << endl;
    rs.keepBoundaryFaces = keepBoundaryFaces;
    if( repairOnlyChecks() ) rs.rounds = 0;
    if( keepBoundaryFaces )
    {
        rs.moves = false;
        rs.absorbFraction = 0;
        rs.dropFraction = 0;
    }
    // nothing after this needs a closed wall (checkMesh does not fail a
    // multiply connected patch), so absorbing may open it
    rs.keepManifold = settings.lookupOrDefault<bool>("finalRepairKeepWallClosed", false);
    rs.absorbInvalidFraction = keepBoundaryFaces || (keepWallCells() && keepWallPlaces().empty() && !dentsOnly) ? 0 : settings.lookupOrDefault<scalar>("finalAbsorbFraction", 4.0);
    // experimental (block fans of layers round oblique edges leave the faces
    // between stacked fan cells in pieces): see repairSettings
    rs.uniteFacePieces = settings.lookupOrDefault<bool>("uniteFacePieces", false);
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const label nInt = mesh.nInternalFaces();
    const PtrList<boundaryPatch>& bnd = mesh.boundaries();

    std::vector<point> P;
    std::vector<poly> nf;
    std::vector<label> nfOwn, nfNei, nfPatch;
    std::vector<char> nfBoundary;
    makeRoom(P, points.size()); makeRoom(nf, faces.size()); makeRoom(nfBoundary, faces.size());
    for( std::vector<label>* v : {&nfOwn, &nfNei, &nfPatch} ) makeRoom(*v, faces.size());
    P.resize(points.size()); nf.resize(faces.size()); nfOwn.resize(faces.size());
    nfNei.resize(faces.size(), -1); nfPatch.resize(faces.size(), -1); nfBoundary.resize(faces.size(), 0);
    // (each face and point on its own: on several threads)
    # ifdef USE_OMP
    # pragma omp parallel num_threads(threadBudget::requested())
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(static, 4096) nowait
        # endif
        for( label v = 0; v < points.size(); ++v ) P[v] = points[v];
        # ifdef USE_OMP
        # pragma omp for schedule(static, 4096)
        # endif
        for( label f = 0; f < faces.size(); ++f )
        {
            nf[f].assign(faces[f].begin(), faces[f].end());
            nfOwn[f] = own[f];
            if( f < nInt ) nfNei[f] = nei[f];
            else nfBoundary[f] = 1;
        }
    }
    wordList patchNames(bnd.size());
    // a sliding interface (or any patch named): small boundary faces united
    if( settings.found("uniteSmallFacesOn") )
    {
        const wordReList names(settings.lookup("uniteSmallFacesOn"));
        rs.uniteSmallFraction = settings.lookupOrDefault<scalar>("uniteSmallFaceFraction", 0.25);
        rs.uniteSmallAngleDeg = settings.lookupOrDefault<scalar>("uniteSmallFaceAngle", 30);
        rs.uniteSmallOn.assign(bnd.size(), 0);
        label nOn = 0;
        forAll(bnd, pI)
            forAll(names, nI)
                if( names[nI].match(bnd[pI].patchName()) ) { rs.uniteSmallOn[pI] = 1; ++nOn; break; }
        if( !nOn ) rs.uniteSmallOn.clear();
    }
    // whole layer columns are kept: the height from which a wall cell on a
    // layered patch counts as one (3/4 of the layers' thickness; the caller
    // gives the thickness by patch name)
    // schema-path: settings = /cutCell
    rs.keepSharpEdges = settings.lookupOrDefault<bool>("recoverSharpEdges", false);
    if( layerThickness )
    {
        rs.sharpOn.assign(bnd.size(), 0);
        forAll(bnd, pI) rs.sharpOn[pI] = !layerThickness->found(bnd[pI].patchName());
    }
    if( !settings.lookupOrDefault<bool>("absorbLayerColumns", false) && layerThickness )
    {
        const dictionary& lt = *layerThickness;
        rs.columnDepth.assign(bnd.size(), 0);
        label nLayered = 0;
        forAll(bnd, pI)
            if( lt.found(bnd[pI].patchName()) )
            {
                rs.columnDepth[pI] = 0.75*readScalar(lt.lookup(bnd[pI].patchName()));
                ++nLayered;
            }
        if( nLayered ) Info<< "Final repair: whole layer columns on " << nLayered << " layered patches are not absorbed" << endl;
        else rs.columnDepth.clear();
    }
    forAll(bnd, pI)
    {
        patchNames[pI] = bnd[pI].patchName();
        const label start = bnd[pI].patchStart();
        for( label f = start; f < start + bnd[pI].patchSize(); ++f ) nfPatch[f] = pI;
    }
    forAll(bnd, pI) if( bnd[pI].patchType() == "rimOfPart" ) rs.rimPatch = pI;
    label nCells = mesh.cells().size();

    // interior points may move up to finalMoveFraction x their longest
    // edge (every move is checked, so a long reach is safe)
    const scalar moveFraction = settings.lookupOrDefault<scalar>("finalMoveFraction", 0.3);
    std::vector<scalar> maxMove;
    makeRoom(maxMove, P.size());
    maxMove.resize(P.size(), 0);
    {
        // (the faces in parallel: a maximum, the same in any order; kept as the bits of the
        // length, which for a length, never negative, order as the lengths do, see cutCellPlaneClip.H)
        static_assert(sizeof(scalar) == sizeof(unsigned long long), "scalar: 8 bytes");
        rawList<unsigned long long> bits;
        fillList(bits, P.size(), 0ULL);                           // (the bits of 0.0)
        const label nF = nf.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            const poly& pf = nf[f];
            for( size_t i = 0; i < pf.size(); ++i )
            {
                const label a = pf[i], b = pf[(i + 1) % pf.size()];
                const scalar l = moveFraction*mag(P[a] - P[b]);
                if( !(l > 0) ) continue;
                unsigned long long nb;
                std::memcpy(&nb, &l, sizeof(nb));
                for( const label v : {a, b} )
                {
                    unsigned long long cur = __atomic_load_n(&bits[v], __ATOMIC_RELAXED);
                    while( nb > cur && !__atomic_compare_exchange_n(&bits[v], &cur, nb, true, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) {}
                }
            }
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(bits.size())) schedule(static)
        # endif
        for( size_t v = 0; v < bits.size(); ++v ) std::memcpy(&maxMove[v], &bits[v], sizeof(scalar));
    }
    // boundary points may slide in their plane where every boundary face
    // around them lies in one plane (flat patches: periodic, inlet,
    // outlet...), so the geometry does not change; others stay put
    slidePlanes slidePl;
    makeRoom(slidePl.normal, P.size());
    slidePl.normal.assign(P.size(), vector::zero);
    makeRoom(slidePl.border, P.size());
    slidePl.border.resize(P.size());
    std::vector<vector>& slide = slidePl.normal;
    // (the boundary faces' areas and centres, each face on its own, on several threads: the
    // tests below take them in the order of the faces)
    const label nB = label(nf.size()) - nInt;
    std::vector<vector> bA(nB);
    std::vector<point> bC(nB);
    std::vector<char> bKind(nB, 0);         // 1: no area, 2: a kink inside the face
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static, 1024)
    # endif
    for( label k = 0; k < nB; ++k )
    {
        const poly& L = nf[nInt + k];
        polyGeometry(L, P, bA[k], bC[k]);
        const scalar m = mag(bA[k]);
        if( m < VSMALL ) { bKind[k] = 1; continue; }
        const vector n = bA[k]/m;
        // the plane must contain the face itself (no kink inside a face)
        for( const label w : L ) if( mag((P[w] - bC[k]) & n) > 1e-6*std::sqrt(m) ) { bKind[k] = 2; break; }
    }
    {
        std::vector<char> curved(P.size(), 0);
        std::vector<char> seen(P.size(), 0);
        for( label f = nInt; f < label(nf.size()); ++f )
        {
            const label k = f - nInt;
            if( bKind[k] == 1 ) { for( const label v : nf[f] ) curved[v] = 1; continue; }
            const vector n = bA[k]/mag(bA[k]);
            for( const label v : nf[f] )
            {
                if( !seen[v] ) { seen[v] = 1; slide[v] = n; }
                else if( (slide[v] & n) < 1 - 1e-8 ) curved[v] = 1;
                if( bKind[k] == 2 ) curved[v] = 1;
            }
        }
        // the border of the flat part among a sliding point's own faces: the edges whose two points stay
        // put (the repair keeps the point on its side of each)
        label nBorder = 0;
        for( label f = nInt; f < label(nf.size()); ++f )
        {
            const label n = nf[f].size();
            for( label i = 0; i < n; ++i )
            {
                const label a = nf[f][i], b = nf[f][(i + 1) % n];
                if( !curved[a] || !curved[b] ) continue;
                vector tng = P[b] - P[a];
                if( mag(tng) < VSMALL ) continue;
                tng /= mag(tng);
                for( const label v : nf[f] )
                {
                    if( curved[v] ) continue;
                    vector d = P[v] - P[a];
                    d -= (d & tng)*tng;
                    d -= (d & slide[v])*slide[v];
                    if( mag(d) < VSMALL ) continue;
                    if( slidePl.border[v].empty() ) ++nBorder;
                    slidePl.border[v].push_back(std::make_pair(P[a], vector(d/mag(d))));
                }
            }
        }
        label nSlide = 0;
        for( size_t v = 0; v < P.size(); ++v )
        {
            if( !seen[v] ) continue;
            if( curved[v] ) { slide[v] = vector::zero; maxMove[v] = 0; }
            else ++nSlide;
        }
        if( rs.moves )
            Info<< "Final repair: " << nSlide << " boundary points on flat patches may slide in their plane, " << nBorder
                << " of them beside the border of their flat part, which they do not cross" << endl;
    }
    if( !rs.moves ) std::fill(maxMove.begin(), maxMove.end(), 0);
    if( rs.rimPatch >= 0 )
        for( label f = nInt; f < label(nf.size()); ++f )
            if( nfPatch[f] == rs.rimPatch ) for( const label v : nf[f] ) maxMove[v] = 0;

    // where cells may be absorbed: wall patches first (2), plain patches
    // such as an inlet or outlet (1), never a constrained patch (0:
    // symmetry, cyclic, wedge, empty, processor), which must keep its shape
    std::vector<char> wallPatch(bnd.size(), 0);
    bool anyWall = true;
    forAll(bnd, pI)
    {
        const word& type = bnd[pI].patchType();
        wallPatch[pI] = type == "wall" ? 2 : type == "patch" ? 1 : 0;
    }

    // ... and never a patch that lies in one plane, whatever its type (a
    // periodic side or an inlet given as a plain patch): absorbing a cell
    // into it leaves a dent, and a periodic side must stay flat to couple
    {
        const label nPatch = bnd.size();
        // Renaming can put the two planar ends of a solid in the same patch.
        // Their normals cancel when tested together. Test each connected
        // piece of a targeted patch, then protect it only if every piece
        // passes the existing plane test. Curved pieces keep repair available.
        std::vector<label> groupPatch(nPatch), boundaryGroup;
        std::iota(groupPatch.begin(), groupPatch.end(), 0);
        for( const label patchI : targetedPatches )
        {
            const label start = bnd[patchI].patchStart(), size = bnd[patchI].patchSize();
            if( size < 2 || !wallPatch[patchI] ) continue;
            const primitivePatch patch(faceList::subList(faces, size, start), mesh.points());
            labelList zone;
            const label nZones = PatchTools::markZones(patch, boolList(patch.nEdges(), false), zone);
            if( nZones < 2 ) continue;
            Info<< "Final repair: testing " << nZones << " connected pieces of targeted wall "
                << bnd[patchI].patchName() << " for planarity" << endl;
            if( boundaryGroup.empty() )
                boundaryGroup.assign(nfPatch.begin() + nInt, nfPatch.end());
            const label firstExtra = groupPatch.size();
            groupPatch.insert(groupPatch.end(), nZones - 1, patchI);
            forAll(zone, i)
                if( zone[i] > 0 )
                    boundaryGroup[start - nInt + i] = firstExtra + zone[i] - 1;
        }
        const label nGroups = groupPatch.size();
        const auto planeGroup = [&](const label f)
        {
            return boundaryGroup.empty() ? nfPatch[f] : boundaryGroup[f - nInt];
        };
        std::vector<vector> sumA(nGroups, vector::zero);
        std::vector<point> sumC(nGroups, point::zero);
        std::vector<scalar> area(nGroups, 0), extent(nGroups, 0), resid(nGroups, 0);
        // (the boundary faces are the last nB)
        for( label f = nInt; f < label(nf.size()); ++f )
        {
            const label pI = planeGroup(f);
            if( pI < 0 || pI >= nGroups ) continue;
            const vector& a = bA[f - nInt];
            const point& c = bC[f - nInt];
            sumA[pI] += a; sumC[pI] += mag(a)*c; area[pI] += mag(a);
        }
        label nFlat = 0;
        for( label pI = 0; pI < nGroups; ++pI )
        {
            // (0.99: room for the stray faces allowed below)
            if( area[pI] < VSMALL || mag(sumA[pI]) < 0.99*area[pI] ) { area[pI] = -1; continue; }
            sumA[pI] /= mag(sumA[pI]); sumC[pI] /= area[pI];
        }
        for( label f = nInt; f < label(nf.size()); ++f )
        {
            const label pI = planeGroup(f);
            if( pI < 0 || pI >= nGroups || area[pI] < 0 ) continue;
            for( const label v : nf[f] )
                extent[pI] = max(extent[pI], mag(P[v] - sumC[pI]));
        }
        // flat: the faces in the plane hold at least 99 % of the patch's
        // area. (It used to take every face: one stray face, a layered
        // wall's face left at the layers' outer edge, and a flat plate was
        // no longer flat, so the repair absorbed cells into it and left
        // pits ahead of its leading edge.)
        for( label f = nInt; f < label(nf.size()); ++f )
        {
            const label pI = planeGroup(f);
            if( pI < 0 || pI >= nGroups || area[pI] < 0 ) continue;
            bool off = false;
            for( const label v : nf[f] )
                if( mag((P[v] - sumC[pI]) & sumA[pI]) > 1e-4*max(extent[pI], VSMALL) ) { off = true; break; }
            if( off ) resid[pI] += mag(bA[f - nInt]);
        }
        std::vector<char> allFlat(nPatch, true);
        for( label g = 0; g < nGroups; ++g )
            if( area[g] <= 0 || resid[g] > 0.01*area[g] )
                allFlat[groupPatch[g]] = false;
        for( label pI = 0; pI < nPatch; ++pI )
            if( allFlat[pI] && wallPatch[pI] )
            {
                wallPatch[pI] = 0;
                ++nFlat;
            }
        if( nFlat ) Info<< "Final repair: " << nFlat << " flat patches keep their shape (no cell is absorbed into them)" << endl;
    }
    std::vector<vector>().swap(bA);
    std::vector<point>().swap(bC);

    const label nCells0 = nCells;
    if( !keepBoundaryFaces ) lastInvalidPlaces().clear();
    repairStats st;
    part_.next("final repair: the repair");
    repairCutMeshLocal(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, &nfPatch, &slidePl,
                  anyWall ? &wallPatch : nullptr);
    // (what comes apart there is repaired as well)
    if( !keepBoundaryFaces && separateBodies("Final repair", P, nf, nfOwn, nfNei, nfBoundary, nCells, &nfPatch, nullptr) )
    {
        st.failCheckMesh = st.badInternal = st.badSkew = st.badOrtho = st.badPyr = st.badWall = st.badAspect = 0;
        st.smallLeft = st.smallTinyLeft = 0;
        st.failAt.clear();
        repairCutMeshLocal(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, &nfPatch, &slidePl,
                      anyWall ? &wallPatch : nullptr);
    }
    // A few cells joined to each other but to nothing else: a pocket in the corner where a gap closes to nothing,
    // left when the cells between it and the flow went. A solver finds no pressure there. (A rotor, the line where
    // the blade roots meet the slit under them: six pockets of 3 to 7 cells, 0.03 mm, in 19 M.) Regions that are a
    // part of the mesh stay. (A part of a larger mesh is in pieces anyway: each is joined to the rest.)
    if( !keepBoundaryFaces && rs.rimPatch < 0 )
    {
        const label nF = nf.size();
        joinedSets sets(nCells);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
            if( !nfBoundary[f] ) sets.join(nfOwn[f], nfNei[f]);
        const rawList<label>& region = sets.roots();
        const rawList<label> size = sets.sizes();
        const label few = min(label(100), label(nCells/10000));
        rawList<label> newId;
        const label n = numberInOrder(newId, nCells, [&](const label c) { return size[region[c]] > few; });
        label nPockets = 0;
        if( n < nCells ) for( label c = 0; c < nCells; ++c ) if( region[c] == c && size[c] <= few ) ++nPockets;
        if( nPockets )
        {
            const label nGone = nCells - n;
            remapCells(nf, nfOwn, nfNei, nfBoundary, nCells, newId, n, &nfPatch);
            st.isolated += nGone;
            Info<< "Final repair: " << nGone << " cells in " << nPockets
                << " pockets that are not joined to the rest of the mesh removed" << endl;
        }
    }
    if( !keepBoundaryFaces ) lastInvalidPlaces() = st.failAt;
    Info<< "Final repair: " << st.merges << " merges of two cells, " << st.groupMerges
        << " of three or more, " << st.chainMerges << " chain merges up a layer stack, "
        << st.splits << " pyramid splits behind a wall face, "
        << st.moves << " point moves, " << st.combined
        << " faces combined with a coplanar neighbour, " << st.absorbed
        << " wall cells absorbed into the wall, " << st.dropped << " tiny inverted cells dropped, "
        << st.isolated << " isolated cells removed (" << st.rounds << " rounds); "
        << st.failCheckMesh << " faces would still fail checkMesh; max skewness " << st.maxSkew
        << ", max non-orthogonality " << st.maxOrtho << ", max aspect ratio " << st.maxAspect << endl;
    if( st.slices )
        Info<< "Final repair: " << st.slices << " cells that wrap round a sharp edge of the surface were cut in two along it" << endl;
    if( st.joins )
        Info<< "Final repair: " << st.joins << " pairs of points a few hundredths of a cell apart were joined" << endl;
    lastFinalFailures() = st.failCheckMesh;
    for( const auto& a : st.absorbedAt )
        Info<< "Final repair: absorbed cell at " << a.first << ", size " << a.second << endl;
    if( !st.columnsAbsorbed.empty() )
    {
        Info<< "Final repair: " << label(st.columnsAbsorbed.size()) << " of the absorbed cells were whole layer columns"
            << " (each leaves a lump of wall as high as the layers)" << endl;
        for( size_t i = 0; i < st.columnsAbsorbed.size(); ++i )
            failedLayerSpots().push_back(layerRetreat{st.columnsAbsorbed[i].first, st.columnsAbsorbed[i].second,
                i < st.columnsAbsorbedFull.size() ? st.columnsAbsorbedFull[i] : scalar(0), 0, 0, 2});
    }

    // the neighbours of each cell while they are no more than two (nbA, nbB; -1: none; nbB -2: more
    // than two), and its number of boundary faces: each face by itself, in parallel. (Which of the two
    // neighbours is nbA goes by which thread comes first.)
    rawList<label> nbA, nbB, nWall;
    auto countNeighbours = [&]()
    {
        fillList(nbA, nCells, label(-1));
        fillList(nbB, nCells, label(-1));
        fillList(nWall, nCells, label(0));
        auto note = [&](const label c, const label n)
        {
            label a = __atomic_load_n(&nbA[c], __ATOMIC_RELAXED);
            if( a == -1 && __atomic_compare_exchange_n(&nbA[c], &a, n, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) return;
            if( a == n ) return;
            label b = __atomic_load_n(&nbB[c], __ATOMIC_RELAXED);
            if( b == -1 && __atomic_compare_exchange_n(&nbB[c], &b, n, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED) ) return;
            if( b != n && b != -2 ) __atomic_store_n(&nbB[c], label(-2), __ATOMIC_RELAXED);
        };
        const label nF = nf.size();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(nF)) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            const label o = nfOwn[f];
            if( o < 0 || o >= nCells ) continue;
            if( nfBoundary[f] ) { __atomic_fetch_add(&nWall[o], 1, __ATOMIC_RELAXED); continue; }
            const label n = nfNei[f];
            if( n < 0 || n >= nCells ) continue;
            note(o, n); note(n, o);
        }
    };
    // the faces of a few cells, in their order
    auto facesOfFew = [&](std::unordered_map<label, std::vector<label>>& facesOf)
    {
        rawList<char> asked;
        fillList(asked, nCells, char(0));
        for( const auto& kv : facesOf ) asked[kv.first] = 1;
        std::vector<label> theirs;
        gatherInOrder<label>(nf.size(), theirs, [&](const label f, std::vector<label>& mine)
        {
            if( asked[nfOwn[f]] || (!nfBoundary[f] && asked[nfNei[f]]) ) mine.push_back(f);
        });
        for( const label f : theirs )
        {
            if( asked[nfOwn[f]] ) facesOf[nfOwn[f]].push_back(f);
            if( !nfBoundary[f] && asked[nfNei[f]] ) facesOf[nfNei[f]].push_back(f);
        }
    };
    if( !keepBoundaryFaces ) countNeighbours();

    // ---- cells with one or two neighbours and no wall face. The directions
    // a least-squares gradient has in such a cell are those to its
    // neighbours' centres, one or two, and it needs three: the same singular
    // matrix as below, without a wall face to divide. (Rotor 37 with the
    // layers thinned to a tenth at the tip rim: one tetrahedron 0.02 mm
    // across in 1.2 million cells, three of its faces on one cell and the
    // fourth on another.) Such a cell is merged into the neighbour it has
    // most faces with, if it is under a tenth of that neighbour and the
    // faces it hands over stand within the angle limit between their new
    // cells.
    label nFewNbMerged = 0, nFewNbLeft = 0;
    if( !keepBoundaryFaces )
    {
        std::vector<label> few;
        gatherInOrder<label>(nCells, few, [&](const label c, std::vector<label>& mine)
        {
            if( !nWall[c] && nbA[c] >= 0 && nbB[c] != -2 ) mine.push_back(c);
        });
        std::unordered_map<label, std::vector<label>> facesOf;
        for( const label c : few )
        {
            facesOf[c]; facesOf[nbA[c]];
            if( nbB[c] >= 0 ) facesOf[nbB[c]];
        }
        if( !few.empty() )
        {
            facesOfFew(facesOf);
            auto geom = [&](const label c, point& centre, scalar& vol)
            {
                const std::vector<label>& fs = facesOf[c];
                point est = point::zero;
                for( const label f : fs ) { vector a; point fc; polyGeometry(nf[f], P, a, fc); est += fc; }
                est /= scalar(max(label(fs.size()), label(1)));
                scalar V = 0; vector sVC = vector::zero;
                for( const label f : fs )
                {
                    vector a; point fc;
                    polyGeometry(nf[f], P, a, fc);
                    const scalar v = (nfOwn[f] == c ? scalar(1) : scalar(-1))*(a & (fc - est));
                    V += v; sVC += v*(0.75*fc + 0.25*est);
                }
                centre = mag(V) > VSMALL ? point(sVC/V) : est;
                vol = V/3.0;
            };
            const scalar cosLimit = std::cos(min(max(rs.maxNonOrtho, scalar(60)), scalar(85))*constant::mathematical::pi/180.0);
            rawList<label> into;
            countList(into, nCells);
            rawList<char> used;
            fillList(used, nCells, char(0));
            for( const label c : few )
            {
                // (the neighbour of its first face, and the other one: how many faces it has with each)
                label a = -1, b = -1, nToA = 0, nToB = 0;
                for( const label f : facesOf[c] )
                {
                    const label n = nfOwn[f] == c ? nfNei[f] : nfOwn[f];
                    if( a < 0 || a == n ) { a = n; ++nToA; }
                    else { b = n; ++nToB; }
                }
                const label to = (b < 0 || nToA >= nToB) ? a : b;
                const label other = b < 0 ? label(-1) : (to == a ? b : a);
                bool ok = !used[c] && !used[to] && (other < 0 || !used[other]);
                point Cc, Ci, Co; scalar Vc = 0, Vi = 0, Vo = 0;
                if( ok ) { geom(c, Cc, Vc); geom(to, Ci, Vi); ok = Vi > 0 && Vc < 0.1*Vi; }
                if( ok && other >= 0 )
                {
                    geom(other, Co, Vo);
                    const vector d = Co - Ci;
                    for( const label f : facesOf[c] )
                    {
                        if( (nfOwn[f] == c ? nfNei[f] : nfOwn[f]) != other ) continue;
                        vector a; point fc;
                        polyGeometry(nf[f], P, a, fc);
                        if( nfOwn[f] != c ) a = -a;             // out of the cell, towards the other neighbour
                        if( (a & d) < cosLimit*mag(a)*mag(d) ) { ok = false; break; }
                    }
                }
                if( !ok ) { ++nFewNbLeft; continue; }
                into[c] = to; used[c] = used[to] = 1;
                if( other >= 0 ) used[other] = 1;
                ++nFewNbMerged;
            }
            if( nFewNbMerged )
            {
                rawList<label> newId;
                const label n = numberInOrder(newId, nCells, [&](const label c) { return into[c] == c; });
                for( const label c : few ) if( into[c] != c ) newId[c] = newId[into[c]];
                remapCells(nf, nfOwn, nfNei, nfBoundary, nCells, newId, n, &nfPatch);
                countNeighbours();
            }
        }
        if( nFewNbMerged || nFewNbLeft )
            Info<< "Final repair: " << nFewNbMerged << " cells with one or two neighbours and no wall face were merged into"
                << " the neighbour they have most faces with (a least-squares gradient is singular in such a cell)"
                << (nFewNbLeft ? "; " : "") << (nFewNbLeft ? Foam::name(nFewNbLeft) : word::null)
                << (nFewNbLeft ? " such cells are left, a merge would not be valid there: use a Gauss gradient scheme on this mesh" : "")
                << endl;
    }

    // ---- cells whose neighbours lie in one plane. A cell all of whose
    // inner faces go to one neighbour, with one wall face (what a pyramid
    // split behind a wall face makes: the pyramid's sides all border the
    // cell it was split from), has two directions to work with: to that
    // neighbour's centre and along the wall face's normal. A least-squares
    // gradient needs three: its 3x3 matrix has rank two there, its
    // determinant is rounding error, and for one such cell in five that
    // error is exactly nothing; OpenFOAM then divides by it and the solver
    // stops with a floating-point exception before its first iteration
    // (propeller, 4 million cells, one such cell of 2e-14 m3: the same cell
    // ran in three meshes and stopped the solver in the fourth; 28 of them
    // on a finer grid, 10 on Rotor 37). checkMesh does not look for it.
    // Such a pyramid is divided into tetrahedra round the line from the
    // centre of its wall face to its apex, one per side: each has the wall,
    // the neighbour and two of the others beside it, and the wall keeps its
    // shape. (Until 2026-12-19 the wall face alone was divided into
    // triangles round its centre, and the matrix was judged with the
    // directions to their centres. OpenFOAM 13 and 14 take the direction to
    // a wall face along its normal, fvPatch::delta, the same for every
    // triangle of a flat face: a blade tip of 900 000 cells had 13 cells
    // divided so, 11 of them still singular in OpenFOAM and one with a
    // determinant of exactly nothing, which stopped the solver at its start.)
    label nFanCells = 0, nFanLeft = 0;
    if( !keepBoundaryFaces )
    {
        // (the cells all of whose inner faces go to one cell, nbA)
        std::unordered_map<label, std::vector<label>> facesOf;
        std::vector<label> few;
        gatherInOrder<label>(nCells, few, [&](const label c, std::vector<label>& mine)
        {
            if( nbA[c] >= 0 && nbB[c] == -1 && nWall[c] >= 1 ) mine.push_back(c);
        });
        for( const label c : few ) { facesOf[c]; facesOf[nbA[c]]; }
        if( !few.empty() )
        {
            facesOfFew(facesOf);
            // (a cell's centre as OpenFOAM takes it: pyramids from an estimate to its faces)
            auto centreOf = [&](const label c) -> point
            {
                const std::vector<label>& fs = facesOf[c];
                point est = point::zero;
                for( const label f : fs ) { vector a; point fc; polyGeometry(nf[f], P, a, fc); est += fc; }
                est /= scalar(max(label(fs.size()), label(1)));
                scalar V = 0; vector sVC = vector::zero;
                for( const label f : fs )
                {
                    vector a; point fc;
                    polyGeometry(nf[f], P, a, fc);
                    const scalar v = (nfOwn[f] == c ? scalar(1) : scalar(-1))*(a & (fc - est));
                    V += v; sVC += v*(0.75*fc + 0.25*est);
                }
                return mag(V) > VSMALL ? point(sVC/V) : est;
            };
            // (the matrix of a least-squares gradient as OpenFOAM builds it: a boundary face counts along its
            // normal. Singular where its determinant is nothing against its size)
            auto singular = [&](const label c, const point& Cc, const point& Cn) -> bool
            {
                symmTensor M(symmTensor::zero);
                for( const label f : facesOf[c] )
                {
                    vector a; point fc;
                    polyGeometry(nf[f], P, a, fc);
                    vector d = Cn - Cc;
                    if( nfBoundary[f] )
                    {
                        const vector n = a/max(mag(a), VSMALL);
                        d = n*(n & (fc - Cc));
                    }
                    M += (mag(a)/max(magSqr(d), VSMALL))*sqr(d);
                }
                const scalar size = tr(M)/3.0;
                return det(M) <= 1e-9*size*size*size;
            };
            for( const label c : few )
            {
                // (a pyramid on the rim of a part of a larger mesh stands on another cell, not on a wall. One was divided,
                // its base in four with it: the part did not fit into the mesh any more, and all was done again on the whole)
                bool onRim = false;
                for( const label f : facesOf[c] ) onRim = onRim || (rs.rimPatch >= 0 && nfBoundary[f] && nfPatch[f] == rs.rimPatch);
                if( onRim ) continue;
                const point Cc = centreOf(c), Cn = centreOf(nbA[c]);
                if( !singular(c, Cc, Cn) ) continue;
                // a pyramid: one boundary face, and sides from its edges to one apex (a side may stand on
                // several edges in a row, where the wall face has a point in the middle of a straight edge)
                const std::vector<label> fs(facesOf[c]);
                label w = -1, apex = -1;
                bool pyramid = nWall[c] == 1;
                for( const label g : fs ) if( nfBoundary[g] ) w = g;
                if( w < 0 || nf[w].size() < 3 || fs.size() < 4 ) pyramid = false;
                std::vector<label> sideOf;                  // by edge of the wall face: the side on it
                if( pyramid )
                {
                    const poly& L = nf[w];
                    const label n = L.size();
                    sideOf.assign(n, -1);
                    for( const label g : fs )
                    {
                        if( g == w || !pyramid ) continue;
                        const poly& S = nf[g];
                        const label m = S.size();
                        label a = -1;
                        for( const label v : S )
                            if( std::find(L.begin(), L.end(), v) == L.end() ) { if( a >= 0 ) pyramid = false; a = v; }
                        if( a < 0 || (apex >= 0 && a != apex) ) { pyramid = false; break; }
                        apex = a;
                        // its edges on the wall face (the other way round there)
                        label nOn = 0;
                        for( label k = 0; k < m; ++k )
                        {
                            const label u = S[k], v = S[(k + 1) % m];
                            if( u == apex || v == apex ) continue;
                            label e = -1;
                            for( label i = 0; i < n; ++i )
                                if( (L[i] == u && L[(i + 1) % n] == v) || (L[i] == v && L[(i + 1) % n] == u) ) e = i;
                            if( e < 0 || sideOf[e] >= 0 ) { pyramid = false; break; }
                            sideOf[e] = g; ++nOn;
                        }
                        if( nOn != m - 2 ) pyramid = false;
                    }
                    for( const label g : sideOf ) if( g < 0 ) pyramid = false;
                }
                // the parts: one per side, the edges of the wall face it stands on
                std::vector<label> first, count;
                point G = point::zero;
                if( pyramid )
                {
                    const poly& L = nf[w];
                    const label n = L.size();
                    label i0 = -1;
                    for( label i = 0; i < n; ++i ) if( sideOf[i] != sideOf[(i + n - 1) % n] ) { i0 = i; break; }
                    if( i0 < 0 ) pyramid = false;
                    for( label k = 0; k < n && pyramid; )
                    {
                        const label i = (i0 + k) % n;
                        label len = 1;
                        while( k + len < n && sideOf[(i + len) % n] == sideOf[i] ) ++len;
                        first.push_back(i); count.push_back(len);
                        k += len;
                    }
                    if( first.size() < 3 ) pyramid = false;
                    for( size_t p = 0; p < first.size() && pyramid; ++p )
                        for( size_t q = p + 1; q < first.size(); ++q )
                            if( sideOf[first[p]] == sideOf[first[q]] ) pyramid = false;
                    // (every part the right way round and not flat)
                    vector a;
                    polyGeometry(L, P, a, G);
                    const scalar whole = pyramid ? scalar((a & (G - P[apex]))/3.0) : scalar(0);   // the wall face looks out of the cell
                    for( size_t p = 0; p < first.size() && pyramid; ++p )
                    {
                        scalar v = 0;
                        for( label k = 0; k < count[p]; ++k )
                        {
                            const point& A = P[L[(first[p] + k) % n]];
                            const point& B = P[L[(first[p] + k + 1) % n]];
                            const scalar vk = (((B - A) ^ (G - A)) & (G - P[apex]))/6.0;
                            if( vk < 0 ) pyramid = false;
                            v += vk;
                        }
                        if( !(whole > 0) || v < 1e-3*whole/scalar(first.size()) ) pyramid = false;
                    }
                }
                if( !pyramid ) { ++nFanLeft; continue; }
                const poly L = nf[w];
                const label n = L.size(), nParts = first.size();
                const label X = P.size();
                P.push_back(G);
                maxMove.push_back(0);
                std::vector<label> part(nParts);
                std::vector<point> partC(nParts);
                const label wallPatch = nfPatch[w];
                for( label p = 0; p < nParts; ++p )
                {
                    part[p] = p == 0 ? c : nCells++;
                    // the wall face of the part (the same patch, the same way round), its side
                    poly q;
                    point sum = G + P[apex];
                    for( label k = 0; k <= count[p]; ++k ) { q.push_back(L[(first[p] + k) % n]); sum += P[q.back()]; }
                    q.push_back(X);
                    partC[p] = sum/scalar(count[p] + 3);
                    if( p == 0 ) nf[w] = q;
                    else
                    {
                        nf.push_back(q);
                        nfOwn.push_back(part[p]); nfNei.push_back(-1); nfBoundary.push_back(1); nfPatch.push_back(wallPatch);
                        const label g = sideOf[first[p]];
                        if( nfOwn[g] == c ) nfOwn[g] = part[p]; else nfNei[g] = part[p];
                        if( nfOwn[g] > nfNei[g] ) { std::swap(nfOwn[g], nfNei[g]); std::reverse(nf[g].begin(), nf[g].end()); }
                    }
                }
                // the faces between the parts: from the wall face's centre and the point between two sides to the apex
                for( label p = 0; p < nParts; ++p )
                {
                    const label pb = (p + nParts - 1) % nParts;
                    const label before = part[pb], after = part[p];
                    const label own = min(before, after), nei = max(before, after);
                    poly q{X, L[first[p]], apex};
                    vector a; point fc;
                    polyGeometry(q, P, a, fc);
                    const vector d = (own == before ? scalar(1) : scalar(-1))*(partC[p] - partC[pb]);
                    if( (a & d) < 0 ) std::reverse(q.begin(), q.end());
                    nf.push_back(q);
                    nfOwn.push_back(own); nfNei.push_back(nei); nfBoundary.push_back(0); nfPatch.push_back(-1);
                }
                ++nFanCells;
            }
        }
        if( nFanCells || nFanLeft )
            Info<< "Final repair: " << nFanCells << " pyramids with one neighbour and one wall face were divided into"
                << " parts round the line from that face's centre to their apex, one per side (a least-squares gradient is"
                << " singular in such a cell otherwise, and a solver that uses one can stop with a floating-point"
                << " exception at its start)"
                << (nFanLeft ? "; " : "") << (nFanLeft ? Foam::name(nFanLeft) : word::null)
                << (nFanLeft ? " cells with one neighbour are not such pyramids and are still singular: use a Gauss gradient scheme on this mesh" : "") << endl;
    }
    if
    (
        st.merges + st.groupMerges + st.chainMerges + st.moves + st.combined
      + st.absorbed + st.dropped + st.isolated + st.splits + st.slices + st.joins + nFanCells + nFewNbMerged == 0
    )
        return false;                       // nothing changed
    // A rejected trial leaves the kept mesh intact. Cell merges use the
    // same point labels throughout repair, including the local submesh path.
    if( keepBoundaryFaces )
    {
        if( st.failCheckMesh || st.dropped || st.absorbed || st.isolated
         || !std::isfinite(st.maxOrtho) || !std::isfinite(st.maxSkew)
         || st.maxOrtho > rs.maxNonOrtho + 1e-7 || st.maxSkew > 4 )
        {
            Info<< "Skewness rescue: residual errors or angle limit exceeded" << endl;
            return false;
        }
        labelList seen(bnd.size(), 0);
        for( size_t i = 0; i < nf.size(); ++i )
        {
            if( !nfBoundary[i] ) continue;
            const label patch = nfPatch[i];
            if( patch < 0 || patch >= bnd.size() || seen[patch] >= bnd[patch].patchSize() ) return false;
            const face& old = faces[bnd[patch].patchStart() + seen[patch]++];
            if( label(nf[i].size()) != old.size()
             || !std::equal(old.begin(), old.end(), nf[i].begin()) ) return false;
        }
        forAll(bnd, i) if( seen[i] != bnd[i].patchSize() ) return false;
        // Every selected point must survive the compaction in writeMesh.
        DynList<label> ids;
        mesh.pointSubsetIndices(ids);
        if( ids.size() )
        {
            std::vector<char> used(P.size(), false);
            for( const poly& f : nf ) for( const label v : f ) used[v] = true;
            forAll(ids, selectionI)
            {
                labelList selection;
                mesh.pointsInSubset(ids[selectionI], selection);
                for( const label v : selection )
                    if( v < 0 || v >= label(used.size()) || !used[v] ) return false;
            }
        }
    }
    if( !keepBoundaryFaces && nCells == nCells0 && label(nf.size()) == faces.size() )
    {
        // only points moved
        pointFieldPMG& outPoints = polyMeshGenModifier(mesh).pointsAccess();
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(outPoints.size())) schedule(static)
        # endif
        for( label p = 0; p < outPoints.size(); ++p ) outPoints[p] = P[p];
        polyMeshGenModifier(mesh).clearAll();
        return true;
    }
    label nNewPoints = 0, nInternal = 0, nBnd = 0;
    part_.next("final repair: writing the mesh");
    if( !writeMesh(mesh, P, nf, nfOwn, nfNei, nfBoundary, nfPatch, nCells, patchNames,
                   nNewPoints, nInternal, nBnd, keepBoundaryFaces) )
        return false;

    if( keepBoundaryFaces ) finalSkew = st.maxSkew;
    return true;
}
