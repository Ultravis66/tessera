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
    if( !settings.lookupOrDefault<bool>("finalRepair", true) ) return false;
    scopeTimer timer_("cutCellMesher::finalRepair");
    // (CFMESH_TIMINGS=1 lists the time of each part)
    sectionTimer part_;
    part_.next("final repair: the mesh into lists, settings");
    if( Pstream::parRun() )
        FatalErrorInFunction
            << "the cut-cell repair runs in serial (OpenMP) only" << exit(FatalError);
    repairSettings rs = readRepair(settings);
    // nothing after this needs a closed wall (checkMesh does not fail a
    // multiply connected patch), so absorbing may open it
    rs.keepManifold = settings.lookupOrDefault<bool>("finalRepairKeepWallClosed", false);
    rs.absorbInvalidFraction = settings.lookupOrDefault<scalar>("finalAbsorbFraction", 4.0);
    // experimental (block fans of layers round oblique edges leave the faces
    // between stacked fan cells in pieces): see repairSettings
    rs.uniteFacePieces = settings.lookupOrDefault<bool>("uniteFacePieces", false);
    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const label nInt = mesh.nInternalFaces();
    const PtrList<boundaryPatch>& bnd = mesh.boundaries();

    std::vector<point> P(points.begin(), points.end());
    std::vector<poly> nf(faces.size());
    std::vector<label> nfOwn(faces.size()), nfNei(faces.size(), -1), nfPatch(faces.size(), -1);
    std::vector<char> nfBoundary(faces.size(), 0);
    forAll(faces, f)
    {
        nf[f].assign(faces[f].begin(), faces[f].end());
        nfOwn[f] = own[f];
        if( f < nInt ) nfNei[f] = nei[f];
        else nfBoundary[f] = 1;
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
    rs.keepSharpEdges = settings.lookupOrDefault<bool>("recoverSharpEdges", false) && !layerThickness;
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
    label nCells = mesh.cells().size();

    // interior points may move up to finalMoveFraction x their longest
    // edge (every move is checked, so a long reach is safe)
    const scalar moveFraction = settings.lookupOrDefault<scalar>("finalMoveFraction", 0.3);
    std::vector<scalar> maxMove(P.size(), 0);
    for( label f = 0; f < label(nf.size()); ++f )
    {
        const poly& pf = nf[f];
        for( size_t i = 0; i < pf.size(); ++i )
        {
            const label a = pf[i], b = pf[(i + 1) % pf.size()];
            const scalar l = moveFraction*mag(P[a] - P[b]);
            maxMove[a] = max(maxMove[a], l);
            maxMove[b] = max(maxMove[b], l);
        }
    }
    // boundary points may slide in their plane where every boundary face
    // around them lies in one plane (flat patches: periodic, inlet,
    // outlet...), so the geometry does not change; others stay put
    std::vector<vector> slide(P.size(), vector::zero);
    {
        std::vector<char> curved(P.size(), 0);
        std::vector<char> seen(P.size(), 0);
        for( label f = nInt; f < label(nf.size()); ++f )
        {
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            const scalar m = mag(a);
            if( m < VSMALL ) { for( const label v : nf[f] ) curved[v] = 1; continue; }
            const vector n = a/m;
            for( const label v : nf[f] )
            {
                if( !seen[v] ) { seen[v] = 1; slide[v] = n; }
                else if( (slide[v] & n) < 1 - 1e-8 ) curved[v] = 1;
                // the plane must contain the face itself (no kink inside a face)
                for( const label w : nf[f] ) if( mag((P[w] - c) & n) > 1e-6*std::sqrt(m) ) curved[v] = 1;
            }
        }
        label nSlide = 0;
        for( size_t v = 0; v < P.size(); ++v )
        {
            if( !seen[v] ) continue;
            if( curved[v] ) { slide[v] = vector::zero; maxMove[v] = 0; }
            else ++nSlide;
        }
        Info<< "Final repair: " << nSlide << " boundary points on flat patches may slide in their plane" << endl;
    }
    if( !rs.moves ) std::fill(maxMove.begin(), maxMove.end(), 0);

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
        std::vector<vector> sumA(nPatch, vector::zero);
        std::vector<point> sumC(nPatch, point::zero);
        std::vector<scalar> area(nPatch, 0), extent(nPatch, 0), resid(nPatch, 0);
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const label pI = nfPatch[f];
            if( pI < 0 || pI >= nPatch ) continue;
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            sumA[pI] += a; sumC[pI] += mag(a)*c; area[pI] += mag(a);
        }
        label nFlat = 0;
        for( label pI = 0; pI < nPatch; ++pI )
        {
            // (0.99: room for the stray faces allowed below)
            if( area[pI] < VSMALL || mag(sumA[pI]) < 0.99*area[pI] ) { area[pI] = -1; continue; }
            sumA[pI] /= mag(sumA[pI]); sumC[pI] /= area[pI];
        }
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const label pI = nfPatch[f];
            if( pI < 0 || pI >= nPatch || area[pI] < 0 ) continue;
            for( const label v : nf[f] )
                extent[pI] = max(extent[pI], mag(P[v] - sumC[pI]));
        }
        // flat: the faces in the plane hold at least 99 % of the patch's
        // area. (It used to take every face: one stray face, a layered
        // wall's face left at the layers' outer edge, and a flat plate was
        // no longer flat, so the repair absorbed cells into it and left
        // pits ahead of its leading edge.)
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const label pI = nfPatch[f];
            if( pI < 0 || pI >= nPatch || area[pI] < 0 ) continue;
            bool off = false;
            for( const label v : nf[f] )
                if( mag((P[v] - sumC[pI]) & sumA[pI]) > 1e-4*max(extent[pI], VSMALL) ) { off = true; break; }
            if( off )
            {
                vector a; point c;
                polyGeometry(nf[f], P, a, c);
                resid[pI] += mag(a);
            }
        }
        for( label pI = 0; pI < nPatch; ++pI )
            if( area[pI] > 0 && resid[pI] <= 0.01*area[pI] && wallPatch[pI] )
            { wallPatch[pI] = 0; ++nFlat; }
        if( nFlat ) Info<< "Final repair: " << nFlat << " flat patches keep their shape (no cell is absorbed into them)" << endl;
    }

    const label nCells0 = nCells;
    repairStats st;
    part_.next("final repair: the repair");
    repairCutMeshLocal(P, nf, nfOwn, nfNei, nfBoundary, nCells, maxMove, rs, st, &nfPatch, &slide,
                  anyWall ? &wallPatch : nullptr);
    Info<< "Final repair: " << st.merges << " merges of two cells, " << st.groupMerges
        << " of three or more, " << st.chainMerges << " chain merges up a layer stack, "
        << st.splits << " pyramid splits behind a wall face, "
        << st.moves << " point moves, " << st.combined
        << " faces combined with a coplanar neighbour, " << st.absorbed
        << " wall cells absorbed into the wall, " << st.dropped << " tiny inverted cells dropped, "
        << st.isolated << " isolated cells removed (" << st.rounds << " rounds); "
        << st.failCheckMesh << " faces would still fail checkMesh; max skewness " << st.maxSkew
        << ", max non-orthogonality " << st.maxOrtho << ", max aspect ratio " << st.maxAspect << endl;
    for( const auto& a : st.absorbedAt )
        Info<< "Final repair: absorbed cell at " << a.first << ", size " << a.second << endl;
    if
    (
        st.merges + st.groupMerges + st.chainMerges + st.moves + st.combined
      + st.absorbed + st.dropped + st.isolated + st.splits == 0
    )
        return false;                       // nothing changed
    if( nCells == nCells0 && label(nf.size()) == faces.size() )
    {
        // only points moved
        pointFieldPMG& outPoints = polyMeshGenModifier(mesh).pointsAccess();
        forAll(outPoints, p) outPoints[p] = P[p];
        polyMeshGenModifier(mesh).clearAll();
        return true;
    }
    label nNewPoints = 0, nInternal = 0, nBnd = 0;
    part_.next("final repair: writing the mesh");
    writeMesh(mesh, P, nf, nfOwn, nfNei, nfBoundary, nfPatch, nCells, patchNames,
              nNewPoints, nInternal, nBnd);
    return true;
}
