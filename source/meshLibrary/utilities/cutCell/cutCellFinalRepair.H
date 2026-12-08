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
    const labelList& targetedPatches, const wallDistanceTest& withinDistance
)
{
    scalar unusedSkew = 0;
    return finalRepairImpl(mesh, settings, layerThickness, targetedPatches, false, unusedSkew, withinDistance);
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
    const wallDistanceTest& withinDistance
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
    if( rs.maxWallRepairDistance > 0 )
        Info<< "Final repair: replacement wall distance limit " << rs.maxWallRepairDistance
            << " m" << (withinDistance ? "" : " (no source mapping: wall removals disabled)") << endl;
    rs.keepBoundaryFaces = keepBoundaryFaces;
    if( keepBoundaryFaces )
    {
        rs.moves = false;
        rs.absorbFraction = 0;
        rs.dropFraction = 0;
    }
    // nothing after this needs a closed wall (checkMesh does not fail a
    // multiply connected patch), so absorbing may open it
    rs.keepManifold = settings.lookupOrDefault<bool>("finalRepairKeepWallClosed", false);
    rs.absorbInvalidFraction = keepBoundaryFaces ? 0 : settings.lookupOrDefault<scalar>("finalAbsorbFraction", 4.0);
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
        if( rs.moves )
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
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const label pI = planeGroup(f);
            if( pI < 0 || pI >= nGroups ) continue;
            vector a; point c;
            polyGeometry(nf[f], P, a, c);
            sumA[pI] += a; sumC[pI] += mag(a)*c; area[pI] += mag(a);
        }
        label nFlat = 0;
        for( label pI = 0; pI < nGroups; ++pI )
        {
            // (0.99: room for the stray faces allowed below)
            if( area[pI] < VSMALL || mag(sumA[pI]) < 0.99*area[pI] ) { area[pI] = -1; continue; }
            sumA[pI] /= mag(sumA[pI]); sumC[pI] /= area[pI];
        }
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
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
        for( label f = 0; f < label(nf.size()); ++f )
        {
            if( !nfBoundary[f] ) continue;
            const label pI = planeGroup(f);
            if( pI < 0 || pI >= nGroups || area[pI] < 0 ) continue;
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
    if( !st.columnsAbsorbed.empty() )
    {
        Info<< "Final repair: " << label(st.columnsAbsorbed.size()) << " of the absorbed cells were whole layer columns"
            << " (each leaves a lump of wall as high as the layers)" << endl;
        for( size_t i = 0; i < st.columnsAbsorbed.size(); ++i )
            failedLayerSpots().push_back(layerRetreat{st.columnsAbsorbed[i].first, st.columnsAbsorbed[i].second,
                i < st.columnsAbsorbedFull.size() ? st.columnsAbsorbedFull[i] : scalar(0), 0, 0, 2});
    }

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
        std::vector<label> nbA(nCells, -1), nbB(nCells, -1), nToA(nCells, 0), nToB(nCells, 0);
        std::vector<char> more(nCells, 0);          // a third neighbour, or a boundary face
        auto note = [&](const label c, const label n)
        {
            if( more[c] ) return;
            if( nbA[c] < 0 || nbA[c] == n ) { nbA[c] = n; ++nToA[c]; }
            else if( nbB[c] < 0 || nbB[c] == n ) { nbB[c] = n; ++nToB[c]; }
            else more[c] = 1;
        };
        for( size_t f = 0; f < nf.size(); ++f )
        {
            const label o = nfOwn[f];
            if( o < 0 || o >= nCells ) continue;
            if( nfBoundary[f] ) { more[o] = 1; continue; }
            const label n = nfNei[f];
            if( n < 0 || n >= nCells ) continue;
            note(o, n); note(n, o);
        }
        std::vector<label> few;
        std::unordered_map<label, std::vector<label>> facesOf;
        for( label c = 0; c < nCells; ++c )
            if( !more[c] && nbA[c] >= 0 )
            {
                few.push_back(c); facesOf[c]; facesOf[nbA[c]];
                if( nbB[c] >= 0 ) facesOf[nbB[c]];
            }
        if( !few.empty() )
        {
            for( size_t f = 0; f < nf.size(); ++f )
            {
                auto it = facesOf.find(nfOwn[f]);
                if( it != facesOf.end() ) it->second.push_back(label(f));
                if( nfBoundary[f] ) continue;
                it = facesOf.find(nfNei[f]);
                if( it != facesOf.end() ) it->second.push_back(label(f));
            }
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
            std::vector<label> into(nCells);
            for( label c = 0; c < nCells; ++c ) into[c] = c;
            std::vector<char> used(nCells, 0);
            for( const label c : few )
            {
                const label to = (nbB[c] < 0 || nToA[c] >= nToB[c]) ? nbA[c] : nbB[c];
                const label other = nbB[c] < 0 ? label(-1) : (to == nbA[c] ? nbB[c] : nbA[c]);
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
                std::vector<label> newId(nCells, -1);
                label n = 0;
                for( label c = 0; c < nCells; ++c ) if( into[c] == c ) newId[c] = n++;
                for( label c = 0; c < nCells; ++c ) if( into[c] != c ) newId[c] = newId[into[c]];
                remapCells(nf, nfOwn, nfNei, nfBoundary, nCells, newId, n, &nfPatch);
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
    // neighbour's centre and to the wall face's centre. A least-squares
    // gradient needs three: its 3x3 matrix has rank two there, its
    // determinant is rounding error, and for one such cell in five that
    // error is exactly nothing; OpenFOAM then divides by it and the solver
    // stops with a floating-point exception before its first iteration
    // (propeller, 4 million cells, one such cell of 2e-14 m3: the same cell
    // ran in three meshes and stopped the solver in the fourth; 28 of them
    // on a finer grid, 10 on Rotor 37). checkMesh does not look for it. The
    // wall face of such a cell is divided into triangles round its centre:
    // their centres give the missing directions (smallest over largest
    // eigenvalue of the matrix 3e-17 before, 0.015 after), the cell and the
    // wall keep their shape.
    label nFanCells = 0, nFanLeft = 0;
    if( !keepBoundaryFaces )
    {
        // per cell: its neighbour where all its inner faces go to one cell
        // (-1: none seen, -2: several), and its number of boundary faces
        std::vector<label> oneNb(nCells, -1), nWall(nCells, 0);
        for( size_t f = 0; f < nf.size(); ++f )
        {
            const label o = nfOwn[f];
            if( o < 0 || o >= nCells ) continue;
            if( nfBoundary[f] ) { ++nWall[o]; continue; }
            const label n = nfNei[f];
            if( n < 0 || n >= nCells ) continue;
            oneNb[o] = oneNb[o] == -1 ? n : (oneNb[o] == n ? n : label(-2));
            oneNb[n] = oneNb[n] == -1 ? o : (oneNb[n] == o ? o : label(-2));
        }
        std::unordered_map<label, std::vector<label>> facesOf;
        std::vector<label> few;
        for( label c = 0; c < nCells; ++c )
            if( oneNb[c] >= 0 && nWall[c] >= 1 ) { few.push_back(c); facesOf[c]; facesOf[oneNb[c]]; }
        if( !few.empty() )
        {
            for( size_t f = 0; f < nf.size(); ++f )
            {
                auto it = facesOf.find(nfOwn[f]);
                if( it != facesOf.end() ) it->second.push_back(label(f));
                if( nfBoundary[f] ) continue;
                it = facesOf.find(nfNei[f]);
                if( it != facesOf.end() ) it->second.push_back(label(f));
            }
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
            // (the matrix of a least-squares gradient: singular where its determinant is nothing against its size)
            auto singular = [&](const label c, const point& Cc, const point& Cn) -> bool
            {
                symmTensor M(symmTensor::zero);
                for( const label f : facesOf[c] )
                {
                    vector a; point fc;
                    polyGeometry(nf[f], P, a, fc);
                    const vector d = nfBoundary[f] ? vector(fc - Cc) : vector(Cn - Cc);
                    M += (mag(a)/max(magSqr(d), VSMALL))*sqr(d);
                }
                const scalar size = tr(M)/3.0;
                return det(M) <= 1e-9*size*size*size;
            };
            for( const label c : few )
            {
                const point Cc = centreOf(c), Cn = centreOf(oneNb[c]);
                if( !singular(c, Cc, Cn) ) continue;
                // its largest boundary face, divided round its centre (the same patch, the same way round)
                label f = -1; scalar largest = 0; point G = point::zero;
                for( const label g : facesOf[c] )
                {
                    if( !nfBoundary[g] ) continue;
                    vector a; point fc;
                    polyGeometry(nf[g], P, a, fc);
                    if( mag(a) > largest ) { largest = mag(a); f = g; G = fc; }
                }
                if( f < 0 || nf[f].size() < 3 ) { ++nFanLeft; continue; }
                const poly L = nf[f];
                const label X = P.size();
                P.push_back(G);
                maxMove.push_back(0);
                nf[f] = poly{L[0], L[1], X};
                for( size_t i = 1; i < L.size(); ++i )
                {
                    nf.push_back(poly{L[i], L[(i + 1) % L.size()], X});
                    nfOwn.push_back(c); nfNei.push_back(-1); nfBoundary.push_back(1); nfPatch.push_back(nfPatch[f]);
                    facesOf[c].push_back(label(nf.size() - 1));
                }
                ++nFanCells;
                if( singular(c, Cc, Cn) ) ++nFanLeft;
            }
        }
        if( nFanCells || nFanLeft )
            Info<< "Final repair: " << nFanCells << " cells with one neighbour and one wall face had that face divided"
                << " into triangles round its centre (a least-squares gradient is singular in such a cell otherwise, and a"
                << " solver that uses one can stop with a floating-point exception at its start)"
                << (nFanLeft ? "; " : "") << (nFanLeft ? Foam::name(nFanLeft) : word::null)
                << (nFanLeft ? " such cells are still singular: use a Gauss gradient scheme on this mesh" : "") << endl;
    }
    if
    (
        st.merges + st.groupMerges + st.chainMerges + st.moves + st.combined
      + st.absorbed + st.dropped + st.isolated + st.splits + nFanCells + nFewNbMerged == 0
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
        forAll(outPoints, p) outPoints[p] = P[p];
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
