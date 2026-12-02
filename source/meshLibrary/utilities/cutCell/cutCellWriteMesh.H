/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    Writes the faces and cells the cut made into the polyMeshGen (writeMesh).

    Included by cutCellMesher.C at namespace scope.
\*---------------------------------------------------------------------------*/

//- replace the mesh by the given faces/cells (internal faces ordered by
//- owner then neighbour, boundary faces by patch); unused points are removed.
//- With the same number of patches the patch types are kept.
// Resolve face-set members while labels still refer to the original points.
// A face set carries no winding. OpenFOAM's face comparison accepts either
// cyclic orientation but checks the actual edge loop. An absent or ambiguous
// match rejects the trial before any mesh data or selection is changed.
using savedFaceSets = std::vector<std::pair<word, labelList>>;

bool remapFaceSelections
(
    const polyMeshGen& mesh, const std::vector<poly>& faces,
    const std::vector<char>& boundary, const std::vector<label>& writeOrder,
    savedFaceSets& sets
)
{
    DynList<label> ids;
    mesh.faceSubsetIndices(ids);
    if( !ids.size() ) return true;

    const faceListPMG& originals = mesh.faces();
    const label nInternal = mesh.nInternalFaces();
    std::unordered_map<label, label> mapped;
    std::unordered_map<label, std::vector<label>> byVertex;
    forAll(ids, i)
    {
        sets.emplace_back(mesh.faceSubsetName(ids[i]), labelList());
        labelList& members = sets.back().second;
        mesh.facesInSubset(ids[i], members);
        for( const label f : members )
        {
            if( f < 0 || f >= originals.size() || originals[f].size() < 3 ) return false;
            if( mapped.emplace(f, -1).second )
                byVertex[*std::min_element(originals[f].begin(), originals[f].end())].push_back(f);
        }
    }
    if( mapped.empty() ) return true;
    for( label row = 0; row < label(writeOrder.size()); ++row )
    {
        const label i = writeOrder[row];
        const poly& vertices = faces[i];
        if( vertices.size() < 3 ) return false;
        const auto bucket = byVertex.find(*std::min_element(vertices.begin(), vertices.end()));
        if( bucket == byVertex.end() ) continue;
        face candidate(vertices.size());
        std::copy(vertices.begin(), vertices.end(), candidate.begin());
        bool claimed = false;
        for( const label f : bucket->second )
        {
            if( (f >= nInternal) != bool(boundary[i]) || !face::compare(originals[f], candidate) ) continue;
            if( claimed || mapped[f] != -1 ) return false;
            mapped[f] = row;
            claimed = true;
        }
    }
    for( auto& selection : sets )
        for( label& f : selection.second )
        {
            f = mapped.at(f);
            if( f < 0 ) return false;
        }
    return true;
}

bool writeMesh
(
    polyMeshGen& mesh,
    const std::vector<point>& P,
    const std::vector<poly>& nf, const std::vector<label>& nfOwn,
    const std::vector<label>& nfNei, const std::vector<char>& nfBoundary,
    const std::vector<label>& nfPatch, const label nNewCells,
    const wordList& patchNames,
    label& nNewPoints, label& nInternal, label& nBnd, const bool keepSelections = false
)
{
    std::vector<label> orderF(nf.size());
    std::iota(orderF.begin(), orderF.end(), 0);
    std::stable_sort(orderF.begin(), orderF.end(), [&](label x, label y)
    {
        if( nfBoundary[x] != nfBoundary[y] ) return nfBoundary[x] < nfBoundary[y];
        if( nfBoundary[x] ) return nfPatch[x] < nfPatch[y];
        if( nfOwn[x] != nfOwn[y] ) return nfOwn[x] < nfOwn[y];
        return nfNei[x] < nfNei[y];
    });

    savedFaceSets faceSets;
    if( keepSelections && !remapFaceSelections(mesh, nf, nfBoundary, orderF, faceSets) )
    {
        Info<< "Skewness rescue: a selected face would lose its identity" << endl;
        return false;
    }

    // compact points
    std::vector<label> newPoint(P.size(), -1);
    nNewPoints = 0;
    for( const label fI : orderF ) for( const label v : nf[fI] ) if( newPoint[v] < 0 ) newPoint[v] = nNewPoints++;

    // subsets refer to the old points, faces and cells: they do not survive
    // the rebuild (replaceBoundary would remap them with stale labels)
    {
        DynList<label> ids;
        mesh.faceSubsetIndices(ids);
        forAll(ids, i) mesh.removeFaceSubset(ids[i]);
        ids.clear();
        mesh.cellSubsetIndices(ids);
        forAll(ids, i) mesh.removeCellSubset(ids[i]);
        if( keepSelections )
            mesh.updatePointSubsets(newPoint);
        else
        {
            ids.clear();
            mesh.pointSubsetIndices(ids);
            forAll(ids, i) mesh.removePointSubset(ids[i]);
        }
    }

    polyMeshGenModifier meshModifier(mesh);
    pointFieldPMG& outPoints = meshModifier.pointsAccess();
    outPoints.setSize(nNewPoints);
    for( size_t v = 0; v < P.size(); ++v ) if( newPoint[v] >= 0 ) outPoints[newPoint[v]] = P[v];

    nInternal = 0;
    for( const label fI : orderF ) if( !nfBoundary[fI] ) ++nInternal;
    nBnd = orderF.size() - nInternal;

    faceListPMG& outFaces = meshModifier.facesAccess();
    outFaces.setSize(nInternal);
    std::vector<std::vector<label>> cellFaces(nNewCells);
    for( label k = 0; k < nInternal; ++k )
    {
        const label fI = orderF[k];
        face f(nf[fI].size());
        forAll(f, i) f[i] = newPoint[nf[fI][i]];
        outFaces[k] = f;
        cellFaces[nfOwn[fI]].push_back(k);
        cellFaces[nfNei[fI]].push_back(k);
    }
    cellListPMG& outCells = meshModifier.cellsAccess();
    outCells.setSize(nNewCells);
    for( label c = 0; c < nNewCells; ++c )
    {
        outCells[c].setSize(cellFaces[c].size());
        forAll(outCells[c], i) outCells[c][i] = cellFaces[c][i];
    }

    // the cached addressing (owner/neighbour, number of internal faces)
    // belongs to the old mesh: recompute it from the new faces and cells
    meshModifier.clearAll();

    // consistency of the rebuilt topology (cheap; refuse rather than crash)
    {
        std::vector<label> uses(nInternal, 0);
        label nEmpty = 0, nBadFace = 0;
        for( label c = 0; c < nNewCells; ++c )
        {
            if( cellFaces[c].empty() ) ++nEmpty;
            for( const label f : cellFaces[c] ) ++uses[f];
        }
        label nBadUse = 0;
        for( label f = 0; f < nInternal; ++f )
        {
            if( uses[f] != 2 ) ++nBadUse;
            const face& ff = outFaces[f];
            if( ff.size() < 3 ) ++nBadFace;
            forAll(ff, i) if( ff[i] < 0 || ff[i] >= nNewPoints ) { ++nBadFace; break; }
        }
        if( nEmpty || nBadUse || nBadFace || mesh.nInternalFaces() != nInternal )
            Info<< "Cut cells: topology check: " << nEmpty << " cells without internal faces, "
                << nBadUse << " internal faces not used twice, " << nBadFace << " bad faces; "
                << "mesh reports " << mesh.nInternalFaces() << " internal faces (built "
                << nInternal << ")" << endl;
    }

    VRWGraph bFaces;
    labelLongList bOwner, bPatch;
    for( label k = 0; k < nBnd; ++k )
    {
        const label fI = orderF[nInternal + k];
        labelLongList row;
        for( const label v : nf[fI] ) row.append(newPoint[v]);
        bFaces.appendList(row);
        bOwner.append(nfOwn[fI]);
        bPatch.append(max(nfPatch[fI], label(0)));
    }
    meshModifier.replaceBoundary(patchNames, bFaces, bOwner, bPatch);
    meshModifier.clearAll();
    for( const auto& selection : faceSets )
    {
        const label id = mesh.addFaceSubset(selection.first);
        for( const label f : selection.second ) mesh.addFaceToSubset(id, f);
    }
    return true;
}
