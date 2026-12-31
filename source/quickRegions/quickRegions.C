/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
// checkMesh counts the regions of a mesh: OpenFOAM hands the lowest face number on from cell to cell until nothing changes.
// Where cells are numbered for the solver nearly all of them change in every round of that. On a propeller of 15 million cells
// it took seven of the eight minutes of the check. Here the cells on both sides of a face are joined, and each region gets the
// same number, that of its lowest face, in a second or two.
//
// This is one function of OpenFOAM's libmeshTools under its own name. tests/tools/run_mesher.sh puts the library before
// OpenFOAM's for checkMesh alone (LD_PRELOAD); nothing in the OpenFOAM installation is changed, and without the library
// checkMesh does the same more slowly. For checks on one processor only.

#include "regionSplit.H"
#include "cyclicPolyPatch.H"
#include "globalIndex.H"
#include "polyMesh.H"

#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

// (what checkMesh starts itself, a compiler for code in a dictionary, does without this library)
__attribute__((constructor)) static void forThisProgramOnly()
{
    const char* all = std::getenv("LD_PRELOAD");
    const char* others = all ? std::strchr(all, ':') : nullptr;
    if( others ) setenv("LD_PRELOAD", std::string(others + 1).c_str(), 1);
    else unsetenv("LD_PRELOAD");
}


void Foam::regionSplit::calcNonCompactRegionSplit
(
    const globalIndex& globalFaces,
    const boolList& blockedFace,
    const List<labelPair>& explicitConnections,
    labelList& cellRegion
) const
{
    if( Pstream::parRun() )
        FatalErrorIn("regionSplit::calcNonCompactRegionSplit(..)") << "libtesseraQuickRegions is for one processor" << exit(FatalError);

    const labelList& owner = mesh().faceOwner();
    const labelList& neighbour = mesh().faceNeighbour();
    const label nCells = mesh().nCells(), nFaces = mesh().nFaces();
    const auto open = [&](const label f) { return blockedFace.empty() || !blockedFace[f]; };

    std::vector<label> up(nCells);
    for( label c = 0; c < nCells; ++c ) up[c] = c;
    const auto root = [&](label c)
    {
        while( up[c] != c ) c = up[c] = up[up[c]];
        return c;
    };
    const auto join = [&](const label a, const label b)
    {
        const label i = root(a), j = root(b);
        if( i < j ) up[j] = i;
        else up[i] = j;
    };
    forAll(neighbour, f) if( open(f) ) join(owner[f], neighbour[f]);
    # if CFMESH_OF_VERSION >= 14
    const polyBoundaryMesh& patches = mesh().boundary();
    # else
    const polyBoundaryMesh& patches = mesh().boundaryMesh();
    # endif
    forAll(patches, patchI)
    {
        if( !isA<cyclicPolyPatch>(patches[patchI]) ) continue;
        const label here = patches[patchI].start();
        const label there = refCast<const cyclicPolyPatch>(patches[patchI]).nbrPatch().start();
        forAll(patches[patchI], i) if( open(here + i) && open(there + i) ) join(owner[here + i], owner[there + i]);
    }
    forAll(explicitConnections, i)
    {
        const label f = explicitConnections[i].first(), g = explicitConnections[i].second();
        if( open(f) && open(g) ) join(owner[f], owner[g]);
    }

    std::vector<label> lowest(nCells, -1);
    for( label f = 0; f < nFaces; ++f )
    {
        if( !open(f) ) continue;
        label& l = lowest[root(owner[f])];
        if( l < 0 ) l = f;
    }
    cellRegion.setSize(nCells);
    forAll(cellRegion, c)
    {
        const label f = lowest[root(c)];
        // (all faces of this cell are blocked: the number of one of them)
        cellRegion[c] = globalFaces.toGlobal(f < 0 ? mesh().cells()[c][0] : f);
    }
}
