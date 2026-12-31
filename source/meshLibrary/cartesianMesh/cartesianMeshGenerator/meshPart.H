/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/
/*---------------------------------------------------------------------------*\
    meshPart
    The surroundings of a few cells as a mesh of their own, to try a change of
    these cells there: replacing cells rebuilds the lists of the mesh it works
    on, and in the whole mesh every trial cost 1.5 s at 15 million cells.

    In the part are the cells with a point of the given ones (two walls can
    stand back to back, joined by their points alone) and three rings of face
    neighbours. The given cells, their neighbours and the neighbours of those
    then have all their faces, and points, faces and cells keep the order they
    have in the mesh, also within each cell: every sum over them is the same
    to the last digit. What was cut out has its open faces in a last patch.
\*---------------------------------------------------------------------------*/
#ifndef meshPart_H
#define meshPart_H

#include "polyMeshGen.H"
#include "parallelLists.H"

namespace Foam
{

class meshPart
{
    std::vector<label> pointOf_, faceOf_, cellOf_;
    std::unique_ptr<polyMeshGen> mesh_;

    //- the marked items, in their order
    static void marked(const std::vector<char>& mark, std::vector<label>& items)
    {
        items.clear();
        gatherInOrder<label>(mark.size(), items, [&](const label i, std::vector<label>& mine) { if( mark[i] ) mine.push_back(i); });
    }

    static label placeOf(const std::vector<label>& items, const label item)
    {
        return std::lower_bound(items.begin(), items.end(), item) - items.begin();
    }

public:

    //- (the addressing of the whole mesh must not change while this is made)
    meshPart(const polyMeshGen& whole, const std::vector<label>& around)
    {
        const faceListPMG& faces = whole.faces();
        const cellListPMG& cells = whole.cells();
        const pointFieldPMG& points = whole.points();
        const labelList& owner = whole.owner();
        const labelList& neighbour = whole.neighbour();
        const label nInternal = whole.nInternalFaces();

        std::vector<char> pointMark, faceMark, cellMark;
        fillList(pointMark, points.size(), char(0));
        fillList(faceMark, faces.size(), char(0));
        fillList(cellMark, cells.size(), char(0));

        for( const label c : around )
            forAll(cells[c], i) forAll(faces[cells[c][i]], j) pointMark[faces[cells[c][i]][j]] = 1;
        const auto touches = [&](const label faceI)
        {
            forAll(faces[faceI], j) if( pointMark[faces[faceI][j]] ) return true;
            return false;
        };

        // The cells at a point hang together by faces at it, or end at boundary faces at it
        std::vector<label> met;
        const auto meet = [&](const label c) { if( c >= 0 && !cellMark[c] ) { cellMark[c] = 1; met.push_back(c); } };
        for( const label c : around ) meet(c);
        std::vector<label> beside;
        gatherInOrder<label>(faces.size() - nInternal, beside, [&](const label i, std::vector<label>& mine)
        {
            if( touches(nInternal + i) ) mine.push_back(owner[nInternal + i]);
        });
        for( const label c : beside ) meet(c);
        for( size_t k = 0; k < met.size(); ++k )
        {
            const cell& c = cells[met[k]];
            forAll(c, i) if( touches(c[i]) ) { meet(owner[c[i]]); meet(neighbour[c[i]]); }
        }

        // Rings of face neighbours: the cells above can lack faces, so the rings are counted from the given ones
        std::vector<label> ring(around), next;
        std::vector<char> inRing;
        fillList(inRing, cells.size(), char(0));
        for( const label c : ring ) inRing[c] = 1;
        for( label r = 0; r < 3; ++r )
        {
            next.clear();
            for( const label x : ring )
            {
                const cell& c = cells[x];
                forAll(c, i)
                    for( const label y : {owner[c[i]], neighbour[c[i]]} )
                        if( y >= 0 && !inRing[y] ) { inRing[y] = 1; next.push_back(y); meet(y); }
            }
            ring.swap(next);
        }

        for( const label x : met ) forAll(cells[x], i) faceMark[cells[x][i]] = 1;
        marked(cellMark, cellOf_);
        std::vector<label> touched, cut;
        marked(faceMark, touched);
        fillList(pointMark, points.size(), char(0));
        for( const label f : touched )
        {
            forAll(faces[f], j) pointMark[faces[f][j]] = 1;
            const bool whole2 = f >= nInternal || (cellMark[owner[f]] && cellMark[neighbour[f]]);
            (whole2 ? faceOf_ : cut).push_back(f);
        }
        marked(pointMark, pointOf_);
        const label nWhole = faceOf_.size();
        faceOf_.insert(faceOf_.end(), cut.begin(), cut.end());

        const label nPoints = pointOf_.size(), nFaces = faceOf_.size(), nCells = cellOf_.size();
        pointField somePoints(nPoints);
        faceList someFaces(nFaces);
        cellList someCells(nCells);
        # ifdef USE_OMP
        # pragma omp parallel num_threads(listThreads(nFaces))
        # endif
        {
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label i = 0; i < nPoints; ++i ) somePoints[i] = points[pointOf_[i]];
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label i = 0; i < nFaces; ++i )
            {
                const label f = faceOf_[i];
                // (a cut face looks out of the cell that is here)
                face g = i >= nWhole && !cellMark[owner[f]] ? faces[f].reverseFace() : face(faces[f]);
                forAll(g, j) g[j] = placeOf(pointOf_, g[j]);
                someFaces[i].transfer(g);
            }
            # ifdef USE_OMP
            # pragma omp for schedule(static)
            # endif
            for( label i = 0; i < nCells; ++i )
            {
                cell c(cells[cellOf_[i]]);
                forAll(c, j)
                {
                    const auto here = std::lower_bound(faceOf_.begin(), faceOf_.begin() + nWhole, c[j]);
                    c[j] = here != faceOf_.begin() + nWhole && *here == c[j]
                      ? label(here - faceOf_.begin()) : nWhole + placeOf(cut, c[j]);
                }
                someCells[i].transfer(c);
            }
        }

        const label nPatches = whole.boundaries().size();
        wordList names(nPatches + 1);
        labelList start(nPatches + 1), size(nPatches + 1);
        const auto firstFrom = [&](const label f) { return label(std::lower_bound(faceOf_.begin(), faceOf_.begin() + nWhole, f) - faceOf_.begin()); };
        for( label p = 0; p < nPatches; ++p )
        {
            const boundaryPatch& patch = whole.boundaries()[p];
            names[p] = patch.patchName();
            start[p] = firstFrom(patch.patchStart());
            size[p] = firstFrom(patch.patchStart() + patch.patchSize()) - start[p];
        }
        names[nPatches] = "cutOut";
        start[nPatches] = nWhole;
        size[nPatches] = cut.size();
        mesh_.reset(new polyMeshGen(whole.returnTime(), somePoints, someFaces, someCells, names, start, size));
    }

    polyMeshGen& mesh() { return *mesh_; }

    //- the labels here of cells and faces that are in the part
    label cellHere(const label c) const { return placeOf(cellOf_, c); }
    label faceHere(const label f) const
    {
        // (the cut faces come after the others, in their own order: none of them is asked for)
        const size_t nWhole = mesh_->boundaries()[mesh_->boundaries().size() - 1].patchStart();
        return std::lower_bound(faceOf_.begin(), faceOf_.begin() + nWhole, f) - faceOf_.begin();
    }

    //- the labels in the whole mesh
    label pointOf(const label p) const { return pointOf_[p]; }
    label faceOf(const label f) const { return faceOf_[f]; }
    label cellOf(const label c) const { return cellOf_[c]; }
};

} // End namespace Foam

#endif
