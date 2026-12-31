/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | cfMesh: A library for mesh generation
   \\    /   O peration     |
    \\  /    A nd           | Author: Franjo Juretic (franjo.juretic@c-fields.com)
     \\/     M anipulation  | Copyright (C) Creative Fields, Ltd.
-------------------------------------------------------------------------------
License
    This file is part of cfMesh.

    cfMesh is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    cfMesh is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with cfMesh.  If not, see <http://www.gnu.org/licenses/>.

Description

\*---------------------------------------------------------------------------*/

#include "scopeTimer.H"
#include "threadBudget.H"
#include "parallelLists.H"
#include "polyMeshGenModifier.H"
#include "demandDrivenData.H"
#include "polyMeshGenAddressing.H"

#include <algorithm>
#include <utility>

//#define DEBUG_ZIPUP

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void polyMeshGenModifier::renumberMesh()
{
    scopeTimer timer_("polyMeshGenModifier::renumberMesh");


    Info << "Renumbering the mesh" << endl;

    // The new order of the cells: that of a walk from cell to cell, each time on to the last neighbour put
    // down that has not been visited. Every step depends on the one before, so one thread walks; the others
    // put down beforehand what it reads. Each cell has its neighbours, in the order of its faces and each
    // once, in half a cache line (those past the sixth in a list for each 65536 cells, where there are more
    // than seven), and whether it was visited in one bit: on 13 million cells the walk used to wait for
    // memory three times at every cell.
    labelList newOrder(mesh_.cells().size());
    {
        const cellListPMG& cells = mesh_.cells();
        const labelList& own = mesh_.owner();
        const labelList& nei = mesh_.neighbour();
        const label nCells = cells.size();

        struct neighbours
        {
            label n;
            label at[7];
        };
        rawList<neighbours> nextTo(nCells);
        const label nBlocks = nCells/65536 + 1;
        std::vector<std::vector<label>> furtherOnes(nBlocks);

        # ifdef USE_OMP
        # pragma omp parallel num_threads(listThreads(nCells))
        # endif
        {
            std::vector<label> found;

            # ifdef USE_OMP
            # pragma omp for schedule(dynamic, 1)
            # endif
            for(label block = 0; block < nBlocks; ++block)
            {
                std::vector<label> further;
                const label end = Foam::min(nCells, (block + 1)*65536);
                for(label cellI = block*65536; cellI < end; ++cellI)
                {
                    const cell& c = cells[cellI];
                    found.clear();
                    forAll(c, fI)
                    {
                        label neiCell = own[c[fI]];
                        if( (neiCell == cellI) && (nei[c[fI]] != -1) )
                            neiCell = nei[c[fI]];

                        if
                        (
                            neiCell != cellI
                         && std::find(found.begin(), found.end(), neiCell) == found.end()
                        )
                            found.push_back(neiCell);
                    }
                    neighbours& here = nextTo[cellI];
                    here.n = found.size();
                    const label nHere = here.n > 7 ? 6 : here.n;
                    std::copy(found.begin(), found.begin() + nHere, here.at);
                    if( here.n > 7 )
                    {
                        here.at[6] = further.size();
                        further.insert(further.end(), found.begin() + 6, found.end());
                    }
                }
                furtherOnes[block].swap(further);
            }
        }

        std::vector<unsigned long long> visited(nCells/64 + 1, 0);
        const auto isVisited = [&](const label c) { return (visited[c >> 6] >> (c & 63)) & 1; };
        std::vector<label> nextCell;
        label cellInOrder = 0;
        for(label cellI = 0; cellI < nCells; ++cellI)
        {
            if( isVisited(cellI) )
                continue;
            nextCell.push_back(cellI);
            while( !nextCell.empty() )
            {
                const label currentCell = nextCell.back();
                nextCell.pop_back();
                if( isVisited(currentCell) )
                    continue;
                visited[currentCell >> 6] |= 1ULL << (currentCell & 63);
                newOrder[cellInOrder++] = currentCell;

                const neighbours& here = nextTo[currentCell];
                const label nHere = here.n > 7 ? 6 : here.n;
                for(label i = 0; i < nHere; ++i)
                    if( !isVisited(here.at[i]) )
                        nextCell.push_back(here.at[i]);
                if( here.n > 7 )
                {
                    const label* further = furtherOnes[currentCell/65536].data() + here.at[6];
                    for(label i = 0; i < here.n - 6; ++i)
                        if( !isVisited(further[i]) )
                            nextCell.push_back(further[i]);
                }
            }
        }
    }

    cellListPMG& oldCells = this->cellsAccess();
    const labelList& oldOwner = mesh_.owner();
    const labelList& oldNeighbour = mesh_.neighbour();

    itemsOnThreads<cell> newCells(oldCells.size());

    //- The reverse order list gives the new cell label for every old cell
    rawList<label> reverseOrder(newOrder.size());

    // (the steps below that give each cell or face its own entry run on
    // several threads; the numbering of the internal faces stays serial)
    // A worker needs at least one static cell block. The same team
    // runs the face loops, so avoid repeatedly waking idle workers.
    const int blocks = 1 + (newOrder.size()-1)/4096;
    const int nThreads = Foam::min(threadBudget::requested(), blocks);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label cellI = 0; cellI < newOrder.size(); ++cellI)
    {
        newCells[cellI].transfer(oldCells[newOrder[cellI]]);

        reverseOrder[newOrder[cellI]] = cellI;
    }

    //- Renumber the faces.
    //- Reverse face order gives the new face number for every old face
    rawList<label> reverseFaceOrder;
    fillList(reverseFaceOrder, oldOwner.size(), label(0));

    //- Mark the internal faces with -2 so that they are inserted first
    //- (a count of the cells of each face: the same in any order)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label cellI = 0; cellI < newCells.size(); ++cellI)
    {
        const cell& c = newCells[cellI];

        forAll(c, faceI)
        {
            label& r = reverseFaceOrder[c[faceI]];
            # ifdef USE_OMP
            # pragma omp atomic
            # endif
            --r;
        }
    }

    //- Order internal faces
    // Each cell numbers the internal faces it shares with a cell after it in
    // the new order, by that cell's label: in the loop over the cells below
    // those were the faces still marked -2 at the cell's turn. The same
    // numbers on the threads: each cell counts such faces, the counts summed
    // in cell order give each cell its first number, each cell puts its faces
    // in order, and every face then takes its number. Where a face has a cell
    // that is neither its owner nor its neighbour (or is both), the loop runs
    // as before.
    label nMarkedFaces = 0;
    bool serialOrder = false;
    {
        const label nNewCells = newCells.size();
        rawList<label> firstOf(nNewCells + 1);
        firstOf[0] = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThreads) schedule(static, 4096) reduction(|| : serialOrder)
        # endif
        for(label cellI = 0; cellI < nNewCells; ++cellI)
        {
            const cell& c = newCells[cellI];
            label n = 0;
            forAll(c, faceI)
            {
                if( reverseFaceOrder[c[faceI]] != -2 )
                    continue;
                const label o = reverseOrder[oldOwner[c[faceI]]];
                const label nb = reverseOrder[oldNeighbour[c[faceI]]];
                if( (o != cellI && nb != cellI) || o == nb )
                    serialOrder = true;
                else if( (o == cellI ? nb : o) > cellI )
                    ++n;
            }
            firstOf[cellI + 1] = n;
        }

        runningSums(firstOf, 1, nNewCells);

        // (one count for each internal face: else a face is twice in one cell)
        label nInternal = 0;
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThreads) schedule(static) reduction(+ : nInternal)
        # endif
        for(label faceI = 0; faceI < label(reverseFaceOrder.size()); ++faceI)
            if( reverseFaceOrder[faceI] == -2 )
                ++nInternal;
        if( nInternal != firstOf[nNewCells] )
            serialOrder = true;

        if( !serialOrder )
        {
            nMarkedFaces = firstOf[nNewCells];

            // the faces in their new order
            rawList<label> inOrder(nMarkedFaces);
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nThreads)
            # endif
            {
                // (the neighbour, then the face's place in the cell: the
                // loop took the lowest neighbour, the first place of equal ones)
                std::vector<std::pair<label, label>> next;

                # ifdef USE_OMP
                # pragma omp for schedule(static, 4096)
                # endif
                for(label cellI = 0; cellI < nNewCells; ++cellI)
                {
                    const cell& c = newCells[cellI];
                    next.clear();
                    forAll(c, faceI)
                    {
                        if( reverseFaceOrder[c[faceI]] != -2 )
                            continue;
                        const label o = reverseOrder[oldOwner[c[faceI]]];
                        const label nb = reverseOrder[oldNeighbour[c[faceI]]];
                        const label nei = (o == cellI) ? nb : o;
                        if( nei > cellI )
                            next.push_back(std::make_pair(nei, faceI));
                    }
                    std::sort(next.begin(), next.end());
                    for(size_t i = 0; i < next.size(); ++i)
                        inOrder[firstOf[cellI] + label(i)] = c[next[i].second];
                }
            }
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
            # endif
            for(label k = 0; k < nMarkedFaces; ++k)
                reverseFaceOrder[inOrder[k]] = k;
        }
    }

    if( serialOrder )
    for(label cellI = 0; cellI < newCells.size(); ++cellI)
    {
        //- Note:
        //- Insertion cannot be done in one go as the faces need to be
        //- added into the list in the increasing order of neighbour
        //- cells.  Therefore, all neighbours will be detected first
        //- and then added in the correct order.

        const cell& c = newCells[cellI];

        //- Record the neighbour cell
        DynList<label, 24> neiCells(c.size(), -1);

        label nNeighbours(0);

        forAll(c, faceI)
        {
            if( reverseFaceOrder[c[faceI]] == -2 )
            {
                //- Face is internal and gets reordered
                if( cellI == reverseOrder[oldOwner[c[faceI]]] )
                {
                    neiCells[faceI] = reverseOrder[oldNeighbour[c[faceI]]];
                }
                else if( cellI == reverseOrder[oldNeighbour[c[faceI]]] )
                {
                    neiCells[faceI] = reverseOrder[oldOwner[c[faceI]]];
                }
                else
                {
                    Info << "Screwed up!!!" << endl;
                }

                ++nNeighbours;
            }
        }

        //- Add the faces in the increasing order of neighbours
        for(label i=0;i<nNeighbours;++i)
        {
            //- Find the lowest neighbour which is still valid
            label nextNei = -1;
            label minNei = oldCells.size();

            forAll(neiCells, ncI)
            {
                if( (neiCells[ncI] > -1) && (neiCells[ncI] < minNei) )
                {
                    nextNei = ncI;
                    minNei = neiCells[ncI];
                }
            }

            if( nextNei > -1 )
            {
                //- Face is internal and gets reordered
                reverseFaceOrder[c[nextNei]] = nMarkedFaces;

                //- Stop the neighbour from being used again
                neiCells[nextNei] = -1;

                ++nMarkedFaces;
            }
            else
            {
                FatalErrorIn
                (
                    "void polyMeshGenModifier::renumberedMesh() const"
                )   << "Error in internal face insertion"
                    << abort(FatalError);
            }
        }
    }

    //- Insert the boundary faces into reordering list
    // (in rising order on the threads: each thread's stretch of the faces
    // numbered from the count of those before it)
    {
        const label nAll = reverseFaceOrder.size();
        labelList before(nThreads + 1, 0);
        label nBoundary = 0;
        # ifdef USE_OMP
        # pragma omp parallel num_threads(nThreads)
        # endif
        {
            # ifdef USE_OMP
            const label t = omp_get_thread_num();
            const label nT = omp_get_num_threads();
            # else
            const label t = 0, nT = 1;
            # endif
            const label chunk = nAll/nT + 1;
            const label from = Foam::min(nAll, t*chunk);
            const label to = Foam::min(nAll, from + chunk);
            label n = 0;
            for(label faceI = from; faceI < to; ++faceI)
                if( reverseFaceOrder[faceI] < 0 )
                    ++n;
            before[t + 1] = n;
            # ifdef USE_OMP
            # pragma omp barrier
            # pragma omp single
            # endif
            {
                for(label i = 0; i < nT; ++i)
                    before[i + 1] += before[i];
                nBoundary = before[nT];
            }
            label k = nMarkedFaces + before[t];
            for(label faceI = from; faceI < to; ++faceI)
                if( reverseFaceOrder[faceI] < 0 )
                    reverseFaceOrder[faceI] = k++;
        }
        nMarkedFaces += nBoundary;
    }

    //- Face order gives the old face label for every new face
    rawList<label> faceOrder(reverseFaceOrder.size());

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label faceI = 0; faceI < label(faceOrder.size()); ++faceI)
    {
        faceOrder[reverseFaceOrder[faceI]] = faceI;
    }

    //- Renumber the cells
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label cellI = 0; cellI < newCells.size(); ++cellI)
    {
        cell& c = newCells[cellI];

        forAll(c, fI)
        {
            c[fI] = reverseFaceOrder[c[fI]];
        }
    }

    faceListPMG& oldFaces = this->facesAccess();
    itemsOnThreads<face> newFaces(oldFaces.size());

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label faceI = 0; faceI < newFaces.size(); ++faceI)
    {
        newFaces[faceI].transfer(oldFaces[faceOrder[faceI]]);
    }

    //- Turn the face that need to be turned
    //- Only loop through internal faces
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label faceI = 0; faceI < oldNeighbour.size(); ++faceI)
    {
        const label oldFaceI = faceOrder[faceI];
        if( oldNeighbour[oldFaceI] < 0 )
            continue;

        if
        (
            reverseOrder[oldNeighbour[oldFaceI]]
          < reverseOrder[oldOwner[oldFaceI]]
        )
        {
            newFaces[faceI] = newFaces[faceI].reverseFace();
        }
    }

    //- transfer faces and cells back to the original lists
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label cellI = 0; cellI < newCells.size(); ++cellI)
        oldCells[cellI].transfer(newCells[cellI]);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
    # endif
    for(label faceI = 0; faceI < newFaces.size(); ++faceI)
        oldFaces[faceI].transfer(newFaces[faceI]);

    mesh_.updateFaceSubsets(reverseFaceOrder);
    mesh_.updateCellSubsets(reverseOrder);
    this->clearOut();
    mesh_.clearOut();


    Info << "Finished renumbering the mesh" << endl;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
