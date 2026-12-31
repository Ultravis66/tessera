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

\*---------------------------------------------------------------------------*/

#include "VRWGraphSMPModifier.H"
#include "parallelLists.H"

# ifdef USE_OMP
#include <omp.h>
# endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

template<class ListType>
void VRWGraphSMPModifier::setSizeAndRowSize(const ListType& s)
{
    graph_.rows_.setSize(s.size());

    # ifdef USE_OMP
    label nThreads = omp_get_max_threads();
    if( s.size() < 1000 )
        nThreads = 1;
    # else
    const label nThreads(1);
    # endif

    label nEntries(0);
    DynList<label> procEntries;
    procEntries.setSize(nThreads);

    # ifdef USE_OMP
    # pragma omp parallel num_threads(nThreads)
    # endif
    {
        # ifdef USE_OMP
        label& nLocalEntries = procEntries[omp_get_thread_num()];
        # else
        label& nLocalEntries = procEntries[0];
        # endif
        nLocalEntries = 0;

        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        forAll(s, i)
            nLocalEntries += s[i];

        # ifdef USE_OMP
        # pragma omp critical
        # endif
        nEntries += nLocalEntries;

        # ifdef USE_OMP
        # pragma omp barrier

        # pragma omp master
        # endif
        {
            graph_.data_.setSize(nEntries);
        }

        # ifdef USE_OMP
        # pragma omp barrier
        # endif

        label start(0);
        # ifdef USE_OMP
        for(label i=0;i<omp_get_thread_num();++i)
            start += procEntries[i];
        # endif

        # ifdef USE_OMP
        # pragma omp for schedule(static)
        # endif
        forAll(s, i)
        {
            graph_.rows_[i].start() = start;
            graph_.rows_[i].size() = s[i];
            start += s[i];
        }
    }
}

template<class SizeOf, class At>
void VRWGraphSMPModifier::reverseRows
(
    const label nRows,
    const SizeOf& sizeOf,
    const At& at
)
{
    graph_.setSize(0);
    const int nThreads = listThreads(nRows);

    label nLists(0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static) \
        reduction(max : nLists)
    # endif
    for(label rowI=0;rowI<nRows;++rowI)
    {
        const label n = sizeOf(rowI);
        for(label j=0;j<n;++j)
            nLists = Foam::max(nLists, at(rowI, j) + 1);
    }

    //- the lengths of the lists: counted by all threads in one list. (Every
    //- thread used to pass what it met to the thread that owned it, through
    //- a list for each two threads: a thousand pieces of 256 kB taken from
    //- the system and given back each time, on 32 threads.)
    rawList<label> number;
    fillList(number, nLists, label(0));
    if( nThreads < 2 )
    {
        for(label rowI=0;rowI<nRows;++rowI)
        {
            const label n = sizeOf(rowI);
            for(label j=0;j<n;++j)
                ++number[at(rowI, j)];
        }
        setSizeAndRowSize(number);
        fillList(number, nLists, label(0));
        for(label rowI=0;rowI<nRows;++rowI)
        {
            const label n = sizeOf(rowI);
            for(label j=0;j<n;++j)
            {
                const label e = at(rowI, j);
                graph_(e, number[e]++) = rowI;
            }
        }
        return;
    }

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) schedule(static)
    for(label rowI=0;rowI<nRows;++rowI)
    {
        const label n = sizeOf(rowI);
        for(label j=0;j<n;++j)
        {
            label& c = number[at(rowI, j)];
            # pragma omp atomic
            ++c;
        }
    }

    setSizeAndRowSize(number);

    # pragma omp parallel num_threads(nThreads)
    {
        # pragma omp for schedule(static)
        for(label e=0;e<nLists;++e)
            number[e] = 0;

        # pragma omp for schedule(static)
        for(label rowI=0;rowI<nRows;++rowI)
        {
            const label n = sizeOf(rowI);
            for(label j=0;j<n;++j)
            {
                const label e = at(rowI, j);
                label& c = number[e];
                label place;
                # pragma omp atomic capture
                place = c++;
                graph_(e, place) = rowI;
            }
        }

        //- each list in order, as one thread would have made it
        std::vector<label> many;
        # pragma omp for schedule(dynamic, 4096)
        for(label e=0;e<nLists;++e)
        {
            const label n = graph_.sizeOfRow(e);
            if( n > 32 )
            {
                many.resize(n);
                for(label j=0;j<n;++j)
                    many[j] = graph_(e, j);
                std::sort(many.begin(), many.end());
                for(label j=0;j<n;++j)
                    graph_(e, j) = many[j];
                continue;
            }
            for(label j=1;j<n;++j)
            {
                const label rowI = graph_(e, j);
                label k = j;
                for(;k>0 && graph_(e, k-1)>rowI;--k)
                    graph_(e, k) = graph_(e, k-1);
                graph_(e, k) = rowI;
            }
        }
    }
    # endif
}

template<class GraphType>
void VRWGraphSMPModifier::reverseAddressing(const GraphType& origGraph)
{
    reverseRows
    (
        origGraph.size(),
        [&](const label i) { return label(origGraph[i].size()); },
        [&](const label i, const label j) { return label(origGraph[i][j]); }
    );
}

template<class ListType, class GraphType>
void VRWGraphSMPModifier::reverseAddressing
(
    const ListType& mapper,
    const GraphType& origGraph
)
{
    reverseRows
    (
        origGraph.size(),
        [&](const label i) { return label(origGraph[i].size()); },
        [&](const label i, const label j)
        {
            return label(mapper[origGraph[i][j]]);
        }
    );
}

template<class ListType>
void VRWGraphSMPModifier::reverseAddressing
(
    const ListType& mapper,
    const VRWGraph& origGraph
)
{
    reverseRows
    (
        origGraph.size(),
        [&](const label i) { return origGraph.sizeOfRow(i); },
        [&](const label i, const label j)
        {
            return label(mapper[origGraph(i, j)]);
        }
    );
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
