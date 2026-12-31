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

#include "safeEigen.H"
#include "demandDrivenData.H"
#include "tetMeshOptimisation.H"
#include "partTetMesh.H"
#include "meshSurfaceEngine.H"
#include "meshSurfaceEngineModifier.H"

#include "partTetMeshSimplex.H"
#include "meshUntangler.H"
#include "volumeOptimizer.H"
#include "knuppMetric.H"
#include "parallelLists.H"

#include <map>

# ifdef USE_OMP
#include <omp.h>
# endif

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

// Construct from mesh
tetMeshOptimisation::tetMeshOptimisation(partTetMesh& mesh)
:
    tetMesh_(mesh)
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

tetMeshOptimisation::~tetMeshOptimisation()
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

std::vector<label> tetMeshOptimisation::nodesOfType(const direction type) const
{
    const LongList<direction>& smoothVertex = tetMesh_.smoothVertex();
    std::vector<label> nodes;
    gatherInOrder<label>(smoothVertex.size(), nodes, [&](const label nodeI, std::vector<label>& mine)
    {
        if( (smoothVertex[nodeI] & type) && !(smoothVertex[nodeI] & partTetMesh::LOCKED) )
            mine.push_back(nodeI);
    });
    return nodes;
}

//  The nodes to move often lie side by side in the list of all nodes, and one
//  takes up to a millisecond: they are handed out alone, not in blocks of the
//  whole list, where one thread had them all and the others waited.
template<class Improve>
void tetMeshOptimisation::moveNodes(const std::vector<label>& nodes, const Improve& improve)
{
    const label n = nodes.size();
    # ifdef USE_OMP
    const int nThreads = n < 8 || omp_in_parallel() ? 1 : omp_get_max_threads();
    # else
    const int nThreads = 1;
    # endif
    const label block = Foam::max(label(1), Foam::min(label(10), n/label(64*nThreads)));

    List<LongList<labelledPoint> > newPositions(nThreads);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThreads) if( nThreads > 1 ) schedule(dynamic, block)
    # endif
    for(label i=0;i<n;++i)
    {
        # ifdef USE_OMP
        improve(nodes[i], newPositions[nThreads > 1 ? omp_get_thread_num() : 0]);
        # else
        improve(nodes[i], newPositions[0]);
        # endif
    }

    //- update mesh vertices
    tetMesh_.updateVerticesSMP(newPositions);
}

template<class Improve>
void tetMeshOptimisation::moveNodesOfInvertedTets(const label nIterations, const Improve& improve)
{
    const LongList<point>& points = tetMesh_.points();
    const LongList<partTet>& tets = tetMesh_.tets();
    const std::vector<label> canMove = nodesOfType(partTetMesh::SMOOTH);

    //- the inverted tets
    std::vector<label> inverted, still;
    gatherInOrder<label>(tets.size(), inverted, [&](const label tetI, std::vector<label>& mine)
    {
        if( tets[tetI].mag(points) < VSMALL ) mine.push_back(tetI);
    });

    boolList negativeNode(tetMesh_.smoothVertex().size(), false);
    label nIter(0), nNegative(inverted.size()), nNegativeBefore;
    reduce(nNegative, sumOp<label>());
    if( nNegative == 0 )
        return;

    do
    {
        negativeNode = false;
        for(const label tetI : inverted)
            for(label i=0;i<4;++i)
                negativeNode[tets[tetI][i]] = true;

        //- make sure that the points at procesor boundaries are selected
        //- at all processors
        if( Pstream::parRun() )
            unifyNegativePoints(negativeNode);

        //- smooth the mesh
        std::vector<label> nodes;
        gatherInOrder<label>(canMove.size(), nodes, [&](const label i, std::vector<label>& mine)
            { if( negativeNode[canMove[i]] ) mine.push_back(canMove[i]); });
        moveNodes(nodes, improve);

        if( Pstream::parRun() )
        {
            updateBufferLayerPoints();
            unifyCoordinatesParallel(&negativeNode);
        }

        //- check which tets have been repaired
        still.clear();
        for(const label tetI : inverted)
            if( tets[tetI].mag(points) < VSMALL )
                still.push_back(tetI);
        inverted.swap(still);

        nNegativeBefore = nNegative;
        nNegative = inverted.size();
        reduce(nNegative, sumOp<label>());

    } while( nNegative && (nNegative < nNegativeBefore) && (++nIter < nIterations) );
}

//- try getting rid of negative volume using the Patrik Knupp's metric
//- which gets non-negative contributions from invertex tets, only
void tetMeshOptimisation::optimiseUsingKnuppMetric(const label nIterations)
{
    moveNodesOfInvertedTets(nIterations, [&](const label nodeI, LongList<labelledPoint>& np)
    {
        partTetMeshSimplex simplex(tetMesh_, nodeI);
        knuppMetric(simplex).optimizeNodePosition();
        np.append(labelledPoint(nodeI, simplex.centrePoint()));
    });
}

//- try getting rid of negative volume using the untangler
void tetMeshOptimisation::optimiseUsingMeshUntangler(const label nIterations)
{
    moveNodesOfInvertedTets(nIterations, [&](const label nodeI, LongList<labelledPoint>& np)
    {
        partTetMeshSimplex simplex(tetMesh_, nodeI);
        meshUntangler(simplex).optimizeNodePosition();
        np.append(labelledPoint(nodeI, simplex.centrePoint()));
    });
}

void tetMeshOptimisation::optimiseUsingVolumeOptimizer(const label nIterations)
{
    const std::vector<label> nodes = nodesOfType(partTetMesh::SMOOTH);

    //- use mesh optimizer to improve the result
    for(label i=0;i<nIterations;++i)
    {
        moveNodes(nodes, [&](const label nodeI, LongList<labelledPoint>& np)
        {
            partTetMeshSimplex simplex(tetMesh_, nodeI);

            volumeOptimizer vOpt(simplex);
            vOpt.optimizeNodePosition(1e-5);

            np.append(labelledPoint(nodeI, simplex.centrePoint()));
        });

        if( Pstream::parRun() )
        {
            updateBufferLayerPoints();
            unifyCoordinatesParallel();
        }
    }
}

void tetMeshOptimisation::optimiseBoundaryVolumeOptimizer
(
    const label nIterations,
    const bool nonShrinking
)
{
    const LongList<point>& points = tetMesh_.points();
    const std::vector<label> nodes = nodesOfType(partTetMesh::BOUNDARY);

    for(label i=0;i<nIterations;++i)
    {
        moveNodes(nodes, [&](const label nodeI, LongList<labelledPoint>& np)
        {
            partTetMeshSimplex simplex(tetMesh_, nodeI);

            volumeOptimizer vOpt(simplex);
            vOpt.optimizeNodePosition(1e-5);

            if( nonShrinking )
            {
                //- find boundary faces of the simplex
                const DynList<point, 128>& pts = simplex.pts();
                const DynList<partTet, 128>& tets = simplex.tets();
                DynList<edge, 64> bEdges;
                DynList<label, 64> numAppearances;

                forAll(tets, tetI)
                {
                    const partTet& tet = tets[tetI];
                    for(label i=0;i<3;++i)
                    {
                        edge e(tet[i], tet[(i+1)%3]);

                        const label pos = bEdges.containsAtPosition(e);
                        if( pos < 0 )
                        {
                            bEdges.append(e);
                            numAppearances.append(1);
                        }
                        else
                        {
                            ++numAppearances(pos);
                        }
                    }
                }

                //- create normal tensor of the simplex
                symmTensor nt(symmTensor::zero);
                forAll(bEdges, beI)
                {
                    if( numAppearances[beI] != 1 )
                        continue;

                    triangle<point, point> tri
                    (
                        pts[bEdges[beI].start()],
                        pts[bEdges[beI].end()],
                        points[nodeI]
                    );

                    vector n = tri.normal();
                    n /= (mag(n) + VSMALL);

                    nt += symm(n * n);
                }

                const vector ev = safeEigenValues(nt);

                //- make sure the point stays on the surface
                const tensor evecs = safeEigenVectors(nt);
                vector disp = simplex.centrePoint() - points[nodeI];

                if( mag(ev[2]) > (mag(ev[1]) + mag(ev[0])) )
                {
                    //- ordinary surface vertex
                        vector normal = vector(evecs.xz(), evecs.yz(), evecs.zz());
                    normal /= (mag(normal)+VSMALL);
                    disp -= (disp & normal) * normal;
                }
                else if( mag(ev[1]) > 0.5 * (mag(ev[2]) + mag(ev[0])) )
                {
                    //- this vertex is on an edge
                    vector normal1 = vector(evecs.xy(), evecs.yy(), evecs.zy());
                    normal1 /= (mag(normal1)+VSMALL);
                    vector normal2 = vector(evecs.xz(), evecs.yz(), evecs.zz());
                    normal2 /= (mag(normal2)+VSMALL);

                    vector eVec = normal1 ^ normal2;
                    eVec /= (mag(eVec) + VSMALL);

                    disp = (disp & eVec) * eVec;
                }
                else
                {
                    //- this vertex is a corner. do not move it
                    return;
                }

                const point newP = points[nodeI] + disp;
                np.append(labelledPoint(nodeI, newP));
            }
            else
            {
                //- move the vertex without constraining it
                np.append(labelledPoint(nodeI, simplex.centrePoint()));
            }
        });

        if( Pstream::parRun() )
        {
            updateBufferLayerPoints();
            unifyCoordinatesParallel();
        }
    }
}

void tetMeshOptimisation::optimiseBoundarySurfaceLaplace
(
    const label nIterations
)
{
    const std::vector<label> nodes = nodesOfType(partTetMesh::BOUNDARY);

    for(label i=0;i<nIterations;++i)
    {
        moveNodes(nodes, [&](const label nodeI, LongList<labelledPoint>& np)
        {
            partTetMeshSimplex simplex(tetMesh_, nodeI);

            //- find boundary faces of the simplex
            const DynList<point, 128>& pts = simplex.pts();
            const DynList<partTet, 128>& tets = simplex.tets();
            DynList<edge, 64> bndEdges;
            DynList<label, 64> numAppearances;

            //- find boundary edges of the simplex
            forAll(tets, tetI)
            {
                const partTet& tet = tets[tetI];
                for(label i=0;i<3;++i)
                {
                    const edge e(tet[i], tet[(i+1)%3]);
                    const label pos = bndEdges.containsAtPosition(e);

                    if( pos < 0 )
                    {
                        bndEdges.append(e);
                        numAppearances.append(1);
                    }
                    else
                    {
                        ++numAppearances(pos);
                    }
                }
            }

            point newP(vector::zero);
            label counter(0);
            forAll(bndEdges, beI)
            {
                if( numAppearances[beI] != 1 )
                    continue;

                triangle<point, point> tri
                (
                    pts[bndEdges[beI].start()],
                    pts[bndEdges[beI].end()],
                    simplex.centrePoint()
                );

                newP += tri.centre();
                ++counter;
            }

            if( counter != 0 )
            {
                newP /= counter;
                np.append(labelledPoint(nodeI, newP));
            }
        });

        if( Pstream::parRun() )
        {
            updateBufferLayerPoints();
            unifyCoordinatesParallel();
        }
    }
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
