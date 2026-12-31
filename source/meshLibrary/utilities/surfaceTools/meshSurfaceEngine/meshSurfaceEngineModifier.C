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
#include <algorithm>
#include <memory>
#ifdef USE_OMP
#include <omp.h>
#endif
#include <vector>
#include "meshSurfaceEngineModifier.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "demandDrivenData.H"

#include "labelledPoint.H"
#include "helperFunctionsPar.H"

// #define DEBUGSearch

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

meshSurfaceEngineModifier::meshSurfaceEngineModifier
(
    meshSurfaceEngine& surfaceEngine
)
:
    surfaceEngine_(surfaceEngine)
{}

meshSurfaceEngineModifier::meshSurfaceEngineModifier
(
    const meshSurfaceEngine& surfaceEngine
)
:
    surfaceEngine_(const_cast<meshSurfaceEngine&>(surfaceEngine))
{}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

meshSurfaceEngineModifier::~meshSurfaceEngineModifier()
{}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

scalar meshSurfaceEngineModifier::rawCellVolumeWithPoint
(
    const label cellI,
    const label movedGlobalPtI,
    const point& candidate,
    const bool substituteCandidate
) const
{
    const polyMeshGen& mesh = surfaceEngine_.mesh_;

    const pointFieldPMG& points = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const cellListPMG& cells = mesh.cells();
    const labelList& owner = mesh.owner();

    const cell& c = cells[cellI];

    //- (on the stack for ordinary cells: this is called twice per cell and
    //- point of every checked move)
    DynList<point, 32> localFCentres;
    DynList<vector, 32> localFAreas;
    localFCentres.setSize(c.size());
    localFAreas.setSize(c.size());

    vector cEst = vector::zero;

    forAll(c, cfI)
    {
        const label faceI = c[cfI];
        const face& f = faces[faceI];

        auto pt =
        [&]
        (
            const label ptI
        ) -> point
        {
            if
            (
                substituteCandidate &&
                ptI == movedGlobalPtI
            )
            {
                return candidate;
            }

            return point(points[ptI]);
        };

        point fCtr;
        vector fArea;

        const label nPoints = f.size();

        if( nPoints == 3 )
        {
            const point p0 = pt(f[0]);
            const point p1 = pt(f[1]);
            const point p2 = pt(f[2]);

            fCtr = (1.0/3.0)*(p0 + p1 + p2);
            fArea = 0.5*((p1 - p0)^(p2 - p0));
        }
        else
        {
            vector sumN = vector::zero;
            scalar sumA = 0.0;
            vector sumAc = vector::zero;

            point fCentre = pt(f[0]);

            for(label pi=1; pi<nPoints; ++pi)
            {
                fCentre += pt(f[pi]);
            }

            fCentre /= nPoints;

            for(label pi=0; pi<nPoints; ++pi)
            {
                const point curPoint = pt(f[pi]);
                const point nextPoint = pt(f.nextLabel(pi));

                const vector fc3 =
                    curPoint + nextPoint + fCentre;

                const vector n =
                    (nextPoint - curPoint)^
                    (fCentre - curPoint);

                const scalar a = mag(n);

                sumN += n;
                sumA += a;
                sumAc += a*fc3;
            }

            fCtr =
                (1.0/3.0)*sumAc/(sumA + VSMALL);

            fArea = 0.5*sumN;
        }

        localFCentres[cfI] = fCtr;
        localFAreas[cfI] = fArea;

        cEst += fCtr;
    }

    cEst /= scalar(c.size());

    scalar cellVol = 0.0;

    forAll(c, cfI)
    {
        const label faceI = c[cfI];

        scalar pyr3Vol =
            localFAreas[cfI] &
            (localFCentres[cfI] - cEst);

        if( owner[faceI] != cellI )
        {
            pyr3Vol *= -1.0;
        }

        cellVol += pyr3Vol;
    }

    return cellVol/3.0;
}


bool meshSurfaceEngineModifier::candidatePreservesPositiveCellVolumes
(
    const label bpI,
    const point& candidate,
    bool& touchesExistingBad,
    scalar& minPositiveRatio
) const
{
    touchesExistingBad = false;
    minPositiveRatio = GREAT;

    const polyMeshGen& mesh = surfaceEngine_.mesh_;
    const labelList& boundaryPoints =
        surfaceEngine_.boundaryPoints();

    if( bpI < 0 || bpI >= boundaryPoints.size() )
    {
        return false;
    }

    const label globalPtI = boundaryPoints[bpI];

    const VRWGraph& pointCells =
        mesh.addressingData().pointCells();

    if
    (
        globalPtI < 0 ||
        globalPtI >= pointCells.size() ||
        pointCells.sizeOfRow(globalPtI) == 0
    )
    {
        return false;
    }

    forAllRow(pointCells, globalPtI, pcI)
    {
        const label cellI =
            pointCells(globalPtI, pcI);

        const scalar oldVol =
            rawCellVolumeWithPoint
            (
                cellI,
                globalPtI,
                candidate,
                false
            );

        const scalar newVol =
            rawCellVolumeWithPoint
            (
                cellI,
                globalPtI,
                candidate,
                true
            );

        if( oldVol < VSMALL )
        {
            touchesExistingBad = true;
        }

        if
        (
            oldVol >= VSMALL &&
            newVol < VSMALL
        )
        {
            return false;
        }

        if
        (
            oldVol >= VSMALL &&
            newVol >= VSMALL
        )
        {
            minPositiveRatio =
                Foam::min
                (
                    minPositiveRatio,
                    newVol/(oldVol + VSMALL)
                );
        }
    }

    return true;
}


void meshSurfaceEngineModifier::moveBoundaryVertexNoUpdate
(
    const label bpI,
    const point& newP
)
{
    surfaceEngine_.mesh_.points()[surfaceEngine_.boundaryPoints()[bpI]] = newP;
}

meshSurfaceEngine::pointsInGroups& meshSurfaceEngineModifier::pointsInGroups() const
{
    const polyMeshGen& mesh = surfaceEngine_.mesh_;
    const labelList& boundaryPoints = surfaceEngine_.boundaryPoints();
    const VRWGraph& pointCells = mesh.addressingData().pointCells();
    const label nPoints = boundaryPoints.size(), nCells = mesh.cells().size();

    std::unique_ptr<meshSurfaceEngine::pointsInGroups>& made = surfaceEngine_.pointsInGroupsPtr_;
    if( made && label(made->group.size()) == nPoints && label(made->volumeOf.size()) == nCells )
        return *made;

    scopeTimer timer_("meshSurfaceEngineModifier::pointsInGroups");

    made.reset(new meshSurfaceEngine::pointsInGroups);
    std::vector<unsigned char>& group = made->group;
    const label last = meshSurfaceEngine::pointsInGroups::last;
    group.assign(nPoints, last);
    made->inCall.assign(nPoints, 0);
    fillList(made->volumeOf, nCells, label(0));
    made->volume.resize(nCells);

    // Each point the first group that none of its cells has yet. In blocks of
    // points, as many as the points ask for: a point whose cells belong to its
    // block alone at once with the other blocks, the others after them, in
    // their order.
    const label nBlocks = Foam::min(label(256), nPoints/1000 + 1);
    const auto begin = [&](const label b) { return label((long long)(nPoints)*b/nBlocks); };
    rawList<label> blockOf;
    fillList(blockOf, nCells, label(-1));
    rawList<unsigned long long> used;
    fillList(used, nCells, 0ull);
    const auto cellsOf = [&](const label bpI)
    {
        const label p = boundaryPoints[bpI];
        return p < 0 || p >= pointCells.size() ? label(0) : pointCells.sizeOfRow(p);
    };
    const auto take = [&](const label bpI)
    {
        const label p = boundaryPoints[bpI], nc = cellsOf(bpI);
        unsigned long long taken = 0;
        for(label i=0;i<nc;++i)
            taken |= used[pointCells(p, i)];
        const label g = ~taken ? label(__builtin_ctzll(~taken)) : last;
        group[bpI] = g;
        if( g < last )
            for(label i=0;i<nc;++i)
                used[pointCells(p, i)] |= 1ull << g;
    };
    # ifdef USE_OMP
    const int team = nBlocks < 8 || omp_in_parallel() ? 1 : omp_get_max_threads();
    # pragma omp parallel num_threads(team) if( team > 1 )
    # endif
    {
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 1)
        # endif
        for(label b=0;b<nBlocks;++b)
            for(label bpI=begin(b);bpI<begin(b + 1);++bpI)
            {
                const label nc = cellsOf(bpI);
                for(label i=0;i<nc;++i)
                {
                    label& of = blockOf[pointCells(boundaryPoints[bpI], i)];
                    label was = -1;
                    if
                    (
                        !__atomic_compare_exchange_n(&of, &was, b, false, __ATOMIC_RELAXED, __ATOMIC_RELAXED)
                     && was != b
                    )
                        __atomic_store_n(&of, label(-2), __ATOMIC_RELAXED);
                }
            }
        # ifdef USE_OMP
        # pragma omp for schedule(dynamic, 1)
        # endif
        for(label b=0;b<nBlocks;++b)
            for(label bpI=begin(b);bpI<begin(b + 1);++bpI)
            {
                const label nc = cellsOf(bpI);
                bool alone = true;
                for(label i=0;i<nc && alone;++i)
                    alone = blockOf[pointCells(boundaryPoints[bpI], i)] == b;
                if( alone )
                    take(bpI);
            }
    }
    for(label bpI=0;bpI<nPoints;++bpI)
    {
        const label nc = cellsOf(bpI);
        for(label i=0;i<nc;++i)
            if( blockOf[pointCells(boundaryPoints[bpI], i)] == -2 )
            {
                take(bpI);
                break;
            }
    }
    return *made;
}

label meshSurfaceEngineModifier::threads()
{
    # ifdef USE_OMP
    return omp_in_parallel() ? 1 : omp_get_max_threads();
    # else
    return 1;
    # endif
}

void meshSurfaceEngineModifier::eachInGroups
(
    const labelLongList& bpLabels,
    const std::function<void(const label, const label)>& each
) const
{
    const label n = bpLabels.size();
    meshSurfaceEngine::pointsInGroups& groups = pointsInGroups();
    const label nPoints = groups.group.size();
    const label last = meshSurfaceEngine::pointsInGroups::last;
    const label call = ++groups.call;

    // the points of each group, in their order (one that is there twice, or
    // is no point: one at a time, at the end)
    std::vector<label> start(last + 2, 0);
    std::vector<label> order(n);
    {
        std::vector<unsigned char> of(n);
        for(label i=0;i<n;++i)
        {
            const label bpI = bpLabels[i];
            label g = last;
            if( bpI >= 0 && bpI < nPoints && groups.inCall[bpI] != call )
            {
                g = groups.group[bpI];
                groups.inCall[bpI] = call;
            }
            of[i] = g;
            ++start[g + 1];
        }
        for(label g=0;g<=last;++g)
            start[g + 1] += start[g];
        std::vector<label> next(start.begin(), start.end());
        for(label i=0;i<n;++i)
            order[next[of[i]]++] = i;
    }

    # ifdef USE_OMP
    // (all threads or one: a smaller team ends the other threads, and the
    // next loop starts them again)
    const int team = n < 256 ? 1 : threads();
    # pragma omp parallel num_threads(team) if( team > 1 )
    # endif
    {
        # ifdef USE_OMP
        const label me = omp_get_thread_num(), nAll = omp_get_num_threads();
        # else
        const label me = 0, nAll = 1;
        # endif
        for(label g=0;g<=last;++g)
        {
            const label nHere = start[g + 1] - start[g];
            if( nHere == 0 )
                continue;
            const label nThr = g == last ? 1 : nAll;
            const label from = start[g] + label((long long)(nHere)*Foam::min(me, nThr)/nThr);
            const label to = start[g] + label((long long)(nHere)*Foam::min(me + 1, nThr)/nThr);
            for(label k=from;k<to;++k)
                each(order[k], me);
            # ifdef USE_OMP
            # pragma omp barrier
            # endif
        }
    }
}

void meshSurfaceEngineModifier::moveVerticesPreservingVolumes
(
    const labelLongList& bpLabels,
    const LongList<point>& candidates,
    volumeGateCount& count,
    boolList* accepted
)
{
    scopeTimer timer_("meshSurfaceEngineModifier::moveVerticesPreservingVolumes");

    const label n = bpLabels.size();
    if( accepted )
    {
        accepted->setSize(n);
        *accepted = false;
    }
    count.candidates += n;
    if( n == 0 )
        return;

    const polyMeshGen& mesh = surfaceEngine_.mesh_;
    const labelList& boundaryPoints = surfaceEngine_.boundaryPoints();
    const VRWGraph& pointCells = mesh.addressingData().pointCells();

    // A candidate reads the cells at its point and writes that point, so two
    // candidates affect each other only when their points share a cell. The
    // points are in groups in which none do: group by group, each group at
    // once. (The order was that of the list: neighbours have neighbouring
    // numbers and waited for each other in long chains, 1.1 threads at work.)
    // The groups do not depend on the number of threads.
    meshSurfaceEngine::pointsInGroups& groups = pointsInGroups();
    const label call = groups.call + 1;     // (eachInGroups raises it)
    rawList<label>& volumeOf = groups.volumeOf;
    rawList<scalar>& cellVolume = groups.volume;

    struct counts { label accepted = 0, rejected = 0, touching = 0; scalar least = GREAT; char apart[64]; };
    std::vector<counts> of(threads());
    eachInGroups(bpLabels, [&](const label i, const label thread)
    {
        label& nAccepted = of[thread].accepted;
        label& nRejected = of[thread].rejected;
        label& nTouching = of[thread].touching;
        scalar& minRatio = of[thread].least;
        const label bpI = bpLabels[i];
        const point& candidate = candidates[i];

        bool touchesExistingBad = false;
        scalar minPositiveRatio = GREAT;

        // candidatePreservesPositiveCellVolumes, with the volume of
        // a cell kept from the last time it was computed in this
        // call: it changes only when a point of the cell moves, and
        // then to the value computed for that move. Same numbers,
        // about a third fewer volume calculations.
        bool preservesVolume = false;
        DynList<scalar, 32> newVols;

        if( bpI >= 0 && bpI < boundaryPoints.size() )
        {
            const label pointI = boundaryPoints[bpI];

            if
            (
                pointI >= 0 &&
                pointI < pointCells.size() &&
                pointCells.sizeOfRow(pointI) != 0
            )
            {
                preservesVolume = true;

                forAllRow(pointCells, pointI, pcI)
                {
                    const label cellI = pointCells(pointI, pcI);

                    if( volumeOf[cellI] != call )
                    {
                        cellVolume[cellI] =
                            rawCellVolumeWithPoint
                            (
                                cellI,
                                pointI,
                                candidate,
                                false
                            );
                        volumeOf[cellI] = call;
                    }

                    const scalar oldVol = cellVolume[cellI];

                    const scalar newVol =
                        rawCellVolumeWithPoint
                        (
                            cellI,
                            pointI,
                            candidate,
                            true
                        );

                    newVols.append(newVol);

                    if( oldVol < VSMALL )
                        touchesExistingBad = true;

                    if( oldVol >= VSMALL && newVol < VSMALL )
                    {
                        preservesVolume = false;
                        break;
                    }

                    if( oldVol >= VSMALL && newVol >= VSMALL )
                    {
                        minPositiveRatio =
                            Foam::min
                            (
                                minPositiveRatio,
                                newVol/(oldVol + VSMALL)
                            );
                    }
                }

                if( preservesVolume )
                {
                    //- the cells now have the volumes just computed
                    forAllRow(pointCells, pointI, pcI)
                        cellVolume[pointCells(pointI, pcI)] =
                            newVols[pcI];
                }
            }
        }

        if( !preservesVolume )
        {
            //- as the function it replaces: these are reported only
            //- for a move that passes all its cells or fails one
            if( touchesExistingBad )
                ++nTouching;
            ++nRejected;
            return;
        }

        if( touchesExistingBad )
            ++nTouching;

        moveBoundaryVertexNoUpdate(bpI, candidate);

        if( accepted )
            (*accepted)[i] = true;

        ++nAccepted;

        if( minPositiveRatio < GREAT )
            minRatio = Foam::min(minRatio, minPositiveRatio);
    });

    for(const counts& c : of)
    {
        count.accepted += c.accepted;
        count.rejected += c.rejected;
        count.touchingExistingBad += c.touching;
        count.minAcceptedPositiveRatio = Foam::min(count.minAcceptedPositiveRatio, c.least);
    }
}

void meshSurfaceEngineModifier::moveBoundaryVertex
(
    const label bpI,
    const point& newP
)
{
    const labelList& bPoints = surfaceEngine_.boundaryPoints();
    pointFieldPMG& points = surfaceEngine_.mesh_.points();

    points[bPoints[bpI]] = newP;

    if( surfaceEngine_.faceCentresPtr_ )
    {
        vectorField& faceCentres = *surfaceEngine_.faceCentresPtr_;
        const VRWGraph& pFaces = surfaceEngine_.pointFaces();
        const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();

        forAllRow(pFaces, bpI, pfI)
        {
            const label bfI = pFaces(bpI, pfI);

            {
                const face& bf = bFaces[bfI];
                if( bf.empty() )
                {
                    faceCentres[bfI] = vector::zero;
                    continue;
                }
                vector c = vector::zero;
                forAll(bf, pI) c += points[bf[pI]];
                faceCentres[bfI] = c / bf.size();
            }
        }
    }

    if( surfaceEngine_.faceNormalsPtr_ )
    {
        vectorField& faceNormals = *surfaceEngine_.faceNormalsPtr_;
        const VRWGraph& pFaces = surfaceEngine_.pointFaces();
        const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();

        forAllRow(pFaces, bpI, pfI)
        {
            const label bfI = pFaces(bpI, pfI);

            {
                const face& bf = bFaces[bfI];
                if( bf.size() < 3 )
                {
                    faceNormals[bfI] = vector::zero;
                    continue;
                }
                vector n = vector::zero;
                const point& p0 = points[bf[0]];
                for(label pI=1; pI<bf.size()-1; ++pI)
                    n += (points[bf[pI]]-p0)^(points[bf[pI+1]]-p0);
                faceNormals[bfI] = n;
            }
        }
    }

    if( surfaceEngine_.pointNormalsPtr_ && surfaceEngine_.faceNormalsPtr_ )
    {
        const vectorField& faceNormals = *surfaceEngine_.faceNormalsPtr_;
        const VRWGraph& pFaces = surfaceEngine_.pointFaces();
        const VRWGraph& pPoints = surfaceEngine_.pointPoints();

        vectorField& pn = *surfaceEngine_.pointNormalsPtr_;
        vector n(vector::zero);
        forAllRow(pFaces, bpI, pfI)
            n += faceNormals[pFaces(bpI, pfI)];

        const scalar l = mag(n);
        if( l > VSMALL )
        {
            n /= l;
        }
        else
        {
            n = vector::zero;
        }

        pn[bpI] = n;

        //- change normal of vertices connected to bpI
        forAllRow(pPoints, bpI, ppI)
        {
            const label bpJ = pPoints(bpI, ppI);
            n = vector::zero;
            forAllRow(pFaces, bpJ, pfI)
                n += faceNormals[pFaces(bpJ, pfI)];

            const scalar d = mag(n);
            if( d > VSMALL )
            {
                n /= d;
            }
            else
            {
                n = vector::zero;
            }

            pn[bpJ] = n;
        }
    }
}

void meshSurfaceEngineModifier::syncVerticesAtParallelBoundaries()
{
    if( !Pstream::parRun() )
        return;

    const Map<label>& globalToLocal =
        surfaceEngine_.globalToLocalBndPointAddressing();
    labelLongList syncNodes;
    forAllConstIter(Map<label>, globalToLocal, it)
        syncNodes.append(it());

    syncVerticesAtParallelBoundaries(syncNodes);
}

void meshSurfaceEngineModifier::syncVerticesAtParallelBoundaries
(
    const labelLongList& syncNodes
)
{
    if( !Pstream::parRun() )
        return;

    const VRWGraph& bpAtProcs = surfaceEngine_.bpAtProcs();
    const labelList& globalLabel =
        surfaceEngine_.globalBoundaryPointLabel();
    const Map<label>& globalToLocal =
        surfaceEngine_.globalToLocalBndPointAddressing();
    const DynList<label>& neiProcs = surfaceEngine_.bpNeiProcs();
    const labelList& bPoints = surfaceEngine_.boundaryPoints();
    const pointFieldPMG& points = surfaceEngine_.mesh().points();

    std::map<label, LongList<labelledPoint> > exchangeData;
    forAll(neiProcs, i)
        exchangeData.insert
        (
            std::make_pair(neiProcs[i], LongList<labelledPoint>())
        );

    //- construct the map
    forAll(syncNodes, snI)
    {
        const label bpI = syncNodes[snI];

        if( bpAtProcs.sizeOfRow(bpI) == 0 )
            continue;

        point p = points[bPoints[bpI]] / bpAtProcs.sizeOfRow(bpI);
        moveBoundaryVertexNoUpdate(bpI, p);

        forAllRow(bpAtProcs, bpI, i)
        {
            const label neiProc = bpAtProcs(bpI, i);
            if( neiProc == Pstream::myProcNo() )
                continue;

            exchangeData[neiProc].append(labelledPoint(globalLabel[bpI], p));
        }
    }

    //- exchange the data with other processors
    LongList<labelledPoint> receivedData;
    help::exchangeMap(exchangeData, receivedData);

    //- adjust the coordinates
    forAll(receivedData, i)
    {
        const labelledPoint& lp = receivedData[i];
        if( !globalToLocal.found(lp.pointLabel()) )
            continue;
        if( !globalToLocal.found(lp.pointLabel()) ) continue;
        const label bpI = globalToLocal[lp.pointLabel()];
        const point newP = points[bPoints[bpI]] + lp.coordinates();
        moveBoundaryVertexNoUpdate(bpI, newP);
    }
}

void meshSurfaceEngineModifier::updateGeometry
(
    const labelLongList& updateBndNodes
)
{
    const pointFieldPMG& points = surfaceEngine_.points();
    const faceList::subList& bFaces = surfaceEngine_.boundaryFaces();
    const VRWGraph& pFaces = surfaceEngine_.pointFaces();
    const labelList& bp = surfaceEngine_.bp();

    //- the faces at the moved points
    std::vector<label> faces, normals;
    surfaceEngine_.facesMet_
    (
        updateBndNodes.size(),
        bFaces.size(),
        faces,
        [&](const label i, const auto& met)
        {
            forAllRow(pFaces, updateBndNodes[i], j)
                met(pFaces(updateBndNodes[i], j));
        }
    );

    if( surfaceEngine_.faceCentresPtr_ )
    {
        vectorField& faceCentres = *surfaceEngine_.faceCentresPtr_;

        eachItem(faces, [&](const label bfI)
        {
            {
                const face& bf = bFaces[bfI];
                if( bf.empty() )
                {
                    faceCentres[bfI] = vector::zero;
                    return;
                }
                vector c = vector::zero;
                forAll(bf, pI) c += points[bf[pI]];
                faceCentres[bfI] = c / bf.size();
            }
        });
    }

    if( surfaceEngine_.faceNormalsPtr_ )
    {
        vectorField& faceNormals = *surfaceEngine_.faceNormalsPtr_;

        eachItem(faces, [&](const label bfI)
        {
            {
                const face& bf = bFaces[bfI];
                if( bf.size() < 3 )
                {
                    faceNormals[bfI] = vector::zero;
                    return;
                }
                vector n = vector::zero;
                const point& p0 = points[bf[0]];
                for(label pI=1; pI<bf.size()-1; ++pI)
                    n += (points[bf[pI]]-p0)^(points[bf[pI+1]]-p0);
                faceNormals[bfI] = n;
            }
        });
    }

    if( surfaceEngine_.pointNormalsPtr_ )
    {
        const vectorField& faceNormals = surfaceEngine_.faceNormals();

        surfaceEngine_.pointsMet_
        (
            faces.size(),
            pFaces.size(),
            normals,
            [&](const label i, const auto& met)
            {
                const face& bf = bFaces[faces[i]];
                forAll(bf, pI)
                    if( bp[bf[pI]] >= 0 )
                        met(bp[bf[pI]]);
            }
        );

        vectorField& pn = *surfaceEngine_.pointNormalsPtr_;
        eachItem(normals, [&](const label bpI)
        {
            vector n(vector::zero);
            forAllRow(pFaces, bpI, pfI)
                n += faceNormals[pFaces(bpI, pfI)];

            const scalar l = mag(n);
            if( l > VSMALL )
            {
                n /= l;
            }
            else
            {
                n = vector::zero;
            }

            pn[bpI] = n;
        });

        if( Pstream::parRun() )
        {
            boolList updateBndPoint(pFaces.size(), false);
            for(label i=0;i<label(normals.size());++i)
                updateBndPoint[normals[i]] = true;
            //- update point normals at inter-processor boundaries
            const Map<label>& globalToLocal =
                surfaceEngine_.globalToLocalBndPointAddressing();
            const VRWGraph& bpAtProcs = surfaceEngine_.bpAtProcs();
            const DynList<label>& neiProcs = surfaceEngine_.bpNeiProcs();

            //- make sure that the points ar updated on all processors
            std::map<label, labelLongList> exchangeNodeLabels;
            forAll(neiProcs, i)
                exchangeNodeLabels[neiProcs[i]].clear();

            forAllConstIter(Map<label>, globalToLocal, it)
            {
                const label bpI = it();

                if( updateBndPoint[bpI] )
                {
                    forAllRow(bpAtProcs, bpI, i)
                    {
                        const label neiProc = bpAtProcs(bpI, i);

                        if( neiProc == Pstream::myProcNo() )
                            continue;

                        exchangeNodeLabels[neiProc].append(it.key());
                    }
                }
            }

            labelLongList receivedNodes;
            help::exchangeMap(exchangeNodeLabels, receivedNodes);

            forAll(receivedNodes, i)
            {
                if( !globalToLocal.found(receivedNodes[i]) )
                    continue;
                if( !globalToLocal.found(receivedNodes[i]) ) continue;
                updateBndPoint[globalToLocal[receivedNodes[i]]] = true;
            }


            //- start updating point normals
            std::map<label, LongList<labelledPoint> > exchangeData;
            forAll(neiProcs, i)
                exchangeData[neiProcs[i]].clear();

            //- prepare data for sending
            forAllConstIter(Map<label>, globalToLocal, iter)
            {
                const label bpI = iter();

                if( !updateBndPoint[bpI] )
                    continue;

                vector& n = pn[bpI];
                n = vector::zero;

                forAllRow(pFaces, bpI, pfI)
                    n += faceNormals[pFaces(bpI, pfI)];

                forAllRow(bpAtProcs, bpI, procI)
                {
                    const label neiProc = bpAtProcs(bpI, procI);
                    if( neiProc == Pstream::myProcNo() )
                        continue;

                    exchangeData[neiProc].append(labelledPoint(iter.key(), n));
                }
            }

            //- exchange data with other procs
            LongList<labelledPoint> receivedData;
            help::exchangeMap(exchangeData, receivedData);

            forAll(receivedData, i)
            {
                if( !globalToLocal.found(receivedData[i].pointLabel()) )
                    continue;
                if( !globalToLocal.found(receivedData[i].pointLabel()) ) continue;
                const label bpI = globalToLocal[receivedData[i].pointLabel()];
                pn[bpI] += receivedData[i].coordinates();
            }

            //- normalize vectors
            forAllConstIter(Map<label>, globalToLocal, it)
            {
                const label bpI = it();

                if( !updateBndPoint[bpI] )
                    continue;

                vector normal = pn[bpI];
                const scalar d = mag(normal);
                if( d > VSMALL )
                {
                    normal /= d;
                }
                else
                {
                    normal = vector::zero;
                }

                pn[bpI] = normal;
            }
        }
    }
    // Keep polyMeshGenAddressing geometry coherent with point motion.
    //
    // meshSurfaceEngine owns a separate set of geometry caches, updated
    // above.  polyMeshGenAddressing may also already contain cached
    // face centres/areas and cell centres/volumes.  If that demand-driven
    // object exists, update every FULL-MESH face incident to each moved
    // global mesh point.  Do not instantiate addressing solely for this
    // update.
    polyMeshGen& mesh = surfaceEngine_.mesh_;

    if( mesh.hasAddressingData() )
    {
        const polyMeshGenAddressing& addressing =
            mesh.addressingData();

        const VRWGraph& meshPointFaces =
            addressing.pointFaces();

        const labelList& bPoints =
            surfaceEngine_.boundaryPoints();

        std::vector<label> changedFaces;
        const label nMeshFaces = mesh.faces().size();
        surfaceEngine_.meshFacesMet_
        (
            updateBndNodes.size(),
            nMeshFaces,
            changedFaces,
            [&](const label i, const auto& met)
            {
                const label bpI = updateBndNodes[i];
                if( bpI < 0 || bpI >= bPoints.size() )
                    return;
                const label pointI = bPoints[bpI];
                if( pointI < 0 || pointI >= meshPointFaces.size() )
                    return;
                forAllRow(meshPointFaces, pointI, pfI)
                {
                    const label faceI = meshPointFaces(pointI, pfI);
                    if( faceI >= 0 && faceI < nMeshFaces )
                        met(faceI);
                }
            }
        );

        const_cast<polyMeshGenAddressing&>
        (
            addressing
        ).updateGeometry(changedFaces);
    }

}

void meshSurfaceEngineModifier::updateGeometry()
{
    labelLongList updateBndNodes(surfaceEngine_.boundaryPoints().size());

    # ifdef USE_OMP
    # pragma omp parallel for if( updateBndNodes.size() > 10000 )
    # endif
    forAll(updateBndNodes, bpI)
        updateBndNodes[bpI] = bpI;

    updateGeometry(updateBndNodes);
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
