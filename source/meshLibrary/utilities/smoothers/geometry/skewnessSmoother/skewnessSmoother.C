/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    skewnessSmoother: see skewnessSmoother.H
\*---------------------------------------------------------------------------*/

#include "skewnessSmoother.H"
#include "localFaceQuality.H"
#include "polyMeshGenAddressing.H"
#include "demandDrivenData.H"
#include "DynList.H"
#include "threadBudget.H"
#include "parallelLists.H"

#include <algorithm>
#include <cmath>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// * * * * * * * * * * * * * * * Local helpers * * * * * * * * * * * * * * * //

namespace
{

using namespace Foam;

const scalar rootVSmall = Foam::sqrt(VSMALL);
const scalar cos70 = Foam::cos(70.0*M_PI/180.0);

//- OpenFOAM's face skewness (internal face when nei is given)
scalar faceSkewness
(
    const face& f,
    const pointField& points,
    const point& fc,
    const vector& fa,
    const point& ownCc,
    const point* neiCc
)
{
    const vector Cpf = fc - ownCc;
    vector d;
    scalar fd;
    if( neiCc )
    {
        d = *neiCc - ownCc;
        fd = 0.2*mag(d) + rootVSmall;
    }
    else
    {
        const vector n = fa/(mag(fa) + rootVSmall);
        d = n*(n & Cpf);
        fd = 0.4*mag(d) + rootVSmall;
    }

    const vector sv = Cpf - ((fa & Cpf)/((fa & d) + rootVSmall))*d;
    const vector svHat = sv/(mag(sv) + rootVSmall);
    forAll(f, pI)
        fd = Foam::max(fd, Foam::mag(svHat & (points[f[pI]] - fc)));

    return mag(sv)/fd;
}

} // End anonymous namespace


namespace Foam
{

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

skewnessSmoother::skewnessSmoother(polyMeshGen& mesh)
:
    mesh_(mesh),
    boundaryPoint_(mesh.points().size(), false)
{
    const faceListPMG& faces = mesh_.faces();
    for(label faceI = mesh_.nInternalFaces(); faceI < faces.size(); ++faceI)
    {
        const face& f = faces[faceI];
        forAll(f, pI)
            boundaryPoint_[f[pI]] = true;
    }
}


skewnessSmoother::skewnessSmoother(polyMeshGen& mesh, geometryOnly)
:
    mesh_(mesh),
    boundaryPoint_()
{}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void skewnessSmoother::faceCentreAndArea
(
    const label faceI,
    point& c,
    vector& a
) const
{
    // OpenFOAM 13 face::areaAndCentre
    const face& f = mesh_.faces()[faceI];
    const pointFieldPMG& points = mesh_.points();
    const label n = f.size();

    if( n == 3 )
    {
        const point& p0 = points[f[0]];
        const point& p1 = points[f[1]];
        const point& p2 = points[f[2]];
        a = 0.5*((p1 - p0)^(p2 - p0));
        c = (p0 + p1 + p2)/3.0;
        return;
    }

    point pAvg = vector::zero;
    forAll(f, pI)
        pAvg += points[f[pI]];
    pAvg /= n;

    vector sumA = vector::zero;
    forAll(f, pI)
        sumA += (points[f.nextLabel(pI)] - points[f[pI]])^(pAvg - points[f[pI]]);
    const vector sumAHat = sumA/(mag(sumA) + VSMALL);

    scalar sumAn = 0;
    vector sumAnc = vector::zero;
    forAll(f, pI)
    {
        const point& p0 = points[f[pI]];
        const point& p1 = points[f.nextLabel(pI)];
        const scalar an = ((p1 - p0)^(pAvg - p0)) & sumAHat;
        sumAn += an;
        sumAnc += an*(p0 + p1 + pAvg);
    }

    a = 0.5*sumA;
    c = (sumAn > VSMALL) ? point(sumAnc/(3.0*sumAn)) : pAvg;
}


void skewnessSmoother::cellCentreAndVolume
(
    const label cellI,
    point& c,
    scalar& v
) const
{
    // OpenFOAM primitiveMesh::makeCellCentresAndVols
    const cell& cFaces = mesh_.cells()[cellI];
    const labelList& owner = mesh_.owner();

    // (on the stack but for the largest cells: called for every trial move of a point)
    const label most = 48;
    alignas(point) char fcHere[most*sizeof(point)], faHere[most*sizeof(vector)];
    std::vector<point> fcMore(cFaces.size() > most ? cFaces.size() : 0);
    std::vector<vector> faMore(fcMore.size());
    point* fc = fcMore.empty() ? reinterpret_cast<point*>(fcHere) : fcMore.data();
    vector* fa = faMore.empty() ? reinterpret_cast<vector*>(faHere) : faMore.data();
    point cEst = vector::zero;
    forAll(cFaces, i)
    {
        faceCentreAndArea(cFaces[i], fc[i], fa[i]);
        if( owner[cFaces[i]] != cellI )
            fa[i] = -fa[i];
        cEst += fc[i];
    }
    cEst /= cFaces.size();

    c = vector::zero;
    scalar vol3 = 0;
    forAll(cFaces, i)
    {
        const scalar pyr3Vol = fa[i] & (fc[i] - cEst);
        c += pyr3Vol*(0.75*fc[i] + 0.25*cEst);
        vol3 += pyr3Vol;
    }

    if( Foam::mag(vol3) > VSMALL )
        c /= vol3;
    else
        c = cEst;
    v = vol3/3.0;
}


skewnessSmoother::localQuality skewnessSmoother::evaluate
(
    const labelList& cells,
    const labelList& faces,
    const scalar target,
    std::vector<label>* failedQuads
) const
{
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const pointFieldPMG& points = mesh_.points();

    localQuality q;

    std::unordered_map<label, point> centre;
    centre.reserve(2*cells.size() + faces.size());
    auto centreOf = [&](const label cellI) -> const point&
    {
        auto it = centre.find(cellI);
        if( it == centre.end() )
        {
            point c;
            scalar v;
            cellCentreAndVolume(cellI, c, v);
            it = centre.emplace(cellI, c).first;
        }
        return it->second;
    };

    forAll(cells, i)
    {
        point c;
        scalar v;
        cellCentreAndVolume(cells[i], c, v);
        if( !(v > 0) )
        {
            ++q.nInvalid;
            q.objective += 1e3;
        }
        centre.emplace(cells[i], c);
    }

    forAll(faces, i)
    {
        const label faceI = faces[i];
        point fc;
        vector fa;
        faceCentreAndArea(faceI, fc, fa);

        // inverted pyramids: counted, and penalised smoothly in the
        // objective so the gradient points towards fixing them
        const scalar scale = mag(fa)*Foam::sqrt(mag(fa)) + VSMALL;
        auto pyramid = [&](const scalar p3)
        {
            if( p3 <= 0 )
            {
                ++q.nInvalid;
                q.objective += 1e3*(1 - p3/scale);
            }
        };
        const point& ownCc = centreOf(owner[faceI]);
        pyramid(fa & (fc - ownCc));

        scalar skew;
        const label nei = neighbour[faceI];
        if( nei >= 0 )
        {
            const point& neiCc = centreOf(nei);
            pyramid(fa & (neiCc - fc));
            // A centre can cross a triangle without inverting the whole
            // pyramid. Both centres here belong to this exact trial.
            if( failedQuads && mesh_.faces()[faceI].size()==4
             && !localRepair::decomposes(mesh_.faces()[faceI],points,fc,ownCc,neiCc,true) )
                failedQuads->push_back(i);

            const vector d = neiCc - ownCc;
            const scalar ortho = (d & fa)/(mag(d)*mag(fa) + rootVSmall);
            const scalar nonOrth =
                Foam::acos(Foam::min(1.0, Foam::max(-1.0, ortho)))*180.0/M_PI;
            q.maxNonOrth = Foam::max(q.maxNonOrth, nonOrth);
            if( ortho < cos70 )
                ++q.nSevere;

            skew = faceSkewness(mesh_.faces()[faceI], points, fc, fa, ownCc, &neiCc);
        }
        else
        {
            skew = faceSkewness(mesh_.faces()[faceI], points, fc, fa, ownCc, nullptr);
        }

        if( !std::isfinite(skew) )
        {
            ++q.nInvalid;
            q.objective += 1e3;
            continue;
        }
        q.maxSkew = Foam::max(q.maxSkew, skew);
        // (a skewness of 1e40 on a degenerate cell overflowed here and stopped
        // the mesher: layers asked for on every patch, 2026-11-28)
        q.objective += Foam::pow(Foam::min(skew/target, scalar(1e30)), 8);
    }

    return q;
}


vector skewnessSmoother::flatBoundaryNormal(const label pointI) const
{
    const VRWGraph& pointFaces = mesh_.addressingData().pointFaces();
    const label nInternal = mesh_.nInternalFaces();

    vector sum = vector::zero;
    DynList<vector> normals;
    label patch = -1;
    for(label i = 0; i < pointFaces.sizeOfRow(pointI); ++i)
    {
        const label faceI = pointFaces(pointI, i);
        if( faceI < nInternal )
            continue;
        const label p = mesh_.faceIsInPatch(faceI);
        if( patch < 0 )
            patch = p;
        else if( p != patch )
            return vector::zero;
        point fc;
        vector a;
        faceCentreAndArea(faceI, fc, a);
        normals.append(a/(mag(a) + VSMALL));
        sum += a;
    }
    if( normals.size() == 0 )
        return vector::zero;

    const vector n = sum/(mag(sum) + VSMALL);
    const scalar cosTol = Foam::cos(1.0*M_PI/180.0);
    forAll(normals, i)
        if( (normals[i] & n) < cosTol )
            return vector::zero;
    return n;
}


labelList skewnessSmoother::layerColumn
(
    const label pointI,
    const vector& n
) const
{
    // cfMesh boundary face normals point out of the domain
    const VRWGraph& pointPoints = mesh_.addressingData().pointPoints();
    const pointFieldPMG& points = mesh_.points();

    DynList<label> column;
    label current = pointI;
    vector dir = -n;
    while( column.size() < 60 )
    {
        // shortest sideways edge (roughly perpendicular to the hair)
        scalar sideways = GREAT;
        for(label i = 0; i < pointPoints.sizeOfRow(current); ++i)
        {
            const vector e = points[pointPoints(current, i)] - points[current];
            if( Foam::mag(e & dir) < 0.5*mag(e) )
                sideways = Foam::min(sideways, mag(e));
        }

        label next = -1;
        scalar best = 0.8;
        for(label i = 0; i < pointPoints.sizeOfRow(current); ++i)
        {
            const label q = pointPoints(current, i);
            if( boundaryPoint_[q] )
                continue;
            const vector e = points[q] - points[current];
            const scalar len = mag(e);
            const scalar c = (e & dir)/(len + VSMALL);
            // a hair edge: along the normal and much shorter than the cell
            if( c > best && len < 0.2*sideways )
            {
                best = c;
                next = q;
            }
        }
        if( next < 0 )
            break;
        dir = points[next] - points[current];
        dir /= mag(dir) + VSMALL;
        column.append(next);
        current = next;
    }

    labelList result(column.size());
    forAll(column, i)
        result[i] = column[i];
    return result;
}


bool skewnessSmoother::improveGroup
(
    const labelList& group,
    const vector& n,
    const scalar target,
    const bool protectQuads
)
{
    const polyMeshGenAddressing& addr = mesh_.addressingData();
    const VRWGraph& pointCells = addr.pointCells();
    const VRWGraph& pointPoints = addr.pointPoints();
    const cellListPMG& cells = mesh_.cells();
    pointFieldPMG& points = mesh_.points();

    std::unordered_set<label> cellSet, groupSet(group.begin(), group.end());
    forAll(group, gI)
        for(label i = 0; i < pointCells.sizeOfRow(group[gI]); ++i)
            cellSet.insert(pointCells(group[gI], i));
    labelList localCells(cellSet.size());
    label k = 0;
    for(const label cellI : cellSet)
        localCells[k++] = cellI;

    std::unordered_set<label> faceSet;
    forAll(localCells, i)
    {
        const cell& c = cells[localCells[i]];
        forAll(c, fI)
            faceSet.insert(c[fI]);
    }
    labelList localFaces(faceSet.size());
    k = 0;
    for(const label faceI : faceSet)
        localFaces[k++] = faceI;

    // Step bound: the shortest edge that changes length in this move
    // (edges inside the group translate rigidly)
    scalar minEdge = GREAT;
    forAll(group, gI)
        for(label i = 0; i < pointPoints.sizeOfRow(group[gI]); ++i)
        {
            const label q = pointPoints(group[gI], i);
            if( !groupSet.count(q) )
                minEdge = Foam::min(minEdge, mag(points[q] - points[group[gI]]));
        }
    // (an edge so short that a ten-thousandth of it is lost beside the coordinates has no slope to measure: the
    // difference below was divided by it and stopped the program)
    if( minEdge >= GREAT || !(1e-4*minEdge > SMALL*(minEdge + mag(points[group[0]]))) )
        return false;

    pointField original(group.size());
    forAll(group, gI)
        original[gI] = points[group[gI]];
    auto displace = [&](const vector& delta)
    {
        forAll(group, gI)
            points[group[gI]] = original[gI] + delta;
    };
    const tensor project = (mag(n) > 0) ? tensor(I - sqr(n)) : tensor(I);

    std::vector<label> oldQuads, newQuads;
    const localQuality before = evaluate(localCells, localFaces, target, protectQuads ? &oldQuads : nullptr);
    auto acceptable = [&](const localQuality& after)
    {
        if( after.nInvalid < before.nInvalid )
            return
                after.maxSkew <= Foam::max(before.maxSkew, target) + 1e-9
             && after.maxNonOrth <= Foam::max(before.maxNonOrth, 70.0);
        return
            after.nInvalid == before.nInvalid
         && after.objective < before.objective*(1 - 1e-6)
         && after.maxSkew <= before.maxSkew + 1e-9
         && after.nSevere <= before.nSevere
         && after.maxNonOrth <= Foam::max(before.maxNonOrth, 70.0);
    };

    // Finite-difference gradient of the objective
    const scalar h = 1e-4*minEdge;
    vector grad = vector::zero;
    for(direction dir = 0; dir < 3; ++dir)
    {
        vector delta = vector::zero;
        delta[dir] = h;
        displace(delta);
        const scalar fp = evaluate(localCells, localFaces, target).objective;
        displace(-delta);
        const scalar fm = evaluate(localCells, localFaces, target).objective;
        grad[dir] = (fp - fm)/(2*h);
    }
    grad = project & grad;
    displace(vector::zero);

    if( !(mag(grad) > VSMALL) || !std::isfinite(mag(grad)) )
        return false;

    // Backtracking line search, longest step a quarter of the shortest edge
    const vector dir = -grad/mag(grad);
    scalar step = 0.25*minEdge;
    for(label trial = 0; trial < 12; ++trial, step *= 0.5)
    {
        displace(step*dir);
        newQuads.clear();
        if( acceptable(evaluate(localCells, localFaces, target, protectQuads ? &newQuads : nullptr)) )
        {
            // Compare positions in the same local face list, in scan
            // order. Never trade one failed shared quad for a new one.
            if( protectQuads && !std::includes(oldQuads.begin(),oldQuads.end(),newQuads.begin(),newQuads.end()) )
            {
                # ifdef USE_OMP
                # pragma omp atomic
                # endif
                ++quadBacktracks_;
                continue;
            }
            # ifdef USE_OMP
            # pragma omp critical(skewnessOriginal)
            # endif
            forAll(group, gI)
                original_.emplace(group[gI], original[gI]);
            return true;
        }
    }

    displace(vector::zero);
    return false;
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

label skewnessSmoother::smooth
(
    const scalar target, const label maxSweeps, const bool protectQuads
)
{
    quadBacktracks_=0;
    const labelList& owner = mesh_.owner();
    const labelList& neighbour = mesh_.neighbour();
    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cells = mesh_.cells();

    // Skewness / inversion of one face with the current geometry. The
    // centre of every cell, kept until a point of the cell moves (a list
    // with a flag per cell: the same centres as a cache by cell label).
    const label nCells = cells.size();
    pointField centreCache(nCells);
    std::vector<char> centreKnown(nCells, 0);
    auto centreOf = [&](const label cellI) -> const point&
    {
        if( !centreKnown[cellI] )
        {
            scalar v;
            cellCentreAndVolume(cellI, centreCache[cellI], v);
            centreKnown[cellI] = 1;
        }
        return centreCache[cellI];
    };
    // (with every centre known: reads only, safe on several threads)
    auto badnessOf = [&](const label faceI, auto&& centre) -> scalar
    {
        point fc; vector fa;
        faceCentreAndArea(faceI, fc, fa);
        const label nei = neighbour[faceI];
        const point& co = centre(owner[faceI]);
        const bool inverted =
            (fa & (fc - co)) <= 0 || (nei >= 0 && (fa & (centre(nei) - fc)) <= 0);
        if( inverted )
            return GREAT;   // repair these first
        return faceSkewness
        (
            faces[faceI], mesh_.points(), fc, fa, co,
            nei >= 0 ? &centre(nei) : nullptr
        );
    };
    auto badness = [&](const label faceI) -> scalar
    {
        return badnessOf(faceI, centreOf);
    };

    const int nThreads = threadBudget::requested();

    // Sweep 0: every face. Later sweeps: only faces whose geometry could
    // have changed (faces of cells touching moved points) and faces still bad.
    // (sweep 0 on the threads: each cell's centre, each face's badness; the
    // bad faces are then taken in face order)
    std::unordered_map<label, scalar> badFaces;
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 100)
        # endif
        for(label cellI = 0; cellI < nCells; ++cellI)
        {
            scalar v;
            cellCentreAndVolume(cellI, centreCache[cellI], v);
            centreKnown[cellI] = 1;
        }
        auto knownCentre = [&](const label cellI) -> const point&
        {
            return centreCache[cellI];
        };
        std::vector<scalar> b(faces.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThreads) schedule(static, 4096)
        # endif
        for(label faceI = 0; faceI < faces.size(); ++faceI)
            b[faceI] = badnessOf(faceI, knownCentre);
        forAll(faces, faceI)
            if( b[faceI] > target )
                badFaces[faceI] = b[faceI];
    }

    // Columns of boundary-layer points over flat wall points (built once;
    // topology does not change while smoothing). Each point's normal and
    // column on the threads (reads only), the maps filled in point order.
    std::unordered_map<label, label> columnBase;
    std::unordered_map<label, std::pair<vector, labelList>> columns;
    {
        mesh_.addressingData().pointFaces();
        mesh_.addressingData().pointPoints();
        const label nPts = boundaryPoint_.size();
        List<vector> normalOf(nPts, vector::zero);
        List<labelList> columnOf(nPts);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThreads) schedule(dynamic, 256)
        # endif
        for(label pointI = 0; pointI < nPts; ++pointI)
        {
            if( !boundaryPoint_[pointI] )
                continue;
            const vector n = flatBoundaryNormal(pointI);
            if( mag(n) < 0.5 )
                continue;
            normalOf[pointI] = n;
            columnOf[pointI] = layerColumn(pointI, n);
        }
        forAll(boundaryPoint_, pointI)
        {
            if( !boundaryPoint_[pointI] )
                continue;
            const vector& n = normalOf[pointI];
            if( mag(n) < 0.5 )
                continue;
            labelList group(1, label(pointI));
            group.append(columnOf[pointI]);
            forAll(group, i)
                columnBase[group[i]] = pointI;
            columns.emplace(pointI, std::make_pair(n, group));
        }
    }

    const VRWGraph& cellPoints = mesh_.addressingData().cellPoints();
    const VRWGraph& pointCells = mesh_.addressingData().pointCells();
    label nMoved = 0;

    for(label sweep = 0; sweep < maxSweeps && !badFaces.empty(); ++sweep)
    {
        std::vector<std::pair<scalar, label>> bad;
        for(const auto& bf : badFaces)
            bad.emplace_back(bf.second, bf.first);

        // Points of the cells next to bad faces, worst faces first
        std::sort(bad.rbegin(), bad.rend());
        std::vector<label> candidates;
        std::unordered_set<label> seen;
        for(const auto& b : bad)
            for(const label cellI : {owner[b.second], neighbour[b.second]})
            {
                if( cellI < 0 )
                    continue;
                for(label i = 0; i < cellPoints.sizeOfRow(cellI); ++i)
                    if( seen.insert(cellPoints(cellI, i)).second )
                        candidates.push_back(cellPoints(cellI, i));
            }

        // Wall columns whose points are candidates
        std::vector<label> walls;
        std::unordered_set<label> wallSeen;
        for(const label pointI : candidates)
        {
            auto it = columnBase.find(pointI);
            if( it != columnBase.end() && wallSeen.insert(it->second).second )
                walls.push_back(it->second);
        }

        // The wall columns, then the inner points: each as soon as those before it that touch the same cells
        // are done.
        const label nWalls = walls.size();
        std::vector<label> inner;
        for(const label pointI : candidates)
            if( !boundaryPoint_[pointI] ) inner.push_back(pointI);
        std::vector<char> moved(nWalls + inner.size(), 0);
        inTurn
        (
            moved.size(),
            [&](const label i, const auto& add)
            {
                auto cellsOf = [&](const label pointI)
                {
                    for(label k = 0; k < pointCells.sizeOfRow(pointI); ++k)
                    {
                        const label cellI = pointCells(pointI, k);
                        add(cellI, true);
                        const cell& c = cells[cellI];
                        forAll(c, fI)
                        {
                            const label other = owner[c[fI]] == cellI ? neighbour[c[fI]] : owner[c[fI]];
                            if( other >= 0 ) add(other, false);
                        }
                    }
                };
                if( i >= nWalls ) return cellsOf(inner[i - nWalls]);
                const labelList& column = columns.at(walls[i]).second;
                forAll(column, k) cellsOf(column[k]);
            },
            [&](const label i, const int)
            {
                if( i >= nWalls )
                {
                    moved[i] = improveGroup(labelList(1, inner[i - nWalls]), vector::zero, target, protectQuads);
                    return;
                }
                const auto& col = columns.at(walls[i]);
                moved[i] = improveGroup(col.second, col.first, target, protectQuads);
            }
        );

        std::vector<label> movedNow;
        label movedThisSweep = 0, slidThisSweep = 0;
        for(label i = 0; i < label(moved.size()); ++i)
        {
            if( !moved[i] ) continue;
            if( i >= nWalls )
            {
                ++movedThisSweep;
                movedNow.push_back(inner[i - nWalls]);
                continue;
            }
            ++slidThisSweep;
            const labelList& column = columns.at(walls[i]).second;
            forAll(column, k) movedNow.push_back(column[k]);
        }
        movedThisSweep += slidThisSweep;

        Info<< "Skewness smoothing sweep " << sweep << ": " << label(bad.size())
            << " faces above " << target << ", worst " << bad.front().first
            << ", moved " << movedThisSweep << " of " << label(candidates.size())
            << " points (" << slidThisSweep << " wall columns slid)" << endl;

        nMoved += movedThisSweep;
        if( movedThisSweep == 0 )
            break;

        // Update the bad set locally: cells touching moved points changed
        std::unordered_set<label> dirtyCells, recheck;
        for(const label p : movedNow)
        {
            movedPoints_.insert(p);
            for(label i = 0; i < pointCells.sizeOfRow(p); ++i)
                dirtyCells.insert(pointCells(p, i));
        }
        for(const label cellI : dirtyCells)
        {
            centreKnown[cellI] = 0;
            forAll(cells[cellI], i)
                recheck.insert(cells[cellI][i]);
        }
        for(const auto& bf : badFaces)
            recheck.insert(bf.first);
        for(const label faceI : recheck)
        {
            const scalar b = badness(faceI);
            if( b > target )
                badFaces[faceI] = b;
            else
                badFaces.erase(faceI);
        }
    }

    mesh_.clearAddressingData();
    if( quadBacktracks_ )
        Info<< "Shared quadrilateral protection: " << quadBacktracks_
            << " proposed point moves shortened or rejected" << endl;
    return nMoved;
}

} // End namespace Foam
