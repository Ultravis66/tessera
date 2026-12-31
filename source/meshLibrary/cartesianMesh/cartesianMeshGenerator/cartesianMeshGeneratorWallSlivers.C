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

Description
    Slivers of wall faces. Where layers end at a cell that keeps no layers,
    the ends of thin layers are faces of that cell: strips far thinner than
    the cell, in the plane of the wall face next to them. checkMesh finds
    them skewed, however good the cell is. They are joined to that face.

\*---------------------------------------------------------------------------*/

#include "cartesianMeshGenerator.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "parallelLists.H"
#include "threadBudget.H"

#include <map>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

namespace
{

//- the skewness of a wall face as OpenFOAM measures it, with the centre of its cell
scalar wallSkewness(const face& f, const pointField& p, const point& cellCentre)
{
    const vector a = f.area(p);
    const scalar magA = mag(a);
    if( !(magA > VSMALL) ) return GREAT;
    const point c = f.centre(p);
    const vector n = a/magA, off = c - cellCentre;
    if( !((off & n) > 0) ) return GREAT;
    const vector along = off - (off & n)*n;
    const vector dir = along/(mag(along) + ROOTVSMALL);
    scalar size = 0.4*(off & n) + ROOTVSMALL;
    forAll(f, i) size = Foam::max(size, mag(dir & (p[f[i]] - c)));
    return mag(along)/size;
}

//- g with f joined to it along the one row of edges they share; empty: they share none, or more than one
face joined(const face& g, const face& f)
{
    const label ng = g.size(), nf = f.size();
    // (the two run round their cell the same way, so they pass a shared edge in opposite directions)
    std::vector<char> shared(ng, 0);
    label nShared = 0, last = -1;
    for(label i = 0; i < ng; ++i)
    {
        const label at = f.which(g.nextLabel(i));
        if( at >= 0 && f.nextLabel(at) == g[i] ) { shared[i] = 1; ++nShared; }
    }
    if( !nShared || nShared >= ng || nShared >= nf ) return face();
    for(label i = 0; i < ng; ++i)
        if( shared[i] && !shared[(i + 1)%ng] )
        {
            if( last >= 0 ) return face();
            last = i;
        }

    // from the end of the row round g to its start, then round f back to the end
    DynList<label, 32> pts;
    const label from = (last + 1)%ng;
    for(label k = 0; k <= ng - nShared; ++k) pts.append(g[(from + k)%ng]);
    label at = f.which(pts[pts.size() - 1]);
    for(label k = 1; k < nf - nShared; ++k) pts.append(f[(at + k)%nf]);

    face r(pts.size());
    forAll(r, i)
    {
        r[i] = pts[i];
        for(label j = 0; j < i; ++j) if( r[j] == r[i] ) return face();
    }
    return r;
}

} // End anonymous namespace

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

label cartesianMeshGenerator::joinWallSlivers(const scalar target)
{
    if( !mesh_.boundaries().size() ) return 0;

    const pointField& points = mesh_.points();
    const labelList& owner = mesh_.owner();
    const label start = mesh_.boundaries()[0].patchStart();
    label nWall = 0;
    forAll(mesh_.boundaries(), patchI) nWall += mesh_.boundaries()[patchI].patchSize();

    // (walls and open patches only: a symmetry plane or one half of a pair keeps its faces)
    std::vector<char> plain(mesh_.boundaries().size(), 0);
    forAll(mesh_.boundaries(), patchI)
    {
        const word& type = mesh_.boundaries()[patchI].patchType();
        plain[patchI] = type == "wall" || type == "patch" || type == "empty";
    }

    const vectorField& centres = mesh_.addressingData().cellCentres();
    std::vector<label> cellsWith;
    gatherInOrder<label>(nWall, cellsWith, [&](const label i, std::vector<label>& mine)
    {
        const label faceI = start + i;
        if( wallSkewness(mesh_.faces()[faceI], points, centres[owner[faceI]]) > target ) mine.push_back(owner[faceI]);
    });
    std::sort(cellsWith.begin(), cellsWith.end());
    cellsWith.erase(std::unique(cellsWith.begin(), cellsWith.end()), cellsWith.end());
    if( cellsWith.empty() ) return 0;

    // What each cell gives: its wall faces that change; no points: joined to another.
    typedef std::map<label, face> changes;
    std::vector<changes> changed(cellsWith.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 1) if( cellsWith.size() > 32 )
    # endif
    for(label i = 0; i < label(cellsWith.size()); ++i)
    {
        const point& centre = centres[cellsWith[i]];
        std::map<label, face> walls;
        const cell& c = mesh_.cells()[cellsWith[i]];
        forAll(c, cfI)
            if( c[cfI] >= start && plain[mesh_.faceIsInPatch(c[cfI])] ) walls[c[cfI]] = mesh_.faces()[c[cfI]];

        for(bool again = true; again; )
        {
            again = false;
            // the smallest skewed one that can be joined
            std::vector<std::pair<scalar, label>> bad;
            for(const auto& w : walls)
                if( w.second.size() && wallSkewness(w.second, points, centre) > target )
                    bad.push_back(std::make_pair(mag(w.second.area(points)), w.first));
            std::sort(bad.begin(), bad.end());
            for(const auto& b : bad)
            {
                const face& f = walls[b.second];
                label into = -1;
                face best;
                scalar bestSkewness = GREAT;
                for(const auto& w : walls)
                {
                    if( w.first == b.second || !w.second.size() ) continue;
                    const vector a = w.second.area(points);
                    const scalar area = mag(a);
                    if( !(area > b.first) ) continue;
                    // in the plane of the other face; a strip of another patch only if it is next to nothing
                    if( b.first > 0.02*area && mesh_.faceIsInPatch(w.first) != mesh_.faceIsInPatch(b.second) ) continue;
                    if( !((f.area(points) & a) > 0.5*b.first*area) ) continue;
                    const point x = w.second.centre(points);
                    scalar off = 0;
                    forAll(f, pI) off = Foam::max(off, mag((points[f[pI]] - x) & a)/area);
                    if( off > 0.002*Foam::sqrt(area) ) continue;

                    const face both = joined(w.second, f);
                    if( !both.size() ) continue;
                    const scalar s = wallSkewness(both, points, centre);
                    if( s < bestSkewness && s <= Foam::max(target, wallSkewness(w.second, points, centre)) )
                    {
                        bestSkewness = s;
                        into = w.first;
                        best = both;
                    }
                }
                if( into < 0 ) continue;
                walls[into] = best;
                walls[b.second] = face();
                changed[i][into] = best;
                changed[i][b.second] = face();
                again = true;
                break;
            }
        }
    }

    polyMeshGenModifier meshModifier(mesh_);
    faceListPMG& faces = meshModifier.facesAccess();
    boolList removeFace(faces.size(), false);
    label nJoined = 0;
    for(const changes& ch : changed)
        for(const auto& f : ch)
        {
            if( f.second.size() ) { faces[f.first] = f.second; continue; }
            removeFace[f.first] = true;
            ++nJoined;
        }
    if( !nJoined ) return 0;

    meshModifier.removeFaces(removeFace);
    mesh_.clearAddressingData();
    Info<< "Slivers of wall faces: " << nJoined << " joined to the wall face beside them, in "
        << label(std::count_if(changed.begin(), changed.end(), [](const changes& c) { return !c.empty(); }))
        << " cells" << endl;
    return nJoined;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
