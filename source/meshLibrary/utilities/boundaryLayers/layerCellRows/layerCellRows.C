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

#include "layerCellRows.H"
#include "polyMeshGenAddressing.H"
#include "meshSurfaceEngine.H"
#include "meshSurfacePartitioner.H"
#include "detectBoundaryLayers.H"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

// * * * * * * * * * * * * * * * Local functions * * * * * * * * * * * * * * //

namespace
{

//- candidates kept per point: the nearest hair ends
const label nCand = 3;

//- volume of a cell and the smallest of its face-centre tetrahedra, both
//- about the mean of its points, for the given point positions
void cellMeasure
(
    const polyMeshGen& mesh,
    const std::vector<point>& x,
    const VRWGraph& cellPoints,
    const label cellI,
    scalar& volume,
    scalar& minTet,
    label& nTets
)
{
    const faceListPMG& faces = mesh.faces();
    const labelList& owner = mesh.owner();
    const cell& c = mesh.cells()[cellI];

    point cc(vector::zero);
    forAllRow(cellPoints, cellI, i)
        cc += x[cellPoints(cellI, i)];
    cc /= scalar(cellPoints.sizeOfRow(cellI));

    volume = 0;
    minTet = GREAT;
    nTets = 0;
    forAll(c, fI)
    {
        const face& f = faces[c[fI]];
        point fc(vector::zero);
        forAll(f, i)
            fc += x[f[i]];
        fc /= scalar(f.size());
        const scalar sign = (owner[c[fI]] == cellI) ? 1.0 : -1.0;
        forAll(f, i)
        {
            const point& a = x[f[i]];
            const point& b = x[f.nextLabel(i)];
            const scalar v = sign*(((a - fc) ^ (b - fc)) & (fc - cc))/6.0;
            volume += v;
            minTet = Foam::min(minTet, v);
            ++nTets;
        }
    }
}

//- a cell as checkMesh sees it: its volume is positive and every face
//- lies on its own side of the cell's centre (no pyramid from the centre
//- to a face has a negative volume)
bool cellSound
(
    const polyMeshGen& mesh,
    const std::vector<point>& x,
    const label cellI
)
{
    const faceListPMG& faces = mesh.faces();
    const labelList& owner = mesh.owner();
    const cell& c = mesh.cells()[cellI];

    DynList<point> fc;
    DynList<vector> fa;
    point est(vector::zero);
    forAll(c, fI)
    {
        const face& f = faces[c[fI]];
        point m(vector::zero);
        forAll(f, i)
            m += x[f[i]];
        m /= scalar(f.size());
        vector a(vector::zero);
        point ctr(vector::zero);
        scalar sumA = 0;
        forAll(f, i)
        {
            const vector t = 0.5*((x[f[i]] - m) ^ (x[f.nextLabel(i)] - m));
            const scalar mt = mag(t);
            a += t;
            ctr += mt*(x[f[i]] + x[f.nextLabel(i)] + m)/3.0;
            sumA += mt;
        }
        fc.append(sumA > VSMALL ? point(ctr/sumA) : m);
        fa.append(owner[c[fI]] == cellI ? a : vector(-a));
        est += fc[fI];
    }
    est /= scalar(c.size());
    // the centre: the pyramids' centres weighted by their volumes
    point ctr(vector::zero);
    scalar vol = 0;
    forAll(c, fI)
    {
        const scalar pv = (fa[fI] & (fc[fI] - est))/3.0;
        ctr += pv*(0.75*fc[fI] + 0.25*est);
        vol += pv;
    }
    if( vol <= VSMALL )
        return false;
    ctr /= vol;
    forAll(c, fI)
        if( (fa[fI] & (fc[fI] - ctr)) <= 0 )
            return false;
    return true;
}

} // End anonymous namespace

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

layerCellRows::layerCellRows(polyMeshGen& mesh, const dictionary& meshDict)
:
    mesh_(mesh),
    meshDict_(meshDict),
    rows_(rowsAsked(meshDict)),
    share_(0.5),
    slope_(0.3),
    layerScale_(NULL)
{}

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

label layerCellRows::rowsAsked(const dictionary& meshDict)
{
    if( !meshDict.isDict("boundaryLayers") )
        return 1;
    const label rows =
        meshDict.subDict("boundaryLayers").lookupOrDefault<label>
        (
            "layerCellRows",
            1
        );
    if( rows < 1 )
        FatalErrorIn("label layerCellRows::rowsAsked(const dictionary&)")
            << "boundaryLayers/layerCellRows " << rows
            << ": the number of cell rows is 1 or more" << exit(FatalError);
    return rows;
}

label layerCellRows::apply(const bool afterCreation)
{
    // (no layers asked for: nothing to mend or to thicken)
    if( !meshDict_.isDict("boundaryLayers") )
        return 0;

    pointFieldPMG& points = mesh_.points();
    const label nPoints = points.size();
    const label nCells = mesh_.cells().size();

    // ------------------------------------------------------------------
    // the sheet: its hairs, from the wall points to its inner side
    // ------------------------------------------------------------------
    meshSurfaceEngine mse(mesh_);
    meshSurfacePartitioner mPart(mse);
    const labelList& bPoints = mse.boundaryPoints();
    const labelList& bp = mse.bp();
    const faceList::subList& bFaces = mse.boundaryFaces();
    const labelList& facePatch = mse.boundaryFacePatches();
    const labelList& faceOwner = mse.faceOwners();
    const VRWGraph& pPatches = mPart.pointPatches();
    const label nPatches = mesh_.boundaries().size();

    // ------------------------------------------------------------------
    // the stack asked for on every patch
    // ------------------------------------------------------------------
    scalarList asked(nPatches, GREAT);
    boolList wantsLayers(nPatches, false);
    // (number of layers, ratio and first-cell cap asked per patch)
    labelList nAsked(nPatches, 1);
    scalarList ratioAsked(nPatches, 1.0), firstAsked(nPatches, GREAT);
    {
        const dictionary& bl = meshDict_.subDict("boundaryLayers");
        labelList n(nPatches, bl.lookupOrDefault<label>("nLayers", 1));
        scalarList r
        (
            nPatches,
            bl.lookupOrDefault<scalar>("thicknessRatio", 1.0)
        );
        scalarList first
        (
            nPatches,
            bl.lookupOrDefault<scalar>("maxFirstLayerThickness", GREAT)
        );
        if( bl.isDict("patchBoundaryLayers") )
        {
            const dictionary& pbl = bl.subDict("patchBoundaryLayers");
            const wordList names = pbl.toc();
            forAll(names, i)
            {
                if( !pbl.isDict(names[i]) )
                    continue;
                const dictionary& pd = pbl.subDict(names[i]);
                const labelList ids = mesh_.findPatches(names[i]);
                forAll(ids, j)
                {
                    const label patchI = ids[j];
                    if( patchI < 0 || patchI >= nPatches )
                        continue;
                    pd.readIfPresent("nLayers", n[patchI]);
                    pd.readIfPresent("thicknessRatio", r[patchI]);
                    pd.readIfPresent("maxFirstLayerThickness", first[patchI]);
                }
            }
        }
        forAll(asked, patchI)
        {
            // (the patches whose sheet is split, as the split itself has it)
            wantsLayers[patchI] = n[patchI] > 1;
            nAsked[patchI] = n[patchI];
            ratioAsked[patchI] = r[patchI];
            firstAsked[patchI] = first[patchI];
            if( first[patchI] > 0.5*GREAT )
                continue;
            const label nl = Foam::max(n[patchI], label(1));
            asked[patchI] =
                mag(r[patchI] - 1) < 1e-6
              ? first[patchI]*nl
              : first[patchI]*(Foam::pow(r[patchI], nl) - 1)/(r[patchI] - 1);
        }
    }

    const detectBoundaryLayers dbl(mPart, false, wantsLayers);
    const edgeLongList& hairEdges = dbl.hairEdges();
    const VRWGraph& hairsAtBp = dbl.hairEdgesAtBndPoint();
    const labelList& faceInLayer = dbl.faceInLayer();
    const label nHairs = hairEdges.size();
    if( nHairs == 0 )
    {
        Info<< "Layer rows: no layer sheet found; nothing is made thicker"
            << endl;
        return 0;
    }

    const polyMeshGenAddressing& addr = mesh_.addressingData();
    const VRWGraph& pointCells = addr.pointCells();
    const VRWGraph& pointPoints = addr.pointPoints();
    const VRWGraph& cellPoints = addr.cellPoints();
    const scalarField& cellVolumes = addr.cellVolumes();

    std::vector<point> x0(nPoints);
    forAll(points, pI)
        x0[pI] = points[pI];
    // (as the mesh came: x0 is changed below where the sheet is taken back)
    const std::vector<point> xCame(x0);

    // ------------------------------------------------------------------
    // flat boundary patches: points on them may move within the plane
    // ------------------------------------------------------------------
    std::vector<char> flatPatch(nPatches, 0);
    std::vector<vector> patchNormal(nPatches, vector::zero);
    {
        std::vector<vector> sumA(nPatches, vector::zero);
        std::vector<scalar> sumMag(nPatches, 0);
        std::vector<point> anyPoint(nPatches, point::zero);
        std::vector<char> seen(nPatches, 0);
        point bbMin(GREAT, GREAT, GREAT), bbMax(-GREAT, -GREAT, -GREAT);
        forAll(bFaces, bfI)
        {
            const face& f = bFaces[bfI];
            const label patchI = facePatch[bfI];
            vector a(vector::zero);
            for(label i=1;i<f.size()-1;++i)
                a += (x0[f[i]] - x0[f[0]]) ^ (x0[f[i+1]] - x0[f[0]]);
            sumA[patchI] += a;
            sumMag[patchI] += mag(a);
            forAll(f, i)
            {
                bbMin = min(bbMin, x0[f[i]]);
                bbMax = max(bbMax, x0[f[i]]);
            }
            if( !seen[patchI] )
            {
                seen[patchI] = 1;
                anyPoint[patchI] = x0[f[0]];
            }
        }
        const scalar tol = 1e-6*mag(bbMax - bbMin);
        for(label patchI=0;patchI<nPatches;++patchI)
        {
            // the mean of the cosines of the faces' angles to the patch's
            // normal: 1.5e-6 under one is a spread of a tenth of a degree
            if
            (
                !seen[patchI]
             || mag(sumA[patchI]) < (1 - 1.5e-6)*sumMag[patchI]
            )
                continue;
            patchNormal[patchI] = sumA[patchI]/mag(sumA[patchI]);
            flatPatch[patchI] = 1;
        }
        forAll(bFaces, bfI)
        {
            const label patchI = facePatch[bfI];
            if( !flatPatch[patchI] )
                continue;
            const face& f = bFaces[bfI];
            forAll(f, i)
                if
                (
                    mag((x0[f[i]] - anyPoint[patchI]) & patchNormal[patchI])
                  > tol
                )
                {
                    flatPatch[patchI] = 0;
                    break;
                }
        }
    }

    // ------------------------------------------------------------------
    // the hairs
    // ------------------------------------------------------------------
    std::vector<label> root(nHairs), tip(nHairs);
    // a hair's height over the wall and the direction it grows in: the
    // normal of the wall faces its cells stand on, into the mesh. (The hair
    // itself leans, each one differently, once the mesh has been smoothed:
    // longer along itself, the sheet's inner side would come out ragged.)
    std::vector<scalar> d0(nHairs, 0);
    std::vector<vector> dir(nHairs, vector::zero);
    // what a point is: 0 inside the mesh, 1 a wall point under the sheet
    // (stays), 2 on a boundary and fixed, 3 moves in a plane, 4 on a line
    std::vector<char> kind(nPoints, 0);
    std::vector<vector> slide(bPoints.size(), vector::zero);
    forAll(bPoints, bpI)
    {
        const label pI = bPoints[bpI];
        kind[pI] = 2;
        DynList<vector> normals;
        bool allFlat = true;
        forAllRow(pPatches, bpI, i)
        {
            const label patchI = pPatches(bpI, i);
            if( !flatPatch[patchI] )
            {
                allFlat = false;
                break;
            }
            bool isNew = true;
            forAll(normals, j)
                if( mag(normals[j] ^ patchNormal[patchI]) < 0.05 )
                    isNew = false;
            if( isNew )
                normals.append(patchNormal[patchI]);
        }
        if( !allFlat || normals.size() == 0 || normals.size() > 2 )
            continue;
        if( normals.size() == 1 )
        {
            kind[pI] = 3;
            slide[bpI] = normals[0];
        }
        else
        {
            kind[pI] = 4;
            slide[bpI] = normals[0] ^ normals[1];
            slide[bpI] /= mag(slide[bpI]);
        }
    }
    // the sheet: the layer cells on the patches that ask for layers. (Every
    // cell with a boundary face and sides like a prism counts as a layer
    // cell for the detection: the cells on a far-field box as well.)
    std::vector<char> sheetFace(bFaces.size(), 0);
    forAll(bFaces, bfI)
        if( faceInLayer[bfI] >= 0 && wantsLayers[facePatch[bfI]] )
            sheetFace[bfI] = 1;
    for(label hI=0;hI<nHairs;++hI)
    {
        root[hI] = hairEdges[hI].start();
        tip[hI] = hairEdges[hI].end();
    }

    // the sheet's cells
    std::vector<char> sheetCell(nCells, 0);
    forAll(bFaces, bfI)
        if( sheetFace[bfI] )
            sheetCell[faceOwner[bfI]] = 1;

    // the hair of a sheet cell at a wall point
    auto hairInCell = [&](const label pI, const label cellI) -> label
    {
        const label bpI = bp[pI];
        if( bpI < 0 )
            return -1;
        forAllRow(hairsAtBp, bpI, i)
        {
            const label hI = hairsAtBp(bpI, i);
            if( hI < 0 || hI >= nHairs || root[hI] != pI )
                continue;
            forAllRow(cellPoints, cellI, j)
                if( cellPoints(cellI, j) == tip[hI] )
                    return hI;
        }
        return -1;
    };

    // hairs next to each other on the wall (the sides of the sheet's cells)
    std::vector<std::pair<label, label> > pairs;
    std::vector<label> hairPatch(nHairs, -1);
    std::vector<scalar> hairAsked(nHairs, GREAT);
    forAll(bFaces, bfI)
    {
        if( !sheetFace[bfI] )
            continue;
        const face& f = bFaces[bfI];
        const label cellI = faceOwner[bfI];
        DynList<label> fh;
        forAll(f, i)
            fh.append(hairInCell(f[i], cellI));
        vector area(vector::zero);
        for(label i=1;i<f.size()-1;++i)
            area += (x0[f[i]] - x0[f[0]]) ^ (x0[f[i+1]] - x0[f[0]]);
        forAll(fh, i)
        {
            const label a = fh[i];
            const label b = fh[fh.fcIndex(i)];
            if( a < 0 )
                continue;
            hairPatch[a] = facePatch[bfI];
            hairAsked[a] = Foam::min(hairAsked[a], asked[facePatch[bfI]]);
            dir[a] -= area;
            if( b >= 0 && a != b )
            {
                pairs.push_back(std::make_pair(a, b));
                pairs.push_back(std::make_pair(b, a));
            }
        }
    }
    std::sort(pairs.begin(), pairs.end());
    pairs.erase(std::unique(pairs.begin(), pairs.end()), pairs.end());

    // ------------------------------------------------------------------
    // where the sheet has left a cell turned inside out, it is mended
    // ------------------------------------------------------------------
    // The mesh was sound before the layers. The layer generator gives every
    // wall point a hair, and the cells behind the wall now stand on the
    // hairs' tips: a cell turns inside out where a hair is longer than the
    // cell (or one of its faces) is large, or where its hairs differ by
    // more than that. Original cfMesh leaves these cells to the untangling
    // that follows (propeller with cut cells: 23 000 cells with a negative
    // volume after the layers, 4 after the untangling, and a tiny face
    // folded over that checkMesh reports as two open cells). On a cut-cell
    // mesh, whose cells and faces next to the wall can be much smaller than
    // the grid, the hairs at such a cell are halved right after the layers
    // are made, up to eight times: with hairs short enough the mesh is the
    // sound mesh it was. The same is done once more before the split (six
    // times), for what the untangling and the smoothing left. A cell that
    // shorter hairs do not mend was not the sheet's doing: its hairs are
    // put back.
    std::vector<char> takenBack(nHairs, 0);
    {
        std::vector<char> flag(nCells, 0);
        std::vector<std::pair<label, label> > hairAt;      // (point, hair)
        std::vector<vector> hairVec(nHairs, vector::zero);
        for(label hI=0;hI<nHairs;++hI)
        {
            if( hairPatch[hI] < 0 )
                continue;
            hairVec[hI] = x0[tip[hI]] - x0[root[hI]];
            hairAt.push_back(std::make_pair(root[hI], hI));
            hairAt.push_back(std::make_pair(tip[hI], hI));
            forAllRow(pointCells, tip[hI], i)
                flag[pointCells(tip[hI], i)] = 1;
            forAllRow(pointCells, root[hI], i)
                flag[pointCells(root[hI], i)] = 1;
        }
        std::sort(hairAt.begin(), hairAt.end());
        const std::vector<vector> hairCame(hairVec);
        std::vector<label> nearSheet;
        for(label cellI=0;cellI<nCells;++cellI)
            if( flag[cellI] )
                nearSheet.push_back(cellI);

        // the hairs at the points of a cell
        auto hairsOf = [&](const label cellI, std::vector<label>& hs)
        {
            hs.clear();
            forAllRow(cellPoints, cellI, j)
            {
                const label pI = cellPoints(cellI, j);
                std::vector<std::pair<label, label> >::const_iterator it =
                    std::lower_bound
                    (
                        hairAt.begin(),
                        hairAt.end(),
                        std::make_pair(pI, label(-1))
                    );
                for(;it!=hairAt.end() && it->first==pI;++it)
                    hs.push_back(it->second);
            }
            std::sort(hs.begin(), hs.end());
            hs.erase(std::unique(hs.begin(), hs.end()), hs.end());
        };
        // (a tip that is another hair's root moves with that hair: twice)
        auto place = [&]()
        {
            for(label pass=0;pass<2;++pass)
                for(label hI=0;hI<nHairs;++hI)
                    if( takenBack[hI] )
                        x0[tip[hI]] = x0[root[hI]] + hairVec[hI];
        };
        auto unsound = [&](std::vector<label>& bad)
        {
            bad.clear();
            for(size_t i=0;i<nearSheet.size();++i)
                if( !cellSound(mesh_, x0, nearSheet[i]) )
                    bad.push_back(nearSheet[i]);
        };

        std::vector<label> bad, hs;
        unsound(bad);
        const std::vector<label> badCame(bad);
        std::vector<char> wasBad(nCells, 0);
        for(size_t i=0;i<bad.size();++i)
            wasBad[bad[i]] = 1;

        const label nAttempts = afterCreation ? 8 : 6;
        for(label attempt=0;attempt<nAttempts && !bad.empty();++attempt)
        {
            std::vector<vector> next(hairVec);
            std::vector<char> changed(nHairs, 0);
            for(size_t i=0;i<bad.size();++i)
            {
                hairsOf(bad[i], hs);
                if( hs.empty() )
                    continue;
                for(size_t k=0;k<hs.size();++k)
                {
                    const label hI = hs[k];
                    next[hI] = 0.5*hairVec[hI];
                    changed[hI] = 1;
                }
            }
            for(label hI=0;hI<nHairs;++hI)
                if( changed[hI] )
                {
                    hairVec[hI] = next[hI];
                    takenBack[hI] = 1;
                }
            place();
            unsound(bad);
        }

        if( badCame.size() )
        {
            // put back: the hairs that stand at no cell that was mended,
            // and those at a cell that was sound and no longer is
            std::vector<char> isBad(nCells, 0), needed(nHairs, 0);
            for(size_t i=0;i<bad.size();++i)
                isBad[bad[i]] = 1;
            for(size_t i=0;i<badCame.size();++i)
                if( !isBad[badCame[i]] )
                {
                    hairsOf(badCame[i], hs);
                    for(size_t k=0;k<hs.size();++k)
                        needed[hs[k]] = 1;
                }
            for(label round=0;round<3;++round)
            {
                label nBack = 0;
                for(label hI=0;hI<nHairs;++hI)
                    if( takenBack[hI] && !needed[hI] )
                    {
                        hairVec[hI] = hairCame[hI];
                        ++nBack;
                    }
                place();
                for(label hI=0;hI<nHairs;++hI)
                    if( takenBack[hI] && !needed[hI] )
                        takenBack[hI] = 0;
                unsound(bad);
                bool broke = false;
                for(size_t i=0;i<bad.size();++i)
                {
                    if( wasBad[bad[i]] )
                        continue;
                    // a sound cell was broken: its hairs go back as well
                    hairsOf(bad[i], hs);
                    for(size_t k=0;k<hs.size();++k)
                        if( needed[hs[k]] )
                        {
                            needed[hs[k]] = 0;
                            broke = true;
                        }
                }
                if( !broke )
                    break;
                (void)nBack;
            }
            label nHairsChanged = 0, nMended = 0, nBroken = 0;
            for(label hI=0;hI<nHairs;++hI)
                if( takenBack[hI] )
                    ++nHairsChanged;
            std::fill(isBad.begin(), isBad.end(), 0);
            for(size_t i=0;i<bad.size();++i)
            {
                isBad[bad[i]] = 1;
                if( !wasBad[bad[i]] )
                    ++nBroken;
            }
            for(size_t i=0;i<badCame.size();++i)
                if( !isBad[badCame[i]] )
                    ++nMended;
            if( const char* name = std::getenv("CFMESH_ROWS_DEBUG") )
            {
                std::ofstream os
                (
                    (std::string(name) + (afterCreation ? ".mend0" : ".mend1")).c_str()
                );
                os << "x y z sheetCell wasBad points hairs longestNow longestCame\n";
                for(size_t i=0;i<bad.size();++i)
                {
                    const label cellI = bad[i];
                    point cc(vector::zero);
                    forAllRow(cellPoints, cellI, j)
                        cc += x0[cellPoints(cellI, j)];
                    cc /= scalar(cellPoints.sizeOfRow(cellI));
                    hairsOf(cellI, hs);
                    scalar now = 0, came = 0;
                    for(size_t k=0;k<hs.size();++k)
                    {
                        now = Foam::max(now, mag(hairVec[hs[k]]));
                        came = Foam::max(came, mag(hairCame[hs[k]]));
                    }
                    os << cc.x() << ' ' << cc.y() << ' ' << cc.z() << ' '
                       << label(sheetCell[cellI]) << ' '
                       << label(wasBad[cellI]) << ' '
                       << label(cellPoints.sizeOfRow(cellI)) << ' '
                       << label(hs.size()) << ' ' << now << ' ' << came << '\n';
                }
            }
            Info<< "Layer rows: " << label(badCame.size()) << " cells at the"
                << " layer sheet came turned inside out (a negative volume,"
                << " or a face on the wrong side of its cell); " << nMended
                << " are mended by shortening " << nHairsChanged << " hairs";
            if( nBroken )
                Info<< " (" << nBroken << " other cells suffered)";
            Info<< endl;
        }
    }

    // ------------------------------------------------------------------
    // how many layers the sheet can carry
    // ------------------------------------------------------------------
    // The split cuts the sheet into the number of layers asked for,
    // whatever its thickness: 40 layers at ratio 1.3 make a first cell of
    // 0.000008 of the sheet. Such cells have aspect ratios of 10^4 to 10^5
    // (checkMesh rejects above 1000), the repairs that follow spend minutes
    // merging them again, and the mesh fails at the end all the same. A
    // patch therefore gets at most the number of layers whose first cell
    // (from the ratio alone) is no thinner than 1/500 of the wall face's
    // width, or than the first cell asked for if that is thinner still:
    // a first cell the user asked for is made, however flat. One number per
    // patch (the tenth percentile of its faces'), so that neighbouring
    // faces are split alike.
    auto limitLayers = [&](const std::vector<point>& xNow)
    {
        patchLayerLimit_.setSize(nPatches);
        forAll(patchLayerLimit_, patchI)
            patchLayerLimit_[patchI] = nAsked[patchI];
        std::vector<std::vector<label> > caps(nPatches);
        // (faces whose first cell, as asked for, is flatter than 1/1000)
        labelList nFlat(nPatches, 0), nSheet(nPatches, 0);
        forAll(bFaces, bfI)
        {
            if( !sheetFace[bfI] )
                continue;
            const label patchI = facePatch[bfI];
            const face& f = bFaces[bfI];
            const label cellI = faceOwner[bfI];
            scalar thick = 0;
            label nh = 0;
            forAll(f, i)
            {
                const label hI = hairInCell(f[i], cellI);
                if( hI < 0 )
                    continue;
                thick += mag(xNow[tip[hI]] - xNow[root[hI]]);
                ++nh;
            }
            if( nh == 0 )
                continue;
            thick /= scalar(nh);
            vector area(vector::zero);
            for(label i=1;i<f.size()-1;++i)
                area += (xNow[f[i]] - xNow[f[0]]) ^ (xNow[f[i+1]] - xNow[f[0]]);
            const scalar width = Foam::sqrt(0.5*mag(area));
            const scalar least =
                Foam::min(firstAsked[patchI], width/500.0);
            const scalar ratio = ratioAsked[patchI];
            label cap = nAsked[patchI];
            for(;cap>1;--cap)
            {
                const scalar firstCell =
                    mag(ratio - 1) < 1e-6
                  ? thick/scalar(cap)
                  : thick*(ratio - 1)/(Foam::pow(ratio, cap) - 1);
                if( firstCell >= least )
                    break;
            }
            caps[patchI].push_back(cap);
            ++nSheet[patchI];
            if( firstAsked[patchI] < width/1000.0 )
                ++nFlat[patchI];
        }
        for(label patchI=0;patchI<nPatches;++patchI)
        {
            std::vector<label>& c = caps[patchI];
            if( c.empty() )
                continue;
            if( 2*nFlat[patchI] > nSheet[patchI] )
                Info<< "Layer rows: patch "
                    << mesh_.boundaries()[patchI].patchName() << ": the first"
                    << " cell asked for (" << firstAsked[patchI] << ") is"
                    << " thinner than 1/1000 of the wall faces' width. It is"
                    << " made as asked; checkMesh will report a high aspect"
                    << " ratio for these cells" << endl;
            std::sort(c.begin(), c.end());
            const label limit = c[c.size()/10];
            if( limit < nAsked[patchI] )
            {
                patchLayerLimit_[patchI] = limit;
                Info<< "Layer rows: patch "
                    << mesh_.boundaries()[patchI].patchName() << " asks for "
                    << nAsked[patchI] << " layers at ratio "
                    << ratioAsked[patchI] << "; its layer sheet can carry "
                    << limit << " (more would make first cells thinner than"
                    << " 1/500 of the wall faces' width, an aspect ratio"
                    << " checkMesh rejects): " << limit << " layers are made"
                    << endl;
            }
        }
    };

    if( rows_ < 2 || afterCreation )
    {
        if( !afterCreation )
            limitLayers(x0);
        // the sheet keeps its thickness: only what was taken back moves
        // (only the points this step knows it moved are looked at: the
        // point list can hold points no cell uses, with any numbers in
        // them, and arithmetic on those stopped the mesher on OpenFOAM 13)
        label nMoved = 0;
        for(label hI=0;hI<nHairs;++hI)
            if( takenBack[hI] )
            {
                points[tip[hI]] = x0[tip[hI]];
                ++nMoved;
            }
        mesh_.clearAddressingData();
        return nMoved;
    }

    // a hair takes part if a cell of the sheet stands on it. A tip that is
    // the root of another hair (two sheets crossing at an edge between two
    // patches) stays a point that moves.
    std::vector<char> isRoot(nPoints, 0), isTip(nPoints, 0);
    // (a hair that leans more than 75 degrees from the wall's normal, or
    // into the wall, is left as it is)
    std::vector<char> usable(nHairs, 0);
    for(label hI=0;hI<nHairs;++hI)
        if( hairPatch[hI] >= 0 )
        {
            isRoot[root[hI]] = 1;
            isTip[tip[hI]] = 1;
            const vector v = x0[tip[hI]] - x0[root[hI]];
            const scalar m = mag(dir[hI]);
            if( m < VSMALL )
                continue;
            dir[hI] /= m;
            d0[hI] = Foam::max(scalar(0), v & dir[hI]);
            usable[hI] = d0[hI] > 0.26*mag(v) && d0[hI] > VSMALL;
        }
    for(label pI=0;pI<nPoints;++pI)
        if( isRoot[pI] && !isTip[pI] )
            kind[pI] = 1;
    std::vector<label> nbStart(nHairs + 1, 0);
    for(size_t i=0;i<pairs.size();++i)
        ++nbStart[pairs[i].first + 1];
    for(label hI=0;hI<nHairs;++hI)
        nbStart[hI+1] += nbStart[hI];
    std::vector<label> nb(pairs.size());
    std::vector<scalar> nbLen(pairs.size());
    for(size_t i=0;i<pairs.size();++i)
    {
        nb[i] = pairs[i].second;
        nbLen[i] = mag(x0[root[pairs[i].first]] - x0[root[pairs[i].second]]);
    }

    // ------------------------------------------------------------------
    // the size of the cells behind every hair, and the length it may have
    // ------------------------------------------------------------------
    std::vector<scalar> rowSize(nHairs, 0);
    {
        // per point, the largest cell behind the sheet that it belongs to
        std::vector<scalar> atPoint(nPoints, 0);
        for(label cellI=0;cellI<nCells;++cellI)
        {
            if( sheetCell[cellI] || cellVolumes[cellI] <= 0 )
                continue;
            const scalar s = Foam::cbrt(cellVolumes[cellI]);
            forAllRow(cellPoints, cellI, i)
            {
                scalar& a = atPoint[cellPoints(cellI, i)];
                a = Foam::max(a, s);
            }
        }
        // the cells at a hair's tip are often pieces clipped by the wall:
        // the points next to the tip reach whole cells
        for(label hI=0;hI<nHairs;++hI)
        {
            if( hairPatch[hI] < 0 )
                continue;
            rowSize[hI] = atPoint[tip[hI]];
            forAllRow(pointPoints, tip[hI], i)
                rowSize[hI] =
                    Foam::max(rowSize[hI], atPoint[pointPoints(tip[hI], i)]);
        }
    }

    // The sheet's height today is uneven from hair to hair (on a snapped
    // mesh along an oblique wall its inner side is a staircase, and the
    // cells behind it have most of their corners on it). The hairs of a
    // neighbourhood therefore all grow by the same amount, the one that
    // takes their mean height to the height wanted: the inner side moves as
    // it is, and the cells behind it are not pressed flat.
    std::vector<scalar> around(d0);
    for(label sweep=0;sweep<2;++sweep)
    {
        const std::vector<scalar> prev(around);
        for(label hI=0;hI<nHairs;++hI)
        {
            if( nbStart[hI] == nbStart[hI+1] )
                continue;
            scalar sum = prev[hI];
            for(label i=nbStart[hI];i<nbStart[hI+1];++i)
                sum += prev[nb[i]];
            around[hI] = sum/scalar(nbStart[hI+1] - nbStart[hI] + 1);
        }
    }

    // room: how much a hair may grow; grow: how much it does
    std::vector<scalar> room(nHairs, 0), grow(nHairs, 0);
    for(label hI=0;hI<nHairs;++hI)
    {
        if
        (
            hairPatch[hI] < 0
         || !usable[hI]
         || takenBack[hI]
         || rowSize[hI] <= 0
         || kind[tip[hI]] == 2
        )
            continue;
        // where the layer generator took the sheet down (the ends of the
        // layers, gaps, junctions) the thicker sheet comes down with it
        scalar scale = 1;
        if( layerScale_ )
        {
            const Map<scalar>::const_iterator it =
                layerScale_->find(root[hI]);
            if( it != layerScale_->end() )
                scale = Foam::min(scalar(1), Foam::max(scalar(0), it()));
        }
        room[hI] =
            Foam::max
            (
                scalar(0),
                Foam::min(hairAsked[hI], share_*rows_*rowSize[hI])*scale
              - around[hI]
            );
    }

    // ------------------------------------------------------------------
    // the hair ends: the points that carry the sheet's inner side
    // ------------------------------------------------------------------
    std::vector<label> endOf(nPoints, -1);
    std::vector<label> endPoint;
    std::vector<label> ehStart(1, 0), eh;
    {
        std::vector<std::pair<label, label> > byTip;
        for(label hI=0;hI<nHairs;++hI)
            if( hairPatch[hI] >= 0 )
                byTip.push_back(std::make_pair(tip[hI], hI));
        std::sort(byTip.begin(), byTip.end());
        for(size_t i=0;i<byTip.size();++i)
        {
            if( i == 0 || byTip[i].first != byTip[i-1].first )
            {
                if( i > 0 )
                    ehStart.push_back(label(eh.size()));
                endOf[byTip[i].first] = label(endPoint.size());
                endPoint.push_back(byTip[i].first);
            }
            eh.push_back(byTip[i].second);
        }
        ehStart.push_back(label(eh.size()));
    }
    const label nEnds = label(endPoint.size());
    // at an end: the direction into the mesh, its height over the wall, the
    // height the band of rows reaches to, and the depth of the band behind it
    std::vector<vector> endDir(nEnds, vector::zero);
    std::vector<scalar> endHeight(nEnds, 0), endTop(nEnds, 0);
    std::vector<scalar> band(nEnds, 0);
    for(label eI=0;eI<nEnds;++eI)
    {
        label n = 0;
        for(label i=ehStart[eI];i<ehStart[eI+1];++i)
        {
            const label hI = eh[i];
            endDir[eI] += dir[hI];
            endHeight[eI] += d0[hI];
            endTop[eI] = Foam::max(endTop[eI], rows_*rowSize[hI]);
            ++n;
        }
        endHeight[eI] /= scalar(Foam::max(n, label(1)));
        band[eI] = Foam::max(scalar(0), endTop[eI] - endHeight[eI]);
        const scalar m = mag(endDir[eI]);
        if( m > VSMALL )
            endDir[eI] /= m;
    }
    // ends in the order their roots are settled (an end whose root is the
    // end of another hair comes after it)
    std::vector<label> endOrder;
    {
        std::vector<char> done(nEnds, 0);
        for(label pass=0;pass<4 && label(endOrder.size())<nEnds;++pass)
            for(label eI=0;eI<nEnds;++eI)
            {
                if( done[eI] )
                    continue;
                bool ready = true;
                for(label i=ehStart[eI];i<ehStart[eI+1];++i)
                {
                    const label r = endOf[root[eh[i]]];
                    if( r >= 0 && !done[r] && pass < 3 )
                        ready = false;
                }
                if( ready )
                {
                    done[eI] = 2;
                    endOrder.push_back(eI);
                }
            }
        for(label eI=0;eI<nEnds;++eI)
            if( done[eI] == 2 )
                done[eI] = 1;
    }

    // ------------------------------------------------------------------
    // the points behind the sheet: their nearest hair ends
    // ------------------------------------------------------------------
    std::vector<label> candEnd(size_t(nPoints)*nCand, -1);
    std::vector<scalar> candDist(size_t(nPoints)*nCand, GREAT);
    std::vector<label> bandPoints;
    {
        std::vector<char> queued(nPoints, 0);
        // from the points in front, edge by edge: a point takes an end as
        // one of its nearest if it lies within that end's band
        auto spread = [&](std::vector<label>& front, const bool bandOnly)
        {
            std::vector<label> next;
            while( !front.empty() )
            {
                next.clear();
                for(size_t fI=0;fI<front.size();++fI)
                {
                    const label pI = front[fI];
                    queued[pI] = 0;
                    forAllRow(pointPoints, pI, i)
                    {
                        const label qI = pointPoints(pI, i);
                        if( kind[qI] == 1 || kind[qI] == 2 || endOf[qI] >= 0 )
                            continue;
                        if( bandOnly && candEnd[size_t(qI)*nCand] < 0 )
                            continue;
                        bool changed = false;
                        for(label c=0;c<nCand;++c)
                        {
                            const label eI = candEnd[size_t(pI)*nCand + c];
                            if( eI < 0 )
                                break;
                            const scalar s = mag(x0[qI] - x0[endPoint[eI]]);
                            if( s > band[eI] )
                                continue;
                            label* ce = &candEnd[size_t(qI)*nCand];
                            scalar* cd = &candDist[size_t(qI)*nCand];
                            bool have = false;
                            for(label k=0;k<nCand;++k)
                                if( ce[k] == eI )
                                    have = true;
                            if( have || s >= cd[nCand-1] )
                                continue;
                            label k = nCand - 1;
                            while( k > 0 && cd[k-1] > s )
                            {
                                ce[k] = ce[k-1];
                                cd[k] = cd[k-1];
                                --k;
                            }
                            ce[k] = eI;
                            cd[k] = s;
                            changed = true;
                        }
                        if( changed && !queued[qI] )
                        {
                            queued[qI] = 1;
                            next.push_back(qI);
                        }
                    }
                }
                front.swap(next);
            }
        };

        for(label eI=0;eI<nEnds;++eI)
        {
            candEnd[size_t(endPoint[eI])*nCand] = eI;
            candDist[size_t(endPoint[eI])*nCand] = 0;
        }
        std::vector<label> front(endPoint);
        spread(front, false);

        // boundary points that stay where they are (on a boundary that is
        // not flat) hold the points next to them: each one beside the band
        // is an end that does not move
        std::vector<label> held;
        forAll(bPoints, bpI)
        {
            const label pI = bPoints[bpI];
            if( kind[pI] != 2 || endOf[pI] >= 0 )
                continue;
            scalar reach = 0;
            forAllRow(pointPoints, pI, i)
            {
                const label eI = candEnd[size_t(pointPoints(pI, i))*nCand];
                if( eI >= 0 )
                    reach = Foam::max(reach, band[eI]);
            }
            if( reach <= 0 )
                continue;
            endOf[pI] = label(endPoint.size());
            candEnd[size_t(pI)*nCand] = endOf[pI];
            candDist[size_t(pI)*nCand] = 0;
            endPoint.push_back(pI);
            endDir.push_back(vector::zero);
            endHeight.push_back(0);
            endTop.push_back(0);
            band.push_back(reach);
            ehStart.push_back(label(eh.size()));
            held.push_back(pI);
        }
        spread(held, true);

        for(label pI=0;pI<nPoints;++pI)
            if( endOf[pI] < 0 && candEnd[size_t(pI)*nCand] >= 0 )
                bandPoints.push_back(pI);
    }

    // How a point behind the sheet moves. Over a flat wall everything
    // moves along the wall's normal, and the heights over the wall are
    // mapped: the sheet's inner side from its height today to its new one,
    // the top of the band of rows stays, and what lies between keeps its
    // place between the two. A point at height z therefore takes the share
    // (top - z)/(top - sheet today) of the sheet's growth: all of it at the
    // sheet, none at the top of the band, and more than all of it where it
    // lies lower than the sheet around it (the sheet's thickness today is
    // uneven; a point beside a thick spot of it is such a point). Height,
    // sheet and top are taken from the nearest hair ends, weighted by the
    // inverse square of their distance; the growth and its direction as
    // well. An end that does not move (a point held on a boundary) takes
    // its weight and adds nothing.
    const label nBand = label(bandPoints.size());
    std::vector<scalar> candWeight(size_t(nBand)*nCand, 0);
    std::vector<scalar> takes(nBand, 0);
    for(label k=0;k<nBand;++k)
    {
        const label pI = bandPoints[k];
        scalar sumAll = 0, sumReal = 0, z = 0, sheet = 0, top = 0;
        for(label c=0;c<nCand;++c)
        {
            const label eI = candEnd[size_t(pI)*nCand + c];
            if( eI < 0 )
                break;
            const scalar s = candDist[size_t(pI)*nCand + c];
            const scalar w = 1.0/(s*s + sqr(0.02*band[eI]) + VSMALL);
            candWeight[size_t(k)*nCand + c] = w;
            sumAll += w;
            if( eI >= nEnds )
                continue;
            sumReal += w;
            z += w*(endHeight[eI] + ((x0[pI] - x0[endPoint[eI]]) & endDir[eI]));
            sheet += w*endHeight[eI];
            top += w*endTop[eI];
        }
        for(label c=0;c<nCand;++c)
            candWeight[size_t(k)*nCand + c] /= sumAll;
        if( sumReal <= 0 )
            continue;
        z /= sumReal;
        sheet /= sumReal;
        top /= sumReal;
        if( top - sheet > VSMALL )
            takes[k] =
                Foam::min
                (
                    scalar(1.5),
                    Foam::max(scalar(0), (top - z)/(top - sheet))
                );
    }

    // the cells that a moving point belongs to
    std::vector<label> checkCells;
    {
        std::vector<char> flag(nCells, 0);
        for(label eI=0;eI<nEnds;++eI)
            forAllRow(pointCells, endPoint[eI], i)
                flag[pointCells(endPoint[eI], i)] = 1;
        for(size_t i=0;i<bandPoints.size();++i)
            forAllRow(pointCells, bandPoints[i], j)
                flag[pointCells(bandPoints[i], j)] = 1;
        for(label cellI=0;cellI<nCells;++cellI)
            if( flag[cellI] )
                checkCells.push_back(cellI);
    }
    std::vector<scalar> vol0(checkCells.size()), tet0(checkCells.size());
    for(size_t i=0;i<checkCells.size();++i)
    {
        scalar v, t;
        label n;
        cellMeasure(mesh_, x0, cellPoints, checkCells[i], v, t, n);
        vol0[i] = v;
        tet0[i] = n > 0 && v > VSMALL ? t*n/v : scalar(0);
    }

    // ------------------------------------------------------------------
    // lengths, positions, check; shorten where a cell fails; repeat
    // ------------------------------------------------------------------
    const std::vector<scalar> wanted(room);
    std::vector<point> x(x0);
    std::vector<vector> endMove(endPoint.size(), vector::zero);
    label nRounds = 0;
    label nFailedFirst = 0;
    for(;;)
    {
        // the growth changes along the wall by a limited slope
        for(label hI=0;hI<nHairs;++hI)
            grow[hI] = room[hI];
        for(label sweep=0;sweep<200;++sweep)
        {
            bool changed = false;
            for(label pass=0;pass<2;++pass)
                for(label k=0;k<nHairs;++k)
                {
                    const label hI = pass == 0 ? k : nHairs - 1 - k;
                    scalar g = grow[hI];
                    for(label i=nbStart[hI];i<nbStart[hI+1];++i)
                        g = Foam::min(g, grow[nb[i]] + slope_*nbLen[i]);
                    if( g < grow[hI] - 1e-12*(grow[hI] + 1) )
                    {
                        grow[hI] = g;
                        changed = true;
                    }
                }
            if( !changed )
                break;
        }

        // the hair ends
        for(size_t k=0;k<endOrder.size();++k)
        {
            const label eI = endOrder[k];
            vector u(vector::zero);
            label n = 0;
            for(label i=ehStart[eI];i<ehStart[eI+1];++i)
            {
                const label hI = eh[i];
                const label r = endOf[root[hI]];
                u += grow[hI]*dir[hI];
                if( r >= 0 )
                    u += endMove[r];
                ++n;
            }
            u /= scalar(Foam::max(n, label(1)));
            const label pI = endPoint[eI];
            const label bpI = bp[pI];
            if( kind[pI] == 2 )
                u = vector::zero;
            else if( kind[pI] == 3 )
                u -= (u & slide[bpI])*slide[bpI];
            else if( kind[pI] == 4 )
                u = (u & slide[bpI])*slide[bpI];
            endMove[eI] = u;
            x[pI] = x0[pI] + u;
        }

        // the band behind them
        for(label k=0;k<nBand;++k)
        {
            const label pI = bandPoints[k];
            vector u(vector::zero);
            scalar size = 0;
            for(label c=0;c<nCand;++c)
            {
                const label eI = candEnd[size_t(pI)*nCand + c];
                if( eI < 0 )
                    break;
                const scalar w = candWeight[size_t(k)*nCand + c];
                u += w*endMove[eI];
                size += w*mag(endMove[eI]);
            }
            // (where the ends move in different directions, round a convex
            // edge, their mean is shorter than they are: the mean's
            // direction with their mean length. Ends that move against
            // each other, across a gap, cancel.)
            const scalar m = mag(u);
            if( m > VSMALL )
                u *= Foam::min(size/m, scalar(1.5));
            u *= takes[k];
            if( kind[pI] == 3 )
                u -= (u & slide[bp[pI]])*slide[bp[pI]];
            else if( kind[pI] == 4 )
                u = (u & slide[bp[pI]])*slide[bp[pI]];
            x[pI] = x0[pI] + u;
        }

        // the check
        std::vector<char> shorten(nHairs, 0);
        label nFailed = 0;
        std::ofstream* failLog = NULL;
        if( const char* name = std::getenv("CFMESH_ROWS_DEBUG") )
            failLog =
                new std::ofstream
                (
                    (std::string(name) + ".cells").c_str(),
                    nRounds == 0 ? std::ios::out : std::ios::app
                );
        for(size_t i=0;i<checkCells.size();++i)
        {
            const label cellI = checkCells[i];
            scalar v, t;
            label n;
            cellMeasure(mesh_, x, cellPoints, cellI, v, t, n);
            const scalar q = n > 0 && v > VSMALL ? t*n/v : scalar(-1);
            const bool bad =
                v < 0.3*vol0[i]
             || (q < 0.02 && q < tet0[i] - 1e-9);
            if( !bad )
                continue;
            ++nFailed;
            if( failLog )
            {
                point cc(vector::zero);
                forAllRow(cellPoints, cellI, j)
                    cc += x0[cellPoints(cellI, j)];
                cc /= scalar(cellPoints.sizeOfRow(cellI));
                (*failLog) << nRounds << ' ' << cc.x() << ' ' << cc.y() << ' '
                    << cc.z() << ' ' << v/Foam::max(vol0[i], VSMALL) << ' '
                    << q << ' ' << tet0[i] << ' ' << label(sheetCell[cellI])
                    << ' ' << label(cellPoints.sizeOfRow(cellI)) << '\n';
                if( nRounds == 0 )
                    forAllRow(cellPoints, cellI, j)
                    {
                        const label pI = cellPoints(cellI, j);
                        (*failLog) << "# " << x0[pI].x() << ' ' << x0[pI].y()
                            << ' ' << x0[pI].z() << ' ' << label(kind[pI])
                            << ' ' << label(isRoot[pI]) << ' '
                            << label(isTip[pI]) << ' ' << endOf[pI] << ' '
                            << candEnd[size_t(pI)*nCand] << ' '
                            << (x[pI] - x0[pI]).x() << ' '
                            << (x[pI] - x0[pI]).y() << ' '
                            << (x[pI] - x0[pI]).z() << '\n';
                    }
            }
            forAllRow(cellPoints, cellI, j)
            {
                const label pI = cellPoints(cellI, j);
                if( endOf[pI] >= 0 )
                {
                    const label eI = endOf[pI];
                    for(label k=ehStart[eI];k<ehStart[eI+1];++k)
                        shorten[eh[k]] = 1;
                }
                for(label c=0;c<nCand;++c)
                {
                    const label eI = candEnd[size_t(pI)*nCand + c];
                    if( eI < 0 )
                        break;
                    for(label k=ehStart[eI];k<ehStart[eI+1];++k)
                        shorten[eh[k]] = 1;
                }
                const label bpI = bp[pI];
                if( bpI >= 0 && isRoot[pI] )
                    forAllRow(hairsAtBp, bpI, k)
                    {
                        const label hI = hairsAtBp(bpI, k);
                        if( hI >= 0 && hI < nHairs && root[hI] == pI )
                            shorten[hI] = 1;
                    }
            }
        }
        delete failLog;
        if( nRounds == 0 )
            nFailedFirst = nFailed;
        if( nFailed == 0 )
            break;
        ++nRounds;
        label nShortened = 0;
        for(label hI=0;hI<nHairs;++hI)
        {
            if( !shorten[hI] || grow[hI] <= 0 )
                continue;
            room[hI] =
                (nRounds > 8 || grow[hI] < 0.05*rowSize[hI])
              ? scalar(0) : 0.5*grow[hI];
            ++nShortened;
        }
        if( nShortened == 0 )
        {
            // nothing left to take back: the cells that still fail were not
            // made by this step
            break;
        }
    }

    // ------------------------------------------------------------------
    // move the points
    // ------------------------------------------------------------------
    label nLonger = 0, nGaveWay = 0;
    scalar sumBefore = 0, sumAfter = 0, sumWanted = 0;
    for(label hI=0;hI<nHairs;++hI)
    {
        if( wanted[hI] <= 0 )
            continue;
        sumBefore += d0[hI];
        sumAfter += d0[hI] + grow[hI];
        sumWanted += d0[hI] + wanted[hI];
        if( grow[hI] > 0 )
            ++nLonger;
        if( grow[hI] < 0.9*wanted[hI] )
            ++nGaveWay;
    }
    // CFMESH_ROWS_DEBUG=<file>: one line per hair
    if( const char* name = std::getenv("CFMESH_ROWS_DEBUG") )
    {
        std::ofstream os(name);
        os << "x y z dx dy dz before after wanted rowSize tipKind patch"
           << " usable length asked\n";
        for(label hI=0;hI<nHairs;++hI)
            os << x0[root[hI]].x() << ' ' << x0[root[hI]].y() << ' '
               << x0[root[hI]].z() << ' ' << dir[hI].x() << ' '
               << dir[hI].y() << ' ' << dir[hI].z() << ' ' << d0[hI] << ' '
               << d0[hI] + grow[hI] << ' ' << d0[hI] + wanted[hI] << ' '
               << rowSize[hI] << ' '
               << label(kind[tip[hI]]) << ' ' << hairPatch[hI] << ' '
               << label(usable[hI]) << ' '
               << mag(x0[tip[hI]] - x0[root[hI]]) << ' '
               << Foam::min(hairAsked[hI], scalar(1e30)) << '\n';
    }

    // (while the mesh's addressing is still there)
    limitLayers(x);

    // (only the points this step may have moved: see above)
    label nMoved = 0;
    {
        std::vector<char> mayMove(nPoints, 0);
        for(label hI=0;hI<nHairs;++hI)
            if( takenBack[hI] )
                mayMove[tip[hI]] = 1;
        for(size_t i=0;i<endPoint.size();++i)
            mayMove[endPoint[i]] = 1;
        for(size_t i=0;i<bandPoints.size();++i)
            mayMove[bandPoints[i]] = 1;
        for(label pI=0;pI<nPoints;++pI)
            if( mayMove[pI] && magSqr(x[pI] - xCame[pI]) > 0 )
            {
                points[pI] = x[pI];
                ++nMoved;
            }
    }
    mesh_.clearAddressingData();

    label nCould = 0;
    for(label hI=0;hI<nHairs;++hI)
        if( wanted[hI] > 0 )
            ++nCould;
    label nSheetHairs = 0;
    for(label hI=0;hI<nHairs;++hI)
        if( hairPatch[hI] >= 0 )
            ++nSheetHairs;
    Info<< "Layer rows: the layer sheet may take " << share_ << " of "
        << rows_ << " rows of cells: " << nLonger << " of " << nSheetHairs
        << " hairs made longer";
    if( nCould > 0 )
        Info<< ", on average from " << sumBefore/nCould << " to "
            << sumAfter/nCould << " (" << sumWanted/nCould << " wanted)";
    Info<< "; " << nGaveWay << " kept under 0.9 of what was wanted; "
        << nMoved << " points moved, " << label(checkCells.size())
        << " cells checked, " << nFailedFirst << " failed at first, "
        << nRounds << " rounds of shortening" << endl;

    return nLonger;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
