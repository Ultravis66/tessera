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
#include "limitedGrowth.H"
#include "polyMeshGenAddressing.H"
#include "meshSurfaceEngine.H"
#include "meshSurfacePartitioner.H"
#include "detectBoundaryLayers.H"
#include "parallelLists.H"
#include "roomAhead.H"
#include "scopeTimer.H"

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

//- A thin planar cap can have less than H/ordinarySlope from its rim to
//  its middle. Use its area per unit creased rim length as a transverse
//  length scale. A flat continuation contributes zero rim length, and
//  a boundary with an untargeted wall keeps the ordinary slope.
std::vector<scalar> targetCapSlopes
(
    const meshSurfaceEngine& mse, const std::vector<point>& points,
    const std::vector<char>& flat, const std::vector<vector>& normals,
    const layerCellRows::patchSizing& sizing, const scalar ordinarySlope
)
{
    const label nPatches = flat.size();
    std::vector<scalar> slope(nPatches, ordinarySlope);
    if( !sizing.hasTargets )
        return slope;

    const labelList& patches = mse.boundaryFacePatches();
    const vectorField& faceNormals = mse.faceNormals();
    const VRWGraph& edgeFaces = mse.edgeFaces();
    const edgeList& edges = mse.edges();
    std::vector<scalar> area(nPatches, 0), rim(nPatches, 0);
    std::vector<char> closed(nPatches, 1);
    forAll(patches, f)
        area[patches[f]] += 0.5*mag(faceNormals[f]);
    forAll(edges, e)
    {
        forAllRow(edgeFaces, e, i)
        {
            const label f = edgeFaces(e, i), p = patches[f];
            if( !flat[p] || sizing.target[p] <= 0 || sizing.splitCount[p] < 2 )
                continue;
            if( edgeFaces.sizeOfRow(e) != 2 )
            {
                closed[p] = 0;
                continue;
            }
            const label other = edgeFaces(e, 1-i), q = patches[other];
            if( p == q )
                continue;
            if( sizing.target[q] <= 0 || sizing.splitCount[q] < 2 )
            {
                closed[p] = 0;
                continue;
            }
            const vector a = faceNormals[other];
            if( mag(a) > VSMALL )
                rim[p] += mag(points[edges[e].end()] - points[edges[e].start()])
                    *mag(normals[p] ^ a)/mag(a);
        }
    }
    for(label p=0;p<nPatches;++p)
        if( closed[p] && area[p] > VSMALL )
            slope[p] = Foam::max
            (
                ordinarySlope, Foam::min(scalar(1), sizing.target[p]*rim[p]/area[p])
            );
    return slope;
}

//- candidates kept per point: the nearest hair ends
const label nCand = 3;

// A physical target can supply the local backing depth when no row budget
// is specified. Bound its support in very finely refined regions.
const label maxAutomaticTargetRows = 24;
const label curvedAutomaticTargetRows = 12;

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

// schema-path: bl = /boundaryLayers
layerCellRows::patchSizing::patchSizing
(
    const polyMeshGen& mesh,
    const dictionary& bl
)
:
    count(mesh.boundaries().size(), bl.lookupOrDefault<label>("nLayers", 1)),
    ratio(count.size(), bl.lookupOrDefault<scalar>("thicknessRatio", 1)),
    first(count.size(), bl.lookupOrDefault<scalar>("maxFirstLayerThickness", GREAT)),
    target(count.size(), bl.lookupOrDefault<scalar>("targetLayerThickness", 0)),
    hasTargets(false)
{
    const label nPatches = count.size();
    boolList patchSetsCount(nPatches, false);
    if( bl.isDict("patchBoundaryLayers") )
    {
        const dictionary& pbl = bl.subDict("patchBoundaryLayers");
        const wordList names = pbl.toc();
        forAll(names, i)
        {
            if( !pbl.isDict(names[i]) )
                continue;
            const dictionary& pd = pbl.subDict(names[i]);
            const labelList ids = mesh.findPatches(names[i]);
            forAll(ids, j)
            {
                const label patchI = ids[j];
                if( patchI < 0 || patchI >= nPatches )
                    continue;
                if( pd.readIfPresent("nLayers", count[patchI]) )
                    patchSetsCount[patchI] = true;
                pd.readIfPresent("thicknessRatio", ratio[patchI]);
                pd.readIfPresent("maxFirstLayerThickness", first[patchI]);
                pd.readIfPresent("targetLayerThickness", target[patchI]);
            }
        }
    }
    // Keep the macro-sheet settings intact. The splitter applies an
    // exclusion before any explicit patch count. Such an unsplit sheet
    // cannot contribute a cap, ratio or requested height to its neighbour.
    const bool asksForTarget = std::any_of
    (
        target.begin(), target.end(), [](const scalar height){ return height > 0; }
    );
    if( asksForTarget )
        splitCount = count;
    if( asksForTarget && bl.found("excludedPatches") )
    {
        const wordList excluded(bl.lookup("excludedPatches"));
        forAll(excluded, i)
        {
            const labelList ids = mesh.findPatches(excluded[i]);
            forAll(ids, j)
            {
                const label patchI = ids[j];
                if( patchSetsCount[patchI] )
                    continue;
                splitCount[patchI] = 1;
                if( target[patchI] > 0 )
                    target[patchI] = 0;
            }
        }
    }
    forAll(target, i)
    {
        if( !std::isfinite(target[i]) || target[i] < 0 )
            FatalErrorIn("layerCellRows::patchSizing")
                << "targetLayerThickness must be finite and nonnegative on "
                << mesh.getPatchName(i) << exit(FatalError);
        if( target[i] == 0 || count[i] <= 1 )
            continue;
        hasTargets = true;
        if( first[i] <= 0 || first[i] >= 0.5*GREAT )
            continue;

        ratio[i] = growthRatio(target[i], count[i], first[i]);
    }
}

// Fit a geometric stack whose first cell may be smaller than the specified cap.
scalar layerCellRows::patchSizing::growthRatio
(
    const scalar height, const label layers, const scalar first
)
{
    if( layers <= 1 || height/layers <= first )
        return 1;

    // Solve sum(r^k) = H/h in log space. The largest term bounds log(r).
    scalar lo = 0;
    const scalar logH1overH = std::log(first) - std::log(height);
    scalar hi = -logH1overH/(layers - 1);
    for(label iter=0;iter<54;++iter)
    {
        const scalar mid = 0.5*(lo + hi);
        scalar fraction = 0;
        for(label k=layers-1;k>=0 && fraction<1;--k)
            fraction += std::exp(logH1overH + k*mid);
        if( fraction >= 1 )
            hi = mid;
        else
            lo = mid;
    }
    return std::exp(hi);
}

layerCellRows::layerCellRows(polyMeshGen& mesh, const dictionary& meshDict)
:
    mesh_(mesh),
    meshDict_(meshDict),
    rows_(rowsAsked(meshDict)),
    share_(0.5),
    slope_(0.3),
    layerScale_(NULL),
    scaledForEdge_(NULL)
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

    scopeTimer timer_("layerCellRows::apply");
    sectionTimer part_;
    part_.next("layer rows: the sheet found");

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
    const dictionary& layerSettings = meshDict_.subDict("boundaryLayers");
    const patchSizing sizing(mesh_, layerSettings);
    const bool automaticReach =
        sizing.hasTargets && !layerSettings.found("layerCellRows");
    const labelList& nAsked = sizing.count;
    const scalarList& ratioAsked = sizing.ratio;
    const scalarList& firstAsked = sizing.first;
    forAll(asked, patchI)
    {
        wantsLayers[patchI] = nAsked[patchI] > 1;
        if( sizing.target[patchI] > 0 )
            asked[patchI] = sizing.target[patchI];
        else if( firstAsked[patchI] <= 0.5*GREAT )
        {
            const label n = Foam::max(nAsked[patchI], label(1));
            const scalar r = ratioAsked[patchI];
            asked[patchI] = mag(r - 1) < 1e-6 ? firstAsked[patchI]*n
                : firstAsked[patchI]*(Foam::pow(r, n) - 1)/(r - 1);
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

    part_.next("layer rows: addressing");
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

    part_.next("layer rows: hairs");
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
             || sumMag[patchI] <= VSMALL        // (all of its faces without area)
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

    // the sheet's cells, and their wall faces in the sheet (two in a corner between two walls)
    std::vector<char> sheetCell(nCells, 0);
    std::vector<label> firstSheetFace(nCells, -1), nextSheetFace(bFaces.size(), -1);
    forAll(bFaces, bfI)
        if( sheetFace[bfI] )
        {
            const label cellI = faceOwner[bfI];
            sheetCell[cellI] = 1;
            nextSheetFace[bfI] = firstSheetFace[cellI];
            firstSheetFace[cellI] = bfI;
        }

    // the hair of a sheet cell at a point of one of its wall faces. (Not one along that face: a cell in the corner between two
    // walls has two hairs at a point of the corner, and each lies in the wall of the other one. Both walls took the first of
    // the two: the layers of one of them kept the width of the cell there, 70 mm where 1.8 mm were asked for.)
    auto hairInCell = [&](const label pI, const label cellI, const face& f) -> label
    {
        const label bpI = bp[pI];
        if( bpI < 0 )
            return -1;
        forAllRow(hairsAtBp, bpI, i)
        {
            const label hI = hairsAtBp(bpI, i);
            if( hI < 0 || hI >= nHairs || root[hI] != pI || f.which(tip[hI]) >= 0 )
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
    std::vector<char> targetHair(nHairs, 0);
    std::vector<scalar> hairAsked(nHairs, GREAT);
    std::vector<scalar> splitAsked(sizing.hasTargets ? nHairs : 0, GREAT);
    forAll(bFaces, bfI)
    {
        if( !sheetFace[bfI] )
            continue;
        const face& f = bFaces[bfI];
        const label cellI = faceOwner[bfI];
        DynList<label> fh;
        forAll(f, i)
            fh.append(hairInCell(f[i], cellI, f));
        vector area(vector::zero);
        for(label i=1;i<f.size()-1;++i)
            area += (x0[f[i]] - x0[f[0]]) ^ (x0[f[i+1]] - x0[f[0]]);
        forAll(fh, i)
        {
            const label a = fh[i];
            const label b = fh[fh.fcIndex(i)];
            if( a < 0 )
                continue;
            const label patchI = facePatch[bfI];
            hairPatch[a] = patchI;
            hairAsked[a] = Foam::min(hairAsked[a], asked[patchI]);
            if( sizing.hasTargets && sizing.splitCount[patchI] > 1 )
            {
                splitAsked[a] = Foam::min(splitAsked[a], asked[patchI]);
                if( sizing.target[patchI] > 0 )
                    targetHair[a] = 1;
            }
            dir[a] -= area;
            if( b >= 0 && a != b )
            {
                pairs.push_back(std::make_pair(a, b));
                pairs.push_back(std::make_pair(b, a));
            }
        }
    }
    // Ordinary hairs keep their existing macro sizing, including any
    // unsplit sheet needed to mend the mesh. Only a targeted shared hair
    // chooses its height from the patches that actually request a split.
    if( sizing.hasTargets )
        for(label hI=0;hI<nHairs;++hI)
            if( targetHair[hI] )
                hairAsked[hI] = splitAsked[hI];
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
    part_.next("layer rows: cells mended");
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
            mesh_.owner();      // (made here, not by the threads)
            gatherInOrder<label>(nearSheet.size(), bad, [&](const label i, std::vector<label>& mine)
            {
                if( !cellSound(mesh_, x0, nearSheet[i]) ) mine.push_back(nearSheet[i]);
            });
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

    part_.next("layer rows: limits and slopes");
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
                const label hI = hairInCell(f[i], cellI, f);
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

    if( (rows_ < 2 && !sizing.hasTargets) || afterCreation )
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

    // Only interior hairs on a fully targeted flat cap get its gradient.
    // At a junction the shared hair still obeys the ordinary safety taper.
    const std::vector<scalar> capSlope =
        targetCapSlopes(mse, x0, flatPatch, patchNormal, sizing, slope_);
    std::vector<scalar> hairSlope;
    if( sizing.hasTargets )
    {
        hairSlope.assign(nHairs, slope_);
        for(label hI=0;hI<nHairs;++hI)
            if( targetHair[hI] && hairPatch[hI] >= 0
             && pPatches.sizeOfRow(bp[root[hI]]) == 1 )
                hairSlope[hI] = capSlope[hairPatch[hI]];
        for(label p=0;p<nPatches;++p)
            if( capSlope[p] > slope_ )
                Info<< "Layer rows: planar target cap " << mesh_.getPatchName(p)
                    << " interior depth slope " << capSlope[p] << endl;
    }

    part_.next("layer rows: room ahead");
    // ------------------------------------------------------------------
    // walls close to each other share the room between them
    // ------------------------------------------------------------------
    // In a gap, or in the wedge at the foot of a blade, the stacks of two
    // walls do not fit at the thickness asked for. Every hair there gets a
    // share of the way to the wall across, and where the first cell is
    // given, as many layers of that height as it holds.
    faceLayerLimit_.clear();
    const scalar gapShare = layerSettings.lookupOrDefault<scalar>("maxGapFraction", 1.0/3.0);
    if( gapShare > 0 && sizing.hasTargets )
    {
        scalar most = 0;
        for(label hI=0;hI<nHairs;++hI)
            if( targetHair[hI] && usable[hI] && hairAsked[hI] < 0.5*GREAT )
                most = Foam::max(most, hairAsked[hI]);
        std::vector<char> walls(nPatches, 0);
        const dictionary renamed(meshDict_.subOrEmptyDict("renameBoundary").subOrEmptyDict("newPatchNames"));
        forAll(mesh_.boundaries(), p)
        {
            const word& name = mesh_.boundaries()[p].patchName();
            word type = mesh_.boundaries()[p].patchType();
            if( renamed.found(name) && renamed.isDict(name) ) type = renamed.subDict(name).lookupOrDefault<word>("type", type);
            walls[p] = wantsLayers[p] || type == "wall";
        }
        const scalar reach = most/gapShare;
        const roomAhead ahead(mesh_, walls, reach);
        std::vector<scalar> free(nHairs, GREAT);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 256)
        # endif
        for(label hI=0;hI<nHairs;++hI)
            if( targetHair[hI] && usable[hI] )
                free[hI] = ahead(x0[root[hI]], dir[hI], hairAsked[hI]/gapShare);
        // (a point in the wedge's very corner has no wall ahead: half of
        // what the points next to it have)
        const std::vector<scalar> found(free);
        const VRWGraph& facesAt = mse.pointFaces();
        const vectorField& outward = mse.faceNormals();
        const vectorField& centres = mse.faceCentres();
        for(label hI=0;hI<nHairs;++hI)
        {
            if( !targetHair[hI] || !usable[hI] ) continue;
            const label bpI = bp[root[hI]];
            bool corner = false;
            for(label i=0;i<facesAt.sizeOfRow(bpI) && !corner;++i)
            {
                const label f = facesAt(bpI, i);
                corner = walls[facePatch[f]] && (outward[f] & dir[hI]) > 0.5*mag(outward[f])
                    && ((centres[f] - x0[root[hI]]) & dir[hI]) > 0;
            }
            if( !corner ) continue;
            scalar least = GREAT;
            for(label i=nbStart[hI];i<nbStart[hI+1];++i) least = Foam::min(least, found[nb[i]]);
            if( least < 0.5*GREAT ) free[hI] = Foam::min(free[hI], 0.5*least);
        }
        label nGap = 0;
        std::vector<char> inGap(nHairs, 0);
        for(label hI=0;hI<nHairs;++hI)
            if( free[hI] < 0.5*GREAT && gapShare*free[hI] < hairAsked[hI] )
            {
                hairAsked[hI] = gapShare*free[hI];
                inGap[hI] = 1;
                ++nGap;
            }
        label nFaces = 0, fewest = labelMax;
        forAll(bFaces, bfI)
        {
            const label patchI = facePatch[bfI];
            if( !sheetFace[bfI] || firstAsked[patchI] > 0.5*GREAT || nAsked[patchI] < 2 ) continue;
            const face& f = bFaces[bfI];
            scalar height = 0;
            label n = 0, nIn = 0;
            forAll(f, i)
            {
                const label hI = hairInCell(f[i], faceOwner[bfI], f);
                if( hI < 0 ) continue;
                height += Foam::min(hairAsked[hI], asked[patchI]);
                nIn += inGap[hI];
                ++n;
            }
            if( !nIn ) continue;
            height /= scalar(n);
            const scalar ratio = ratioAsked[patchI];
            label fits = 1;
            for(scalar sum=firstAsked[patchI], next=sum*ratio;fits<nAsked[patchI] && sum + 0.5*next<=height;next*=ratio)
            {
                sum += next;
                ++fits;
            }
            if( fits >= nAsked[patchI] ) continue;
            faceLayerLimit_.insert(bfI, fits);
            fewest = Foam::min(fewest, fits);
            ++nFaces;
        }
        if( nGap )
        {
            Info<< "Layer rows: " << nGap << " hairs stand in gaps or wedges where the layers asked for do not fit; they get "
                << gapShare << " of the way to the wall across (boundaryLayers/maxGapFraction)";
            if( nFaces ) Info<< ", and " << nFaces << " wall faces there fewer layers, down to " << fewest;
            Info<< endl;
        }
    }

    // ------------------------------------------------------------------
    // the size of the cells behind every hair, and the length it may have
    // ------------------------------------------------------------------
    part_.next("layer rows: room of hairs");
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
    std::vector<scalar> automaticDepth(automaticReach ? nHairs : 0, 0);
    std::vector<scalar> normalChanges;
    label nCurvatureLimited = 0;
    // H |delta n| / edge length estimates the rotation over a requested
    // stack depth. Use the upper quartile: edges along a cylinder's axis
    // see no rotation, while one very short cut edge can give a noisy max.
    auto automaticRowCeiling = [&](const label hI, const scalar requested)
    {
        const label bpI = bp[root[hI]];
        if
        (
            hairAsked[hI] <= share_*curvedAutomaticTargetRows*rowSize[hI]
         || bpI < 0 || pPatches.sizeOfRow(bpI) != 1
        )
            return scalar(maxAutomaticTargetRows);

        normalChanges.clear();
        for(label i=nbStart[hI];i<nbStart[hI+1];++i)
        {
            const label other = nb[i];
            const label otherBp = bp[root[other]];
            if
            (
                !usable[other] || !targetHair[other] || otherBp < 0
             || pPatches.sizeOfRow(otherBp) != 1
             || pPatches(bpI, 0) != pPatches(otherBp, 0)
             || nbLen[i] <= VSMALL
            )
                continue;
            const scalar length = Foam::max
            (
                nbLen[i], 0.25*Foam::min(rowSize[hI], rowSize[other])
            );
            normalChanges.push_back(requested*mag(dir[hI] - dir[other])/length);
        }
        if( normalChanges.size() < 2 )
            return scalar(maxAutomaticTargetRows);

        std::sort(normalChanges.begin(), normalChanges.end());
        const scalar rank = 0.75*(normalChanges.size() - 1);
        const size_t lower = size_t(rank);
        const scalar fraction = rank - lower;
        const scalar turn = normalChanges[lower]
            + fraction*(normalChanges[lower + 1] - normalChanges[lower]);
        // Keep the full band where normals change little. Blend the limit
        // continuously over 1/8 to 1/4 radian of estimated normal rotation.
        const scalar blend = Foam::min
        (
            scalar(1), Foam::max(scalar(0), (turn - 0.125)/0.125)
        );
        return maxAutomaticTargetRows
            + (curvedAutomaticTargetRows - maxAutomaticTargetRows)
              *sqr(blend)*(3 - 2*blend);
    };

    // Two wall sheets meet almost back-to-back at a knife edge. On the
    // snapped grid their original outer vertices support the cells across
    // the edge. Hold that ring of cells during physical-depth adjustment.
    std::vector<char> heldAtCrease;
    const bool cutCore = meshDict_.isDict("cutCell")
        && meshDict_.subDict("cutCell").lookupOrDefault<bool>("enabled", false);
    if( sizing.hasTargets && !cutCore )
    {
        heldAtCrease.assign(nHairs, false);
        const VRWGraph& facesAtPoint = mse.pointFaces();
        const vectorField& normals = mse.faceNormals();
        for(label hI=0;hI<nHairs;++hI)
        {
            if( !targetHair[hI] ) continue;
            const label bpI = bp[root[hI]];
            if( bpI < 0 ) continue;
            bool acute = false;
            for(label i=0; i<facesAtPoint.sizeOfRow(bpI) && !acute; ++i)
            {
                const label f = facesAtPoint(bpI, i);
                if( !sheetFace[f] ) continue;
                for(label j=0; j<i && !acute; ++j)
                {
                    const label g = facesAtPoint(bpI, j);
                    if( !sheetFace[g] ) continue;
                    const scalar projection = normals[f] & normals[g];
                    acute = projection < -0.5*mag(normals[f])*mag(normals[g]);
                }
            }
            if( acute )
            {
                heldAtCrease[hI] = true;
                for(label i=nbStart[hI]; i<nbStart[hI+1]; ++i)
                    heldAtCrease[nb[i]] = true;
            }
        }
        // The next ring shares vertices with the protected backing cells.
        // Fade its displacement by half before permitting full movement.
        const std::vector<char> heldRing(heldAtCrease);
        for(label hI=0; hI<nHairs; ++hI)
            if( heldRing[hI] )
                for(label i=nbStart[hI]; i<nbStart[hI+1]; ++i)
                    if( !heldRing[nb[i]] ) heldAtCrease[nb[i]] = 2;
        Info<< "Layer rows: retained original backing at "
            << std::count(heldAtCrease.begin(), heldAtCrease.end(), char(true))
            << " hairs adjoining acute snapped edges" << endl;
    }

    // A hair that gets shorter gets so along itself. Moved along the normal of the wall, its tip kept how far it lies beside its
    // root while its height went down: under layers of 1.8 mm on cells of 100 mm, one in twenty then leaned by more than 60
    // degrees (21 before) and the thin cells on top of each other met at faces as steep.
    // An end on a boundary that is not flat, the hub at the foot of a blade or a symmetry plane that a body cuts, cannot follow
    // the others at all. But it can go down along its own hair where that lies in the boundary from end to end: every patch at
    // its tip is one at its root too. (They kept the height of the first row of cells, 73 mm on the symmetry plane of a car.)
    std::vector<char> goesDown(nHairs, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nHairs)) schedule(static, 1024)
    # endif
    for(label hI=0;hI<nHairs;++hI)
    {
        if( hairPatch[hI] < 0 || !targetHair[hI] || kind[tip[hI]] != 2 || d0[hI] <= VSMALL ) continue;
        const label tipI = bp[tip[hI]], rootI = bp[root[hI]];
        if( tipI < 0 || rootI < 0 ) continue;
        bool all = pPatches.sizeOfRow(tipI) > 0;
        forAllRow(pPatches, tipI, i) all = all && pPatches.contains(rootI, pPatches(tipI, i));
        goesDown[hI] = all;
    }

    for(label hI=0;hI<nHairs;++hI)
    {
        if
        (
            hairPatch[hI] < 0
         || (!heldAtCrease.empty() && heldAtCrease[hI] == 1 && targetHair[hI])
         || (!targetHair[hI] && rows_ < 2)
         || !usable[hI]
         || takenBack[hI]
         || rowSize[hI] <= 0
         || (kind[tip[hI]] == 2 && !goesDown[hI])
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
        // (not at a sharp edge between two walls with layers, where a
        // thickness is asked for. The generator takes the sheet down there
        // to a quarter, a half and three quarters, however thin the layers
        // are beside the cells and on whichever side of the edge the mesh
        // is. What does not fit is found below: gaps, and cells that fail)
        if( targetHair[hI] && scaledForEdge_ && scaledForEdge_->found(root[hI]) )
            scale = 1;
        if( targetHair[hI] )
        {
            // The row budget limits expansion. An existing deeper sheet
            // may stay deep when H calls for it. A zero scale preserves
            // the macro generator's termination exactly.
            if( scale > 0 )
            {
                const scalar requested = hairAsked[hI]*scale;
                const scalar maxRows = automaticReach
                    ? automaticRowCeiling(hI, requested) : scalar(rows_);
                const scalar reach = share_*maxRows*rowSize[hI]*scale;
                if( automaticReach )
                {
                    if( maxRows < maxAutomaticTargetRows && reach < requested )
                        ++nCurvatureLimited;
                    // Only expand the support as far as the tapered target
                    // needs. On a coarse wall retain at least one cell row.
                    automaticDepth[hI] = Foam::max
                    (
                        rowSize[hI], Foam::min(requested, reach)/share_
                    );
                }
                const scalar goal = Foam::min(requested, Foam::max(d0[hI], reach));
                room[hI] = goal - d0[hI];
                if( !heldAtCrease.empty() && heldAtCrease[hI] == 2 )
                    room[hI] *= 0.5;
                if( goesDown[hI] ) room[hI] = Foam::min(room[hI], scalar(0));
            }
            continue;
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
    part_.next("layer rows: ends");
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
            const scalar support = automaticReach && automaticDepth[hI] > 0
                ? automaticDepth[hI] : rows_*rowSize[hI];
            endTop[eI] = Foam::max(endTop[eI], support);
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
    part_.next("layer rows: spread");
    std::vector<label> candEnd(size_t(nPoints)*nCand, -1);
    std::vector<scalar> candDist(size_t(nPoints)*nCand, GREAT);
    std::vector<label> bandPoints;
    {
        // From the points in front, edge by edge: a point takes an end as one of its nearest if it lies within that end's band.
        // Level by level: the points beside those that took an end in the last level look at the ends of all points beside
        // them, as these were before. So the threads can share a level, and nothing depends on their number or order.
        struct nearest { label end[nCand]; scalar dist[nCand]; };
        metOnce meet;
        auto spread = [&](std::vector<label>& front, const bool bandOnly)
        {
            std::vector<label> beside;
            std::vector<nearest> found;
            std::vector<char> changed;
            while( !front.empty() )
            {
                meet(label(front.size()), nPoints, beside, [&](const label i, const auto& met)
                {
                    forAllRow(pointPoints, front[i], j)
                    {
                        const label qI = pointPoints(front[i], j);
                        if( kind[qI] == 1 || kind[qI] == 2 || endOf[qI] >= 0 )
                            continue;
                        if( bandOnly && candEnd[size_t(qI)*nCand] < 0 )
                            continue;
                        met(qI);
                    }
                });
                const label n = label(beside.size());
                found.resize(n);
                changed.assign(n, 0);
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(4*n)) schedule(static, 256)
                # endif
                for(label k=0;k<n;++k)
                {
                    const label qI = beside[k];
                    nearest& mine = found[k];
                    for(label c=0;c<nCand;++c)
                    {
                        mine.end[c] = candEnd[size_t(qI)*nCand + c];
                        mine.dist[c] = candDist[size_t(qI)*nCand + c];
                    }
                    forAllRow(pointPoints, qI, j)
                    {
                        const size_t at = size_t(pointPoints(qI, j))*nCand;
                        for(label c=0;c<nCand;++c)
                        {
                            const label eI = candEnd[at + c];
                            if( eI < 0 )
                                break;
                            const scalar s = mag(x0[qI] - x0[endPoint[eI]]);
                            if( s > band[eI] || s >= mine.dist[nCand-1] )
                                continue;
                            bool have = false;
                            for(label l=0;l<nCand;++l)
                                if( mine.end[l] == eI )
                                    have = true;
                            if( have )
                                continue;
                            label l = nCand - 1;
                            while( l > 0 && mine.dist[l-1] > s )
                            {
                                mine.end[l] = mine.end[l-1];
                                mine.dist[l] = mine.dist[l-1];
                                --l;
                            }
                            mine.end[l] = eI;
                            mine.dist[l] = s;
                            changed[k] = 1;
                        }
                    }
                }
                # ifdef USE_OMP
                # pragma omp parallel for num_threads(listThreads(n)) schedule(static)
                # endif
                for(label k=0;k<n;++k)
                {
                    if( !changed[k] )
                        continue;
                    for(label c=0;c<nCand;++c)
                    {
                        candEnd[size_t(beside[k])*nCand + c] = found[k].end[c];
                        candDist[size_t(beside[k])*nCand + c] = found[k].dist[c];
                    }
                }
                front.clear();
                gatherInOrder<label>(n, front, [&](const label k, std::vector<label>& mine)
                {
                    if( changed[k] ) mine.push_back(beside[k]);
                });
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
        std::vector<label> held, still;
        gatherInOrder<label>(bPoints.size(), still, [&](const label bpI, std::vector<label>& mine)
        {
            if( kind[bPoints[bpI]] == 2 && endOf[bPoints[bpI]] < 0 ) mine.push_back(bPoints[bpI]);
        });
        for(const label pI : still)
        {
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

        gatherInOrder<label>(nPoints, bandPoints, [&](const label pI, std::vector<label>& mine)
        {
            if( endOf[pI] < 0 && candEnd[size_t(pI)*nCand] >= 0 ) mine.push_back(pI);
        });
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
    part_.next("layer rows: weights");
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
    part_.next("layer rows: cells to check");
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
    part_.next("layer rows: cells before");
    const label nCheck = label(checkCells.size());
    std::vector<scalar> vol0(nCheck), tet0(nCheck);
    mesh_.owner();      // (made here, not by the threads)
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nCheck)) schedule(static, 1024)
    # endif
    for(label i=0;i<nCheck;++i)
    {
        scalar v, t;
        label n;
        cellMeasure(mesh_, x0, cellPoints, checkCells[i], v, t, n);
        vol0[i] = v;
        tet0[i] = n > 0 && v > VSMALL ? t*n/v : scalar(0);
    }

    // What the rounds below make again: only what a hair with another
    // length reaches. The ends that stand on another end, the band's points
    // that take their move from an end, the cells to check at a point.
    const label nEndsAll = label(endPoint.size());
    std::vector<std::vector<label> > standsOn;      // (at an end: those on it)
    for(label hI=0;hI<nHairs;++hI)
    {
        const label r = hairPatch[hI] >= 0 ? endOf[root[hI]] : label(-1);
        if( r < 0 )
            continue;
        if( standsOn.empty() )
            standsOn.resize(nEndsAll);
        standsOn[r].push_back(endOf[tip[hI]]);
    }
    flatLists<label> bandOfEnd;
    bandOfEnd.make
    (
        nEndsAll, nBand,
        [&](const label k, const auto& put)
        {
            const size_t at = size_t(bandPoints[k])*nCand;
            for(label c=0;c<nCand && candEnd[at+c]>=0;++c)
                put(candEnd[at+c], k);
        },
        std::less<label>()
    );
    std::vector<label> checkAt(nCells, -1);
    for(label i=0;i<nCheck;++i)
        checkAt[checkCells[i]] = i;

    // ------------------------------------------------------------------
    // lengths, positions, check; shorten where a cell fails; repeat
    // ------------------------------------------------------------------
    const std::vector<scalar> wanted(room);
    std::vector<point> x(x0);
    std::vector<vector> endMove(nEndsAll, vector::zero);
    limitedGrowth growth(nHairs, nbStart, nb);
    // the growth of a hair changes along the wall by a limited slope
    auto limit = [&](const label hI, const std::vector<scalar>& grow)
    {
        scalar g = grow[hI];
        const scalar slope = hairSlope.empty() ? slope_ : hairSlope[hI];
        for(label i=nbStart[hI];i<nbStart[hI+1];++i)
        {
            const label other = nb[i];
            const scalar step = slope*nbLen[i];
            if( !targetHair[hI] )
                g = Foam::min(g, Foam::max(scalar(0), grow[other]) + step);
            else
            {
                // Limit the final depths, including at scope
                // boundaries. Only take back allowed motion:
                // a taper must never undo a quality backoff.
                const scalar delta = d0[other] + grow[other] - d0[hI];
                if( g > 0 )
                    g = Foam::max(scalar(0), Foam::min(g, delta + step));
                else if( g < 0 )
                    g = Foam::min(scalar(0), Foam::max(g, delta - step));
            }
        }
        // Preserve the conventional growth comparison at its rounding boundary.
        const scalar tolerance = 1e-12*(mag(grow[hI]) + 1);
        return g < grow[hI] - tolerance || g > grow[hI] + tolerance ? g : grow[hI];
    };
    // (all of it in the first round: the ends, the band, the cells)
    std::vector<char> endAgain(nEndsAll, 1);
    std::vector<label> movedEnds, movedPoints, bandAgain, cellsAgain, failed, tooLong;
    std::vector<char> cellFails(nCheck, 0);
    metOnce meetBand, meetCell, meetHair;
    std::vector<scalar> last(nHairs);           // (the growth of the round before)
    std::vector<label> otherLength;
    label nRounds = 0;
    label nFailedFirst = 0;
    for(;;)
    {
        part_.next("layer rows: loop slope");
        last.swap(grow);
        growth.run(room, limit);
        limitedGrowth::copy(growth(), grow);
        otherLength.clear();
        gatherInOrder<label>(nHairs, otherLength, [&](const label hI, std::vector<label>& mine)
        {
            if( grow[hI] != last[hI] && hairPatch[hI] >= 0 ) mine.push_back(hI);
        });
        for(const label hI : otherLength)
            endAgain[endOf[tip[hI]]] = 1;

        part_.next("layer rows: loop ends");
        // the hair ends
        movedEnds.clear();
        movedPoints.clear();
        for(size_t k=0;k<endOrder.size();++k)
        {
            const label eI = endOrder[k];
            if( !endAgain[eI] )
                continue;
            endAgain[eI] = 0;
            vector u(vector::zero), down(vector::zero);
            label n = 0;
            for(label i=ehStart[eI];i<ehStart[eI+1];++i)
            {
                const label hI = eh[i];
                const label r = endOf[root[hI]];
                const bool shorter = targetHair[hI] && grow[hI] < 0 && d0[hI] > VSMALL;
                const vector along = shorter ? Foam::min(-grow[hI]/d0[hI], scalar(1))*(x0[root[hI]] - x0[tip[hI]]) : vector::zero;
                u += shorter ? along : grow[hI]*dir[hI];
                if( goesDown[hI] ) down += along;
                if( r >= 0 )
                    u += endMove[r];
                ++n;
            }
            u /= scalar(Foam::max(n, label(1)));
            const label pI = endPoint[eI];
            const label bpI = bp[pI];
            if( kind[pI] == 2 )
                u = down/scalar(Foam::max(n, label(1)));
            else if( kind[pI] == 3 )
                u -= (u & slide[bpI])*slide[bpI];
            else if( kind[pI] == 4 )
                u = (u & slide[bpI])*slide[bpI];
            if( u == endMove[eI] )
                continue;
            endMove[eI] = u;
            x[pI] = x0[pI] + u;
            movedEnds.push_back(eI);
            movedPoints.push_back(pI);
            // (one before this end in the order takes it in the next round)
            if( !standsOn.empty() )
                for(size_t i=0;i<standsOn[eI].size();++i)
                    endAgain[standsOn[eI][i]] = 1;
        }

        part_.next("layer rows: loop band");
        // the band behind them
        meetBand(label(movedEnds.size()), nBand, bandAgain, [&](const label i, const auto& met)
        {
            for(const label k : bandOfEnd[movedEnds[i]])
                met(k);
        });
        eachItem(bandAgain, [&](const label k)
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
        });
        for(size_t i=0;i<bandAgain.size();++i)
            movedPoints.push_back(bandPoints[bandAgain[i]]);

        part_.next("layer rows: loop check");
        // the check
        if( nRounds == 0 )
            countList(cellsAgain, nCheck);
        else
            meetCell(label(movedPoints.size()), nCheck, cellsAgain, [&](const label i, const auto& met)
            {
                forAllRow(pointCells, movedPoints[i], j)
                {
                    const label at = checkAt[pointCells(movedPoints[i], j)];
                    if( at >= 0 )
                        met(at);
                }
            });
        // (a cell of the sheet keeps the share of its volume that it keeps
        // of its height: made thinner on purpose, it is not a bad cell. One
        // in the corner between two walls gets thinner both ways)
        const auto keeps = [&](const label cellI)
        {
            scalar share = 1;
            if( !sizing.hasTargets || !sheetCell[cellI] )
                return share;
            for(label bfI=firstSheetFace[cellI];bfI>=0;bfI=nextSheetFace[bfI])
            {
                const face& f = bFaces[bfI];
                scalar was = 0, is = 0;
                forAll(f, i)
                {
                    const label hI = hairInCell(f[i], cellI, f);
                    if( hI < 0 )
                        continue;
                    was += d0[hI];
                    is += d0[hI] + grow[hI];
                }
                if( was > VSMALL ) share *= Foam::min(scalar(1), Foam::max(scalar(0), is/was));
            }
            return share;
        };
        // (2: fails, and did not before)
        eachItem(cellsAgain, [&](const label i)
        {
            scalar v, t;
            label n;
            cellMeasure(mesh_, x, cellPoints, checkCells[i], v, t, n);
            const scalar q = n > 0 && v > VSMALL ? t*n/v : scalar(-1);
            const bool bad =
                (v < 0.3*vol0[i] && !(v > 0.3*vol0[i]*keeps(checkCells[i])))
             || (q < 0.02 && q < tet0[i] - 1e-9);
            cellFails[i] = !bad ? 0 : (cellFails[i] ? 1 : 2);
        });
        failed.erase
        (
            std::remove_if
            (
                failed.begin(), failed.end(),
                [&](const label i) { return !cellFails[i]; }
            ),
            failed.end()
        );
        gatherInOrder<label>(cellsAgain.size(), failed, [&](const label k, std::vector<label>& mine)
        {
            if( cellFails[cellsAgain[k]] == 2 )
                mine.push_back(cellsAgain[k]);
        });
        const label nFailed = label(failed.size());
        for(label k=0;k<nFailed;++k)
            cellFails[failed[k]] = 1;
        if( const char* name = std::getenv("CFMESH_ROWS_DEBUG") )
        {
            std::ofstream failLog
            (
                (std::string(name) + ".cells").c_str(),
                nRounds == 0 ? std::ios::out : std::ios::app
            );
            std::sort(failed.begin(), failed.end());
            for(label k=0;k<nFailed;++k)
            {
                const label i = failed[k], cellI = checkCells[i];
                scalar v, t;
                label n;
                cellMeasure(mesh_, x, cellPoints, cellI, v, t, n);
                const scalar q = n > 0 && v > VSMALL ? t*n/v : scalar(-1);
                point cc(vector::zero);
                forAllRow(cellPoints, cellI, j)
                    cc += x0[cellPoints(cellI, j)];
                cc /= scalar(cellPoints.sizeOfRow(cellI));
                failLog << nRounds << ' ' << cc.x() << ' ' << cc.y() << ' '
                    << cc.z() << ' ' << v/Foam::max(vol0[i], VSMALL) << ' '
                    << q << ' ' << tet0[i] << ' ' << label(sheetCell[cellI])
                    << ' ' << label(cellPoints.sizeOfRow(cellI)) << '\n';
                if( nRounds == 0 )
                    forAllRow(cellPoints, cellI, j)
                    {
                        const label pI = cellPoints(cellI, j);
                        failLog << "# " << x0[pI].x() << ' ' << x0[pI].y()
                            << ' ' << x0[pI].z() << ' ' << label(kind[pI])
                            << ' ' << label(isRoot[pI]) << ' '
                            << label(isTip[pI]) << ' ' << endOf[pI] << ' '
                            << candEnd[size_t(pI)*nCand] << ' '
                            << (x[pI] - x0[pI]).x() << ' '
                            << (x[pI] - x0[pI]).y() << ' '
                            << (x[pI] - x0[pI]).z() << '\n';
                    }
            }
        }
        if( nRounds == 0 )
            nFailedFirst = nFailed;
        if( nFailed == 0 )
            break;
        ++nRounds;

        part_.next("layer rows: loop shorten");
        // the hairs that move a point of a cell that fails
        meetHair(nFailed, nHairs, tooLong, [&](const label k, const auto& met)
        {
            const label cellI = checkCells[failed[k]];
            forAllRow(cellPoints, cellI, j)
            {
                const label pI = cellPoints(cellI, j);
                if( endOf[pI] >= 0 )
                {
                    const label eI = endOf[pI];
                    for(label i=ehStart[eI];i<ehStart[eI+1];++i)
                        met(eh[i]);
                }
                for(label c=0;c<nCand;++c)
                {
                    const label eI = candEnd[size_t(pI)*nCand + c];
                    if( eI < 0 )
                        break;
                    for(label i=ehStart[eI];i<ehStart[eI+1];++i)
                        met(eh[i]);
                }
                const label bpI = bp[pI];
                if( bpI >= 0 && isRoot[pI] )
                    forAllRow(hairsAtBp, bpI, i)
                    {
                        const label hI = hairsAtBp(bpI, i);
                        if( hI >= 0 && hI < nHairs && root[hI] == pI )
                            met(hI);
                    }
            }
        });
        label nShortened = 0;
        for(size_t i=0;i<tooLong.size();++i)
        {
            const label hI = tooLong[i];
            if( grow[hI] == 0 )
                continue;
            room[hI] =
                (nRounds > 8 || mag(grow[hI]) < 0.05*rowSize[hI])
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

    part_.next("layer rows: move and report");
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
    if( automaticReach )
        Info<< "Layer rows: backing depth follows each wall-normal target; "
            << "local ceiling " << maxAutomaticTargetRows << " rows; "
            << nCurvatureLimited << " hairs limited by local wall curvature"
            << endl;
    Info<< "Layer rows: the layer sheet may take " << share_ << " of "
        << (automaticReach ? maxAutomaticTargetRows : rows_)
        << " rows of cells: " << nLonger << " of " << nSheetHairs
        << " hairs made longer";
    if( nCould > 0 )
        Info<< ", on average from " << sumBefore/nCould << " to "
            << sumAfter/nCould << " (" << sumWanted/nCould << " wanted)";
    Info<< "; " << nGaveWay << " kept under 0.9 of what was wanted; "
        << nMoved << " points moved, " << label(checkCells.size())
        << " cells checked, " << nFailedFirst << " failed at first, "
        << nRounds << " rounds of shortening" << endl;

    if( sizing.hasTargets )
    {
        label measured = 0, within = 0, contracted = 0;
        for(label hI=0;hI<nHairs;++hI)
        {
            if( !targetHair[hI] || !usable[hI] )
                continue;
            const scalar height = (x[tip[hI]] - x[root[hI]]) & dir[hI];
            ++measured;
            if( mag(height - hairAsked[hI]) <= 0.1*hairAsked[hI] )
                ++within;
            if( height < d0[hI] - SMALL )
                ++contracted;
        }
        Info<< "Layer rows: " << within << " of " << measured
            << " measurable target hairs within 10% of requested normal depth; "
            << contracted << " contracted" << endl;
    }
    return nLonger;
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// ************************************************************************* //
