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
    sharpEdgeFaceSplitter: see sharpEdgeFaceSplitter.H
\*---------------------------------------------------------------------------*/

#include "sharpEdgeFaceSplitter.H"
#include "parallelLists.H"
#include "polyMeshGenModifier.H"
#include "polyMeshGenAddressing.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "VRWGraph.H"

#include <algorithm>
#include <cmath>
#include <map>
#include <unordered_map>
#include <vector>

namespace Foam
{

namespace
{

//- Skewness of the face between two thin cells across a wedge of half-angle
//- a whose widths have ratio r (see the class description)
scalar wedgeSkewness(const scalar a, const scalar r)
{
    const scalar c = std::cos(a), s = std::sin(a);
    return (2*r/(1 + r))*c/(0.2*std::sqrt(sqr((1 - r)*c) + sqr((1 + r)*s)));
}

typedef std::pair<label, label> edgeKey;

edgeKey key(const label a, const label b)
{
    return a < b ? edgeKey(a, b) : edgeKey(b, a);
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

sharpEdgeFaceSplitter::sharpEdgeFaceSplitter
(
    polyMeshGen& mesh,
    const meshOctree& octree
)
:
    mesh_(mesh),
    octree_(octree)
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

scalar sharpEdgeFaceSplitter::stripRatio
(
    const scalar halfAngle,
    const scalar skewness
)
{
    // wedgeSkewness rises monotonically with r on (0, 1]
    if( wedgeSkewness(halfAngle, 1.0) <= skewness )
        return 1.0;
    scalar lo = 0.02, hi = 1.0;
    for(label i = 0; i < 50; ++i)
    {
        const scalar mid = 0.5*(lo + hi);
        if( wedgeSkewness(halfAngle, mid) > skewness )
            hi = mid;
        else
            lo = mid;
    }
    return lo;
}


label sharpEdgeFaceSplitter::split
(
    const labelHashSet& layeredPatches,
    const scalar targetSkewness,
    const labelHashSet& excludedCells
)
{
    splitFaces_.clear();
    const faceListPMG& faces = mesh_.faces();
    const labelList& owner = mesh_.owner();
    const pointFieldPMG& points = mesh_.points();
    const PtrList<boundaryPatch>& patches = mesh_.boundaries();
    const label nInternal = mesh_.nInternalFaces();

    // Turning angle beyond which equal cells exceed the target
    const scalar maxHalfAngle = std::atan(2.5/targetSkewness);
    const scalar cosMinTurn = std::cos(M_PI - 2*maxHalfAngle);

    // Boundary edges with the boundary faces using them, in the order of their
    // points: in groups of points next to each other, sorted by themselves
    struct edgeOf
    {
        label a, b, faceI;
        bool operator<(const edgeOf& e) const { return a != e.a ? a < e.a : b != e.b ? b < e.b : faceI < e.faceI; }
    };
    std::vector<edgeOf> edgeFaces;
    gatherInOrder<edgeOf>(faces.size() - nInternal, edgeFaces, [&](const label i, std::vector<edgeOf>& mine)
    {
        const face& f = faces[nInternal + i];
        forAll(f, k)
        {
            const edgeKey e = key(f[k], f.nextLabel(k));
            mine.push_back(edgeOf{e.first, e.second, nInternal + i});
        }
    });
    {
        const label nGroups = 256;
        const long long nPoints = Foam::max(label(points.size()), label(1));
        std::vector<std::vector<label>> inGroup;
        listByGroup(edgeFaces.size(), nGroups, inGroup, [&](const label i) { return label(edgeFaces[i].a*(long long)(nGroups)/nPoints); });
        std::vector<edgeOf> sorted(edgeFaces.size());
        std::vector<label> start(nGroups + 1, 0);
        for(label g = 0; g < nGroups; ++g)
            start[g + 1] = start[g] + label(inGroup[g].size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(edgeFaces.size())) schedule(dynamic, 1)
        # endif
        for(label g = 0; g < nGroups; ++g)
        {
            forAll(inGroup[g], i)
                sorted[start[g] + i] = edgeFaces[inGroup[g][i]];
            std::sort(sorted.begin() + start[g], sorted.begin() + start[g + 1]);
        }
        edgeFaces.swap(sorted);
    }

    // Newell area vector and point average. (face::area(points) with a
    // pointFieldPMG resolves to OpenFOAM's static face::area(PointField)
    // template, i.e. the area of the whole point cloud.)
    auto areaOf = [&](const label faceI)
    {
        const face& f = faces[faceI];
        vector a = vector::zero;
        forAll(f, i)
            a += points[f[i]] ^ points[f.nextLabel(i)];
        return vector(0.5*a);
    };
    auto centreOf = [&](const label faceI)
    {
        const face& f = faces[faceI];
        point c = vector::zero;
        forAll(f, i)
            c += points[f[i]];
        return point(c/f.size());
    };
    auto unitNormal = [&](const label faceI)
    {
        const vector a = areaOf(faceI);
        return vector(a/(mag(a) + VSMALL));
    };

    // Choose one face per sharp convex edge: the larger of the two
    std::map<label, edgeKey> splitAt;     // face -> crease edge
    std::map<label, scalar> halfAngleAt;  // face -> wedge half-angle
    label nLayeredEdges = 0, nSharp = 0, nConvex = 0, nFolded = 0;
    scalar minDot = 2;
    point minDotAt = vector::zero;
    // (the edges between two layered faces, with how far these turn: all but
    // a few turn less than the rest of this is for)
    struct layeredEdge { label at; scalar dot; };
    std::vector<layeredEdge> layered;
    gatherInOrder<layeredEdge>(edgeFaces.size(), layered, [&](const label i, std::vector<layeredEdge>& mine)
    {
        const edgeOf& e = edgeFaces[i];
        const auto same = [&](const label j) { return j >= 0 && j < label(edgeFaces.size()) && edgeFaces[j].a == e.a && edgeFaces[j].b == e.b; };
        if( same(i - 1) || !same(i + 1) || same(i + 2) )
            return;
        const label fA = e.faceI, fB = edgeFaces[i + 1].faceI;
        if
        (
            !layeredPatches.found(mesh_.faceIsInPatch(fA))
         || !layeredPatches.found(mesh_.faceIsInPatch(fB))
        )
            return;
        mine.push_back(layeredEdge{i, unitNormal(fA) & unitNormal(fB)});
    });
    for(const layeredEdge& le : layered)
    {
        const label fA = edgeFaces[le.at].faceI, fB = edgeFaces[le.at + 1].faceI;
        const edgeKey crease(edgeFaces[le.at].a, edgeFaces[le.at].b);
        ++nLayeredEdges;
        if( le.dot < minDot )
        {
            minDot = le.dot;
            minDotAt = 0.5*(points[crease.first] + points[crease.second]);
        }
        if( le.dot > cosMinTurn )
            continue;

        const vector nA = unitNormal(fA), nB = unitNormal(fB);
        ++nSharp;

        // convex for the wall: B bends away from the domain (normals point out)
        const point cA = centreOf(fA);
        const point cB = centreOf(fB);
        if( ((cB - cA) & nA) <= 0 )
            continue;
        ++nConvex;

        const label chosen =
            mag(areaOf(fA)) >= mag(areaOf(fB)) ? fA : fB;
        if( excludedCells.found(owner[chosen]) )
            continue;
        if( splitAt.count(chosen) )
            continue;  // one split per face
        const scalar halfAngle =
            0.5*(M_PI - std::acos(Foam::max(-1.0, Foam::min(1.0, nA & nB))));
        // a pair folded (almost) flat back on itself has no wedge to split
        // (and the wedge skewness would divide by zero): leave it
        if( halfAngle < 1e-3 )
        {
            ++nFolded;
            continue;
        }
        splitAt[chosen] = crease;
        halfAngleAt[chosen] = halfAngle;
    }

    if( nFolded )
        Info<< "Sharp-edge face split: " << nFolded << " face pairs folded flat"
            << " back on each other left unsplit" << endl;
    Info<< "Sharp-edge face split: " << nLayeredEdges << " edges between layered"
        << " faces, " << nSharp << " turning more than "
        << 180 - 2*maxHalfAngle*180/M_PI << " deg, " << nConvex << " convex"
        << " (min normal dot " << minDot << " at " << minDotAt << ")" << endl;

    if( splitAt.empty() )
        return 0;

    // Surface region of each mesh patch, for projecting new points
    const triSurf& surf = octree_.surface();
    labelList regionOfPatch(patches.size(), -1);
    forAll(patches, patchI)
        forAll(surf.patches(), regionI)
            if( surf.patches()[regionI].name() == patches[patchI].patchName() )
                regionOfPatch[patchI] = regionI;

    // New points on the spoke edges (the face edges leaving the crease),
    // at the strip ratio from the crease end
    polyMeshGenModifier modifier(mesh_);
    pointFieldPMG& pts = modifier.pointsAccess();
    std::map<edgeKey, std::vector<std::pair<scalar, label>>> edgePoints;
    std::map<label, std::pair<label, label>> stripPoints;  // face -> (Pb, Pa)

    for(const auto& sf : splitAt)
    {
        const label faceI = sf.first;
        const face& f = faces[faceI];
        const label n = f.size();

        // crease edge as (f[k], f[k+1]) in face order
        label k = -1;
        forAll(f, i)
            if( key(f[i], f.nextLabel(i)) == sf.second )
                k = i;
        if( k < 0 || n < 3 )
            continue;
        const label a = f[k], b = f[(k + 1) % n];
        const label nb = f[(k + 2) % n];
        const label pa = f[(k - 1 + n) % n];
        if( nb == pa && n == 3 )
        {
            // triangle: both spokes end at the same point, still fine
        }

        const scalar r = stripRatio(halfAngleAt[faceI], 0.7*targetSkewness);
        const label region = regionOfPatch[mesh_.faceIsInPatch(faceI)];

        auto newPoint = [&](const label from, const label to) -> label
        {
            const point p0 = pts[from], p1 = pts[to];
            point p = p0 + r*(p1 - p0);
            if( region >= 0 )
            {
                point q;
                scalar dSq;
                label tri;
                octree_.findNearestSurfacePointInRegion(q, dSq, tri, region, p);
                if( dSq < sqr(0.1*mag(p1 - p0)) )
                    p = q;
            }
            const label label_ = pts.size();
            pts.append(p);
            const edgeKey e = key(from, to);
            // parameter along the edge measured from its smaller label
            const scalar t = (from == e.first) ? r : 1 - r;
            edgePoints[e].emplace_back(t, label_);
            return label_;
        };

        const label Pb = newPoint(b, nb);
        const label Pa = newPoint(a, pa);
        stripPoints[faceI] = std::make_pair(Pb, Pa);
    }

    for(auto& ep : edgePoints)
        std::sort(ep.second.begin(), ep.second.end());

    // Insert the new points into every face using a split edge
    auto withEdgePoints = [&](const face& f)
    {
        DynList<label, 16> out;
        forAll(f, i)
        {
            const label p = f[i], q = f.nextLabel(i);
            out.append(p);
            auto it = edgePoints.find(key(p, q));
            if( it == edgePoints.end() )
                continue;
            if( p < q )
                for(auto e = it->second.begin(); e != it->second.end(); ++e)
                    out.append(e->second);
            else
                for(auto e = it->second.rbegin(); e != it->second.rend(); ++e)
                    out.append(e->second);
        }
        face result(out.size());
        forAll(out, i)
            result[i] = out[i];
        return result;
    };

    faceListPMG& facesAccess = modifier.facesAccess();
    // (the points at the split edges: few faces have two of them)
    rawList<char> atSplit;
    fillList(atSplit, pts.size(), char(0));
    for(const auto& ep : edgePoints)
        atSplit[ep.first.first] = atSplit[ep.first.second] = 1;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(nInternal)) schedule(static)
    # endif
    for(label faceI = 0; faceI < nInternal; ++faceI)
    {
        const face& f = facesAccess[faceI];
        bool touched = false;
        forAll(f, i)
            if( atSplit[f[i]] && atSplit[f.nextLabel(i)] && edgePoints.count(key(f[i], f.nextLabel(i))) )
                touched = true;
        if( touched )
            facesAccess[faceI] = withEdgePoints(f);
    }

    // New boundary: split faces become strip + remainder
    wordList patchNames(patches.size());
    forAll(patches, patchI)
        patchNames[patchI] = patches[patchI].patchName();

    VRWGraph newFaces;
    labelLongList newOwners, newPatches;
    label nSplit = 0;
    for(label faceI = nInternal; faceI < faces.size(); ++faceI)
    {
        const label patchI = mesh_.faceIsInPatch(faceI);
        const face f = withEdgePoints(faces[faceI]);

        auto it = stripPoints.find(faceI);
        if( it == stripPoints.end() )
        {
            newFaces.appendList(f);
            newOwners.append(owner[faceI]);
            newPatches.append(patchI);
            continue;
        }

        // f now reads ... pa', Pa, a, b, Pb, nb' ... (cyclic); cut it
        // along Pb-Pa into the strip (Pa a b Pb) and the remainder
        const label Pb = it->second.first, Pa = it->second.second;
        label iPa = -1, iPb = -1;
        forAll(f, i)
        {
            if( f[i] == Pa ) iPa = i;
            if( f[i] == Pb ) iPb = i;
        }
        if( iPa < 0 || iPb < 0 )
        {
            newFaces.appendList(f);
            newOwners.append(owner[faceI]);
            newPatches.append(patchI);
            continue;
        }

        DynList<label> strip, rest;
        for(label i = iPa; ; i = (i + 1) % f.size())
        {
            strip.append(f[i]);
            if( i == iPb )
                break;
        }
        for(label i = iPb; ; i = (i + 1) % f.size())
        {
            rest.append(f[i]);
            if( i == iPa )
                break;
        }

        {
            labelList pts(f.size());
            forAll(f, i) pts[i] = f[i];
            splitFaces_.emplace_back(owner[faceI], pts);
        }
        newFaces.appendList(strip);
        newOwners.append(owner[faceI]);
        newPatches.append(patchI);
        newFaces.appendList(rest);
        newOwners.append(owner[faceI]);
        newPatches.append(patchI);
        ++nSplit;
    }

    modifier.replaceBoundary(patchNames, newFaces, newOwners, newPatches);
    mesh_.clearAddressingData();

    return nSplit;
}

} // End namespace Foam
