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

#include "cartesianMeshGenerator.H"
#include "meshOctree.H"
#include "triSurf.H"
#include "primitivePatch.H"
#include "PatchTools.H"
#include "indexedOctree.H"
#include "treeDataPrimitivePatch.H"
#include "SHA1.H"
#include <algorithm>
#include <array>
#include <stdexcept>

namespace Foam
{
namespace
{
// Zones are joined by original polygon edges. Triangulation would introduce
// diagonals that can spuriously join two otherwise separate bodies.
label closedZones(const primitivePatch& patch, labelList& zone, labelList& euler, labelHashSet& defects)
{
    if( patch.empty() ) return 0;
    forAll(patch.edgeFaces(), e)
    {
        if( patch.edgeFaces()[e].size() == 2 ) continue;
        const edge& bad = patch.edges()[e];
        defects.insert(patch.meshPoints()[bad.start()]);
        defects.insert(patch.meshPoints()[bad.end()]);
    }
    if( defects.size() || patch.checkPointManifold(false, &defects) ) return -1;
    const label count = PatchTools::markZones(patch, boolList(patch.nEdges(), false), zone);
    euler.setSize(count, 0);
    for( const label body : zone ) ++euler[body];
    for( const labelList& faces : patch.edgeFaces() ) --euler[zone[faces[0]]];
    for( const labelList& faces : patch.pointFaces() ) ++euler[zone[faces[0]]];
    return count;
}

// A local retry can change mesh labels and cyclic face start indices. Compare
// the oriented physical polygons of every other patch, including open boundaries.
word patchGeometry(const polyMeshGen& mesh, const label patchI)
{
    const auto& patch = mesh.boundaries()[patchI];
    std::vector<std::string> polygons;
    polygons.reserve(patch.patchSize());
    for( label f = 0; f < patch.patchSize(); ++f )
    {
        const face& polygon = mesh.faces()[patch.patchStart() + f];
        std::vector<std::array<scalar, 3>> corners;
        corners.reserve(polygon.size());
        for( const label v : polygon )
        {
            const point& x = mesh.points()[v];
            std::array<scalar, 3> corner;
            for( direction d = 0; d < 3; ++d ) corner[d] = x[d] == 0 ? 0 : x[d];
            corners.push_back(corner);
        }
        std::rotate(corners.begin(), std::min_element(corners.begin(), corners.end()), corners.end());
        SHA1 ring;
        for( const auto& corner : corners )
            ring.append(reinterpret_cast<const char*>(corner.data()), 3*sizeof(scalar));
        polygons.push_back(ring.digest().str());
    }
    std::sort(polygons.begin(), polygons.end());
    SHA1 geometry(patch.patchType());
    for( const auto& polygon : polygons ) geometry.append(polygon);
    return word(geometry.digest().str());
}

using patchTree = indexedOctree<treeDataPrimitivePatch<primitivePatch>>;

// Assign every connected shell to one opposite shell. Sampling both directions
// prevents an extra small shell from replacing a missing one in the count.
bool matchShells
(
    const primitivePatch& from, const labelList& fromZone,
    const primitivePatch& to, const labelList& toZone,
    labelList& mapping, const scalar tolerance, const bool measure
)
{
    treeBoundBox bounds(to.localPoints());
    const vector pad(vector::one * max(SMALL*bounds.mag(), VSMALL));
    bounds.min() -= pad;
    bounds.max() += pad;
    const patchTree tree
    (
        treeDataPrimitivePatch<primitivePatch>(true, to, SMALL), bounds, 8, 10, 3
    );
    auto sample = [&](const point& x, label z)
    {
        const pointIndexHit nearest = tree.findNearest(x, GREAT);
        if( !nearest.hit() ) return false;
        const label other = toZone[nearest.index()];
        if( mapping[z] < 0 ) mapping[z] = other;
        return mapping[z] == other && (!measure || magSqr(x-nearest.hitPoint()) <= sqr(tolerance));
    };
    forAll(from, f)
    {
        const label z = fromZone[f];
        const point centre = from.faceCentres()[f];
        if( !sample(centre, z) ) return false;
        if( !measure ) continue;
        for( const label v : from[f] )
        {
            const point& x = from.points()[v];
            if( !sample(x, z) || !sample(0.5*(x+centre), z) ) return false;
        }
    }
    return true;
}
}

bool cartesianMeshGenerator::assessClosedWall
(
    const word& region, const scalar tolerance, const label attempt,
    const scalar minimumSize, dictionary& boxes, HashTable<word>& protectedPatches
) const
{
    const triSurf& surface = *surfacePtr_;
    const wordList names = surface.patchNames();
    boolList selected(names.size(), false);
    wordHashSet destinations;
    for( const word& part : closedWallParts_ )
    {
        const label r = findIndex(names, part);
        if( r < 0 ) throw std::runtime_error("Surface preprocessing lost a selected region.");
        selected[r] = true;
        const auto mapped = cutPatchDestinations_.find(part);
        destinations.insert(mapped == cutPatchDestinations_.end() ? part : mapped());
    }
    forAll(names, r)
    {
        if( selected[r] ) continue;
        const auto mapped = cutPatchDestinations_.find(names[r]);
        const word& dest = mapped == cutPatchDestinations_.end() ? names[r] : mapped();
        if( destinations.found(dest) )
            throw std::runtime_error("Closed-wall recovery requires a destination separate from unrelated regions.");
    }
    DynamicList<face> wallFaces;
    const auto& boundaries = mesh_.boundaries();
    forAll(boundaries, i)
    {
        const auto& patch = boundaries[i];
        if( !destinations.found(patch.patchName()) ) continue;
        if( patch.patchType() != "wall" )
            throw std::runtime_error("Assign the selected closed region to a wall patch before recovery.");
        for( label f = 0; f < patch.patchSize(); ++f )
            wallFaces.append(mesh_.faces()[patch.patchStart() + f]);
    }

    DynamicList<face> triangles;
    forAll(surface, t)
    {
        if( !selected[surface[t].region()] ) continue;
        face triangle(3);
        forAll(triangle, i) triangle[i] = surface[t][i];
        triangles.append(triangle);
    }
    const faceList sourceFaces(triangles);
    const primitivePatch source(faceList::subList(sourceFaces, sourceFaces.size()), surface.points());
    labelList sourceZone, meshZone, sourceEuler, meshEuler;
    labelHashSet defects;
    const label expected = closedZones(source, sourceZone, sourceEuler, defects);
    if( expected <= 0 )
        throw std::runtime_error("Selected wall must consist of closed manifold surface bodies.");
    const faceList faces(wallFaces);
    const primitivePatch written(faceList::subList(faces, faces.size()), mesh_.points());
    const label actual = closedZones(written, meshZone, meshEuler, defects);
    bool match = actual == expected && (expected > 1 || sourceEuler[0] == meshEuler[0]);
    if( match && (attempt || expected > 1) )
    {
        labelList forward(expected,-1), reverse(expected,-1);
        match = matchShells(source,sourceZone,written,meshZone,forward,tolerance,attempt>0)
             && matchShells(written,meshZone,source,sourceZone,reverse,tolerance,attempt>0);
        forAll(forward,z)
            if( match && (reverse[forward[z]] != z || sourceEuler[z] != meshEuler[forward[z]]) ) match=false;
    }
    Info<< "Closed wall " << region << ": input bodies " << expected;
    if( actual < 0 ) Info<< ", non-manifold wall at " << defects.size() << " vertices";
    else Info<< ", written bodies " << actual;
    Info<< ", correspondence " << (match ? "accepted" : "unresolved") << endl;
    if( (!match && protectedPatches.empty()) || (match && !protectedPatches.empty()) )
    {
        HashTable<word> current;
        forAll(boundaries, p)
        {
            const word& name = boundaries[p].patchName();
            if( !destinations.found(name) ) current.insert(name, patchGeometry(mesh_, p));
        }
        if( protectedPatches.empty() ) protectedPatches.transfer(current);
        else if( current != protectedPatches )
        {
            Info<< "Closed-wall recovery also changed the polygons of an unrelated boundary:";
            forAllConstIter(HashTable<word>, current, it)
                if( !protectedPatches.found(it.key()) || protectedPatches[it.key()] != it() )
                    Info<< ' ' << it.key();
            Info<< endl;
            return false;
        }
    }
    if( match || attempt >= 3 || !octreePtr_ ) return match;

    // The boundary octree includes patch refinement already requested by the user.
    const labelList badPoints = defects.sortedToc();
    const label count = badPoints.empty() ? expected : badPoints.size();
    List<point> lo(count, point::max), hi(count, point::min);
    scalarField h(count, GREAT);
    const auto cellSize = [&](const point& x)
    {
        const label leaf = octreePtr_->findLeafContainingVertex(x);
        return leaf < 0 ? scalar(GREAT) : octreePtr_->returnLeaf(leaf).size(octreePtr_->rootBox());
    };
    if( badPoints.size() )
    {
        // A pinched vertex or a non-manifold edge has an exact location.
        // Refining an entire propeller for one such vertex is prohibitively expensive.
        forAll(badPoints, i)
        {
            const point& x = mesh_.points()[badPoints[i]];
            h[i] = cellSize(x);
            lo[i] = x - h[i]*vector::one;
            hi[i] = x + h[i]*vector::one;
        }
    }
    else
    {
        // A completely missing body provides no wall vertices to refine at.
        forAll(sourceFaces, f)
        {
            const label z = sourceZone[f];
            for( const label v : sourceFaces[f] )
            {
                const point& x = surface.points()[v];
                lo[z] = min(lo[z], x);
                hi[z] = max(hi[z], x);
            }
            h[z] = min(h[z], cellSize(source.faceCentres()[f]));
        }
    }
    scalar estimate = 0;
    forAll(h, z)
    {
        const scalar size = 0.5*h[z];
        if( h[z] >= GREAT || size < minimumSize )
        {
            Info<< "Closed-wall refinement reached the local size limit for body " << z << endl;
            boxes.clear();
            return false;
        }
        const vector span = hi[z]-lo[z]+2*h[z]*vector::one;
        scalar cost = (span.x()/size)*(span.y()/size)*(span.z()/size);
        if( estimate + cost > 250000 && badPoints.empty() )
        {
            // Parallel inclined bodies can occupy nearly the same grid box.
            // Credit only the largest single known intersection, at the coarser
            // density: this remains an upper bound even with triple overlaps.
            scalar credit = 0;
            for( label i = max(label(0), z - 32); i < z; ++i )
            {
                const point upper = min(hi[z] + h[z]*vector::one, hi[i] + h[i]*vector::one);
                const point lower = max(lo[z] - h[z]*vector::one, lo[i] - h[i]*vector::one);
                const vector shared = max(upper - lower, vector::zero);
                const scalar coarse = 0.5*max(h[z], h[i]);
                credit = max(credit, (shared.x()/coarse)*(shared.y()/coarse)*(shared.z()/coarse));
            }
            cost -= credit;
        }
        estimate += cost;
        if( estimate > 250000 )
        {
            Info<< "Closed-wall refinement exceeds the 250000 box-cell budget" << endl;
            boxes.clear();
            return false;
        }
        dictionary box;
        box.add("type",word("box"));
        box.add("centre",0.5*(lo[z]+hi[z]));
        box.add("lengthX",span.x());
        box.add("lengthY",span.y());
        box.add("lengthZ",span.z());
        box.add("cellSize",size);
        word key("closedWallRetry"+Foam::name(attempt)+"_"+Foam::name(z));
        if( meshDict_.isDict("objectRefinements") && meshDict_.subDict("objectRefinements").found(key) )
            throw std::runtime_error("Refinement name already in use: "+std::string(key));
        boxes.add(key,box);
    }
    return false;
}
}
