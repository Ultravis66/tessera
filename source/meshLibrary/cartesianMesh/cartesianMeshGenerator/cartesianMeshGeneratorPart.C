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

// The closing repairs on a part of a large mesh: the cells round the faces that fail.

#include "cartesianMeshGenerator.H"
#include "polyMeshGenAddressing.H"
#include "threadBudget.H"
#include "scopeTimer.H"
#include "parallelLists.H"
#include "polyMeshGenModifier.H"
#include <cstdint>

namespace Foam
{

// How many of these faces are of that kind
static label numberOf(const std::vector<char>& kind, const label from, const label to, const char which)
{
    label n = 0;
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(listThreads(to - from)) schedule(static) reduction(+ : n)
    # endif
    for( label f = from; f < to; ++f ) if( kind[f] == which ) ++n;
    return n;
}


// The cells with a point of those faces, and those round them, ring by ring; where one of them stands in a column of layer
// cells, the whole column.
std::vector<char> cartesianMeshGenerator::cellsRound(const labelHashSet& failed, const label rings, const label ringsAfter) const
{
    scopeTimer timer_("part: cells round the failing faces");
    const faceListPMG& faces = mesh_.faces();
    const cellListPMG& cells = mesh_.cells();
    const labelList& own = mesh_.owner();
    const labelList& nei = mesh_.neighbour();
    const VRWGraph& pointCells = mesh_.addressingData().pointCells();
    const label nInt = mesh_.nInternalFaces();
    const int nThr = threadBudget::requested();
    std::vector<char> in(cells.size(), 0);          // (the same cells for any number of threads, not in the same order)
    std::vector<char> seen(mesh_.points().size(), 0);
    std::vector<label> front;                       // points whose cells come next
    forAllConstIter(labelHashSet, failed, it)
        for( const label v : faces[it.key()] ) if( !seen[v] ) { seen[v] = 1; front.push_back(v); }
    const auto grow = [&](const label n)
    {
        for( label r = 0; r < n; ++r )
        {
            std::vector<std::vector<label>> got(nThr);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(nThr) schedule(static, 1)
            # endif
            for( int k = 0; k < nThr; ++k )
                for( size_t i = front.size()*k/nThr; i < front.size()*(k + 1)/nThr; ++i )
                    forAllRow(pointCells, front[i], j)
                    {
                        const label c = pointCells(front[i], j);
                        if( __atomic_exchange_n(&in[c], char(1), __ATOMIC_RELAXED) ) continue;
                        for( const label f : cells[c] ) for( const label v : faces[f] )
                            if( !__atomic_exchange_n(&seen[v], char(1), __ATOMIC_RELAXED) ) got[k].push_back(v);
                    }
            front.clear();
            for( const auto& g : got ) front.insert(front.end(), g.begin(), g.end());
        }
    };
    grow(rings);
    // The columns: from each wall face with layers through the face opposite, as long as there is one. (All are looked at
    // before any is added: else what one thread adds could bring in the columns another looks at.)
    {
        std::vector<std::vector<label>> add(1);
        forAll(mesh_.boundaries(), p)
        {
            const boundaryPatch& b = mesh_.boundaries()[p];
            if( !finalLayerNames_.found(b.patchName()) ) continue;
            const label first = b.patchStart(), n = b.patchSize();
            # ifdef USE_OMP
            # pragma omp parallel num_threads(nThr)
            # endif
            {
                std::vector<label> column, mine;
                # ifdef USE_OMP
                # pragma omp for schedule(static, 256)
                # endif
                for( label w = first; w < first + n; ++w )
                {
                    column.clear();
                    label f = w, c = own[w];
                    bool any = false;
                    for( label k = 0; k < 200; ++k )
                    {
                        column.push_back(c);
                        any = any || in[c];
                        if( cells[c].size() != faces[f].size() + 2 ) break;
                        label opposite = -1, nOpposite = 0;
                        for( const label g : cells[c] )
                        {
                            if( g == f || faces[g].size() != faces[f].size() ) continue;
                            bool shares = false;
                            for( const label v : faces[g] ) for( const label u : faces[f] ) if( u == v ) shares = true;
                            if( !shares ) { opposite = g; ++nOpposite; }
                        }
                        if( nOpposite != 1 || opposite >= nInt ) break;
                        f = opposite;
                        c = own[f] == c ? nei[f] : own[f];
                    }
                    if( any ) for( const label x : column ) if( !in[x] ) mine.push_back(x);
                }
                # ifdef USE_OMP
                # pragma omp critical(columnsOfPart)
                # endif
                add[0].insert(add[0].end(), mine.begin(), mine.end());
            }
        }
        for( const label x : add[0] )
        {
            if( in[x] ) continue;
            in[x] = 1;
            for( const label g : cells[x] ) for( const label v : faces[g] ) if( !seen[v] ) { seen[v] = 1; front.push_back(v); }
        }
    }
    grow(ringsAfter);
    return in;
}


const char* const cartesianMeshGenerator::rimOfPart = "rimOfPart";


// The mesh is that part from here on: its cells and faces in the order they had, and the faces to the rest of the mesh in
// a patch of their own at the end. Returned: the whole mesh, untouched, and what is needed to put the part back into it.
std::unique_ptr<cartesianMeshGenerator::restOfMesh> cartesianMeshGenerator::takePart(std::vector<char>&& in)
{
    scopeTimer timer_("part: taken out");
    std::unique_ptr<restOfMesh> out(new restOfMesh);
    restOfMesh& r = *out;
    r.in.swap(in);
    const int nThr = threadBudget::requested();
    polyMeshGenModifier mod(mesh_);
    const label nF = mesh_.faces().size(), nC = mesh_.cells().size(), nP = mesh_.points().size();
    const label nInt = mesh_.nInternalFaces();
    r.nInternal = nInt;
    {
        const labelList& own = mesh_.owner();
        const labelList& nei = mesh_.neighbour();
        r.kind.resize(nF);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            const char a = r.in[own[f]], b = f < nInt ? r.in[nei[f]] : a;
            r.kind[f] = a ? (b ? restOfMesh::ofPart : restOfMesh::rimOwnedByPart) : (b ? restOfMesh::rimOwnedByRest : restOfMesh::ofRest);
        }
    }
    forAll(mesh_.boundaries(), p)
    {
        const boundaryPatch& b = mesh_.boundaries()[p];
        r.names.append(b.patchName()); r.types.append(b.patchType());
        r.starts.append(b.patchStart()); r.sizes.append(b.patchSize());
    }
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    mod.facesAccess().exchange(r.faces, r.nFaces);
    mod.cellsAccess().exchange(r.cells, r.nCells);
    mod.pointsAccess().exchange(r.points, r.nPoints);

    // the faces: inside, patch by patch, then the rim
    gatherInOrder<label>(nF, r.rim, [&](const label f, std::vector<label>& mine) { if( r.kind[f] >= restOfMesh::rimOwnedByRest ) mine.push_back(f); });
    std::vector<label> faceNo, cellNo, pointNo;
    const label nMine = numberInOrder(faceNo, nF, [&](const label f) { return r.kind[f] == restOfMesh::ofPart; });
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < label(r.rim.size()); ++k ) faceNo[r.rim[k]] = nMine + k;
    const label nPartCells = numberInOrder(cellNo, nC, [&](const label c) { return r.in[c] != 0; });
    std::vector<char> used(nP, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label f = 0; f < nF; ++f )
        if( faceNo[f] >= 0 ) for( const label v : r.faces[f] ) __atomic_store_n(&used[v], char(1), __ATOMIC_RELAXED);
    const label nPartPoints = numberInOrder(pointNo, nP, [&](const label v) { return used[v] != 0; });

    pointFieldPMG& points = mod.pointsAccess();
    points.setSize(nPartPoints);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label v = 0; v < nP; ++v ) if( pointNo[v] >= 0 ) points[pointNo[v]] = r.points[v];
    faceListPMG& faces = mod.facesAccess();
    faces.setSize(nMine + r.rim.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label f = 0; f < nF; ++f )
    {
        if( faceNo[f] < 0 ) continue;
        const face& g = r.faces[f];
        face& h = faces[faceNo[f]];
        const label n = g.size();
        h.setSize(n);
        const bool turn = r.kind[f] == restOfMesh::rimOwnedByRest;
        for( label i = 0; i < n; ++i ) h[i] = pointNo[g[turn ? n - 1 - i : i]];
    }
    cellListPMG& cells = mod.cellsAccess();
    cells.setSize(nPartCells);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label c = 0; c < nC; ++c )
    {
        if( cellNo[c] < 0 ) continue;
        const cell& g = r.cells[c];
        cell& h = cells[cellNo[c]];
        h.setSize(g.size());
        forAll(g, i) h[i] = faceNo[g[i]];
    }
    // (kind: the faces of a patch are one after the other)
    PtrList<boundaryPatch>& bnd = mod.boundariesAccess();
    bnd.clear();
    bnd.setSize(r.names.size() + 1);
    label start = numberOf(r.kind, 0, nInt, restOfMesh::ofPart);
    forAll(r.names, p)
    {
        const label n = numberOf(r.kind, r.starts[p], r.starts[p] + r.sizes[p], restOfMesh::ofPart);
        bnd.set(p, new boundaryPatch(r.names[p], r.types[p], n, start));
        start += n;
    }
    bnd.set(r.names.size(), new boundaryPatch(rimOfPart, rimOfPart, r.rim.size(), start));
    if( start != nMine )
        FatalErrorInFunction << "The faces of a part of the mesh do not add up: " << start << ", " << nMine << abort(FatalError);
    return out;
}


// Does the rim of the part still have the points and faces it had, whatever their labels? rimOf: the face of the whole that
// each face of the rim is now; wholePoint: of the part's points, that of the whole, on the rim. Else a line says where not.
bool cartesianMeshGenerator::rimFits(const restOfMesh& r, std::vector<label>& rimOf, std::vector<label>& wholePoint, const char* after) const
{
    const int nThr = threadBudget::requested();
    const label nPatches = r.names.size(), nRim = r.rim.size();
    const PtrList<boundaryPatch>& now = mesh_.boundaries();
    rimOf.assign(nRim, -1);
    wholePoint.clear();
    bool same = now.size() == nPatches + 1 && now[nPatches].patchName() == rimOfPart;
    for( label p = 0; same && p < nPatches; ++p ) same = now[p].patchName() == r.names[p];
    if( !same )
    {
        Info<< "Part of the mesh: its patches are others " << after << endl;
        return false;
    }
    const label rimStart = now[nPatches].patchStart(), nNow = now[nPatches].patchSize();
    const faceListPMG& faces = mesh_.faces();
    const pointFieldPMG& points = mesh_.points();

    // Each face named by the coordinates of its points, whatever their order
    const auto nameOf = [](const face& f, const pointField& p)
    {
        std::uint64_t sum = 0;
        for( const label v : f )
        {
            std::uint64_t h = 0x9e3779b97f4a7c15ull;
            for( direction d = 0; d < 3; ++d )
            {
                const double x = p[v][d] + 0.0;
                std::uint64_t b; std::memcpy(&b, &x, sizeof(b));
                h = (h ^ b)*0xff51afd7ed558ccdull; h ^= h >> 32;
            }
            sum += h;
        }
        return sum;
    };
    std::vector<std::pair<std::uint64_t, label>> was(nRim), is(nNow);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < nRim; ++k ) was[k] = std::make_pair(nameOf(r.faces[r.rim[k]], r.points), r.rim[k]);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label k = 0; k < nNow; ++k ) is[k] = std::make_pair(nameOf(faces[rimStart + k], points), k);
    std::sort(was.begin(), was.end());
    std::sort(is.begin(), is.end());
    fillList(wholePoint, label(points.size()), label(-1));
    same = nNow == nRim;
    // twice: written, then compared (a point of the part that is two of the whole is none)
    for( label round = 0; same && round < 2; ++round )
    {
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 1024) reduction(&& : same)
        # endif
        for( label k = 0; k < nRim; ++k )
        {
            if( was[k].first != is[k].first || (k && was[k].first == was[k - 1].first) ) { same = false; continue; }
            const face& f = faces[rimStart + is[k].second];
            const face& g = r.faces[was[k].second];
            const label n = g.size();
            if( f.size() != n ) { same = false; continue; }
            const bool turn = r.kind[was[k].second] == restOfMesh::rimOwnedByRest;
            label from = 0;
            for( ; from < n; ++from )
            {
                bool all = true;
                for( label i = 0; all && i < n; ++i )
                    all = points[f[(from + i) % n]] == r.points[g[turn ? n - 1 - i : i]];
                if( all ) break;
            }
            if( from == n ) { same = false; continue; }
            for( label i = 0; i < n; ++i )
            {
                const label v = f[(from + i) % n], w = g[turn ? n - 1 - i : i];
                if( !round ) __atomic_store_n(&wholePoint[v], w, __ATOMIC_RELAXED);
                else if( wholePoint[v] != w ) same = false;
            }
            if( !round ) rimOf[is[k].second] = was[k].second;
        }
    }
    if( !same )
    {
        // (the faces of the one that the other has not)
        label nLost = 0, nNew = 0, lost = -1, other = -1;
        size_t a = 0, b = 0;
        while( a < was.size() || b < is.size() )
        {
            if( b == is.size() || (a < was.size() && was[a].first < is[b].first) ) { if( !nLost++ ) lost = was[a].second; ++a; }
            else if( a == was.size() || is[b].first < was[a].first ) { if( !nNew++ ) other = is[b].second; ++b; }
            else { ++a; ++b; }
        }
        Info<< "Part of the mesh: " << nLost << " of the " << nRim << " faces to the rest are others " << after << " (" << nNew << " new)";
        if( lost >= 0 ) Info<< ", the first at " << r.faces[lost].centre(static_cast<const pointField&>(r.points)) << " with " << r.faces[lost].size() << " points";
        if( other >= 0 ) Info<< ", now at " << faces[rimStart + other].centre(static_cast<const pointField&>(points)) << " with " << faces[rimStart + other].size();
        Info<< endl;
    }
    return same;
}


// The mesh whole again, with the part as it is now. Its rim must have the points and faces it had, whatever their labels:
// else false, and the mesh is the whole one as it was before the part was taken out.
bool cartesianMeshGenerator::putPartBack(restOfMesh& r, const bool keep)
{
    scopeTimer timer_("part: put back");
    const int nThr = threadBudget::requested();
    polyMeshGenModifier mod(mesh_);
    const label nPatches = r.names.size();
    const PtrList<boundaryPatch>& now = mesh_.boundaries();
    const label nRim = r.rim.size();
    std::vector<label> rimOf, wholePoint;
    const bool same = keep && rimFits(r, rimOf, wholePoint, "after the repairs");
    const label partFaces = mesh_.faces().size(), partCells = mesh_.cells().size(), partPoints = mesh_.points().size();
    const label rimStart = same ? now[nPatches].patchStart() : 0, partInternal = same ? mesh_.nInternalFaces() : 0;

    // the part's lists out, those of the whole in
    std::vector<label> partStart(nPatches, 0), partSize(nPatches, 0);
    if( same ) for( label p = 0; p < nPatches; ++p ) { partStart[p] = now[p].patchStart(); partSize[p] = now[p].patchSize(); }
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    mod.facesAccess().exchange(r.faces, r.nFaces);
    mod.cellsAccess().exchange(r.cells, r.nCells);
    mod.pointsAccess().exchange(r.points, r.nPoints);
    PtrList<boundaryPatch>& bnd = mod.boundariesAccess();
    bnd.clear();
    bnd.setSize(nPatches);
    if( !same )
    {
        for( label p = 0; p < nPatches; ++p ) bnd.set(p, new boundaryPatch(r.names[p], r.types[p], r.sizes[p], r.starts[p]));
        forgetInnerLists(r.faces); forgetInnerLists(r.cells);
        return false;
    }

    faceListPMG& faces = mod.facesAccess();
    cellListPMG& cells = mod.cellsAccess();
    pointFieldPMG& points = mod.pointsAccess();
    const label nF = faces.size(), nC = cells.size(), nP = points.size();

    // The points: those the rest still has, then the part's own
    std::vector<char> used(nP, 0);
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label f = 0; f < nF; ++f )
        if( r.kind[f] != restOfMesh::ofPart ) for( const label v : faces[f] ) __atomic_store_n(&used[v], char(1), __ATOMIC_RELAXED);
    std::vector<label> restPoint, partPoint;
    const label nRestPoints = numberInOrder(restPoint, nP, [&](const label v) { return used[v] != 0; });
    const label nOwnPoints = numberInOrder(partPoint, partPoints, [&](const label v) { return wholePoint[v] < 0; });
    {
        rawList<point> all(nRestPoints + nOwnPoints);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label v = 0; v < nP; ++v ) if( restPoint[v] >= 0 ) all[restPoint[v]] = points[v];
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label v = 0; v < partPoints; ++v )
        {
            if( wholePoint[v] >= 0 ) { partPoint[v] = restPoint[wholePoint[v]]; continue; }
            partPoint[v] += nRestPoints;
            all[partPoint[v]] = r.points[v];
        }
        points.setSize(all.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label v = 0; v < label(all.size()); ++v ) points[v] = all[v];
    }

    // The faces: inside those of the rest, the rim, those of the part; then patch by patch the rest's and the part's
    std::vector<label> restFace(nF, -1), partFace(partFaces, -1);
    label nInternal = numberInOrder(restFace, nF, [&](const label f) { return f < r.nInternal && r.kind[f] != restOfMesh::ofPart; });
    for( label k = 0; k < nRim; ++k ) partFace[rimStart + k] = restFace[rimOf[k]];
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
    # endif
    for( label f = 0; f < partInternal; ++f ) partFace[f] = nInternal + f;
    nInternal += partInternal;
    label at = nInternal;
    for( label p = 0; p < nPatches; ++p )
    {
        const label start = at;
        for( label f = r.starts[p]; f < r.starts[p] + r.sizes[p]; ++f ) if( r.kind[f] == restOfMesh::ofRest ) restFace[f] = at++;
        for( label f = partStart[p]; f < partStart[p] + partSize[p]; ++f ) partFace[f] = at++;
        bnd.set(p, new boundaryPatch(r.names[p], r.types[p], at - start, start));
    }
    {
        faceList all(at + 1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label f = 0; f < nF; ++f )
        {
            if( restFace[f] < 0 ) continue;
            face& g = faces[f];
            // (the cells of the rest come first now, and a face points away from the first of its two)
            if( r.kind[f] == restOfMesh::rimOwnedByPart ) std::reverse(g.begin(), g.end());
            forAll(g, i) g[i] = restPoint[g[i]];
            all[restFace[f]].transfer(g);
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label f = 0; f < partFaces; ++f )
        {
            if( f >= rimStart && f < rimStart + nRim ) continue;
            face& g = r.faces[f];
            forAll(g, i) g[i] = partPoint[g[i]];
            all[partFace[f]].transfer(g);
        }
        label n = at;
        mod.facesAccess().exchange(all, n);
        forgetInnerLists(all);
    }

    // The cells: those of the rest, then those of the part
    {
        std::vector<label> cellNo;
        const label nRest = numberInOrder(cellNo, nC, [&](const label c) { return !r.in[c]; });
        cellList all(nRest + partCells + 1);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label c = 0; c < nC; ++c )
        {
            if( cellNo[c] < 0 ) continue;
            cell& g = cells[c];
            forAll(g, i) g[i] = restFace[g[i]];
            all[cellNo[c]].transfer(g);
        }
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(nThr) schedule(static, 4096)
        # endif
        for( label c = 0; c < partCells; ++c )
        {
            cell& g = r.cells[c];
            forAll(g, i) g[i] = partFace[g[i]];
            all[nRest + c].transfer(g);
        }
        label n = nRest + partCells;
        mod.cellsAccess().exchange(all, n);
        forgetInnerLists(all);
    }
    mod.clearTopologyAddressing();
    mesh_.clearAddressingData();
    renumberMesh();
    return true;
}

} // End namespace Foam
