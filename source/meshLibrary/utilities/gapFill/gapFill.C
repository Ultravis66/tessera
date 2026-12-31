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
    gapFill: settings and surface gap measurement (see gapFill.H)
\*---------------------------------------------------------------------------*/

#include "gapFill.H"
#include "triSurf.H"
#include "polyMeshGen.H"
#include "polyMeshGenAddressing.H"
#include "threadBudget.H"
#include "cellBoxTree.H"

#include <algorithm>
#include <cmath>
#include <vector>

namespace Foam
{

List<gapFill::entry> gapFill::read(const dictionary& meshDict)
{
    List<entry> out;
    if (!meshDict.isDict("gapFill")) return out;
    const dictionary& gd = meshDict.subDict("gapFill");
    for (const word& name : gd.toc())
    {
        if (!gd.isDict(name)) continue;
        const dictionary& d = gd.subDict(name);
        const wordList p(d.lookup("patches"));
        if (p.size() != 2)
        {
            FatalIOErrorInFunction(d)
                << "gapFill " << name << ": patches needs two patch names"
                << exit(FatalIOError);
        }
        entry e;
        e.name = name;
        e.from = p[0];
        e.to = p[1];
        e.cells = d.lookupOrDefault<label>("cellsAcrossGap", 6);
        e.maxGap = d.lookupOrDefault<scalar>("maxGap", -1);
        e.layersInGap = d.lookupOrDefault<bool>("layersInGap", false);
        if (e.cells < 3)
        {
            FatalIOErrorInFunction(d)
                << "gapFill " << name << ": cellsAcrossGap must be at least 3"
                << exit(FatalIOError);
        }
        out.append(e);
    }
    return out;
}


label gapFill::coreCells(const label cells)
{
    return max(label(2), (cells - 1)/2);
}


static bool isSide(const word& patch, const word& asked)
{
    if (patch == asked) return true;
    const std::string::size_type us = patch.rfind('_');
    return us != std::string::npos && us + 1 < patch.size()
        && patch.find_first_not_of("0123456789", us + 1) == std::string::npos
        && patch.compare(0, us, asked) == 0 && us == asked.size();
}

static label sheetCount(const dictionary& meshDict, const word& patch)
{
    if (!meshDict.isDict("boundaryLayers")) return 0;
    // Match boundaryLayers::addLayerForAllPatches. A patch with zero
    // requested rows has no sheet to contribute to the final count.
    const dictionary& bl = meshDict.subDict("boundaryLayers");
    const label global = bl.lookupOrDefault<label>("nLayers", 0);
    if (!bl.isDict("patchBoundaryLayers")) return global;
    const dictionary& per = bl.subDict("patchBoundaryLayers");
    return per.isDict(patch)
        ? per.subDict(patch).lookupOrDefault<label>("nLayers", global) : global;
}


label gapFill::snappedGridCells(const dictionary& meshDict, const entry& e)
{
    // meshOctreeAddressing uses the intersected leaves only when requested.
    // With grid-aligned walls the default extractor removes a full row on
    // each side. Snapping moves the remaining boundary, without adding rows.
    const bool keep = meshDict.lookupOrDefault<bool>("keepCellsIntersectingBoundary", false)
                   || meshDict.lookupOrDefault<bool>("nonManifoldMeshing", false);
    const label lost = keep ? 0 : 2;
    const label from = e.from == e.to ? 0 : sheetCount(meshDict,e.from);
    const label to = e.from == e.to ? 0 : sheetCount(meshDict,e.to);
    const bool split = e.layersInGap && from > 0;
    const label first = split ? min(e.cells, from) : label(from > 0);
    const label minimum = split ? coreCells(e.cells) : 2;
    const label rows = max(minimum, e.cells - first - label(to > 0));
    return min(rows, labelMax - lost) + lost;
}


boolList gapFill::splitRim
(
    const dictionary& meshDict, const entry& e, const triSurf& surf,
    const label gridCells, label& rimCells
)
{
    rimCells = gridCells;
    if (!e.layersInGap || e.from == e.to) return boolList();
    entry unsplit(e);
    unsplit.layersInGap = false;
    rimCells = snappedGridCells(meshDict,unsplit);
    if (rimCells <= gridCells) return boolList();

    // A split can stop at a neutral side. Credit one sheet at this rim
    // instead of counting on rows the height-aware cap may suppress.
    // Exclude the target pair even when one side requests no layers.
    boolList side(surf.patches().size(),false);
    forAll(surf.patches(),p)
    {
        const word& name = surf.patches()[p].name();
        side[p] = !isSide(name,e.from) && !isSide(name,e.to) && sheetCount(meshDict,name) <= 0;
    }
    boolList rim(surf.points().size(),false);
    forAll(surf,t)
    {
        const label r = surf[t].region();
        if (r<0 || r>=side.size() || !side[r]) continue;
        for (label i=0; i<3; ++i) rim[surf[t][i]]=true;
    }
    return rim;
}


label gapFill::refinementLevels
(
    const entry& e,
    const scalar gap,
    const scalar maxCellSize,
    const label gridCells
)
{
    if( e.layersInGap )
    {
        const scalar cs = gap/gridCells;
        label n = 0;
        while( maxCellSize/std::pow(2.0, n) > cs && n < 60 ) ++n;
        return n;
    }
    return gridLevels(gap, gridCells, 1, maxCellSize);
}


label gapFill::gridLevels
(
    const scalar gap,
    const label gridCells,
    const scalar freeShare,
    const scalar maxCellSize
)
{
    // octree cells halve: the level that gives at least 0.84 and under 1.68
    // of the count asked
    const scalar x = std::log2(maxCellSize*max(gridCells, label(1))/max(freeShare*gap, VSMALL));
    return max(label(0), label(std::ceil(x - 0.25)));
}


// Empty sides selects the existing automatic thin-part/clearance test.
// Otherwise each participating patch has bit 1, bit 2 or both set.
static scalarField measureOpposed
(
    const triSurf& surf,
    const scalarField& radius,
    const std::vector<unsigned char>& sides,
    std::vector<signed char>* side = nullptr
);


scalarField gapFill::triangleGaps
(
    const triSurf& surf,
    const word& a,
    const word& b,
    const scalar searchRadius
)
{
    // The surface's patches of a side: the patch of that name, and the pieces the mesher made of it
    // (name_<number>: a surface read from an .fms file has its patches under such names). Looked up
    // by the plain name only, the gap of such a surface was not found ("no gap ... nothing to fill"),
    // it was not refined, and a blade tip under a casing was lost from the mesh.
    std::vector<unsigned char> sides(surf.patches().size(), 0);
    unsigned char found = 0;
    forAll(surf.patches(), pI)
    {
        if (isSide(surf.patches()[pI].name(), a)) sides[pI] |= 1;
        if (isSide(surf.patches()[pI].name(), b)) sides[pI] |= 2;
        found |= sides[pI];
    }
    if (found != 3 || !(searchRadius > 0)) return scalarField(surf.size(), GREAT);

    scalarField radius(surf.size(), 0);
    forAll(surf, tI)
    {
        const label r = surf[tI].region();
        if (r >= 0 && r < surf.patches().size() && sides[r]) radius[tI] = searchRadius;
    }
    return measureOpposed(surf, radius, sides);
}


scalarField gapFill::triangleThickness
(
    const triSurf& surf,
    const scalarField& radius,
    std::vector<signed char>* side
)
{
    if (side) side->assign(surf.size(), 0);
    return measureOpposed(surf, radius, {}, side);
}


static scalarField measureOpposed
(
    const triSurf& surf,
    const scalarField& radius,
    const std::vector<unsigned char>& sides,
    std::vector<signed char>* side
)
{
    const bool named = !sides.empty();
    scalarField thick(surf.size(), GREAT);
    const pointField& pts = surf.points();

    // one grid of the triangles that take part; cell size: the mean search
    // radius, at least the mean triangle size
    scalar meanR = 0, meanEdge = 0;
    label n = 0;
    forAll(surf, tI)
    {
        if (radius[tI] <= 0) continue;
        meanR += radius[tI];
        meanEdge += mag(pts[surf[tI][1]] - pts[surf[tI][0]]);
        ++n;
    }
    if (!n) return thick;
    cellBoxTree::grid g;
    // A named search may reach across thousands of triangles. Retain their
    // spatial ordering in the tree instead of binning the entire patch together.
    g.h = max((named ? 1e-6 : 1.0)*meanR/n, meanEdge/n);
    std::vector<label> todo;
    forAll(surf, tI)
        if (radius[tI] > 0) todo.push_back(tI);
    auto unitNormal = [&](const label tI) -> vector
    {
        const vector a = (pts[surf[tI][1]] - pts[surf[tI][0]]) ^ (pts[surf[tI][2]] - pts[surf[tI][0]]);
        return a/max(mag(a), VSMALL);
    };

    // every triangle's cells (as a triGrid of that cell size would list it)
    // and its normal, once
    std::vector<cellBoxTree::box> boxes(todo.size());
    std::vector<vector> normal(todo.size());
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(todo.size()>=512)
    # endif
    for (size_t m = 0; m < todo.size(); ++m)
    {
        const label tI = todo[m];
        point lo = pts[surf[tI][0]], hi = lo;
        for (label k = 1; k < 3; ++k)
        {
            lo = min(lo, pts[surf[tI][k]]);
            hi = max(hi, pts[surf[tI][k]]);
        }
        for (direction d = 0; d < 3; ++d)
        {
            boxes[m].lo[d] = g.ix(lo[d]);
            boxes[m].hi[d] = g.ix(hi[d]);
        }
        normal[m] = unitNormal(tI);
    }
    const cellBoxTree tree
    (
        boxes,
        normal,
        [&](const label m, point& lo, point& hi)
        {
            const label tI = todo[m];
            lo = hi = pts[surf[tI][0]];
            for (label k = 1; k < 3; ++k)
            {
                lo = min(lo, pts[surf[tI][k]]);
                hi = max(hi, pts[surf[tI][k]]);
            }
        }
    );
    std::vector<cellBoxTree::box>().swap(boxes);

    // A nearest point found on a triangle may stray from the bounds of its
    // points by rounding, by far less than this. The bounds are widened by
    // it, so a group passed over below could not have given anything.
    scalar tol = 0;
    forAll(pts, i) tol = max(tol, cmptMax(cmptMag(pts[i])));
    const scalar contact2 = sqr(16*SMALL*tol) + VSMALL;
    tol = 1e-9*tol + VSMALL;

    // The triangles looked at are those whose cells overlap the cells
    // within the search radius, the same as before the tree. The nearest
    // that counts wins, so the order they come in does not matter. A group
    // is passed over when it cannot hold one that counts and is nearer
    // than the nearest found so far (most groups near a triangle lie on its
    // own side, and a part thicker than the search radius has none).
    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) if(todo.size()>=512)
    # endif
    for (size_t m = 0; m < todo.size(); ++m)
    {
        const label tI = todo[m];
        const point c = (pts[surf[tI][0]] + pts[surf[tI][1]] + pts[surf[tI][2]])/3;
        const vector& nrm = normal[m];
        const scalar rad = radius[tI];
        scalar best = sqr(rad);
        bool found = false, ahead = false;
        const long r = long(std::ceil(rad/g.h));
        cellBoxTree::box range;
        for (direction d = 0; d < 3; ++d)
        {
            range.lo[d] = g.ix(c[d]) - r;
            range.hi[d] = g.ix(c[d]) + r;
        }
        // a group's lower bound of d2 below: the squared distance from c to
        // its widened point bounds, less a share far above rounding.
        // VGREAT where nothing in it can pass the tests below: no normal in
        // its range faces the other way (each term is at most that of any
        // normal in the range, so the sum is at most every triangle's own
        // normal & nrm, rounding included), or no point of it lies within
        // 45 degrees of the normal's line (with the same margin)
        auto bound = [&](const cellBoxTree::node& b) -> scalar
        {
            const scalar facing =
                (nrm.x() >= 0 ? b.nLo.x() : b.nHi.x())*nrm.x()
              + (nrm.y() >= 0 ? b.nLo.y() : b.nHi.y())*nrm.y()
              + (nrm.z() >= 0 ? b.nLo.z() : b.nHi.z())*nrm.z();
            // Named CAD patches need not have consistent winding.
            if (!named && facing > -0.5) return VGREAT;
            scalar s = 0, lo = 0, hi = 0;
            for (direction d = 0; d < 3; ++d)
            {
                const scalar a = b.pLo[d] - tol - c[d], z = b.pHi[d] + tol - c[d];
                const scalar gap = max(max(a, -z), scalar(0));
                s += gap*gap;
                lo += min(nrm[d]*a, nrm[d]*z);
                hi += max(nrm[d]*a, nrm[d]*z);
            }
            if (sqr(max(-lo, hi)) < 0.5*s*(1 - 1e-9)) return VGREAT;
            return s*(1 - 1e-9);
        };
        tree.forNear(range, bound, best, [&](const label o)
        {
            if (o == label(m)) return;
            const label oI = todo[o];
            const scalar alignment = normal[o] & nrm;
            if (named)
            {
                if ((sides[surf[tI].region()] | sides[surf[oI].region()]) != 3) return;
                if (mag(alignment) < 0.5) return;
            }
            else if (alignment > -0.5) return;
            const point q = closestOnTriangle
            (
                c, pts[surf[oI][0]], pts[surf[oI][1]], pts[surf[oI][2]]
            );
            const vector d = q - c;
            const scalar d2 = magSqr(d);
            if (d2 >= best || sqr(d & nrm) < 0.5*d2) return;
            if (named)
            {
                // A tangential return, coincident sheet, or common crease
                // is not a clearance. Discard only this triangle pair: the
                // same two patches can face each other somewhere else.
                if (d2 <= contact2 || sqr(d & normal[o]) < 0.25*d2) return;
                for (direction i = 0; i < 3; ++i)
                    for (direction j = 0; j < 3; ++j)
                    {
                        const label x = surf[tI][i], y = surf[oI][j];
                        if (x == y || magSqr(pts[x] - pts[y]) <= contact2) return;
                    }
            }
            best = d2; found = true; ahead = (d & nrm) > 0;
        });
        if (found) thick[tI] = std::sqrt(best);
        if (found && side) (*side)[tI] = ahead ? 1 : -1;
    }
    return thick;
}


scalar gapFill::resolve
(
    const triSurf& surf,
    const entry& e,
    const scalar searchRadius,
    scalarField& gaps
)
{
    if( e.maxGap > 0 )
    {
        gaps = triangleGaps(surf, e.from, e.to, e.maxGap);
        return min(gaps) < GREAT ? e.maxGap : -1;
    }
    gaps = triangleGaps(surf, e.from, e.to, searchRadius);
    const scalar narrowest = min(gaps);
    return narrowest < GREAT ? 3*narrowest : -1;
}


labelList gapFill::cellsAcross
(
    const polyMeshGen& mesh,
    const word& from,
    const word& to,
    const scalar maxLength,
    scalarField* lengths
)
{
    const PtrList<boundaryPatch>& bnd = mesh.boundaries();
    label pFrom = -1, pTo = -1;
    forAll(bnd, pI)
    {
        if( bnd[pI].patchName() == from ) pFrom = pI;
        if( bnd[pI].patchName() == to ) pTo = pI;
    }
    if( pFrom < 0 || pTo < 0 || pFrom == pTo || !(maxLength > 0) )
    {
        if( lengths ) lengths->clear();
        return labelList();
    }
    const label start = bnd[pFrom].patchStart();
    const label size = bnd[pFrom].patchSize();
    const label toStart = bnd[pTo].patchStart();
    const label toEnd = toStart + bnd[pTo].patchSize();

    const pointFieldPMG& pts = mesh.points();
    const faceListPMG& faces = mesh.faces();
    const cellListPMG& cells = mesh.cells();
    const labelList& own = mesh.owner();
    const labelList& nei = mesh.neighbour();
    const label nInternal = mesh.nInternalFaces();
    const vectorField& fC = mesh.addressingData().faceCentres();
    const vectorField& fA = mesh.addressingData().faceAreas();

    // smallest t > tMin where the ray p0 + t d crosses face f (fan triangles)
    auto cross = [&](const label f, const point& p0, const vector& d, const scalar tMin)
    {
        scalar best = GREAT;
        const face& fc = faces[f];
        forAll(fc, i)
        {
            const point& a = fC[f];
            const vector e1 = pts[fc[i]] - a, e2 = pts[fc.nextLabel(i)] - a;
            const vector h = d ^ e2;
            const scalar det = e1 & h;
            if( mag(det) < VSMALL ) continue;
            const vector s = p0 - a;
            const scalar u = (s & h)/det;
            if( u < -1e-9 || u > 1 + 1e-9 ) continue;
            const vector q = s ^ e1;
            const scalar v = (d & q)/det;
            if( v < -1e-9 || u + v > 1 + 1e-9 ) continue;
            const scalar tt = (e2 & q)/det;
            if( tt > tMin && tt < best ) best = tt;
        }
        return best;
    };

    labelList count(size, -1);
    if( lengths ) lengths->setSize(size, -1);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64) if(size>=256)
    # endif
    for( label i = 0; i < size; ++i )
    {
        const label f0 = start + i;
        const point p0 = fC[f0];
        const vector d = -fA[f0]/max(mag(fA[f0]), VSMALL);
        const scalar eps = 1e-9*std::sqrt(mag(fA[f0]));
        label c = own[f0], entryFace = f0, n = 1;
        scalar t = 0;
        for( label step = 0; step < 100000; ++step )
        {
            label exitFace = -1;
            scalar tNext = GREAT;
            forAll(cells[c], k)
            {
                const label g = cells[c][k];
                if( g == entryFace ) continue;
                const scalar tt = cross(g, p0, d, t + eps);
                if( tt < tNext ) { tNext = tt; exitFace = g; }
            }
            if( exitFace < 0 || tNext > maxLength ) break;
            t = tNext;
            if( exitFace >= nInternal )
            {
                if( exitFace < toStart || exitFace >= toEnd ) break;
                // The reached wall must face back across the fluid. A
                // neighbouring face on an acute shared seam can intersect
                // the ray too, but it does not bound a separate clearance.
                const scalar area = mag(fA[exitFace]);
                if( area <= VSMALL || (d & fA[exitFace]) < 0.5*area ) break;
                const face& src = faces[f0];
                const face& dst = faces[exitFace];
                bool adjacent = false;
                forAll(src, a)
                    forAll(dst, b)
                        if( src[a] == dst[b] ) adjacent = true;
                if( adjacent ) break;
                count[i] = n;
                if( lengths ) (*lengths)[i] = t;
                break;
            }
            c = own[exitFace] == c ? nei[exitFace] : own[exitFace];
            entryFace = exitFace;
            ++n;
        }
    }
    return count;
}

} // End namespace Foam
