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

#include <cmath>
#include <unordered_map>
#include <vector>

namespace Foam
{

namespace
{

//- closest point on triangle abc to p (Ericson, Real-Time Collision Detection)
point closestOnTriangle(const point& p, const point& a, const point& b, const point& c)
{
    const vector ab = b - a, ac = c - a, ap = p - a;
    const scalar d1 = ab & ap, d2 = ac & ap;
    if (d1 <= 0 && d2 <= 0) return a;
    const vector bp = p - b;
    const scalar d3 = ab & bp, d4 = ac & bp;
    if (d3 >= 0 && d4 <= d3) return b;
    const scalar vc = d1*d4 - d3*d2;
    if (vc <= 0 && d1 >= 0 && d3 <= 0) return a + ab*(d1 - d3 > VSMALL ? d1/(d1 - d3) : 0);
    const vector cp = p - c;
    const scalar d5 = ab & cp, d6 = ac & cp;
    if (d6 >= 0 && d5 <= d6) return c;
    const scalar vb = d5*d2 - d1*d6;
    if (vb <= 0 && d2 >= 0 && d6 <= 0) return a + ac*(d2 - d6 > VSMALL ? d2/(d2 - d6) : 0);
    const scalar va = d3*d6 - d5*d4;
    if (va <= 0 && (d4 - d3) >= 0 && (d5 - d6) >= 0)
        return b + (c - b)*((d4 - d3) + (d5 - d6) > VSMALL ? (d4 - d3)/((d4 - d3) + (d5 - d6)) : 0);
    if( mag(va + vb + vc) < VSMALL ) {return a; }
    const scalar denom = 1/(va + vb + vc);
    return a + ab*(vb*denom) + ac*(vc*denom);
}

//- uniform hash grid of triangle bounding boxes
struct triGrid
{
    scalar h;
    std::unordered_map<long long, std::vector<label>> cells;

    static long long key(const long i, const long j, const long k)
    {
        typedef long long int64;
        return (int64(i & 0x1FFFFF) << 42) | (int64(j & 0x1FFFFF) << 21)
             | int64(k & 0x1FFFFF);
    }
    long ix(const scalar v) const { return long(std::floor(v/h)); }
};

} // End anonymous namespace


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


label gapFill::refinementLevels(const entry& e, const scalar gap, const scalar maxCellSize)
{
    if( e.layersInGap )
    {
        // octree cells no larger than gap/core; the layers make up the rest
        const scalar cs = gap/coreCells(e.cells);
        label n = 0;
        while( maxCellSize/std::pow(2.0, n) > cs && n < 60 ) ++n;
        return n;
    }
    // no layers in the gap: each wall still keeps one unsplit layer cell
    // there, so the octree supplies cells - 2; the level whose cell size is
    // closest (in ratio) to gap/(cells - 2)
    const label octreeCells = max(label(2), e.cells - 2);
    const scalar x = std::log2(maxCellSize*octreeCells/max(gap, VSMALL));
    return max(label(0), label(std::floor(x + 0.5)));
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


scalarField gapFill::triangleGaps
(
    const triSurf& surf,
    const word& a,
    const word& b,
    const scalar searchRadius
)
{
    scalarField gap(surf.size(), GREAT);
    // The surface's patches of a side: the patch of that name, and the pieces the mesher made of it
    // (name_<number>: a surface read from an .fms file has its patches under such names). Looked up
    // by the plain name only, the gap of such a surface was not found ("no gap ... nothing to fill"),
    // it was not refined, and a blade tip under a casing was lost from the mesh.
    auto isSide = [](const word& patch, const word& asked) -> bool
    {
        if (patch == asked) return true;
        const std::string::size_type us = patch.rfind('_');
        return us != std::string::npos && us + 1 < patch.size()
            && patch.find_first_not_of("0123456789", us + 1) == std::string::npos
            && patch.compare(0, us, asked) == 0 && us == asked.size();
    };
    std::vector<char> inA(surf.patches().size(), 0), inB(surf.patches().size(), 0);
    bool anyA = false, anyB = false;
    forAll(surf.patches(), pI)
    {
        if (isSide(surf.patches()[pI].name(), a)) { inA[pI] = 1; anyA = true; }
        if (isSide(surf.patches()[pI].name(), b)) { inB[pI] = 1; anyB = true; }
    }
    if (!anyA || !anyB || searchRadius <= 0) return gap;

    const pointField& pts = surf.points();

    // one grid per side, cell size = search radius (at least the mean
    // triangle size, so big triangles do not land in thousands of cells)
    auto build = [&](const std::vector<char>& in)
    {
        scalar meanEdge = 0;
        label n = 0;
        forAll(surf, tI)
        {
            if (surf[tI].region() < 0 || !in[surf[tI].region()]) continue;
            meanEdge += mag(pts[surf[tI][1]] - pts[surf[tI][0]]);
            ++n;
        }
        triGrid g;
        g.h = max(searchRadius, n ? meanEdge/n : searchRadius);
        forAll(surf, tI)
        {
            if (surf[tI].region() < 0 || !in[surf[tI].region()]) continue;
            point lo = pts[surf[tI][0]], hi = lo;
            for (label k = 1; k < 3; ++k)
            {
                lo = min(lo, pts[surf[tI][k]]);
                hi = max(hi, pts[surf[tI][k]]);
            }
            for (long i = g.ix(lo.x()); i <= g.ix(hi.x()); ++i)
                for (long j = g.ix(lo.y()); j <= g.ix(hi.y()); ++j)
                    for (long k = g.ix(lo.z()); k <= g.ix(hi.z()); ++k)
                        g.cells[triGrid::key(i, j, k)].push_back(tI);
        }
        return g;
    };
    const triGrid gridA = build(inA), gridB = build(inB);

    std::vector<label> todo;
    forAll(surf, tI)
        if (surf[tI].region() >= 0 && (inA[surf[tI].region()] || inB[surf[tI].region()])) todo.push_back(tI);

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
    # endif
    for (size_t n = 0; n < todo.size(); ++n)
    {
        const label tI = todo[n];
        const triGrid& g = inA[surf[tI].region()] ? gridB : gridA;
        const point c =
            (pts[surf[tI][0]] + pts[surf[tI][1]] + pts[surf[tI][2]])/3;
        scalar best = sqr(searchRadius);
        bool found = false;
        const long r = long(std::ceil(searchRadius/g.h));
        for (long i = g.ix(c.x()) - r; i <= g.ix(c.x()) + r; ++i)
            for (long j = g.ix(c.y()) - r; j <= g.ix(c.y()) + r; ++j)
                for (long k = g.ix(c.z()) - r; k <= g.ix(c.z()) + r; ++k)
                {
                    const auto it = g.cells.find(triGrid::key(i, j, k));
                    if (it == g.cells.end()) continue;
                    for (const label oI : it->second)
                    {
                        const point q = closestOnTriangle
                        (
                            c, pts[surf[oI][0]], pts[surf[oI][1]], pts[surf[oI][2]]
                        );
                        const scalar d2 = magSqr(q - c);
                        if (d2 < best) { best = d2; found = true; }
                    }
                }
        if (found) gap[tI] = std::sqrt(best);
    }
    return gap;
}


scalarField gapFill::triangleThickness
(
    const triSurf& surf,
    const scalarField& radius
)
{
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
    triGrid g;
    g.h = max(meanR/n, meanEdge/n);
    std::vector<label> todo;
    forAll(surf, tI)
    {
        if (radius[tI] <= 0) continue;
        todo.push_back(tI);
        point lo = pts[surf[tI][0]], hi = lo;
        for (label k = 1; k < 3; ++k)
        {
            lo = min(lo, pts[surf[tI][k]]);
            hi = max(hi, pts[surf[tI][k]]);
        }
        for (long i = g.ix(lo.x()); i <= g.ix(hi.x()); ++i)
            for (long j = g.ix(lo.y()); j <= g.ix(hi.y()); ++j)
                for (long k = g.ix(lo.z()); k <= g.ix(hi.z()); ++k)
                    g.cells[triGrid::key(i, j, k)].push_back(tI);
    }
    auto unitNormal = [&](const label tI) -> vector
    {
        const vector a = (pts[surf[tI][1]] - pts[surf[tI][0]]) ^ (pts[surf[tI][2]] - pts[surf[tI][0]]);
        return a/max(mag(a), VSMALL);
    };

    # ifdef USE_OMP
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
    # endif
    for (size_t m = 0; m < todo.size(); ++m)
    {
        const label tI = todo[m];
        const point c = (pts[surf[tI][0]] + pts[surf[tI][1]] + pts[surf[tI][2]])/3;
        const vector nrm = unitNormal(tI);
        const scalar rad = radius[tI];
        scalar best = sqr(rad);
        bool found = false;
        const long r = long(std::ceil(rad/g.h));
        for (long i = g.ix(c.x()) - r; i <= g.ix(c.x()) + r; ++i)
            for (long j = g.ix(c.y()) - r; j <= g.ix(c.y()) + r; ++j)
                for (long k = g.ix(c.z()) - r; k <= g.ix(c.z()) + r; ++k)
                {
                    const auto it = g.cells.find(triGrid::key(i, j, k));
                    if (it == g.cells.end()) continue;
                    for (const label oI : it->second)
                    {
                        if (oI == tI || (unitNormal(oI) & nrm) > -0.5) continue;
                        const point q = closestOnTriangle
                        (
                            c, pts[surf[oI][0]], pts[surf[oI][1]], pts[surf[oI][2]]
                        );
                        const vector d = q - c;
                        const scalar d2 = magSqr(d);
                        if (d2 >= best || sqr(d & nrm) < 0.5*d2) continue;
                        best = d2; found = true;
                    }
                }
        if (found) thick[tI] = std::sqrt(best);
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
    if( pFrom < 0 || pTo < 0 )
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
    # pragma omp parallel for num_threads(threadBudget::requested()) schedule(dynamic, 64)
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
                if( exitFace >= toStart && exitFace < toEnd )
                {
                    count[i] = n;
                    if( lengths ) (*lengths)[i] = t;
                }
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
