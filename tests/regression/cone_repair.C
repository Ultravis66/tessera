/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iostream>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "cutCellMesher.H"
#include "scopeTimer.H"
#include "threadBudget.H"
#include "localFaceQuality.H"
#include "centreClearance.H"
#include "OStringStream.H"

namespace Foam
{
namespace
{

#include "cutCellGeometry.H"
#include "cutCellRepair.H"

int checkConeRepair()
{
    enum { l0, l1, l2, l3, r0, r3, o, w, b, h, v, u0, u1, u2, u3 };

    // Cell 0 is a box with a tetrahedral cone (o, v, w, b) protruding
    // into cell 1. The cone's wall face (o, v, w) points away from the
    // centre of cell 1, but towards the centre of its current owner.
    std::vector<point> points
    {
        {-1, -2, 0}, {-1, 1, 0}, {-1, 1, 1}, {-1, -2, 1},
        {0, -2, 0}, {0, -2, 1},
        {0, 0, 0}, {0, 0, 1}, {0, 1, 0}, {0, 1, 1}, {0.25, 0, 0},
        {1, 0, 0}, {1, 1, 0}, {1, 1, 1}, {1, 0, 1}
    };
    std::vector<poly> faces;
    std::vector<label> owner, neighbour, patch;
    std::vector<char> boundary;
    auto add = [&](const poly& loop, const label a, const label c = -1, const label p = 0)
    {
        faces.push_back(loop);
        owner.push_back(a);
        neighbour.push_back(c);
        boundary.push_back(c < 0);
        patch.push_back(c < 0 ? p : -1);
    };

    const label splitPatch = 1;
    add({l0, l3, l2, l1}, 0);
    add({l0, r0, r3, l3}, 0);
    add({l1, l2, h, b}, 0);
    add({l3, r3, w, h, l2}, 0);
    add({l0, l1, b, v, o, r0}, 0, -1, splitPatch);
    add({r0, o, w, r3}, 0);
    add({o, v, w}, 0);
    add({w, v, b}, 0, 1);
    add({b, h, w}, 0, 1);

    add({v, u0, u3, w}, 1);
    add({v, b, u1, u0}, 1);
    add({u0, u1, u2, u3}, 1);
    add({b, h, u2, u1}, 1);
    add({w, u3, u2, h}, 1);

    // Add a separate row of regular cells to reach the local repair threshold
    // without contributing any cells to the extracted neighbourhood.
    const label nInitial = 100000;
    const label first = points.size();
    for( label c = 2; c <= nInitial; ++c )
    {
        const label a = points.size();
        const scalar x = c + 10;
        points.insert(points.end(), {{x, 0, 0}, {x, 1, 0}, {x, 1, 1}, {x, 0, 1}});
        if( c == 2 ) continue;
        const label left = a - 4, right = a;
        const label cell = c - 1;
        add({left, right, right + 3, left + 3}, cell);
        add({left + 1, left + 2, right + 2, right + 1}, cell);
        add({left, left + 1, right + 1, right}, cell);
        add({left + 3, right + 3, right + 2, left + 2}, cell);
        add({right, right + 1, right + 2, right + 3}, cell, c < nInitial ? c : -1);
    }
    add({first, first + 3, first + 2, first + 1}, 2);

    label nCells = nInitial;
    const std::vector<scalar> maxMove(points.size(), 0);
    cutCellMesher::repairSettings settings{};
    settings.maxSkew = 4;
    settings.maxNonOrtho = 85;
    settings.maxAspect = 1000;
    settings.rounds = 2;
    settings.groupMerges = true;

    repairStats stats;
    repairCutMeshLocal(points, faces, owner, neighbour, boundary, nCells, maxMove, settings, stats, &patch);

    label onSplitPatch = 0;
    bool hasRemainder = false, hasTriangle = false;
    const poly remainder{l0, l1, b, o, r0};
    const poly triangle{b, v, o};
    for( size_t f = 0; f < faces.size(); ++f )
    {
        if( patch[f] != splitPatch ) continue;
        ++onSplitPatch;
        if( !boundary[f] ) continue;
        hasRemainder |= owner[f] == 0 && faces[f] == remainder;
        hasTriangle |= owner[f] == 1 && faces[f] == triangle;
    }

    if( stats.splits == 1 && nCells == nInitial && stats.failCheckMesh == 0
     && onSplitPatch == 2 && hasRemainder && hasTriangle )
    {
        std::cout << "Cone repair keeps both boundary pieces on their original patch\n";
        return 0;
    }

    std::cerr << "Cone repair: " << stats.splits << " splits, " << nCells << " cells, "
              << stats.failCheckMesh << " checkMesh failures, " << onSplitPatch
              << " faces on the split patch, remainder " << hasRemainder
              << ", triangle " << hasTriangle << '\n';
    return 1;
}


// Two cubes side by side (cells 0 and 1) with the folds of no thickness that a cut leaves at a very thin edge: two wall
// faces of one cell on the same points; a wall face on the points of the inner face to a splinter that has only walls
// besides; the same with a cell that stays; and a wall face on both sides of an inner face.
int checkFolds()
{
    const auto run = [](const char* what, const int kind, const label cellsLeft, const label facesLeft, const label wallsOf1) -> bool
    {
        std::vector<point> P;
        for( const scalar x : {0.0, 1.0, 2.0} ) for( const point& q : {point(x, 0, 0), point(x, 1, 0), point(x, 1, 1), point(x, 0, 1)} ) P.push_back(q);
        P.insert(P.end(), {point(0.9, 0.4, 0.4), point(0.9, 0.5, 0.4), point(0.9, 0.4, 0.5), point(0.8, 0.4, 0.4)});
        std::vector<poly> nf;
        std::vector<label> own, nei;
        std::vector<char> wall;
        const auto add = [&](const poly& q, const label a, const label b = -1) { nf.push_back(q); own.push_back(a); nei.push_back(b); wall.push_back(b < 0); };
        for( label c = 0; c < 2; ++c )
        {
            const label l = 4*c, r = l + 4;
            add({l, r, r + 3, l + 3}, c); add({l + 1, l + 2, r + 2, r + 1}, c);
            add({l, l + 1, r + 1, r}, c); add({l + 3, r + 3, r + 2, l + 2}, c);
        }
        add({0, 3, 2, 1}, 0); add({4, 5, 6, 7}, 0, 1); add({8, 9, 10, 11}, 1);
        label nCells = 2;
        if( kind == 0 ) { add({12, 13, 14}, 0); add({12, 14, 13}, 0); }
        if( kind == 1 )                                              // (a splinter: three more walls)
        {
            nCells = 3;
            add({12, 13, 14}, 0, 2); add({14, 13, 12}, 0);
            add({12, 15, 13}, 2); add({13, 15, 14}, 2); add({14, 15, 12}, 2);
        }
        if( kind == 2 ) { add({12, 13, 14}, 0, 1); add({14, 13, 12}, 0); }
        if( kind == 3 ) { add({12, 13, 14}, 0, 1); add({14, 13, 12}, 0); add({12, 13, 14}, 1); }
        if( kind == 4 ) { add({12, 13, 14}, 0); add({12, 14, 13}, 1); }     // (a sheet between two cells: no fold)
        const label nBefore = nf.size();
        std::vector<scalar> ref(nCells, 1);
        const label nFolds = cancelFolds(P, nf, own, nei, wall, nCells, &ref);
        label walls1 = 0;
        for( size_t f = 0; f < nf.size(); ++f )
            if( wall[f] && own[f] == 1 && nf[f].size() == 3 )
            {
                ++walls1;                                           // (out of cell 1: the other way round than out of cell 0)
                vector a; point c;
                polyGeometry(nf[f], P, a, c);
                vector b; polyGeometry(poly{12, 13, 14}, P, b, c);
                if( kind == 2 && (a & b) > 0 ) walls1 = -10;
            }
        const label expected = kind == 4 ? 0 : 1;
        const bool good = nFolds == expected && nCells == cellsLeft && label(ref.size()) == cellsLeft && label(nf.size()) == facesLeft
            && walls1 == wallsOf1 && (kind != 4 || label(nf.size()) == nBefore);
        if( !good )
            std::cerr << "Folds, " << what << ": " << nFolds << " taken out, " << nCells << " cells, " << nf.size() << " faces, "
                      << walls1 << " triangles left on the wall of cell 1\n";
        return good;
    };
    const bool good =
        run("two wall faces", 0, 2, 11, 0) & run("a splinter behind a wall face", 1, 2, 11, 0)
      & run("a cell behind a wall face", 2, 2, 12, 1) & run("a wall face on both sides", 3, 2, 11, 0)
      & run("a sheet between two cells", 4, 2, 13, 1);
    if( good ) std::cout << "Folds of no thickness are taken out, and nothing else\n";
    return good ? 0 : 1;
}


bool checkWallCellRemoval
(
    const bool inverted,
    const point& holeCentre,
    const scalar limit,
    const bool remove
)
{
    // Two regular cells and a very thin end cell. Keeping the wall faces
    // separate makes a merge leave a skewed strip on the larger cell.
    const label wallPatch = 1;
    const poly cap{8, 9, 10, 11};
    std::vector<point> points;
    for( const scalar x : {0., 1., 2., 2.0005} )
        points.insert(points.end(), {{x, 0, 0}, {x, 1, 0}, {x, 1, 1}, {x, 0, 1}});

    std::vector<poly> faces;
    std::vector<label> owner, neighbour, patch;
    std::vector<char> boundary;
    auto add = [&](const poly& loop, const label cell, const label next = -1)
    {
        faces.push_back(loop);
        owner.push_back(cell);
        neighbour.push_back(next);
        boundary.push_back(next < 0);
        patch.push_back(next < 0 ? (cell == 2 ? wallPatch : 0) : -1);
    };
    add({0, 3, 2, 1}, 0);
    for( label cell = 0; cell < 3; ++cell )
    {
        const label l = 4*cell, r = l + 4;
        add({l, r, r + 3, l + 3}, cell);
        add({l + 1, l + 2, r + 2, r + 1}, cell);
        add({l, l + 1, r + 1, r}, cell);
        add({l + 3, r + 3, r + 2, l + 2}, cell);
        if( cell == 2 && inverted ) add({r, r + 3, r + 2, r + 1}, cell);
        else add({r, r + 1, r + 2, r + 3}, cell, cell == 2 ? -1 : cell + 1);
    }

    cutCellMesher::repairSettings settings{};
    settings.maxSkew = 1;
    settings.maxNonOrtho = 85;
    settings.maxAspect = 1000;
    settings.rounds = 1;
    settings.keepManifold = true;
    settings.keepBoundaryFaces = true;
    // The inverted cap exercises the last-resort drop instead of absorption.
    settings.absorbFraction = inverted ? 0 : .01;
    settings.absorbInvalidFraction = settings.absorbFraction;
    settings.dropFraction = inverted ? .01 : 0;
    settings.maxWallRepairDistance = limit;

    // Model a patch that is in range on the replacement face except near a
    // small hole. Its four vertices pass even with the tight distance limit.
    const auto withinDistance = [&](const point& p, const scalar tolerance)
    {
        return mag(p - holeCentre) + tolerance >= .125;
    };
    const bool verticesPass = std::all_of(cap.begin(), cap.end(), [&](const label v)
    {
        return withinDistance(points[v], limit);
    });
    label samples = 0;
    bool correctRequest = true, rejectedSample = false;
    settings.withinWallDistance = [&](const point& p, const label id, const scalar tolerance)
    {
        ++samples;
        correctRequest &= id == wallPatch && tolerance == limit;
        const bool close = withinDistance(p, tolerance);
        rejectedSample |= !close;
        return close;
    };

    label nCells = 3;
    repairStats stats;
    const std::vector<scalar> maxMove(points.size(), 0);
    repairCutMesh(points, faces, owner, neighbour, boundary, nCells, maxMove, settings, stats, &patch);

    const auto capFace = std::find(faces.begin(), faces.end(), cap);
    const bool capMatches = [&]
    {
        if( capFace == faces.end() ) return false;
        const size_t f = capFace - faces.begin();
        return owner[f] == 1 && (remove ? boundary[f] && patch[f] == wallPatch && neighbour[f] == -1
                                      : !boundary[f] && patch[f] == -1 && neighbour[f] == 2);
    }();
    if( verticesPass && correctRequest && (samples > 0) == (limit > 0)
     && rejectedSample == !remove && (stats.failCheckMesh == 0) == remove
     && nCells == (remove ? 2 : 3) && capMatches
     && stats.absorbed == (remove && !inverted) && stats.dropped == (remove && inverted) )
        return true;

    std::cerr << "Wall cell " << (inverted ? "drop" : "absorption") << ", distance limit " << limit
              << ", expected removal " << remove << ": " << nCells << " cells, " << stats.absorbed
              << " absorbed, " << stats.dropped << " dropped, " << samples << " samples, rejected "
              << rejectedSample << ", correct request " << correctRequest << ", matching cap "
              << capMatches << ", " << stats.failCheckMesh << " checkMesh failures\n";
    return false;
}

int checkWallRepair()
{
    const point edgeMidpoint(2, .5, 0);
    const point faceInterior(2, .5, 1./6);
    for( const bool inverted : {false, true} )
    {
        if( !checkWallCellRemoval(inverted, faceInterior, 0, true)
         || !checkWallCellRemoval(inverted, faceInterior, .25, true)
         || !checkWallCellRemoval(inverted, edgeMidpoint, .0625, false)
         || !checkWallCellRemoval(inverted, faceInterior, .0625, false) )
            return 1;
    }
    std::cout << "Wall absorption and inverted-cell drops check the original patch beyond face vertices\n";
    return 0;
}

} // namespace
} // namespace Foam

int main()
{
    if( Foam::checkConeRepair() ) return 1;
    if( Foam::checkFolds() ) return 1;
    return Foam::checkWallRepair();
}
