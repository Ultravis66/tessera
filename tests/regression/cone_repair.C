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

} // namespace
} // namespace Foam

int main()
{
    return Foam::checkConeRepair();
}
