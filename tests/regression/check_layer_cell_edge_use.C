/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "cellEdgeUse.H"

#include <array>
#include <cassert>
#include <cstdint>
#include <map>
#include <vector>

template<class Index>
void checkCounts()
{
    using Edge = std::pair<Index, Index>;
    using Count = std::pair<Edge, Index>;

    Foam::cellEdgeUse<Index> edges;
    const auto check = [&](const std::vector<Edge>& input)
    {
        std::map<Edge, Index> expected;
        std::vector<Count> actual;
        edges.clear();
        for( const Edge& edge : input )
        {
            ++expected[std::minmax(edge.first, edge.second)];
            edges.add(edge.first, edge.second);
        }
        edges.forEach([&](const Edge& edge, const Index count)
        {
            actual.emplace_back(edge, count);
        });
        assert(actual == std::vector<Count>(expected.begin(), expected.end()));
        return actual;
    };

    // Each tetrahedron edge appears twice across its four triangular faces.
    const std::vector<Edge> tetrahedron
    {
        {5, 1}, {1, 7}, {7, 5}, {1, 5}, {5, 3}, {3, 1},
        {1, 3}, {3, 7}, {7, 1}, {3, 5}, {5, 7}, {7, 3}
    };
    const auto closed = check(tetrahedron);
    assert(closed.size() == 6);
    for( const Count& entry : closed )
        assert(entry.second == 2);

    auto open = tetrahedron;
    open.erase(open.begin(), open.begin() + 3);
    const auto openCounts = check(open);
    assert(std::count_if(openCounts.begin(), openCounts.end(),
        [](const Count& entry) { return entry.second == 1; }) == 3);

    auto pinched = tetrahedron;
    pinched.emplace_back(5, 1);
    pinched.emplace_back(1, 5);
    const auto pinchedCounts = check(pinched);
    assert(pinchedCounts.front() == Count({1, 3}, 2));
    assert(pinchedCounts[1] == Count({1, 5}, 4));

    const auto degenerate = check({{9, 9}, {7, -2}, {-2, 7}, {9, 9}, {9, 9}});
    assert(degenerate.front() == Count({-2, 7}, 2));
    assert(degenerate.back() == Count({9, 9}, 3));

    // Exercise reuse after growing beyond the number of edges in a hex.
    std::vector<Edge> many;
    for(Index i=100; i>0; --i)
        many.emplace_back(i, 0);
    assert(check(many).size() == 100);
    assert(check({}).empty());
    assert(check(tetrahedron) == closed);
}

int main()
{
    checkCounts<std::int32_t>();
    checkCounts<std::int64_t>();
}
