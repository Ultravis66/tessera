/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/


#ifndef cellEdgeUse_H
#define cellEdgeUse_H

#include <algorithm>
#include <utility>
#include <vector>

namespace Foam
{

// Count undirected edges in one cell shell. Reuse storage between cells and
// visit the counts in edge-label order, as the closure diagnostics require.
template<class Index>
class cellEdgeUse
{
    std::vector<std::pair<Index, Index>> edges_;

public:
    void clear()
    {
        edges_.clear();
    }

    void add(const Index a, const Index b)
    {
        edges_.emplace_back(std::min(a, b), std::max(a, b));
    }

    template<class Visit>
    void forEach(Visit visit)
    {
        std::sort(edges_.begin(), edges_.end());

        auto first = edges_.cbegin();
        while( first != edges_.cend() )
        {
            auto last = first + 1;
            while( last != edges_.cend() && *last == *first )
                ++last;

            visit(*first, static_cast<Index>(last - first));
            first = last;
        }
    }
};

} // End namespace Foam

#endif
