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
    A tree of the triangles of a surface, for searches on all threads
    (gapFill, narrowGaps).

\*---------------------------------------------------------------------------*/

#ifndef cellBoxTree_H
#define cellBoxTree_H

#include "point.H"
#include "label.H"
#include "threadBudget.H"

#include <algorithm>
#include <cmath>
#include <vector>

namespace Foam
{

//- closest point on triangle abc to p (Ericson, Real-Time Collision Detection)
inline point closestOnTriangle(const point& p, const point& a, const point& b, const point& c)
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

//- triangles in a tree. As boxes of whole triGrid cells: the triangles a
//- triGrid would list in a range of cells are found without visiting the
//- cells one by one (in a grid of a car's small triangles its ground plane
//- filled about 10^8 cells, and each ground triangle searched millions of
//- them). And per group the bounds of their points and of their normals,
//- to pass over the groups that cannot hold what is looked for.
struct cellBoxTree
{
    struct box { long lo[3], hi[3]; };

    //- integer bins for the tree. A large triangle is stored once, regardless
    //- of the number of bins covered by its bounding box.
    struct grid
    {
        scalar h;
        long ix(const scalar v) const { return long(std::floor(v/h)); }
    };

    //- a group of triangles: the bounds of their cells, of their points and
    //- of their normals' components
    struct node { box b; point pLo, pHi; vector nLo, nHi; };

    static bool overlap(const box& a, const box& b)
    {
        for (int d = 0; d < 3; ++d)
            if (a.hi[d] < b.lo[d] || b.hi[d] < a.lo[d]) return false;
        return true;
    }

    static const size_t width = 8;          // children per node

    std::vector<box> items;                 // the boxes in tree order
    std::vector<label> index;               // their index in the input
    std::vector<std::vector<node>> levels;  // levels[0]: groups of items,
                                            // levels[l]: of levels[l-1]

    //- 21 bits of v spread to every third bit (Morton code)
    static unsigned long long spread(unsigned long long v)
    {
        v &= 0x1fffffULL;
        v = (v | v << 32) & 0x1f00000000ffffULL;
        v = (v | v << 16) & 0x1f0000ff0000ffULL;
        v = (v | v << 8) & 0x100f00f00f00f00fULL;
        v = (v | v << 4) & 0x10c30c30c30c30c3ULL;
        v = (v | v << 2) & 0x1249249249249249ULL;
        return v;
    }

    //- the cells and the normals of the triangles by input index;
    //- bounds(i, lo, hi) gives the bounds of the points of triangle i
    template<class B>
    cellBoxTree
    (
        const std::vector<box>& boxes,
        const std::vector<vector>& normal,
        B bounds
    )
    {
        // sorted by the Morton code of the lowest cell, so a group holds
        // boxes near each other
        const size_t n = boxes.size();
        long lo[3], hi[3];
        for (int d = 0; d < 3; ++d) { lo[d] = n ? boxes[0].lo[d] : 0; hi[d] = lo[d]; }
        for (const box& b : boxes)
            for (int d = 0; d < 3; ++d)
            {
                lo[d] = std::min(lo[d], b.lo[d]);
                hi[d] = std::max(hi[d], b.lo[d]);
            }
        int shift = 0;
        for (int d = 0; d < 3; ++d)
            while (shift < 63 && ((hi[d] - lo[d]) >> shift) >= (1L << 21)) ++shift;
        std::vector<std::pair<unsigned long long, label>> order(n);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(n>=16384)
        # endif
        for (size_t i = 0; i < n; ++i)
        {
            unsigned long long code = 0;
            for (int d = 0; d < 3; ++d)
                code |= spread(static_cast<unsigned long long>(boxes[i].lo[d] - lo[d]) >> shift) << d;
            order[i] = std::make_pair(code, label(i));
        }
        std::sort(order.begin(), order.end());
        items.resize(n);
        index.resize(n);
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(n>=16384)
        # endif
        for (size_t i = 0; i < n; ++i)
        {
            items[i] = boxes[order[i].second];
            index[i] = order[i].second;
        }
        while ((levels.empty() ? items.size() : levels.back().size()) > width)
        {
            const size_t nBelow = levels.empty() ? items.size() : levels.back().size();
            std::vector<node> up((nBelow + width - 1)/width);
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(threadBudget::requested()) schedule(static) if(nBelow>=16384)
            # endif
            for (size_t g = 0; g < up.size(); ++g)
                for (size_t c = g*width; c < std::min((g + 1)*width, nBelow); ++c)
                {
                    node child;
                    if (levels.empty())
                    {
                        child.b = items[c];
                        bounds(index[c], child.pLo, child.pHi);
                        child.nLo = child.nHi = normal[index[c]];
                    }
                    else
                    {
                        child = levels.back()[c];
                    }
                    node& a = up[g];
                    if (c == g*width)
                    {
                        a = child;
                        continue;
                    }
                    for (int d = 0; d < 3; ++d)
                    {
                        a.b.lo[d] = std::min(a.b.lo[d], child.b.lo[d]);
                        a.b.hi[d] = std::max(a.b.hi[d], child.b.hi[d]);
                    }
                    a.pLo = min(a.pLo, child.pLo);
                    a.pHi = max(a.pHi, child.pHi);
                    a.nLo = min(a.nLo, child.nLo);
                    a.nHi = max(a.nHi, child.nHi);
                }
            levels.push_back(std::move(up));
        }
    }

    //- f(index) for every triangle whose box overlaps q, except in the
    //- groups passed over: bound(node) is a lower bound of what a triangle
    //- of the group can give (VGREAT: nothing), and a group whose bound
    //- reaches limit is passed over. The groups with the lowest bound are
    //- taken first; f may lower limit.
    template<class K, class F>
    void forNear(const box& q, K bound, const scalar& limit, F f) const
    {
        // (level, node, bound). A group's nodes go on in falling bound, so
        // the lowest comes off first. At most width entries per level on
        // the way down, and fewer than 22 levels.
        struct entry { int level; size_t i; scalar d; };
        entry stack[512];
        int top = 0;
        auto push = [&](const int level, const size_t first, const size_t end)
        {
            const int start = top;
            for (size_t c = first; c < end; ++c)
            {
                if (level < 0)
                {
                    if (overlap(items[c], q)) f(index[c]);
                    continue;
                }
                const node& n = levels[level][c];
                if (!overlap(n.b, q)) continue;
                const scalar d = bound(n);
                if (d >= limit) continue;
                int k = top++;
                for (; k > start && stack[k - 1].d < d; --k) stack[k] = stack[k - 1];
                stack[k] = entry{level, c, d};
            }
        };
        const int L = int(levels.size()) - 1;
        push(L, 0, L < 0 ? items.size() : levels[L].size());
        while (top)
        {
            const entry e = stack[--top];
            if (e.d >= limit) continue;
            const size_t nBelow = e.level ? levels[e.level - 1].size() : items.size();
            push(e.level - 1, e.i*width, std::min((e.i + 1)*width, nBelow));
        }
    }
};

} // End namespace Foam

#endif
