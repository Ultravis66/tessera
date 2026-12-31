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
    limitedGrowth

    How much every hair of a layer sheet may grow, where the growth changes
    along the wall by a limited slope: from the room of each hair, forward
    and backward over all hairs, one after the other, until none changes.

    layerCellRows does this again after every round in which it took back the
    room of some hairs: always from the room, for all hairs, some fifty times.
    Here a hair is only looked at when it or a hair next to it changed, and
    a run after the first keeps to the record of the one before: at a hair
    where nothing near it differs from the last run at the same moment, the
    outcome is the same as well. The values are those of the plain sweeps, to
    the last bit (tests/regression/limited_growth.C).
\*---------------------------------------------------------------------------*/

#ifndef limitedGrowth_H
#define limitedGrowth_H

#include "label.H"
#include "scalar.H"
#include "parallelLists.H"

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace Foam
{

class limitedGrowth
{
    typedef std::vector<std::pair<label, scalar>> changes;

    const label n_;

    //- the hairs next to hair i: nb_[start_[i]] to nb_[start_[i + 1]], each the neighbour of the other
    const std::vector<label>& start_;
    const std::vector<label>& nb_;

    //- the growth, and what it was in the last run at the same moment
    std::vector<scalar> grow_, was_;

    //- the room the last run started from
    std::vector<scalar> room_;

    //- of a hair and those next to it: how many differ from the last run now
    std::vector<label> nDiffer_;

    //- the hairs to look at: one bit each
    std::vector<uint64_t> look_;

    //- what changed in every pass, in the order it did
    std::vector<changes> record_;

    bool first_;

    void mark(const label i) { look_[i >> 6] |= uint64_t(1) << (i & 63); }

    void markNear(const label i)
    {
        for( label k = start_[i]; k < start_[i + 1]; ++k ) mark(nb_[k]);
    }

    void differ(const label i, const label by)
    {
        nDiffer_[i] += by;
        for( label k = start_[i]; k < start_[i + 1]; ++k ) nDiffer_[nb_[k]] += by;
        mark(i);
        markNear(i);
    }

    //- the next hair to look at from i on, forward (n_ if none) or backward (-1)
    label next(const label i, const bool forward) const
    {
        if( i < 0 || i >= n_ ) return forward ? n_ : label(-1);
        label w = i >> 6;
        uint64_t bits = forward ? look_[w] & (~uint64_t(0) << (i & 63)) : look_[w] & (~uint64_t(0) >> (63 - (i & 63)));
        const label end = forward ? label(look_.size()) : label(-1), step = forward ? 1 : -1;
        while( !bits )
        {
            w += step;
            if( w == end ) return forward ? n_ : label(-1);
            bits = look_[w];
        }
        return 64*w + (forward ? __builtin_ctzll(bits) : 63 - __builtin_clzll(bits));
    }

public:

    limitedGrowth(const label n, const std::vector<label>& start, const std::vector<label>& nb)
    :
        n_(n), start_(start), nb_(nb), nDiffer_(n, 0), look_((n + 63)/64, 0), first_(true)
    {}

    const std::vector<scalar>& operator()() const { return grow_; }

    //- a list copied by all threads: with a million hairs these lists are most of what a run after the first costs
    static void copy(const std::vector<scalar>& from, std::vector<scalar>& to)
    {
        if( to.size() != from.size() ) to.resize(from.size());
        # ifdef USE_OMP
        # pragma omp parallel for num_threads(listThreads(label(from.size()))) schedule(static)
        # endif
        for( label i = 0; i < label(from.size()); ++i ) to[i] = from[i];
    }

    //- limit(i, grow): the growth of hair i with the others as they are now. Asked again with nothing
    //  changed near i it must not change its mind
    template<class Limit>
    void run(const std::vector<scalar>& room, const Limit& limit)
    {
        std::fill(look_.begin(), look_.end(), uint64_t(0));
        if( first_ )
        {
            for( label i = 0; i < n_; ++i ) mark(i);
        }
        else
        {
            # ifdef USE_OMP
            # pragma omp parallel for num_threads(listThreads(n_)) schedule(static)
            # endif
            for( label i = 0; i < n_; ++i ) nDiffer_[i] = 0;
            std::vector<label> other;
            gatherInOrder<label>(n_, other, [&](const label i, std::vector<label>& mine) { if( room[i] != room_[i] ) mine.push_back(i); });
            for( const label i : other ) differ(i, 1);
            was_.swap(room_);
        }
        copy(room, grow_);
        copy(room, room_);

        std::vector<changes> now;
        const changes none;
        bool changed = true;
        for( label pass = 0; pass < 400 && (changed || pass % 2); ++pass )
        {
            const bool forward = pass % 2 == 0;
            if( forward ) changed = false;
            const changes& then = !first_ && pass < label(record_.size()) ? record_[pass] : none;
            size_t at = 0;
            now.push_back(changes());
            changes& here = now.back();
            for( label from = forward ? 0 : n_ - 1;; )
            {
                label i = next(from, forward);
                const bool recorded = at < then.size() && (forward ? then[at].first <= i : then[at].first >= i);
                if( recorded ) i = then[at].first;
                if( i < 0 || i >= n_ ) break;
                from = forward ? i + 1 : i - 1;

                const bool alike = !first_ && nDiffer_[i] == 0;
                const bool looked = look_[i >> 6] >> (i & 63) & 1;
                const bool differed = !first_ && grow_[i] != was_[i];
                scalar g = grow_[i];
                if( alike ) { if( recorded ) g = then[at].second; }
                else if( looked ) g = limit(i, grow_);
                if( recorded ) was_[i] = then[at++].second;
                if( g != grow_[i] )
                {
                    grow_[i] = g;
                    here.push_back(std::make_pair(i, g));
                    changed = true;
                    markNear(i);
                }
                const bool differs = !first_ && grow_[i] != was_[i];
                if( differs != differed ) differ(i, differs ? 1 : -1);
                look_[i >> 6] &= ~(uint64_t(1) << (i & 63));
            }
        }
        record_.swap(now);
        first_ = false;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
