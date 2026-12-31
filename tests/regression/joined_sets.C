/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "label.H"
#include "List.H"
#include "parallelLists.H"

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <random>

// joinedSets joined and read on all threads, 900 times over: strips of some
// 200 items, joined from the front, in a mixed order and from the back (which
// makes the deepest trees). The root of every item has to be the first of its
// strip. Until 2026-12-23 roots() moved up entries of other items on its way,
// and in 3 of 900 rounds an entry another thread had finished was wrong again.

int main(int argc, char* argv[])
{
    using Foam::label;
    const label n = 300000;
    const int rounds = argc > 1 ? std::atoi(argv[1]) : 900;
    long wrong = 0;
    int wrongRounds = 0;
    for( int k = 0; k < rounds; ++k )
    {
        std::mt19937 number(k);
        std::vector<std::pair<label, label>> pairs;
        std::vector<char> tied(n, 0);
        for( label i = 0; i + 1 < n; ++i )
            if( number() % 200 ) { pairs.emplace_back(i, i + 1); tied[i + 1] = 1; }
        if( k % 3 == 1 ) std::shuffle(pairs.begin(), pairs.end(), number);
        if( k % 3 == 2 ) std::reverse(pairs.begin(), pairs.end());

        Foam::joinedSets sets(n);
        # pragma omp parallel for num_threads(Foam::listThreads(n)) schedule(static)
        for( label i = 0; i < label(pairs.size()); ++i ) sets.join(pairs[i].first, pairs[i].second);

        const auto& root = sets.roots();
        long here = 0;
        for( label i = 0, first = 0; i < n; ++i )
        {
            if( !tied[i] ) first = i;
            if( root[i] != first ) ++here;
        }
        wrong += here;
        wrongRounds += here > 0;
    }
    std::printf("joined sets: %d of %d rounds wrong, %ld wrong entries\n", wrongRounds, rounds, wrong);
    return wrongRounds ? 1 : 0;
}
