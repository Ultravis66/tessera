/*---------------------------------------------------------------------------*\
  Tessera: a cartesian mesher for OpenFOAM, based on cfMesh
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
  This file is part of Tessera, free software under the GNU General Public
  License version 3 or (at your option) any later version: see COPYING.
\*---------------------------------------------------------------------------*/

#include "limitedGrowth.H"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>

// limitedGrowth against the plain sweeps over all hairs that it replaces, bit by bit: hairs on a wall
// (a grid with holes, numbered in a mixed order), the room of some taken back, round after round.

using Foam::label;
using Foam::scalar;

int main(int argc, char* argv[])
{
    const int walls = argc > 1 ? std::atoi(argv[1]) : 300;
    long wrong = 0, runs = 0;
    for( int k = 0; k < walls; ++k )
    {
        std::mt19937 number(k);
        std::uniform_real_distribution<scalar> part(0, 1);
        const label nx = 1 + number() % 60, ny = 1 + number() % 60, n = nx*ny;
        std::vector<label> name(n);
        for( label i = 0; i < n; ++i ) name[i] = i;
        if( k % 3 ) std::shuffle(name.begin(), name.end(), number);
        std::vector<std::pair<label, label>> pairs;
        for( label y = 0; y < ny; ++y ) for( label x = 0; x < nx; ++x )
        {
            const label i = name[y*nx + x];
            const auto next = [&](const label a, const label b)
            {
                if( a >= nx || b >= ny || number() % 10 == 0 ) return;
                pairs.emplace_back(i, name[b*nx + a]);
                pairs.emplace_back(name[b*nx + a], i);
            };
            next(x + 1, y); next(x, y + 1); if( number() % 4 == 0 ) next(x + 1, y + 1);
        }
        std::sort(pairs.begin(), pairs.end());
        std::vector<label> start(n + 1, 0), nb;
        std::vector<scalar> step;
        for( const auto& p : pairs ) { ++start[p.first + 1]; nb.push_back(p.second); step.push_back(0.3*part(number)); }
        for( label i = 0; i < n; ++i ) start[i + 1] += start[i];

        std::vector<scalar> room(n), height(n);
        std::vector<char> target(n);
        for( label i = 0; i < n; ++i )
        {
            room[i] = number() % 5 ? 4*part(number) : (k % 2 ? -part(number) : scalar(0));
            height[i] = part(number);
            target[i] = k % 4 > 1 || (k % 4 == 1 && number() % 2);
        }
        // (as in layerCellRows::apply)
        const auto limit = [&](const label i, const std::vector<scalar>& grow)
        {
            scalar g = grow[i];
            for( label j = start[i]; j < start[i + 1]; ++j )
            {
                if( !target[i] ) { g = std::min(g, std::max(scalar(0), grow[nb[j]]) + step[j]); continue; }
                const scalar delta = height[nb[j]] + grow[nb[j]] - height[i];
                if( g > 0 ) g = std::max(scalar(0), std::min(g, delta + step[j]));
                else if( g < 0 ) g = std::min(scalar(0), std::max(g, delta - step[j]));
            }
            const scalar tolerance = 1e-12*(std::fabs(grow[i]) + 1);
            return g < grow[i] - tolerance || g > grow[i] + tolerance ? g : grow[i];
        };

        Foam::limitedGrowth growth(n, start, nb);
        for( int round = 0; round < 40; ++round )
        {
            std::vector<scalar> grow(room);
            for( int sweep = 0; sweep < 200; ++sweep )
            {
                bool changed = false;
                for( int pass = 0; pass < 2; ++pass )
                    for( label j = 0; j < n; ++j )
                    {
                        const label i = pass ? n - 1 - j : j;
                        const scalar g = limit(i, grow);
                        if( g != grow[i] ) { grow[i] = g; changed = true; }
                    }
                if( !changed ) break;
            }
            growth.run(room, limit);
            ++runs;
            if( std::memcmp(growth().data(), grow.data(), n*sizeof(scalar)) ) ++wrong;

            // the room of some hairs taken back, of fewer in every round (and of none, once)
            const label nBack = round == 20 ? 0 : 1 + label(n*part(number)/(1 + round*round));
            for( label j = 0; j < nBack; ++j )
            {
                const label i = number() % n;
                room[i] = round > 30 ? scalar(0) : 0.5*grow[i];
            }
        }
    }
    std::printf("limited growth: %ld of %ld runs differ from the plain sweeps\n", wrong, runs);
    return wrong ? 1 : 0;
}
