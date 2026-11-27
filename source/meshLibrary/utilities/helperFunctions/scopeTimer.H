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
  cfMesh v2

    scopeTimer: where the time goes, by name.

    A scopeTimer in a function adds the wall time of that scope and one call to
    its name. With the environment variable CFMESH_TIMINGS set (to anything
    but 0) the totals are printed when the program ends, largest first:

        CFMESH_TIMINGS=1 cartesianMesh

    Without it a timer costs one branch. Timers nest (a parent's time includes
    its children's); they are meant for the serial parts and for whole parallel
    regions, not for the inside of a parallel loop.

        void f()
        {
            scopeTimer timer("f");
            ...
        }
\*---------------------------------------------------------------------------*/

#ifndef scopeTimer_H
#define scopeTimer_H

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <mutex>
#include <string>
#include <vector>
#include <algorithm>

namespace Foam
{

class scopeTimer
{
    struct entry
    {
        double seconds;
        long calls;
        entry() : seconds(0), calls(0) {}
    };

    struct registry
    {
        bool on;
        std::mutex lock;
        std::map<std::string, entry> entries;
        std::chrono::steady_clock::time_point start;

        registry()
        :
            on(false),
            start(std::chrono::steady_clock::now())
        {
            const char* e = std::getenv("CFMESH_TIMINGS");
            on = e && *e && std::string(e) != "0";
        }

        ~registry()
        {
            if( !on || entries.empty() )
                return;

            const double total =
                std::chrono::duration<double>
                (
                    std::chrono::steady_clock::now() - start
                ).count();

            std::vector<std::pair<std::string, entry> > v
            (
                entries.begin(),
                entries.end()
            );
            std::sort
            (
                v.begin(),
                v.end(),
                []
                (
                    const std::pair<std::string, entry>& a,
                    const std::pair<std::string, entry>& b
                )
                {
                    return a.second.seconds > b.second.seconds;
                }
            );

            std::printf
            (
                "\nCFMESH_TIMINGS (wall seconds, nested; run %.2f s)\n"
                "%10s %6s %8s %10s  %s\n",
                total, "seconds", "%", "calls", "ms/call", "scope"
            );
            for( const auto& x : v )
                std::printf
                (
                    "%10.3f %6.1f %8ld %10.3f  %s\n",
                    x.second.seconds,
                    100.0*x.second.seconds/(total > 0 ? total : 1),
                    x.second.calls,
                    1000.0*x.second.seconds/(x.second.calls ? x.second.calls : 1),
                    x.first.c_str()
                );
            std::fflush(stdout);
        }
    };

    static registry& reg()
    {
        static registry r;
        return r;
    }

    const char* name_;
    std::chrono::steady_clock::time_point t0_;
    bool on_;

public:

    explicit scopeTimer(const char* name)
    :
        name_(name),
        t0_(),
        on_(reg().on)
    {
        if( on_ )
            t0_ = std::chrono::steady_clock::now();
    }

    ~scopeTimer()
    {
        if( !on_ )
            return;

        const double s =
            std::chrono::duration<double>
            (
                std::chrono::steady_clock::now() - t0_
            ).count();

        registry& r = reg();
        std::lock_guard<std::mutex> guard(r.lock);
        entry& e = r.entries[name_];
        e.seconds += s;
        ++e.calls;
    }

    //- whether timings are being collected
    static bool active()
    {
        return reg().on;
    }

    //- add seconds and one call to a name
    static void add(const char* name, const double seconds)
    {
        registry& r = reg();
        if( !r.on )
            return;
        std::lock_guard<std::mutex> guard(r.lock);
        entry& e = r.entries[name];
        e.seconds += seconds;
        ++e.calls;
    }
};


//- Consecutive sections of one function: next("name") ends the section
//- before it and starts a new one; the last ends with the object.
class sectionTimer
{
    const char* name_;
    std::chrono::steady_clock::time_point t0_;

public:

    sectionTimer() : name_(NULL), t0_() {}

    ~sectionTimer()
    {
        stop();
    }

    void stop()
    {
        if( name_ && scopeTimer::active() )
            scopeTimer::add
            (
                name_,
                std::chrono::duration<double>
                (
                    std::chrono::steady_clock::now() - t0_
                ).count()
            );
        name_ = NULL;
    }

    void next(const char* name)
    {
        stop();
        if( scopeTimer::active() )
        {
            name_ = name;
            t0_ = std::chrono::steady_clock::now();
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
