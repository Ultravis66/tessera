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

    CFMESH_TIMINGS=live also prints every section of half a second or more as it
    ends (for a run that is stopped before its end). CFMESH_TIMINGS=rounds also
    prints after every mesh of the repair what that one took.

    Without it a timer costs one branch. Timers nest (a parent's time includes
    its children's); they are meant for the serial parts and for whole parallel
    regions, not for the inside of a parallel loop. Beside the wall time each
    name gets the CPU time of the whole process over the same spans, and their
    ratio, the threads busy on average there (about 1 in a serial part, up to
    the threads asked for in a parallel one).

        void f()
        {
            scopeTimer timer("f");
            ...
        }
\*---------------------------------------------------------------------------*/

#ifndef scopeTimer_H
#define scopeTimer_H

#include <chrono>
#include <ctime>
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
public:

    //- CPU seconds of the process so far (all its threads)
    static double cpuNow()
    {
        timespec t;
        if( clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &t) != 0 )
            return 0;
        return double(t.tv_sec) + 1e-9*double(t.tv_nsec);
    }

private:

    struct entry
    {
        double seconds;
        double cpu;
        long calls;
        entry() : seconds(0), cpu(0), calls(0) {}
    };

    struct registry
    {
        bool on;
        bool live;
        bool rounds;
        std::mutex lock;
        std::map<std::string, entry> entries;
        std::map<std::string, entry> before;                // as they were when the last round ended
        std::chrono::steady_clock::time_point start;
        double cpuStart;

        registry()
        :
            on(false),
            live(false),
            rounds(false),
            start(std::chrono::steady_clock::now()),
            cpuStart(cpuNow())
        {
            const char* e = std::getenv("CFMESH_TIMINGS");
            on = e && *e && std::string(e) != "0";
            live = on && std::string(e) == "live";
            rounds = on && std::string(e) == "rounds";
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
                "\nCFMESH_TIMINGS (wall seconds, nested; run %.2f s, %.2f cpu-s)\n"
                "%10s %6s %10s %7s %8s %10s  %s\n",
                total, cpuNow() - cpuStart, "seconds", "%", "cpu-s", "threads", "calls", "ms/call", "scope"
            );
            for( const auto& x : v )
                std::printf
                (
                    "%10.3f %6.1f %10.3f %7.2f %8ld %10.3f  %s\n",
                    x.second.seconds,
                    100.0*x.second.seconds/(total > 0 ? total : 1),
                    x.second.cpu,
                    x.second.seconds > 0 ? x.second.cpu/x.second.seconds : 0.0,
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
    double cpu0_;
    bool on_;

public:

    explicit scopeTimer(const char* name)
    :
        name_(name),
        t0_(),
        cpu0_(0),
        on_(reg().on)
    {
        if( on_ )
        {
            t0_ = std::chrono::steady_clock::now();
            cpu0_ = cpuNow();
        }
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

        add(name_, s, cpuNow() - cpu0_);
    }

    //- CFMESH_TIMINGS=rounds: what took a twentieth of a second or more since the last call
    static void round(const char* what)
    {
        registry& r = reg();
        if( !r.rounds ) return;
        std::lock_guard<std::mutex> guard(r.lock);
        std::vector<std::pair<double, std::string> > v;
        for( const auto& x : r.entries )
        {
            const double t = x.second.seconds - r.before[x.first].seconds;
            if( t >= 0.05 ) v.push_back(std::make_pair(-t, x.first));
        }
        std::sort(v.begin(), v.end());
        for( const auto& x : v )
        {
            const entry& now = r.entries[x.second];
            const entry& then = r.before[x.second];
            std::printf("CFMESH_ROUND %s %8.3f s %6.2f threads %5ld calls  %s\n", what, -x.first, (now.cpu - then.cpu)/-x.first, now.calls - then.calls, x.second.c_str());
        }
        std::fflush(stdout);
        r.before = r.entries;
    }

    //- whether timings are being collected
    static bool active()
    {
        return reg().on;
    }

    //- add seconds (and CPU seconds, if known) and one call to a name
    static void add(const char* name, const double seconds, const double cpu = 0)
    {
        registry& r = reg();
        if( !r.on )
            return;
        std::lock_guard<std::mutex> guard(r.lock);
        entry& e = r.entries[name];
        e.seconds += seconds;
        e.cpu += cpu;
        ++e.calls;
        if( r.live && seconds >= 0.5 )
        {
            std::printf("TIMING %8.2f s %6.2f threads  %s\n", seconds, cpu/seconds, name);
            std::fflush(stdout);
        }
    }
};


//- Consecutive sections of one function: next("name") ends the section
//- before it and starts a new one; the last ends with the object.
class sectionTimer
{
    const char* name_;
    std::chrono::steady_clock::time_point t0_;
    double cpu0_;

public:

    sectionTimer() : name_(NULL), t0_(), cpu0_(0) {}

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
                ).count(),
                scopeTimer::cpuNow() - cpu0_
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
            cpu0_ = scopeTimer::cpuNow();
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
