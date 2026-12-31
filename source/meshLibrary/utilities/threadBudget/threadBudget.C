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

#include "threadBudget.H"

#ifdef USE_OMP
#include <omp.h>
#endif
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <csignal>
#include <thread>
#include <dirent.h>
#include <pthread.h>
#include <unistd.h>

namespace Foam
{
namespace threadBudget
{

static int requestedThreads = 0;

void record()
{
    # ifdef USE_OMP
    // The threads a region really gets: fewer than asked for where OMP_THREAD_LIMIT or a system short of
    // threads says so. Many lists are made one part for each thread asked for, and the part of a thread
    // that never came would stay empty: a mesh with holes in its addressing, or a crash.
    omp_set_dynamic(0);
    int given = 1;
    # pragma omp parallel
    {
        # pragma omp single
        given = omp_get_num_threads();
    }
    if( given < omp_get_max_threads() ) omp_set_num_threads(given);
    requestedThreads = given;
    # else
    requestedThreads = 1;
    # endif
}

int requested()
{
    if( requestedThreads > 0 )
        return requestedThreads;
    // not recorded (another executable): the current OpenMP default
    # ifdef USE_OMP
    return omp_get_max_threads();
    # else
    return 1;
    # endif
}

# ifdef USE_OMP
namespace
{

//- the time the threads of this program have stood waiting for a processor,
//  all together, in seconds; less than 0 where the system does not say
double waitedForProcessor()
{
    DIR* tasks = opendir("/proc/self/task");
    if( !tasks ) return -1;
    double sum = 0;
    int nRead = 0;
    while( const dirent* e = readdir(tasks) )
    {
        if( e->d_name[0] == '.' ) continue;
        char name[300];
        std::snprintf(name, sizeof(name), "/proc/self/task/%s/schedstat", e->d_name);
        std::FILE* f = std::fopen(name, "r");
        if( !f ) continue;
        unsigned long long ran, waited;
        if( std::fscanf(f, "%llu %llu", &ran, &waited) == 2 ) { sum += 1e-9*waited; ++nRead; }
        std::fclose(f);
    }
    closedir(tasks);
    return nRead ? sum : -1;
}

//- Sends the waiting threads to sleep at once while other programs need the
//  processors this one works on. OpenMP does so by itself when it has more
//  threads than there are processors; that is brought about by threads that
//  only sleep. Runs in a thread of its own until the program ends.
void watchTheMachine()
{
    typedef std::chrono::steady_clock clock;
    const auto wait = [](const double s) { std::this_thread::sleep_for(std::chrono::duration<double>(s)); };
    const int processors = omp_get_num_procs();
    double quiet = 0.25;
    while( true )
    {
        // Threads that wait awake keep their processors: where another program has one of them, one of our
        // threads stands in line for it all the time (one other program: 0.7 to 1.3 threads in line on
        // average, over a quarter of a second; none: 0.25 at most).
        const clock::time_point start = clock::now();
        double w[3] = {-1, waitedForProcessor(), waitedForProcessor()};
        clock::time_point at[3] = {start, start, clock::now()};
        if( w[2] < 0 ) return;
        do
        {
            wait(0.125);
            for( int i = 0; i < 2; ++i ) { w[i] = w[i + 1]; at[i] = at[i + 1]; }
            w[2] = waitedForProcessor(); at[2] = clock::now();
        }
        while( w[2] - w[0] < 0.5*std::chrono::duration<double>(at[2] - at[0]).count() );

        // Asleep for half a second, then another look; twice as long each time it is found still busy. (Four
        // seconds at first: a disturbance of a quarter of a second made a run of 3.7 s one of 5, one time in ten.)
        quiet = std::chrono::duration<double>(clock::now() - start).count() < 1 ? std::min(2*quiet, 30.) : 0.5;
        // (the team ends with the thread that has it, and OpenMP counts it no more)
        std::thread asleep([&]()
        {
            # pragma omp parallel num_threads(std::max(2, processors - requested() + 2))
            {
                # pragma omp master
                wait(quiet);
            }
        });
        asleep.join();
    }
}

} // End anonymous namespace
# endif

void waitAsleep(char* argv[])
{
    # ifdef USE_OMP
    if( std::getenv("TESSERA_WATCH_MACHINE") )
    {
        // (for this program alone, not for those it starts. Signals go to the
        // main thread as before)
        unsetenv("TESSERA_WATCH_MACHINE");
        sigset_t every, before;
        sigfillset(&every);
        pthread_sigmask(SIG_SETMASK, &every, &before);
        std::thread(watchTheMachine).detach();
        pthread_sigmask(SIG_SETMASK, &before, nullptr);
        return;
    }
    if( std::getenv("OMP_WAIT_POLICY") || std::getenv("GOMP_SPINCOUNT") ) return;
    // (by its own path: started as /proc/self/exe the process would be called exe)
    char path[4096];
    const ssize_t n = readlink("/proc/self/exe", path, sizeof(path) - 1);
    // (where the system does not say how long threads stood in line: asleep after a few microseconds, always)
    const bool watch = waitedForProcessor() >= 0;
    if( n <= 0 || setenv("GOMP_SPINCOUNT", watch ? "100000" : "2000", 1) != 0 ) return;
    path[n] = 0;
    if( watch ) setenv("TESSERA_WATCH_MACHINE", "1", 1);
    // Memory in pieces of 2 MB where the system has them. Lists of the whole mesh are made and handed back
    // all the time, and their memory came in pages of 4 kB, each fetched from the system by whichever
    // thread wrote to it first: 15 million times on a hull of 4 million cells, a second and a half of 32
    // threads for every minute, and most of it where one thread made a list alone. (glibc's own setting,
    // read when the program starts; not changed where GLIBC_TUNABLES is set already.)
    setenv("GLIBC_TUNABLES", "glibc.malloc.hugetlb=1", 0);
    execv(path, argv);
    // (not started again: it runs on as it is)
    # endif
}

} // End namespace threadBudget
} // End namespace Foam
