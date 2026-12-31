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
    threadBudget

    The number of OpenMP threads the user asked for (OMP_NUM_THREADS),
    recorded once at start-up. Stages that run single-threaded for
    reproducibility can still run a verified race-free loop in parallel with
    "# pragma omp parallel for num_threads(threadBudget::requested())".

    The value lives in the library (threadBudget.C), so the executable and
    the library see the same one.
\*---------------------------------------------------------------------------*/

#ifndef threadBudget_H
#define threadBudget_H
#ifdef USE_OMP
#include <omp.h>
#endif
#include <cstdlib>
#include <string>

namespace Foam
{
namespace threadBudget
{

//- Record the current thread count (call once, before any serial scope)
void record();

//- Threads the user asked for (at least 1)
int requested();

//- Start this program again with waiting threads as the machine has room for
//  them, unless the environment says how they should wait (call first in
//  main). Between two loops the threads wait awake for up to about a
//  millisecond: on a machine of 32 threads a loop starts in 0.05 ms, and in
//  0.8 ms where the threads must be woken first; a mesh has tens of thousands
//  of loops. But a thread that has lost its core to another program then holds
//  up all the others, which keep their cores busy (8 cores taken by others:
//  the same mesh in 66 s awake, 15 s asleep). So the use of the machine is
//  watched: while other programs need the cores, the threads sleep at once.
//  The setting is read before main, hence the second start (the process keeps
//  its number).
void waitAsleep(char* argv[]);

} // End namespace threadBudget

//- Run the enclosing scope on one OpenMP thread (restores the count on exit),
//  for a stage whose threaded result depends on thread scheduling: on one
//  thread the same case gives the same mesh every time.
//
//  Which stages run threaded:
//  - patchAssignment, surfaceProjection, edgeExtraction: threaded. Their
//    result no longer depends on scheduling (the same mesh in every one of
//    twelve 16-thread runs of the propeller and on Rotor37, 2026-11-20; the
//    checked, ordered point moves made them so).
//  - layerGeneration: one thread (its topology audit failed at random when
//    threaded, and it gains nothing).
//  - layerRefinement: threaded, except the layer splitter inside it
//    (refineBoundaryLayers::refineLayers), which is the one part whose
//    result varies from run to run when threaded (propeller, three runs of
//    each combination, 2026-11-20). The other two original-cfMesh steps in
//    it, untangleBoundaryLayer and optimizeLowQualityFaces, give the same
//    mesh every run and are threaded.
//  The environment variable CFMESH_THREADED_STAGES replaces this choice:
//  a comma-separated list of stages to run threaded, "all", or "none".
struct singleThreadedScope
{
    bool serial_;
    int nThreads_;

    static bool leftThreaded(const char* stage)
    {
        if( !stage )
            return false;
        const std::string name(stage);
        const char* e = std::getenv("CFMESH_THREADED_STAGES");
        if( !e || !*e )
            return
                name == "patchAssignment"
             || name == "surfaceProjection"
             || name == "edgeExtraction"
             || name == "layerRefinement"
             || name == "untangleBoundaryLayer"
             || name == "optimizeLowQualityFaces";
        const std::string list(e);
        if( list == "all" )
            return true;
        if( list == "none" )
            return false;
        std::size_t pos = 0;
        while( pos <= list.size() )
        {
            const std::size_t end = list.find(',', pos);
            const std::string item =
                list.substr(pos, end == std::string::npos ? std::string::npos : end - pos);
            if( item == name )
                return true;
            if( end == std::string::npos )
                break;
            pos = end + 1;
        }
        return false;
    }

    //- how many layerRefinement scopes are open (the three steps within
    //- it are held on one thread only there, not where other stages call
    //- the same functions)
    static int& insideLayerRefinement()
    {
        static int n = 0;
        return n;
    }

    bool stage_;

    explicit singleThreadedScope(const char* stage)
    :
        serial_(false),
        nThreads_(1),
        stage_(false)
    {
        const std::string name(stage ? stage : "");
        const bool step =
            name == "refineLayers"
         || name == "untangleBoundaryLayer"
         || name == "optimizeLowQualityFaces";

        if( step && insideLayerRefinement() == 0 )
            return;

        if( name == "layerRefinement" )
        {
            stage_ = true;
            ++insideLayerRefinement();
        }

        serial_ = !leftThreaded(stage);
        # ifdef USE_OMP
        nThreads_ = omp_get_max_threads();
        if( serial_ )
            omp_set_num_threads(1);
        # endif
    }

    ~singleThreadedScope()
    {
        if( stage_ )
            --insideLayerRefinement();

        # ifdef USE_OMP
        if( serial_ )
            omp_set_num_threads(nThreads_);
        # endif
    }

    singleThreadedScope(const singleThreadedScope&) = delete;
    singleThreadedScope& operator=(const singleThreadedScope&) = delete;
};

} // End namespace Foam

#endif
