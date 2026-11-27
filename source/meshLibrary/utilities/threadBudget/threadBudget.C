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

namespace Foam
{
namespace threadBudget
{

static int requestedThreads = 0;

void record()
{
    # ifdef USE_OMP
    requestedThreads = omp_get_max_threads();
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

} // End namespace threadBudget
} // End namespace Foam
