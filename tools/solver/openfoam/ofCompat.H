/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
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
    The few names that differ between the OpenFOAM versions these add-ons are
    built for (13 and 14). OF_VERSION is set by Make/options to the version
    of the OpenFOAM being compiled against. build.sh copies this file next
    to the sources of each library.
\*---------------------------------------------------------------------------*/

#ifndef cfMeshSolverOfCompat_H
#define cfMeshSolverOfCompat_H

#ifndef OF_VERSION
    #define OF_VERSION 13
#endif

#if OF_VERSION >= 14
    #include "fvMesh.H"
    namespace Foam
    {
        //- the mesh type of a boundary condition's internal field
        typedef fvMesh internalFieldMesh;
    }
#else
    #include "volMesh.H"
    namespace Foam
    {
        typedef volMesh internalFieldMesh;
    }
#endif

#endif
