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
