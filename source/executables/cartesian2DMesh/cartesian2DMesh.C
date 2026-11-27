/*---------------------------------------------------------------------------*\
  cfMesh v2

Application
    cartesian2DMesh

Description
    The two-dimensional mesher of cfMesh: one layer of cells between two
    empty planes. The surface is a ribbon: the 2D outline in the x-y plane,
    extruded along z, without end faces. Reads the same system/meshDict as
    cartesianMesh (cell sizes, refinement, boundary layers).

    This is the generator of the original cfMesh as it is in the library; the
    quality loop, cut cells and the layer methods added for cartesianMesh are
    not part of it.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "cartesian2DMeshGenerator.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
#   include "setRootCase.H"
#   include "createTime.H"

    cartesian2DMeshGenerator cmg(runTime);

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s\n"
        << "ClockTime = " << runTime.elapsedClockTime() << endl;

    cmg.writeMesh();

    Info<< "End\n" << endl;
    return 0;
}

// ************************************************************************* //
