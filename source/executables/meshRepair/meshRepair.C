/*---------------------------------------------------------------------------*\
Application
    meshRepair

Description
    Runs the cut-cell final repair (cutCellMesher::finalRepair) on an
    existing mesh in constant/polyMesh and writes it back: faces that would
    fail checkMesh are removed by merging cells, moving interior points or
    absorbing wall cells. Settings come from the cutCell dictionary of
    system/meshDict (if present). For testing the repair without re-meshing.
\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "Time.H"
#include "IOdictionary.H"
#include "polyMeshGen.H"
#include "cutCellMesher.H"

#include <limits>

using namespace Foam;

int main(int argc, char *argv[])
{
    argList::noParallel();
#   include "setRootCase.H"
#   include "createTime.H"

    dictionary settings;
    if( isFile(runTime.path()/"system"/"meshDict") )
    {
        IOdictionary meshDict
        (
            IOobject("meshDict", runTime.system(), runTime, IOobject::MUST_READ, IOobject::NO_WRITE)
        );
        if( meshDict.isDict("cutCell") ) settings = meshDict.subDict("cutCell");
    }
    polyMeshGen pmg(runTime);
    pmg.read();
    Info<< "Read " << pmg.cells().size() << " cells" << endl;
    cutCellMesher::finalRepair(pmg, settings);
    const unsigned int prec = IOstream::defaultPrecision();
    IOstream::defaultPrecision(std::numeric_limits<scalar>::max_digits10);
    pmg.write();
    IOstream::defaultPrecision(prec);
    Info<< "Wrote " << pmg.cells().size() << " cells\nEnd" << endl;
    return 0;
}
