#include "rotatingFrameWork.H"
#include "fvMatrices.H"
#include "fvc.H"
#include "basicThermo.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
namespace fv
{
    defineTypeNameAndDebug(rotatingFrameWork, 0);
    addToRunTimeSelectionTable(fvModel, rotatingFrameWork, dictionary);
}
}

void Foam::fv::rotatingFrameWork::readCoeffs(const dictionary& dict)
{
    origin_ = dict.lookup<vector>("origin");
    vector axis(dict.lookup<vector>("axis"));
    axis /= mag(axis);
    Omega_ = dict.lookup<scalar>("omega")*axis;
    pName_ = dict.lookupOrDefault<word>("p", "p");
}

Foam::fv::rotatingFrameWork::rotatingFrameWork
(
    const word& name,
    const word& modelType,
    const fvMesh& mesh,
    const dictionary& dict
)
:
    fvModel(name, modelType, mesh, dict),
    origin_(Zero),
    Omega_(Zero),
    pName_("p")
{
    readCoeffs(coeffs(dict));
}

Foam::wordList Foam::fv::rotatingFrameWork::addSupFields() const
{
    const basicThermo& thermo =
        mesh().lookupObject<basicThermo>(physicalProperties::typeName);
    return wordList(1, thermo.he().name());
}

void Foam::fv::rotatingFrameWork::addSup
(
    const volScalarField& rho,
    const volScalarField& he,
    fvMatrix<scalar>& eqn
) const
{
    const volScalarField& p = mesh().lookupObject<volScalarField>(pName_);
    const volVectorField gradP(fvc::grad(p));
    const vectorField& C = mesh().C();
    const scalarField& V = mesh().V();
    scalarField& source = eqn.source();
    // the matrix source holds minus the right-hand side: S = -(Omega x r).grad(p)
    forAll(source, celli)
    {
        source[celli] += ((Omega_ ^ (C[celli] - origin_)) & gradP[celli])*V[celli];
    }
}

bool Foam::fv::rotatingFrameWork::movePoints() { return true; }
void Foam::fv::rotatingFrameWork::topoChange(const polyTopoChangeMap&) {}
void Foam::fv::rotatingFrameWork::mapMesh(const polyMeshMap&) {}
void Foam::fv::rotatingFrameWork::distribute(const polyDistributionMap&) {}

bool Foam::fv::rotatingFrameWork::read(const dictionary& dict)
{
    if (fvModel::read(dict))
    {
        readCoeffs(coeffs(dict));
        return true;
    }
    return false;
}
