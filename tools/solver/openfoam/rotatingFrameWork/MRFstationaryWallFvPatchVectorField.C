#include "MRFstationaryWallFvPatchVectorField.H"
#include "volFields.H"
#include "addToRunTimeSelectionTable.H"

void Foam::MRFstationaryWallFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // the frame velocity at the faces ...
    fvPatchField<vector>::operator=(Zero);
    makeAbsolute(*this);

    // ... and of it only the part normal to each face
    const vectorField n(patch().nf());
    vectorField& U = *this;
    forAll(U, i)
    {
        U[i] = (U[i] & n[i])*n[i];
    }

    fixedValueFvPatchVectorField::updateCoeffs();
}

namespace Foam
{
    makePatchTypeField
    (
        fvPatchVectorField,
        MRFstationaryWallFvPatchVectorField
    );
}
