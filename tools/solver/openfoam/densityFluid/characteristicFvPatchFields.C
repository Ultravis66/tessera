/*---------------------------------------------------------------------------*\
    type characteristic; for p (scalar) and U (vector): see
    characteristicFvPatchField.H.
\*---------------------------------------------------------------------------*/

#include "characteristicFvPatchField.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{
    typedef characteristicFvPatchField<scalar> characteristicFvPatchScalarField;
    typedef characteristicFvPatchField<vector> characteristicFvPatchVectorField;

    makeTemplatePatchTypeField(scalar, characteristic);
    makeTemplatePatchTypeField(vector, characteristic);
}
