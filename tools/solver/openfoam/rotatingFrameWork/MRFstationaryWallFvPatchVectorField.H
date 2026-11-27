/*---------------------------------------------------------------------------*\
    MRFstationaryWall: a wall that stands still inside a rotating frame (MRF)
    with exactly no flow through it.

    A stationary wall in an MRF zone must be a surface of revolution; the
    facets of a mesh are not one exactly, and with velocity zero the solver
    sees a small flow through every face that is not (3 % of the mass flow
    through the Rotor37 shroud on a coarse mesh). This condition gives each
    face the part of the frame velocity normal to it: no relative flow through
    the face, no velocity along it.

        shroud { type MRFstationaryWall; libs ("librotatingFrameWork.so"); }
\*---------------------------------------------------------------------------*/
#ifndef MRFstationaryWallFvPatchVectorField_H
#define MRFstationaryWallFvPatchVectorField_H

#include "ofCompat.H"
#include "MRFnoSlipFvPatchVectorField.H"

namespace Foam
{

class MRFstationaryWallFvPatchVectorField
:
    public MRFnoSlipFvPatchVectorField
{
public:

    TypeName("MRFstationaryWall");

    MRFstationaryWallFvPatchVectorField
    (
        const fvPatch& p,
        const DimensionedField<vector, internalFieldMesh>& iF,
        const dictionary& dict
    )
    :
        MRFnoSlipFvPatchVectorField(p, iF, dict)
    {}

    MRFstationaryWallFvPatchVectorField
    (
        const MRFstationaryWallFvPatchVectorField& pvf,
        const fvPatch& p,
        const DimensionedField<vector, internalFieldMesh>& iF,
        const fieldMapper& mapper
    )
    :
        MRFnoSlipFvPatchVectorField(pvf, p, iF, mapper)
    {}

    MRFstationaryWallFvPatchVectorField
    (
        const MRFstationaryWallFvPatchVectorField& pvf,
        const DimensionedField<vector, internalFieldMesh>& iF
    )
    :
        MRFnoSlipFvPatchVectorField(pvf, iF)
    {}

    virtual tmp<fvPatchVectorField> clone
    (
        const DimensionedField<vector, internalFieldMesh>& iF
    ) const
    {
        return tmp<fvPatchVectorField>
        (
            new MRFstationaryWallFvPatchVectorField(*this, iF)
        );
    }

    virtual void updateCoeffs();
};

}

#endif
