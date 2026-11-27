/*---------------------------------------------------------------------------*\
    Subsonic inlet with given total conditions for the density-based solver.

    The stock total-pressure inlets take the size of the velocity from the
    flux phi. In the pressure-based solvers the pressure equation supplies
    that flux; in the density-based solver the flux is itself computed from
    the boundary velocity, so the inlet keeps whatever flux it happened to
    have and does not answer to the flow inside.

    Here the speed comes from the one wave that reaches a subsonic inlet from
    inside (its Riemann invariant, u_n + 2c/(gamma - 1), taken from the cell
    next to the face) together with the total temperature and the direction
    of the flow. Use with totalPressure for p and totalTemperature for T,
    which follow from this velocity by the isentropic relations.

    Usage
        inlet
        {
            type            totalConditionsInletVelocity;
            T0              288.15;         // total temperature [K]
            gamma           1.4;
            inletDirection  uniform (0 0 1); // optional: default, along the inward normal
            value           uniform (0 0 0);
        }
\*---------------------------------------------------------------------------*/

#ifndef totalConditionsInletVelocityFvPatchVectorField_H
#define totalConditionsInletVelocityFvPatchVectorField_H

#include "ofCompat.H"
#include "fixedValueFvPatchFields.H"

namespace Foam
{

class totalConditionsInletVelocityFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
    // Private Data

        //- Total temperature
        scalar T0_;

        //- Ratio of specific heats
        scalar gamma_;

        //- Share of the new value taken each update
        scalar relax_;

        //- Names of the compressibility and temperature fields
        word psiName_;
        word TName_;

        //- Is the direction of the flow given? (else: along the inward normal)
        bool hasDir_;

        //- Direction of the flow, when given
        vectorField inletDir_;


public:

    //- Runtime type information
    TypeName("totalConditionsInletVelocity");


    // Constructors

        //- Construct from patch, internal field and dictionary
        totalConditionsInletVelocityFvPatchVectorField
        (
            const fvPatch&,
            const DimensionedField<vector, internalFieldMesh>&,
            const dictionary&
        );

        //- Construct by mapping onto a new patch
        totalConditionsInletVelocityFvPatchVectorField
        (
            const totalConditionsInletVelocityFvPatchVectorField&,
            const fvPatch&,
            const DimensionedField<vector, internalFieldMesh>&,
            const fieldMapper&
        );

        //- Disallow copy without setting internal field reference
        totalConditionsInletVelocityFvPatchVectorField
        (
            const totalConditionsInletVelocityFvPatchVectorField&
        ) = delete;

        //- Copy constructor setting internal field reference
        totalConditionsInletVelocityFvPatchVectorField
        (
            const totalConditionsInletVelocityFvPatchVectorField&,
            const DimensionedField<vector, internalFieldMesh>&
        );

        //- Construct and return a clone setting internal field reference
        virtual tmp<fvPatchVectorField> clone
        (
            const DimensionedField<vector, internalFieldMesh>& iF
        ) const
        {
            return tmp<fvPatchVectorField>
            (
                new totalConditionsInletVelocityFvPatchVectorField(*this, iF)
            );
        }


    // Member Functions

        //- Map the given fvPatchField onto this fvPatchField
        virtual void map(const fvPatchVectorField&, const fieldMapper&);

        //- Reset the fvPatchField to the given fvPatchField
        virtual void reset(const fvPatchVectorField&);

        //- Update the coefficients associated with the patch field
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};

} // End namespace Foam

#endif
