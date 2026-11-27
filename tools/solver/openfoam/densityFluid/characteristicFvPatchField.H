/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's advectiveFvPatchField,
      Copyright (C) The OpenFOAM Foundation
  Modifications Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera. It is a modified version of a file of
    OpenFOAM, which is free software under the same licence.

    This file is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This file is distributed in the hope that it will be useful, but
    WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU
    General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with this file.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
    An open boundary for the density-based solver that lets acoustic waves
    leave and still keeps the prescribed value: on p and on U, with the same
    entries on both (type characteristic;).

    The boundary state of a face is made from the two acoustic invariants
    along its outward normal n, with Z = rho c of the cell next to it:

        R+ = p + Z u.n    leaves the domain (speed u.n + c > 0)
        R- = p - Z u.n    enters it (speed u.n - c < 0)

    R+ is carried out from the cell, discretised as OpenFOAM's advective
    condition does (R+_b = (R+_b,old + alpha R+_cell)/(1 + alpha), alpha =
    (u.n + c) dt/delta). R- is relaxed towards the value R-* that the usual,
    reflecting condition would give it:

        impose pressure        R-* = 2 pInf - R+_b       (p = pInf)
        impose velocity        R-* = R+_b - 2 Z UInf.n   (u.n = UInf.n)
        impose totalPressure   R-* from p0, T0, the flow direction and R+_b
                               (the state totalPressure, totalTemperature and
                               totalConditionsInletVelocity would set)

        R-_b = (R-_b,old + K dt R-*)/(1 + K dt),  K = sigma c (1 - M^2)/L

    (Rudy and Strikwerda 1980, Poinsot and Lele 1992: L the length of the
    domain, sigma about 0.25). Then p_b = (R+_b + R-_b)/2 and u.n_b =
    (R+_b - R-_b)/(2 Z); the velocity's other components are the cell's
    (impose pressure), UInf's (impose velocity) or along the flow direction
    (impose totalPressure). A wave reaching the boundary leaves with the
    outgoing invariant; the incoming one changes only by the relaxation, so
    a wave shorter than 1/K is not reflected. At the steady state R-_b =
    R-*: the state of the reflecting condition, so the converged answer is
    the same as with fixedValue p (or U, or the total conditions) and the
    prescribed value is kept exactly.

    Why not OpenFOAM's waveTransmissive: it sets p alone (U is extrapolated),
    so the boundary state the solver's flux sees is not on the outgoing
    characteristic and a pulse is reflected by about a quarter whatever lInf
    is; its steady state is p = pInf - lInf dp/dn, not pInf, wherever the
    pressure has a gradient normal to the boundary; and it has nothing for
    an inlet.

    Old values are the fields' old-time boundary values (the condition is
    on both p and U, so those are the characteristic state of the last
    step); dt is deltaT, or with localEuler (a steady run) the largest local
    time step of the patch's cells: the faces of thin cells (wall layers,
    whose step is set by their wall-normal size) then relax with the rest of
    the patch instead of hundreds of times slower. Use on p and U of the
    same patch with the same entries; T: zeroGradient at an outlet,
    fixedValue at a velocity inlet, totalTemperature at a total-pressure
    inlet. Supersonic outflow (u.n >= c): p and U from the cell. Flow coming
    back in at an outlet (impose pressure, u.n < 0): p = pInf and the cell's
    velocity (the characteristic form froze a face flowing in at the speed
    of sound or faster: neither invariant moves there).

    sigma in a steady run: 1/K is 1/(sigma (1 - M^2)) times the time a sound
    wave needs to cross L, so with sigma 0.1 the boundary's mean level takes
    about 15 crossings per e-fold: a run started far from the set state
    drifts for tens of thousands of steps (Sajben diffuser, 2026-11-27). For
    a steady run the setup writes sigma 1 at pressure outlets and
    total-pressure inlets and 0.1 at velocity inlets (a time-accurate run:
    0.1 everywhere): one end of a duct must absorb the lowest
    acoustic mode, and a total-pressure inlet absorbs much of it even when
    held tightly (it reflects (1 - M)/(1 + M)), a velocity inlet held
    tightly reflects all of it (docs/design/density_based_solver.md 9.6).

    Usage
        outlet
        {
            type             characteristic;
            impose           pressure;      // pressure | velocity | totalPressure
            pInf             1e5;           // impose pressure
            // UInf          (10 0 0);      // impose velocity
            // p0 1.2e5; T0 300; direction (1 0 0);  // impose totalPressure (direction optional:
                                            //  the inward normal)
            relaxationLength 3;             // L: the size of the domain
            sigma            0.25;          // optional
            gamma            1.4;
            value            uniform 1e5;
        }
\*---------------------------------------------------------------------------*/

#ifndef characteristicFvPatchField_H
#define characteristicFvPatchField_H

#include "ofCompat.H"
#include "fixedValueFvPatchFields.H"

namespace Foam
{

template<class Type>
class characteristicFvPatchField
:
    public fixedValueFvPatchField<Type>
{
public:

    enum class imposeType { pressure, velocity, totalPressure };

private:

    imposeType impose_;
    scalar pInf_;
    vector UInf_;
    scalar p0_, T0_;
    bool hasDir_;
    vector dir_;
    scalar L_;
    scalar sigma_;
    scalar gamma_;
    word pName_, UName_, psiName_, TName_;

    void readImpose(const dictionary& dict);

    //- the boundary state of every face
    void state(scalarField& pb, vectorField& Ub) const;

    static void pick(Field<scalar>& f, const scalarField& pb, const vectorField&)
    {
        f = pb;
    }
    static void pick(Field<vector>& f, const scalarField&, const vectorField& Ub)
    {
        f = Ub;
    }

public:

    TypeName("characteristic");

    characteristicFvPatchField
    (
        const fvPatch&,
        const DimensionedField<Type, internalFieldMesh>&,
        const dictionary&
    );

    characteristicFvPatchField
    (
        const characteristicFvPatchField<Type>&,
        const fvPatch&,
        const DimensionedField<Type, internalFieldMesh>&,
        const fieldMapper&
    );

    characteristicFvPatchField(const characteristicFvPatchField<Type>&) = delete;

    characteristicFvPatchField
    (
        const characteristicFvPatchField<Type>&,
        const DimensionedField<Type, internalFieldMesh>&
    );

    virtual tmp<fvPatchField<Type>> clone
    (
        const DimensionedField<Type, internalFieldMesh>& iF
    ) const
    {
        return tmp<fvPatchField<Type>>
        (
            new characteristicFvPatchField<Type>(*this, iF)
        );
    }

    virtual void updateCoeffs();

    virtual void write(Ostream&) const;
};

} // End namespace Foam

#ifdef NoRepository
    #include "characteristicFvPatchField.C"
#endif

#endif
