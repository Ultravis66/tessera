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
    The open boundary of characteristicFvPatchField.H.
\*---------------------------------------------------------------------------*/

#include "characteristicFvPatchField.H"
#include "fieldMapper.H"
#include "volFields.H"
#include "localEulerDdtScheme.H"

// * * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * //

template<class Type>
void Foam::characteristicFvPatchField<Type>::readImpose(const dictionary& dict)
{
    const word w(dict.lookup<word>("impose"));
    if (w == "pressure")
    {
        impose_ = imposeType::pressure;
        pInf_ = dict.lookup<scalar>("pInf");
    }
    else if (w == "velocity")
    {
        impose_ = imposeType::velocity;
        UInf_ = dict.lookup<vector>("UInf");
    }
    else if (w == "totalPressure")
    {
        impose_ = imposeType::totalPressure;
        p0_ = dict.lookup<scalar>("p0");
        T0_ = dict.lookup<scalar>("T0");
        hasDir_ = dict.found("direction");
        if (hasDir_)
        {
            dir_ = dict.lookup<vector>("direction");
            dir_ /= max(mag(dir_), vSmall);
        }
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "impose " << w << ": pressure, velocity or totalPressure"
            << exit(FatalIOError);
    }
    if (L_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "relaxationLength must be above 0" << exit(FatalIOError);
    }
}


template<class Type>
void Foam::characteristicFvPatchField<Type>::state
(
    scalarField& pb,
    vectorField& Ub
) const
{
    const fvPatch& pp = this->patch();
    const fvMesh& mesh = pp.boundaryMesh().mesh();
    const label patchi = pp.index();

    const volScalarField& p = this->db().template lookupObject<volScalarField>(pName_);
    const volVectorField& U = this->db().template lookupObject<volVectorField>(UName_);
    const volScalarField& psi =
        this->db().template lookupObject<volScalarField>(psiName_);

    const scalarField pc(p.boundaryField()[patchi].patchInternalField());
    const vectorField Uc(U.boundaryField()[patchi].patchInternalField());
    const scalarField psic(psi.boundaryField()[patchi].patchInternalField());
    // (the state of the last step: the condition is on p and U, so these are
    // its own values)
    const scalarField& pbo = p.oldTime().boundaryField()[patchi];
    const vectorField& Ubo = U.oldTime().boundaryField()[patchi];
    const vectorField n(pp.nf());
    const scalarField& delta = pp.deltaCoeffs();

    scalarField dt(pp.size(), this->db().time().deltaTValue());
    if (fv::localEulerDdt::enabled(mesh))
    {
        dt = 1.0
           /fv::localEulerDdt::localRDeltaT(mesh).boundaryField()[patchi]
           .patchInternalField();
        // a steady run's local pseudo-time steps: the patch's largest, so
        // that faces of thin cells (wall layers, where the step is set by
        // the wall-normal size) relax as fast as the rest of the patch; the
        // steady state does not depend on the step
        dt = gMax(dt);
    }

    scalarField Tc;
    if (impose_ == imposeType::totalPressure)
    {
        Tc = this->db().template lookupObject<volScalarField>(TName_)
            .boundaryField()[patchi].patchInternalField();
    }

    pb.setSize(pp.size());
    Ub.setSize(pp.size());
    const scalar g = gamma_;

    forAll(pb, k)
    {
        const scalar cc = sqrt(g/max(psic[k], vSmall));
        const scalar rhoc = psic[k]*pc[k];
        const scalar Z = rhoc*cc;
        const scalar unc = Uc[k] & n[k];

        if (impose_ == imposeType::pressure && unc < 0)
        {
            // flow coming back in at an outlet: the set pressure and the
            // cell's velocity (the characteristic form would freeze a face
            // that flows in at or above the speed of sound: neither
            // invariant then moves)
            pb[k] = pInf_;
            Ub[k] = Uc[k];
            continue;
        }

        if (unc >= cc)
        {
            // supersonic outflow: everything leaves
            pb[k] = pc[k];
            Ub[k] = Uc[k];
            continue;
        }

        const scalar unbo = Ubo[k] & n[k];
        const scalar alpha = max(unc + cc, scalar(0))*dt[k]*delta[k];
        const scalar Rp =
            (pbo[k] + Z*unbo + alpha*(pc[k] + Z*unc))/(1 + alpha);
        const scalar Rmo = pbo[k] - Z*unbo;

        // the incoming invariant the reflecting condition would set
        scalar Rms = Rmo;
        vector d(-n[k]);
        if (impose_ == imposeType::pressure)
        {
            Rms = 2*pInf_ - Rp;
        }
        else if (impose_ == imposeType::velocity)
        {
            Rms = Rp - 2*Z*(UInf_ & n[k]);
        }
        else
        {
            // p(u) + Z u = R+ with p(u) = p0 (1 - q^2/(2 cp T0))^(g/(g-1)),
            // q = u/(d.n) the speed along the direction d (u = u.n <= 0)
            if (hasDir_)
            {
                d = dir_;
            }
            const scalar dn = min(d & n[k], -0.05);
            const scalar R = 1/max(psic[k]*Tc[k], vSmall);
            const scalar cp = g*R/(g - 1);
            const scalar qMax = 0.999*sqrt(2*cp*T0_);
            scalar u = min(unc, scalar(0));
            for (label it = 0; it < 30; it++)
            {
                const scalar q = min(u/dn, qMax);
                const scalar f = 1 - sqr(q)/(2*cp*T0_);
                const scalar pu = p0_*pow(f, g/(g - 1));
                const scalar dpdq =
                    -p0_*(g/(g - 1))*pow(f, 1/(g - 1))*q/(cp*T0_);
                const scalar res = pu + Z*u - Rp;
                const scalar du = -res/(dpdq/dn + Z);
                u = min(max(u + du, qMax*dn), scalar(0));
                if (mag(du) < 1e-12*(cc + mag(u)))
                {
                    break;
                }
            }
            const scalar q = min(u/dn, qMax);
            Rms =
                p0_*pow(1 - sqr(q)/(2*cp*T0_), g/(g - 1)) - Z*u;
        }

        const scalar M = min(mag(unc)/cc, scalar(1));
        const scalar Kdt = sigma_*cc*(1 - sqr(M))/L_*dt[k];
        const scalar Rm = (Rmo + Kdt*Rms)/(1 + Kdt);

        pb[k] = 0.5*(Rp + Rm);
        const scalar unb = 0.5*(Rp - Rm)/Z;

        if (impose_ == imposeType::pressure)
        {
            Ub[k] = Uc[k] + (unb - unc)*n[k];
        }
        else if (impose_ == imposeType::velocity)
        {
            Ub[k] = UInf_ + (unb - (UInf_ & n[k]))*n[k];
        }
        else
        {
            const scalar dn = min(d & n[k], -0.05);
            Ub[k] = (min(unb, scalar(0))/dn)*d;
        }
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class Type>
Foam::characteristicFvPatchField<Type>::characteristicFvPatchField
(
    const fvPatch& p,
    const DimensionedField<Type, internalFieldMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchField<Type>(p, iF, dict, false),
    impose_(imposeType::pressure),
    pInf_(0),
    UInf_(Zero),
    p0_(0),
    T0_(0),
    hasDir_(false),
    dir_(Zero),
    L_(dict.lookup<scalar>("relaxationLength")),
    sigma_(dict.lookupOrDefault<scalar>("sigma", 0.25)),
    gamma_(dict.lookupOrDefault<scalar>("gamma", 1.4)),
    pName_(dict.lookupOrDefault<word>("p", "p")),
    UName_(dict.lookupOrDefault<word>("U", "U")),
    psiName_(dict.lookupOrDefault<word>("psi", "psi")),
    TName_(dict.lookupOrDefault<word>("T", "T"))
{
    readImpose(dict);
    fvPatchField<Type>::operator=
    (
        Field<Type>("value", iF.dimensions(), dict, p.size())
    );
}


template<class Type>
Foam::characteristicFvPatchField<Type>::characteristicFvPatchField
(
    const characteristicFvPatchField<Type>& ptf,
    const fvPatch& p,
    const DimensionedField<Type, internalFieldMesh>& iF,
    const fieldMapper& mapper
)
:
    fixedValueFvPatchField<Type>(ptf, p, iF, mapper),
    impose_(ptf.impose_),
    pInf_(ptf.pInf_),
    UInf_(ptf.UInf_),
    p0_(ptf.p0_),
    T0_(ptf.T0_),
    hasDir_(ptf.hasDir_),
    dir_(ptf.dir_),
    L_(ptf.L_),
    sigma_(ptf.sigma_),
    gamma_(ptf.gamma_),
    pName_(ptf.pName_),
    UName_(ptf.UName_),
    psiName_(ptf.psiName_),
    TName_(ptf.TName_)
{}


template<class Type>
Foam::characteristicFvPatchField<Type>::characteristicFvPatchField
(
    const characteristicFvPatchField<Type>& ptf,
    const DimensionedField<Type, internalFieldMesh>& iF
)
:
    fixedValueFvPatchField<Type>(ptf, iF),
    impose_(ptf.impose_),
    pInf_(ptf.pInf_),
    UInf_(ptf.UInf_),
    p0_(ptf.p0_),
    T0_(ptf.T0_),
    hasDir_(ptf.hasDir_),
    dir_(ptf.dir_),
    L_(ptf.L_),
    sigma_(ptf.sigma_),
    gamma_(ptf.gamma_),
    pName_(ptf.pName_),
    UName_(ptf.UName_),
    psiName_(ptf.psiName_),
    TName_(ptf.TName_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

template<class Type>
void Foam::characteristicFvPatchField<Type>::updateCoeffs()
{
    if (this->updated())
    {
        return;
    }

    scalarField pb;
    vectorField Ub;
    state(pb, Ub);
    Field<Type> v(this->size());
    pick(v, pb, Ub);
    this->operator==(v);

    fixedValueFvPatchField<Type>::updateCoeffs();
}


template<class Type>
void Foam::characteristicFvPatchField<Type>::write(Ostream& os) const
{
    fvPatchField<Type>::write(os);
    if (impose_ == imposeType::pressure)
    {
        writeEntry(os, "impose", word("pressure"));
        writeEntry(os, "pInf", pInf_);
    }
    else if (impose_ == imposeType::velocity)
    {
        writeEntry(os, "impose", word("velocity"));
        writeEntry(os, "UInf", UInf_);
    }
    else
    {
        writeEntry(os, "impose", word("totalPressure"));
        writeEntry(os, "p0", p0_);
        writeEntry(os, "T0", T0_);
        if (hasDir_)
        {
            writeEntry(os, "direction", dir_);
        }
    }
    writeEntry(os, "relaxationLength", L_);
    writeEntry(os, "sigma", sigma_);
    writeEntry(os, "gamma", gamma_);
    writeEntryIfDifferent<word>(os, "p", "p", pName_);
    writeEntryIfDifferent<word>(os, "U", "U", UName_);
    writeEntryIfDifferent<word>(os, "psi", "psi", psiName_);
    writeEntryIfDifferent<word>(os, "T", "T", TName_);
    writeEntry(os, "value", *this);
}
