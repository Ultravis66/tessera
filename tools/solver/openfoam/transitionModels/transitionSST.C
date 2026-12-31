/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Derived from OpenFOAM's kOmegaSSTLM,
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

#include "transitionSST.H"
#include "ofCompat.H"
#include "fvModels.H"
#include "fvConstraints.H"
#include "fvmSup.H"
#if OF_VERSION >= 14
    #include "MRFZones.H"
#else
    #include "IOMRFZoneList.H"
#endif

namespace Foam
{
namespace RASModels
{

template<class BasicMomentumTransportModel>
tmp<volVectorField>
transitionSST<BasicMomentumTransportModel>::relativeU() const
{
    tmp<volVectorField> tUr(volVectorField::New("URelative", this->U_));

    // The zones the solver has made, under the name they are registered with:
    // MRFZones::New looks for its type name, does not find them and makes (and
    // keeps) another set at every call
#if OF_VERSION >= 14
    typedef MRFZones zonesType;
#else
    typedef IOMRFZoneList zonesType;
#endif
    if (this->mesh_.template foundObject<zonesType>("MRFProperties"))
    {
        this->mesh_.template lookupObject<zonesType>("MRFProperties")
            .makeRelative(tUr.ref());
    }

    return tUr;
}


template<class BasicMomentumTransportModel>
tmp<fvScalarMatrix>
transitionSST<BasicMomentumTransportModel>::kSource() const
{
    if (kFreeStream_.value() <= 0 || omegaFreeStream_.value() <= 0)
    {
        return kOmegaSSTLM<BasicMomentumTransportModel>::kSource();
    }

    // The factor is the one the model puts on the decay (its epsilonByk)
    return fvm::Su
    (
        volScalarField::Internal
        (
            this->alpha_()*this->rho_()
           *min(max(this->gammaIntEff_, scalar(0.1)), scalar(1))
           *this->betaStar_*kFreeStream_*omegaFreeStream_
        ),
        this->k_
    );
}


template<class BasicMomentumTransportModel>
tmp<fvScalarMatrix>
transitionSST<BasicMomentumTransportModel>::omegaSource() const
{
    if (kFreeStream_.value() <= 0 || omegaFreeStream_.value() <= 0)
    {
        return kOmegaSSTLM<BasicMomentumTransportModel>::omegaSource();
    }

    // beta2: the free stream's value of the SST blend
    return fvm::Su
    (
        volScalarField::Internal
        (
            this->alpha_()*this->rho_()
           *volScalarField::Internal::New
            (
                "omegaFreeStreamSource",
                this->mesh_,
                this->beta2_*sqr(omegaFreeStream_)
            )
        ),
        this->omega_
    );
}


template<class BasicMomentumTransportModel>
tmp<volScalarField::Internal>
transitionSST<BasicMomentumTransportModel>::Fthetat
(
    const volScalarField::Internal& Us,
    const volScalarField::Internal& Omega,
    const volScalarField::Internal& nu
) const
{
    const volScalarField::Internal& omega = this->omega_();
    const volScalarField::Internal& y = this->y()();

    const volScalarField::Internal yBydelta
    (
        sqr(Us)
       /max(375*Omega*nu*this->ReThetat_(), sqr(this->deltaU_))
    );
    const volScalarField::Internal ReOmega(sqr(y)*omega/nu);
    const volScalarField::Internal Fwake(exp(-sqr(ReOmega/1e5)));

    return volScalarField::Internal::New
    (
        this->groupName("Fthetat"),
        min
        (
            max
            (
                Fwake*exp(-pow4(yBydelta)),
                (1 - sqr((this->gammaInt_() - 1.0/this->ce2_)/(1 - 1.0/this->ce2_)))
            ),
            scalar(1)
        )
    );
}


template<class BasicMomentumTransportModel>
void transitionSST<BasicMomentumTransportModel>::correctReThetatGammaInt()
{
    // Local references
    const alphaField& alpha = this->alpha_;
    const rhoField& rho = this->rho_;
    const surfaceScalarField& alphaRhoPhi = this->alphaRhoPhi_;
    const volVectorField& U = this->U_;
    const volScalarField& k = this->k_;
    const volScalarField& omega = this->omega_;
    const tmp<volScalarField> tnu = this->nu();
    const volScalarField::Internal& nu = tnu()();
    const volScalarField::Internal& y = this->y()();
    const Foam::fvModels& fvModels(Foam::fvModels::New(this->mesh_));
    const Foam::fvConstraints& fvConstraints
    (
        Foam::fvConstraints::New(this->mesh_)
    );

    // Fields derived from the velocity gradient
    tmp<volTensorField> tgradU = fvc::grad(U);
    const volScalarField::Internal Omega(sqrt(2*magSqr(skew(tgradU()()))));
    const volScalarField::Internal S(sqrt(2*magSqr(symm(tgradU()()))));
    // (along a relative streamline: the frame's own gradient is antisymmetric
    // and drops out of the product)
    const tmp<volVectorField> tUr(relativeU());
    const volVectorField::Internal& Ur = tUr()();
    const volScalarField::Internal Us(max(mag(Ur), this->deltaU_));
    const volScalarField::Internal dUsds((Ur & (Ur & tgradU()()))/sqr(Us));
    tgradU.clear();

    const volScalarField::Internal Fthetat(this->Fthetat(Us, Omega, nu));

    {
        const volScalarField::Internal t(500*nu/sqr(Us));
        const volScalarField::Internal Pthetat
        (
            alpha()*rho()*(this->cThetat_/t)*(1 - Fthetat)
        );

        // Transition onset momentum-thickness Reynolds number equation
        tmp<fvScalarMatrix> ReThetatEqn
        (
            fvm::ddt(alpha, rho, this->ReThetat_)
          + fvm::div(alphaRhoPhi, this->ReThetat_)
          - fvm::laplacian(alpha*rho*this->DReThetatEff(), this->ReThetat_)
         ==
            Pthetat*this->ReThetat0(Us, dUsds, nu) - fvm::Sp(Pthetat, this->ReThetat_)
          + fvModels.source(alpha, rho, this->ReThetat_)
        );

        ReThetatEqn.ref().relax();
        fvConstraints.constrain(ReThetatEqn.ref());
        solve(ReThetatEqn);
        fvConstraints.constrain(this->ReThetat_);
        bound(this->ReThetat_, 0);
    }

    const volScalarField::Internal ReThetac(this->ReThetac());
    const volScalarField::Internal Rev(sqr(y)*S/nu);
    const volScalarField::Internal RT(k()/(nu*omega()));

    {
        const volScalarField::Internal Pgamma
        (
            alpha()*rho()
           *this->ca1_*this->Flength(nu)*S*sqrt(this->gammaInt_()*this->Fonset(Rev, ReThetac, RT))
        );

        const volScalarField::Internal Fturb(exp(-pow4(0.25*RT)));

        const volScalarField::Internal Egamma
        (
            alpha()*rho()*this->ca2_*Omega*Fturb*this->gammaInt_()
        );

        // Intermittency equation
        tmp<fvScalarMatrix> gammaIntEqn
        (
            fvm::ddt(alpha, rho, this->gammaInt_)
          + fvm::div(alphaRhoPhi, this->gammaInt_)
          - fvm::laplacian(alpha*rho*this->DgammaIntEff(), this->gammaInt_)
        ==
            Pgamma - fvm::Sp(this->ce1_*Pgamma, this->gammaInt_)
          + Egamma - fvm::Sp(this->ce2_*Egamma, this->gammaInt_)
          + fvModels.source(alpha, rho, this->gammaInt_)
        );

        gammaIntEqn.ref().relax();
        fvConstraints.constrain(gammaIntEqn.ref());
        solve(gammaIntEqn);
        fvConstraints.constrain(this->gammaInt_);
        bound(this->gammaInt_, 0);
    }

    const volScalarField::Internal Freattach(exp(-pow4(RT/20.0)));
    const volScalarField::Internal gammaSep
    (
        min(2*max(Rev/(3.235*ReThetac) - 1, scalar(0))*Freattach, scalar(2))
       *Fthetat
    );

    this->gammaIntEff_ = max(this->gammaInt_(), gammaSep);
}


template<class BasicMomentumTransportModel>
transitionSST<BasicMomentumTransportModel>::transitionSST
(
    const alphaField& alpha,
    const rhoField& rho,
    const volVectorField& U,
    const surfaceScalarField& alphaRhoPhi,
    const surfaceScalarField& phi,
    const viscosity& viscosity,
    const word& type
)
:
    kOmegaSSTLM<BasicMomentumTransportModel>
    (
        alpha,
        rho,
        U,
        alphaRhoPhi,
        phi,
        viscosity,
        type
    ),
    kFreeStream_("kFreeStream", sqr(dimVelocity), this->RASDict(), 0),
    omegaFreeStream_("omegaFreeStream", dimless/dimTime, this->RASDict(), 0)
{}


template<class BasicMomentumTransportModel>
bool transitionSST<BasicMomentumTransportModel>::read()
{
    if (kOmegaSSTLM<BasicMomentumTransportModel>::read())
    {
        kFreeStream_.readIfPresent(this->RASDict());
        omegaFreeStream_.readIfPresent(this->RASDict());

        return true;
    }
    else
    {
        return false;
    }
}


template<class BasicMomentumTransportModel>
void transitionSST<BasicMomentumTransportModel>::correct()
{
    if (!this->turbulence_)
    {
        return;
    }

    correctReThetatGammaInt();

    kOmegaSST<BasicMomentumTransportModel>::correct();
}

} // End namespace RASModels
} // End namespace Foam
