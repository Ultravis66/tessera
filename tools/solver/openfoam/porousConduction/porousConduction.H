/*---------------------------------------------------------------------------*\
  Tessera: add-on library for OpenFOAM
  Copyright (C) 2026 Mitchell Stolk
  SPDX-License-Identifier: GPL-3.0-or-later
-------------------------------------------------------------------------------
License
    This file is part of Tessera.

    Tessera is free software; you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by the
    Free Software Foundation; either version 3 of the License, or (at your
    option) any later version.

    Tessera is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with Tessera.  If not, see <http://www.gnu.org/licenses/>.
\*---------------------------------------------------------------------------*/

/*---------------------------------------------------------------------------*\
Class
    Foam::laminarThermophysicalTransportModels::porousFourier
    Foam::turbulenceThermophysicalTransportModels::porousEddyDiffusivity

Description
    OpenFOAM's unityLewisFourier and unityLewisEddyDiffusivity, the models it
    takes where none is named, with the heat conducted by the solid of porous
    zones on top (see solidMatrix.H).
\*---------------------------------------------------------------------------*/

#ifndef porousConduction_H
#define porousConduction_H

#include "solidMatrix.H"
#include "unityLewisFourier.H"
#include "unityLewisEddyDiffusivity.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#define porousConductionMembers                                                \
                                                                               \
        /*- Conductivity at a patch [W/m/K]: what a wall couple sees */        \
        virtual tmp<scalarField> kappaEff(const label patchi) const            \
        {                                                                      \
            return Base::kappaEff(patchi) + matrix_.kappa(patchi);             \
        }                                                                      \
                                                                               \
        /*- And of the cells: the fluid's own (the solid's differs by face) */ \
        virtual tmp<volScalarField> kappaEff() const                           \
        {                                                                      \
            return Base::kappaEff();                                           \
        }                                                                      \
                                                                               \
        /*- The heat flux [W/m^2] */                                           \
        virtual tmp<surfaceScalarField> q() const                              \
        {                                                                      \
            return Base::q()                                                   \
              + matrix_.q(Base::kappaEff(), this->thermo().T());               \
        }                                                                      \
                                                                               \
        /*- And at a patch [W/m^2] */                                          \
        virtual tmp<scalarField> q(const label patchi) const                   \
        {                                                                      \
            return                                                             \
                Base::q(patchi)                                                \
              - matrix_.kappa(patchi)                                          \
               *this->thermo().T().boundaryField()[patchi].snGrad();           \
        }                                                                      \
                                                                               \
        /*- The source term for the energy equation */                         \
        virtual tmp<fvScalarMatrix> divq(volScalarField& he) const             \
        {                                                                      \
            return                                                             \
                Base::divq(he)                                                 \
              + matrix_.divq                                                   \
                (                                                              \
                    Base::kappaEff(), this->thermo().T(),                      \
                    this->thermo().Cpv(), he                                   \
                );                                                             \
        }


namespace Foam
{
namespace laminarThermophysicalTransportModels
{

template<class BasicThermophysicalTransportModel>
class porousFourier
:
    public unityLewisFourier<BasicThermophysicalTransportModel>
{
    typedef unityLewisFourier<BasicThermophysicalTransportModel> Base;

    const solidMatrix matrix_;

public:

    typedef typename Base::alphaField alphaField;
    typedef typename Base::momentumTransportModel momentumTransportModel;
    typedef typename Base::thermoModel thermoModel;

    TypeName("porousFourier");

    porousFourier
    (
        const momentumTransportModel& momentumTransport,
        const thermoModel& thermo
    )
    :
        Base(typeName, momentumTransport, thermo),
        matrix_(momentumTransport.mesh(), *this)
    {}

    virtual ~porousFourier()
    {}

    porousConductionMembers
};

} // End namespace laminarThermophysicalTransportModels


namespace turbulenceThermophysicalTransportModels
{

template<class TurbulenceThermophysicalTransportModel>
class porousEddyDiffusivity
:
    public unityLewisEddyDiffusivity<TurbulenceThermophysicalTransportModel>
{
    typedef unityLewisEddyDiffusivity<TurbulenceThermophysicalTransportModel>
        Base;

    const solidMatrix matrix_;

public:

    typedef typename Base::alphaField alphaField;
    typedef typename Base::momentumTransportModel momentumTransportModel;
    typedef typename Base::thermoModel thermoModel;

    TypeName("porousEddyDiffusivity");

    porousEddyDiffusivity
    (
        const momentumTransportModel& momentumTransport,
        const thermoModel& thermo
    )
    :
        Base(typeName, momentumTransport, thermo, true),
        matrix_(momentumTransport.mesh(), *this)
    {}

    virtual ~porousEddyDiffusivity()
    {}

    porousConductionMembers
};

} // End namespace turbulenceThermophysicalTransportModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
