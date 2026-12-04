#ifndef macroFluxScheme_H
#define macroFluxScheme_H

#include "fvCFD.H"
#include "transportModel.H"

namespace Foam
{

class macroFluxScheme
{
protected:
    const fvMesh& mesh_;
    const gsisTransportModel& transport_;

    surfaceScalarField massFlux_;
    surfaceVectorField momentumFlux_;
    surfaceScalarField energyFlux_;

public:
    macroFluxScheme
    (
        const word& name,
        const fvMesh& mesh,
        const gsisTransportModel& transport
    )
    :
        mesh_(mesh),
        transport_(transport),
        massFlux_
        (
            IOobject
            (
                name + "MassFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar
            (
                "zeroMassFlux",
                dimensionSet(1, 0, -1, 0, 0, 0, 0),
                0.0
            )
        ),
        momentumFlux_
        (
            IOobject
            (
                name + "MomentumFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector
            (
                "zeroMomentumFlux",
                dimensionSet(1, 1, -2, 0, 0, 0, 0),
                vector::zero
            )
        ),
        energyFlux_
        (
            IOobject
            (
                name + "EnergyFlux",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar
            (
                "zeroEnergyFlux",
                dimensionSet(1, 2, -3, 0, 0, 0, 0),
                0.0
            )
        )
    {
        massFlux_.setOriented();
        momentumFlux_.setOriented();
        energyFlux_.setOriented();
    }

    virtual ~macroFluxScheme() = default;

    virtual void update
    (
        const volScalarField& rho,
        const volVectorField& U,
        const volScalarField& T,
        const volScalarField& p,
        const volScalarField& rhoE
    ) = 0;

    const surfaceScalarField& massFlux() const
    {
        return massFlux_;
    }

    surfaceScalarField& massFlux()
    {
        return massFlux_;
    }

    const surfaceVectorField& momentumFlux() const
    {
        return momentumFlux_;
    }

    surfaceVectorField& momentumFlux()
    {
        return momentumFlux_;
    }

    const surfaceScalarField& energyFlux() const
    {
        return energyFlux_;
    }

    surfaceScalarField& energyFlux()
    {
        return energyFlux_;
    }
};

}

#endif
