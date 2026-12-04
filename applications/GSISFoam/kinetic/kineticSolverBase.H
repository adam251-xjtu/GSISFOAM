#ifndef kineticSolverBase_H
#define kineticSolverBase_H

#include "fvCFD.H"
#include "gsisDimensions.H"
#include "transportModel.H"
#include "dvmBoundaryTools.H"
#include "gsisKineticValueFvPatchFields.H"
#include "gsisCheckKeywords.H"

namespace Foam
{

// Non-owning view of driver fields and the kinetic/macro coupling operations.
// extractMoments() publishes the kinetic state; projectFromMacro() changes it.
class kineticSolverBase
{
protected:
    const fvMesh& mesh_;
    volScalarField& rho_;
    volVectorField& U_;
    volScalarField& T_;
    volScalarField& rhoE_;
    const gsisTransportModel& transport_;
    volSymmTensorField& sigmaKinetic_;
    volVectorField& qKinetic_;
    volScalarField& kineticBoundaryRho_;
    volVectorField& kineticBoundaryU_;
    volScalarField& kineticBoundaryT_;
    volScalarField& kineticBoundaryP_;
    volScalarField& momentErrorRho_;
    volVectorField& momentErrorMomentum_;
    volScalarField& momentErrorEnergy_;
    scalar kineticResidual_;

    void resetMomentErrors()
    {
        momentErrorRho_ =
            dimensionedScalar("zeroRhoError", dimDensity, 0.0);
        momentErrorMomentum_ =
            dimensionedVector("zeroMomentumError", gsisDimensions::dimMomentumDensity, vector::zero);
        momentErrorEnergy_ =
            dimensionedScalar("zeroEnergyError", gsisDimensions::dimEnergyDensity, 0.0);

        momentErrorRho_.correctBoundaryConditions();
        momentErrorMomentum_.correctBoundaryConditions();
        momentErrorEnergy_.correctBoundaryConditions();
    }

public:
    kineticSolverBase
    (
        const fvMesh& mesh,
        volScalarField& rho,
        volVectorField& U,
        volScalarField& T,
        volScalarField& rhoE,
        const gsisTransportModel& transport,
        volSymmTensorField& sigmaKinetic,
        volVectorField& qKinetic,
        volScalarField& kineticBoundaryRho,
        volVectorField& kineticBoundaryU,
        volScalarField& kineticBoundaryT,
        volScalarField& kineticBoundaryP,
        volScalarField& momentErrorRho,
        volVectorField& momentErrorMomentum,
        volScalarField& momentErrorEnergy
    )
    :
        mesh_(mesh),
        rho_(rho),
        U_(U),
        T_(T),
        rhoE_(rhoE),
        transport_(transport),
        sigmaKinetic_(sigmaKinetic),
        qKinetic_(qKinetic),
        kineticBoundaryRho_(kineticBoundaryRho),
        kineticBoundaryU_(kineticBoundaryU),
        kineticBoundaryT_(kineticBoundaryT),
        kineticBoundaryP_(kineticBoundaryP),
        momentErrorRho_(momentErrorRho),
        momentErrorMomentum_(momentErrorMomentum),
        momentErrorEnergy_(momentErrorEnergy),
        kineticResidual_(0)
    {}

    virtual ~kineticSolverBase()
    {}

    virtual word type() const = 0;

    virtual bool providesHighOrderMoments() const
    {
        return false;
    }

    virtual bool wantsMacroFeedback() const
    {
        return true;
    }

    virtual void beginMacroBoundaryUpdate()
    {}

    virtual bool macroBoundaryFlux
    (
        const label patchi, const label facei, dvmBoundaryFlux& flux
    ) const
    {
        return false;
    }

    // The molecular flux is total. Remove stress/heat terms already included
    // separately in the macro equations to avoid counting them twice.
    void correctMacroConvectiveFluxes
    (
        surfaceScalarField& mass, surfaceVectorField& momentum,
        surfaceScalarField& energy, const volSymmTensorField& stress,
        const volVectorField& heat
    ) const
    {
        forAll(mesh_.boundary(), patchi)
        {
            forAll(mass.boundaryField()[patchi], facei)
            {
                dvmBoundaryFlux flux;
                if (!macroBoundaryFlux(patchi, facei, flux)) continue;
                const vector sf = mesh_.Sf().boundaryField()[patchi][facei];
                const vector traction = stress.boundaryField()[patchi][facei] & sf;
                mass.boundaryFieldRef()[patchi][facei] = flux.mass;
                momentum.boundaryFieldRef()[patchi][facei] = flux.momentum-traction;
                energy.boundaryFieldRef()[patchi][facei] = flux.energy
                    -(traction & U_.boundaryField()[patchi][facei])
                    -(heat.boundaryField()[patchi][facei] & sf);
            }
        }
    }

    virtual void advance()
    {
        kineticResidual_ = 0;
    }

    virtual void extractMoments()
    {
        sigmaKinetic_ =
            dimensionedSymmTensor("zeroSigmaKinetic", dimPressure, symmTensor::zero);
        qKinetic_ =
            dimensionedVector("zeroQKinetic", gsisDimensions::dimHeatFlux, vector::zero);

        sigmaKinetic_.correctBoundaryConditions();
        qKinetic_.correctBoundaryConditions();
    }

    virtual void updateKineticBoundaryFields()
    {
        forAll(mesh_.boundary(), patchi)
        {
            kineticBoundaryRho_.boundaryFieldRef()[patchi] =
                rho_.boundaryField()[patchi];
            kineticBoundaryU_.boundaryFieldRef()[patchi] =
                U_.boundaryField()[patchi];
            kineticBoundaryT_.boundaryFieldRef()[patchi] =
                T_.boundaryField()[patchi];
            kineticBoundaryP_.boundaryFieldRef()[patchi] =
                kineticBoundaryRho_.boundaryField()[patchi]
               *transport_.R().value()
               *kineticBoundaryT_.boundaryField()[patchi];
        }
    }

    virtual void projectFromMacro
    (
        const volScalarField& rhoMacro,
        const volVectorField& UMacro,
        const volScalarField& TMacro,
        const scalar omegaProjection
    )
    {
        rho_ = (1.0 - omegaProjection)*rho_ + omegaProjection*rhoMacro;
        U_ = (1.0 - omegaProjection)*U_ + omegaProjection*UMacro;
        T_ = (1.0 - omegaProjection)*T_ + omegaProjection*TMacro;

        rho_.correctBoundaryConditions();
        U_.correctBoundaryConditions();
        T_.correctBoundaryConditions();
        rhoE_ = rho_*transport_.Cv()*T_ + 0.5*rho_*magSqr(U_);
        rhoE_.correctBoundaryConditions();

        resetMomentErrors();
    }

    virtual void write() const = 0;

    scalar kineticResidual() const
    {
        return kineticResidual_;
    }
};

}

#endif
