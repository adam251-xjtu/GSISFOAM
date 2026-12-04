#ifndef kineticSolverFactory_H
#define kineticSolverFactory_H

#include "dvmKineticSolver.H"
#include "lbeKineticSolver.H"

namespace Foam
{

// Canonical, case-sensitive public backend names; no compatibility aliases.
inline autoPtr<kineticSolverBase> NewKineticSolver
(
    const dictionary& kineticDict,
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
{
    const word solverType(kineticDict.lookupOrDefault<word>("type", "DVM"));

    Info<< "Selecting GSIS kinetic backend: " << solverType << nl << endl;

    if (solverType == "DVM")
    {
        return autoPtr<kineticSolverBase>
        (
            new dvmKineticSolver
            (
                mesh, rho, U, T, rhoE, transport, sigmaKinetic, qKinetic,
                kineticBoundaryRho, kineticBoundaryU, kineticBoundaryT,
                kineticBoundaryP,
                momentErrorRho, momentErrorMomentum, momentErrorEnergy
            )
        );
    }
    else if (solverType == "LBE")
    {
        return autoPtr<kineticSolverBase>
        (
            new lbeKineticSolver
            (
                mesh, rho, U, T, rhoE, transport, sigmaKinetic, qKinetic,
                kineticBoundaryRho, kineticBoundaryU, kineticBoundaryT,
                kineticBoundaryP,
                momentErrorRho, momentErrorMomentum, momentErrorEnergy
            )
        );
    }
    FatalErrorInFunction
        << "Unknown kineticSolver.type " << solverType << nl
        << "Valid choices are DVM and LBE."
        << exit(FatalError);

    return autoPtr<kineticSolverBase>();
}

}

#endif
