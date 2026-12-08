// Conservative density-form residuals share one face-flux provider. Implicit
// corrections change the iteration response, not the target FV balance.
p = rho*R*T;
p.correctBoundaryConditions();

#include "updateDensityMacroFlux.H"

if (macroSolve && solveMass)
{
    fvScalarMatrix rhoEqn
    (
        fvm::ddt(rho)
    );

    if (implicitMacro)
    {
        const surfaceScalarField transportPhi(rhoPhi/fvc::interpolate(rho));
        addImplicitMacroCorrection
        (
            rhoEqn, rho, transportPhi, macroAcousticDiffusivity, true
        );
    }
    solve(rhoEqn == -fvc::div(macroFluxPtr->massFlux()));

    rho.correctBoundaryConditions();

    p = rho*R*T;
    p.correctBoundaryConditions();
}

#include "updateDensityMacroFlux.H"

if (macroSolve && solveMomentum)
{
    fvVectorMatrix UEqn
    (
        fvm::ddt(rho, U)
    );

    if (implicitMacro)
    {
        const surfaceScalarField diffusivity
        (
            fvc::interpolate(mu)+fvc::interpolate(rho)*macroAcousticDiffusivity
        );
        addImplicitMacroCorrection(UEqn, U, rhoPhi, diffusivity, true);
    }
    solve
    (
        UEqn
     == -fvc::div(macroFluxPtr->momentumFlux())
        -fvc::div(sigmaTotal)
        -fvc::div(compactStressCorr)
        + bodyForce
    );

    U.correctBoundaryConditions();
}

#include "updateDensityMacroFlux.H"

if (macroSolve && solveEnergy)
{
    surfaceScalarField stressPhi
    (
        IOobject
        (
            "stressPhi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        (fvc::interpolate(sigmaTotal & U) & mesh.Sf())
      + (compactStressCorr & fvc::interpolate(U))
    );

    surfaceScalarField heatPhi
    (
        IOobject
        (
            "heatPhi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        (fvc::interpolate(qTotal) & mesh.Sf()) + compactHeatCorr
    );

    fvScalarMatrix rhoEEqn
    (
        fvm::ddt(rhoE)
    );

    if (implicitMacro)
    {
        const surfaceScalarField transportPhi(rhoPhi/fvc::interpolate(rho));
        const surfaceScalarField diffusivity
        (
            fvc::interpolate(kappa/(rho*Cv))+macroAcousticDiffusivity
        );
        addImplicitMacroCorrection
        (
            rhoEEqn, rhoE, transportPhi, diffusivity, true
        );
    }
    solve
    (
        rhoEEqn
     == -fvc::div(macroFluxPtr->energyFlux())
        -fvc::div(stressPhi)
        -fvc::div(heatPhi)
        + bodyEnergySource
    );

    rhoE.correctBoundaryConditions();

    T =
        max
        (
            (rhoE/(rho + dimensionedScalar("smallRho", dimDensity, VSMALL))
           - 0.5*magSqr(U))/Cv,
            dimensionedScalar("minMacroTemperature", dimTemperature, VSMALL)
        );

    T.correctBoundaryConditions();
}

mu = gsisTransport.mu(T);
kappa = gsisTransport.kappa(T);

p = rho*R*T;
p.correctBoundaryConditions();

rhoE = rho*Cv*T + 0.5*rho*magSqr(U);
rhoE.correctBoundaryConditions();

phi = fvc::flux(U);

#include "updateDensityMacroFlux.H"
