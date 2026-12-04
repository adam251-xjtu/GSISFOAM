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
    if (ffdMacro)
    {
        fvScalarMatrix equation(rhoEqn == -fvc::div(macroFluxPtr->massFlux()));
        const volScalarField weight
        (
            IOobject("ffdUnitWeight",runTime.timeName(),mesh,
                     IOobject::NO_READ,IOobject::NO_WRITE,false),mesh,
            dimensionedScalar("one",dimless,1)
        );
        ffdMacroPtr->solve(equation,rho,U,weight,macroAcousticDiffusivity);
    }
    else
    {
        solve(rhoEqn == -fvc::div(macroFluxPtr->massFlux()));
    }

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
    if (ffdMacro)
    {
        fvVectorMatrix equation
        (
            UEqn == -fvc::div(macroFluxPtr->momentumFlux())
                   -fvc::div(sigmaTotal)+bodyForce
        );
        const surfaceScalarField diffusivity
        (
            fvc::interpolate(mu)+fvc::interpolate(rho)*macroAcousticDiffusivity
        );
        ffdMacroPtr->solve(equation,U,U,rho,diffusivity);
    }
    else
    {
        solve
        (
            UEqn
         == -fvc::div(macroFluxPtr->momentumFlux())
            -fvc::div(sigmaTotal)
            + bodyForce
        );
    }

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
        fvc::interpolate(sigmaTotal & U) & mesh.Sf()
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
        fvc::interpolate(qTotal) & mesh.Sf()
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
    if (ffdMacro)
    {
        fvScalarMatrix equation
        (
            rhoEEqn == -fvc::div(macroFluxPtr->energyFlux())
                      -fvc::div(stressPhi)-fvc::div(heatPhi)+bodyEnergySource
        );
        const volScalarField weight
        (
            IOobject("ffdUnitWeight",runTime.timeName(),mesh,
                     IOobject::NO_READ,IOobject::NO_WRITE,false),mesh,
            dimensionedScalar("one",dimless,1)
        );
        const surfaceScalarField diffusivity
        (
            fvc::interpolate(kappa/(rho*Cv))+macroAcousticDiffusivity
        );
        ffdMacroPtr->solve(equation,rhoE,U,weight,diffusivity);
    }
    else
    {
        solve
        (
            rhoEEqn
         == -fvc::div(macroFluxPtr->energyFlux())
            -fvc::div(stressPhi)
            -fvc::div(heatPhi)
            + bodyEnergySource
        );
    }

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
