// Build all five conservative residual components from the same corrected
// face fluxes before applying the coupled LU-SGS increment.
p=rho*R*T;
p.correctBoundaryConditions();
#include "updateDensityMacroFlux.H"
const volScalarField luMassResidual
(
    -fvc::ddt(rho)-fvc::div(macroFluxPtr->massFlux())
);
const volVectorField luMomentumResidual
(
    -fvc::ddt(rho,U)-fvc::div(macroFluxPtr->momentumFlux())
    -fvc::div(sigmaTotal)-fvc::div(compactStressCorr)+bodyForce
);
const surfaceScalarField luDiffusiveEnergyFlux
(
    (fvc::interpolate((sigmaTotal & U)+qTotal) & mesh.Sf())
  + (compactStressCorr & fvc::interpolate(U))
  + compactHeatCorr
);
const volScalarField luEnergyResidual
(
    -fvc::ddt(rhoE)-fvc::div(macroFluxPtr->energyFlux())
    -fvc::div(luDiffusiveEnergyFlux)+bodyEnergySource
);
volScalarField luTimeDiagonal
(
    IOobject("luTimeDiagonal",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE,false),
    mesh,dimensionedScalar("zeroTimeDiagonal",dimless/dimTime,0)
);
if (!steadyGSIS)
{
    const fvScalarMatrix luTimeMatrix(fvm::ddt(rho));
    luTimeDiagonal=luTimeMatrix.A();
}
luSgsMacroPtr->solve
(
    rho,U,T,rhoE,luMassResidual,luMomentumResidual,luEnergyResidual,luTimeDiagonal,
    solveMass,solveMomentum,solveEnergy
);
rho.correctBoundaryConditions();U.correctBoundaryConditions();T.correctBoundaryConditions();
p=rho*R*T;p.correctBoundaryConditions();
rhoE=rho*Cv*T+0.5*rho*magSqr(U);rhoE.correctBoundaryConditions();
mu=gsisTransport.mu(T);kappa=gsisTransport.kappa(T);
phi=fvc::flux(U);
#include "updateDensityMacroFlux.H"
