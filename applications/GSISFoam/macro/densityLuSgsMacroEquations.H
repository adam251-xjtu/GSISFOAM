#include "updateDensityMacroFlux.H"
if (luSgsMacroPtr->canUseFusedResiduals())
{
    if (steadyGSIS)
    {
        luSgsMacroPtr->solveFused
        (
            rho, U, T, rhoE, mu,
            macroFluxPtr->massFlux(),
            macroFluxPtr->momentumFlux(),
            macroFluxPtr->energyFlux(),
            sigmaTotal, qTotal,
            compactStressCorr, compactHeatCorr,
            bodyForce, bodyEnergySource,
            nullptr, nullptr, nullptr, nullptr,
            solveMass, solveMomentum, solveEnergy
        );
    }
    else
    {
        const volScalarField ddtRho(fvc::ddt(rho));
        const volVectorField ddtRhoU(fvc::ddt(rho, U));
        const volScalarField ddtRhoE(fvc::ddt(rhoE));
        const fvScalarMatrix luTimeMatrix(fvm::ddt(rho));
        const volScalarField luTimeDiag(luTimeMatrix.A());
        luSgsMacroPtr->solveFused
        (
            rho, U, T, rhoE, mu,
            macroFluxPtr->massFlux(),
            macroFluxPtr->momentumFlux(),
            macroFluxPtr->energyFlux(),
            sigmaTotal, qTotal,
            compactStressCorr, compactHeatCorr,
            bodyForce, bodyEnergySource,
            &ddtRho.primitiveField(),
            &ddtRhoU.primitiveField(),
            &ddtRhoE.primitiveField(),
            &luTimeDiag.primitiveField(),
            solveMass, solveMomentum, solveEnergy
        );
    }
}
else
{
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
}
rho.correctBoundaryConditions();
U.correctBoundaryConditions();
T.correctBoundaryConditions();
{
    const scalar Rv = R.value();
    const scalar Cvv = Cv.value();
    const scalarField& rIn = rho.primitiveField();
    const vectorField& uIn = U.primitiveField();
    const scalarField& tIn = T.primitiveField();
    scalarField& pIn = p.primitiveFieldRef();
    scalarField& eIn = rhoE.primitiveFieldRef();
    const label nCells = rIn.size();
    for (label c = 0; c < nCells; ++c)
    {
        pIn[c] = rIn[c]*Rv*tIn[c];
        eIn[c] = rIn[c]*(Cvv*tIn[c] + 0.5*magSqr(uIn[c]));
    }
    forAll(mesh.boundary(), patchi)
    {
        const scalarField& rp = rho.boundaryField()[patchi];
        const vectorField& up = U.boundaryField()[patchi];
        const scalarField& tp = T.boundaryField()[patchi];
        scalarField& pp = p.boundaryFieldRef()[patchi];
        scalarField& ep = rhoE.boundaryFieldRef()[patchi];
        forAll(rp, pf)
        {
            pp[pf] = rp[pf]*Rv*tp[pf];
            ep[pf] = rp[pf]*(Cvv*tp[pf] + 0.5*magSqr(up[pf]));
        }
    }
}
p.correctBoundaryConditions();
rhoE.correctBoundaryConditions();
