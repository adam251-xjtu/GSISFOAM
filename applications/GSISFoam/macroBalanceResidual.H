// Check the unrelaxed transient conservation equations as well as iterate change.
#include "updateSyntheticFluxes.H"

macroBalanceResidualValue = 0.0;
massBalanceValue=0;momentumBalanceValue=0;energyBalanceValue=0;
if (macroSolve)
{
    const scalar dt = steadyGSIS
        ? GSISDict.lookupOrDefault<scalar>("steadyResidualTimeScale",1)
        : runTime.deltaTValue();
    const scalar rhoScale = max(gMax(rho.primitiveField()), VSMALL);
    const scalar speedScale = max
    (
        gMax(mag(U.primitiveField())),
        macroResidualVelocityScale>0 ? macroResidualVelocityScale : Foam::sqrt(R.value()*gMax(T.primitiveField()))
    );
    const scalar energyScale = max(gMax(mag(rhoE.primitiveField())), VSMALL);

    surfaceScalarField checkMassFlux(rhoPhi);
    surfaceVectorField checkMomentumFlux
    (
        fvc::interpolate(U)*rhoPhi + fvc::interpolate(p)*mesh.Sf()
    );
    surfaceScalarField checkEnergyFlux
    (
        fvc::interpolate
        (
            rhoE/(rho + dimensionedScalar("rhoSmall", dimDensity, VSMALL))
        )*rhoPhi + fvc::interpolate(p)*phi
    );
    if (densityBasedMacro)
    {
        macroFluxPtr->update(rho, U, T, p, rhoE);
        checkMassFlux = macroFluxPtr->massFlux();
        checkMomentumFlux = macroFluxPtr->momentumFlux();
        checkEnergyFlux = macroFluxPtr->energyFlux();
    }
    kineticSolverPtr->correctMacroConvectiveFluxes
    (
        checkMassFlux, checkMomentumFlux, checkEnergyFlux, sigmaTotal, qTotal
    );
    if (solveMass)
    {
        volScalarField balance(fvc::ddt(rho) + fvc::div(checkMassFlux));
        massBalanceValue=dt*maxMacroBalance(mag(balance.primitiveField()))/rhoScale;
        macroBalanceResidualValue = max
        (
            macroBalanceResidualValue,
            dt*maxMacroBalance(mag(balance.primitiveField()))/rhoScale
        );
    }
    if (solveMomentum)
    {
        volVectorField balance
        (
            fvc::ddt(rho, U) + fvc::div(checkMomentumFlux)
          + fvc::div(sigmaTotal) + fvc::div(compactStressCorr) - bodyForce
        );

        momentumBalanceValue=dt*maxMacroBalance(mag(balance.primitiveField()))/(rhoScale*speedScale);
        macroBalanceResidualValue = max
        (
            macroBalanceResidualValue,
            dt*maxMacroBalance(mag(balance.primitiveField()))/(rhoScale*speedScale)
        );
    }
    if (solveEnergy)
    {
        surfaceScalarField diffusiveEnergyFlux
        (
            (fvc::interpolate((sigmaTotal & U) + qTotal) & mesh.Sf())
          + (compactStressCorr & fvc::interpolate(U))
          + compactHeatCorr
        );
        volScalarField balance
        (
            fvc::ddt(rhoE) + fvc::div(checkEnergyFlux)
          + fvc::div(diffusiveEnergyFlux) - bodyEnergySource
        );
        energyBalanceValue=dt*maxMacroBalance(mag(balance.primitiveField()))/energyScale;
        macroBalanceResidualValue = max
        (
            macroBalanceResidualValue,
            dt*maxMacroBalance(mag(balance.primitiveField()))/energyScale
        );
    }
}

if (macroIter==macroIterationLimit-1) Info<< "Macro balance parts (mass,momentum,energy)=(" << massBalanceValue << ", " << momentumBalanceValue << ", " << energyBalanceValue << ")" << nl;
