// Check the unrelaxed transient conservation equations as well as iterate change.
#include "updateSyntheticFluxes.H"

macroBalanceResidualValue = 0.0;
massBalanceValue=0;momentumBalanceValue=0;energyBalanceValue=0;
if (macroSolve)
{
    const scalar dt = steadyGSIS
        ? GSISDict.lookupOrDefault<scalar>("steadyResidualTimeScale",1)
        : runTime.deltaTValue();
    const auto localMaxMacroBalance = [&](const scalarField& values)
    {
        scalar result = 0.0;
        if (!macroWallLayers)
        {
            forAll(values, c) result = max(result, values[c]);
        }
        else
        {
            forAll(values, c)
            {
                if (!macroWallMask[c]) result = max(result, values[c]);
            }
        }
        return result;
    };

    FixedList<scalar, 7> balRed(0.0);
    {
        const scalarField& rCur = rho.primitiveField();
        const vectorField& uCur = U.primitiveField();
        const scalarField& tCur = T.primitiveField();
        const scalarField& eCur = rhoE.primitiveField();
        forAll(rCur, c)
        {
            balRed[0] = max(balRed[0], rCur[c]);
            balRed[1] = max(balRed[1], mag(uCur[c]));
            balRed[2] = max(balRed[2], tCur[c]);
            balRed[3] = max(balRed[3], mag(eCur[c]));
        }
    }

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
        balRed[4] = localMaxMacroBalance(mag(balance.primitiveField()));
    }
    if (solveMomentum)
    {
        volVectorField balance
        (
            fvc::ddt(rho, U) + fvc::div(checkMomentumFlux)
          + fvc::div(sigmaTotal) + fvc::div(compactStressCorr) - bodyForce
        );
        balRed[5] = localMaxMacroBalance(mag(balance.primitiveField()));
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
        balRed[6] = localMaxMacroBalance(mag(balance.primitiveField()));
    }

    reduce(balRed, maxOp<scalar>());

    const scalar rhoScale = max(balRed[0], VSMALL);
    const scalar speedScale = max
    (
        balRed[1],
        macroResidualVelocityScale > 0
      ? macroResidualVelocityScale
      : Foam::sqrt(R.value()*balRed[2])
    );
    const scalar energyScale = max(balRed[3], VSMALL);

    if (solveMass)
    {
        massBalanceValue = dt*balRed[4]/rhoScale;
        macroBalanceResidualValue = max(macroBalanceResidualValue, massBalanceValue);
    }
    if (solveMomentum)
    {
        momentumBalanceValue = dt*balRed[5]/(rhoScale*speedScale);
        macroBalanceResidualValue = max(macroBalanceResidualValue, momentumBalanceValue);
    }
    if (solveEnergy)
    {
        energyBalanceValue = dt*balRed[6]/energyScale;
        macroBalanceResidualValue = max(macroBalanceResidualValue, energyBalanceValue);
    }
}

if (macroIter==macroIterationLimit-1) Info<< "Macro balance parts (mass,momentum,energy)=(" << massBalanceValue << ", " << momentumBalanceValue << ", " << energyBalanceValue << ")" << nl;
