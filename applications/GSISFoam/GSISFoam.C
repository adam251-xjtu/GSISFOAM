/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM
   \\    /   O peration     |
    \\  /    A nd           |
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Description
    Density-based General Synthetic Iterative Scheme (GSIS) solver with
    transient and steady drivers for DVM and LBE full-collision transport.

    The DVM path implements GSIS-II constitutive splitting, kinetic macro
    boundaries and conservative feedback. Algorithmic correspondence does not
    by itself establish an asymptotic-preserving discretization.
\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "macro/macroWallLayer.H"

#include "kinetic/gsisDimensions.H"
#include "kinetic/transportModel.H"
#include "kinetic/kineticSolverFactory.H"
#include "macro/macroFluxSchemeFactory.H"
#include "macro/implicitMacroCorrection.H"
#include "macro/densityLuSgsIteration.H"
#include "macro/compactDiffusiveFlux.H"
#include "kinetic/gsisScopedTimer.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Density-based General Synthetic Iterative Scheme solver for rarefied gases"
    );

    #include "postProcess.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    #include "createFields.H"
    #include "createControls.H"

    autoPtr<macroFluxScheme> macroFluxPtr;

    if (densityBasedMacro)
    {
        macroFluxPtr = NewMacroFluxScheme
        (
            macroSolverDict,
            mesh,
            gsisTransport
        );
    }

    autoPtr<kineticSolverBase> kineticSolverPtr
    (
        NewKineticSolver
        (
            kineticSolverDict,
            mesh,
            rho,
            U,
            T,
            rhoE,
            gsisTransport,
            sigmaKinetic,
            qKinetic,
            kineticBoundaryRho,
            kineticBoundaryU,
            kineticBoundaryT,
            kineticBoundaryP,
            momentErrorRho,
            momentErrorMomentum,
            momentErrorEnergy
        )
    );

    // Allocate physical-time history before the first kinetic/macro correction.
    rho.oldTime();
    U.oldTime();
    T.oldTime();
    p.oldTime();
    rhoE.oldTime();

    Info<< "\nStarting GSISFoam loop\n" << endl;
    double kineticSeconds = 0, momentSeconds = 0, macroSeconds = 0, feedbackSeconds = 0;
    double macroBalanceSeconds=0,macroEquationSeconds=0;
    label cumulativeMacroCorrectors=0;

    const scalar initialMass = fvc::domainIntegrate(rho).value();
    while (runTime.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;


        gsisConverged = false;
        bool macroWarmValid=false;
        scalarField warmRho,warmT,warmP,warmE;
        vectorField warmU;
        surfaceScalarField warmMassFlux
        (
            IOobject("warmMassFlux",runTime.timeName(),mesh,
                     IOobject::NO_READ,IOobject::NO_WRITE,false),rhoPhi
        );

        // Outer iterations reconcile kinetic moments with the synthetic equations.
        // The physical time index stays fixed throughout this coupling loop.
        for (label gsisIter = 0; gsisIter < maxOuterIter; ++gsisIter)
        {
            const scalar macroSolveTolerance = macroTolerance;
            volScalarField rhoPrev
            (
                IOobject
                (
                    "rhoPrev",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                rho
            );

            volVectorField UPrev
            (
                IOobject
                (
                    "UPrev",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                U
            );

            volScalarField TPrev
            (
                IOobject
                (
                    "TPrev",
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                T
            );

            {
                // The distribution is authoritative at this kinetic half-step.
                gsisScopedTimer timer(profileTimings, kineticSeconds);
                kineticSolverPtr->advance();
            }
            {
                gsisScopedTimer timer(profileTimings, momentSeconds);
                kineticSolverPtr->extractMoments();
                kineticSolverPtr->updateKineticBoundaryFields();
            }
            p = rho*R*T;
            p.correctBoundaryConditions();
            phi = fvc::flux(U);
            rhoPhi = fvc::interpolate(rho)*phi;

            // Subtract the constitutive part once per new kinetic state.
            #include "constructHoT.H"
            kineticSolverPtr->beginMacroBoundaryUpdate();

            // HoTs and boundary increments refer to the new kinetic half-step.
            // Reuse only the macro initial guess, keeping kinetic wall cells fresh.
            if (macroWarmStart && macroWarmValid)
            {
                forAll(rho,c) if (!macroWallMask[c])
                {
                    rho[c]=warmRho[c];U[c]=warmU[c];T[c]=warmT[c];
                    p[c]=warmP[c];rhoE[c]=warmE[c];
                }
                rho.correctBoundaryConditions();U.correctBoundaryConditions();
                T.correctBoundaryConditions();p.correctBoundaryConditions();
                rhoE.correctBoundaryConditions();rhoPhi=warmMassFlux;
                phi=rhoPhi/fvc::interpolate(rho);
            }

            const bool doMacroSolve =
                macroSolve && omegaProjection > 0
             && kineticSolverPtr->wantsMacroFeedback();
            macroInnerResidualValue = doMacroSolve ? GREAT : 0.0;

            gsisScopedTimer macroTimer(profileTimings, macroSeconds);
            if (luSgsMacroPtr.valid()) luSgsMacroPtr->resetDiagnostics();
            label spentMacroCorrectors=0;
            scalar massBalanceValue=0,momentumBalanceValue=0,energyBalanceValue=0;
            scalar macroChangeResidualValue=0;
            // Only macro fields evolve here; the kinetic HoTs remain frozen.
            for
            (
                label macroIter = 0;
                doMacroSolve && macroIter < macroIterationLimit;
                ++macroIter
            )
            {
                ++cumulativeMacroCorrectors;
                ++spentMacroCorrectors;
                volScalarField rhoMacroPrev
                (
                    IOobject
                    (
                        "rhoMacroPrev",
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    rho
                );

                volVectorField UPrev
                (
                    IOobject
                    (
                        "UMacroPrev",
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    U
                );

                volScalarField TMacroPrev
                (
                    IOobject
                    (
                        "TMacroPrev",
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    T
                );

                bodyEnergySource=(bodyForce & U);
                {
                    gsisScopedTimer equationTimer(profileMacro,macroEquationSeconds);
                    #include "macroEquations.H"
                }

                // An unchecked corrector cannot terminate or accept coupling.
                const bool checkBalance=(macroIter+1)%macroBalanceCheckInterval==0
                    || macroIter==macroIterationLimit-1;
                const bool needMacroReport = (macroIter % macroReportSteps == 0);
                scalar macroBalanceResidualValue=GREAT;

                if (checkBalance || needMacroReport)
                {
                    FixedList<scalar, 7> macroRed(0.0);
                    {
                        const scalarField& rCur = rho.primitiveField();
                        const scalarField& rPre = rhoMacroPrev.primitiveField();
                        const vectorField& uCur = U.primitiveField();
                        const vectorField& uPre = UPrev.primitiveField();
                        const scalarField& tCur = T.primitiveField();
                        const scalarField& tPre = TMacroPrev.primitiveField();
                        forAll(rCur, c)
                        {
                            macroRed[0] = max(macroRed[0], mag(rCur[c] - rPre[c]));
                            macroRed[1] = max(macroRed[1], mag(rCur[c]));
                            macroRed[2] = max(macroRed[2], mag(uCur[c] - uPre[c]));
                            macroRed[3] = max(macroRed[3], mag(uCur[c]));
                            macroRed[4] = max(macroRed[4], tCur[c]);
                            macroRed[5] = max(macroRed[5], mag(tCur[c] - tPre[c]));
                            macroRed[6] = max(macroRed[6], mag(tCur[c]));
                        }
                    }
                    reduce(macroRed, maxOp<scalar>());

                    const scalar rhoMacroResidual =
                        macroRed[0]/(macroRed[1] + VSMALL);

                    const scalar UMacroResidual =
                        macroRed[2]
                       /max
                        (
                            macroRed[3],
                            macroResidualVelocityScale > 0
                          ? macroResidualVelocityScale
                          : Foam::sqrt(R.value()*macroRed[4])
                        );

                    const scalar TMacroResidual =
                        macroRed[5]/(macroRed[6] + VSMALL);

                    macroInnerResidualValue =
                        max
                        (
                            rhoMacroResidual,
                            max(UMacroResidual, TMacroResidual)
                        );
                    macroChangeResidualValue=macroInnerResidualValue;
                }

                if (checkBalance)
                {
                    gsisScopedTimer balanceTimer(profileMacro,macroBalanceSeconds);
                    #include "macroBalanceResidual.H"
                }
                macroInnerResidualValue =
                    max(macroInnerResidualValue, macroBalanceResidualValue);

                macroInnerResidual =
                    dimensionedScalar
                    (
                        "macroInnerResidualValue",
                        dimless,
                        macroInnerResidualValue
                    );

                if
                (
                    needMacroReport
                 || macroInnerResidualValue <= macroSolveTolerance
                 || macroIter == macroIterationLimit - 1
                )
                {
                    Info<< "  Macro corrector " << macroIter + 1
                        << ": change/balance residual = "
                        << macroInnerResidualValue << ", target=" << macroSolveTolerance << nl;
                }

                if (macroInnerResidualValue <= macroSolveTolerance)
                {
                    break;
                }
            }
            if (doMacroSolve && densityBasedMacro && luSgsMacro)
            {
                #include "macro/updateDensityMacroFlux.H"
            }
            if (doMacroSolve && luSgsMacroPtr.valid())
            {
                luSgsMacroPtr->reportDiagnostics();
            }
            macroTimer.stop();
            if (doMacroSolve)
                Info<< "  Final macro conservation residual (mass,momentum,energy)=("
                    << massBalanceValue << ", " << momentumBalanceValue << ", " << energyBalanceValue
                    << "), change=" << macroChangeResidualValue << nl;

            if (macroInnerResidualValue > macroTolerance)
            {
                if (macroRequireConvergence && macroSolve)
                {
                    FatalErrorInFunction
                        << "Macro equations failed to converge after "
                        << macroMaxIter << " correctors: residual="
                        << macroInnerResidualValue << ", tolerance="
                        << macroTolerance << ". Reduce deltaT or increase "
                        << "macroMaxIter. Set macroRequireConvergence false "
                        << "only for diagnostic runs." << exit(FatalError);
                }
                else
                {
                    WarningInFunction
                        << "Macro equations did not reach macroTolerance="
                        << macroTolerance << " after " << macroMaxIter
                        << " correctors; final relative change="
                        << macroInnerResidualValue << nl << endl;
                }
            }

            if (steadyGSIS && doMacroSolve && steadyMassNormalization)
            {
                const scalar massFactor=initialMass/fvc::domainIntegrate(rho).value();
                rho*=massFactor; p*=massFactor; rhoE*=massFactor;
                rho.correctBoundaryConditions();p.correctBoundaryConditions();rhoE.correctBoundaryConditions();
            }
            if (macroWarmStart && doMacroSolve)
            {
                warmRho=rho.primitiveField();warmU=U.primitiveField();
                warmT=T.primitiveField();warmP=p.primitiveField();
                warmE=rhoE.primitiveField();warmMassFlux=rhoPhi;
                macroWarmValid=true;
            }
            {
                gsisScopedTimer timer(profileTimings, feedbackSeconds);
                // Reconcile distribution moments before evaluating outer convergence.
                #include "projectMicroState.H"
                kineticSolverPtr->updateKineticBoundaryFields();
            }
            p = rho*R*T;
            p.correctBoundaryConditions();
            phi = fvc::flux(U);
            rhoPhi = fvc::interpolate(rho)*phi;
            #include "convergenceCheck.H"

            if (gsisConverged)
            {
                Info<< "GSIS converged after " << gsisIter + 1
                    << " coupling iterations." << nl << endl;
                break;
            }
        }

        if (!gsisConverged)
        {
            if (outerRequireConvergence)
            {
                FatalErrorInFunction
                    << "GSIS outer iteration limit reached: macro residual="
                    << macroResidualValue << ", kinetic residual="
                    << kineticResidualValue << exit(FatalError);
            }
            WarningInFunction
                << "GSIS outer iteration limit reached without convergence: "
                << "macro=" << macroResidualValue
                << ", kinetic=" << kineticResidualValue << nl;
        }

        Info<< "GSIS cumulative macro correctors = " << cumulativeMacroCorrectors << nl;

        kineticSolverPtr->write();
        if (profileTimings)
        {
            Info<< "GSIS timing cumulative [s]: kinetic=" << kineticSeconds
                << ", moments=" << momentSeconds << ", macro=" << macroSeconds
                << ", feedback=" << feedbackSeconds << nl;
        }
        if (profileMacro)
            Info<< "Macro profile cumulative [s]: equation=" << macroEquationSeconds
                << ", balance=" << macroBalanceSeconds << nl;
        runTime.write();
        runTime.printExecutionTime(Info);
        if (steadyGSIS) break;
    }

    Info<< "End\n" << endl;

    return 0;
}

// ************************************************************************* //
