// Small iterate changes alone do not establish conservation. Acceptance also
// requires the checked macro-equation residual and the distribution residual.
volScalarField rhoDelta
(
    IOobject
    (
        "rhoDelta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mag(rho - rhoPrev)
);

volScalarField UDelta
(
    IOobject
    (
        "UDelta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mag(U - UPrev)
);

volScalarField TDelta
(
    IOobject
    (
        "TDelta",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mag(T - TPrev)
);

const scalar rhoResidualValue =
    gMax(rhoDelta.primitiveField())
   /(gMax(mag(rho.primitiveField())) + VSMALL);

const scalar UResidualValue =
    gMax(UDelta.primitiveField())
   /max
    (
        gMax(mag(U.primitiveField())),
        residualVelocityScale>0 ? residualVelocityScale : Foam::sqrt(R.value()*gMax(T.primitiveField()))
    );

const scalar TResidualValue =
    gMax(TDelta.primitiveField())
   /(gMax(mag(T.primitiveField())) + VSMALL);

macroResidualValue =
    max(rhoResidualValue, max(UResidualValue, TResidualValue));

kineticResidualValue = kineticSolverPtr->kineticResidual()/residualDistributionScale;

macroResidual =
    dimensionedScalar("macroResidualValue", dimless, macroResidualValue);

microResidual =
    dimensionedScalar("microResidualValue", dimless, kineticResidualValue);

gsisConverged =
(
    macroResidualValue < tolerance
 && kineticResidualValue < tolerance
 && (
        !macroSolve
     || !macroRequireConvergence
     || macroInnerResidualValue <= macroTolerance
    )
);

if
(
    gsisIter % max(label(1), convergenceCheckSteps) == 0
 || gsisConverged
 || gsisIter == maxOuterIter - 1
)
{
    Info<< "GSIS iter " << gsisIter
        << ": residual(rho,U,T)=("
        << rhoResidualValue << ", "
        << UResidualValue << ", "
        << TResidualValue << "), kinetic="
        << kineticResidualValue << nl << endl;
}
