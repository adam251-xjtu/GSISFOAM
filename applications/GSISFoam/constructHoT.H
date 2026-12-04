// HoT = kinetic moment - constitutive moment at the current kinetic half-step.
// Freeze only this departure during the subsequent macro inner iterations.
mu = gsisTransport.mu(T);
kappa = gsisTransport.kappa(T);

sigmaNSF = -2.0*mu*dev(symm(fvc::grad(U)));
qNSF = -kappa*fvc::grad(T);

sigmaNSF.correctBoundaryConditions();
qNSF.correctBoundaryConditions();

volSymmTensorField HoTSigmaRaw
(
    IOobject
    (
        "HoTSigmaRaw",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedSymmTensor("zeroHoTSigmaRaw", dimPressure, symmTensor::zero)
);

volVectorField HoTqRaw
(
    IOobject
    (
        "HoTqRaw",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zeroHoTqRaw", gsisDimensions::dimHeatFlux, vector::zero)
);

if (kineticSolverPtr->providesHighOrderMoments())
{
    HoTSigmaRaw = sigmaKinetic - sigmaNSF;
    HoTqRaw = qKinetic - qNSF;
}

HoTSigma = (1.0 - alphaHoT)*HoTSigma + alphaHoT*HoTSigmaRaw;
HoTq = (1.0 - alphaHoT)*HoTq + alphaHoT*HoTqRaw;

HoTSigma.correctBoundaryConditions();
HoTq.correctBoundaryConditions();

sigmaTotal = sigmaNSF + HoTSigma;
qTotal = qNSF + HoTq;

sigmaTotal.correctBoundaryConditions();
qTotal.correctBoundaryConditions();
