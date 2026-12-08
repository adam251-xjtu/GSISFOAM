// The driver owns these fields. Kinetic and macro objects retain references,
// so field names and dimensions are part of their shared numerical contract.
Info<< "Reading GSISProperties\n" << endl;

IOdictionary gsisProperties
(
    IOobject
    (
        "GSISProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

Info<< "Creating GSIS gas transport model\n" << endl;
gsisTransportModel gsisTransport(gsisProperties.subDict("gasModel"));

const dimensionedScalar& R = gsisTransport.R();
const dimensionedScalar& Cv = gsisTransport.Cv();

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field T\n" << endl;
volScalarField T
(
    IOobject
    (
        "T",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field p\n" << endl;
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Creating density field rho=p/(R*T)\n" << endl;
IOobject rhoHeader
(
    "rho",runTime.timeName(),mesh,IOobject::READ_IF_PRESENT,IOobject::NO_WRITE,false
);
const bool suppliedRho=rhoHeader.typeHeaderOk<volScalarField>(true);
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    p/(R*T)
);

volScalarField kineticBoundaryRho
(
    IOobject
    (
        "kineticBoundaryRho",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroKineticBoundaryRho", dimDensity, 0.0)
);

volVectorField kineticBoundaryU
(
    IOobject
    (
        "kineticBoundaryU",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zeroKineticBoundaryU", dimVelocity, vector::zero)
);

volScalarField kineticBoundaryT
(
    IOobject
    (
        "kineticBoundaryT",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroKineticBoundaryT", dimTemperature, 0.0)
);

volScalarField kineticBoundaryP
(
    IOobject
    (
        "kineticBoundaryP",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroKineticBoundaryP", dimPressure, 0.0)
);

kineticBoundaryRho = rho;
kineticBoundaryU = U;
kineticBoundaryT = T;
kineticBoundaryP = p;

// Algebraic p/(R*T) creation can copy p's patch metadata into rho. Its
// kinetic source must be density, including when no 0/rho is supplied.
forAll(rho.boundaryField(),patchi)
{
    if (!suppliedRho && isA<gsisKineticValueFvPatchScalarField>(p.boundaryField()[patchi])
        && !isA<gsisKineticValueFvPatchScalarField>(rho.boundaryField()[patchi]))
    {
        const scalarField values(rho.boundaryField()[patchi]);
        rho.boundaryFieldRef().set(patchi,new gsisKineticValueFvPatchScalarField
            (mesh.boundary()[patchi],rho.internalField()));
        rho.boundaryFieldRef()[patchi]==values;
    }
    if (isA<gsisKineticValueFvPatchScalarField>(rho.boundaryField()[patchi]))
        refCast<gsisKineticValueFvPatchScalarField>(rho.boundaryFieldRef()[patchi])
            .sourceField("kineticBoundaryRho");
}
rho.correctBoundaryConditions();

volScalarField rhoE
(
    IOobject
    (
        "rhoE",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    rho*Cv*T + 0.5*rho*magSqr(U)
);

#include "createPhi.H"

surfaceScalarField rhoPhi
(
    IOobject
    (
        "rhoPhi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::interpolate(rho)*phi
);

volScalarField mu
(
    IOobject
    (
        "mu",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    gsisTransport.mu(T)
);

volScalarField kappa
(
    IOobject
    (
        "kappa",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    gsisTransport.kappa(T)
);

volSymmTensorField sigmaKinetic
(
    IOobject
    (
        "sigmaKinetic",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedSymmTensor("zeroSigmaKinetic", dimPressure, symmTensor::zero)
);

volVectorField qKinetic
(
    IOobject
    (
        "qKinetic",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("zeroQKinetic", gsisDimensions::dimHeatFlux, vector::zero)
);

volSymmTensorField sigmaNSF
(
    IOobject
    (
        "sigmaNSF",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedSymmTensor("zeroSigmaNSF", dimPressure, symmTensor::zero)
);

volVectorField qNSF
(
    IOobject
    (
        "qNSF",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("zeroQNSF", gsisDimensions::dimHeatFlux, vector::zero)
);

volSymmTensorField HoTSigma
(
    IOobject
    (
        "HoTSigma",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedSymmTensor("zeroHoTSigma", dimPressure, symmTensor::zero)
);

volVectorField HoTq
(
    IOobject
    (
        "HoTq",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("zeroHoTq", gsisDimensions::dimHeatFlux, vector::zero)
);

volSymmTensorField sigmaTotal
(
    IOobject
    (
        "sigmaTotal",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedSymmTensor("zeroSigmaTotal", dimPressure, symmTensor::zero)
);

volVectorField qTotal
(
    IOobject
    (
        "qTotal",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("zeroQTotal", gsisDimensions::dimHeatFlux, vector::zero)
);

surfaceVectorField compactStressCorr
(
    IOobject
    (
        "compactStressCorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zeroCompactStressCorr", dimForce, vector::zero)
);
compactStressCorr.setOriented();

surfaceVectorField HoTCompactStressCorr
(
    IOobject
    (
        "HoTCompactStressCorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedVector("zeroHoTCompactStressCorr", dimForce, vector::zero)
);
HoTCompactStressCorr.setOriented();

surfaceScalarField compactHeatCorr
(
    IOobject
    (
        "compactHeatCorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroCompactHeatCorr", gsisDimensions::dimHeatFlux*dimArea, 0.0)
);
compactHeatCorr.setOriented();

surfaceScalarField HoTCompactHeatCorr
(
    IOobject
    (
        "HoTCompactHeatCorr",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroHoTCompactHeatCorr", gsisDimensions::dimHeatFlux*dimArea, 0.0)
);
HoTCompactHeatCorr.setOriented();

volScalarField macroResidual
(
    IOobject
    (
        "macroResidual",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroMacroResidual", dimless, 0.0)
);

volScalarField microResidual
(
    IOobject
    (
        "microResidual",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroMicroResidual", dimless, 0.0)
);

volScalarField macroInnerResidual
(
    IOobject
    (
        "macroInnerResidual",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroMacroInnerResidual", dimless, 0.0)
);

volScalarField momentErrorRho
(
    IOobject
    (
        "momentErrorRho",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroMomentErrorRho", dimDensity, 0.0)
);

volVectorField momentErrorMomentum
(
    IOobject
    (
        "momentErrorMomentum",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedVector("zeroMomentErrorMomentum", gsisDimensions::dimMomentumDensity, vector::zero)
);

volScalarField momentErrorEnergy
(
    IOobject
    (
        "momentErrorEnergy",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    mesh,
    dimensionedScalar("zeroMomentErrorEnergy", gsisDimensions::dimEnergyDensity, 0.0)
);

mesh.setFluxRequired(rho.name());
mesh.setFluxRequired(p.name());
