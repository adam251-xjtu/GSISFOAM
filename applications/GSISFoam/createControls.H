// Separate outer coupling controls from the density equation solver settings.
// Selection and keyword checks prevent unsupported configurations falling back.
const dictionary& GSISDict = gsisProperties.subDict("GSIS");
const dictionary& kineticSolverDict = gsisProperties.subDict("kineticSolver");
const dictionary& projectionDict = gsisProperties.subDict("projection");
const dictionary& macroSolverSelectionDict = gsisProperties.subDict("macroSolver");
gsisCheckKeywords(gsisProperties,
{
    "GSIS", "kineticSolver", "projection", "macroSolver", "gasModel"
});
gsisCheckKeywords(kineticSolverDict, {"type"});
gsisCheckKeywords(projectionDict, {"type"});
gsisCheckKeywords(macroSolverSelectionDict, {"formulation", "densityProperties"});

word gsisType(GSISDict.lookupOrDefault<word>("type", "GSISII"));
word gsisMode(GSISDict.lookupOrDefault<word>("mode", "transient"));
const bool steadyGSIS = gsisMode == "steady";
// Closed cavities preserve total mass; an open farfield fixes its inflow
// density and permits the domain mass to adjust to the stationary solution.
const bool steadyMassNormalization=GSISDict.lookupOrDefault<bool>
(
    "steadyMassNormalization",true
);
const scalar residualVelocityScale = GSISDict.lookupOrDefault<scalar>("residualVelocityScale",0);
const scalar macroResidualVelocityScale=GSISDict.lookupOrDefault<scalar>("macroResidualVelocityScale",0);
const scalar residualDistributionScale = GSISDict.lookupOrDefault<scalar>("residualDistributionScale",1);
volScalarField bodyEnergySource
(
    IOobject("bodyEnergySource",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),
    mesh,dimensionedScalar("zero",gsisDimensions::dimEnergyDensity/dimTime,0)
);
Switch macroSolve(GSISDict.lookupOrDefault<Switch>("macroSolve", true));
label maxOuterIter(GSISDict.lookupOrDefault<label>("maxOuterIter", 1));
label convergenceCheckSteps(GSISDict.lookupOrDefault<label>("convergenceCheckSteps", 1));
scalar tolerance(GSISDict.lookupOrDefault<scalar>("tolerance", 1e-8));
scalar alphaHoT(GSISDict.lookupOrDefault<scalar>("alphaHoT", 1.0));
scalar omegaProjection(GSISDict.lookupOrDefault<scalar>("omegaProjection", 1.0));
const scalar macroForcing=GSISDict.lookupOrDefault<scalar>("macroForcing",0);
const scalar macroForcingCeiling=GSISDict.lookupOrDefault<scalar>("macroForcingCeiling",1e-3);
const bool macroWarmStart=GSISDict.lookupOrDefault<bool>("macroWarmStart",false);
const bool profileMacro=GSISDict.lookupOrDefault<bool>("profileMacro",false);
const label macroBalanceCheckInterval=GSISDict.lookupOrDefault<label>("macroBalanceCheckInterval",1);
if (macroBalanceCheckInterval<1)
    FatalIOErrorInFunction(GSISDict) << "Require macroBalanceCheckInterval>=1" << exit(FatalIOError);
if (macroForcing<0 || macroForcingCeiling<=0)
    FatalIOErrorInFunction(GSISDict) << "Require macroForcing>=0 and macroForcingCeiling>0"
        << exit(FatalIOError);
label macroMaxIter(GSISDict.lookupOrDefault<label>("macroMaxIter", 20));
scalar macroTolerance
(
    GSISDict.lookupOrDefault<scalar>("macroTolerance", tolerance)
);
Switch macroRequireConvergence
(
    GSISDict.lookupOrDefault<Switch>("macroRequireConvergence", true)
);
Switch outerRequireConvergence
(
    GSISDict.lookupOrDefault<Switch>("outerRequireConvergence", false)
);
label macroReportSteps
(
    GSISDict.lookupOrDefault<label>("macroReportSteps", 5)
);

maxOuterIter = max(maxOuterIter, label(1));
macroMaxIter = max(macroMaxIter, label(1));
macroReportSteps = max(macroReportSteps, label(1));
macroTolerance = max(macroTolerance, scalar(0));

if
(
    macroTolerance <= 0 || omegaProjection < 0 || omegaProjection > 1
 || alphaHoT < 0 || alphaHoT > 1
)
{
    FatalIOErrorInFunction(GSISDict)
        << "Require macroTolerance > 0, alphaHoT and omegaProjection in [0,1]."
        << exit(FatalIOError);
}

word projectionType(projectionDict.lookupOrDefault<word>("type", "maxwellianResidual"));

word macroFormulation
(
    macroSolverSelectionDict.lookupOrDefault<word>
    (
        "formulation",
        "densityBased"
    )
);

if (macroFormulation != "densityBased")
{
    FatalIOErrorInFunction(macroSolverSelectionDict)
        << "Unsupported macroSolver.formulation=" << macroFormulation
        << ". The supported formulation is densityBased."
        << exit(FatalIOError);
}

const bool densityBasedMacro(macroFormulation == "densityBased");
const label macroWallLayers=GSISDict.lookupOrDefault<label>("macroWallLayers",0);
const boolList macroWallMask=gsisMacroWallMask(mesh,macroWallLayers);
DynamicList<label> macroWallCells;
forAll(macroWallMask,c) if (macroWallMask[c]) macroWallCells.append(c);
if (macroWallLayers && macroWallCells.size()==mesh.nCells())
    FatalIOErrorInFunction(GSISDict) << "macroWallLayers requires a nonempty interior"
        << exit(FatalIOError);
if (macroWallLayers)
    Info<< "Macro domain excludes " << macroWallLayers << " wall layers ("
        << macroWallCells.size() << " cells); molecular equations remain active there" << nl;
const auto maxMacroBalance=[&](const scalarField& values)
{
    if (!macroWallLayers) return gMax(values);
    scalar result=0;
    forAll(values,c) if (!macroWallMask[c]) result=max(result,values[c]);
    return result;
};

word densityPropertiesName
(
    macroSolverSelectionDict.lookupOrDefault<word>
    (
        "densityProperties",
        "DensityProperties"
    )
);
word macroPropertiesName(densityPropertiesName);

Info<< "Reading " << macroPropertiesName << " for " << macroFormulation
    << " macro solver\n" << endl;

IOdictionary macroSolverProperties
(
    IOobject
    (
        macroPropertiesName,
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const dictionary& macroSolverDict = macroSolverProperties;
gsisCheckKeywords(macroSolverDict,
{
    "solveMass", "solveMomentum", "solveEnergy", "iterationMethod",
    "acousticImplicitCoefficient", "bodyForce", "densityFluxScheme",
    "roeEntropyFixCoefficient", "roeMinDensity", "roeMinTemperature", "luSgs", "ffd"
});
gsisCheckKeywords(macroSolverDict.subOrEmptyDict("luSgs"),
    {"CFL", "relaxation", "minDensity", "minTemperature", "sweeps"});
gsisCheckKeywords(macroSolverDict.subOrEmptyDict("ffd"),
{
    "transportMesh", "sweeps", "relaxation", "tolerance", "maxTraceCourant",
    "responseTime", "warmStart", "fixedMacroCorrectors", "transport",
    "linearSolver", "diffusionIterations", "diffusionCycles", "macroCorrectors"
});

const word macroIterationMethod
(
    macroSolverDict.lookupOrDefault<word>("iterationMethod", "legacy")
);
const bool ffdMacro(macroIterationMethod == "ffdDefectCorrection");
const bool luSgsMacro(macroIterationMethod == "luSgs");
if (macroWallLayers && densityBasedMacro && !luSgsMacro)
    FatalIOErrorInFunction(GSISDict)
        << "Density macroWallLayers requires iterationMethod luSgs."
        << exit(FatalIOError);
const bool implicitMacro
(
    macroIterationMethod == "implicitDefectCorrection" || ffdMacro
);
const scalar macroAcousticCoefficient
(
    macroSolverDict.lookupOrDefault<scalar>("acousticImplicitCoefficient", 0.5)
);
if
(
    (!implicitMacro && !luSgsMacro && macroIterationMethod != "legacy")
 || macroAcousticCoefficient < 0
)
{
    FatalIOErrorInFunction(macroSolverDict)
        << "iterationMethod must be legacy, luSgs, implicitDefectCorrection or "
        << "ffdDefectCorrection, and "
        << "acousticImplicitCoefficient must be nonnegative."
        << exit(FatalIOError);
}
Info<< "Macro iteration method: " << macroIterationMethod << nl;
autoPtr<densityLuSgsIteration> luSgsMacroPtr;
if (luSgsMacro)
    luSgsMacroPtr.reset(new densityLuSgsIteration
        (mesh,gsisTransport,macroSolverDict.optionalSubDict("luSgs"),macroWallMask));
autoPtr<ffdMacroIteration> ffdMacroPtr;
if (ffdMacro)
    ffdMacroPtr.reset
    (
        new ffdMacroIteration
        (mesh,macroSolverDict.optionalSubDict("ffd"),labelList(macroWallCells))
    );
const bool ffdBudgetedMacro
(
    ffdMacro && ffdMacroPtr->macroCorrectorBudget() > 0
);
const label macroIterationLimit
(
    ffdBudgetedMacro
  ? min(macroMaxIter, ffdMacroPtr->macroCorrectorBudget())
  : macroMaxIter
);
const bool ffdFixedMacroCorrectors
(
    ffdBudgetedMacro && ffdMacroPtr->fixedMacroCorrectors()
);
const Switch profileTimings
(
    GSISDict.lookupOrDefault<Switch>("profileTimings", false)
);

Switch solveMass(macroSolverDict.lookupOrDefault<Switch>("solveMass", true));
Switch solveMomentum(macroSolverDict.lookupOrDefault<Switch>("solveMomentum", true));
Switch solveEnergy(macroSolverDict.lookupOrDefault<Switch>("solveEnergy", true));

dimensionedVector configuredBodyForce
(
    "bodyForce",
    gsisDimensions::dimMomentumSource,
    vector::zero
);

if (macroSolverDict.found("bodyForce"))
{
    configuredBodyForce = dimensionedVector
    (
        "bodyForce",
        gsisDimensions::dimMomentumSource,
        macroSolverDict
    );
}

volVectorField bodyForce
(
    IOobject("bodyForce",runTime.timeName(),mesh,IOobject::NO_READ,IOobject::NO_WRITE),
    mesh,configuredBodyForce
);

if (mag(configuredBodyForce.value()) > 0)
{
    FatalIOErrorInFunction(macroSolverDict)
        << "Velocity-space force transport is not implemented. bodyForce must be zero."
        << exit(FatalIOError);
}

if (gsisType != "GSISII")
{
    FatalIOErrorInFunction(GSISDict)
        << "Only the GSISII constitutive closure is implemented; found "
        << gsisType << exit(FatalIOError);
}

if (gsisMode != "transient" && !steadyGSIS)
{
    FatalIOErrorInFunction(GSISDict)
        << "Supported DVM modes are transient and steady."
        << exit(FatalIOError);
}

Info<< "GSIS mode: " << gsisMode << " loop with "
    << maxOuterIter << " GSIS coupling iterations per time step and "
    << macroMaxIter << " macro correctors per kinetic state." << nl
    << "Macro formulation: " << macroFormulation << nl
    << endl;

if (projectionType != "maxwellianResidual")
{
    FatalIOErrorInFunction(projectionDict)
        << "Unsupported projection.type=" << projectionType
        << "; use maxwellianResidual." << exit(FatalIOError);
}

bool gsisConverged = false;
scalar macroResidualValue = GREAT;
scalar kineticResidualValue = GREAT;
scalar macroInnerResidualValue = GREAT;
