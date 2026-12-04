#include "gsisDVMDistributionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "IOdictionary.H"
#include "surfaceFields.H"
#include <cmath>

namespace Foam
{

defineTypeNameAndDebug(gsisDVMDistributionFvPatchScalarField, 0);

addToRunTimeSelectionTable
(
    fvPatchScalarField,
    gsisDVMDistributionFvPatchScalarField,
    patch
);

addToRunTimeSelectionTable
(
    fvPatchScalarField,
    gsisDVMDistributionFvPatchScalarField,
    patchMapper
);

addToRunTimeSelectionTable
(
    fvPatchScalarField,
    gsisDVMDistributionFvPatchScalarField,
    dictionary
);

bool gsisDVMDistributionFvPatchScalarField::patchListed
(
    const wordList& patches,
    const word& patchName
) const
{
    forAll(patches, i)
    {
        if (patches[i] == patchName)
        {
            return true;
        }
    }

    return false;
}


void gsisDVMDistributionFvPatchScalarField::readProperties() const
{
    if (propertiesRead_)
    {
        return;
    }

    const fvMesh& mesh = patch().boundaryMesh().mesh();

    IOdictionary dvmProperties
    (
        IOobject
        (
            dvmPropertiesName_,
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    );

    IOdictionary gsisProperties
    (
        IOobject
        (
            gsisPropertiesName_,
            mesh.time().constant(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::NO_WRITE
        )
    );

    minTemperature_ =
        dvmProperties.lookupOrDefault<scalar>("minTemperature", VSMALL);

    minDistribution_ =
        dvmProperties.lookupOrDefault<scalar>("minDistribution", 0.0);

    if (gsisProperties.found("gasModel"))
    {
        const dictionary& gasModel = gsisProperties.subDict("gasModel");
        R_ = gasModel.lookupOrDefault<scalar>("R", R_);
    }

    const dictionary boundaryDict=mergedBoundaryControls
        (mesh,dvmProperties.optionalSubDict("boundaries"));

    if (boundaryDict.found("wallPatches"))
    {
        boundaryDict.lookup("wallPatches") >> wallPatches_;
    }

    if (boundaryDict.found("farFieldPatches"))
    {
        boundaryDict.lookup("farFieldPatches") >> farFieldPatches_;
    }

    if (boundaryDict.found("outletPatches"))
    {
        boundaryDict.lookup("outletPatches") >> outletPatches_;
    }

    if (boundaryDict.found("wallStates"))
    {
        wallStates_ = boundaryDict.subDict("wallStates");
    }

    if (boundaryDict.found("farFieldStates"))
    {
        farFieldStates_ = boundaryDict.subDict("farFieldStates");
    }

    cache_=&dvmBoundaryCache::New(mesh,dvmPropertiesName_);

    propertiesRead_ = true;
}


label gsisDVMDistributionFvPatchScalarField::distributionIndex() const
{
    const word& fieldName = internalField().name();

    if (fieldName.size() < 3 || fieldName[0] != 'f' || fieldName[1] != '_')
    {
        FatalErrorInFunction
            << "The " << type() << " boundary condition is only valid for "
            << "DVM distribution fields named f_<index>. Field name is "
            << fieldName << exit(FatalError);
    }

    const label dv = readLabel(fieldName.substr(2));

    if (dv < 0 || dv >= xi().size())
    {
        FatalErrorInFunction
            << "DVM distribution index " << dv << " from field "
            << fieldName << " is outside velocity-space size "
            << xi().size() << exit(FatalError);
    }

    return dv;
}


scalar gsisDVMDistributionFvPatchScalarField::patchMaxwellianValue
(
    const label dv,
    const scalar rhoP,
    const vector& U,
    const scalar T
) const
{
    return max(rhoP*cache_->normalizedValue(dv,U,max(T,minTemperature_),R_),minDistribution_);
}


dvmDiffuseWallState gsisDVMDistributionFvPatchScalarField::wallStateFromOutgoingFlux
(
    const label facei,
    const vector& nHat,
    const vector& U,
    const scalar T,
    const word& thermalType,
    const scalar heatIntoGas
) const
{
    if (cache_->wallPrediction(patch().index(),facei))
        return cache_->wallState(patch().index(),facei);
    const objectRegistry& obr = db();

    scalar outgoingFlux = 0.0;
    scalar outgoingEnergy = 0.0;

    if (!cache_->outgoing(patch().index(),facei,outgoingFlux,outgoingEnergy))
    forAll(xi(), i)
    {
        const scalar xiN = xi()[i] & nHat;
        if (xiN > 0.0)
        {
            const word fieldName("f_" + name(i));

            if (!obr.foundObject<volScalarField>(fieldName))
            {
                FatalErrorInFunction
                    << "Required DVM distribution field " << fieldName
                    << " is not registered before evaluating patch "
                    << patch().name() << " for field "
                    << internalField().name() << exit(FatalError);
            }

            const volScalarField& f =
                obr.lookupObject<volScalarField>(fieldName);

            const label celli = patch().faceCells()[facei];

            const scalar flux = weights()[i]*xiN*f.primitiveField()[celli];
            outgoingFlux += flux;
            outgoingEnergy += 0.5*magSqr(xi()[i])*flux;
        }
    }

    const dvmDiffuseWallState state = thermalType=="isothermal"
      ? dvmDiffuseWallState{cache_->wallDensity(outgoingFlux,nHat,U,T,R_),T}
      : dvmSolveDiffuseWall
      (
        xi(), weights(), nHat, U, T, R_, minTemperature_, thermalType,
        heatIntoGas, outgoingFlux, outgoingEnergy
      );
    cache_->storeWall(patch().index(),facei,state);
    return state;
}


gsisDVMDistributionFvPatchScalarField::gsisDVMDistributionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    rhoName_("rho"),
    UName_("U"),
    TName_("T"),
    dvmPropertiesName_("DVMProperties"),
    gsisPropertiesName_("GSISProperties"),
    propertiesRead_(false),
    wallPatches_(),
    farFieldPatches_(),
    outletPatches_(),
    wallStates_(),
    farFieldStates_(),
    R_(287.05),
    minTemperature_(VSMALL),
    minDistribution_(0.0),
    cache_(nullptr)
{
    refValue() = 0.0;
    refGrad() = 0.0;
    valueFraction() = 0.0;
}


gsisDVMDistributionFvPatchScalarField::gsisDVMDistributionFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    rhoName_(dict.getOrDefault<word>("rho", "rho")),
    UName_(dict.getOrDefault<word>("U", "U")),
    TName_(dict.getOrDefault<word>("T", "T")),
    dvmPropertiesName_
    (
        dict.getOrDefault<word>("DVMProperties", "DVMProperties")
    ),
    gsisPropertiesName_
    (
        dict.getOrDefault<word>("GSISProperties", "GSISProperties")
    ),
    propertiesRead_(false),
    wallPatches_(),
    farFieldPatches_(),
    outletPatches_(),
    wallStates_(),
    farFieldStates_(),
    R_(287.05),
    minTemperature_(VSMALL),
    minDistribution_(0.0),
    cache_(nullptr)
{
    fvPatchFieldBase::readDict(dict);

    refValue() = 0.0;
    refGrad() = 0.0;
    valueFraction() = 0.0;

    if (!readValueEntry(dict))
    {
        fvPatchScalarField::extrapolateInternal();
    }
}


gsisDVMDistributionFvPatchScalarField::gsisDVMDistributionFvPatchScalarField
(
    const gsisDVMDistributionFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    rhoName_(ptf.rhoName_),
    UName_(ptf.UName_),
    TName_(ptf.TName_),
    dvmPropertiesName_(ptf.dvmPropertiesName_),
    gsisPropertiesName_(ptf.gsisPropertiesName_),
    propertiesRead_(false),
    wallPatches_(ptf.wallPatches_),
    farFieldPatches_(ptf.farFieldPatches_),
    outletPatches_(ptf.outletPatches_),
    wallStates_(ptf.wallStates_),
    farFieldStates_(ptf.farFieldStates_),
    R_(ptf.R_),
    minTemperature_(ptf.minTemperature_),
    minDistribution_(ptf.minDistribution_),
    cache_(nullptr)
{}


gsisDVMDistributionFvPatchScalarField::gsisDVMDistributionFvPatchScalarField
(
    const gsisDVMDistributionFvPatchScalarField& ptf
)
:
    mixedFvPatchScalarField(ptf),
    rhoName_(ptf.rhoName_),
    UName_(ptf.UName_),
    TName_(ptf.TName_),
    dvmPropertiesName_(ptf.dvmPropertiesName_),
    gsisPropertiesName_(ptf.gsisPropertiesName_),
    propertiesRead_(false),
    wallPatches_(ptf.wallPatches_),
    farFieldPatches_(ptf.farFieldPatches_),
    outletPatches_(ptf.outletPatches_),
    wallStates_(ptf.wallStates_),
    farFieldStates_(ptf.farFieldStates_),
    R_(ptf.R_),
    minTemperature_(ptf.minTemperature_),
    minDistribution_(ptf.minDistribution_),
    cache_(nullptr)
{}


gsisDVMDistributionFvPatchScalarField::gsisDVMDistributionFvPatchScalarField
(
    const gsisDVMDistributionFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    rhoName_(ptf.rhoName_),
    UName_(ptf.UName_),
    TName_(ptf.TName_),
    dvmPropertiesName_(ptf.dvmPropertiesName_),
    gsisPropertiesName_(ptf.gsisPropertiesName_),
    propertiesRead_(false),
    wallPatches_(ptf.wallPatches_),
    farFieldPatches_(ptf.farFieldPatches_),
    outletPatches_(ptf.outletPatches_),
    wallStates_(ptf.wallStates_),
    farFieldStates_(ptf.farFieldStates_),
    R_(ptf.R_),
    minTemperature_(ptf.minTemperature_),
    minDistribution_(ptf.minDistribution_),
    cache_(nullptr)
{}


void gsisDVMDistributionFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    readProperties();

    const label dv = distributionIndex();
    const word patchName = patch().name();
    const word patchType = patch().type();
    if (kineticSymmetry(patchType))
    {
        const vectorField normal(patch().nf());
        refGrad()=0;
        refValue()=patchInternalField();
        valueFraction()=0;
        forAll(normal,f) if ((xi()[dv] & normal[f])<0)
        {
            const label donor=cache_->reflectedVelocity(normal[f],dv);
            refValue()[f]=db().lookupObject<volScalarField>("f_"+name(donor))
                [patch().faceCells()[f]];
            valueFraction()[f]=1;
        }
        mixedFvPatchScalarField::updateCoeffs();
        return;
    }

    const bool wallPatch =
        patchType == "wall" || patchListed(wallPatches_, patchName);

    const bool farFieldPatch = patchListed(farFieldPatches_, patchName);
    const bool outletPatch = patchListed(outletPatches_, patchName);

    if (label(wallPatch) + label(farFieldPatch) + label(outletPatch) > 1)
    {
        FatalErrorInFunction
            << "Conflicting DVM boundary classifications on patch "
            << patchName << exit(FatalError);
    }

    refGrad() = 0.0;
    valueFraction() = 0.0;
    refValue() = patchInternalField();

    const vectorField n(patch().nf());
    const fvPatchScalarField& rhoP =
        patch().lookupPatchField<volScalarField>(rhoName_);
    const fvPatchVectorField& Up =
        patch().lookupPatchField<volVectorField>(UName_);
    const fvPatchScalarField& Tp =
        patch().lookupPatchField<volScalarField>(TName_);

    scalarField wallDensity(patch().size(), 0.0);
    vectorField wallVelocity(patch().size(), vector::zero);
    scalarField wallTemperature(patch().size(), 0.0);

    if (wallPatch)
    {
        if (minDistribution_ > 0)
        {
            FatalErrorInFunction
                << "Diffuse DVM walls require minDistribution=0. Clipping the "
                << "reflected Maxwellian would violate its zero normal mass "
                << "flux normalization." << exit(FatalError);
        }
        if
        (
            (Up.type() == "gsisKineticValue" || Tp.type() == "gsisKineticValue")
         &&
            (
                !wallStates_.found(patchName)
             || !wallStates_.subDict(patchName).found("U")
             || !wallStates_.subDict(patchName).found("T")
            )
        )
        {
            FatalErrorInFunction
                << "Kinetic macro wall patch " << patchName
                << " requires independent U and T in "
                << "DVMProperties.boundaries.wallStates."
                << exit(FatalError);
        }
        forAll(wallDensity, facei)
        {
            wallVelocity[facei] = Up[facei];
            wallTemperature[facei] = Tp[facei];
            word thermalType("isothermal");
            scalar heatIntoGas = 0;

            if (wallStates_.found(patchName))
            {
                const dictionary& wallState =
                    wallStates_.subDict(patchName);

                wallVelocity[facei] =
                    wallState.lookupOrDefault<vector>
                    (
                        "U",
                        wallVelocity[facei]
                    );
                wallTemperature[facei] =
                    wallState.lookupOrDefault<scalar>
                    (
                        "T",
                        wallTemperature[facei]
                    );
                thermalType = wallState.lookupOrDefault<word>
                    ("thermalType", "isothermal");
                if (thermalType == "heatFlux")
                    heatIntoGas = wallState.get<scalar>("heatFlux");
            }

            if
            (
                wallTemperature[facei] <= 0
             || mag(wallVelocity[facei] & n[facei]) > SMALL
            )
            {
                FatalErrorInFunction
                    << "DVM wall requires positive temperature and tangential "
                    << "wall motion on this fixed mesh: " << patchName
                    << exit(FatalError);
            }
            const dictionary configured=wallStates_.optionalSubDict(patchName);
            if (!wallScatteringParameters(configured).diffuse())
            {
                cache_->scatteredValue(patch().index(),facei,dv,configured,
                    wallVelocity[facei],wallTemperature[facei],R_,minTemperature_);
                const auto state=cache_->wallState(patch().index(),facei);
                wallDensity[facei]=state.rho; wallTemperature[facei]=state.T;
                continue;
            }
            const dvmDiffuseWallState state =
                wallStateFromOutgoingFlux
                (
                    facei,
                    n[facei],
                    wallVelocity[facei],
                    wallTemperature[facei],
                    thermalType,
                    heatIntoGas
                );
            wallDensity[facei] = state.rho;
            wallTemperature[facei] = state.T;
        }
    }

    const bool prescribedFarField =
        farFieldPatch && farFieldStates_.found(patchName);
    const bool kineticFarField =
        farFieldPatch
     && (
            rhoP.type() == "gsisKineticValue"
         || Up.type() == "gsisKineticValue"
         || Tp.type() == "gsisKineticValue"
        );
    if (prescribedFarField || kineticFarField)
    {
        if
        (
            !prescribedFarField
         || !farFieldStates_.subDict(patchName).found("rho")
         || !farFieldStates_.subDict(patchName).found("U")
         || !farFieldStates_.subDict(patchName).found("T")
        )
        {
            FatalErrorInFunction
                << "Kinetic macro far-field patch " << patchName
                << " requires independent rho, U and T in "
                << "DVMProperties.boundaries.farFieldStates."
                << exit(FatalError);
        }
    }

    forAll(refValue(), facei)
    {
        const scalar xiN = xi()[dv] & n[facei];
        const bool incoming = xiN < 0.0;

        if (wallPatch && incoming)
        {
            const dictionary state=wallStates_.optionalSubDict(patchName);
            refValue()[facei] = !wallScatteringParameters(state).diffuse()
              ? cache_->scatteredValue(patch().index(),facei,dv,state,
                    wallVelocity[facei],wallTemperature[facei],R_,minTemperature_)
              : patchMaxwellianValue
                (
                    dv,
                    wallDensity[facei],
                    wallVelocity[facei],
                    wallTemperature[facei]
                );
            valueFraction()[facei] = 1.0;
        }
        else if (farFieldPatch && incoming)
        {
            scalar rhoIn = rhoP[facei];
            vector UIn = Up[facei];
            scalar TIn = Tp[facei];
            if (prescribedFarField)
            {
                const dictionary& state = farFieldStates_.subDict(patchName);
                rhoIn = state.get<scalar>("rho");
                UIn = state.get<vector>("U");
                TIn = state.get<scalar>("T");
            }
            if (rhoIn <= 0 || TIn <= 0)
            {
                FatalErrorInFunction
                    << "DVM far-field requires positive density and "
                    << "temperature: " << patchName << exit(FatalError);
            }
            refValue()[facei] =
                patchMaxwellianValue
                (
                    dv,
                    rhoIn,
                    UIn,
                    TIn
                );
            valueFraction()[facei] = 1.0;
        }
        else if (outletPatch || !incoming)
        {
            valueFraction()[facei] = 0.0;
        }
    }

    mixedFvPatchScalarField::updateCoeffs();
}


void gsisDVMDistributionFvPatchScalarField::write(Ostream& os) const
{
    fvPatchScalarField::write(os);
    os.writeEntryIfDifferent<word>("rho", "rho", rhoName_);
    os.writeEntryIfDifferent<word>("U", "U", UName_);
    os.writeEntryIfDifferent<word>("T", "T", TName_);
    os.writeEntryIfDifferent<word>
    (
        "DVMProperties",
        "DVMProperties",
        dvmPropertiesName_
    );
    os.writeEntryIfDifferent<word>
    (
        "GSISProperties",
        "GSISProperties",
        gsisPropertiesName_
    );
    writeValueEntry(os);
}

}
