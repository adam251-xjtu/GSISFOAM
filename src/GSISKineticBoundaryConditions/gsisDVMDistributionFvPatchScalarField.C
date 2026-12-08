#include "gsisDVMDistributionFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "IOdictionary.H"
#include "surfaceFields.H"
#include <cmath>
#include <mutex>

namespace Foam
{
namespace
{
    std::mutex& dvmPatchPropertiesMutex()
    {
        static std::mutex mtx;
        return mtx;
    }
}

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

    // Serialize dictionary/ITstream reads across velocity threads (runs once per patch field).
    std::lock_guard<std::mutex> propsLock(dvmPatchPropertiesMutex());
    if (propertiesRead_)
    {
        return;
    }

    const fvMesh& mesh = patch().boundaryMesh().mesh();

    cache_=&dvmBoundaryCache::New(mesh,dvmPropertiesName_);

    minTemperature_ = cache_->minTemperature();
    minDistribution_ = cache_->minDistribution();
    R_ = cache_->gasConstant();
    if (gsisPropertiesName_ != "GSISProperties" && mesh.foundObject<IOdictionary>(gsisPropertiesName_))
    {
        const IOdictionary& gp = mesh.lookupObject<IOdictionary>(gsisPropertiesName_);
        if (gp.found("gasModel"))
        {
            R_ = gp.subDict("gasModel").lookupOrDefault<scalar>("R", R_);
        }
    }

    const dictionary& boundaryDict = cache_->boundaries();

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

    dv_ = distributionIndex();

    const word patchName = patch().name();
    const word patchType = patch().type();
    isSymmetry_ = kineticSymmetry(patchType);
    isWall_ = !isSymmetry_ && (patchType == "wall" || patchListed(wallPatches_, patchName));
    isFarField_ = !isSymmetry_ && patchListed(farFieldPatches_, patchName);
    isOutlet_ = !isSymmetry_ && patchListed(outletPatches_, patchName);

    if (label(isWall_) + label(isFarField_) + label(isOutlet_) > 1)
    {
        FatalErrorInFunction
            << "Conflicting DVM boundary classifications on patch "
            << patchName << exit(FatalError);
    }

    hasWallState_ = wallStates_.found(patchName);
    hasWallU_ = false;
    hasWallT_ = false;
    isDiffuseWall_ = true;
    thermalType_ = "isothermal";
    heatIntoGas_ = 0;
    configuredWallDict_.clear();
    if (hasWallState_)
    {
        configuredWallDict_ = wallStates_.subDict(patchName);
        hasWallU_ = configuredWallDict_.found("U");
        hasWallT_ = configuredWallDict_.found("T");
        if (hasWallU_) wallU_ = configuredWallDict_.get<vector>("U");
        if (hasWallT_) wallT_ = configuredWallDict_.get<scalar>("T");
        thermalType_ = configuredWallDict_.lookupOrDefault<word>("thermalType", "isothermal");
        if (thermalType_ == "heatFlux")
        {
            heatIntoGas_ = configuredWallDict_.get<scalar>("heatFlux");
        }
        isDiffuseWall_ = wallScatteringParameters(configuredWallDict_).diffuse();
    }

    prescribedFarField_ = isFarField_ && farFieldStates_.found(patchName);
    hasFarStateComplete_ = false;
    if (prescribedFarField_)
    {
        const dictionary& ffState = farFieldStates_.subDict(patchName);
        hasFarStateComplete_ =
            ffState.found("rho") && ffState.found("U") && ffState.found("T");
        if (hasFarStateComplete_)
        {
            farRho_ = ffState.get<scalar>("rho");
            farU_ = ffState.get<vector>("U");
            farT_ = ffState.get<scalar>("T");
        }
    }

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
    dvmDiffuseWallState cachedState{0, 0};
    if (cache_->tryGetWallState(patch().index(), facei, cachedState))
    {
        return cachedState;
    }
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

    const label dv = dv_;
    const label patchIdx = patch().index();
    const word& patchName = patch().name();
    const vector& xiDv = xi()[dv];

    if (isSymmetry_)
    {
        const vectorField normal(patch().nf());
        refGrad()=0;
        refValue()=patchInternalField();
        valueFraction()=0;
        forAll(normal,f) if ((xiDv & normal[f])<0)
        {
            const label donor=cache_->reflectedVelocity(normal[f],dv);
            refValue()[f]=db().lookupObject<volScalarField>("f_"+name(donor))
                [patch().faceCells()[f]];
            valueFraction()[f]=1;
        }
        mixedFvPatchScalarField::updateCoeffs();
        return;
    }

    refGrad() = 0.0;
    valueFraction() = 0.0;
    refValue() = patchInternalField();

    const label nFaces = patch().size();
    if (!nFaces)
    {
        mixedFvPatchScalarField::updateCoeffs();
        return;
    }

    const vectorField n(patch().nf());
    const fvPatchScalarField& rhoP =
        patch().lookupPatchField<volScalarField>(rhoName_);
    const fvPatchVectorField& Up =
        patch().lookupPatchField<volVectorField>(UName_);
    const fvPatchScalarField& Tp =
        patch().lookupPatchField<volScalarField>(TName_);

    if (isWall_)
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
         && (!hasWallState_ || !hasWallU_ || !hasWallT_)
        )
        {
            FatalErrorInFunction
                << "Kinetic macro wall patch " << patchName
                << " requires independent U and T in "
                << "DVMProperties.boundaries.wallStates."
                << exit(FatalError);
        }

        const dvmBoundaryCache::Shape* cachedShape = nullptr;
        vector cachedU(GREAT, GREAT, GREAT);
        scalar cachedT = -1;

        for (label facei = 0; facei < nFaces; ++facei)
        {
            const scalar xiN = xiDv & n[facei];
            const bool incoming = xiN < 0.0;
            const bool needWallState = incoming || !cache_->wallStateCached(patchIdx, facei);

            if (!needWallState)
            {
                valueFraction()[facei] = 0.0;
                continue;
            }

            const vector wU = hasWallU_ ? wallU_ : Up[facei];
            const scalar wT = hasWallT_ ? wallT_ : Tp[facei];

            if (wT <= 0 || mag(wU & n[facei]) > SMALL)
            {
                FatalErrorInFunction
                    << "DVM wall requires positive temperature and tangential "
                    << "wall motion on this fixed mesh: " << patchName
                    << exit(FatalError);
            }

            if (!isDiffuseWall_)
            {
                const scalar scVal = cache_->scatteredValue
                (
                    patchIdx, facei, dv, configuredWallDict_,
                    wU, wT, R_, minTemperature_
                );
                if (incoming)
                {
                    refValue()[facei] = scVal;
                    valueFraction()[facei] = 1.0;
                }
                continue;
            }

            const dvmDiffuseWallState state =
                wallStateFromOutgoingFlux
                (
                    facei, n[facei], wU, wT, thermalType_, heatIntoGas_
                );

            if (incoming)
            {
                const scalar effT = max(state.T, minTemperature_);
                if (!cachedShape || wU != cachedU || effT != cachedT)
                {
                    cachedShape = &cache_->maxwellianShape(wU, effT, R_);
                    cachedU = wU;
                    cachedT = effT;
                }
                refValue()[facei] = max
                (
                    state.rho*cachedShape->values[dv]/max(cachedShape->normalizer, VSMALL),
                    minDistribution_
                );
                valueFraction()[facei] = 1.0;
            }
        }

        mixedFvPatchScalarField::updateCoeffs();
        return;
    }

    const bool kineticFarField =
        isFarField_
     && (
            rhoP.type() == "gsisKineticValue"
         || Up.type() == "gsisKineticValue"
         || Tp.type() == "gsisKineticValue"
        );
    if (prescribedFarField_ || kineticFarField)
    {
        if (!prescribedFarField_ || !hasFarStateComplete_)
        {
            FatalErrorInFunction
                << "Kinetic macro far-field patch " << patchName
                << " requires independent rho, U and T in "
                << "DVMProperties.boundaries.farFieldStates."
                << exit(FatalError);
        }
    }

    if (isFarField_)
    {
        const dvmBoundaryCache::Shape* cachedShape = nullptr;
        vector cachedU(GREAT, GREAT, GREAT);
        scalar cachedT = -1;

        for (label facei = 0; facei < nFaces; ++facei)
        {
            if ((xiDv & n[facei]) < 0.0)
            {
                const scalar rhoIn = prescribedFarField_ ? farRho_ : rhoP[facei];
                const vector UIn = prescribedFarField_ ? farU_ : Up[facei];
                const scalar TIn = prescribedFarField_ ? farT_ : Tp[facei];
                if (rhoIn <= 0 || TIn <= 0)
                {
                    FatalErrorInFunction
                        << "DVM far-field requires positive density and "
                        << "temperature: " << patchName << exit(FatalError);
                }
                const scalar effT = max(TIn, minTemperature_);
                if (!cachedShape || UIn != cachedU || effT != cachedT)
                {
                    cachedShape = &cache_->maxwellianShape(UIn, effT, R_);
                    cachedU = UIn;
                    cachedT = effT;
                }
                refValue()[facei] = max
                (
                    rhoIn*cachedShape->values[dv]/max(cachedShape->normalizer, VSMALL),
                    minDistribution_
                );
                valueFraction()[facei] = 1.0;
            }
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
