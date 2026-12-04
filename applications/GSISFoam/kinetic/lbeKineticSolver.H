#ifndef lbeKineticSolver_H
#define lbeKineticSolver_H

#include "kineticSolverBase.H"
#include "discreteBoltzmannCollision.H"
#include "mixedFvPatchFields.H"
#include "gsisScopedTimer.H"
#include "syntheticThermalBoundary.H"
#include "velocityReflection.H"
#include "coupledPolyPatch.H"
#include "cllDiscreteOperator.H"

namespace Foam
{

// Evolve g=f-M0 about a fixed reference. Signed perturbations are physical;
// nonlinear clipping is optional and disabled for the linear formulation.
class lbeKineticSolver
:
    public kineticSolverBase,
    private discreteBoltzmannCollision
{
    IOdictionary lbeProperties_;
    IOdictionary referenceState_;
    PtrList<volScalarField> g_;
    List<scalarField> iterationStart_;
    scalar halfStepResidual_=0;
    autoPtr<velocityReflection> reflection_;
    scalarList M0_;
    List<FixedList<scalar, 5>> equilibriumResponse_;
    List<scalarField> collisionSources_;
    scalarList collisionWork_;
    word collisionModel_;
    scalar referenceCollisionRate_ = 0;
    scalar streamingRate_ = 0;
    Switch limitPerturbations_ = false;
    Switch profileTimings_ = false;
    double collisionSeconds_ = 0;
    double transportSeconds_ = 0;
    double momentSeconds_ = 0;
    Switch writePerturbations_;
    Switch useInitialAverages_;
    scalar p0_;
    scalar rho0_;
    vector U0_;
    scalar T0_;
    scalar theta0_;
    scalar minTemperature_;
    scalar minDistributionFraction_;
    scalar perturbationLimiter_;
    scalar maxRecommendedCourant_;
    wordList wallPatchNames_;
    wordList farFieldPatchNames_;
    wordList outletPatchNames_;
    scalar maxLbeCourant_;

    #include "lbeThermalBoundary.H"

    volScalarField rhoMoment_;
    volVectorField UMoment_;
    volScalarField TMoment_;

    static scalar cellAverage(const volScalarField& field)
    {
        return gSum(field.mesh().V()*field.primitiveField())/gSum(field.mesh().V());
    }

    static vector cellAverage(const volVectorField& field)
    {
        return gSum(field.mesh().V()*field.primitiveField())/gSum(field.mesh().V());
    }

    bool listedPatch(const word& patchName, const wordList& patchNames) const
    {
        forAll(patchNames, i)
        {
            if (patchNames[i] == patchName)
            {
                return true;
            }
        }

        return false;
    }

    void readBoundaryControls()
    {
        lbeProperties_.set("boundaries",mergedBoundaryControls
            (mesh_,lbeProperties_.optionalSubDict("boundaries")));
        const dictionary& boundaryDict =
            lbeProperties_.optionalSubDict("boundaries");

        if (boundaryDict.found("wallPatches"))
        {
            boundaryDict.lookup("wallPatches") >> wallPatchNames_;
        }

        if (boundaryDict.found("farFieldPatches"))
        {
            boundaryDict.lookup("farFieldPatches") >> farFieldPatchNames_;
        }

        if (boundaryDict.found("outletPatches"))
        {
            boundaryDict.lookup("outletPatches") >> outletPatchNames_;
        }
        DynamicList<word> walls(wallPatchNames_);
        for (const auto& patch:mesh_.boundary())
            if (patch.type()=="wall" && !listedPatch(patch.name(),wallPatchNames_))
                walls.append(patch.name());
        wallPatchNames_.transfer(walls);
        macroBoundaryUpdate_=boundaryDict.lookupOrDefault<word>
            ("macroUpdate","maxwellianIncrement");
        if (macroBoundaryUpdate_!="frozen" && macroBoundaryUpdate_!="maxwellianIncrement")
            FatalIOErrorInFunction(boundaryDict) << "Invalid macroUpdate." << exit(FatalIOError);
    }

    void initialiseReferenceState()
    {
        const dictionary& referenceDict =
            lbeProperties_.optionalSubDict("referenceState");

        useInitialAverages_ =
            referenceDict.lookupOrDefault<Switch>("useInitialAverages", true);

        volScalarField pReference
        (
            IOobject
            (
                "pLBEReference",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            rho_*transport_.R()*T_
        );

        p0_ = max(cellAverage(pReference), VSMALL);
        U0_ = cellAverage(U_);
        T0_ = max(cellAverage(T_), minTemperature_);

        if (referenceState_.found("p0"))
        {
            referenceState_.lookup("p0") >> p0_;
            referenceState_.lookup("U0") >> U0_;
            referenceState_.lookup("T0") >> T0_;
        }
        else if (!useInitialAverages_)
        {
            U0_ = referenceDict.lookupOrDefault<vector>("U0", U0_);
            T0_ = referenceDict.lookupOrDefault<scalar>("T0", T0_);
            p0_ = referenceDict.lookupOrDefault<scalar>("p0", p0_);
        }

        p0_ = max(p0_, VSMALL);
        T0_ = max(T0_, minTemperature_);
        theta0_ = max(transport_.R().value()*T0_, VSMALL);
        rho0_ = max(p0_/theta0_, VSMALL);
        referenceState_.set("p0", p0_);
        referenceState_.set("U0", U0_);
        referenceState_.set("T0", T0_);
        referenceCollisionRate_ = p0_/max(transport_.mu(T0_), VSMALL);

        Info<< "LBE reference state: p0=" << p0_
            << ", rho0=p0/(R*T0)=" << rho0_
            << ", U0=" << U0_
            << ", T0=" << T0_
            << ", theta0=R*T0=" << theta0_ << nl << endl;
    }

    void readVelocitySpace()
    {
        const dictionary& velocityDict =
            lbeProperties_.optionalSubDict("velocitySpace");

        vector xiMin(-1200, -1200, -1200);
        vector xiMax( 1200,  1200,  1200);
        label nXiPerDim = 5;

        if (velocityDict.found("xiMin"))
        {
            velocityDict.lookup("xiMin") >> xiMin;
        }

        if (velocityDict.found("xiMax"))
        {
            velocityDict.lookup("xiMax") >> xiMax;
        }

        if (velocityDict.found("nXiPerDim"))
        {
            velocityDict.lookup("nXiPerDim") >> nXiPerDim;
        }

        nXiPerDim = max(label(1), nXiPerDim);
        nXiPerDim_ = nXiPerDim;

        const vector dXi
        (
            (xiMax.x() - xiMin.x())/nXiPerDim,
            (xiMax.y() - xiMin.y())/nXiPerDim,
            (xiMax.z() - xiMin.z())/nXiPerDim
        );

        const label nDV = nXiPerDim*nXiPerDim*nXiPerDim;
        xi_.setSize(nDV);
        weights_.setSize(nDV);

        label dv = 0;
        for (label i = 0; i < nXiPerDim; ++i)
        {
            for (label j = 0; j < nXiPerDim; ++j)
            {
                for (label k = 0; k < nXiPerDim; ++k)
                {
                    xi_[dv] = vector
                    (
                        xiMin.x() + (i + 0.5)*dXi.x(),
                        xiMin.y() + (j + 0.5)*dXi.y(),
                        xiMin.z() + (k + 0.5)*dXi.z()
                    );

                    weights_.set
                    (
                        dv,
                        new dimensionedScalar
                        (
                            word("w_" + name(dv)),
                            gsisDimensions::dimVelocityWeight,
                            mag(dXi.x()*dXi.y()*dXi.z())
                        )
                    );
                    ++dv;
                }
            }
        }

        Info<< "LBE velocity space: " << nDV
            << " velocities, xiMin=" << xiMin
            << ", xiMax=" << xiMax
            << ", nXiPerDim=" << nXiPerDim << nl << endl;
    }

    void buildReferenceMaxwellian()
    {
        M0_.setSize(xi_.size(), 0.0);

        scalar denominator = VSMALL;

        forAll(xi_, dv)
        {
            const scalar raw =
                Foam::exp(-magSqr(xi_[dv] - U0_)/(2.0*theta0_));

            denominator += weights_[dv].value()*raw;
        }

        forAll(xi_, dv)
        {
            const scalar raw =
                Foam::exp(-magSqr(xi_[dv] - U0_)/(2.0*theta0_));

            M0_[dv] = max(rho0_*raw/denominator, VSMALL);
        }
    }

    scalar linearizedPerturbationFactor
    (
        const label dv,
        const scalar rhoValue,
        const vector& UValue,
        const scalar Tvalue
    ) const
    {
        const vector c0 = xi_[dv] - U0_;

        return
            (rhoValue - rho0_)/rho0_
          + (c0 & (UValue - U0_))/theta0_
          + (0.5*magSqr(c0)/theta0_ - 1.5)*(Tvalue - T0_)/T0_;
    }

    scalar boundedPerturbationValue(const label dv, const scalar value) const
    {
        if (!limitPerturbations_) return value;
        const scalar magnitudeLimit =
            max(perturbationLimiter_, SMALL)*M0_[dv];
        const scalar positivityLower =
            -(1.0 - minDistributionFraction_)*M0_[dv];
        const scalar lower = max(-magnitudeLimit, positivityLower);
        const scalar upper = magnitudeLimit;

        return min(max(value, lower), upper);
    }

    void buildEquilibriumResponse()
    {
        // Discrete five-moment projection preserves the macro feedback moments.
        scalar matrix[5][5] = {};
        List<FixedList<scalar, 5>> basis(xi_.size());
        const scalar thermalSpeed = Foam::sqrt(theta0_);
        forAll(xi_, dv)
        {
            const vector c = (xi_[dv]-U0_)/thermalSpeed;
            basis[dv] = {1, c.x(), c.y(), c.z(), magSqr(c)-3};
            const scalar w = weights_[dv].value()*M0_[dv];
            for (label i=0; i<5; ++i)
                for (label j=0; j<5; ++j)
                    matrix[i][j] += w*basis[dv][i]*basis[dv][j];
        }
        equilibriumResponse_.setSize(xi_.size());
        for (label moment=0; moment<5; ++moment)
        {
            scalar rhs[5] = {}, coeff[5] = {};
            rhs[moment] = 1;
            if (!solveMomentSystem5(matrix, rhs, coeff))
                FatalErrorInFunction << "LBE velocity grid cannot represent five moments."
                    << exit(FatalError);
            forAll(xi_, dv)
            {
                scalar value = 0;
                for (label i=0; i<5; ++i) value += basis[dv][i]*coeff[i];
                equilibriumResponse_[dv][moment] = M0_[dv]*value;
            }
        }
    }

    scalar equilibriumValue
    (
        const label dv, const scalar rho, const vector& U, const scalar T
    ) const
    {
        const auto& response = equilibriumResponse_[dv];
        const vector momentum = rho0_*(U-U0_)/Foam::sqrt(theta0_);
        return response[0]*(rho-rho0_)
            + response[1]*momentum.x() + response[2]*momentum.y()
            + response[3]*momentum.z() + response[4]*3*rho0_*(T-T0_)/T0_;
    }

    bool isBGKCollision() const
    {
        return collisionModel_ == "BGK" || collisionModel_ == "bgk";
    }

    bool isShakhovCollision() const
    {
        return
            collisionModel_ == "Shakhov"
         || collisionModel_ == "shakhov"
         || collisionModel_ == "Shakov"
         || collisionModel_ == "shakov";
    }

    bool isESBGKCollision() const
    {
        return
            collisionModel_ == "ESBGK"
         || collisionModel_ == "esbgk"
         || collisionModel_ == "ES-BGK"
         || collisionModel_ == "es-bgk";
    }

    scalar relaxationEquilibriumValue(const label dv, const label celli) const
    {
        scalar value = equilibriumValue(dv, rho_[celli], U_[celli], T_[celli]);
        if (isBGKCollision())
        {
            return value;
        }
        const vector c0 = xi_[dv] - U0_;
        const scalar Pr = max(transport_.Pr().value(), SMALL);
        if (isShakhovCollision())
        {
            value += M0_[dv]*(1.0 - Pr)*(c0 & qKinetic_[celli])
                *(magSqr(c0)/theta0_ - 5.0)/(5.0*p0_*theta0_);
        }
        else if (isESBGKCollision())
        {
            const scalar nu = 1.0 - 1.0/Pr;
            value += M0_[dv]*nu*(c0 & (sigmaKinetic_[celli] & c0))
                /(2.0*p0_*theta0_);
        }
        return value;
    }

    tmp<volScalarField> linearizedEquilibrium
    (
        const label dv, const volScalarField& rhoField,
        const volVectorField& UField, const volScalarField& TField
    ) const
    {
        tmp<volScalarField> result
        (
            new volScalarField
            (
                IOobject("lbeEquilibrium", mesh_.time().timeName(), mesh_,
                         IOobject::NO_READ, IOobject::NO_WRITE, false),
                mesh_, dimensionedScalar("zero", gsisDimensions::dimDistribution, 0)
            )
        );
        forAll(rhoField, celli)
            result.ref().primitiveFieldRef()[celli] =
                equilibriumValue(dv, rhoField[celli], UField[celli], TField[celli]);
        forAll(result().boundaryField(), patchi)
            forAll(result().boundaryField()[patchi], facei)
                result.ref().boundaryFieldRef()[patchi][facei] = equilibriumValue
                (
                    dv, rhoField.boundaryField()[patchi][facei],
                    UField.boundaryField()[patchi][facei],
                    TField.boundaryField()[patchi][facei]
                );
        return result;
    }

    void boundPerturbationField(const label dv)
    {
        if (!limitPerturbations_) return;
        scalarField& cells = g_[dv].primitiveFieldRef();

        forAll(cells, celli)
        {
            cells[celli] = boundedPerturbationValue(dv, cells[celli]);
        }

        forAll(g_[dv].boundaryFieldRef(), patchi)
        {
            const fvPatch& patchMesh = mesh_.boundary()[patchi];

            if (patchMesh.type() == "empty" || patchMesh.coupled())
            {
                continue;
            }

            fvPatchScalarField& patch = g_[dv].boundaryFieldRef()[patchi];

            forAll(patch, facei)
            {
                patch[facei] = boundedPerturbationValue(dv, patch[facei]);
            }
        }
    }

    void correctPerturbationBoundaryConditions(const bool useMacroPrediction=false)
    {
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& patch = mesh_.boundary()[patchi];
            const bool wall = !kineticSymmetry(patch.type())
                && listedPatch(patch.name(), wallPatchNames_);
            const bool reservoir = listedPatch(patch.name(), farFieldPatchNames_);
            const bool symmetry=kineticSymmetry(patch.type());
            if (patch.type()=="empty" || patch.coupled() || (!wall && !reservoir && !symmetry))
                continue;

            const vectorField normals(patch.nf());
            forAll(patch, facei)
            {
                const label celli = patch.faceCells()[facei];
                scalarList values(xi_.size());
                forAll(values,dv) values[dv]=g_[dv][celli];
                if (useMacroPrediction && wall && wallTemperature_
                    && patchi<macroBoundaryFaces_.size() && !macroBoundaryFaces_[patchi].empty())
                {
                    const auto& face=macroBoundaryFaces_[patchi][facei];
                    if (!face.scattering.diffuse())
                        applyLinearThermalBoundary(patchi,facei,values,true,
                            wallTemperature_().boundaryField()[patchi][facei]);
                    else forAll(values,dv) if ((xi_[dv] & normals[facei])<0)
                            values[dv]=M0_[dv]*linearizedPerturbationFactor(dv,
                                wallDensity_().boundaryField()[patchi][facei],face.wallU,
                                wallTemperature_().boundaryField()[patchi][facei]);
                }
                else applyLinearThermalBoundary(patchi,facei,values);
                forAll(xi_, dv)
                {
                    auto& boundary =
                        refCast<mixedFvPatchScalarField>(g_[dv].boundaryFieldRef()[patchi]);
                    const scalar cn = xi_[dv] & normals[facei];
                    boundary.refValue()[facei] = values[dv];
                    boundary.refGrad()[facei] = 0;
                    boundary.valueFraction()[facei] = cn < 0 ? 1 : 0;
                }
            }
        }
        forAll(g_, dv) g_[dv].correctBoundaryConditions();
    }

    scalar maxDiscreteVelocityMagnitude() const
    {
        scalar maxXi = 0.0;

        forAll(xi_, dv)
        {
            maxXi = max(maxXi, mag(xi_[dv]));
        }

        return maxXi;
    }

    scalar maxMeshDeltaCoeff() const
    {
        const surfaceScalarField& deltaCoeffs = mesh_.deltaCoeffs();

        scalar maxCoeff = VSMALL;

        const scalarField& internalCoeffs = deltaCoeffs.primitiveField();

        forAll(internalCoeffs, facei)
        {
            maxCoeff = max(maxCoeff, internalCoeffs[facei]);
        }

        forAll(deltaCoeffs.boundaryField(), patchi)
        {
            if (mesh_.boundary()[patchi].type() == "empty")
            {
                continue;
            }

            if (deltaCoeffs.boundaryField()[patchi].size())
            {
                const fvsPatchScalarField& patchCoeffs =
                    deltaCoeffs.boundaryField()[patchi];

                forAll(patchCoeffs, facei)
                {
                    maxCoeff = max(maxCoeff, patchCoeffs[facei]);
                }
            }
        }

        reduce(maxCoeff, maxOp<scalar>());

        return max(maxCoeff, VSMALL);
    }

    scalar computeMaxLbeCourant() const
    {
        return streamingRate_*mesh_.time().deltaTValue();
    }

    // These objects depend on the velocity grid and reference state. Rebuild
    // the entire set together if either changes; cached collisions assume M0.
    void readVelocityBoundaryAndCreateFields()
    {
        readVelocitySpace();
        scalarList reflectionWeights(xi_.size());
        forAll(reflectionWeights,i) reflectionWeights[i]=weights_[i].value();
        reflection_.reset(new velocityReflection(xi_,reflectionWeights));
        buildReferenceMaxwellian();
        buildEquilibriumResponse();
        initialiseCollision(lbeProperties_);
        if (collisionOperator_ != "relaxation")
        {
            prepareLinearization(M0_);
            collisionWork_.setSize(xi_.size());
            collisionSources_.setSize(xi_.size());
            forAll(collisionSources_, dv)
                collisionSources_[dv].setSize(mesh_.nCells(), 0);
        }
        streamingRate_ = maxDiscreteVelocityMagnitude()*maxMeshDeltaCoeff();
        createPerturbationFields();
        Info<< "LBE: linearized Boltzmann, g=f-M0, collisionOperator="
            << collisionOperator_;
        if (collisionOperator_ == "relaxation")
        {
            Info<< ", collisionModel=" << collisionModel_;
        }
        Info<< ", velocities=" << xi_.size() << nl;
    }

    void createPerturbationFields()
    {
        g_.setSize(xi_.size());

        wordList patchTypes(mesh_.boundary().size(), "zeroGradient");
        wordList constraintTypes(mesh_.boundary().size(),word::null);

        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& patch = mesh_.boundary()[patchi];
            const word& patchName = patch.name();

            if (patch.type() == "empty")
            {
                patchTypes[patchi] = "empty";
            }
            else if (patch.coupled())
            {
                if (!refCast<const coupledPolyPatch>(patch.patch()).parallel())
                    FatalErrorInFunction << "LBE rotated periodic boundaries require "
                        << "velocity remapping; use a translational periodic mesh." << exit(FatalError);
                patchTypes[patchi] = patch.type();
            }
            else if
            (
                listedPatch(patchName, wallPatchNames_)
             || listedPatch(patchName, farFieldPatchNames_)
             || kineticSymmetry(patch.type())
            )
            {
                patchTypes[patchi] = "mixed";
                if (kineticSymmetry(patch.type())) constraintTypes[patchi]=patch.type();
            }
        }

        label restored = 0;
        forAll(xi_, dv)
        {
            IOobject fieldIO
            (
                word("lbe_g_" + name(dv)), mesh_.time().timeName(), mesh_,
                IOobject::READ_IF_PRESENT,
                writePerturbations_ ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
            );
            const bool haveField = fieldIO.typeHeaderOk<volScalarField>(true);
            g_.set
            (
                dv,
                new volScalarField
                (
                    fieldIO,
                    mesh_,
                    dimensionedScalar
                    (
                        "zeroPerturbation",
                        gsisDimensions::dimDistribution,
                        0.0
                    ),
                    patchTypes,
                    constraintTypes
                )
            );
            if (haveField) ++restored;
            else g_[dv] = linearizedEquilibrium(dv, rho_, U_, T_);
            g_[dv].oldTime();
        }

        if (restored && restored != xi_.size())
        {
            FatalErrorInFunction << "Incomplete lbe_g_* restart: " << restored
                << " of " << xi_.size() << " fields." << exit(FatalError);
        }
        Info<< "LBE perturbations restored: " << restored << '/' << xi_.size() << nl;

        correctPerturbationBoundaryConditions();
    }

    void updateMomentErrors
    (
        const volScalarField& rhoRef,
        const volVectorField& URef,
        const volScalarField& TRef
    )
    {
        momentErrorRho_ = rhoMoment_ - rhoRef;
        momentErrorMomentum_ = rhoMoment_*UMoment_ - rhoRef*URef;
        momentErrorEnergy_ =
            rhoMoment_*transport_.Cv()*TMoment_
          + 0.5*rhoMoment_*magSqr(UMoment_)
          - rhoRef*transport_.Cv()*TRef
          - 0.5*rhoRef*magSqr(URef);

        momentErrorRho_.correctBoundaryConditions();
        momentErrorMomentum_.correctBoundaryConditions();
        momentErrorEnergy_.correctBoundaryConditions();
    }

public:
    lbeKineticSolver
    (
        const fvMesh& mesh,
        volScalarField& rho,
        volVectorField& U,
        volScalarField& T,
        volScalarField& rhoE,
        const gsisTransportModel& transport,
        volSymmTensorField& sigmaKinetic,
        volVectorField& qKinetic,
        volScalarField& kineticBoundaryRho,
        volVectorField& kineticBoundaryU,
        volScalarField& kineticBoundaryT,
        volScalarField& kineticBoundaryP,
        volScalarField& momentErrorRho,
        volVectorField& momentErrorMomentum,
        volScalarField& momentErrorEnergy
    )
    :
        kineticSolverBase
        (
            mesh,
            rho,
            U,
            T,
            rhoE,
            transport,
            sigmaKinetic,
            qKinetic,
            kineticBoundaryRho,
            kineticBoundaryU,
            kineticBoundaryT,
            kineticBoundaryP,
            momentErrorRho,
            momentErrorMomentum,
            momentErrorEnergy
        ),
        lbeProperties_
        (
            IOobject
            (
                "LBEProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ_IF_MODIFIED,
                IOobject::NO_WRITE
            )
        ),
        referenceState_
        (
            IOobject
            (
                "LBEReferenceState", mesh.time().timeName(), "uniform", mesh,
                IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE
            )
        ),
        g_(),
        M0_(),
        writePerturbations_
        (
            lbeProperties_.lookupOrDefault<Switch>
            (
                "writePerturbations",
                false
            )
        ),
        useInitialAverages_(true),
        p0_(101325.0),
        rho0_(1.0),
        U0_(vector::zero),
        T0_(300.0),
        theta0_(1.0),
        minTemperature_
        (
            lbeProperties_.lookupOrDefault<scalar>
            (
                "minTemperature",
                VSMALL
            )
        ),
        minDistributionFraction_
        (
            lbeProperties_.lookupOrDefault<scalar>
            (
                "minDistributionFraction",
                1e-10
            )
        ),
        perturbationLimiter_
        (
            lbeProperties_.lookupOrDefault<scalar>
            (
                "perturbationLimiter",
                0.5
            )
        ),
        maxRecommendedCourant_
        (
            lbeProperties_.lookupOrDefault<scalar>
            (
                "maxRecommendedCourant",
                1.0
            )
        ),
        wallPatchNames_(),
        farFieldPatchNames_(),
        outletPatchNames_(),
        maxLbeCourant_(0.0),
        rhoMoment_
        (
            IOobject
            (
                "rhoKinetic",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            rho
        ),
        UMoment_
        (
            IOobject
            (
                "UKinetic",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            U
        ),
        TMoment_
        (
            IOobject
            (
                "TKinetic",
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::AUTO_WRITE
            ),
            T
        )
    {
        gsisCheckKeywords(lbeProperties_,
        {
            "collisionOperator", "collisionModel", "collisionScale",
            "collisionExponent", "fastSpectral", "tcheremissine",
            "velocitySpace", "boundaries", "referenceState",
            "cacheLinearizedCollision", "writePerturbations",
            "profileTimings", "limitPerturbations", "minTemperature",
            "minDistributionFraction", "perturbationLimiter",
            "maxRecommendedCourant"
        });
        collisionModel_ =
            lbeProperties_.lookupOrDefault<word>("collisionModel", "BGK");
        if
        (
            !isBGKCollision()
         && !isShakhovCollision()
         && !isESBGKCollision()
        )
        {
            FatalIOErrorInFunction(lbeProperties_)
                << "Unsupported LBE collisionModel=" << collisionModel_
                << ". Supported relaxation models are BGK, Shakhov and ESBGK."
                << exit(FatalIOError);
        }
        limitPerturbations_ =
            lbeProperties_.lookupOrDefault<Switch>("limitPerturbations", false);
        profileTimings_ =
            lbeProperties_.lookupOrDefault<Switch>("profileTimings", false);
        minDistributionFraction_ =
            min(max(minDistributionFraction_, scalar(0)), scalar(0.999999));
        perturbationLimiter_ = max(perturbationLimiter_, SMALL);
        maxRecommendedCourant_ = max(maxRecommendedCourant_, SMALL);

        readBoundaryControls();
        initialiseReferenceState();
        readVelocityBoundaryAndCreateFields();
        extractMoments();
    }

    word type() const override
    {
        return "LBE";
    }

    bool providesHighOrderMoments() const override
    {
        return true;
    }

    #include "lbeMacroBoundary.H"

    // Assemble L(M0)g explicitly, then solve implicit molecular streaming.
    // No quadratic perturbation collision Q(g,g) is included in this path.
    void advance() override
    {
        iterationStart_.setSize(g_.size());
        forAll(g_,dv) iterationStart_[dv]=g_[dv].primitiveField();

        correctPerturbationBoundaryConditions(wallPredictionPending_);
        maxLbeCourant_ = computeMaxLbeCourant();
        if (maxLbeCourant_ > maxRecommendedCourant_)
            WarningInFunction << "LBE molecular-velocity Courant number = "
                << maxLbeCourant_ << nl;

        if (collisionOperator_ != "relaxation")
        {
            gsisScopedTimer timer(profileTimings_, collisionSeconds_);
            for (label celli=0; celli<mesh_.nCells(); ++celli)
            {
                forAll(xi_, dv) collisionWork_[dv] = g_[dv][celli];
                const scalarField source(linearizedCollision(M0_, collisionWork_));
                forAll(xi_, dv) collisionSources_[dv][celli] = source[dv];
            }
        }

        gsisScopedTimer timer(profileTimings_, transportSeconds_);
        const scalar prScale =
            (collisionOperator_ == "relaxation" && isESBGKCollision())
          ? max(transport_.Pr().value(), SMALL) : scalar(1);
        const dimensionedScalar rate
        (
            "lbeReferenceRate", dimless/dimTime,
            collisionOperator_ == "relaxation"
              ? prScale*referenceCollisionRate_ : scalar(0)
        );
        volScalarField source
        (
            IOobject("lbeCollisionSource", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh_, dimensionedScalar("zero", gsisDimensions::dimDistribution/dimTime, 0)
        );
        surfaceScalarField xiPhi
        (
            IOobject("xiPhi", mesh_.time().timeName(), mesh_,
                     IOobject::NO_READ, IOobject::NO_WRITE, false),
            mesh_, dimensionedScalar("zero", dimVolume/dimTime, 0)
        );
        scalarField previous(mesh_.nCells());
        scalar maxChange = 0, maxValue = max(M0_);
        dictionary controls(g_[0].mesh().solverDict(g_[0].name()));
        controls.set("log", 0);

        forAll(xi_, dv)
        {
            previous = g_[dv].primitiveField();
            xiPhi = mesh_.Sf() & dimensionedVector("xi", dimVelocity, xi_[dv]);
            if (collisionOperator_ == "relaxation")
            {
                forAll(source, celli)
                {
                    source.primitiveFieldRef()[celli] =
                        rate.value()*relaxationEquilibriumValue(dv, celli);
                }
            }
            else
            {
                source.primitiveFieldRef() = collisionSources_[dv];
            }

            fvScalarMatrix equation
            (
                fvm::ddt(g_[dv]) + fvm::div(xiPhi, g_[dv])
              + fvm::Sp(rate, g_[dv])
             == source
            );
            equation.relax();
            equation.solve(controls);
            boundPerturbationField(dv);
            forAll(previous, celli)
            {
                maxChange = max(maxChange, mag(g_[dv][celli]-previous[celli]));
                maxValue = max(maxValue, mag(g_[dv][celli]));
            }
        }
        wallPredictionPending_=false;
        correctPerturbationBoundaryConditions();
        FixedList<scalar, 2> maxima{maxChange, maxValue};
        reduce(maxima, maxOp<scalar>());
        kineticResidual_ = maxima[0]/(maxima[1]+VSMALL);
        halfStepResidual_=kineticResidual_;
    }

    void extractMoments() override
    {
        gsisScopedTimer timer(profileTimings_, momentSeconds_);
        scalarField& drho = rhoMoment_.primitiveFieldRef();
        vectorField& momentum = UMoment_.primitiveFieldRef();
        scalarField& energy = TMoment_.primitiveFieldRef();
        symmTensorField& stress = sigmaKinetic_.primitiveFieldRef();
        vectorField& heat = qKinetic_.primitiveFieldRef();
        drho = 0;
        momentum = vector::zero;
        energy = 0;
        stress = symmTensor::zero;
        heat = vector::zero;

        // All moments are linear in g; the reference contributes analytically.
        forAll(xi_, dv)
        {
            const vector c = xi_[dv]-U0_;
            const scalar c2 = magSqr(c);
            const scalar weight = weights_[dv].value();
            const symmTensor stressWeight = dev(symm(sqr(c)));
            const vector heatWeight = 0.5*(c2-5*theta0_)*c;
            const scalarField& values = g_[dv].primitiveField();
            forAll(values, celli)
            {
                const scalar wg = weight*values[celli];
                drho[celli] += wg;
                momentum[celli] += wg*c;
                energy[celli] += wg*c2;
                stress[celli] += wg*stressWeight;
                heat[celli] += wg*heatWeight;
            }
        }
        scalarField& rhoValues = rho_.primitiveFieldRef();
        vectorField& UValues = U_.primitiveFieldRef();
        scalarField& TValues = T_.primitiveFieldRef();
        scalarField& eValues = rhoE_.primitiveFieldRef();
        const scalar e0 = rho0_*(1.5*theta0_+0.5*magSqr(U0_));
        forAll(drho, celli)
        {
            eValues[celli] = e0+0.5*energy[celli]+(U0_ & momentum[celli])
                +0.5*magSqr(U0_)*drho[celli];
            TValues[celli] = T0_+(energy[celli]-3*theta0_*drho[celli])
                /(3*rho0_*transport_.R().value());
            UValues[celli] = U0_+momentum[celli]/rho0_;
            rhoValues[celli] = rho0_+drho[celli];
        }
        rhoMoment_.primitiveFieldRef() = rhoValues;
        UMoment_.primitiveFieldRef() = UValues;
        TMoment_.primitiveFieldRef() = TValues;
        rho_.correctBoundaryConditions();
        U_.correctBoundaryConditions();
        T_.correctBoundaryConditions();
        rhoE_.correctBoundaryConditions();
        sigmaKinetic_.correctBoundaryConditions();
        qKinetic_.correctBoundaryConditions();
        resetMomentErrors();
    }

    void projectFromMacro
    (
        const volScalarField& rhoMacro, const volVectorField& UMacro,
        const volScalarField& TMacro, const scalar omegaProjection
    ) override
    {
        // Evaluate the final Eq. (39) prediction before changing the macro
        // state through moment extraction after projection.
        forAll(macroBoundaryFaces_,p) forAll(macroBoundaryFaces_[p],f)
        {
            dvmBoundaryFlux flux;
            macroBoundaryFlux(p,f,flux);
            const auto& face=macroBoundaryFaces_[p][f];
            if (face.wall && !face.specular && macroBoundaryUpdate_!="frozen")
            {
                auto& t=wallTemperature_().boundaryFieldRef()[p][f];
                auto& r=wallDensity_().boundaryFieldRef()[p][f];
                t=face.kineticState.temperature+omegaProjection*(t-face.kineticState.temperature);
                r=face.kineticState.density+omegaProjection*(r-face.kineticState.density);
                if (!std::isfinite(t) || !std::isfinite(r) || t<=0 || r<=0)
                    FatalErrorInFunction << "Nonpositive LBE Eq. (39) wall prediction."
                        << exit(FatalError);
            }
        }
        forAll(xi_, dv)
        {
            scalarField& values = g_[dv].primitiveFieldRef();
            forAll(values, celli)
                values[celli] += omegaProjection*
                (
                    equilibriumValue(dv, rhoMacro[celli], UMacro[celli], TMacro[celli])
                  - equilibriumValue(dv, rhoMoment_[celli], UMoment_[celli], TMoment_[celli])
                );
            boundPerturbationField(dv);
        }
        wallPredictionPending_=macroBoundaryUpdate_!="frozen";
        correctPerturbationBoundaryConditions(wallPredictionPending_);
        extractMoments();
        // Match DVM: convergence measures the complete kinetic+projection
        // outer map, while the half-step defect remains separately observable.
        if (iterationStart_.size()==g_.size())
        {
            scalar change=0,scale=max(M0_);
            forAll(g_,dv)
            {
                change=max(change,max(mag(g_[dv].primitiveField()-iterationStart_[dv])));
                scale=max(scale,max(mag(g_[dv].primitiveField())));
            }
            FixedList<scalar,2> maxima{change,scale};
            reduce(maxima,maxOp<scalar>());
            kineticResidual_=maxima[0]/(maxima[1]+VSMALL);
        }
    }

    void write() const override
    {
        if (profileTimings_)
        {
            FixedList<scalar, 3> seconds
                {collisionSeconds_, transportSeconds_, momentSeconds_};
            reduce(seconds, maxOp<scalar>());
            Info<< "LBE cumulative max-rank seconds: collision=" << seconds[0]
                << ", transport=" << seconds[1] << ", moments=" << seconds[2] << nl;
        }
        Info<< "LBE max Courant = " << maxLbeCourant_
            << ", halfStepChange = " << halfStepResidual_
            << ", outerChange = " << kineticResidual_
            << ", perturbationLimiter = " << perturbationLimiter_
            << ", maxRecommendedCourant = " << maxRecommendedCourant_
            << nl;
    }
};

}

#endif
