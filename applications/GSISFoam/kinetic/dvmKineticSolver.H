#ifndef dvmKineticSolver_H
#define dvmKineticSolver_H

#include "kineticSolverBase.H"
#include "DynamicList.H"
#include "discreteBoltzmannCollision.H"
#include "mathematicalConstants.H"
#include "gsisScopedTimer.H"
#include "dvmBoundaryCache.H"
#include "dvmVelocityGrid.H"
#include "../macro/macroWallLayer.H"
#include "gsisDVMPeriodicFvPatchScalarField.H"
#include "batchedDvmTransport.H"
#include <cmath>

namespace Foam
{

// Nonlinear mass distribution on a Cartesian velocity grid. One volume field
// per velocity preserves OpenFOAM transport, boundary and restart semantics.
class dvmKineticSolver
:
    public kineticSolverBase,
    private discreteBoltzmannCollision
{
    friend class dvmNumericsTest;

    struct macroBoundaryFace
    {
        label cell = -1;
        vector normal = vector::zero;
        scalar area = 0;
        bool wall = false;
        bool specular = false;
        wallScatteringParameters scattering;
        scalar normalEnergy=0, normalEquilibrium=0;
        vector wallU = vector::zero;
        scalar wallT = 1;
        word thermalType = "isothermal";
        scalar heatIntoGas = 0;
        dvmBoundaryFlux outgoing;
        dvmBoundaryFlux incoming;
        dvmBoundaryFlux equilibrium;
        dvmBoundaryFlux reflected;
        dvmDiffuseWallState kineticWall{0,0}, initialWall{0,0};
        mutable bool cached = false;
        mutable scalar cachedRho = 0, cachedT = 0;
        mutable vector cachedU = vector::zero, cachedQ = vector::zero;
        mutable symmTensor cachedSigma = symmTensor::zero;
        mutable dvmBoundaryFlux cachedFlux;
    };

    IOdictionary dvmProperties_;
    Switch batchedTransportEnabled_;
    autoPtr<batchedDvmTransport> batchedTransport_;
    word macroBoundaryUpdate_;
    List<List<macroBoundaryFace>> macroBoundaryFaces_;
    mutable scalar maxBoundaryIncrement_ = 0;
    symmTensorField relaxationStress_;
    vectorField relaxationHeatFlux_;
    List<scalarField> iterationStart_;
    boolList macroWallMask_;
    PtrList<volScalarField> f_;
    Switch writeDistributions_;
    Switch batchEquilibrium_;
    Switch fusedMoments_;
    Switch profileTimings_;
    double equilibriumSeconds_ = 0;
    double transportSeconds_ = 0;
    double boundarySeconds_ = 0;
    word collisionModel_;
    Switch boundCollisionEquilibrium_;
    Switch conservativeCollisionCorrection_;
    Switch collisionPositivityCorrection_;
    scalar minTemperature_;
    scalar minDistribution_;
    Switch conservativeProjectionCorrection_;
    scalar projectionSafetyFactor_;
    scalar projectionMomentTolerance_;
    scalar maxDvmCourant_;
    scalar maxProjectionMomentDrift_;
    label projectionLimitedEntries_;
    label projectionLimitedCells_;
    label projectionFailedCells_;

    volScalarField rhoMoment_;
    volVectorField UMoment_;
    volScalarField TMoment_;
    mutable List<scalarField> rhsSourcesCache_;
    mutable scalar cachedMaxMeshDeltaCoeff_ = -1.0;

    // Evaluate cell-local full collision sources from the current distribution.
    // Five-moment correction and positivity repair are separate operations.
    List<scalarField> calculateCollisionSources() const
    {
        const label nCells = mesh_.nCells();
        const label nDV = xi_.size();
        List<scalarField> sources(nDV);
        for (label dv = 0; dv < nDV; ++dv)
        {
            sources[dv].setSize(nCells, 0.0);
        }

        auto& pool = gsisThreadPool::instance();
        const label nThreads = pool.nThreads();
        labelList tPositivity(nThreads, 0);
        labelList tFailedCell(nThreads, -1);
        const scalar dt = mesh_.time().deltaTValue();
        const bool isTch = (collisionOperator_ == "tcheremissine");
        const bool doFsmCorr =
            (collisionOperator_ == "fastSpectral" && fastSpectralConservationCorrection_);

        pool.parallelFor
        (
            0, nCells, 1,
            [&](const label tid, const label c0, const label c1)
            {
                scalarList distribution(nDV, 0.0);
                scalarList trial(nDV, 0.0);
                for (label celli = c0; celli < c1; ++celli)
                {
                    if (tFailedCell[tid] >= 0) break;
                    for (label dv = 0; dv < nDV; ++dv)
                    {
                        distribution[dv] = f_[dv].primitiveField()[celli];
                    }

                    scalarField source = isTch
                      ? tcheremissineCollision(distribution)
                      : fastSpectralCollision(distribution);

                    if (doFsmCorr)
                    {
                        correctCollisionMoments(source);
                    }

                    bool needsRepair = false;
                    scalar rhoTrial = 0, energyTrial = 0;
                    vector momentumTrial(vector::zero);
                    for (label dv = 0; dv < nDV; ++dv)
                    {
                        trial[dv] = f_[dv].oldTime()[celli] + dt*source[dv];
                        needsRepair = needsRepair || trial[dv] < minDistribution_;
                        const scalar wf = weights_[dv].value()*trial[dv];
                        rhoTrial += wf;
                        momentumTrial += wf*xi_[dv];
                        energyTrial += wf*0.5*magSqr(xi_[dv]);
                    }
                    if (needsRepair && collisionPositivityCorrection_)
                    {
                        const vector velocity = momentumTrial/max(rhoTrial, VSMALL);
                        const scalar temperature =
                            (energyTrial/max(rhoTrial, VSMALL)-0.5*magSqr(velocity))
                           /transport_.Cv().value();
                        scalar error = GREAT;
                        label activations = 0;
                        if
                        (
                            !projectCellMoments
                            (
                                trial, rhoTrial, velocity, temperature,
                                activations, error
                            )
                        )
                        {
                            tFailedCell[tid] = celli;
                            break;
                        }
                        for (label dv = 0; dv < nDV; ++dv)
                        {
                            source[dv] = (trial[dv]-f_[dv].oldTime()[celli])/dt;
                        }
                        ++tPositivity[tid];
                    }

                    for (label dv = 0; dv < nDV; ++dv)
                    {
                        sources[dv][celli] = source[dv];
                    }
                }
            }
        );

        label positivityCells = 0;
        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (tFailedCell[tid] >= 0)
            {
                FatalErrorInFunction
                    << "Collision positivity repair is not realizable in "
                    << "cell " << tFailedCell[tid] << ". Reduce deltaT and check "
                    << "velocitySpace and collision scaling."
                    << exit(FatalError);
            }
            positivityCells += tPositivity[tid];
        }

        reduce(positivityCells, sumOp<label>());
        if (positivityCells)
        {
            Info<< "DVM collision positivity repair: " << positivityCells
                << " cells. Verify convergence with deltaT and velocity grid."
                << nl;
        }
        return sources;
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

    scalar esbgkRawValue
    (
        const vector& xiValue,
        const scalar rhoValue,
        const vector& UValue,
        const scalar Tvalue,
        const symmTensor& sigmaValue,
        bool& valid
    ) const
    {
        const scalar theta =
            max(transport_.R().value()*max(Tvalue, minTemperature_), VSMALL);
        const scalar rhoSafe = max(rhoValue, VSMALL);
        const scalar Pr = max(transport_.Pr().value(), SMALL);
        const scalar nu = 1.0 - 1.0/Pr;

        const scalar a00 = theta + nu*sigmaValue.xx()/rhoSafe;
        const scalar a01 =         nu*sigmaValue.xy()/rhoSafe;
        const scalar a02 =         nu*sigmaValue.xz()/rhoSafe;
        const scalar a11 = theta + nu*sigmaValue.yy()/rhoSafe;
        const scalar a12 =         nu*sigmaValue.yz()/rhoSafe;
        const scalar a22 = theta + nu*sigmaValue.zz()/rhoSafe;

        const scalar det2 = a00*a11 - a01*a01;
        const scalar det =
            a00*(a11*a22 - a12*a12)
          - a01*(a01*a22 - a12*a02)
          + a02*(a01*a12 - a11*a02);

        const scalar positiveTolerance = SMALL*sqr(theta)*theta;

        if
        (
            a00 <= SMALL*theta
         || det2 <= SMALL*sqr(theta)
         || det <= positiveTolerance
        )
        {
            valid = false;
            return Foam::exp(-magSqr(xiValue - UValue)/(2.0*theta));
        }

        const scalar inv00 = (a11*a22 - a12*a12)/det;
        const scalar inv01 = (a02*a12 - a01*a22)/det;
        const scalar inv02 = (a01*a12 - a02*a11)/det;
        const scalar inv11 = (a00*a22 - a02*a02)/det;
        const scalar inv12 = (a01*a02 - a00*a12)/det;
        const scalar inv22 = (a00*a11 - a01*a01)/det;

        const vector C = xiValue - UValue;
        const scalar quad =
            inv00*sqr(C.x())
          + 2.0*inv01*C.x()*C.y()
          + 2.0*inv02*C.x()*C.z()
          + inv11*sqr(C.y())
          + 2.0*inv12*C.y()*C.z()
          + inv22*sqr(C.z());

        if (quad < 0)
        {
            valid = false;
            return Foam::exp(-magSqr(C)/(2.0*theta));
        }

        return Foam::exp(-0.5*quad);
    }

    tmp<volScalarField> rawMaxwellian
    (
        const label dv,
        const volVectorField& UField,
        const volScalarField& TField
    ) const
    {
        const dimensionedVector xiDim("xi", dimVelocity, xi_[dv]);

        return exp
        (
          - magSqr(UField - xiDim)
           /(2.0*transport_.R()*TField)
        );
    }

    tmp<volScalarField> maxwellian
    (
        const label dv,
        const volScalarField& rhoField,
        const volVectorField& UField,
        const volScalarField& TField
    ) const
    {
        volScalarField denominator
        (
            IOobject
            (
                "dvmMaxwellianDenominator",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar
            (
                "smallDenominator",
                gsisDimensions::dimVelocityWeight,
                VSMALL
            )
        );

        forAll(xi_, i)
        {
            denominator += weights_[i]*rawMaxwellian(i, UField, TField);
        }

        return tmp<volScalarField>
        (
            new volScalarField
            (
                IOobject
                (
                    "dvmMaxwellian",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                rhoField*rawMaxwellian(dv, UField, TField)/denominator
            )
        );
    }

    tmp<volScalarField> collisionEquilibrium(const label dv) const
    {
        tmp<volScalarField> tEq(maxwellian(dv, rho_, U_, T_));

        if (isBGKCollision())
        {
            return tEq;
        }

        volScalarField& eq = tEq.ref();
        scalarField& eqCells = eq.primitiveFieldRef();

        const scalarField& rhoCells = rho_.primitiveField();
        const vectorField& UCells = U_.primitiveField();
        const scalarField& TCells = T_.primitiveField();

        if (isShakhovCollision())
        {
            const vectorField& qCells = relaxationHeatFlux_;
            const scalar Pr = max(transport_.Pr().value(), SMALL);

            forAll(eqCells, celli)
            {
                const scalar TSafe = max(TCells[celli], minTemperature_);
                const scalar theta =
                    max(transport_.R().value()*TSafe, VSMALL);
                const scalar pSafe = max(rhoCells[celli]*theta, VSMALL);
                const vector C = xi_[dv] - UCells[celli];
                const scalar correction =
                    1.0
                  + (1.0 - Pr)*(C & qCells[celli])
                   *(magSqr(C)/theta - 5.0)/(5.0*pSafe*theta);

                eqCells[celli] *= correction;

                if (boundCollisionEquilibrium_)
                {
                    eqCells[celli] = max(eqCells[celli], minDistribution_);
                }
            }

            eq.correctBoundaryConditions();
            return tEq;
        }

        if (isESBGKCollision())
        {
            const symmTensorField& sigmaCells = relaxationStress_;
            scalarField denominator(eqCells.size(), VSMALL);
            labelList validCells(eqCells.size(), 1);

            forAll(denominator, celli)
            {
                forAll(xi_, i)
                {
                    bool valid = true;
                    denominator[celli] +=
                        weights_[i].value()
                       *esbgkRawValue
                        (
                            xi_[i],
                            rhoCells[celli],
                            UCells[celli],
                            TCells[celli],
                            sigmaCells[celli],
                            valid
                        );

                    if (!valid)
                    {
                        validCells[celli] = 0;
                    }
                }
            }

            forAll(eqCells, celli)
            {
                if (!validCells[celli])
                {
                    continue;
                }

                bool valid = true;
                eqCells[celli] =
                    max(rhoCells[celli], VSMALL)
                   *esbgkRawValue
                    (
                        xi_[dv],
                        rhoCells[celli],
                        UCells[celli],
                        TCells[celli],
                        sigmaCells[celli],
                        valid
                    )
                   /denominator[celli];

                if (!valid)
                {
                    continue;
                }

                if (boundCollisionEquilibrium_)
                {
                    eqCells[celli] = max(eqCells[celli], minDistribution_);
                }
            }

            eq.correctBoundaryConditions();
            return tEq;
        }

        return tEq;
    }

    void batchedCollisionEquilibriaInto
    (
        const bool applyConservation,
        List<scalarField>& result,
        const scalarField* invTauPtr = nullptr
    ) const
    {
        const label nDV = xi_.size();
        const label nCells = rho_.size();
        if (result.size() != nDV) result.setSize(nDV);
        for (label dv = 0; dv < nDV; ++dv)
        {
            if (result[dv].size() != nCells) result[dv].setSize(nCells);
        }

        const scalar R = transport_.R().value();
        const scalar Pr = max(transport_.Pr().value(), SMALL);
        const bool isShakhov = isShakhovCollision();
        const bool isESBGK = isESBGKCollision();
        const label tileSize = 16;
        const label nTiles = (nCells + tileSize - 1)/tileSize;

        auto& pool = gsisThreadPool::instance();
        const label nThreads = pool.nThreads();
        List<List<scalarList>> tTile(nThreads);
        List<scalarList> tGaussian(nThreads);
        labelList tFailedCell(nThreads, -1);
        for (label tid = 0; tid < nThreads; ++tid)
        {
            tTile[tid].setSize(tileSize);
            for (label b = 0; b < tileSize; ++b) tTile[tid][b].setSize(nDV);
            if (isESBGK) tGaussian[tid].setSize(nDV);
        }

        pool.parallelFor
        (
            0, nTiles, 2,
            [&](const label tid, const label t0, const label t1)
            {
                List<scalarList>& tile = tTile[tid];
                scalarList& gaussian = tGaussian[tid];
                for (label tileIdx = t0; tileIdx < t1; ++tileIdx)
                {
                    if (tFailedCell[tid] >= 0) break;
                    const label c0 = tileIdx*tileSize;
                    const label bCount = min(tileSize, nCells - c0);
                    for (label b = 0; b < bCount; ++b)
                    {
                        const label celli = c0 + b;
                        scalarList& values = tile[b];
                        fillCellMaxwellian(rho_[celli], U_[celli], T_[celli], values);
                        const scalar theta = max(R*max(T_[celli], minTemperature_), VSMALL);
                        bool applyBound = isShakhov;
                        if (isShakhov)
                        {
                            const scalar pressure = max(rho_[celli]*theta, VSMALL);
                            const scalar invTheta = 1.0/theta;
                            const scalar coeff = (1.0 - Pr)/(5.0*pressure*theta);
                            const vector uCell = U_[celli];
                            const vector qCell = relaxationHeatFlux_[celli];
                            const scalar ux = uCell.x(), uy = uCell.y(), uz = uCell.z();
                            const scalar qx = qCell.x(), qy = qCell.y(), qz = qCell.z();
                            scalar* vPtr = values.data();
                            for (label dv = 0; dv < nDV; ++dv)
                            {
                                const vector& xiDv = xi_[dv];
                                const scalar cx = xiDv.x() - ux;
                                const scalar cy = xiDv.y() - uy;
                                const scalar cz = xiDv.z() - uz;
                                const scalar cDotQ = cx*qx + cy*qy + cz*qz;
                                const scalar c2 = cx*cx + cy*cy + cz*cz;
                                vPtr[dv] *= 1.0 + coeff*cDotQ*(c2*invTheta - 5.0);
                            }
                        }
                        else if (isESBGK)
                        {
                            scalar denominator = VSMALL;
                            bool validCell = true;
                            for (label dv = 0; dv < nDV; ++dv)
                            {
                                bool valid = true;
                                gaussian[dv] = esbgkRawValue
                                (
                                    xi_[dv], rho_[celli], U_[celli], T_[celli],
                                    relaxationStress_[celli], valid
                                );
                                denominator += weights_[dv].value()*gaussian[dv];
                                validCell = validCell && valid;
                            }
                            if (validCell)
                            {
                                const scalar scale = max(rho_[celli], VSMALL)/denominator;
                                for (label dv = 0; dv < nDV; ++dv) values[dv] = gaussian[dv]*scale;
                            }
                            applyBound = validCell;
                        }
                        if (boundCollisionEquilibrium_ && applyBound)
                        {
                            scalar* vPtr = values.data();
                            for (label dv = 0; dv < nDV; ++dv)
                            {
                                if (vPtr[dv] < minDistribution_) vPtr[dv] = minDistribution_;
                            }
                        }
                        if (applyConservation)
                        {
                            scalar error = GREAT;
                            label activations = 0;
                            if
                            (
                                !projectCellMoments
                                (
                                    values, rho_[celli], U_[celli], T_[celli],
                                    activations, error
                                )
                            )
                            {
                                tFailedCell[tid] = celli;
                                break;
                            }
                        }
                        if (invTauPtr)
                        {
                            const scalar itau = (*invTauPtr)[celli];
                            scalar* vPtr = values.data();
                            for (label dv = 0; dv < nDV; ++dv) vPtr[dv] *= itau;
                        }
                    }
                    if (tFailedCell[tid] >= 0) break;
                    for (label dv = 0; dv < nDV; ++dv)
                    {
                        scalar* dst = result[dv].data() + c0;
                        for (label b = 0; b < bCount; ++b)
                        {
                            dst[b] = tile[b][dv];
                        }
                    }
                }
            }
        );

        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (tFailedCell[tid] >= 0)
            {
                FatalErrorInFunction
                    << "Conservative relaxation equilibrium is not "
                    << "realizable in cell " << tFailedCell[tid]
                    << "; refine/expand velocitySpace." << exit(FatalError);
            }
        }
    }

    List<scalarField> batchedCollisionEquilibria(const bool applyConservation = false) const
    {
        List<scalarField> result;
        batchedCollisionEquilibriaInto(applyConservation, result);
        return result;
    }

    void fillCellMaxwellian
    (
        const scalar rhoValue,
        const vector& UValue,
        const scalar TValue,
        scalarList& values
    ) const
    {
        const label nDV = xi_.size();
        if (values.size() != nDV) values.setSize(nDV);

        const scalar TSafe = max(TValue, minTemperature_);
        const scalar theta = max(transport_.R().value()*TSafe, VSMALL);
        const scalar invTwoTheta = 0.5/theta;

        if (nXiPerDim_ > 0 && nDV == nXiPerDim_*nXiPerDim_*nXiPerDim_)
        {
            const label M = nXiPerDim_;
            const label M2 = M*M;
            scalar exStack[64], eyStack[64], ezStack[64];
            scalarList exDyn, eyDyn, ezDyn;
            scalar* ex = exStack;
            scalar* ey = eyStack;
            scalar* ez = ezStack;
            if (M > 64)
            {
                exDyn.setSize(M); eyDyn.setSize(M); ezDyn.setSize(M);
                ex = exDyn.data(); ey = eyDyn.data(); ez = ezDyn.data();
            }
            scalar sumEx = 0.0, sumEy = 0.0, sumEz = 0.0;
            for (label i = 0; i < M; ++i)
            {
                const scalar vx = std::exp(-sqr(xi_[i*M2].x() - UValue.x())*invTwoTheta);
                const scalar vy = std::exp(-sqr(xi_[i*M].y() - UValue.y())*invTwoTheta);
                const scalar vz = std::exp(-sqr(xi_[i].z() - UValue.z())*invTwoTheta);
                ex[i] = vx; sumEx += vx;
                ey[i] = vy; sumEy += vy;
                ez[i] = vz; sumEz += vz;
            }
            const scalar w0 = weights_[0].value();
            const scalar denominator = max(w0*sumEx*sumEy*sumEz, VSMALL);
            const scalar scale = max(rhoValue, VSMALL)/denominator;
            for (label i = 0; i < M; ++i) ex[i] *= scale;

            scalar* dst = values.data();
            label dv = 0;
            for (label i = 0; i < M; ++i)
            {
                const scalar xiE = ex[i];
                for (label j = 0; j < M; ++j)
                {
                    const scalar xyE = xiE*ey[j];
                    for (label k = 0; k < M; ++k)
                    {
                        dst[dv++] = xyE*ez[k];
                    }
                }
            }
        }
        else
        {
            scalar denominator = VSMALL;
            for (label dv = 0; dv < nDV; ++dv)
            {
                values[dv] = std::exp(-magSqr(xi_[dv] - UValue)*invTwoTheta);
                denominator += weights_[dv].value()*values[dv];
            }
            const scalar scale = max(rhoValue, VSMALL)/denominator;
            for (label dv = 0; dv < nDV; ++dv)
            {
                values[dv] *= scale;
            }
        }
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
        if (cachedMaxMeshDeltaCoeff_ > 0.0 && !mesh_.moving())
        {
            return cachedMaxMeshDeltaCoeff_;
        }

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

        cachedMaxMeshDeltaCoeff_ = max(maxCoeff, VSMALL);
        return cachedMaxMeshDeltaCoeff_;
    }

    scalar computeMaxDvmCourant() const
    {
        return
            maxDiscreteVelocityMagnitude()
           *mesh_.time().deltaTValue()
           *maxMeshDeltaCoeff();
    }

    // Match density, momentum and total energy on the finite velocity grid.
    // Negative candidates become fixed active-set entries; remaining velocities
    // absorb the moment correction. An unrealizable target returns false.
    bool projectCellMoments
    (
        scalarList& values,
        const scalar rhoTarget,
        const vector& UTarget,
        const scalar TTarget,
        label& activations,
        scalar& error
    ) const
    {
        if (rhoTarget <= 0 || TTarget < minTemperature_)
        {
            error = GREAT;
            return false;
        }
        const scalar thermalSpeed =
            Foam::sqrt(transport_.R().value()*TTarget);
        if (fusedMoments_)
        {
            const label nDV = xi_.size();
            const scalar invTh = 1.0/thermalSpeed;
            const scalar invRho = 1.0/rhoTarget;
            const scalar ux = UTarget.x(), uy = UTarget.y(), uz = UTarget.z();
            scalar r0 = 1.0, r1 = 0.0, r2 = 0.0, r3 = 0.0, r4 = 1.5;
            scalar* vPtr = values.data();
            for (label dv = 0; dv < nDV; ++dv)
            {
                scalar val = vPtr[dv];
                if (val < minDistribution_)
                {
                    val = minDistribution_;
                    vPtr[dv] = val;
                }
                const vector& xiDv = xi_[dv];
                const scalar cx = (xiDv.x() - ux)*invTh;
                const scalar cy = (xiDv.y() - uy)*invTh;
                const scalar cz = (xiDv.z() - uz)*invTh;
                const scalar wv = (weights_[dv].value()*invRho)*val;
                r0 -= wv;
                r1 -= wv*cx;
                r2 -= wv*cy;
                r3 -= wv*cz;
                r4 -= wv*(0.5*(cx*cx + cy*cy + cz*cz));
            }
            error = max
            (
                max(mag(r0), mag(r1)),
                max(max(mag(r2), mag(r3)), mag(r4)/1.5)
            );
            if (error <= projectionMomentTolerance_) return true;
        }
        scalarList reference;
        fillCellMaxwellian(rhoTarget, UTarget, TTarget, reference);
        List<FixedList<scalar, 5>> basis(xi_.size());
        List<bool> fixed(xi_.size(), false);
        forAll(xi_, dv)
        {
            const vector c = (xi_[dv] - UTarget)/thermalSpeed;
            basis[dv][0] = 1.0;
            basis[dv][1] = c.x();
            basis[dv][2] = c.y();
            basis[dv][3] = c.z();
            basis[dv][4] = 0.5*magSqr(c);
            reference[dv] = max(reference[dv], VSMALL);
            values[dv] = max(values[dv], minDistribution_);
        }
        // Scaled central invariants avoid an ill-conditioned dimensional matrix.
        const scalar target[5] = {1.0, 0.0, 0.0, 0.0, 1.5};
        for (label iter = 0; iter <= xi_.size() + 5; ++iter)
        {
            scalar rhs[5] = {1.0, 0.0, 0.0, 0.0, 1.5};
            scalar matrix[5][5] = {};
            forAll(xi_, dv)
            {
                const scalar w = weights_[dv].value()/rhoTarget;
                for (label a = 0; a < 5; ++a)
                {
                    rhs[a] -= w*basis[dv][a]*values[dv];
                    if (fixed[dv] || fusedMoments_) continue;
                    for (label b = a; b < 5; ++b)
                    {
                        matrix[a][b] +=
                            w*reference[dv]*basis[dv][a]*basis[dv][b];
                    }
                }
            }
            for (label a = 0; a < 5; ++a)
                for (label b = 0; b < a; ++b) matrix[a][b] = matrix[b][a];
            error = 0;
            for (label a = 0; a < 5; ++a)
            {
                error = max(error, mag(rhs[a])/max(target[a], scalar(1)));
            }
            if (error <= projectionMomentTolerance_) return true;

            if (fusedMoments_)
            {
                forAll(xi_, dv)
                {
                    if (fixed[dv]) continue;
                    const scalar w = weights_[dv].value()/rhoTarget;
                    for (label a=0; a<5; ++a)
                        for (label b=a; b<5; ++b)
                            matrix[a][b] += w*reference[dv]*basis[dv][a]*basis[dv][b];
                }
                for (label a=0; a<5; ++a)
                    for (label b=0; b<a; ++b) matrix[a][b] = matrix[b][a];
            }

            scalar coeffs[5] = {};
            if (!solveMomentSystem5(matrix, rhs, coeffs)) return false;
            scalarList correction(xi_.size(), 0.0);
            bool limited = false;
            forAll(xi_, dv)
            {
                if (fixed[dv]) continue;
                for (label a = 0; a < 5; ++a)
                {
                    correction[dv] += reference[dv]*coeffs[a]*basis[dv][a];
                }
                if (values[dv] + correction[dv] < minDistribution_)
                {
                    values[dv] = minDistribution_;
                    fixed[dv] = true;
                    limited = true;
                    ++activations;
                }
            }
            if (limited) continue;
            forAll(values, dv) values[dv] += correction[dv];
        }
        return false;
    }

    void conservativeProjectionCorrection
    (
        const volScalarField& rhoTarget,
        const volVectorField& UTarget,
        const volScalarField& TTarget
    )
    {
        forAll(rhoTarget, celli)
        {
            scalarList values(xi_.size());
            forAll(xi_, dv) values[dv] = f_[dv].primitiveField()[celli];
            scalar error = GREAT;
            if
            (
                !projectCellMoments
                (
                    values, rhoTarget[celli], UTarget[celli], TTarget[celli],
                    projectionLimitedEntries_, error
                )
            )
            {
                ++projectionFailedCells_;
                FatalErrorInFunction
                    << "Positive five-moment projection failed in cell "
                    << celli << ", normalized error=" << error
                    << ". Target moments may be unrealizable on this velocity "
                    << "grid. Expand/refine velocitySpace or reduce feedback."
                    << exit(FatalError);
            }
            maxProjectionMomentDrift_ = max(maxProjectionMomentDrift_, error);
            forAll(xi_, dv) f_[dv].primitiveFieldRef()[celli] = values[dv];
        }
        reduce(maxProjectionMomentDrift_, maxOp<scalar>());
    }

    void readVelocitySpace()
    {
        const dictionary& velocityDict =
            dvmProperties_.optionalSubDict("velocitySpace");

        if (velocityDict.lookupOrDefault<word>("quadrature","midpoint") != "midpoint")
            FatalIOErrorInFunction(dvmProperties_)
                << "Full collisions require midpoint velocity quadrature."
                << exit(FatalIOError);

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

        if
        (
            nXiPerDim < 3
         || xiMax.x() <= xiMin.x()
         || xiMax.y() <= xiMin.y()
         || xiMax.z() <= xiMin.z()
        )
        {
            FatalIOErrorInFunction(dvmProperties_)
                << "velocitySpace requires nXiPerDim >= 3 and xiMax > xiMin "
                << "in every direction." << exit(FatalIOError);
        }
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

        Info<< "DVM velocity space: " << nDV
            << " velocities, xiMin=" << xiMin
            << ", xiMax=" << xiMax
            << ", nXiPerDim=" << nXiPerDim << nl << endl;
    }

    void createDistributionFields()
    {
        f_.setSize(xi_.size());
        auto& cache=dvmBoundaryCache::New(mesh_);
        cache.configurePeriodic();

        wordList fPatchTypes(mesh_.boundary().size(), "gsisDVMDistribution");
        wordList constraintTypes(mesh_.boundary().size(),word::null);

        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& patch = mesh_.boundary()[patchi];

            if (patch.type() == "empty")
            {
                fPatchTypes[patchi] = "empty";
            }
            else if (patch.coupled())
            {
                fPatchTypes[patchi] = patch.type();
            }
            else if (kineticSymmetry(patch.type()))
                constraintTypes[patchi]=patch.type();
        }

        label nRead = 0;
        List<bool> readDistribution(xi_.size(), false);
        HashSet<word> existingFiles;
        bool useDirScan = false;
        if (Foam::fileHandler().type() == "uncollated")
        {
            const fileName dirPath = mesh_.time().timePath();
            if (Foam::isDir(dirPath))
            {
                const fileNameList files = Foam::readDir(dirPath, fileName::FILE);
                for (const fileName& fn : files)
                {
                    existingFiles.insert(fn.name());
                }
                useDirScan = true;
            }
        }
        forAll(xi_, dv)
        {
            const word fieldName("f_" + name(dv));
            if (!useDirScan || existingFiles.found(fieldName))
            {
                IOobject header
                (
                    fieldName, mesh_.time().timeName(), mesh_,
                    IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false
                );
                readDistribution[dv] = header.typeHeaderOk<volScalarField>(true);
            }
            nRead += readDistribution[dv];
            f_.set
            (
                dv,
                new volScalarField
                (
                    IOobject
                    (
                        fieldName,
                        mesh_.time().timeName(),
                        mesh_,
                        readDistribution[dv] ? IOobject::MUST_READ : IOobject::NO_READ,
                        writeDistributions_
                      ? IOobject::AUTO_WRITE
                      : IOobject::NO_WRITE
                    ),
                    mesh_,
                    dimensionedScalar
                    (
                        "zeroF",
                        gsisDimensions::dimDistribution,
                        0.0
                    ),
                    fPatchTypes,
                    constraintTypes
                )
            );
        }

        if (nRead && nRead != xi_.size())
        {
            FatalErrorInFunction
                << "Restart requires all " << xi_.size()
                << " distribution fields, but found " << nRead << '.'
                << exit(FatalError);
        }
        if (!nRead && mesh_.time().value() > 0)
        {
            FatalErrorInFunction
                << "DVM restart at nonzero time requires saved f_<index> "
                << "fields. Enable writeDistributions before the original run."
                << exit(FatalError);
        }

        if (!nRead && batchEquilibrium_)
        {
            gsisScopedTimer timer(profileTimings_, equilibriumSeconds_);
            const label nDV = xi_.size();
            const label nCells = rho_.size();
            const label tileSize = 16;
            const label nTiles = (nCells + tileSize - 1)/tileSize;
            auto& pool = gsisThreadPool::instance();
            const label nThreads = pool.nThreads();
            List<List<scalarList>> tTile(nThreads);
            for (label tid = 0; tid < nThreads; ++tid)
            {
                tTile[tid].setSize(tileSize);
                for (label b = 0; b < tileSize; ++b) tTile[tid][b].setSize(nDV);
            }
            pool.parallelFor
            (
                0, nTiles, 2,
                [&](const label tid, const label t0, const label t1)
                {
                    List<scalarList>& tile = tTile[tid];
                    for (label tileIdx = t0; tileIdx < t1; ++tileIdx)
                    {
                        const label c0 = tileIdx*tileSize;
                        const label bCount = min(tileSize, nCells - c0);
                        for (label b = 0; b < bCount; ++b)
                        {
                            const label celli = c0 + b;
                            fillCellMaxwellian(rho_[celli], U_[celli], T_[celli], tile[b]);
                        }
                        for (label dv = 0; dv < nDV; ++dv)
                        {
                            scalar* dst = f_[dv].primitiveFieldRef().data() + c0;
                            for (label b = 0; b < bCount; ++b) dst[b] = tile[b][dv];
                        }
                    }
                }
            );
        }
        else
        {
            gsisScopedTimer timer(profileTimings_, equilibriumSeconds_);
            forAll(xi_, dv)
            {
                if (!readDistribution[dv])
                    f_[dv] = maxwellian(dv, rho_, U_, T_);
            }
        }

        forAll(f_,dv) forAll(mesh_.boundary(),p)
            if (cache.rotated(p))
                f_[dv].boundaryFieldRef().set(p,new gsisDVMPeriodicFvPatchScalarField
                    (mesh_.boundary()[p],f_[dv].internalField()));
        if
        (
            batchedTransportEnabled_
         && !cache.hasRotated()
         && !mesh_.moving()
         && !mesh_.topoChanging()
        )
        {
            const scalar bTol =
                dvmProperties_.lookupOrDefault<scalar>("batchedTransportTolerance", 1e-10);
            const label bSweeps =
                dvmProperties_.lookupOrDefault<label>("batchedTransportMaxSweeps", 64);
            batchedTransport_.reset
            (
                new batchedDvmTransport(mesh_, xi_, bTol, bSweeps)
            );
        }
        correctDistributionBoundaryConditions();
    }

    void correctDistributionBoundaryConditions()
    {
        gsisScopedTimer timer(profileTimings_, boundarySeconds_);
        auto& cache = dvmBoundaryCache::New(mesh_);
        cache.synchronize(f_);
        cache.synchronizePeriodic(f_);
        if (batchedTransport_.valid() && !cache.hasRotated())
        {
            batchedTransport_->correctBoundariesCoalesced(f_, &cache);
            return;
        }
        forAll(xi_, dv)
        {
            f_[dv].correctBoundaryConditions();
        }
    }

    void checkTransportPositivity()
    {
        const label nCells = rho_.size();
        const label nDV = xi_.size();
        auto& pool = gsisThreadPool::instance();
        const label nThreads = pool.nThreads();
        List<boolList> tHasNeg(nThreads);
        labelList tAnyNeg(nThreads, 0);

        pool.parallelFor
        (
            0, nDV, 32,
            [&](const label tid, const label dv0, const label dv1)
            {
                const scalar floorVal = minDistribution_;
                for (label dv = dv0; dv < dv1; ++dv)
                {
                    const scalar* fPtr = f_[dv].primitiveField().cdata();
                    for (label c = 0; c < nCells; ++c)
                    {
                        if (fPtr[c] < floorVal)
                        {
                            if (!tAnyNeg[tid])
                            {
                                tHasNeg[tid].setSize(nCells, false);
                                tAnyNeg[tid] = 1;
                            }
                            tHasNeg[tid][c] = true;
                        }
                    }
                }
            }
        );

        bool anyNeg = false;
        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (tAnyNeg[tid])
            {
                anyNeg = true;
                break;
            }
        }
        if (!anyNeg) return;

        boolList hasNeg(nCells, false);
        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (!tAnyNeg[tid]) continue;
            const boolList& loc = tHasNeg[tid];
            for (label c = 0; c < nCells; ++c)
            {
                if (loc[c]) hasNeg[c] = true;
            }
        }

        scalarList values(nDV);
        for (label celli = 0; celli < nCells; ++celli)
        {
            if (!hasNeg[celli]) continue;
            scalar density = 0, energy = 0;
            vector momentum(vector::zero);
            for (label dv = 0; dv < nDV; ++dv)
            {
                values[dv] = f_[dv].primitiveField()[celli];
                const scalar wf = weights_[dv].value()*values[dv];
                density += wf;
                momentum += wf*xi_[dv];
                energy += wf*0.5*magSqr(xi_[dv]);
            }
            if
            (
                !collisionPositivityCorrection_
             || min(values) < -1e-10*max(max(values), VSMALL)
            )
            {
                FatalErrorInFunction
                    << "Negative DVM transport state in cell "
                    << celli << ". Reduce deltaT/check velocity resolution. "
                    << "Unconstrained clipping would destroy conservation."
                    << exit(FatalError);
            }
            const vector velocity = momentum/max(density, VSMALL);
            const scalar temperature =
                (energy/max(density, VSMALL)-0.5*magSqr(velocity))
               /transport_.Cv().value();
            scalar error = GREAT;
            label activations = 0;
            if
            (
                !projectCellMoments
                (
                    values, density, velocity, temperature,
                    activations, error
                )
            )
            {
                FatalErrorInFunction
                    << "Conservative roundoff repair failed in cell "
                    << celli << exit(FatalError);
            }
            for (label dv = 0; dv < nDV; ++dv) f_[dv].primitiveFieldRef()[celli] = values[dv];
        }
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
    dvmKineticSolver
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
        dvmProperties_
        (
            IOobject
            (
                "DVMProperties",
                mesh.time().constant(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::NO_WRITE
            )
        ),
        relaxationStress_(mesh.nCells(), symmTensor::zero),
        relaxationHeatFlux_(mesh.nCells(), vector::zero),
        iterationStart_(),
        f_(),
        writeDistributions_
        (
            dvmProperties_.lookupOrDefault<Switch>
            (
                "writeDistributions",
                false
            )
        ),
        collisionModel_
        (
            dvmProperties_.lookupOrDefault<word>
            (
                "collisionModel",
                "BGK"
            )
        ),
        boundCollisionEquilibrium_
        (
            dvmProperties_.lookupOrDefault<Switch>
            (
                "boundCollisionEquilibrium",
                true
            )
        ),
        conservativeCollisionCorrection_
        (
            dvmProperties_.lookupOrDefault<Switch>
            (
                "conservativeCollisionCorrection",
                true
            )
        ),
        collisionPositivityCorrection_
        (
            dvmProperties_.lookupOrDefault<Switch>
            (
                "collisionPositivityCorrection", true
            )
        ),
        minTemperature_
        (
            dvmProperties_.lookupOrDefault<scalar>
            (
                "minTemperature",
                VSMALL
            )
        ),
        minDistribution_
        (
            dvmProperties_.lookupOrDefault<scalar>
            (
                "minDistribution",
                0.0
            )
        ),
        conservativeProjectionCorrection_
        (
            dvmProperties_.lookupOrDefault<Switch>
            (
                "conservativeProjectionCorrection",
                true
            )
        ),
        projectionSafetyFactor_
        (
            dvmProperties_.lookupOrDefault<scalar>
            (
                "projectionSafetyFactor",
                0.95
            )
        ),
        projectionMomentTolerance_
        (
            dvmProperties_.lookupOrDefault<scalar>
            (
                "projectionMomentTolerance",
                1e-10
            )
        ),
        maxDvmCourant_(0.0),
        maxProjectionMomentDrift_(0.0),
        projectionLimitedEntries_(0),
        projectionLimitedCells_(0),
        projectionFailedCells_(0),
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
            rho,
            "calculated"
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
            U,
            "calculated"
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
            T,
            "calculated"
        )
    {
        gsisCheckKeywords(dvmProperties_,
        {
            "collisionOperator", "collisionModel", "collisionScale",
            "collisionExponent", "boundCollisionEquilibrium",
            "conservativeCollisionCorrection", "fastSpectral", "tcheremissine",
            "velocitySpace", "boundaries", "writeDistributions",
            "profileTimings", "batchEquilibrium", "fusedMoments",
            "batchedTransport", "batchedTransportTolerance", "batchedTransportMaxSweeps",
            "velocityThreads",
            "minTemperature", "minDistribution",
            "collisionPositivityCorrection", "conservativeProjectionCorrection",
            "projectionSafetyFactor", "projectionMomentTolerance"
        });
        batchEquilibrium_ =
            dvmProperties_.lookupOrDefault<Switch>("batchEquilibrium", true);
        fusedMoments_ =
            dvmProperties_.lookupOrDefault<Switch>("fusedMoments", true);
        batchedTransportEnabled_ =
            dvmProperties_.lookupOrDefault<Switch>("batchedTransport", true);
        if (dvmProperties_.found("velocityThreads"))
        {
            gsisThreadPool::instance().configure(dvmProperties_.get<label>("velocityThreads"));
        }
        if (gsisThreadPool::instance().nThreads() > 1)
        {
            Info<< "GSIS hybrid parallelism: " << max(Pstream::nProcs(), label(1))
                << " physical-space MPI rank(s) x "
                << gsisThreadPool::instance().nThreads()
                << " dynamic velocity/cell thread(s) per rank" << nl;
        }
        profileTimings_ =
            dvmProperties_.lookupOrDefault<Switch>("profileTimings", false);
        if
        (
            projectionMomentTolerance_ <= 0
         || minTemperature_ <= 0 || minDistribution_ < 0
         || projectionSafetyFactor_ <= 0 || projectionSafetyFactor_ > 1
        )
        {
            FatalIOErrorInFunction(dvmProperties_)
                << "Invalid projection tolerance, positivity floor, temperature "
                << "floor, or projection safety factor." << exit(FatalIOError);
        }

        if
        (
            !isBGKCollision()
         && !isShakhovCollision()
         && !isESBGKCollision()
        )
        {
            FatalIOErrorInFunction(dvmProperties_)
                << "Unsupported DVM collisionModel=" << collisionModel_
                << ". Supported relaxation models are BGK, Shakhov and ESBGK."
                << exit(FatalIOError);
        }

        dvmProperties_.set("boundaries",mergedBoundaryControls
            (mesh_,dvmProperties_.optionalSubDict("boundaries")));
        macroBoundaryUpdate_ = dvmProperties_.optionalSubDict("boundaries")
            .lookupOrDefault<word>("macroUpdate", "maxwellianIncrement");
        if
        (
            macroBoundaryUpdate_ != "frozen"
         && macroBoundaryUpdate_ != "maxwellianIncrement"
         && macroBoundaryUpdate_ != "grad13Increment"
        )
        {
            FatalIOErrorInFunction(dvmProperties_)
                << "boundaries.macroUpdate must be frozen, maxwellianIncrement "
                << "or grad13Increment (GBT)."
                << exit(FatalIOError);
        }

        readVelocitySpace();

        const IOdictionary wallDomainControls
        (
            IOobject("GSISProperties",mesh.time().constant(),mesh,
                     IOobject::MUST_READ,IOobject::NO_WRITE,false)
        );
        macroWallMask_=gsisMacroWallMask(mesh,wallDomainControls.subDict("GSIS")
            .lookupOrDefault<label>("macroWallLayers",0));

        initialiseCollision(dvmProperties_);
        if (collisionOperator_ == "relaxation")
        {
            Info<< "DVM: relaxation collisionModel=" << collisionModel_
                << ", implicit finite-volume relaxation transport." << nl;
        }
        else
        {
            Info<< "DVM: full collision operator=" << collisionOperator_
                << ", explicit collision time stepping. Calibrate collisionScale/KnPrime "
                << "to gasModel.muRef and the velocity units." << nl;
        }
        createDistributionFields();
        extractMoments();
    }

    word type() const override
    {
        return "DVM";
    }

    bool providesHighOrderMoments() const override
    {
        return true;
    }

    bool wantsMacroFeedback() const override
    {
        return true;
    }

    void beginMacroBoundaryUpdate() override
    {
        macroBoundaryFaces_.setSize(mesh_.boundary().size());
        maxBoundaryIncrement_ = 0;
        const dictionary& boundaries = dvmProperties_.optionalSubDict("boundaries");
        const wordList walls = boundaries.lookupOrDefault<wordList>
            ("wallPatches", wordList());
        const wordList farFields = boundaries.lookupOrDefault<wordList>
            ("farFieldPatches", wordList());
        const auto listed = [](const wordList& names, const word& name)
        {
            forAll(names, i) if (names[i] == name) return true;
            return false;
        };
        forAll(mesh_.boundary(), patchi)
        {
            macroBoundaryFaces_[patchi].clear();
            const fvPatch& patch = mesh_.boundary()[patchi];
            if (patch.coupled() || patch.type()=="empty") continue;
            const bool specular=kineticSymmetry(patch.type());
            const bool wall = !specular && (patch.type() == "wall" || listed(walls, patch.name()));
            if (!wall && !specular && !listed(farFields, patch.name())) continue;
            const auto& control=mesh_.lookupObject<IOdictionary>("GSISProperties").subDict("GSIS");
            if (!control.lookupOrDefault<Switch>("macroSolve",true)) continue;
            if
            (
                !specular &&
                (U_.boundaryField()[patchi].type() != "gsisKineticValue"
             || rho_.boundaryField()[patchi].type() != "gsisKineticValue"
             || T_.boundaryField()[patchi].type() != "gsisKineticValue"
             || mesh_.lookupObject<volScalarField>("p")
                .boundaryField()[patchi].type() != "gsisKineticValue")
            )
            {
                FatalErrorInFunction
                    << "Incremental macro boundaries require gsisKineticValue "
                    << "for rho, U, T and p on " << patch.name()
                    << exit(FatalError);
            }
            const vectorField n(patch.nf());
            macroBoundaryFaces_[patchi].setSize(patch.size());
            forAll(n, facei)
            {
                macroBoundaryFace& face = macroBoundaryFaces_[patchi][facei];
                face = macroBoundaryFace();
                face.cell = patch.faceCells()[facei];
                face.normal = n[facei];
                face.area = mesh_.magSf().boundaryField()[patchi][facei];
                face.wall = wall;
                face.specular=specular;
                if (wall)
                {
                    const dictionary& state =
                        boundaries.subDict("wallStates").subDict(patch.name());
                    face.scattering=wallScatteringParameters(state);
                    face.specular=face.scattering.specular();
                    if (!face.scattering.diffuse() && macroBoundaryUpdate_=="grad13Increment")
                        FatalErrorInFunction << "CLL requires maxwellianIncrement or frozen; "
                            << "the Grad-13 normal-energy response is not implemented." << exit(FatalError);
                    face.wallU = state.get<vector>("U");
                    face.wallT = state.get<scalar>("T");
                    face.thermalType = state.lookupOrDefault<word>
                        ("thermalType", "isothermal");
                    if (face.thermalType == "heatFlux")
                        face.heatIntoGas = state.get<scalar>("heatFlux");
                }
                forAll(xi_, dv)
                {
                    const scalar vn = xi_[dv] & face.normal;
                    const scalar wf = weights_[dv].value()*vn
                        *f_[dv].boundaryField()[patchi][facei];
                    dvmBoundaryFlux& half = vn > 0 ? face.outgoing : face.incoming;
                    half.mass += wf;
                    half.momentum += wf*xi_[dv];
                    half.energy += wf*0.5*magSqr(xi_[dv]);
                    if (vn>0) face.normalEnergy+=0.5*wf*vn*vn;
                }
                face.normalEquilibrium=equilibriumNormalEnergy(rho_[face.cell],U_[face.cell],
                    T_[face.cell],transport_.R().value(),face.normal);
                if (macroBoundaryUpdate_ == "grad13Increment")
                    face.equilibrium = dvmOutgoingGrad13Flux
                    (
                        rho_[face.cell], U_[face.cell], T_[face.cell],
                        transport_.R().value(), face.normal,
                        mesh_.lookupObject<volSymmTensorField>("sigmaTotal")[face.cell],
                        mesh_.lookupObject<volVectorField>("qTotal")[face.cell]
                    );
                else
                    face.equilibrium = dvmOutgoingMaxwellianFlux
                    (
                        rho_[face.cell], U_[face.cell], T_[face.cell],
                        transport_.R().value(), face.normal
                    );
                if (wall && !face.specular)
                {
                    face.kineticWall=dvmBoundaryCache::New(mesh_).wallState(patchi,facei);
                    if (!face.scattering.diffuse())
                    {
                        const scalar r=transport_.R().value();
                        const scalar t=face.thermalType=="isothermal" ? face.wallT
                          : cllWallTemperature(cllThermalNumerator(face.outgoing,
                                face.normalEnergy,face.wallU,face.scattering),
                                r*(face.scattering.alphaN+face.scattering.alphaT())*face.outgoing.mass,
                                face.heatIntoGas,face.wallT,minTemperature_);
                        face.initialWall={face.kineticWall.rho,t};
                        face.reflected=cllMacroIncoming(face.outgoing,face.normalEnergy,
                            U_[face.cell],T_[face.cell],face.wallU,t,r,face.normal,face.scattering);
                        continue;
                    }
                    face.reflected = dvmIncomingDiffuseFlux
                    (
                        face.outgoing, face.normal, face.wallU, face.wallT,
                        transport_.R().value(), face.thermalType, face.heatIntoGas
                    );
                    face.initialWall=dvmContinuousWallState(face.outgoing,face.wallT,
                        transport_.R().value(),face.thermalType,face.heatIntoGas);
                }
            }
        }
    }

    bool macroBoundaryFlux
    (
        const label patchi, const label facei, dvmBoundaryFlux& flux
    ) const override
    {
        if
        (
            patchi >= macroBoundaryFaces_.size()
         || macroBoundaryFaces_[patchi].empty()
        ) return false;
        const macroBoundaryFace& face = macroBoundaryFaces_[patchi][facei];
        if (macroBoundaryUpdate_=="frozen")
        {
            flux=(face.outgoing+face.incoming)*face.area;
            return true;
        }
        dvmBoundaryFlux predicted;
        symmTensor stress(symmTensor::zero);
        vector heat(vector::zero);
        const scalar density=rho_[face.cell], temperature=T_[face.cell];
        const vector velocity=U_[face.cell];
        if (macroBoundaryUpdate_ == "grad13Increment")
        {
            stress=mesh_.lookupObject<volSymmTensorField>("sigmaTotal")[face.cell];
            heat=mesh_.lookupObject<volVectorField>("qTotal")[face.cell];
        }
        if (face.cached && density==face.cachedRho && temperature==face.cachedT
            && velocity==face.cachedU && stress==face.cachedSigma && heat==face.cachedQ)
        {
            flux=face.cachedFlux;
            return true;
        }
        if (macroBoundaryUpdate_ == "grad13Increment")
            predicted=dvmOutgoingGrad13Flux
                (density,velocity,temperature,transport_.R().value(),face.normal,stress,heat);
        else
            predicted=dvmOutgoingMaxwellianFlux
                (density,velocity,temperature,transport_.R().value(),face.normal);
        // Anchor to the actual discrete kinetic flux. At zero macro increment
        // the exact DVM boundary is recovered, including non-Grad moments.
        const dvmBoundaryFlux outgoing=face.outgoing+predicted-face.equilibrium;
        dvmBoundaryFlux incoming = face.incoming;
        if (face.specular)
            incoming=incoming+reflectedHalfFlux(outgoing-face.outgoing,face.normal);
        else if (face.wall && !face.scattering.diffuse())
        {
            const scalar r=transport_.R().value();
            const scalar normalEnergy=face.normalEnergy
                +equilibriumNormalEnergy(density,velocity,temperature,r,face.normal)
                -face.normalEquilibrium;
            if (outgoing.mass<=0)
                FatalErrorInFunction << "Nonpositive CLL incident macro flux." << exit(FatalError);
            const scalar t=face.thermalType=="isothermal" ? face.wallT
                : cllWallTemperature(cllThermalNumerator(outgoing,normalEnergy,face.wallU,face.scattering),
                    r*(face.scattering.alphaN+face.scattering.alphaT())*outgoing.mass,
                    face.heatIntoGas,face.wallT,minTemperature_);
            incoming=incoming+cllMacroIncoming(outgoing,normalEnergy,velocity,temperature,
                face.wallU,t,r,face.normal,face.scattering)-face.reflected;
        }
        else if (face.wall)
            incoming = incoming+dvmIncomingDiffuseFlux
            (
                outgoing, face.normal, face.wallU, face.wallT,
                transport_.R().value(), face.thermalType, face.heatIntoGas
            )-face.reflected;
        flux = (outgoing+incoming)*face.area;
        face.cached=true;
        face.cachedRho=density; face.cachedT=temperature; face.cachedU=velocity;
        face.cachedSigma=stress; face.cachedQ=heat; face.cachedFlux=flux;
        const dvmBoundaryFlux baseline = face.outgoing+face.incoming;
        const dvmBoundaryFlux delta = outgoing+incoming-baseline;
        maxBoundaryIncrement_ = max
        (
            maxBoundaryIncrement_,
            max
            (
                mag(delta.mass)/max(mag(face.outgoing.mass), VSMALL),
                max
                (
                    mag(delta.momentum)/max(mag(face.outgoing.momentum), VSMALL),
                    mag(delta.energy)/max(mag(face.outgoing.energy), VSMALL)
                )
            )
        );
        return true;
    }

    // Freeze the explicit collision source for this molecular transport solve.
    // Implicit streaming does not remove the collision time-step restriction.
    void advance() override
    {

        correctDistributionBoundaryConditions();
        maxDvmCourant_ = computeMaxDvmCourant();
        if (dvmBoundaryCache::New(mesh_).hasRotated() && maxDvmCourant_>1)
            FatalErrorInFunction << "Rotated DVM periodic flux uses an explicit paired snapshot; "
                << "reduce deltaT until the DVM Courant number is <= 1"
                << exit(FatalError);
        iterationStart_.setSize(xi_.size());
        {
            auto& pool = gsisThreadPool::instance();
            pool.parallelFor
            (
                0, xi_.size(), 32,
                [&](const label, const label dv0, const label dv1)
                {
                    for (label dv = dv0; dv < dv1; ++dv)
                    {
                        iterationStart_[dv] = f_[dv].primitiveField();
                    }
                }
            );
        }
        {
            ITstream ddt(mesh_.schemes().ddtScheme("ddt(" + f_[0].name() + ")"));
            const bool isSteadyDdt = (word(ddt) == "steadyState");
            if (!isSteadyDdt || collisionOperator_ != "relaxation")
            {
                forAll(xi_, dv) f_[dv].oldTime();
            }
        }

        scalar maxChange = 0.0;
        scalar maxValue = VSMALL;

        const bool useBatchedTransport =
            type() == "DVM"
         && batchedTransport_.valid()
         && !dvmBoundaryCache::New(mesh_).hasRotated()
         && batchedTransport_->canUseForField(f_[0]);

        if (useBatchedTransport && collisionOperator_ == "relaxation" && batchEquilibrium_)
        {
            const scalarField& rIn = rho_.primitiveField();
            const scalarField& tIn = T_.primitiveField();
            const scalar rVal = transport_.R().value();
            const scalar prScale = isESBGKCollision()
                ? max(transport_.Pr().value(), SMALL) : scalar(1);
            scalarField invTau(mesh_.nCells());
            forAll(invTau, c)
            {
                const scalar pVal = max(rIn[c]*rVal*tIn[c]*prScale, VSMALL);
                const scalar tauVal = max(transport_.mu(tIn[c])/pVal, VSMALL);
                invTau[c] = 1.0/tauVal;
            }
            {
                gsisScopedTimer equilibriumTimer(profileTimings_, equilibriumSeconds_);
                batchedCollisionEquilibriaInto
                (
                    conservativeCollisionCorrection_,
                    rhsSourcesCache_,
                    &invTau
                );
            }
            FixedList<scalar, 2> maxima;
            {
                gsisScopedTimer timer(profileTimings_, transportSeconds_);
                maxima = batchedTransport_->solveAll(f_, rhsSourcesCache_, &invTau, iterationStart_);
            }
            maxChange = maxima[0];
            maxValue = maxima[1];
        }
        else
        {
            dictionary silentSolverControls(f_[0].mesh().solverDict(f_[0].name()));
            silentSolverControls.set("log", 0);

            volScalarField tau
            (
                IOobject
                (
                    "dvmTau",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE,
                    false
                ),
                mesh_,
                dimensionedScalar("oneTau", dimTime, 1.0)
            );
            List<scalarField> collisionSources;
            List<scalarField> equilibria;

            gsisScopedTimer equilibriumTimer(profileTimings_, equilibriumSeconds_);
            if (collisionOperator_ != "relaxation")
            {
                collisionSources = calculateCollisionSources();
            }
            else
            {
                const volScalarField pField(rho_*transport_.R()*T_);
                const scalar prScale = isESBGKCollision()
                    ? max(transport_.Pr().value(), SMALL) : scalar(1);
                tau = max
                (
                    transport_.mu(T_)
                   /max(pField*prScale, dimensionedScalar("smallP", dimPressure, VSMALL)),
                    dimensionedScalar("smallTau", dimTime, VSMALL)
                );
                if (batchEquilibrium_)
                {
                    equilibria = batchedCollisionEquilibria(conservativeCollisionCorrection_);
                }
                else if (conservativeCollisionCorrection_)
                {
                    equilibria.setSize(xi_.size());
                    forAll(xi_, dv)
                    {
                        const volScalarField eq(collisionEquilibrium(dv));
                        equilibria[dv] = eq.primitiveField();
                    }
                    for (label celli = 0; celli < rho_.size(); ++celli)
                    {
                        scalarList values(xi_.size());
                        forAll(xi_, dv) values[dv] = equilibria[dv][celli];
                        scalar error = GREAT;
                        label activations = 0;
                        if
                        (
                            !projectCellMoments
                            (
                                values, rho_[celli], U_[celli], T_[celli],
                                activations, error
                            )
                        )
                        {
                            FatalErrorInFunction
                                << "Conservative relaxation equilibrium is not "
                                << "realizable in cell " << celli
                                << "; refine/expand velocitySpace." << exit(FatalError);
                        }
                        forAll(xi_, dv) equilibria[dv][celli] = values[dv];
                    }
                }
            }
            equilibriumTimer.stop();

            if (useBatchedTransport)
            {
                List<scalarField> rhsSources;
                scalarField invTau;
                const scalarField* invTauPtr = nullptr;

                if (collisionOperator_ == "relaxation")
                {
                    invTau.setSize(mesh_.nCells());
                    const scalarField& tauCells = tau.primitiveField();
                    forAll(invTau, c)
                    {
                        if (tauCells[c] <= 0)
                            FatalErrorInFunction << "Nonpositive collision time" << exit(FatalError);
                        invTau[c] = 1.0/tauCells[c];
                    }
                    invTauPtr = &invTau;

                    if (batchEquilibrium_ || conservativeCollisionCorrection_)
                    {
                        rhsSources.transfer(equilibria);
                        auto& pool = gsisThreadPool::instance();
                        pool.parallelFor
                        (
                            0, xi_.size(), 32,
                            [&](const label, const label dv0, const label dv1)
                            {
                                for (label dv = dv0; dv < dv1; ++dv)
                                {
                                    scalarField& dst = rhsSources[dv];
                                    forAll(dst, c) dst[c] *= invTau[c];
                                }
                            }
                        );
                    }
                    else
                    {
                        rhsSources.setSize(xi_.size());
                        forAll(xi_, dv)
                        {
                            gsisScopedTimer timer(profileTimings_, equilibriumSeconds_);
                            const volScalarField eq(collisionEquilibrium(dv));
                            rhsSources[dv] = eq.primitiveField()*invTau;
                        }
                    }
                }
                else
                {
                    rhsSources.transfer(collisionSources);
                }

                FixedList<scalar, 2> maxima;
                {
                    gsisScopedTimer timer(profileTimings_, transportSeconds_);
                    maxima = batchedTransport_->solveAll(f_, rhsSources, invTauPtr, iterationStart_);
                }
                maxChange = maxima[0];
                maxValue = maxima[1];
            }
            else
            forAll(xi_, dv)
            {
                const scalarField fOld(f_[dv].primitiveField());

                {
                    const dimensionedVector xiDim("xi", dimVelocity, xi_[dv]);
                    surfaceScalarField xiPhi
                    (
                        IOobject("xiPhi",mesh_.time().timeName(),mesh_,
                                 IOobject::NO_READ,IOobject::NO_WRITE),
                        mesh_.Sf() & xiDim
                    );
                    if (collisionOperator_ == "relaxation")
                    {
                        volScalarField fEq
                        (
                            IOobject
                            (
                                "dvmCollisionEquilibrium",
                                mesh_.time().timeName(),
                                mesh_,
                                IOobject::NO_READ,
                                IOobject::NO_WRITE,
                                false
                            ),
                            mesh_,
                            dimensionedScalar("zero", gsisDimensions::dimDistribution, 0.0)
                        );
                        if (batchEquilibrium_ || conservativeCollisionCorrection_)
                        {
                            fEq.primitiveFieldRef() = equilibria[dv];
                        }
                        else
                        {
                            gsisScopedTimer eqTimer(profileTimings_, equilibriumSeconds_);
                            const volScalarField eq(collisionEquilibrium(dv));
                            fEq.primitiveFieldRef() = eq.primitiveField();
                        }
                        gsisScopedTimer timer(profileTimings_, transportSeconds_);
                        fvScalarMatrix fEqn
                        (
                            fvm::ddt(f_[dv])
                          + fvm::div(xiPhi, f_[dv])
                          + fvm::Sp(1.0/tau, f_[dv])
                         ==
                            fEq/tau
                        );
                        fEqn.relax();
                        fEqn.solve(silentSolverControls);
                    }
                    else
                    {
                        gsisScopedTimer timer(profileTimings_, transportSeconds_);
                        volScalarField collisionSource
                        (
                            IOobject
                            (
                                "dvmCollisionSource",
                                mesh_.time().timeName(),
                                mesh_,
                                IOobject::NO_READ,
                                IOobject::NO_WRITE
                            ),
                            mesh_,
                            dimensionedScalar
                            (
                                "zeroDvmCollisionSource",
                                gsisDimensions::dimDistribution/dimTime,
                                0.0
                            )
                        );

                        collisionSource.primitiveFieldRef() =
                            collisionSources[dv];

                        fvScalarMatrix fEqn
                        (
                            fvm::ddt(f_[dv])
                          + fvm::div(xiPhi, f_[dv])
                         ==
                            collisionSource
                        );

                        fEqn.relax();
                        fEqn.solve(silentSolverControls);
                    }
                }

                {
                    gsisScopedTimer timer(profileTimings_, boundarySeconds_);
                    dvmBoundaryCache::New(mesh_).changed(dv,fOld,f_[dv].primitiveField());
                    f_[dv].correctBoundaryConditions();
                }

                maxChange = max(maxChange, max(mag(f_[dv].primitiveField()-fOld)));
                maxValue = max(maxValue, max(mag(f_[dv].primitiveField())));
            }
        }

        checkTransportPositivity();
        dvmBoundaryCache::New(mesh_).clearWallPredictions();
        correctDistributionBoundaryConditions();

        FixedList<scalar,2> maxima{maxChange,maxValue};
        reduce(maxima,maxOp<scalar>());
        kineticResidual_ = maxima[0]/(maxima[1] + VSMALL);
    }

    // Use the same quadrature weights for mass, momentum, energy and HoTs.
    // Changing the velocity grid requires updating every moment consistently.
    void extractMomentsFields()
    {
        rhoMoment_ =
            dimensionedScalar("zeroRhoMoment", dimDensity, 0.0);

        volVectorField rhoUMoment
        (
            IOobject
            (
                "rhoUMoment",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedVector
            (
                "zeroRhoUMoment",
                gsisDimensions::dimMomentumDensity,
                vector::zero
            )
        );

        rhoE_ =
            dimensionedScalar
            (
                "zeroRhoEMoment",
                gsisDimensions::dimEnergyDensity,
                0.0
            );

        forAll(xi_, dv)
        {
            const dimensionedVector xiDim("xi", dimVelocity, xi_[dv]);

            rhoMoment_ += weights_[dv]*f_[dv];
            rhoUMoment += weights_[dv]*xiDim*f_[dv];
            rhoE_ += weights_[dv]*0.5*magSqr(xiDim)*f_[dv];
        }

        const volScalarField rhoSafe
        (
            IOobject
            (
                "rhoSafe",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            rhoMoment_ + dimensionedScalar("smallRho", dimDensity, VSMALL)
        );

        UMoment_ = rhoUMoment/rhoSafe;

        TMoment_ =
            max
            (
                (rhoE_/rhoSafe - 0.5*magSqr(UMoment_))/transport_.Cv(),
                dimensionedScalar("minTemperature", dimTemperature, minTemperature_)
            );

        rho_ = rhoMoment_;
        U_ = UMoment_;
        T_ = TMoment_;

        rho_.correctBoundaryConditions();
        U_.correctBoundaryConditions();
        T_.correctBoundaryConditions();
        rhoE_.correctBoundaryConditions();

        sigmaKinetic_ =
            dimensionedSymmTensor("zeroSigmaKinetic", dimPressure, symmTensor::zero);

        qKinetic_ =
            dimensionedVector
            (
                "zeroQKinetic",
                gsisDimensions::dimHeatFlux,
                vector::zero
            );

        forAll(xi_, dv)
        {
            const dimensionedVector xiDim("xi", dimVelocity, xi_[dv]);

            volVectorField C
            (
                IOobject
                (
                    "peculiarVelocity",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                xiDim - UMoment_
            );

            sigmaKinetic_ += weights_[dv]*f_[dv]*dev(symm(sqr(C)));
            qKinetic_ += weights_[dv]*0.5*magSqr(C)*C*f_[dv];
        }

        sigmaKinetic_.correctBoundaryConditions();
        qKinetic_.correctBoundaryConditions();
        relaxationStress_ = sigmaKinetic_.primitiveField();
        relaxationHeatFlux_ = qKinetic_.primitiveField();

        updateMomentErrors(rho_, U_, T_);
    }

    void extractMomentsFused()
    {
        const scalar cv = transport_.Cv().value();
        const scalar invCv = 1.0/cv;
        const label nDV = xi_.size();
        auto& pool = gsisThreadPool::instance();
        const label nThreads = pool.nThreads();

        const auto conserved = [&](scalarField& density, vectorField& velocity,
            scalarField& temperature, scalarField& energy, const label patch)
        {
            const label n = density.size();
            if (!n) return;
            const bool usePar = (nThreads > 1 && nDV >= 64 && (patch < 0 || n >= 64));
            if (!usePar)
            {
                density = 0.0;
                velocity = vector::zero;
                energy = 0.0;
                for (label dv = 0; dv < nDV; ++dv)
                {
                    const scalar* vPtr = (patch < 0
                        ? f_[dv].primitiveField()
                        : f_[dv].boundaryField()[patch]).cdata();
                    const scalar w = weights_[dv].value();
                    const vector& xiDv = xi_[dv];
                    const scalar wX = w*xiDv.x(), wY = w*xiDv.y(), wZ = w*xiDv.z();
                    const scalar wE = w*0.5*magSqr(xiDv);
                    for (label i = 0; i < n; ++i)
                    {
                        const scalar fv = vPtr[i];
                        density[i] += w*fv;
                        velocity[i].x() += wX*fv;
                        velocity[i].y() += wY*fv;
                        velocity[i].z() += wZ*fv;
                        energy[i] += wE*fv;
                    }
                }
            }
            else
            {
                List<scalarField> tRho(nThreads, scalarField(n, 0.0));
                List<vectorField> tMom(nThreads, vectorField(n, vector::zero));
                List<scalarField> tEng(nThreads, scalarField(n, 0.0));
                pool.parallelFor
                (
                    0, nDV, 32,
                    [&](const label tid, const label dv0, const label dv1)
                    {
                        scalar* rDst = tRho[tid].data();
                        vector* mDst = tMom[tid].data();
                        scalar* eDst = tEng[tid].data();
                        for (label dv = dv0; dv < dv1; ++dv)
                        {
                            const scalar* vPtr = (patch < 0
                                ? f_[dv].primitiveField()
                                : f_[dv].boundaryField()[patch]).cdata();
                            const scalar w = weights_[dv].value();
                            const vector& xiDv = xi_[dv];
                            const scalar wX = w*xiDv.x(), wY = w*xiDv.y(), wZ = w*xiDv.z();
                            const scalar wE = w*0.5*magSqr(xiDv);
                            for (label i = 0; i < n; ++i)
                            {
                                const scalar fv = vPtr[i];
                                rDst[i] += w*fv;
                                mDst[i].x() += wX*fv;
                                mDst[i].y() += wY*fv;
                                mDst[i].z() += wZ*fv;
                                eDst[i] += wE*fv;
                            }
                        }
                    }
                );
                density = tRho[0];
                velocity = tMom[0];
                energy = tEng[0];
                for (label tid = 1; tid < nThreads; ++tid)
                {
                    const scalar* rSrc = tRho[tid].cdata();
                    const vector* mSrc = tMom[tid].cdata();
                    const scalar* eSrc = tEng[tid].cdata();
                    for (label i = 0; i < n; ++i)
                    {
                        density[i] += rSrc[i];
                        velocity[i] += mSrc[i];
                        energy[i] += eSrc[i];
                    }
                }
            }
            for (label i = 0; i < n; ++i)
            {
                const scalar invSafe = 1.0/(density[i] + VSMALL);
                velocity[i] *= invSafe;
                temperature[i] = max
                (
                    (energy[i]*invSafe - 0.5*magSqr(velocity[i]))*invCv,
                    minTemperature_
                );
            }
        };
        conserved(rhoMoment_.primitiveFieldRef(), UMoment_.primitiveFieldRef(),
            TMoment_.primitiveFieldRef(), rhoE_.primitiveFieldRef(), -1);
        forAll(rhoMoment_.boundaryField(), p)
            conserved(rhoMoment_.boundaryFieldRef()[p], UMoment_.boundaryFieldRef()[p],
                TMoment_.boundaryFieldRef()[p], rhoE_.boundaryFieldRef()[p], p);

        rhoMoment_.correctLocalBoundaryConditions();
        UMoment_.correctLocalBoundaryConditions();
        TMoment_.correctLocalBoundaryConditions();
        rhoE_.correctLocalBoundaryConditions();

        rho_ = rhoMoment_;
        U_ = UMoment_;
        T_ = TMoment_;
        rho_.correctBoundaryConditions();
        U_.correctBoundaryConditions();
        T_.correctBoundaryConditions();
        rhoE_.correctBoundaryConditions();

        const auto central = [&](symmTensorField& stress, vectorField& heat,
            const vectorField& velocity, const label patch)
        {
            const label n = stress.size();
            if (!n) return;
            const bool usePar = (nThreads > 1 && nDV >= 64 && (patch < 0 || n >= 64));
            const vector* uPtr = velocity.cdata();
            constexpr scalar oneThird = scalar(1)/scalar(3);
            if (!usePar)
            {
                stress = symmTensor::zero;
                heat = vector::zero;
                for (label dv = 0; dv < nDV; ++dv)
                {
                    const scalar* vPtr = (patch < 0
                        ? f_[dv].primitiveField()
                        : f_[dv].boundaryField()[patch]).cdata();
                    const scalar w = weights_[dv].value();
                    const scalar x = xi_[dv].x(), y = xi_[dv].y(), z = xi_[dv].z();
                    for (label i = 0; i < n; ++i)
                    {
                        const scalar wf = w*vPtr[i];
                        const scalar cx = x - uPtr[i].x();
                        const scalar cy = y - uPtr[i].y();
                        const scalar cz = z - uPtr[i].z();
                        const scalar cx2 = cx*cx, cy2 = cy*cy, cz2 = cz*cz;
                        const scalar c2 = cx2 + cy2 + cz2;
                        const scalar third = oneThird*c2;
                        symmTensor& s = stress[i];
                        s.xx() += wf*(cx2 - third);
                        s.xy() += wf*(cx*cy);
                        s.xz() += wf*(cx*cz);
                        s.yy() += wf*(cy2 - third);
                        s.yz() += wf*(cy*cz);
                        s.zz() += wf*(cz2 - third);
                        const scalar qf = 0.5*wf*c2;
                        heat[i].x() += qf*cx;
                        heat[i].y() += qf*cy;
                        heat[i].z() += qf*cz;
                    }
                }
            }
            else
            {
                List<symmTensorField> tStress(nThreads, symmTensorField(n, symmTensor::zero));
                List<vectorField> tHeat(nThreads, vectorField(n, vector::zero));
                pool.parallelFor
                (
                    0, nDV, 32,
                    [&](const label tid, const label dv0, const label dv1)
                    {
                        symmTensor* sDst = tStress[tid].data();
                        vector* qDst = tHeat[tid].data();
                        for (label dv = dv0; dv < dv1; ++dv)
                        {
                            const scalar* vPtr = (patch < 0
                                ? f_[dv].primitiveField()
                                : f_[dv].boundaryField()[patch]).cdata();
                            const scalar w = weights_[dv].value();
                            const scalar x = xi_[dv].x(), y = xi_[dv].y(), z = xi_[dv].z();
                            for (label i = 0; i < n; ++i)
                            {
                                const scalar wf = w*vPtr[i];
                                const scalar cx = x - uPtr[i].x();
                                const scalar cy = y - uPtr[i].y();
                                const scalar cz = z - uPtr[i].z();
                                const scalar cx2 = cx*cx, cy2 = cy*cy, cz2 = cz*cz;
                                const scalar c2 = cx2 + cy2 + cz2;
                                const scalar third = oneThird*c2;
                                symmTensor& s = sDst[i];
                                s.xx() += wf*(cx2 - third);
                                s.xy() += wf*(cx*cy);
                                s.xz() += wf*(cx*cz);
                                s.yy() += wf*(cy2 - third);
                                s.yz() += wf*(cy*cz);
                                s.zz() += wf*(cz2 - third);
                                const scalar qf = 0.5*wf*c2;
                                qDst[i].x() += qf*cx;
                                qDst[i].y() += qf*cy;
                                qDst[i].z() += qf*cz;
                            }
                        }
                    }
                );
                stress = tStress[0];
                heat = tHeat[0];
                for (label tid = 1; tid < nThreads; ++tid)
                {
                    const symmTensor* sSrc = tStress[tid].cdata();
                    const vector* qSrc = tHeat[tid].cdata();
                    for (label i = 0; i < n; ++i)
                    {
                        stress[i] += sSrc[i];
                        heat[i] += qSrc[i];
                    }
                }
            }
        };
        central(sigmaKinetic_.primitiveFieldRef(), qKinetic_.primitiveFieldRef(),
            UMoment_.primitiveField(), -1);
        forAll(sigmaKinetic_.boundaryField(), p)
            central(sigmaKinetic_.boundaryFieldRef()[p], qKinetic_.boundaryFieldRef()[p],
                UMoment_.boundaryField()[p], p);
        sigmaKinetic_.correctBoundaryConditions();
        qKinetic_.correctBoundaryConditions();
        relaxationStress_ = sigmaKinetic_.primitiveField();
        relaxationHeatFlux_ = qKinetic_.primitiveField();
        updateMomentErrors(rho_, U_, T_);
    }

    void extractMoments() override
    {
        if (fusedMoments_) extractMomentsFused();
        else extractMomentsFields();
    }

    void updateKineticBoundaryFields() override
    {
        forAll(mesh_.boundary(), patchi)
        {
            kineticBoundaryRho_.boundaryFieldRef()[patchi] =
                rhoMoment_.boundaryField()[patchi];
            kineticBoundaryU_.boundaryFieldRef()[patchi] =
                UMoment_.boundaryField()[patchi];
            kineticBoundaryT_.boundaryFieldRef()[patchi] =
                TMoment_.boundaryField()[patchi];
            kineticBoundaryP_.boundaryFieldRef()[patchi] =
                kineticBoundaryRho_.boundaryField()[patchi]
               *transport_.R().value()
               *kineticBoundaryT_.boundaryField()[patchi];
        }

        rho_.correctBoundaryConditions();
        U_.correctBoundaryConditions();
        T_.correctBoundaryConditions();
        rhoE_ = rho_*transport_.Cv()*T_ + 0.5*rho_*magSqr(U_);
        rhoE_.correctBoundaryConditions();
    }

    // Retain the non-equilibrium residual while shifting the equilibrium part.
    // The final discrete moment projection repairs finite-grid quadrature error.
    void projectFromMacro
    (
        const volScalarField& rhoMacro,
        const volVectorField& UMacro,
        const volScalarField& TMacro,
        const scalar omegaProjection
    ) override
    {
        auto& boundaryCache=dvmBoundaryCache::New(mesh_);
        forAll(macroBoundaryFaces_,p) forAll(macroBoundaryFaces_[p],f)
        {
            const auto& face=macroBoundaryFaces_[p][f];
            if (!face.wall || face.specular || macroBoundaryUpdate_=="frozen") continue;
            const label c=face.cell;
            const auto equilibrium=macroBoundaryUpdate_=="grad13Increment"
              ? dvmOutgoingGrad13Flux(rhoMacro[c],UMacro[c],TMacro[c],
                  transport_.R().value(),face.normal,
                  mesh_.lookupObject<volSymmTensorField>("sigmaTotal")[c],
                  mesh_.lookupObject<volVectorField>("qTotal")[c])
              : dvmOutgoingMaxwellianFlux(rhoMacro[c],UMacro[c],TMacro[c],
                  transport_.R().value(),face.normal);
            dvmDiffuseWallState current;
            if (!face.scattering.diffuse())
            {
                const scalar r=transport_.R().value();
                const auto outgoing=face.outgoing+equilibrium-face.equilibrium;
                const scalar ne=face.normalEnergy+equilibriumNormalEnergy
                    (rhoMacro[c],UMacro[c],TMacro[c],r,face.normal)-face.normalEquilibrium;
                current={face.kineticWall.rho,
                    face.thermalType=="isothermal" ? face.wallT
                    : cllWallTemperature(cllThermalNumerator(outgoing,ne,face.wallU,face.scattering),
                        r*(face.scattering.alphaN+face.scattering.alphaT())*outgoing.mass,
                        face.heatIntoGas,face.wallT,minTemperature_)};
            }
            else current=dvmContinuousWallState
                (face.outgoing+equilibrium-face.equilibrium,face.wallT,
                 transport_.R().value(),face.thermalType,face.heatIntoGas);
            scalar wallWeight = macroWallMask_[c] ? scalar(0) : omegaProjection;
            const scalar dRhoWall=current.rho-face.initialWall.rho;
            const scalar dTWall=current.T-face.initialWall.T;
            scalar rhoWallPred=face.kineticWall.rho+wallWeight*dRhoWall;
            scalar TWallPred=face.kineticWall.T+wallWeight*dTWall;
            for (label trial=0; trial<30 && (!(rhoWallPred>0) || !(TWallPred>=minTemperature_)); ++trial)
            {
                wallWeight*=0.5;
                rhoWallPred=face.kineticWall.rho+wallWeight*dRhoWall;
                TWallPred=face.kineticWall.T+wallWeight*dTWall;
            }
            if (!(rhoWallPred>0) || !(TWallPred>=minTemperature_))
            {
                rhoWallPred=face.kineticWall.rho;
                TWallPred=face.kineticWall.T;
            }
            boundaryCache.storeWall(p,f,{rhoWallPred,TWallPred},true);
        }
        volScalarField rhoFeedback
        (
            IOobject
            (
                "rhoFeedback",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            rhoMoment_
        );

        volVectorField UFeedback
        (
            IOobject
            (
                "UFeedback",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            UMoment_
        );

        volScalarField TFeedback
        (
            IOobject
            (
                "TFeedback",
                mesh_.time().timeName(),
                mesh_,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            max
            (
                TMoment_,
                dimensionedScalar
                (
                    "minTemperature",
                    dimTemperature,
                    minTemperature_
                )
            )
        );

        projectionLimitedEntries_ = 0;
        projectionLimitedCells_ = 0;
        projectionFailedCells_ = 0;
        maxProjectionMomentDrift_ = 0.0;

        const scalarField& rhoFeedbackCells = rhoFeedback.primitiveField();
        const scalarField& rhoMomentCells = rhoMoment_.primitiveField();
        const vectorField& UMomentCells = UMoment_.primitiveField();
        const scalarField& TMomentCells = TMoment_.primitiveField();

        const label nDV = xi_.size();
        const label nCells = rhoFeedbackCells.size();
        const label tileSize = 16;
        const label nTiles = (nCells + tileSize - 1)/tileSize;
        auto& pool = gsisThreadPool::instance();
        const label nThreads = pool.nThreads();

        List<List<scalarList>> tTile(nThreads);
        List<scalarList> tMnew(nThreads), tMold(nThreads);
        List<scalarField> tWeight(nThreads, scalarField(tileSize, 0.0));
        labelList tLimEntries(nThreads, 0);
        labelList tLimCells(nThreads, 0);
        labelList tFailCell(nThreads, -1);
        scalarList tFailErr(nThreads, 0.0);
        scalarList tMaxDrift(nThreads, 0.0);
        for (label tid = 0; tid < nThreads; ++tid)
        {
            tTile[tid].setSize(tileSize);
            for (label b = 0; b < tileSize; ++b) tTile[tid][b].setSize(nDV);
            tMnew[tid].setSize(nDV);
            tMold[tid].setSize(nDV);
        }

        scalarField& rhoFbRef = rhoFeedback.primitiveFieldRef();
        vectorField& UFbRef = UFeedback.primitiveFieldRef();
        scalarField& TFbRef = TFeedback.primitiveFieldRef();
        const scalarField& rhoMacroCells = rhoMacro.primitiveField();
        const vectorField& UMacroCells = UMacro.primitiveField();
        const scalarField& TMacroCells = TMacro.primitiveField();
        const scalar cvVal = transport_.Cv().value();

        pool.parallelFor
        (
            0, nTiles, 2,
            [&](const label tid, const label t0, const label t1)
            {
                List<scalarList>& tile = tTile[tid];
                scalarList& Mnew = tMnew[tid];
                scalarList& Mold = tMold[tid];
                scalarField& tileWeight = tWeight[tid];
                label locLimEntries = 0;
                label locLimCells = 0;
                scalar locMaxDrift = 0.0;

                for (label tileIdx = t0; tileIdx < t1; ++tileIdx)
                {
                    if (tFailCell[tid] >= 0) break;
                    const label c0 = tileIdx*tileSize;
                    const label bCount = min(tileSize, nCells - c0);
                    bool anyActive = false;

                    for (label b = 0; b < bCount; ++b)
                    {
                        const label celli = c0 + b;
                        const scalar localWeight =
                            macroWallMask_[celli] ? scalar(0) : omegaProjection;
                        tileWeight[b] = localWeight;

                        rhoFbRef[celli] =
                            (1.0 - localWeight)*rhoMomentCells[celli]
                          + localWeight*rhoMacroCells[celli];

                        const scalar rhoNew = rhoFbRef[celli];
                        const vector momentumNew =
                            (1.0 - localWeight)*rhoMomentCells[celli]*UMomentCells[celli]
                          + localWeight*rhoMacroCells[celli]*UMacroCells[celli];
                        const scalar energyNew =
                            (1.0 - localWeight)*rhoMomentCells[celli]
                           *(cvVal*TMomentCells[celli] + 0.5*magSqr(UMomentCells[celli]))
                          + localWeight*rhoMacroCells[celli]
                           *(cvVal*TMacroCells[celli] + 0.5*magSqr(UMacroCells[celli]));
                        UFbRef[celli] = momentumNew/rhoNew;
                        TFbRef[celli] =
                            (energyNew/rhoNew - 0.5*magSqr(UFbRef[celli]))/cvVal;

                        if (localWeight != 0.0 || conservativeProjectionCorrection_)
                        {
                            anyActive = true;
                        }
                    }

                    if (!anyActive) continue;

                    for (label dv = 0; dv < nDV; ++dv)
                    {
                        const scalar* src = f_[dv].primitiveField().cdata() + c0;
                        for (label b = 0; b < bCount; ++b) tile[b][dv] = src[b];
                    }

                    for (label b = 0; b < bCount; ++b)
                    {
                        const label celli = c0 + b;
                        const scalar localWeight = tileWeight[b];
                        if (localWeight == 0.0 && !conservativeProjectionCorrection_)
                        {
                            continue;
                        }

                        scalarList& cellValues = tile[b];

                        if (localWeight != 0.0)
                        {
                            fillCellMaxwellian
                            (
                                rhoFbRef[celli], UFbRef[celli], TFbRef[celli], Mnew
                            );
                            fillCellMaxwellian
                            (
                                rhoMomentCells[celli], UMomentCells[celli], TMomentCells[celli], Mold
                            );

                            scalar limiter = 1.0;
                            for (label dv = 0; dv < nDV; ++dv)
                            {
                                const scalar fValue = cellValues[dv];
                                const scalar delta = Mnew[dv] - Mold[dv];
                                if (delta < 0.0 && fValue + delta < minDistribution_)
                                {
                                    const scalar localLimiter =
                                        projectionSafetyFactor_
                                       *max((fValue - minDistribution_)/(-delta), 0.0);
                                    limiter = min(limiter, min(max(localLimiter, 0.0), 1.0));
                                    ++locLimEntries;
                                }
                            }
                            if (limiter < 1.0 - SMALL) ++locLimCells;
                            for (label dv = 0; dv < nDV; ++dv)
                            {
                                cellValues[dv] += limiter*(Mnew[dv] - Mold[dv]);
                            }
                        }

                        if (conservativeProjectionCorrection_)
                        {
                            scalar error = GREAT;
                            if
                            (
                                !projectCellMoments
                                (
                                    cellValues,
                                    rhoFbRef[celli], UFbRef[celli], TFbRef[celli],
                                    locLimEntries, error
                                )
                            )
                            {
                                tFailCell[tid] = celli;
                                tFailErr[tid] = error;
                                break;
                            }
                            locMaxDrift = max(locMaxDrift, error);
                        }
                    }

                    if (tFailCell[tid] >= 0) break;

                    for (label dv = 0; dv < nDV; ++dv)
                    {
                        scalar* dst = f_[dv].primitiveFieldRef().data() + c0;
                        for (label b = 0; b < bCount; ++b) dst[b] = tile[b][dv];
                    }
                }
                tLimEntries[tid] = locLimEntries;
                tLimCells[tid] = locLimCells;
                tMaxDrift[tid] = locMaxDrift;
            }
        );

        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (tFailCell[tid] >= 0)
            {
                ++projectionFailedCells_;
                FatalErrorInFunction
                    << "Positive five-moment projection failed in cell "
                    << tFailCell[tid] << ", normalized error=" << tFailErr[tid]
                    << ". Target moments may be unrealizable on this velocity "
                    << "grid. Expand/refine velocitySpace or reduce feedback."
                    << exit(FatalError);
            }
            projectionLimitedEntries_ += tLimEntries[tid];
            projectionLimitedCells_ += tLimCells[tid];
            maxProjectionMomentDrift_ = max(maxProjectionMomentDrift_, tMaxDrift[tid]);
        }

        if (conservativeProjectionCorrection_)
        {
            reduce(maxProjectionMomentDrift_, maxOp<scalar>());
        }

        correctDistributionBoundaryConditions();
        extractMoments();

        if (iterationStart_.size() == xi_.size())
        {
            scalarList tCh(nThreads, 0.0), tSc(nThreads, VSMALL);
            pool.parallelFor
            (
                0, nDV, 32,
                [&](const label tid, const label dv0, const label dv1)
                {
                    scalar lc = tCh[tid], ls = tSc[tid];
                    for (label dv = dv0; dv < dv1; ++dv)
                    {
                        const scalar* fNow = f_[dv].primitiveField().cdata();
                        const scalar* fStart = iterationStart_[dv].cdata();
                        for (label c = 0; c < nCells; ++c)
                        {
                            const scalar ch = mag(fNow[c] - fStart[c]);
                            if (ch > lc) lc = ch;
                            const scalar av = mag(fNow[c]);
                            if (av > ls) ls = av;
                        }
                    }
                    tCh[tid] = lc;
                    tSc[tid] = ls;
                }
            );
            scalar change = 0, scale = VSMALL;
            for (label tid = 0; tid < nThreads; ++tid)
            {
                if (tCh[tid] > change) change = tCh[tid];
                if (tSc[tid] > scale) scale = tSc[tid];
            }
            FixedList<scalar,2> maxima{change,scale};
            reduce(maxima,maxOp<scalar>());
            kineticResidual_ = maxima[0]/maxima[1];
        }
        updateMomentErrors(rhoFeedback, UFeedback, TFeedback);
    }

    void write() const override
    {
        if (profileTimings_)
        {
            FixedList<scalar,3> low{equilibriumSeconds_,transportSeconds_,boundarySeconds_};
            auto high=low,total=low;
            reduce(low,minOp<scalar>()); reduce(high,maxOp<scalar>()); reduce(total,sumOp<scalar>());
            for (auto& value : total) value/=Pstream::nProcs();
            Info<< "DVM timing cumulative [s], rank min/mean/max (equilibrium,transport,boundary): "
                << low << ' ' << total << ' ' << high << nl;
        }
        scalar boundaryChange=maxBoundaryIncrement_;
        reduce(boundaryChange,maxOp<scalar>());
        FixedList<label,2> cells{projectionLimitedCells_,projectionFailedCells_};
        reduce(cells,sumOp<label>());
        Info<< "DVM max Courant = " << maxDvmCourant_ << nl
            << "DVM macro boundary update: " << macroBoundaryUpdate_
            << ", global max relative flux change=" << boundaryChange << nl
            << "DVM projection: max moment error=" << maxProjectionMomentDrift_
            << ", global limited cells=" << cells[0]
            << ", global failed cells=" << cells[1] << nl;
    }
};

}

#endif
