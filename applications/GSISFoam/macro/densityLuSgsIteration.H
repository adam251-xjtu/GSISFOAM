#ifndef densityLuSgsIteration_H
#define densityLuSgsIteration_H

#include "fvCFD.H"
#include "gaussGrad.H"
#include "transportModel.H"
#include "gsisThreadPool.H"
#include <cmath>

namespace Foam
{

// Conservative, matrix-free LU-SGS response to the unchanged FV residual.
// Rank-local triangular factors exchange coupled increments between refinements.
// Precomputes static face geometry and CSR lower/upper/all adjacency once for
// fixed meshes, eliminates per-sweep heap allocations, and parallelizes
// face/cell precompute, fused FV residual assembly, and positivity updates.
class densityLuSgsIteration
{
public:
    using state = FixedList<scalar,5>;

    static state eulerJacobianAction
    (
        scalar rho, const vector& U, scalar rhoE, scalar gamma,
        const vector& n, const state& dw
    )
    {
        const vector dm(dw[1],dw[2],dw[3]);
        const scalar un=U & n;
        const scalar dun=((dm & n)-un*dw[0])/rho;
        const scalar dp=(gamma-1)*(dw[4]-(U & dm)+0.5*magSqr(U)*dw[0]);
        const vector momentum=un*dm+rho*dun*U+dp*n;
        const scalar pressure=(gamma-1)*(rhoE-0.5*rho*magSqr(U));
        return {dm & n,momentum.x(),momentum.y(),momentum.z(),
                un*(dw[4]+dp)+(rhoE+pressure)*dun};
    }

private:
    struct csrNeighbor
    {
        label cell;
        label face;
        scalar halfAreaOverVol;
        scalar sign; // +1 if owner[face]==c, -1 if neighbour[face]==c
        vector normalOut;
    };

    struct coupledNeighbor
    {
        label patch;
        label localFace;
        label face;
        scalar halfAreaOverVol;
        vector normalOut;
    };

    const fvMesh& mesh_;
    const gsisTransportModel& transport_;
    scalar cfl_, relaxation_, minDensity_, minTemperature_;
    label sweeps_;
    wordList patchTypes_;
    labelList facePatch_, faceLocal_;
    boolList fixedCells_;
    bool gaussLinearDivSigma_;
    bool gaussLinearGrad_;
    mutable label limitedCount_ = 0;
    mutable scalar minLimitedStep_ = 1.0;

    // Precomputed static mesh geometry & CSR adjacency
    mutable bool geomBuilt_ = false;
    mutable scalarField faceArea_;
    mutable vectorField faceNormal_;
    mutable scalarField invVol_;
    mutable labelList nonEmptyPatches_;
    mutable List<scalarField> patchArea_;
    mutable List<vectorField> patchNormal_;
    mutable labelList lowerOffset_;
    mutable List<csrNeighbor> lowerAdj_;
    mutable labelList upperOffset_;
    mutable List<csrNeighbor> upperAdj_;
    mutable labelList coupledOffset_;
    mutable List<coupledNeighbor> coupledAdj_;

    // Reusable per-sweep scratch buffers (avoid per-sweep allocations)
    mutable scalarField cSound_;
    mutable scalarField nuCell_;
    mutable scalarField invRho_;
    mutable scalarField halfU2_;
    mutable scalarField rhoH_;
    mutable vectorField eVecCell_;
    mutable scalarField radius_;
    mutable scalarField diagonal_;
    mutable scalarField gammaFace_;
    mutable List<state> rhs_;
    mutable List<state> delta_;
    mutable List<state> forward_;
    mutable List<state> linearResidual_;
    mutable List<scalarField> ghostRho_;
    mutable List<scalarField> ghostE_;
    mutable List<vectorField> ghostU_;
    mutable List<scalarField> ghostDr_;
    mutable List<scalarField> ghostDe_;
    mutable List<vectorField> ghostDm_;
    mutable autoPtr<volScalarField> drPtr_;
    mutable autoPtr<volVectorField> dmPtr_;
    mutable autoPtr<volScalarField> dePtr_;
    mutable autoPtr<volTensorField> gradUPtr_;
    mutable autoPtr<volVectorField> gradTPtr_;

    void buildGeometry() const
    {
        const label count = mesh_.nCells();
        const label internal = mesh_.nInternalFaces();
        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();
        const vectorField& sf = mesh_.Sf().primitiveField();
        const scalarField& magSf = mesh_.magSf().primitiveField();
        const scalarField& volume = mesh_.V();

        faceArea_.setSize(internal);
        faceNormal_.setSize(internal);
        for (label f = 0; f < internal; ++f)
        {
            const scalar a = magSf[f];
            faceArea_[f] = a;
            faceNormal_[f] = a > VSMALL ? sf[f]/a : vector::zero;
        }

        invVol_.setSize(count);
        for (label c = 0; c < count; ++c)
        {
            invVol_[c] = 1.0/volume[c];
        }

        const label nPatches = mesh_.boundary().size();
        patchArea_.setSize(nPatches);
        patchNormal_.setSize(nPatches);
        DynamicList<label> activePatches(nPatches);
        forAll(mesh_.boundary(), p)
        {
            const fvPatch& patch = mesh_.boundary()[p];
            if (patch.type() == "empty") continue;
            activePatches.append(p);
            const scalarField& pMag = mesh_.magSf().boundaryField()[p];
            const vectorField& pSf = mesh_.Sf().boundaryField()[p];
            patchArea_[p] = pMag;
            patchNormal_[p].setSize(pMag.size());
            forAll(pMag, pf)
            {
                patchNormal_[p][pf] =
                    pMag[pf] > VSMALL ? pSf[pf]/pMag[pf] : vector::zero;
            }
        }
        nonEmptyPatches_.transfer(activePatches);

        labelList lowerCount(count, 0), upperCount(count, 0), coupledCount(count, 0);
        for (label f = 0; f < internal; ++f)
        {
            const label i = owner[f], j = neighbour[f];
            if (j < i)
            {
                ++lowerCount[i];
                ++upperCount[j];
            }
            else
            {
                ++upperCount[i];
                ++lowerCount[j];
            }
        }
        forAll(nonEmptyPatches_, idx)
        {
            const label p = nonEmptyPatches_[idx];
            const fvPatch& patch = mesh_.boundary()[p];
            if (!patch.coupled()) continue;
            const labelUList& fc = patch.faceCells();
            forAll(fc, pf)
            {
                ++coupledCount[fc[pf]];
            }
        }

        lowerOffset_.setSize(count + 1);
        upperOffset_.setSize(count + 1);
        coupledOffset_.setSize(count + 1);
        lowerOffset_[0] = 0;
        upperOffset_[0] = 0;
        coupledOffset_[0] = 0;
        for (label c = 0; c < count; ++c)
        {
            lowerOffset_[c + 1] = lowerOffset_[c] + lowerCount[c];
            upperOffset_[c + 1] = upperOffset_[c] + upperCount[c];
            coupledOffset_[c + 1] = coupledOffset_[c] + coupledCount[c];
        }

        lowerAdj_.setSize(lowerOffset_[count]);
        upperAdj_.setSize(upperOffset_[count]);
        coupledAdj_.setSize(coupledOffset_[count]);

        labelList lowerCursor(lowerOffset_);
        labelList upperCursor(upperOffset_);
        labelList coupledCursor(coupledOffset_);

        for (label f = 0; f < internal; ++f)
        {
            const label i = owner[f], j = neighbour[f];
            const scalar a = faceArea_[f];
            const vector& nf = faceNormal_[f];
            const csrNeighbor fromI{j, f, 0.5*a*invVol_[i], 1.0, nf};
            const csrNeighbor fromJ{i, f, 0.5*a*invVol_[j], -1.0, -nf};
            if (j < i)
            {
                lowerAdj_[lowerCursor[i]++] = fromI;
                upperAdj_[upperCursor[j]++] = fromJ;
            }
            else
            {
                upperAdj_[upperCursor[i]++] = fromI;
                lowerAdj_[lowerCursor[j]++] = fromJ;
            }
        }

        forAll(nonEmptyPatches_, idx)
        {
            const label p = nonEmptyPatches_[idx];
            const fvPatch& patch = mesh_.boundary()[p];
            if (!patch.coupled()) continue;
            const labelUList& fc = patch.faceCells();
            const label start = patch.start();
            forAll(fc, pf)
            {
                const label c = fc[pf];
                coupledAdj_[coupledCursor[c]++] =
                    coupledNeighbor
                    {
                        p, pf, start + pf,
                        0.5*patchArea_[p][pf]*invVol_[c],
                        patchNormal_[p][pf]
                    };
            }
        }

        cSound_.setSize(count);
        nuCell_.setSize(count);
        invRho_.setSize(count);
        halfU2_.setSize(count);
        rhoH_.setSize(count);
        eVecCell_.setSize(count);
        radius_.setSize(count);
        diagonal_.setSize(count);
        gammaFace_.setSize(mesh_.nFaces(), 0.0);
        rhs_.setSize(count);
        forward_.setSize(count);
        if (sweeps_ > 1)
        {
            delta_.setSize(count);
            linearResidual_.setSize(count);
            ghostDr_.setSize(nPatches);
            ghostDe_.setSize(nPatches);
            ghostDm_.setSize(nPatches);
        }
        ghostRho_.setSize(nPatches);
        ghostE_.setSize(nPatches);
        ghostU_.setSize(nPatches);
        geomBuilt_ = true;
    }

    inline state offDiagonalInternal
    (
        const csrNeighbor& nb,
        const vectorField& U,
        const scalar gammaMinusOne,
        const state& dw
    ) const
    {
        const label j = nb.cell;
        const vector& Uj = U[j];
        const vector& n = nb.normalOut;
        const vector dm(dw[1], dw[2], dw[3]);
        const scalar dmDotN = dm & n;
        const scalar un = Uj & n;
        const scalar dun = (dmDotN - un*dw[0])*invRho_[j];
        const scalar dp = gammaMinusOne*(dw[4] - (Uj & dm) + halfU2_[j]*dw[0]);
        const scalar rhoDun = dmDotN - un*dw[0];
        const scalar scale = nb.halfAreaOverVol;
        const scalar gf = gammaFace_[nb.face];
        return
        {
            scale*(dmDotN - gf*dw[0]),
            scale*(un*dm.x() + rhoDun*Uj.x() + dp*n.x() - gf*dw[1]),
            scale*(un*dm.y() + rhoDun*Uj.y() + dp*n.y() - gf*dw[2]),
            scale*(un*dm.z() + rhoDun*Uj.z() + dp*n.z() - gf*dw[3]),
            scale*(un*(dw[4] + dp) + rhoH_[j]*dun - gf*dw[4])
        };
    }

    void runSweepsAndUpdate
    (
        volScalarField& rho, volVectorField& U, volScalarField& T,
        volScalarField& rhoE,
        const scalarField* muCellsPtr,
        const scalarField* timeDiagPtr,
        bool solveMass, bool solveMomentum, bool solveEnergy
    ) const
    {
        const scalar CvVal = transport_.Cv().value();
        const scalar RVal = transport_.R().value();
        const scalar gamma = transport_.Cp().value()/CvVal;
        const scalar gammaMinusOne = gamma - 1.0;
        const scalar gammaR = gamma*RVal;
        const scalar prFactor = max(scalar(1), gamma/transport_.Pr().value());
        const scalar invCv = 1.0/CvVal;

        const label count = mesh_.nCells();
        const label internal = mesh_.nInternalFaces();
        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();
        const scalarField& deltaCoeffs = mesh_.deltaCoeffs().primitiveField();

        scalarField& rhoIn = rho.primitiveFieldRef();
        vectorField& UIn = U.primitiveFieldRef();
        scalarField& TIn = T.primitiveFieldRef();
        scalarField& rhoEIn = rhoE.primitiveFieldRef();

        auto& pool = gsisThreadPool::instance();
        const bool useThreads = (pool.nThreads() > 1 && count >= 2048);

        // 1. Precompute per-cell sound speed, kinematic viscosity, and Jacobian scalars
        const auto prepCells = [&](const label c0, const label c1)
        {
            for (label c = c0; c < c1; ++c)
            {
                const scalar r = rhoIn[c];
                const scalar t = TIn[c];
                const scalar ir = 1.0/r;
                const scalar hU2 = 0.5*magSqr(UIn[c]);
                const scalar e = rhoEIn[c];
                const scalar muVal =
                    muCellsPtr ? (*muCellsPtr)[c] : transport_.mu(t);
                invRho_[c] = ir;
                halfU2_[c] = hU2;
                rhoH_[c] = e + gammaMinusOne*(e - r*hU2);
                cSound_[c] = std::sqrt(gammaR*t);
                nuCell_[c] = (muVal*ir)*prFactor;
                radius_[c] = 0.0;
            }
        };
        if (useThreads)
        {
            pool.parallelFor
            (
                0, count, 1024,
                [&](const label, const label c0, const label c1)
                {
                    prepCells(c0, c1);
                }
            );
        }
        else
        {
            prepCells(0, count);
        }

        // 2. Internal face spectral radius gammaFace[f]
        const auto evalGammaInt = [&](const label f0, const label f1)
        {
            for (label f = f0; f < f1; ++f)
            {
                const label i = owner[f], j = neighbour[f];
                const vector& n = faceNormal_[f];
                const scalar spI = mag(UIn[i] & n) + cSound_[i];
                const scalar spJ = mag(UIn[j] & n) + cSound_[j];
                gammaFace_[f] =
                    max(spI, spJ) + 2.0*max(nuCell_[i], nuCell_[j])*deltaCoeffs[f];
            }
        };
        if (pool.nThreads() > 1 && internal >= 2048)
        {
            pool.parallelFor
            (
                0, internal, 2048,
                [&](const label, const label f0, const label f1)
                {
                    evalGammaInt(f0, f1);
                }
            );
        }
        else
        {
            evalGammaInt(0, internal);
        }

        // Accumulate internal-face radius per cell via CSR (race-free in parallel)
        const auto accumRadius = [&](const label c0, const label c1)
        {
            for (label c = c0; c < c1; ++c)
            {
                scalar rSum = 0.0;
                for (label k = lowerOffset_[c]; k < lowerOffset_[c + 1]; ++k)
                {
                    const csrNeighbor& nb = lowerAdj_[k];
                    rSum += gammaFace_[nb.face]*2.0*nb.halfAreaOverVol;
                }
                for (label k = upperOffset_[c]; k < upperOffset_[c + 1]; ++k)
                {
                    const csrNeighbor& nb = upperAdj_[k];
                    rSum += gammaFace_[nb.face]*2.0*nb.halfAreaOverVol;
                }
                radius_[c] = rSum;
            }
        };
        if (useThreads)
        {
            pool.parallelFor
            (
                0, count, 1024,
                [&](const label, const label c0, const label c1)
                {
                    accumRadius(c0, c1);
                }
            );
        }
        else
        {
            accumRadius(0, count);
        }

        // 3. Boundary patches spectral radius (MPI coupled patchNeighbourField on main thread)
        forAll(nonEmptyPatches_, idx)
        {
            const label p = nonEmptyPatches_[idx];
            const fvPatch& patch = mesh_.boundary()[p];
            const bool isCoupled = patch.coupled();
            if (isCoupled)
            {
                ghostRho_[p] = rho.boundaryField()[p].patchNeighbourField();
                ghostU_[p] = U.boundaryField()[p].patchNeighbourField();
                ghostE_[p] = rhoE.boundaryField()[p].patchNeighbourField();
            }
            const vectorField& normals = patchNormal_[p];
            const scalarField& areas = patchArea_[p];
            const labelUList& fc = patch.faceCells();
            const label start = patch.start();
            const scalarField* pdcPtr =
                isCoupled ? &mesh_.deltaCoeffs().boundaryField()[p] : nullptr;

            forAll(fc, pf)
            {
                const label f = start + pf;
                const label i = fc[pf];
                scalar speed = mag(UIn[i] & normals[pf]) + cSound_[i];
                if (isCoupled)
                {
                    const scalar density = ghostRho_[p][pf];
                    const vector& velocity = ghostU_[p][pf];
                    const scalar temperature =
                        (ghostE_[p][pf]/density - 0.5*magSqr(velocity))*invCv;
                    speed = max
                    (
                        speed,
                        mag(velocity & normals[pf]) + std::sqrt(gammaR*temperature)
                    );
                    const scalar nuGhost =
                        (transport_.mu(temperature)/density)*prFactor;
                    gammaFace_[f] =
                        speed + 2.0*max(nuCell_[i], nuGhost)*(*pdcPtr)[pf];
                }
                else
                {
                    // Non-coupled kinetic boundaries use molecular half-range flux
                    // increments (O(sqrt(RT))), not continuum viscous wall stencils.
                    gammaFace_[f] = speed;
                }
                radius_[i] += gammaFace_[f]*areas[pf]*invVol_[i];
            }
        }

        const scalar diagCoeff = 0.5 + 1.0/cfl_;
        if (timeDiagPtr)
        {
            const scalarField& td = *timeDiagPtr;
            for (label c = 0; c < count; ++c)
            {
                diagonal_[c] = td[c] + diagCoeff*radius_[c];
            }
        }
        else
        {
            for (label c = 0; c < count; ++c)
            {
                diagonal_[c] = diagCoeff*radius_[c];
            }
        }

        // 4. LU-SGS sweeps
        const List<state>* updatePtr = &forward_;
        if (sweeps_ == 1)
        {
            // Fast path: zero linearResidual/delta copies
            for (label c = 0; c < count; ++c)
            {
                if (fixedCells_[c])
                {
                    forward_[c] = state(0.0);
                    continue;
                }
                state value(rhs_[c]);
                const label kEnd = lowerOffset_[c + 1];
                for (label k = lowerOffset_[c]; k < kEnd; ++k)
                {
                    const csrNeighbor& nb = lowerAdj_[k];
                    const state prod =
                        offDiagonalInternal(nb, UIn, gammaMinusOne, forward_[nb.cell]);
                    value[0] -= prod[0];
                    value[1] -= prod[1];
                    value[2] -= prod[2];
                    value[3] -= prod[3];
                    value[4] -= prod[4];
                }
                const scalar invDiag = 1.0/diagonal_[c];
                forward_[c][0] = value[0]*invDiag;
                forward_[c][1] = value[1]*invDiag;
                forward_[c][2] = value[2]*invDiag;
                forward_[c][3] = value[3]*invDiag;
                forward_[c][4] = value[4]*invDiag;
            }
            for (label c = count - 1; c >= 0; --c)
            {
                if (fixedCells_[c]) continue;
                const label kStart = upperOffset_[c];
                const label kEnd = upperOffset_[c + 1];
                if (kStart < kEnd)
                {
                    scalar s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
                    for (label k = kStart; k < kEnd; ++k)
                    {
                        const csrNeighbor& nb = upperAdj_[k];
                        const state prod =
                            offDiagonalInternal(nb, UIn, gammaMinusOne, forward_[nb.cell]);
                        s0 += prod[0];
                        s1 += prod[1];
                        s2 += prod[2];
                        s3 += prod[3];
                        s4 += prod[4];
                    }
                    const scalar invDiag = 1.0/diagonal_[c];
                    forward_[c][0] -= s0*invDiag;
                    forward_[c][1] -= s1*invDiag;
                    forward_[c][2] -= s2*invDiag;
                    forward_[c][3] -= s3*invDiag;
                    forward_[c][4] -= s4*invDiag;
                }
                if (!solveMass) forward_[c][0] = 0.0;
                if (!solveMomentum)
                {
                    forward_[c][1] = 0.0;
                    forward_[c][2] = 0.0;
                    forward_[c][3] = 0.0;
                }
                if (!solveEnergy) forward_[c][4] = 0.0;
            }
        }
        else
        {
            updatePtr = &delta_;
            for (label c = 0; c < count; ++c) delta_[c] = state(0.0);

            if (!drPtr_.valid())
            {
                const IOobject drIO("luSgsDeltaRho",mesh_.time().timeName(),mesh_,
                                    IOobject::NO_READ,IOobject::NO_WRITE,false);
                const IOobject dmIO("luSgsDeltaMomentum",mesh_.time().timeName(),mesh_,
                                    IOobject::NO_READ,IOobject::NO_WRITE,false);
                const IOobject deIO("luSgsDeltaEnergy",mesh_.time().timeName(),mesh_,
                                    IOobject::NO_READ,IOobject::NO_WRITE,false);
                drPtr_.reset(new volScalarField(drIO,mesh_,dimensionedScalar("zero",rho.dimensions(),0),patchTypes_));
                dmPtr_.reset(new volVectorField(dmIO,mesh_,dimensionedVector("zero",(rho*U)().dimensions(),vector::zero),patchTypes_));
                dePtr_.reset(new volScalarField(deIO,mesh_,dimensionedScalar("zero",rhoE.dimensions(),0),patchTypes_));
            }

            for (label sweep = 0; sweep < sweeps_; ++sweep)
            {
                const List<state>* sweepRhs = &rhs_;
                if (sweep > 0)
                {
                    sweepRhs = &linearResidual_;
                    volScalarField& dr = drPtr_();
                    volVectorField& dm = dmPtr_();
                    volScalarField& de = dePtr_();
                    for (label c = 0; c < count; ++c)
                    {
                        dr[c] = delta_[c][0];
                        dm[c] = vector(delta_[c][1], delta_[c][2], delta_[c][3]);
                        de[c] = delta_[c][4];
                    }
                    dr.correctBoundaryConditions();
                    dm.correctBoundaryConditions();
                    de.correctBoundaryConditions();
                    forAll(nonEmptyPatches_, idx)
                    {
                        const label p = nonEmptyPatches_[idx];
                        if (!mesh_.boundary()[p].coupled()) continue;
                        ghostDr_[p] = dr.boundaryField()[p].patchNeighbourField();
                        ghostDm_[p] = dm.boundaryField()[p].patchNeighbourField();
                        ghostDe_[p] = de.boundaryField()[p].patchNeighbourField();
                    }
                    for (label c = 0; c < count; ++c)
                    {
                        if (fixedCells_[c])
                        {
                            linearResidual_[c] = state(0.0);
                            continue;
                        }
                        state lr(rhs_[c]);
                        const scalar d = diagonal_[c];
                        for (label k = 0; k < 5; ++k) lr[k] -= d*delta_[c][k];
                        for (label k = lowerOffset_[c]; k < lowerOffset_[c + 1]; ++k)
                        {
                            const csrNeighbor& nb = lowerAdj_[k];
                            const state prod =
                                offDiagonalInternal(nb, UIn, gammaMinusOne, delta_[nb.cell]);
                            for (label m = 0; m < 5; ++m) lr[m] -= prod[m];
                        }
                        for (label k = upperOffset_[c]; k < upperOffset_[c + 1]; ++k)
                        {
                            const csrNeighbor& nb = upperAdj_[k];
                            const state prod =
                                offDiagonalInternal(nb, UIn, gammaMinusOne, delta_[nb.cell]);
                            for (label m = 0; m < 5; ++m) lr[m] -= prod[m];
                        }
                        for (label k = coupledOffset_[c]; k < coupledOffset_[c + 1]; ++k)
                        {
                            const coupledNeighbor& cn = coupledAdj_[k];
                            const vector& gm = ghostDm_[cn.patch][cn.localFace];
                            const state other
                            {
                                ghostDr_[cn.patch][cn.localFace],
                                gm.x(), gm.y(), gm.z(),
                                ghostDe_[cn.patch][cn.localFace]
                            };
                            const state jac = eulerJacobianAction
                            (
                                ghostRho_[cn.patch][cn.localFace],
                                ghostU_[cn.patch][cn.localFace],
                                ghostE_[cn.patch][cn.localFace],
                                gamma, cn.normalOut, other
                            );
                            const scalar gf = gammaFace_[cn.face];
                            for (label m = 0; m < 5; ++m)
                            {
                                lr[m] -= cn.halfAreaOverVol*(jac[m] - gf*other[m]);
                            }
                        }
                        linearResidual_[c] = lr;
                    }
                }

                for (label c = 0; c < count; ++c)
                {
                    if (fixedCells_[c])
                    {
                        forward_[c] = state(0.0);
                        continue;
                    }
                    state value((*sweepRhs)[c]);
                    for (label k = lowerOffset_[c]; k < lowerOffset_[c + 1]; ++k)
                    {
                        const csrNeighbor& nb = lowerAdj_[k];
                        const state prod =
                            offDiagonalInternal(nb, UIn, gammaMinusOne, forward_[nb.cell]);
                        for (label m = 0; m < 5; ++m) value[m] -= prod[m];
                    }
                    const scalar invDiag = 1.0/diagonal_[c];
                    for (label m = 0; m < 5; ++m) forward_[c][m] = value[m]*invDiag;
                }

                for (label c = count - 1; c >= 0; --c)
                {
                    if (fixedCells_[c]) continue;
                    const label kStart = upperOffset_[c];
                    const label kEnd = upperOffset_[c + 1];
                    if (kStart < kEnd)
                    {
                        scalar s0 = 0, s1 = 0, s2 = 0, s3 = 0, s4 = 0;
                        for (label k = kStart; k < kEnd; ++k)
                        {
                            const csrNeighbor& nb = upperAdj_[k];
                            const state prod =
                                offDiagonalInternal(nb, UIn, gammaMinusOne, forward_[nb.cell]);
                            s0 += prod[0];
                            s1 += prod[1];
                            s2 += prod[2];
                            s3 += prod[3];
                            s4 += prod[4];
                        }
                        const scalar invDiag = 1.0/diagonal_[c];
                        forward_[c][0] -= s0*invDiag;
                        forward_[c][1] -= s1*invDiag;
                        forward_[c][2] -= s2*invDiag;
                        forward_[c][3] -= s3*invDiag;
                        forward_[c][4] -= s4*invDiag;
                    }
                    for (label m = 0; m < 5; ++m) delta_[c][m] += forward_[c][m];
                    if (!solveMass) delta_[c][0] = 0.0;
                    if (!solveMomentum)
                    {
                        delta_[c][1] = delta_[c][2] = delta_[c][3] = 0.0;
                    }
                    if (!solveEnergy) delta_[c][4] = 0.0;
                }
            }
        }

        // 5. Positivity-preserving conservative update (parallel across cells)
        const List<state>& upd = *updatePtr;
        const label nThreads = pool.nThreads();
        labelList tLimited(nThreads, 0);
        scalarList tMinStep(nThreads, relaxation_);
        labelList tFailed(nThreads, -1);

        const auto updateRange = [&](const label tid, const label c0, const label c1)
        {
            label localLimited = 0;
            scalar localMin = relaxation_;
            for (label c = c0; c < c1; ++c)
            {
                if (fixedCells_[c]) continue;
                const scalar r0 = rhoIn[c], e0 = rhoEIn[c], t0 = TIn[c];
                const vector& u0 = UIn[c];
                const vector m0 = r0*u0;
                const state& d = upd[c];
                const vector stepM(d[1], d[2], d[3]);
                scalar step = relaxation_, r = 0, e = 0, t = 0;
                vector m(vector::zero);
                for (label trial = 0; trial < 60; ++trial)
                {
                    r = r0 + step*d[0];
                    m = solveMomentum ? m0 + step*stepM : r*u0;
                    const scalar safeR = max(r, VSMALL);
                    e = solveEnergy
                      ? e0 + step*d[4]
                      : r*CvVal*t0 + 0.5*magSqr(m)/safeR;
                    t = (e/safeR - 0.5*magSqr(m)/sqr(safeR))*invCv;
                    if
                    (
                        std::isfinite(r) && std::isfinite(t)
                     && r > minDensity_ && t > minTemperature_
                    )
                    {
                        break;
                    }
                    step *= 0.5;
                }
                if (!(r > minDensity_ && t > minTemperature_ && std::isfinite(t)))
                {
                    if (tFailed[tid] < 0) tFailed[tid] = c;
                    return;
                }
                if (step < relaxation_) ++localLimited;
                localMin = min(localMin, step);
                rhoIn[c] = r;
                UIn[c] = m/r;
                rhoEIn[c] = e;
                TIn[c] = t;
            }
            tLimited[tid] += localLimited;
            tMinStep[tid] = min(tMinStep[tid], localMin);
        };

        if (useThreads)
        {
            pool.parallelFor(0, count, 1024, updateRange);
        }
        else
        {
            updateRange(0, 0, count);
        }

        label limited = 0;
        scalar minimumStep = relaxation_;
        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (tFailed[tid] >= 0)
            {
                FatalErrorInFunction
                    << "No positive LU-SGS update at cell " << tFailed[tid]
                    << exit(FatalError);
            }
            limited += tLimited[tid];
            minimumStep = min(minimumStep, tMinStep[tid]);
        }
        if (limited)
        {
            limitedCount_ += limited;
            minLimitedStep_ = min(minLimitedStep_, minimumStep);
        }
    }

public:
    void resetDiagnostics() const
    {
        limitedCount_ = 0;
        minLimitedStep_ = relaxation_;
    }

    void reportDiagnostics() const
    {
        label totalLimited = limitedCount_;
        reduce(totalLimited, sumOp<label>());
        if (totalLimited)
        {
            scalar globalMinStep = minLimitedStep_;
            reduce(globalMinStep, minOp<scalar>());
            Info<< "LU-SGS positivity damping: cells=" << totalLimited
                << ", minimum step=" << globalMinStep << nl;
        }
    }

    bool canUseFusedResiduals() const
    {
        return gaussLinearDivSigma_;
    }

    bool canUseFastGradients() const
    {
        return gaussLinearGrad_;
    }

    // Zero-allocation parallel Gauss linear gradient of U and T into persistent fields.
    void computeFastGradients
    (
        const volVectorField& U,
        const volScalarField& T,
        const volTensorField*& outGradU,
        const volVectorField*& outGradT
    ) const
    {
        if (!geomBuilt_ || mesh_.moving()) buildGeometry();
        if (!gradUPtr_.valid())
        {
            gradUPtr_.reset
            (
                new volTensorField
                (
                    IOobject
                    (
                        "luGradU", mesh_.time().timeName(), mesh_,
                        IOobject::NO_READ, IOobject::NO_WRITE, false
                    ),
                    mesh_,
                    dimensionedTensor(U.dimensions()/dimLength, Zero),
                    fvPatchFieldBase::extrapolatedCalculatedType()
                )
            );
            gradTPtr_.reset
            (
                new volVectorField
                (
                    IOobject
                    (
                        "luGradT", mesh_.time().timeName(), mesh_,
                        IOobject::NO_READ, IOobject::NO_WRITE, false
                    ),
                    mesh_,
                    dimensionedVector(T.dimensions()/dimLength, Zero),
                    fvPatchFieldBase::extrapolatedCalculatedType()
                )
            );
        }

        volTensorField& gU = gradUPtr_();
        volVectorField& gT = gradTPtr_();

        const label count = mesh_.nCells();
        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();
        const vectorField& sf = mesh_.Sf().primitiveField();
        const scalarField& w = mesh_.weights().primitiveField();
        const vectorField& UIn = U.primitiveField();
        const scalarField& TIn = T.primitiveField();
        tensorField& gUIn = gU.primitiveFieldRef();
        vectorField& gTIn = gT.primitiveFieldRef();

        const auto gatherGrad = [&](const label c0, const label c1)
        {
            for (label c = c0; c < c1; ++c)
            {
                tensor sumU(Zero);
                vector sumT(Zero);
                for (label k = lowerOffset_[c]; k < lowerOffset_[c + 1]; ++k)
                {
                    const csrNeighbor& nb = lowerAdj_[k];
                    const label f = nb.face;
                    const label own = owner[f], nei = neighbour[f];
                    const scalar wf = w[f], wNei = 1.0 - wf;
                    const vector sSf = nb.sign*sf[f];
                    sumU += sSf*(wf*UIn[own] + wNei*UIn[nei]);
                    sumT += sSf*(wf*TIn[own] + wNei*TIn[nei]);
                }
                for (label k = upperOffset_[c]; k < upperOffset_[c + 1]; ++k)
                {
                    const csrNeighbor& nb = upperAdj_[k];
                    const label f = nb.face;
                    const label own = owner[f], nei = neighbour[f];
                    const scalar wf = w[f], wNei = 1.0 - wf;
                    const vector sSf = nb.sign*sf[f];
                    sumU += sSf*(wf*UIn[own] + wNei*UIn[nei]);
                    sumT += sSf*(wf*TIn[own] + wNei*TIn[nei]);
                }
                gUIn[c] = sumU;
                gTIn[c] = sumT;
            }
        };

        auto& pool = gsisThreadPool::instance();
        if (pool.nThreads() > 1 && count >= 2048)
        {
            pool.parallelFor
            (
                0, count, 1024,
                [&](const label, const label c0, const label c1)
                {
                    gatherGrad(c0, c1);
                }
            );
        }
        else
        {
            gatherGrad(0, count);
        }

        forAll(nonEmptyPatches_, idx)
        {
            const label p = nonEmptyPatches_[idx];
            const fvPatch& patch = mesh_.boundary()[p];
            const labelUList& fc = patch.faceCells();
            const vectorField& pSf = mesh_.Sf().boundaryField()[p];
            if (patch.coupled())
            {
                const scalarField& pw = mesh_.weights().boundaryField()[p];
                const vectorField UOwn(U.boundaryField()[p].patchInternalField());
                const vectorField UNei(U.boundaryField()[p].patchNeighbourField());
                const scalarField TOwn(T.boundaryField()[p].patchInternalField());
                const scalarField TNei(T.boundaryField()[p].patchNeighbourField());
                forAll(fc, pf)
                {
                    const label c = fc[pf];
                    const scalar wf = pw[pf], wNei = 1.0 - wf;
                    gUIn[c] += pSf[pf]*(wf*UOwn[pf] + wNei*UNei[pf]);
                    gTIn[c] += pSf[pf]*(wf*TOwn[pf] + wNei*TNei[pf]);
                }
            }
            else
            {
                const vectorField& UP = U.boundaryField()[p];
                const scalarField& TP = T.boundaryField()[p];
                forAll(fc, pf)
                {
                    const label c = fc[pf];
                    gUIn[c] += pSf[pf]*UP[pf];
                    gTIn[c] += pSf[pf]*TP[pf];
                }
            }
        }

        for (label c = 0; c < count; ++c)
        {
            const scalar iV = invVol_[c];
            gUIn[c] *= iV;
            gTIn[c] *= iV;
        }

        gU.correctBoundaryConditions();
        gT.correctBoundaryConditions();
        fv::gaussGrad<vector>::correctBoundaryConditions(U, gU);
        fv::gaussGrad<scalar>::correctBoundaryConditions(T, gT);

        outGradU = &gU;
        outGradT = &gT;
    }

    densityLuSgsIteration
    (
        const fvMesh& mesh, const gsisTransportModel& transport,
        const dictionary& controls,
        const boolList& fixedCells
    )
    : mesh_(mesh),transport_(transport),
      cfl_(controls.lookupOrDefault<scalar>("CFL",10)),
      relaxation_(controls.lookupOrDefault<scalar>("relaxation",0.8)),
      minDensity_(controls.lookupOrDefault<scalar>("minDensity",1e-20)),
      minTemperature_(controls.lookupOrDefault<scalar>("minTemperature",1e-12)),
      sweeps_(controls.lookupOrDefault<label>("sweeps",1)),
      patchTypes_(mesh.boundary().size(),"zeroGradient"),
      facePatch_(mesh.nFaces(),-1),faceLocal_(mesh.nFaces(),-1),
      fixedCells_(fixedCells),
      gaussLinearDivSigma_(false),
      gaussLinearGrad_(false)
    {
        if (cfl_<=0 || relaxation_<=0 || relaxation_>1 || sweeps_<1
            || minDensity_<=0 || minTemperature_<=0)
            FatalIOErrorInFunction(controls) << "Invalid LU-SGS controls"
                << exit(FatalIOError);
        forAll(mesh_.boundary(),p)
        {
            const fvPatch& patch=mesh_.boundary()[p];
            if (patch.coupled() || patch.type()=="empty") patchTypes_[p]=patch.type();
            // empty fvPatch has size zero, but its geometric faces still occur
            // in mesh.cells(); retain their patch mapping for the skip below.
            for (label pf=0;pf<patch.patch().size();++pf)
            {
                facePatch_[patch.start()+pf]=p;
                faceLocal_[patch.start()+pf]=pf;
            }
        }

        // Check whether div(sigmaTotal) and interpolation use standard Gauss linear
        bool linearInterp = true;
        const dictionary& schemes = mesh_.schemesDict();
        if (schemes.found("interpolationSchemes"))
        {
            const dictionary& id = schemes.subDict("interpolationSchemes");
            if (id.size() > 1)
            {
                linearInterp = false;
            }
            else if (id.found("default"))
            {
                linearInterp = (id.get<word>("default") == "linear");
            }
        }
        bool glDiv = linearInterp;
        if (glDiv && schemes.found("divSchemes"))
        {
            const dictionary& dd = schemes.subDict("divSchemes");
            ITstream& is = mesh_.divScheme("div(sigmaTotal)");
            if (is.size() == 2)
            {
                const word w0(is[0].wordToken());
                const word w1(is[1].wordToken());
                glDiv = (w0 == "Gauss" && w1 == "linear");
            }
            else
            {
                glDiv = false;
            }
            (void)dd;
        }
        gaussLinearDivSigma_ = glDiv;

        bool glGrad = linearInterp;
        if (glGrad && schemes.found("gradSchemes"))
        {
            ITstream& isu = mesh_.gradScheme("grad(U)");
            ITstream& ist = mesh_.gradScheme("grad(T)");
            auto isGL = [](ITstream& is)
            {
                return is.size() == 2
                    && is[0].isWord() && is[1].isWord()
                    && is[0].wordToken() == "Gauss"
                    && is[1].wordToken() == "linear";
            };
            glGrad = isGL(isu) && isGL(ist);
        }
        gaussLinearGrad_ = glGrad;

        buildGeometry();
        Info<< "Density macro LU-SGS: conservative coupled increments, sweeps="
            << sweeps_ << ", CFL=" << cfl_ << ", relaxation=" << relaxation_ << nl;
    }

    // Standard signature preserved for backwards compatibility & non-standard divSchemes
    void solve
    (
        volScalarField& rho, volVectorField& U, volScalarField& T,
        volScalarField& rhoE, const volScalarField& massResidual,
        const volVectorField& momentumResidual, const volScalarField& energyResidual,
        const volScalarField& timeDiagonal,
        bool solveMass, bool solveMomentum, bool solveEnergy
    ) const
    {
        if (!geomBuilt_ || mesh_.moving()) buildGeometry();
        const label count = mesh_.nCells();
        for (label c = 0; c < count; ++c)
        {
            if (fixedCells_[c])
            {
                rhs_[c] = state(0.0);
                continue;
            }
            rhs_[c][0] = solveMass ? massResidual[c] : 0.0;
            if (solveMomentum)
            {
                const vector& mr = momentumResidual[c];
                rhs_[c][1] = mr.x();
                rhs_[c][2] = mr.y();
                rhs_[c][3] = mr.z();
            }
            else
            {
                rhs_[c][1] = rhs_[c][2] = rhs_[c][3] = 0.0;
            }
            rhs_[c][4] = solveEnergy ? energyResidual[c] : 0.0;
        }
        runSweepsAndUpdate
        (
            rho, U, T, rhoE,
            nullptr, &timeDiagonal.primitiveField(),
            solveMass, solveMomentum, solveEnergy
        );
    }

    // Zero-allocation fused FV residual assembly + LU-SGS solve.
    // Mathematically identical to fvc::div(massFlux/momentumFlux/energyFlux/sigmaTotal/
    // compactStressCorr/luDiffusiveEnergyFlux) under Gauss linear schemes.
    void solveFused
    (
        volScalarField& rho, volVectorField& U, volScalarField& T,
        volScalarField& rhoE,
        const volScalarField& mu,
        const surfaceScalarField& massFlux,
        const surfaceVectorField& momentumFlux,
        const surfaceScalarField& energyFlux,
        const volSymmTensorField& sigmaTotal,
        const volVectorField& qTotal,
        const surfaceVectorField& compactStressCorr,
        const surfaceScalarField& compactHeatCorr,
        const volVectorField& bodyForce,
        const volScalarField& bodyEnergySource,
        const scalarField* ddtRhoPtr,
        const vectorField* ddtRhoUPtr,
        const scalarField* ddtRhoEPtr,
        const scalarField* timeDiagPtr,
        bool solveMass, bool solveMomentum, bool solveEnergy
    ) const
    {
        if (!geomBuilt_ || mesh_.moving()) buildGeometry();

        const label count = mesh_.nCells();
        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();
        const vectorField& sf = mesh_.Sf().primitiveField();
        const scalarField& w = mesh_.weights().primitiveField();

        const scalarField& mFlux = massFlux.primitiveField();
        const vectorField& momFlux = momentumFlux.primitiveField();
        const scalarField& eFlux = energyFlux.primitiveField();
        const symmTensorField& sigIn = sigmaTotal.primitiveField();
        const vectorField& qIn = qTotal.primitiveField();
        const vectorField& UIn = U.primitiveField();
        const vectorField& csCorr = compactStressCorr.primitiveField();
        const scalarField& chCorr = compactHeatCorr.primitiveField();
        const vectorField& bForce = bodyForce.primitiveField();
        const scalarField& bEnergy = bodyEnergySource.primitiveField();

        auto& pool = gsisThreadPool::instance();
        const bool useThreads = (pool.nThreads() > 1 && count >= 2048);

        // Precompute cell-centered (sigmaTotal & U) + qTotal for energy diffusion
        if (solveEnergy)
        {
            const auto buildEVec = [&](const label c0, const label c1)
            {
                for (label c = c0; c < c1; ++c)
                {
                    eVecCell_[c] = (sigIn[c] & UIn[c]) + qIn[c];
                }
            };
            if (useThreads)
            {
                pool.parallelFor
                (
                    0, count, 1024,
                    [&](const label, const label c0, const label c1)
                    {
                        buildEVec(c0, c1);
                    }
                );
            }
            else
            {
                buildEVec(0, count);
            }
        }

        // Gather all internal-face flux divergences directly per cell via CSR
        const auto assembleInternalRhs = [&](const label c0, const label c1)
        {
            for (label c = c0; c < c1; ++c)
            {
                if (fixedCells_[c])
                {
                    rhs_[c] = state(0.0);
                    continue;
                }
                scalar sumMass = 0.0;
                vector sumMom = vector::zero;
                scalar sumEnergy = 0.0;

                // Separate loops avoid branch inside inner face gather
                for (label k = lowerOffset_[c]; k < lowerOffset_[c + 1]; ++k)
                {
                    const csrNeighbor& nb = lowerAdj_[k];
                    const label f = nb.face;
                    const scalar sgn = nb.sign;
                    if (solveMass) sumMass += sgn*mFlux[f];
                    if (solveMomentum || solveEnergy)
                    {
                        const label own = owner[f];
                        const label nei = neighbour[f];
                        const scalar wf = w[f];
                        const scalar wNei = 1.0 - wf;
                        if (solveMomentum)
                        {
                            const symmTensor sigF =
                                wf*sigIn[own] + wNei*sigIn[nei];
                            sumMom +=
                                sgn*(momFlux[f] + (sf[f] & sigF) + csCorr[f]);
                        }
                        if (solveEnergy)
                        {
                            const vector eVecF =
                                wf*eVecCell_[own] + wNei*eVecCell_[nei];
                            const vector UF = wf*UIn[own] + wNei*UIn[nei];
                            const scalar diffE =
                                (eVecF & sf[f]) + (csCorr[f] & UF) + chCorr[f];
                            sumEnergy += sgn*(eFlux[f] + diffE);
                        }
                    }
                }
                for (label k = upperOffset_[c]; k < upperOffset_[c + 1]; ++k)
                {
                    const csrNeighbor& nb = upperAdj_[k];
                    const label f = nb.face;
                    const scalar sgn = nb.sign;
                    if (solveMass) sumMass += sgn*mFlux[f];
                    if (solveMomentum || solveEnergy)
                    {
                        const label own = owner[f];
                        const label nei = neighbour[f];
                        const scalar wf = w[f];
                        const scalar wNei = 1.0 - wf;
                        if (solveMomentum)
                        {
                            const symmTensor sigF =
                                wf*sigIn[own] + wNei*sigIn[nei];
                            sumMom +=
                                sgn*(momFlux[f] + (sf[f] & sigF) + csCorr[f]);
                        }
                        if (solveEnergy)
                        {
                            const vector eVecF =
                                wf*eVecCell_[own] + wNei*eVecCell_[nei];
                            const vector UF = wf*UIn[own] + wNei*UIn[nei];
                            const scalar diffE =
                                (eVecF & sf[f]) + (csCorr[f] & UF) + chCorr[f];
                            sumEnergy += sgn*(eFlux[f] + diffE);
                        }
                    }
                }

                const scalar iV = invVol_[c];
                rhs_[c][0] = solveMass
                  ? (-sumMass*iV - (ddtRhoPtr ? (*ddtRhoPtr)[c] : 0.0))
                  : 0.0;
                if (solveMomentum)
                {
                    vector mr = -sumMom*iV + bForce[c];
                    if (ddtRhoUPtr) mr -= (*ddtRhoUPtr)[c];
                    rhs_[c][1] = mr.x();
                    rhs_[c][2] = mr.y();
                    rhs_[c][3] = mr.z();
                }
                else
                {
                    rhs_[c][1] = rhs_[c][2] = rhs_[c][3] = 0.0;
                }
                rhs_[c][4] = solveEnergy
                  ? (-sumEnergy*iV + bEnergy[c] - (ddtRhoEPtr ? (*ddtRhoEPtr)[c] : 0.0))
                  : 0.0;
            }
        };

        if (useThreads)
        {
            pool.parallelFor
            (
                0, count, 1024,
                [&](const label, const label c0, const label c1)
                {
                    assembleInternalRhs(c0, c1);
                }
            );
        }
        else
        {
            assembleInternalRhs(0, count);
        }

        // Subtract boundary patch flux contributions (main thread; handles coupled MPI patches)
        forAll(nonEmptyPatches_, idx)
        {
            const label p = nonEmptyPatches_[idx];
            const fvPatch& patch = mesh_.boundary()[p];
            const labelUList& fc = patch.faceCells();
            const vectorField& pSf = mesh_.Sf().boundaryField()[p];
            const scalarField& pmFlux = massFlux.boundaryField()[p];
            const vectorField& pmomFlux = momentumFlux.boundaryField()[p];
            const scalarField& peFlux = energyFlux.boundaryField()[p];
            const vectorField& pcsCorr = compactStressCorr.boundaryField()[p];
            const scalarField& pchCorr = compactHeatCorr.boundaryField()[p];

            if (patch.coupled())
            {
                const scalarField& pw = mesh_.weights().boundaryField()[p];
                const symmTensorField sigOwn(sigmaTotal.boundaryField()[p].patchInternalField());
                const symmTensorField sigNei(sigmaTotal.boundaryField()[p].patchNeighbourField());
                const vectorField UOwn(U.boundaryField()[p].patchInternalField());
                const vectorField UNei(U.boundaryField()[p].patchNeighbourField());
                const vectorField qOwn(qTotal.boundaryField()[p].patchInternalField());
                const vectorField qNei(qTotal.boundaryField()[p].patchNeighbourField());

                forAll(fc, pf)
                {
                    const label c = fc[pf];
                    if (fixedCells_[c]) continue;
                    const scalar iV = invVol_[c];
                    const scalar wf = pw[pf];
                    const scalar wNei = 1.0 - wf;
                    if (solveMass)
                    {
                        rhs_[c][0] -= pmFlux[pf]*iV;
                    }
                    if (solveMomentum)
                    {
                        const symmTensor sigF = wf*sigOwn[pf] + wNei*sigNei[pf];
                        const vector momAdd =
                            (pmomFlux[pf] + (pSf[pf] & sigF) + pcsCorr[pf])*iV;
                        rhs_[c][1] -= momAdd.x();
                        rhs_[c][2] -= momAdd.y();
                        rhs_[c][3] -= momAdd.z();
                    }
                    if (solveEnergy)
                    {
                        const vector eVecOwn = (sigOwn[pf] & UOwn[pf]) + qOwn[pf];
                        const vector eVecNei = (sigNei[pf] & UNei[pf]) + qNei[pf];
                        const vector eVecF = wf*eVecOwn + wNei*eVecNei;
                        const vector UF = wf*UOwn[pf] + wNei*UNei[pf];
                        const scalar diffE =
                            (eVecF & pSf[pf]) + (pcsCorr[pf] & UF) + pchCorr[pf];
                        rhs_[c][4] -= (peFlux[pf] + diffE)*iV;
                    }
                }
            }
            else
            {
                const symmTensorField& sigP = sigmaTotal.boundaryField()[p];
                const vectorField& UP = U.boundaryField()[p];
                const vectorField& qP = qTotal.boundaryField()[p];

                forAll(fc, pf)
                {
                    const label c = fc[pf];
                    if (fixedCells_[c]) continue;
                    const scalar iV = invVol_[c];
                    if (solveMass)
                    {
                        rhs_[c][0] -= pmFlux[pf]*iV;
                    }
                    if (solveMomentum)
                    {
                        const vector momAdd =
                            (pmomFlux[pf] + (pSf[pf] & sigP[pf]) + pcsCorr[pf])*iV;
                        rhs_[c][1] -= momAdd.x();
                        rhs_[c][2] -= momAdd.y();
                        rhs_[c][3] -= momAdd.z();
                    }
                    if (solveEnergy)
                    {
                        const vector eVecB = (sigP[pf] & UP[pf]) + qP[pf];
                        const scalar diffE =
                            (eVecB & pSf[pf]) + (pcsCorr[pf] & UP[pf]) + pchCorr[pf];
                        rhs_[c][4] -= (peFlux[pf] + diffE)*iV;
                    }
                }
            }
        }

        runSweepsAndUpdate
        (
            rho, U, T, rhoE,
            &mu.primitiveField(), timeDiagPtr,
            solveMass, solveMomentum, solveEnergy
        );
    }
};

}
#endif
