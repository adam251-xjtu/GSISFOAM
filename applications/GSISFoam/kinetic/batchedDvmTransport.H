// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef batchedDvmTransport_H
#define batchedDvmTransport_H

#include "fvCFD.H"
#include "DynamicList.H"
#include "cyclicFvPatch.H"
#include "processorFvPatch.H"
#include "mixedFvPatchFields.H"
#include "UIPstream.H"
#include "UOPstream.H"
#include "gsisThreadPool.H"
#include "dvmBoundaryCache.H"
#include <algorithm>
#include <cmath>
#include <vector>

namespace Foam
{

// Matrix-free batched hybrid-parallel (physical-space MPI x velocity-space threads)
// Euler/steadyState upwind DVM transport operator.
// Coalesces MPI halo exchanges across discrete velocities per processor patch,
// sends only outgoing half-space velocities during sweeps, prunes converged stencils,
// and parallelizes stencil sweeps and boundary evaluations dynamically across threads.
class batchedDvmTransport
{
    struct procIncomingEntry
    {
        label pp;
        label slot;
        label cell;
        scalar coeff;
    };

    struct procSendEntry
    {
        label dv;
        label cell;
    };

    struct velocityStencil
    {
        vector velocity;
        labelList velocities;
        scalarField outflow;
        labelList start;
        labelList donor;
        scalarField coefficient;
        labelList order;
        List<List<procIncomingEntry>> procIncomingByDv;
        List<scalarField> nonCoupledFlux;
        bool acyclic = false;
    };

    const fvMesh& mesh_;
    label nDV_;
    scalar tolerance_;
    label maxSweeps_;
    PtrList<velocityStencil> stencils_;
    labelList procPatches_;
    labelList procNeighb_;
    labelList procTag_;
    labelList procComm_;
    labelList procPatchSizes_;
    labelList cyclicPatches_;
    labelList nonCoupledPatches_;
    bool hasCyclic_ = false;
    bool allAcyclic_ = true;

    mutable List<scalarField> fullSendBufs_;
    mutable List<scalarField> fullRecvBufs_;

    List<List<procSendEntry>> sweepSendMap_;
    labelList sweepRecvCounts_;
    mutable List<scalarField> sweepSendBufs_;
    mutable List<scalarField> sweepRecvBufs_;

public:
    batchedDvmTransport
    (
        const fvMesh& mesh,
        const List<vector>& velocities,
        const scalar tolerance = 1e-10,
        const label maxSweeps = 64
    )
    :
        mesh_(mesh),
        nDV_(velocities.size()),
        tolerance_(tolerance),
        maxSweeps_(max(maxSweeps, label(1)))
    {
        DynamicList<label> procList, cycList, ncList;
        forAll(mesh_.boundary(), p)
        {
            const fvPatch& patch = mesh_.boundary()[p];
            if (patch.type() == "empty") continue;
            if (isA<processorFvPatch>(patch))
            {
                procList.append(p);
            }
            else if (patch.type() == "cyclic")
            {
                cycList.append(p);
                hasCyclic_ = true;
            }
            else if (!patch.coupled() && patch.size() > 0)
            {
                ncList.append(p);
            }
        }
        reduce(hasCyclic_, orOp<bool>());

        procPatches_.transfer(procList);
        cyclicPatches_.transfer(cycList);
        nonCoupledPatches_.transfer(ncList);

        const label nProc = procPatches_.size();
        procNeighb_.setSize(nProc);
        procTag_.setSize(nProc);
        procComm_.setSize(nProc);
        procPatchSizes_.setSize(nProc);
        fullSendBufs_.setSize(nProc);
        fullRecvBufs_.setSize(nProc);
        sweepSendMap_.setSize(nProc);
        sweepRecvCounts_.setSize(nProc, 0);
        sweepSendBufs_.setSize(nProc);
        sweepRecvBufs_.setSize(nProc);

        List<List<label>> recvSlotOf(nProc);
        for (label pp = 0; pp < nProc; ++pp)
        {
            const processorFvPatch& pPatch =
                refCast<const processorFvPatch>(mesh_.boundary()[procPatches_[pp]]);
            procNeighb_[pp] = pPatch.neighbProcNo();
            procTag_[pp] = pPatch.tag();
            procComm_[pp] = pPatch.comm();
            const label nFaces = pPatch.size();
            procPatchSizes_[pp] = nFaces;
            fullSendBufs_[pp].setSize(nDV_*nFaces, 0.0);
            fullRecvBufs_[pp].setSize(nDV_*nFaces, 0.0);

            const labelUList& fc = pPatch.faceCells();
            const vectorField& pSf = pPatch.Sf();
            DynamicList<procSendEntry> sMap(nDV_*nFaces/2 + nFaces);
            recvSlotOf[pp].setSize(nDV_*nFaces, -1);
            label rSlot = 0;
            for (label dv = 0; dv < nDV_; ++dv)
            {
                vector v = velocities[dv];
                for (direction a = 0; a < 3; ++a)
                {
                    if (mesh_.solutionD()[a] < 0) v[a] = 0;
                }
                for (label pf = 0; pf < nFaces; ++pf)
                {
                    const scalar flux = v & pSf[pf];
                    if (flux > 0)
                    {
                        sMap.append(procSendEntry{dv, fc[pf]});
                    }
                    else if (flux < 0)
                    {
                        recvSlotOf[pp][dv*nFaces + pf] = rSlot++;
                    }
                }
            }
            sweepSendMap_[pp].transfer(sMap);
            sweepRecvCounts_[pp] = rSlot;
            sweepSendBufs_[pp].setSize(sweepSendMap_[pp].size(), 0.0);
            sweepRecvBufs_[pp].setSize(rSlot, 0.0);
        }

        DynamicList<vector> unique;
        List<DynamicList<label>> groupVelocities;
        forAll(velocities, dv)
        {
            vector v = velocities[dv];
            for (direction a = 0; a < 3; ++a)
            {
                if (mesh_.solutionD()[a] < 0) v[a] = 0;
            }
            label group = -1;
            forAll(unique, i)
            {
                if (v == unique[i])
                {
                    group = i;
                    break;
                }
            }
            if (group < 0)
            {
                group = unique.size();
                unique.append(v);
                groupVelocities.append(DynamicList<label>());
            }
            groupVelocities[group].append(dv);
        }

        const label nCells = mesh_.nCells();
        const scalarField& V = mesh_.V();
        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();
        const vectorField& Sf = mesh_.Sf().primitiveField();
        const vectorField& C = mesh_.C().primitiveField();

        stencils_.setSize(unique.size());
        allAcyclic_ = true;

        forAll(unique, g)
        {
            stencils_.set(g, new velocityStencil);
            velocityStencil& s = stencils_[g];
            s.velocity = unique[g];
            s.velocities.transfer(groupVelocities[g]);
            s.outflow.setSize(nCells, 0.0);
            s.start.setSize(nCells + 1, 0);

            List<DynamicList<label>> donors(nCells);
            List<DynamicList<scalar>> coeffs(nCells);

            forAll(neighbour, face)
            {
                const label own = owner[face];
                const label nei = neighbour[face];
                const scalar flux = s.velocity & Sf[face];
                const scalar amount = mag(flux);
                if (amount == 0) continue;
                const label up = flux >= 0 ? own : nei;
                const label down = flux >= 0 ? nei : own;
                s.outflow[up] += amount/V[up];
                donors[down].append(up);
                coeffs[down].append(amount/V[down]);
            }

            forAll(cyclicPatches_, k)
            {
                const fvPatch& patch = mesh_.boundary()[cyclicPatches_[k]];
                const cyclicFvPatch& cyclic = refCast<const cyclicFvPatch>(patch);
                const labelUList& fc = patch.faceCells();
                const labelUList& remote = cyclic.neighbFvPatch().faceCells();
                const vectorField& pSf = patch.Sf();
                forAll(patch, pf)
                {
                    const label c = fc[pf];
                    const scalar flux = (s.velocity & pSf[pf])/V[c];
                    if (flux >= 0)
                    {
                        s.outflow[c] += flux;
                    }
                    else
                    {
                        donors[c].append(remote[pf]);
                        coeffs[c].append(-flux);
                    }
                }
            }

            s.procIncomingByDv.setSize(s.velocities.size());
            List<DynamicList<procIncomingEntry>> pInByDv(s.velocities.size());
            for (label pp = 0; pp < nProc; ++pp)
            {
                const fvPatch& patch = mesh_.boundary()[procPatches_[pp]];
                const label nFaces = patch.size();
                const labelUList& fc = patch.faceCells();
                const vectorField& pSf = patch.Sf();
                for (label pf = 0; pf < nFaces; ++pf)
                {
                    const label c = fc[pf];
                    const scalar flux = (s.velocity & pSf[pf])/V[c];
                    if (flux >= 0)
                    {
                        s.outflow[c] += flux;
                    }
                    else
                    {
                        const scalar negFlux = -flux;
                        forAll(s.velocities, idx)
                        {
                            const label dv = s.velocities[idx];
                            const label slot = recvSlotOf[pp][dv*nFaces + pf];
                            pInByDv[idx].append(procIncomingEntry{pp, slot, c, negFlux});
                        }
                    }
                }
            }
            forAll(s.velocities, idx)
            {
                s.procIncomingByDv[idx].transfer(pInByDv[idx]);
            }

            for (label c = 0; c < nCells; ++c)
            {
                s.start[c + 1] = s.start[c] + donors[c].size();
            }
            s.donor.setSize(s.start.last());
            s.coefficient.setSize(s.start.last());
            for (label c = 0; c < nCells; ++c)
            {
                const label base = s.start[c];
                forAll(donors[c], k)
                {
                    s.donor[base + k] = donors[c][k];
                    s.coefficient[base + k] = coeffs[c][k];
                }
            }

            s.nonCoupledFlux.setSize(nonCoupledPatches_.size());
            forAll(nonCoupledPatches_, k)
            {
                const fvPatch& patch = mesh_.boundary()[nonCoupledPatches_[k]];
                const labelUList& fc = patch.faceCells();
                const vectorField& pSf = patch.Sf();
                s.nonCoupledFlux[k].setSize(patch.size(), 0.0);
                forAll(patch, pf)
                {
                    s.nonCoupledFlux[k][pf] = (s.velocity & pSf[pf])/V[fc[pf]];
                }
            }

            std::vector<label> sorted(nCells);
            for (label c = 0; c < nCells; ++c) sorted[c] = c;
            std::stable_sort
            (
                sorted.begin(),
                sorted.end(),
                [&](label a, label b)
                {
                    return (s.velocity & C[a]) < (s.velocity & C[b]);
                }
            );
            s.order.setSize(nCells);
            labelList rankPos(nCells, 0);
            for (label i = 0; i < nCells; ++i)
            {
                s.order[i] = sorted[i];
                rankPos[sorted[i]] = i;
            }

            s.acyclic = true;
            for (label c = 0; c < nCells && s.acyclic; ++c)
            {
                const label pc = rankPos[c];
                for (label k = s.start[c]; k < s.start[c + 1]; ++k)
                {
                    if (rankPos[s.donor[k]] >= pc)
                    {
                        s.acyclic = false;
                        break;
                    }
                }
            }
            allAcyclic_ = allAcyclic_ && s.acyclic;
        }
        reduce(allAcyclic_, andOp<bool>());
    }

    bool canUseForField(const volScalarField& f0) const
    {
        if (mesh_.moving() || mesh_.topoChanging()) return false;
        ITstream ddt(mesh_.schemes().ddtScheme("ddt(" + f0.name() + ")"));
        ITstream div(mesh_.schemes().divScheme("div(xiPhi," + f0.name() + ")"));
        if (ddt.size() < 1 || div.size() < 2) return false;
        const word timeScheme(ddt);
        const word integration(div);
        const word interpolation(div);
        if
        (
            (timeScheme != "Euler" && timeScheme != "steadyState")
         || integration != "Gauss"
         || interpolation != "upwind"
        )
        {
            return false;
        }
        scalar eqRelax = 1.0;
        if (mesh_.solution().relaxEquation(f0.name(), eqRelax) && eqRelax != 1.0)
        {
            return false;
        }
        return true;
    }

    void exchangeSweepHalos(const PtrList<volScalarField>& f) const
    {
        if (!Pstream::parRun() || procPatches_.empty()) return;

        auto& pool = gsisThreadPool::instance();
        forAll(procPatches_, pp)
        {
            const List<procSendEntry>& sMap = sweepSendMap_[pp];
            scalar* dst = sweepSendBufs_[pp].data();
            pool.parallelFor
            (
                0, sMap.size(), 1024,
                [&](const label, const label a, const label b)
                {
                    for (label idx = a; idx < b; ++idx)
                    {
                        dst[idx] = f[sMap[idx].dv].primitiveField()[sMap[idx].cell];
                    }
                }
            );
        }

        const label startOfRequests = UPstream::nRequests();
        forAll(procPatches_, pp)
        {
            if (sweepRecvCounts_[pp] > 0)
            {
                UIPstream::read
                (
                    UPstream::commsTypes::nonBlocking,
                    procNeighb_[pp],
                    sweepRecvBufs_[pp],
                    procTag_[pp],
                    procComm_[pp]
                );
            }
        }
        forAll(procPatches_, pp)
        {
            if (!sweepSendMap_[pp].empty())
            {
                UOPstream::write
                (
                    UPstream::commsTypes::nonBlocking,
                    procNeighb_[pp],
                    sweepSendBufs_[pp],
                    procTag_[pp],
                    procComm_[pp]
                );
            }
        }
        UPstream::waitRequests(startOfRequests);
    }

    void exchangeProcessorHalos
    (
        PtrList<volScalarField>& f,
        const bool updateBoundaryFields
    ) const
    {
        auto& pool = gsisThreadPool::instance();
        if (Pstream::parRun() && !procPatches_.empty())
        {
            forAll(procPatches_, pp)
            {
                const label nFaces = procPatchSizes_[pp];
                if (!nFaces) continue;
                const labelUList& fc = mesh_.boundary()[procPatches_[pp]].faceCells();
                scalar* dst = fullSendBufs_[pp].data();
                pool.parallelFor
                (
                    0, nDV_, 32,
                    [&](const label, const label dv0, const label dv1)
                    {
                        for (label dv = dv0; dv < dv1; ++dv)
                        {
                            const scalarField& fCells = f[dv].primitiveField();
                            scalar* row = dst + dv*nFaces;
                            for (label pf = 0; pf < nFaces; ++pf)
                            {
                                row[pf] = fCells[fc[pf]];
                            }
                        }
                    }
                );
            }

            const label startOfRequests = UPstream::nRequests();
            forAll(procPatches_, pp)
            {
                if (!procPatchSizes_[pp]) continue;
                UIPstream::read
                (
                    UPstream::commsTypes::nonBlocking,
                    procNeighb_[pp],
                    fullRecvBufs_[pp],
                    procTag_[pp],
                    procComm_[pp]
                );
            }
            forAll(procPatches_, pp)
            {
                if (!procPatchSizes_[pp]) continue;
                UOPstream::write
                (
                    UPstream::commsTypes::nonBlocking,
                    procNeighb_[pp],
                    fullSendBufs_[pp],
                    procTag_[pp],
                    procComm_[pp]
                );
            }
            UPstream::waitRequests(startOfRequests);

            if (updateBoundaryFields)
            {
                forAll(procPatches_, pp)
                {
                    const label p = procPatches_[pp];
                    const label nFaces = procPatchSizes_[pp];
                    if (!nFaces) continue;
                    const scalar* src = fullRecvBufs_[pp].cdata();
                    pool.parallelFor
                    (
                        0, nDV_, 32,
                        [&](const label, const label dv0, const label dv1)
                        {
                            for (label dv = dv0; dv < dv1; ++dv)
                            {
                                fvPatchScalarField& pfld = f[dv].boundaryFieldRef()[p];
                                const scalar* row = src + dv*nFaces;
                                for (label pf = 0; pf < nFaces; ++pf)
                                {
                                    pfld[pf] = row[pf];
                                }
                            }
                        }
                    );
                }
            }
        }

        if (updateBoundaryFields && !cyclicPatches_.empty())
        {
            forAll(cyclicPatches_, k)
            {
                const label p = cyclicPatches_[k];
                const fvPatch& patch = mesh_.boundary()[p];
                const cyclicFvPatch& cyclic = refCast<const cyclicFvPatch>(patch);
                const labelUList& remote = cyclic.neighbFvPatch().faceCells();
                const label nFaces = patch.size();
                pool.parallelFor
                (
                    0, nDV_, 32,
                    [&](const label, const label dv0, const label dv1)
                    {
                        for (label dv = dv0; dv < dv1; ++dv)
                        {
                            const scalarField& fCells = f[dv].primitiveField();
                            fvPatchScalarField& pfld = f[dv].boundaryFieldRef()[p];
                            for (label pf = 0; pf < nFaces; ++pf)
                            {
                                pfld[pf] = fCells[remote[pf]];
                            }
                        }
                    }
                );
            }
        }
    }

    void correctBoundariesCoalesced
    (
        PtrList<volScalarField>& f,
        dvmBoundaryCache* cache = nullptr
    ) const
    {
        auto evalDv = [&](const label dv)
        {
            auto& bf = f[dv].boundaryFieldRef();
            forAll(nonCoupledPatches_, k)
            {
                const label p = nonCoupledPatches_[k];
                bf[p].evaluate();
            }
        };

        auto& pool = gsisThreadPool::instance();
        if (pool.nThreads() <= 1 || nDV_ < 64)
        {
            for (label dv = 0; dv < nDV_; ++dv) evalDv(dv);
        }
        else
        {
            // Warm up diffuse-wall and Maxwellian shape cache on main thread first
            evalDv(0);
            if (nDV_ > 1) evalDv(nDV_ - 1);
            if (nDV_ > 2)
            {
                if (cache) cache->setWallStatesFrozen(true);
                try
                {
                    pool.parallelFor
                    (
                        1, nDV_ - 1, 32,
                        [&](const label, const label dv0, const label dv1)
                        {
                            for (label dv = dv0; dv < dv1; ++dv) evalDv(dv);
                        }
                    );
                }
                catch (...)
                {
                    if (cache) cache->setWallStatesFrozen(false);
                    throw;
                }
                if (cache) cache->setWallStatesFrozen(false);
            }
        }
        exchangeProcessorHalos(f, true);
    }

    FixedList<scalar, 2> solveAll
    (
        PtrList<volScalarField>& f,
        const List<scalarField>& rhsSources,
        const scalarField* invTau,
        const List<scalarField>& iterationStart
    ) const
    {
        ITstream ddt(mesh_.schemes().ddtScheme("ddt(" + f[0].name() + ")"));
        const word timeScheme(ddt);
        const scalar inverseDt =
            timeScheme == "steadyState" ? scalar(0) : 1.0/mesh_.time().deltaTValue();

        const label nCells = mesh_.nCells();
        const label nStencils = stencils_.size();
        auto& pool = gsisThreadPool::instance();
        const label nThreads = pool.nThreads();

        struct bcEntry
        {
            label cell;
            scalar diagAdd;
            scalar rhsAdd;
        };
        List<List<bcEntry>> bcTerms(nDV_);

        label totalNcFaces = 0;
        forAll(nonCoupledPatches_, k)
        {
            totalNcFaces += mesh_.boundary()[nonCoupledPatches_[k]].size();
        }

        if (totalNcFaces > 0)
        {
            pool.parallelFor
            (
                0, nStencils, 2,
                [&](const label, const label g0, const label g1)
                {
                    for (label g = g0; g < g1; ++g)
                    {
                        const velocityStencil& s = stencils_[g];
                        forAll(s.velocities, idx)
                        {
                            const label dv = s.velocities[idx];
                            DynamicList<bcEntry> entries(totalNcFaces);
                            forAll(nonCoupledPatches_, k)
                            {
                                const label p = nonCoupledPatches_[k];
                                const fvPatchScalarField& pfld = f[dv].boundaryField()[p];
                                const scalarField& bFlux = s.nonCoupledFlux[k];
                                const label nFaces = pfld.size();
                                const labelUList& fc = pfld.patch().faceCells();
                                if (isA<mixedFvPatchScalarField>(pfld))
                                {
                                    const mixedFvPatchScalarField& mf =
                                        refCast<const mixedFvPatchScalarField>(pfld);
                                    const scalarField& vf = mf.valueFraction();
                                    const scalarField& rv = mf.refValue();
                                    const scalarField& rg = mf.refGrad();
                                    const scalarField& dc = pfld.patch().deltaCoeffs();
                                    for (label pf = 0; pf < nFaces; ++pf)
                                    {
                                        const scalar oneMinusVf = 1.0 - vf[pf];
                                        const scalar dAdd = bFlux[pf]*oneMinusVf;
                                        const scalar rAdd =
                                            -bFlux[pf]*(vf[pf]*rv[pf] + oneMinusVf*rg[pf]/dc[pf]);
                                        if (dAdd != 0 || rAdd != 0)
                                        {
                                            entries.append(bcEntry{fc[pf], dAdd, rAdd});
                                        }
                                    }
                                }
                                else
                                {
                                    tmp<scalarField> weights(new scalarField(nFaces));
                                    scalarField& wRef = weights.ref();
                                    for (label pf = 0; pf < nFaces; ++pf)
                                    {
                                        wRef[pf] = bFlux[pf] >= 0 ? scalar(1) : scalar(0);
                                    }
                                    const scalarField internal(pfld.valueInternalCoeffs(weights));
                                    const scalarField boundary(pfld.valueBoundaryCoeffs(weights));
                                    for (label pf = 0; pf < nFaces; ++pf)
                                    {
                                        const scalar dAdd = bFlux[pf]*internal[pf];
                                        const scalar rAdd = -bFlux[pf]*boundary[pf];
                                        if (dAdd != 0 || rAdd != 0)
                                        {
                                            entries.append(bcEntry{fc[pf], dAdd, rAdd});
                                        }
                                    }
                                }
                            }
                            bcTerms[dv].transfer(entries);
                        }
                    }
                }
            );
        }

        const bool singlePassExact =
            !Pstream::parRun() && !hasCyclic_ && allAcyclic_;

        List<scalarField> tStencilDiag(nThreads, scalarField(nCells));
        List<scalarField> tDiag(nThreads, scalarField(nCells));
        List<scalarField> tRhs(nThreads, scalarField(nCells));
        scalarList tMaxVal(nThreads, VSMALL);

        boolList stencilActive(nStencils, true);
        scalarField stencilDiff(nStencils + 1, 0.0);

        const label sweepLimit = singlePassExact ? label(1) : maxSweeps_;

        for (label sweep = 0; sweep < sweepLimit; ++sweep)
        {
            if (Pstream::parRun() && !procPatches_.empty())
            {
                exchangeSweepHalos(f);
            }

            stencilDiff = 0.0;
            tMaxVal = VSMALL;

            pool.parallelFor
            (
                0, nStencils, 2,
                [&](const label tid, const label g0, const label g1)
                {
                    scalarField& stencilDiag = tStencilDiag[tid];
                    scalarField& diag = tDiag[tid];
                    scalarField& rhs = tRhs[tid];
                    scalar locMax = tMaxVal[tid];

                    for (label g = g0; g < g1; ++g)
                    {
                        if (!stencilActive[g]) continue;

                        const velocityStencil& s = stencils_[g];
                        const scalarField& outflow = s.outflow;
                        const labelList& order = s.order;
                        const labelList& start = s.start;
                        const labelList& donor = s.donor;
                        const scalarField& coeff = s.coefficient;

                        if (invTau)
                        {
                            const scalarField& itau = *invTau;
                            for (label c = 0; c < nCells; ++c)
                            {
                                stencilDiag[c] = inverseDt + itau[c] + outflow[c];
                            }
                        }
                        else
                        {
                            for (label c = 0; c < nCells; ++c)
                            {
                                stencilDiag[c] = inverseDt + outflow[c];
                            }
                        }

                        scalar sDiff = 0.0;

                        forAll(s.velocities, idx)
                        {
                            const label dv = s.velocities[idx];
                            const scalarField& src = rhsSources[dv];
                            scalarField& fVals = f[dv].primitiveFieldRef();

                            diag = stencilDiag;

                            if (inverseDt > 0)
                            {
                                const scalarField& old = f[dv].oldTime().primitiveField();
                                for (label c = 0; c < nCells; ++c)
                                {
                                    rhs[c] = inverseDt*old[c] + src[c];
                                }
                            }
                            else
                            {
                                rhs = src;
                            }

                            const List<bcEntry>& bce = bcTerms[dv];
                            forAll(bce, b)
                            {
                                diag[bce[b].cell] += bce[b].diagAdd;
                                rhs[bce[b].cell] += bce[b].rhsAdd;
                            }

                            const List<procIncomingEntry>& pIn = s.procIncomingByDv[idx];
                            forAll(pIn, e)
                            {
                                const procIncomingEntry& pe = pIn[e];
                                rhs[pe.cell] += pe.coeff*sweepRecvBufs_[pe.pp][pe.slot];
                            }

                            for (label i = 0; i < nCells; ++i)
                            {
                                const label c = order[i];
                                scalar val = rhs[c];
                                const label kEnd = start[c + 1];
                                for (label k = start[c]; k < kEnd; ++k)
                                {
                                    val += coeff[k]*fVals[donor[k]];
                                }
                                const scalar updated = val/diag[c];
                                const scalar diff = mag(updated - fVals[c]);
                                if (diff > sDiff) sDiff = diff;
                                const scalar absU = mag(updated);
                                if (absU > locMax) locMax = absU;
                                fVals[c] = updated;
                            }
                        }
                        stencilDiff[g] = sDiff;
                    }
                    tMaxVal[tid] = locMax;
                }
            );

            if (singlePassExact) break;

            scalar localMaxVal = VSMALL;
            for (label tid = 0; tid < nThreads; ++tid)
            {
                if (tMaxVal[tid] > localMaxVal) localMaxVal = tMaxVal[tid];
            }
            stencilDiff[nStencils] = localMaxVal;
            Pstream::listCombineGather(stencilDiff, maxEqOp<scalar>());
            Pstream::broadcast(stencilDiff);

            const scalar threshold = tolerance_*max(stencilDiff[nStencils], VSMALL);
            bool anyActive = false;
            for (label g = 0; g < nStencils; ++g)
            {
                if (stencilActive[g])
                {
                    if (stencilDiff[g] <= threshold)
                    {
                        stencilActive[g] = false;
                    }
                    else
                    {
                        anyActive = true;
                    }
                }
            }
            if (!anyActive) break;
        }

        scalarList tChange(nThreads, 0.0);
        tMaxVal = VSMALL;
        pool.parallelFor
        (
            0, nDV_, 32,
            [&](const label tid, const label dv0, const label dv1)
            {
                scalar lc = tChange[tid];
                scalar lv = tMaxVal[tid];
                for (label dv = dv0; dv < dv1; ++dv)
                {
                    const scalarField& fNow = f[dv].primitiveField();
                    const scalarField& fStart = iterationStart[dv];
                    for (label c = 0; c < nCells; ++c)
                    {
                        const scalar ch = mag(fNow[c] - fStart[c]);
                        if (ch > lc) lc = ch;
                        const scalar av = mag(fNow[c]);
                        if (av > lv) lv = av;
                    }
                }
                tChange[tid] = lc;
                tMaxVal[tid] = lv;
            }
        );

        scalar maxChange = 0.0;
        scalar maxValue = VSMALL;
        for (label tid = 0; tid < nThreads; ++tid)
        {
            if (tChange[tid] > maxChange) maxChange = tChange[tid];
            if (tMaxVal[tid] > maxValue) maxValue = tMaxVal[tid];
        }

        return FixedList<scalar, 2>{maxChange, maxValue};
    }
};

}

#endif
