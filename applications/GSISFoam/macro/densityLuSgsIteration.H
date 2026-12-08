#ifndef densityLuSgsIteration_H
#define densityLuSgsIteration_H

#include "fvCFD.H"
#include "transportModel.H"
#include <cmath>

namespace Foam
{

// Conservative, matrix-free LU-SGS response to the unchanged FV residual.
// Rank-local triangular factors exchange coupled increments between refinements.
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
    const fvMesh& mesh_;
    const gsisTransportModel& transport_;
    scalar cfl_, relaxation_, minDensity_, minTemperature_;
    label sweeps_;
    wordList patchTypes_;
    labelList facePatch_, faceLocal_;
    boolList fixedCells_;
    mutable label limitedCount_ = 0;
    mutable scalar minLimitedStep_ = 1.0;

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
      facePatch_(mesh.nFaces(),-1),faceLocal_(mesh.nFaces(),-1),fixedCells_(fixedCells)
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
        Info<< "Density macro LU-SGS: conservative coupled increments, sweeps="
            << sweeps_ << ", CFL=" << cfl_ << ", relaxation=" << relaxation_ << nl;
    }

    void solve
    (
        volScalarField& rho, volVectorField& U, volScalarField& T,
        volScalarField& rhoE, const volScalarField& massResidual,
        const volVectorField& momentumResidual, const volScalarField& energyResidual,
        const volScalarField& timeDiagonal,
        bool solveMass, bool solveMomentum, bool solveEnergy
    ) const
    {
        const scalar gamma=transport_.Cp().value()/transport_.Cv().value();
        const label count=mesh_.nCells(), internal=mesh_.nInternalFaces();
        const scalarField& volume=mesh_.V();
        const labelUList& owner=mesh_.owner();
        const labelUList& neighbour=mesh_.neighbour();
        const vectorField& sf=mesh_.Sf().primitiveField();
        scalarField radius(count,0), diagonal(timeDiagonal.primitiveField());
        scalarField gammaFace(mesh_.nFaces(),0);
        List<scalarField> ghostRho(mesh_.boundary().size()), ghostE(mesh_.boundary().size());
        List<vectorField> ghostU(mesh_.boundary().size());
        const auto nu=[&](scalar density,scalar temperature)
        {
            return transport_.mu(temperature)/density
                *max(scalar(1),gamma/transport_.Pr().value());
        };
        forAll(neighbour,f)
        {
            const label i=owner[f],j=neighbour[f];
            const scalar area=mag(sf[f]);
            const vector n=sf[f]/area;
            const scalar invDistance=mesh_.deltaCoeffs()[f];
            gammaFace[f]=max(mag(U[i] & n)+sqrt(gamma*transport_.R().value()*T[i]),
                              mag(U[j] & n)+sqrt(gamma*transport_.R().value()*T[j]))
                +2*max(nu(rho[i],T[i]),nu(rho[j],T[j]))*invDistance;
            radius[i]+=gammaFace[f]*area/volume[i];
            radius[j]+=gammaFace[f]*area/volume[j];
        }
        forAll(mesh_.boundary(),p)
        {
            const fvPatch& patch=mesh_.boundary()[p];
            if (patch.type()=="empty") continue;
            if (patch.coupled())
            {
                ghostRho[p]=rho.boundaryField()[p].patchNeighbourField();
                ghostU[p]=U.boundaryField()[p].patchNeighbourField();
                ghostE[p]=rhoE.boundaryField()[p].patchNeighbourField();
            }
            const vectorField normals(patch.nf());
            forAll(patch,pf)
            {
                const label f=patch.start()+pf,i=patch.faceCells()[pf];
                scalar speed=mag(U[i] & normals[pf])+sqrt(gamma*transport_.R().value()*T[i]);
                if (patch.coupled())
                {
                    const scalar density=ghostRho[p][pf];
                    const vector velocity=ghostU[p][pf];
                    const scalar temperature=(ghostE[p][pf]/density-0.5*magSqr(velocity))
                        /transport_.Cv().value();
                    speed=max(speed,mag(velocity & normals[pf])
                        +sqrt(gamma*transport_.R().value()*temperature));
                    const scalar viscosity=max(nu(rho[i],T[i]),nu(density,temperature));
                    gammaFace[f]=speed+2*viscosity*mesh_.deltaCoeffs().boundaryField()[p][pf];
                }
                else
                {
                    // Non-coupled kinetic boundaries use molecular half-range flux
                    // increments (O(sqrt(RT))), not continuum viscous wall stencils.
                    gammaFace[f]=speed;
                }
                radius[i]+=gammaFace[f]*mesh_.magSf().boundaryField()[p][pf]/volume[i];
            }
        }
        forAll(diagonal,c) diagonal[c]+=(0.5+1/cfl_)*radius[c];
        List<state> rhs(count,state(0.0)), delta(count,state(0.0)), forward(count,state(0.0));
        forAll(rhs,c)
        {
            if (fixedCells_[c]) continue;
            if (solveMass) rhs[c][0]=massResidual[c];
            if (solveMomentum)
                for (direction d=0;d<3;++d) rhs[c][d+1]=momentumResidual[c][d];
            if (solveEnergy) rhs[c][4]=energyResidual[c];
        }
        autoPtr<volScalarField> drPtr, dePtr;
        autoPtr<volVectorField> dmPtr;
        List<scalarField> ghostDr(mesh_.boundary().size()),ghostDe(mesh_.boundary().size());
        List<vectorField> ghostDm(mesh_.boundary().size());
        if (sweeps_>1)
        {
            const IOobject drIO("luSgsDeltaRho",mesh_.time().timeName(),mesh_,
                                IOobject::NO_READ,IOobject::NO_WRITE,false);
            const IOobject dmIO("luSgsDeltaMomentum",mesh_.time().timeName(),mesh_,
                                IOobject::NO_READ,IOobject::NO_WRITE,false);
            const IOobject deIO("luSgsDeltaEnergy",mesh_.time().timeName(),mesh_,
                                IOobject::NO_READ,IOobject::NO_WRITE,false);
            drPtr.reset(new volScalarField(drIO,mesh_,dimensionedScalar("zero",rho.dimensions(),0),patchTypes_));
            dmPtr.reset(new volVectorField(dmIO,mesh_,dimensionedVector("zero",(rho*U)().dimensions(),vector::zero),patchTypes_));
            dePtr.reset(new volScalarField(deIO,mesh_,dimensionedScalar("zero",rhoE.dimensions(),0),patchTypes_));
        }
        const auto offDiagonal=[&](label c,label f,const state& value)
        {
            scalar density,energy,area;
            vector velocity,n;
            if (f<internal)
            {
                const bool own=owner[f]==c;
                const label j=own ? neighbour[f]:owner[f];
                density=rho[j]; velocity=U[j]; energy=rhoE[j];
                area=mag(sf[f]); n=(own ? 1:-1)*sf[f]/area;
            }
            else
            {
                const label p=facePatch_[f],pf=faceLocal_[f];
                density=ghostRho[p][pf];velocity=ghostU[p][pf];energy=ghostE[p][pf];
                area=mesh_.magSf().boundaryField()[p][pf];
                n=mesh_.Sf().boundaryField()[p][pf]/area;
            }
            state flux=eulerJacobianAction(density,velocity,energy,gamma,n,value);
            for (label k=0;k<5;++k)
                flux[k]=0.5*area/volume[c]*(flux[k]-gammaFace[f]*value[k]);
            return flux;
        };
        for (label sweep=0;sweep<sweeps_;++sweep)
        {
            List<state> linearResidual(rhs);
            if (sweep>0)
            {
                volScalarField& dr=drPtr();
                volVectorField& dm=dmPtr();
                volScalarField& de=dePtr();
                forAll(delta,c)
                {
                    dr[c]=delta[c][0];dm[c]=vector(delta[c][1],delta[c][2],delta[c][3]);
                    de[c]=delta[c][4];
                }
                dr.correctBoundaryConditions();dm.correctBoundaryConditions();de.correctBoundaryConditions();
                forAll(mesh_.boundary(),p) if (mesh_.boundary()[p].coupled())
                {
                    ghostDr[p]=dr.boundaryField()[p].patchNeighbourField();
                    ghostDm[p]=dm.boundaryField()[p].patchNeighbourField();
                    ghostDe[p]=de.boundaryField()[p].patchNeighbourField();
                }
                forAll(delta,c)
                {
                    if (fixedCells_[c])
                    {
                        linearResidual[c]=state(0.0);
                        continue;
                    }
                    for (label k=0;k<5;++k) linearResidual[c][k]-=diagonal[c]*delta[c][k];
                    for (label f:mesh_.cells()[c])
                    {
                        state other(0.0);
                        if (f<internal) other=delta[owner[f]==c ? neighbour[f]:owner[f]];
                        else
                        {
                            const label p=facePatch_[f],pf=faceLocal_[f];
                            if (!mesh_.boundary()[p].coupled()) continue;
                            const vector m=ghostDm[p][pf];
                            other=state{ghostDr[p][pf],m.x(),m.y(),m.z(),ghostDe[p][pf]};
                        }
                        const state product=offDiagonal(c,f,other);
                        for (label k=0;k<5;++k) linearResidual[c][k]-=product[k];
                    }
                }
            }
            for (label c=0;c<count;++c)
            {
                if (fixedCells_[c])
                {
                    forward[c]=state(0.0);
                    continue;
                }
                state value(linearResidual[c]);
                for (label f:mesh_.cells()[c]) if (f<internal)
                {
                    const label j=owner[f]==c ? neighbour[f]:owner[f];
                    if (j>=c) continue;
                    const state product=offDiagonal(c,f,forward[j]);
                    for (label k=0;k<5;++k) value[k]-=product[k];
                }
                for (label k=0;k<5;++k) forward[c][k]=value[k]/diagonal[c];
            }
            for (label c=count-1;c>=0;--c)
            {
                if (fixedCells_[c]) continue;
                state value(forward[c]);
                for (label f:mesh_.cells()[c]) if (f<internal)
                {
                    const label j=owner[f]==c ? neighbour[f]:owner[f];
                    if (j<=c) continue;
                    const state product=offDiagonal(c,f,forward[j]);
                    for (label k=0;k<5;++k) value[k]-=product[k]/diagonal[c];
                }
                forward[c]=value;
                for (label k=0;k<5;++k) delta[c][k]+=value[k];
            }
            forAll(delta,c)
            {
                if (!solveMass) delta[c][0]=0;
                if (!solveMomentum) delta[c][1]=delta[c][2]=delta[c][3]=0;
                if (!solveEnergy) delta[c][4]=0;
            }
        }
        label limited=0;
        scalar minimumStep=relaxation_;
        forAll(rho,c)
        {
            if (fixedCells_[c]) continue;
            const scalar r0=rho[c],e0=rhoE[c],t0=T[c];
            const vector u0=U[c],m0=r0*u0;
            const vector stepM(delta[c][1],delta[c][2],delta[c][3]);
            scalar step=relaxation_,r=0,e=0,t=0;
            vector m(vector::zero);
            for (label trial=0;trial<60;++trial)
            {
                r=r0+step*delta[c][0];
                m=solveMomentum ? m0+step*stepM:r*u0;
                e=solveEnergy ? e0+step*delta[c][4]
                    :r*transport_.Cv().value()*t0+0.5*magSqr(m)/max(r,VSMALL);
                t=(e/max(r,VSMALL)-0.5*magSqr(m)/sqr(max(r,VSMALL)))
                    /transport_.Cv().value();
                if (std::isfinite(r) && std::isfinite(t) && r>minDensity_ && t>minTemperature_) break;
                step*=0.5;
            }
            if (!(r>minDensity_ && t>minTemperature_ && std::isfinite(t)))
                FatalErrorInFunction << "No positive LU-SGS update at cell " << c << exit(FatalError);
            if (step<relaxation_) ++limited;
            minimumStep=min(minimumStep,step);
            rho[c]=r;U[c]=m/r;rhoE[c]=e;T[c]=t;
        }
        if (limited)
        {
            limitedCount_ += limited;
            minLimitedStep_ = min(minLimitedStep_, minimumStep);
        }
    }
};

}
#endif
