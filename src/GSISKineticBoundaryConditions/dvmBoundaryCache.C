#include "dvmBoundaryCache.H"
#include <cmath>
#include "coupledPolyPatch.H"
#include "dvmVelocityGrid.H"

namespace Foam
{
defineTypeNameAndDebug(dvmBoundaryCache,0);
dvmBoundaryCache::dvmBoundaryCache(const fvMesh& mesh,const word& dictName)
: regIOobject(IOobject("dvmBoundaryCache_"+dictName,mesh.time().constant(),mesh,
    IOobject::NO_READ,IOobject::NO_WRITE)),mesh_(mesh),
  wallRho_(IOobject("dvmWallDensity",mesh.time().timeName(),mesh,
    IOobject::NO_READ,IOobject::AUTO_WRITE),mesh,dimensionedScalar(dimDensity,0)),
  wallT_(IOobject("dvmWallTemperature",mesh.time().timeName(),mesh,
    IOobject::NO_READ,IOobject::AUTO_WRITE),mesh,dimensionedScalar(dimTemperature,0))
{
    const IOdictionary dict(IOobject(dictName,mesh.time().constant(),mesh,
        IOobject::READ_IF_PRESENT,IOobject::NO_WRITE,false));
    minTemperature_=dict.lookupOrDefault<scalar>("minTemperature",VSMALL);
    minDistribution_=dict.lookupOrDefault<scalar>("minDistribution",0.0);
    if (mesh.foundObject<IOdictionary>("GSISProperties"))
    {
        const IOdictionary& gp=mesh.lookupObject<IOdictionary>("GSISProperties");
        if (gp.found("gasModel"))
            gasConstant_=gp.subDict("gasModel").lookupOrDefault<scalar>("R",gasConstant_);
    }
    else
    {
        const IOdictionary gp(IOobject("GSISProperties",mesh.time().constant(),mesh,
            IOobject::READ_IF_PRESENT,IOobject::NO_WRITE,false));
        if (gp.found("gasModel"))
            gasConstant_=gp.subDict("gasModel").lookupOrDefault<scalar>("R",gasConstant_);
    }
    readDvmVelocityGrid(dict,xi_,weights_);
    reflection_.reset(new velocityReflection(xi_,weights_));
    boundaries_=mergedBoundaryControls(mesh,dict.optionalSubDict("boundaries"));
    const dictionary& boundaries=boundaries_;
    cll_.reset(new cllOperatorCache(xi_,weights_,commonBoundaryProperties(mesh).optionalSubDict("CLL")));
    wallSnapshot_.setSize(mesh.boundary().size());
    scatteringValues_.setSize(mesh.boundary().size());
    scatteringValid_.setSize(mesh.boundary().size());
    scatteredPatch_.setSize(mesh.boundary().size(),false);
    forAll(scatteredPatch_,p)
    {
        const auto state=boundaries.optionalSubDict("wallStates").optionalSubDict(mesh.boundary()[p].name());
        scatteredPatch_[p]=!wallScatteringParameters(state).diffuse();
        if (!scatteredPatch_[p]) continue;
        wallSnapshot_[p].setSize(mesh.boundary()[p].size());
        scatteringValues_[p].setSize(mesh.boundary()[p].size());
        scatteringValid_[p].setSize(mesh.boundary()[p].size(),false);
    }
    predictedWall_.setSize(mesh.boundary().size());
    wallStateValid_.setSize(mesh.boundary().size());
    forAll(predictedWall_,p)
    {
        predictedWall_[p].setSize(mesh.boundary()[p].size(),false);
        wallStateValid_[p].setSize(mesh.boundary()[p].size(),false);
    }
}
void dvmBoundaryCache::storeWall
(label p,label f,const dvmDiffuseWallState& state,bool predicted)
{
    if (!std::isfinite(state.rho) || !std::isfinite(state.T) || state.rho<=0 || state.T<=0)
        FatalErrorInFunction << "Nonpositive Eq. (39) wall prediction. Reduce macro "
            << "relaxation/projection weight." << exit(FatalError);
    wallRho_.boundaryFieldRef()[p][f]=state.rho;
    wallT_.boundaryFieldRef()[p][f]=state.T;
    predictedWall_[p][f]=predicted;
    wallStateValid_[p][f]=true;
}
dvmDiffuseWallState dvmBoundaryCache::wallState(label p,label f) const
{
    return {wallRho_.boundaryField()[p][f],wallT_.boundaryField()[p][f]};
}
void dvmBoundaryCache::clearWallPredictions()
{
    forAll(predictedWall_,p)
    {
        predictedWall_[p]=false;
        wallStateValid_[p]=false;
    }
}
scalar dvmBoundaryCache::scatteredValue
(
    label p,label f,label dv,const dictionary& state,const vector& U,
    scalar T,scalar R,scalar minT
)
{
    if (!synchronized_ || !scatteredPatch_[p])
        FatalErrorInFunction << "CLL wall snapshot was not initialized." << exit(FatalError);
    if (!scatteringValid_[p][f])
    {
        const bool predicted=wallPrediction(p,f);
        const scalar guess=predicted ? wallState(p,f).T : T;
        const auto result=cll_->wall(wallSnapshot_[p][f],mesh_.boundary()[p].nf()()[f],
            U,guess,R,state,minT,predicted);
        scatteringValues_[p][f]=result.incoming;
        storeWall(p,f,{result.effectiveDensity,result.temperature},predicted);
        scatteringValid_[p][f]=true;
    }
    return scatteringValues_[p][f][dv];
}
dvmBoundaryCache& dvmBoundaryCache::New(const fvMesh& mesh,const word& name)
{
    const word key="dvmBoundaryCache_"+name;
    if (!mesh.foundObject<dvmBoundaryCache>(key))
        return regIOobject::store(new dvmBoundaryCache(mesh,name));
    return mesh.lookupObjectRef<dvmBoundaryCache>(key);
}
void dvmBoundaryCache::synchronize(const PtrList<volScalarField>& fields)
{
    if (fields.size()!=xi_.size())
        FatalErrorInFunction << "DVM boundary velocity table mismatch" << exit(FatalError);
    outgoingMass_.setSize(mesh_.boundary().size());
    outgoingEnergy_.setSize(mesh_.boundary().size());
    forAll(mesh_.boundary(),p)
    {
        const auto& patch=mesh_.boundary()[p];
        outgoingMass_[p].setSize(patch.size()); outgoingMass_[p]=0;
        outgoingEnergy_[p].setSize(patch.size()); outgoingEnergy_[p]=0;
        if (patch.coupled() || patch.type()=="empty" || !patch.size()) continue;
        forAll(patch,f)
        {
            if (!predictedWall_[p][f]) wallStateValid_[p][f]=false;
        }
        if (scatteredPatch_[p])
        {
            scatteringValid_[p]=false;
            forAll(patch,f)
            {
                wallSnapshot_[p][f].setSize(xi_.size());
                forAll(xi_,dv) wallSnapshot_[p][f][dv]=fields[dv][patch.faceCells()[f]];
            }
        }
        const vectorField normal(patch.nf());
        const labelUList& faceCells=patch.faceCells();
        forAll(xi_,dv)
        {
            const scalarField& fCells=fields[dv].primitiveField();
            const scalar w=weights_[dv];
            const scalar eHalf=0.5*magSqr(xi_[dv]);
            forAll(patch,f)
            {
                const scalar vn=xi_[dv]&normal[f];
                if (vn>0)
                {
                    const scalar flux=w*vn*fCells[faceCells[f]];
                    outgoingMass_[p][f]+=flux;
                    outgoingEnergy_[p][f]+=eHalf*flux;
                }
            }
        }
    }
    synchronized_=true;
}
void dvmBoundaryCache::changed(label dv,const scalarField& before,const scalarField& after)
{
    if (!synchronized_) return;
    const scalar w=weights_[dv];
    const scalar eHalf=0.5*magSqr(xi_[dv]);
    forAll(mesh_.boundary(),p)
    {
        const auto& patch=mesh_.boundary()[p];
        if (patch.coupled() || patch.type()=="empty" || !patch.size()) continue;
        const vectorField normal(patch.nf());
        const labelUList& faceCells=patch.faceCells();
        forAll(patch,f)
        {
            const scalar vn=xi_[dv]&normal[f];
            if (vn<=0) continue;
            const label c=faceCells[f];
            const scalar diff=after[c]-before[c];
            if (diff==0) continue;
            const scalar flux=w*vn*diff;
            outgoingMass_[p][f]+=flux;
            outgoingEnergy_[p][f]+=eHalf*flux;
            if (!predictedWall_[p][f]) wallStateValid_[p][f]=false;
        }
    }
}
bool dvmBoundaryCache::outgoing(label p,label f,scalar& mass,scalar& energy) const
{
    if (!synchronized_) return false;
    mass=outgoingMass_[p][f]; energy=outgoingEnergy_[p][f]; return true;
}
const dvmBoundaryCache::Shape& dvmBoundaryCache::shape
(const vector& n,const vector& U,scalar T,scalar R) const
{
    const std::array<scalar,8> key{n.x(),n.y(),n.z(),U.x(),U.y(),U.z(),T,R};
    const auto found=shapes_.find(key);
    if (found!=shapes_.end()) return found->second;
    // Bound storage for time-varying wall/far-field states.
    if (shapes_.size()>=128) shapes_.clear();
    Shape value; value.values.setSize(xi_.size());
    forAll(xi_,i)
    {
        value.values[i]=std::exp(-magSqr(xi_[i]-U)/(2*max(R*T,VSMALL)));
        const scalar wf=weights_[i]*value.values[i];
        value.normalizer+=wf;
        value.incoming+=min(xi_[i]&n,scalar(0))*wf;
    }
    return shapes_.emplace(key,std::move(value)).first->second;
}
scalar dvmBoundaryCache::normalizedValue(label dv,const vector& U,scalar T,scalar R) const
{
    const auto& data=shape(Zero,U,T,R);
    return data.values[dv]/max(data.normalizer,VSMALL);
}
const dvmBoundaryCache::Shape& dvmBoundaryCache::maxwellianShape
(const vector& U,scalar T,scalar R) const
{
    return shape(Zero,U,T,R);
}
scalar dvmBoundaryCache::wallDensity(scalar mass,const vector& n,const vector& U,scalar T,scalar R) const
{
    const auto& data=shape(n,U,T,R);
    if (data.incoming>=-VSMALL)
        FatalErrorInFunction << "Velocity grid does not resolve reflected wall Maxwellian"
            << exit(FatalError);
    return max(mass,scalar(0))*data.normalizer/(-data.incoming);
}

void dvmBoundaryCache::configurePeriodic()
{
    if (periodicConfigured_) return;
    periodicMap_.setSize(mesh_.boundary().size());
    periodicValues_.setSize(mesh_.boundary().size());
    forAll(mesh_.boundary(),p)
    {
        const auto& patch=mesh_.boundary()[p];
        if (!patch.coupled()) continue;
        if (patch.type()!="processor" && patch.type()!="cyclic" && patch.type()!="processorCyclic")
            FatalErrorInFunction << "DVM does not support coupled patch " << patch.type()
                << "; AMI/nonconformal velocity remapping is not implemented" << exit(FatalError);
        const auto& coupled=refCast<const coupledPolyPatch>(patch.patch());
        if (coupled.parallel() || patch.size()==0) continue;
        hasRotated_=true;
        const auto& tensors=coupled.forwardT();
        periodicMap_[p].setSize(patch.size());
        periodicValues_[p].setSize(xi_.size());
        for (auto& values : periodicValues_[p]) values.setSize(patch.size(),0);
        forAll(patch,f)
        {
            auto& map=periodicMap_[p][f]; map.setSize(xi_.size(),-1);
            boolList used(xi_.size(),false);
            const tensor& rotation=tensors[tensors.size()==1 ? 0:f];
            forAll(xi_,i)
            {
                const vector donor=transform(rotation.T(),xi_[i]);
                forAll(xi_,j)
                    if (mag(donor-xi_[j])<=1e-10*max(scalar(1),mag(xi_[i])))
                    { map[i]=j; break; }
                if (map[i]<0 || used[map[i]] || mag(weights_[map[i]]-weights_[i])>SMALL*weights_[i])
                    FatalErrorInFunction << "Rotated DVM patch " << patch.name()
                        << " requires an exact weight-preserving velocity permutation. "
                        << "This rotation does not close the configured velocity lattice; "
                        << "arbitrary-angle interpolation is intentionally rejected."
                        << exit(FatalError);
                used[map[i]]=true;
            }
        }
    }
    reduce(hasRotated_,orOp<bool>());
    periodicConfigured_=true;
}

void dvmBoundaryCache::synchronizePeriodic(const PtrList<volScalarField>& fields)
{
    configurePeriodic();
    if (!hasRotated_) return;
    if (!exchange_)
    {
        wordList types(mesh_.boundary().size(),"zeroGradient");
        forAll(types,p)
            if (mesh_.boundary()[p].coupled() || mesh_.boundary()[p].type()=="empty")
                types[p]=mesh_.boundary()[p].type();
        exchange_.reset(new volScalarField(IOobject("dvmPeriodicExchange",mesh_.time().timeName(),
            mesh_,IOobject::NO_READ,IOobject::NO_WRITE,false),mesh_,
            dimensionedScalar(fields[0].dimensions(),0),types));
    }
    List<List<scalarField>> received(mesh_.boundary().size());
    forAll(received,p) if (rotated(p)) received[p].setSize(xi_.size());
    forAll(fields,dv)
    {
        exchange_().primitiveFieldRef()=fields[dv].primitiveField();
        exchange_().correctBoundaryConditions();
        forAll(received,p) if (rotated(p))
            received[p][dv]=exchange_().boundaryField()[p].patchNeighbourField();
    }
    forAll(received,p) if (rotated(p))
    {
        const auto& patch=mesh_.boundary()[p];
        const vectorField normal(patch.nf());
        forAll(xi_,dv) forAll(patch,f)
            periodicValues_[p][dv][f]=(xi_[dv]&normal[f])<0
                ? received[p][periodicMap_[p][f][dv]][f] : fields[dv][patch.faceCells()[f]];
    }
}
}
