// Included in lbeKineticSolver's private section.
struct linearBoundaryFace
{
    label cell=-1;
    vector n=Zero, wallU=Zero;
    scalar area=0, wallT=0, heat=0;
    word type="isothermal";
    bool wall=false, specular=false;
    wallScatteringParameters scattering;
    scalar initialRho=0,initialT=0;
    vector initialU=Zero;
    FixedList<dvmBoundaryFlux,5> cllOut{},cllIn{};
    dvmBoundaryFlux cllTemperature;
    dvmBoundaryFlux outgoing, incoming, equilibrium, reflected;
    linearThermalState kineticState{0,0}, initialPrediction{0,0};
};
word macroBoundaryUpdate_;
List<List<linearBoundaryFace>> macroBoundaryFaces_;
mutable autoPtr<surfaceScalarField> wallTemperature_, wallDensity_;
bool wallPredictionPending_=false;
mutable std::map<std::array<scalar,5>,std::unique_ptr<cllLinearOperator>> cllOperators_;

const cllLinearOperator& linearCll(const vector& n,const wallScatteringParameters& model) const
{
    const std::array<scalar,5> key{n.x(),n.y(),n.z(),model.alphaN,model.sigmaT};
    const auto found=cllOperators_.find(key);
    if (found!=cllOperators_.end()) return *found->second;
    const auto& controls=commonBoundaryProperties(mesh_).optionalSubDict("CLL");
    const label cacheSize=max(1,controls.lookupOrDefault<label>("cachedKernels",4));
    if (label(cllOperators_.size())>=cacheSize) cllOperators_.clear();
    scalarList weights(xi_.size());
    forAll(weights,i) weights[i]=weights_[i].value();
    auto value=std::make_unique<cllLinearOperator>(xi_,weights,n,U0_,T0_,
        transport_.R().value(),M0_,model,controls);
    return *cllOperators_.emplace(key,std::move(value)).first->second;
}

dictionary linearBoundaryState(label p, bool wall) const
{
    return lbeProperties_.optionalSubDict("boundaries")
        .optionalSubDict(wall ? "wallStates" : "farFieldStates")
        .optionalSubDict(mesh_.boundary()[p].name());
}

void applyLinearThermalBoundary
(label p,label face,scalarList& values,bool predict=false,scalar predictedT=0) const
{
    const auto& patch=mesh_.boundary()[p];
    if (kineticSymmetry(patch.type()))
    {
        const vector n=patch.nf()()[face];
        const auto& map=reflection_->mapping(n);
        forAll(values,i) if ((xi_[i] & n)<0)
            values[i]=M0_[map[i]]+values[map[i]]-M0_[i];
        return;
    }
    const bool wall=listedPatch(patch.name(),wallPatchNames_);
    if (!wall && !listedPatch(patch.name(),farFieldPatchNames_)) return;
    const dictionary state=linearBoundaryState(p,wall);
    const vector n=patch.nf()()[face];
    const vector u=state.get<vector>("U");
    scalar t=state.get<scalar>("T");
    scalar density=state.lookupOrDefault<scalar>("rho",rho_.boundaryField()[p][face]);
    if (state.found("p")) density=state.get<scalar>("p")/(transport_.R().value()*t);
    if (!wall && !state.found("p") && !state.found("rho"))
        FatalIOErrorInFunction(lbeProperties_) << "Far-field state needs p (or rho) on "
            << patch.name() << exit(FatalIOError);
    const word thermal=state.lookupOrDefault<word>("thermalType","isothermal");
    const scalar heat=thermal=="heatFlux" ? state.get<scalar>("heatFlux") : 0;
    const wallScatteringParameters scattering(state);
    if (wall && !scattering.diffuse())
    {
        checkThermalWall(thermal,u,n);
        if (scattering.specular())
        {
            if (thermal=="heatFlux" && mag(heat)>SMALL)
                FatalErrorInFunction << "Specular reflection cannot impose heat flux." << exit(FatalError);
            const auto& map=reflection_->mapping(n);
            forAll(values,i) if ((xi_[i] & n)<0)
                values[i]=M0_[map[i]]+values[map[i]]-M0_[i];
            if (wallTemperature_)
            {
                scalar emittedDensity=0;
                forAll(values,i) if ((xi_[i] & n)<0)
                    emittedDensity+=2*weights_[i].value()*(M0_[i]+values[i]);
                wallTemperature_().boundaryFieldRef()[p][face]=t;
                wallDensity_().boundaryFieldRef()[p][face]=emittedDensity;
            }
            return;
        }
        const auto& op=linearCll(n,scattering);
        scalarList full(values.size()),weights(values.size());
        forAll(full,i) { full[i]=M0_[i]+values[i]; weights[i]=weights_[i].value(); }
        scalarField incoming=op.reflect(full);
        for (direction d=0;d<3;++d) incoming+=(u[d]-U0_[d])*op.velocityResponse[d];
        scalar dt=(predict ? predictedT:t)-T0_;
        if (!predict && thermal!="isothermal")
        {
            const scalar source=velocityFlux(xi_,weights,n,full,true).energy
                +velocityFlux(xi_,weights,n,incoming,false).energy+heat;
            const scalar derivative=velocityFlux(xi_,weights,n,op.temperatureResponse,false).energy;
            if (mag(derivative)<VSMALL)
            {
                if (mag(source)>1e-10)
                    FatalErrorInFunction << "LBE CLL has no thermal response for this heat flux." << exit(FatalError);
                dt=0;
            }
            else dt=-source/derivative;
        }
        incoming+=dt*op.temperatureResponse;
        t=T0_+dt; density=0;
        forAll(values,i) if ((xi_[i] & n)<0)
        {
            values[i]=incoming[i]-M0_[i];
            density+=2*weights[i]*incoming[i];
        }
        if (t<minTemperature_ || density<=0)
            FatalErrorInFunction << "Unrealizable linearized CLL wall. Use nonlinear DVM."
                << exit(FatalError);
        if (wallTemperature_)
        {
            wallTemperature_().boundaryFieldRef()[p][face]=t;
            wallDensity_().boundaryFieldRef()[p][face]=density;
        }
        return;
    }
    if (t<minTemperature_) FatalErrorInFunction << "Invalid wall/reservoir T." << exit(FatalError);
    scalar alpha=(density-rho0_)/rho0_, beta=(t-T0_)/T0_;
    if (wall)
    {
        checkThermalWall(thermal,u,n);
        // Full discrete reference + perturbation flux, not just the g flux.
        scalar m=0,e=0,a=0,b=0,c=0,d=0,mb=0,eb=0;
        forAll(xi_,dv)
        {
            const scalar vn=xi_[dv] & n, w=weights_[dv].value()*vn;
            const scalar kineticEnergy=0.5*magSqr(xi_[dv]);
            if (vn>0)
            {
                const scalar f=M0_[dv]+values[dv];
                m+=w*f; e+=w*kineticEnergy*f;
            }
            else
            {
                const scalar shape=0.5*magSqr(xi_[dv]-U0_)/theta0_-1.5;
                const scalar base=M0_[dv]*(1+linearizedPerturbationFactor(dv,rho0_,u,T0_));
                a+=w*M0_[dv]; b+=w*M0_[dv]*shape;
                c+=w*kineticEnergy*M0_[dv]; d+=w*kineticEnergy*M0_[dv]*shape;
                mb+=w*base; eb+=w*kineticEnergy*base;
            }
        }
        if (a>=-VSMALL) FatalErrorInFunction << "Unresolved LBE incoming half-space." << exit(FatalError);
        if (thermal=="isothermal") alpha=(-m-mb-b*beta)/a;
        else
        {
            const scalar determinant=a*d-b*c;
            if (mag(determinant)<=SMALL*mag(a*d))
                FatalErrorInFunction << "LBE thermal wall needs a finer velocity grid." << exit(FatalError);
            alpha=((-m-mb)*d-b*(-heat-e-eb))/determinant;
            beta=(a*(-heat-e-eb)-c*(-m-mb))/determinant;
        }
        density=rho0_*(1+alpha); t=T0_*(1+beta);
        if (density<=0 || t<minTemperature_)
            FatalErrorInFunction << "Unrealizable LBE wall rho/T; use nonlinear DVM." << exit(FatalError);
        if (wallTemperature_)
        {
            wallTemperature_().boundaryFieldRef()[p][face]=t;
            wallDensity_().boundaryFieldRef()[p][face]=density;
        }
    }
    forAll(xi_,dv) if ((xi_[dv] & n)<0)
    {
        values[dv]=M0_[dv]*linearizedPerturbationFactor(dv,density,u,t);
        // g is signed: positivity clipping would destroy linearity and the
        // mass/energy wall constraints. Large disturbances need nonlinear DVM.
    }
}
