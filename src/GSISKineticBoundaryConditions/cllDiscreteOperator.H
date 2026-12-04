#ifndef cllDiscreteOperator_H
#define cllDiscreteOperator_H

#include "cllScattering.H"
#include "velocityReflection.H"
#include <memory>

namespace Foam
{

class cllDiscreteOperator
{
    List<vector> xi_;
    scalarList weights_, normal_, equilibrium_;
    labelList incoming_,outgoing_,specularMap_;
    List<scalarField> probabilities_;
    wallScatteringParameters model_;
public:
    cllDiscreteOperator
    (
        const List<vector>& xi,const scalarList& weights,const vector& n,
        const vector& wallU,scalar T,scalar R,const wallScatteringParameters& model,
        const dictionary& controls=dictionary()
    )
    : xi_(xi),weights_(weights),normal_(xi.size()),equilibrium_(xi.size()),model_(model)
    {
        if (T<=0 || R<=0 || mag(wallU & n)>1e-10*max(mag(wallU),scalar(1)))
            FatalErrorInFunction << "CLL requires positive temperature and tangential wall motion."
                << exit(FatalError);
        const scalar theta=R*T;
        DynamicList<label> incoming,outgoing;
        scalar shift=GREAT;
        forAll(xi_,i)
        {
            normal_[i]=xi_[i] & n;
            if (normal_[i]<0) incoming.append(i);
            if (normal_[i]>0) outgoing.append(i);
            shift=min(shift,0.5*magSqr(xi_[i]-wallU)/theta);
        }
        incoming_=incoming; outgoing_=outgoing;
        if (incoming_.empty() || outgoing_.empty())
            FatalErrorInFunction << "Velocity grid misses a CLL half-space." << exit(FatalError);
        forAll(xi_,i) equilibrium_[i]=std::exp
            (max(-0.5*magSqr(xi_[i]-wallU)/theta+shift,scalar(-300)));
        if (model.specular())
        {
            velocityReflection mapping(xi_,weights_);
            specularMap_=mapping.mapping(n);
            return;
        }
        if (model.diffuse()) return;
        const label limit=controls.lookupOrDefault<label>("maxKernelEntries",2000000);
        if (scalar(incoming_.size())*outgoing_.size()>limit)
            FatalErrorInFunction << "Dense CLL kernel needs "
                << scalar(incoming_.size())*outgoing_.size()
                << " entries, above CLL.maxKernelEntries=" << limit
                << ". Use a smaller velocity grid or explicitly raise the memory limit."
                << exit(FatalError);
        scalarField mu(outgoing_.size()),nu(incoming_.size());
        forAll(mu,i)
        {
            const label k=outgoing_[i];
            mu[i]=weights_[k]*normal_[k]*equilibrium_[k];
        }
        forAll(nu,j)
        {
            const label k=incoming_[j];
            nu[j]=-weights_[k]*normal_[k]*equilibrium_[k];
        }
        mu/=sum(mu); nu/=sum(nu);
        const scalar tolerance=1e-10*max(max(mag(xi_)),scalar(1));
        probabilities_.setSize(outgoing_.size());
        forAll(outgoing_,i)
        {
            scalarField logarithm(incoming_.size(),-GREAT);
            const vector ci=xi_[outgoing_[i]]-wallU;
            const scalar vn=ci & n;
            const vector ti=ci-vn*n;
            scalar largest=-GREAT;
            forAll(incoming_,j)
            {
                const vector cr=xi_[incoming_[j]]-wallU;
                const scalar r=-(cr & n);
                const vector dt=cr+r*n-(1-model.sigmaT)*ti;
                scalar value=std::log(weights_[incoming_[j]]);
                if (model.alphaN==0)
                {
                    if (mag(r-vn)>tolerance) continue;
                }
                else
                {
                    const scalar s2=model.alphaN*theta, v=Foam::sqrt(1-model.alphaN)*vn;
                    const scalar z=r*v/s2;
                    value+=std::log(r/s2)-sqr(r-v)/(2*s2)+std::log(cllScaledI0(z));
                }
                if (model.alphaT()==0)
                {
                    if (mag(dt)>tolerance) continue;
                }
                else value-=magSqr(dt)/(2*model.alphaT()*theta);
                logarithm[j]=value; largest=max(largest,value);
            }
            if (largest==-GREAT)
                FatalErrorInFunction << "Degenerate CLL kernel is not resolved by this velocity grid."
                    << exit(FatalError);
            auto& col=probabilities_[i]; col.setSize(incoming_.size());
            forAll(col,j) col[j]=logarithm[j]==-GREAT ? 0
                : std::exp(max(logarithm[j]-largest,scalar(-300)));
            col*=mu[i]/sum(col);
        }
        // Scale the joint flux matrix to preserve both probability and the
        // discrete wall-Maxwellian invariant measure. No clipping of the VDF.
        const scalar tol=controls.lookupOrDefault<scalar>("balanceTolerance",1e-11);
        const label maxIter=controls.lookupOrDefault<label>("balanceIterations",500);
        scalar error=GREAT;
        scalarField rows(nu.size());
        for (label iter=0;iter<maxIter;++iter)
        {
            rows=0;
            for (const auto& col:probabilities_) rows+=col;
            forAll(rows,j)
            {
                if (rows[j]<=VSMALL)
                    FatalErrorInFunction << "Unresolved CLL reflected quadrature." << exit(FatalError);
                rows[j]=nu[j]/rows[j];
            }
            forAll(probabilities_,i)
            {
                probabilities_[i]*=rows;
                probabilities_[i]*=mu[i]/sum(probabilities_[i]);
            }
            rows=0;
            for (const auto& col:probabilities_) rows+=col;
            error=max(mag(rows-nu));
            if (error<tol) break;
        }
        if (error>=tol)
            FatalErrorInFunction << "CLL quadrature balance did not converge: " << error
                << ". Refine the grid or increase CLL.balanceIterations." << exit(FatalError);
        forAll(probabilities_,i) probabilities_[i]/=mu[i];
    }

    scalarField reflect(const scalarList& incident) const
    {
        scalarField result(xi_.size(),0);
        if (model_.specular())
        {
            for (label j:incoming_) result[j]=incident[specularMap_[j]];
            return result;
        }
        scalar mass=0;
        for (label i:outgoing_) mass+=weights_[i]*normal_[i]*incident[i];
        if (model_.diffuse())
        {
            scalar normalization=0;
            for (label j:incoming_) normalization-=weights_[j]*normal_[j]*equilibrium_[j];
            for (label j:incoming_) result[j]=mass*equilibrium_[j]/normalization;
            return result;
        }
        forAll(outgoing_,i)
        {
            const label k=outgoing_[i];
            const scalar flux=weights_[k]*normal_[k]*incident[k];
            forAll(incoming_,j) result[incoming_[j]]+=flux*probabilities_[i][j];
        }
        for (label j:incoming_) result[j]/=-normal_[j]*weights_[j];
        return result;
    }
};

inline dvmBoundaryFlux velocityFlux
(
    const List<vector>& xi,const scalarList& weights,const vector& n,
    const scalarList& values,bool outgoing
)
{
    dvmBoundaryFlux result;
    forAll(xi,i)
    {
        const scalar vn=xi[i] & n;
        if ((outgoing && vn<=0) || (!outgoing && vn>=0)) continue;
        const scalar h=weights[i]*vn*values[i];
        result.mass+=h; result.momentum+=h*xi[i]; result.energy+=0.5*h*magSqr(xi[i]);
    }
    return result;
}

// A reference-temperature CLL operator and its wall-state derivatives.
class cllLinearOperator
{
    cllDiscreteOperator base_;
public:
    scalarField temperatureResponse;
    List<scalarField> velocityResponse;
    cllLinearOperator
    (
        const List<vector>& xi,const scalarList& weights,const vector& n,
        const vector& U0,scalar T0,scalar R,const scalarList& M0,
        const wallScatteringParameters& model,const dictionary& controls
    )
    : base_(xi,weights,n,U0,T0,R,model,controls),velocityResponse(3)
    {
        const scalar epsilon=1e-4;
        const auto hot=cllDiscreteOperator(xi,weights,n,U0,T0*(1+epsilon),R,model,controls).reflect(M0);
        const auto cold=cllDiscreteOperator(xi,weights,n,U0,T0*(1-epsilon),R,model,controls).reflect(M0);
        temperatureResponse=(hot-cold)/(2*epsilon*T0);
        const auto equilibrium=base_.reflect(M0);
        for (direction d=0;d<3;++d)
        {
            vector tangent=Zero; tangent[d]=1; tangent-=n[d]*n;
            if (model.alphaT()==0)
            {
                velocityResponse[d].setSize(xi.size(),0);
                if (model.sigmaT==2)
                    forAll(xi,i) velocityResponse[d][i]=2*((xi[i]-U0)&tangent)
                        *equilibrium[i]/(R*T0);
                continue;
            }
            const scalar h=epsilon*Foam::sqrt(R*T0);
            const auto plus=cllDiscreteOperator(xi,weights,n,U0+h*tangent,T0,R,model,controls).reflect(M0);
            const auto minus=cllDiscreteOperator(xi,weights,n,U0-h*tangent,T0,R,model,controls).reflect(M0);
            velocityResponse[d]=(plus-minus)/(2*h);
        }
        // Derivatives of a normalized kernel have zero total reflected mass.
        const scalar mass=velocityFlux(xi,weights,n,equilibrium,false).mass;
        const auto correct=[&](scalarField& response)
        {
            response-=equilibrium*(velocityFlux(xi,weights,n,response,false).mass/mass);
        };
        correct(temperatureResponse);
        for (auto& response:velocityResponse) correct(response);
    }
    scalarField reflect(const scalarList& values) const { return base_.reflect(values); }
};

struct cllDiscreteWall
{
    scalarField incoming;
    scalar temperature=0, effectiveDensity=0;
};

class cllOperatorCache
{
    List<vector> xi_;
    scalarList weights_;
    dictionary controls_;
    using Key=std::array<scalar,10>;
    std::map<Key,std::shared_ptr<cllDiscreteOperator>> cache_;
public:
    cllOperatorCache(const List<vector>& xi,const scalarList& weights,const dictionary& controls)
    : xi_(xi),weights_(weights),controls_(controls) {}
    const cllDiscreteOperator& get
    (
        const vector& n,const vector& U,scalar T,scalar R,
        const wallScatteringParameters& model
    )
    {
        const Key key{n.x(),n.y(),n.z(),U.x(),U.y(),U.z(),T,R,model.alphaN,model.sigmaT};
        const auto found=cache_.find(key);
        if (found!=cache_.end()) return *found->second;
        if (label(cache_.size())>=max(1,controls_.lookupOrDefault<label>("cachedKernels",4)))
            cache_.clear();
        auto value=std::make_shared<cllDiscreteOperator>(xi_,weights_,n,U,T,R,model,controls_);
        return *cache_.emplace(key,std::move(value)).first->second;
    }

    cllDiscreteWall wall
    (
        const scalarList& incident,const vector& n,const vector& U,scalar initialT,
        scalar R,const dictionary& state,scalar minT,bool predict=false
    )
    {
        const wallScatteringParameters model(state);
        const word thermal=state.lookupOrDefault<word>("thermalType","isothermal");
        if (thermal!="isothermal" && thermal!="adiabatic" && thermal!="heatFlux")
            FatalIOErrorInFunction(state) << "Unknown thermalType." << exit(FatalIOError);
        if (thermal!="isothermal" && mag(U)>SMALL)
            FatalIOErrorInFunction(state) << "CLL thermal-flux walls must be stationary."
                << exit(FatalIOError);
        const scalar heat=thermal=="heatFlux" ? state.get<scalar>("heatFlux"):0;
        cllDiscreteWall result;
        result.temperature=initialT;
        const auto out=velocityFlux(xi_,weights_,n,incident,true);
        const scalar tol=1e-10*max(mag(out.energy)+mag(heat),scalar(VSMALL));
        const auto evaluate=[&](scalar T)
        {
            result.incoming=get(n,U,T,R,model).reflect(incident);
            result.temperature=T;
            return out.energy+velocityFlux(xi_,weights_,n,result.incoming,false).energy+heat;
        };
        scalar residual=evaluate(initialT);
        if (!predict && thermal!="isothermal" && mag(residual)>tol)
        {
            if (model.alphaN+model.alphaT()==0)
                FatalErrorInFunction << "An elastic CLL wall cannot impose this heat flux."
                    << exit(FatalError);
            scalar lo=initialT,hi=initialT;
            scalar lowResidual=residual,highResidual=residual;
            for (label k=0;k<24 && lowResidual<0;++k)
            {
                lo=max(lo*0.5,minT); lowResidual=evaluate(lo);
                if (lo==minT) break;
            }
            for (label k=0;k<24 && highResidual>0;++k)
            {
                hi*=2; highResidual=evaluate(hi);
            }
            if (lowResidual<0 || highResidual>0)
                FatalErrorInFunction << "CLL heat flux is not realizable on this velocity grid."
                    << exit(FatalError);
            for (label k=0;k<70;++k)
            {
                const scalar t=0.5*(lo+hi);
                residual=evaluate(t);
                if (mag(residual)<=tol) break;
                if (residual>0) lo=t; else hi=t;
            }
            if (mag(residual)>tol)
                FatalErrorInFunction << "CLL discrete heat-flux solve did not converge."
                    << exit(FatalError);
        }
        forAll(xi_,i) if ((xi_[i] & n)<0)
            result.effectiveDensity+=2*weights_[i]*result.incoming[i];
        return result;
    }
};

}
#endif
