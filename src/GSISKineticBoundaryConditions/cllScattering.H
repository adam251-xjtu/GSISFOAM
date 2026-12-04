#ifndef cllScattering_H
#define cllScattering_H

#include "boundaryProperties.H"
#include "dvmBoundaryTools.H"
#include <cmath>

namespace Foam
{

// CLL uses normal ENERGY accommodation and tangential MOMENTUM accommodation.
// Tangential energy accommodation is sigmaT*(2-sigmaT).
inline scalar cllScaledBessel(scalar x,label order)
{
    x=mag(x);
    if (x<=50)
    {
        scalar term=order==0 ? 1:0.5*x, sum=term;
        for (label k=1;k<200;++k)
        {
            term*=0.25*x*x/(k*(k+order)); sum+=term;
            if (mag(term)<=1e-16*max(mag(sum),scalar(VSMALL))) break;
        }
        return std::exp(-x)*sum;
    }
    scalar term=1,sum=1;
    for (label k=1;k<=12;++k)
    {
        term*=((2*k-1)*(2*k-1)-4*order*order)/(8*x*k); sum+=term;
        if (mag(term)<1e-16) break;
    }
    return sum/(Foam::sqrt(2*constant::mathematical::pi)*Foam::sqrt(x));
}
inline scalar cllScaledI0(scalar x) { return cllScaledBessel(x,0); }
inline scalar cllScaledI1(scalar x) { return cllScaledBessel(x,1); }

struct cllNormalMoments { scalar mean, inverse, second; };

inline cllNormalMoments cllRiceMoments(scalar incident,scalar theta,scalar alpha)
{
    if (alpha==0) return {incident,1/max(incident,VSMALL),sqr(incident)};
    const scalar variance=alpha*theta;
    const scalar nu=Foam::sqrt(1-alpha)*incident;
    const scalar z=sqr(nu)/(4*variance);
    const scalar root=Foam::sqrt(constant::mathematical::pi/2);
    if (z>1e6)
    {
        const scalar ratio=variance/sqr(nu);
        return {nu*(1+0.5*ratio+0.125*sqr(ratio)),
            (1+0.5*ratio+1.125*sqr(ratio))/nu,sqr(nu)+2*variance};
    }
    const scalar i0=cllScaledI0(z),i1=cllScaledI1(z);
    return {Foam::sqrt(variance)*root*((1+2*z)*i0+2*z*i1),
        root*i0/Foam::sqrt(variance),sqr(nu)+2*variance};
}

inline scalar cllThermalNumerator
(
    const dvmBoundaryFlux& out,scalar normalEnergy,const vector& wallU,
    const wallScatteringParameters& model
)
{
    const scalar relativeEnergy=out.energy-(wallU & out.momentum)
        +0.5*magSqr(wallU)*out.mass;
    return model.alphaN*normalEnergy+model.alphaT()*(relativeEnergy-normalEnergy);
}

inline scalar cllWallTemperature
(
    scalar numerator,scalar coefficient,scalar heat,scalar initial,scalar minT
)
{
    if (coefficient<=VSMALL)
    {
        if (mag(heat)>SMALL)
            FatalErrorInFunction << "Zero energy accommodation cannot impose nonzero heat flux."
                << exit(FatalError);
        return initial;
    }
    const scalar value=(numerator+heat)/coefficient;
    if (!std::isfinite(value) || value<=minT)
        FatalErrorInFunction << "Unrealizable CLL heat-flux wall temperature " << value
            << exit(FatalError);
    return value;
}

inline scalar equilibriumNormalEnergy
(
    scalar rho,const vector& U,scalar T,scalar R,const vector& n
)
{
    const scalar theta=R*T, a=Foam::sqrt(theta),un=U & n;
    const scalar z=un/(Foam::sqrt(2.0)*a);
    const scalar cdf=0.5*std::erfc(-z);
    const scalar pdf=std::exp(-z*z)/Foam::sqrt(2*constant::mathematical::pi);
    return 0.5*rho*((un*un*un+3*un*theta)*cdf+a*(un*un+2*theta)*pdf);
}

inline scalar equilibriumCllNormalMean
(
    const vector& U,scalar T,scalar R,const vector& n,scalar wallT,
    const wallScatteringParameters& model
)
{
    const scalar a=Foam::sqrt(R*T),un=U & n;
    if (model.alphaN==1) return Foam::sqrt(constant::mathematical::pi*R*wallT/2);
    const auto out=dvmOutgoingMaxwellianFlux(1,U,T,R,n);
    if (model.alphaN==0) return (out.momentum & n)/max(out.mass,VSMALL);
    // Composite Gauss-Legendre quadrature of the one-dimensional normal marginal.
    const scalar nodes[4]={-0.8611363115940526,-0.3399810435848563,
                            0.3399810435848563,0.8611363115940526};
    const scalar weights[4]={0.3478548451374538,0.6521451548625461,
                             0.6521451548625461,0.3478548451374538};
    const scalar upper=max(un+10*a,10*a), step=upper/32;
    scalar mass=0,moment=0;
    for (label i=0;i<32;++i) for (label j=0;j<4;++j)
    {
        const scalar v=(i+0.5+0.5*nodes[j])*step;
        const scalar w=weights[j]*v*std::exp(-0.5*sqr((v-un)/a));
        mass+=w; moment+=w*cllRiceMoments(v,R*wallT,model.alphaN).mean;
    }
    return moment/max(mass,VSMALL);
}

inline dvmBoundaryFlux cllMacroIncoming
(
    const dvmBoundaryFlux& out,scalar normalEnergy,const vector& gasU,scalar gasT,
    const vector& wallU,scalar wallT,scalar R,const vector& n,
    const wallScatteringParameters& model
)
{
    if (out.mass<=0)
        FatalErrorInFunction << "Nonpositive CLL incident macro mass flux." << exit(FatalError);
    const scalar theta=R*wallT;
    const vector tangential=out.momentum-(out.momentum & n)*n-out.mass*wallU;
    const vector reflectedT=out.mass*wallU+(1-model.sigmaT)*tangential;
    const scalar normal=model.alphaN==0 ? (out.momentum & n)
        : out.mass*equilibriumCllNormalMean(gasU,gasT,R,n,wallT,model);
    const scalar energy=out.energy-cllThermalNumerator(out,normalEnergy,wallU,model)
        +(model.alphaN+model.alphaT())*theta*out.mass
        -model.sigmaT*(wallU & tangential);
    return {-out.mass,normal*n-reflectedT,-energy};
}

}
#endif
