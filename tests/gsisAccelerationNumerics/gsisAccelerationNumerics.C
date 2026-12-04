// SPDX-License-Identifier: GPL-3.0-or-later
#include "dvmBoundaryTools.H"
#include "macro/densityLuSgsIteration.H"
#include <cmath>

using namespace Foam;

void check(bool condition,const char* message)
{
    if (!condition) FatalErrorInFunction << message << exit(FatalError);
}

// Independent numerical integration: no half-space recurrence from the kernel.
dvmBoundaryFlux quadrature
(
    scalar rho,const vector& U,scalar T,scalar R,const vector& n,
    const symmTensor& sigma,const vector& q
)
{
    constexpr label count=64;
    FixedList<scalar,count> nodes(0.0),weights(0.0);
    for (label i=0;i<count/2;++i)
    {
        scalar z=std::cos(constant::mathematical::pi*(i+0.75)/(count+0.5)),derivative=0;
        for (label iteration=0;iteration<100;++iteration)
        {
            scalar p0=1,p1=z;
            for (label k=2;k<=count;++k)
            { const scalar p=((2*k-1)*z*p1-(k-1)*p0)/k;p0=p1;p1=p; }
            derivative=count*(z*p1-p0)/(sqr(z)-1);
            const scalar next=z-p1/derivative;
            if (mag(next-z)<2e-15) { z=next;break; }
            z=next;
        }
        nodes[i]=-z;nodes[count-1-i]=z;
        weights[i]=weights[count-1-i]=2/((1-sqr(z))*sqr(derivative));
    }
    const scalar theta=R*T,extent=12*Foam::sqrt(theta),un=U & n;
    const vector seed=mag(n.x())<0.9 ? vector(1,0,0):vector(0,1,0);
    const vector tangent=normalised(seed-(seed & n)*n),second=n ^ tangent;
    const scalar normalUpper=max(extent,un+extent);
    const scalar prefactor=rho/std::pow(2*constant::mathematical::pi*theta,1.5);
    dvmBoundaryFlux result;
    for (label i=0;i<count;++i)
    for (label j=0;j<count;++j)
    for (label k=0;k<count;++k)
    {
        const scalar vn=0.5*normalUpper*(1+nodes[i]);
        const vector c=(vn-un)*n+extent*nodes[j]*tangent+extent*nodes[k]*second;
        const vector xi=U+c;
        const scalar shape=1+(c & (dev(sigma) & c))/(2*rho*sqr(theta))
            +(q & c)/(rho*sqr(theta))*(magSqr(c)/(5*theta)-1);
        const scalar wf=0.5*normalUpper*sqr(extent)*weights[i]*weights[j]*weights[k]
            *prefactor*std::exp(-magSqr(c)/(2*theta))*shape*vn;
        result.mass+=wf;result.momentum+=wf*xi;result.energy+=0.5*wf*magSqr(xi);
    }
    return result;
}

scalar fluxError(const dvmBoundaryFlux& a,const dvmBoundaryFlux& b)
{
    return max(mag(a.mass-b.mass),max(mag(a.momentum-b.momentum),mag(a.energy-b.energy)))
        /max(scalar(1),max(mag(b.mass),max(mag(b.momentum),mag(b.energy))));
}

densityLuSgsIteration::state eulerFlux
(
    const densityLuSgsIteration::state& w,scalar gamma,const vector& n
)
{
    const vector m(w[1],w[2],w[3]);const vector U=m/w[0];
    const scalar p=(gamma-1)*(w[4]-0.5*magSqr(m)/w[0]),un=U & n;
    const vector momentum=un*m+p*n;
    return {m & n,momentum.x(),momentum.y(),momentum.z(),un*(w[4]+p)};
}

int main()
{
    const scalar rho=1.3,T=0.9,R=1.7;
    const vector U(0.4,-0.2,0.3),q(0.08,-0.12,0.09);
    const symmTensor sigma(0.15,0.07,-0.04,-0.06,0.03,-0.09);
    scalar maximum=0;
    for (const vector& n: {vector(1,0,0),vector(0,-1,0),vector(normalised(vector(1,2,-3)))})
    {
        const dvmBoundaryFlux analytic=dvmOutgoingGrad13Flux(rho,U,T,R,n,sigma,q);
        const dvmBoundaryFlux numeric=quadrature(rho,U,T,R,n,sigma,q);
        maximum=max(maximum,fluxError(analytic,numeric));
        check(fluxError(analytic,numeric)<2e-9,"Grad-13 half-space quadrature mismatch");
        const dvmBoundaryFlux full=analytic-dvmOutgoingGrad13Flux(rho,U,T,R,-n,sigma,q);
        const scalar p=rho*R*T,energy=rho*(1.5*R*T+0.5*magSqr(U));
        const dvmBoundaryFlux target
        {rho*(U & n),rho*(U & n)*U+p*n+(sigma & n),
         (energy+p)*(U & n)+((sigma & U) & n)+(q & n)};
        check(fluxError(full,target)<2e-13,"Grad-13 full-space conservative moments mismatch");
        check(fluxError(dvmOutgoingGrad13Flux(rho,U,T,R,n,symmTensor::zero,vector::zero),
                        dvmOutgoingMaxwellianFlux(rho,U,T,R,n))==0,
              "Zero stress/heat must recover Maxwellian exactly");
        const dvmBoundaryFlux reflected=dvmIncomingDiffuseFlux
            (analytic,n,vector::zero,1,R,"isothermal",0);
        check(mag(analytic.mass+reflected.mass)<1e-14,"Diffuse wall leaks mass");
        const dvmBoundaryFlux heatWall=dvmIncomingDiffuseFlux
            (analytic,n,vector::zero,1,R,"fixedHeatFlux",0.08);
        check(mag(analytic.energy+heatWall.energy+0.08)<1e-13,
              "Prescribed heat-flux wall energy mismatch");
    }
    Info<< "PASS Grad-13 half-space independent quadrature, maximum relative error=" << maximum << nl
        << "PASS full conservative moments, Maxwellian recovery, diffuse wall mass and heat flux" << nl;
    using state=densityLuSgsIteration::state;
    const scalar gamma=5.0/3;
    const state w{rho,rho*U.x(),rho*U.y(),rho*U.z(),rho*(R*T/(gamma-1)+0.5*magSqr(U))};
    const state dw{0.17,-0.21,0.19,0.13,-0.28};
    const vector n=normalised(vector(-2,3,1));
    const state action=densityLuSgsIteration::eulerJacobianAction(rho,U,w[4],gamma,n,dw);
    state plus(w),minus(w);const scalar epsilon=1e-6;
    for (label k=0;k<5;++k) { plus[k]+=epsilon*dw[k];minus[k]-=epsilon*dw[k]; }
    const state fp=eulerFlux(plus,gamma,n),fm=eulerFlux(minus,gamma,n);
    maximum=0;
    for (label k=0;k<5;++k) maximum=max(maximum,mag(action[k]-(fp[k]-fm[k])/(2*epsilon)));
    check(maximum<2e-9,"Euler conservative Jacobian action mismatch");
    Info<< "PASS LU-SGS conservative Euler Jacobian, finite-difference error=" << maximum << nl;
    return 0;
}
