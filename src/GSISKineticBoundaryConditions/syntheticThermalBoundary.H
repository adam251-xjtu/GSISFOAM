#ifndef syntheticThermalBoundary_H
#define syntheticThermalBoundary_H

#include "dvmBoundaryTools.H"

namespace Foam
{

inline void checkThermalWall(const word& type, const vector& U, const vector& n)
{
    if (type != "isothermal" && type != "adiabatic" && type != "heatFlux")
        FatalErrorInFunction << "Unknown thermalType " << type << exit(FatalError);
    if (mag(U & n) > SMALL || (type != "isothermal" && mag(U) > SMALL))
        FatalErrorInFunction << "Thermal walls require tangential motion; "
            << "adiabatic/heatFlux walls must be stationary." << exit(FatalError);
}

// Directional derivative of the continuous Maxwellian half-range flux.
inline dvmBoundaryFlux linearizedOutgoingFlux
(
    scalar rho0, const vector& U0, scalar T0, scalar R, const vector& n,
    scalar rho, const vector& U, scalar T
)
{
    const scalar theta=R*T0, a=Foam::sqrt(theta), un=U0 & n;
    const vector ut=U0-un*n, du=U-U0;
    const scalar dn=du & n, dt=R*(T-T0), dr=rho-rho0;
    const vector dut=du-dn*n;
    const scalar z=un/(Foam::sqrt(scalar(2))*a);
    const scalar cdf=0.5*std::erfc(-z);
    const scalar pdf=std::exp(-z*z)/Foam::sqrt(2*constant::mathematical::pi);
    const scalar h1=un*cdf+a*pdf;
    const scalar h2=(un*un+theta)*cdf+un*a*pdf;
    const scalar h3=(un*un*un+3*un*theta)*cdf+a*(un*un+2*theta)*pdf;
    const scalar dh1=cdf*dn+pdf*dt/(2*a);
    const scalar dh2=2*h1*dn+cdf*dt;
    const scalar dh3=3*h2*dn+3*h1*dt;
    return
    {
        dr*h1+rho0*dh1,
        dr*(h2*n+h1*ut)+rho0*(dh2*n+dh1*ut+h1*dut),
        0.5*dr*(h3+h1*(magSqr(ut)+2*theta))
        +0.5*rho0*(dh3+dh1*(magSqr(ut)+2*theta)
                   +h1*(2*(ut & dut)+2*dt))
    };
}

struct linearThermalState { scalar density, temperature; };

inline dvmBoundaryFlux linearDiffuseFlux
(
    const linearThermalState& w, scalar rho0, scalar T0, scalar R,
    const vector& wallU, const vector& n, const vector& U0=vector::zero
)
{
    return (dvmOutgoingMaxwellianFlux(rho0,U0,T0,R,-n)
        +linearizedOutgoingFlux(rho0,U0,T0,R,-n,w.density,wallU,w.temperature))*(-1);
}

inline linearThermalState linearDiffuseState
(
    const dvmBoundaryFlux& outgoing, scalar rho0, scalar T0, scalar R,
    scalar wallT, const word& type, scalar heatIntoGas,
    const vector& wallU, const vector& n, const vector& U0=vector::zero
)
{
    checkThermalWall(type,wallU,n);
    const auto base=linearDiffuseFlux({rho0,T0},rho0,T0,R,wallU,n,U0);
    const auto density=linearizedOutgoingFlux(rho0,U0,T0,R,-n,2*rho0,U0,T0)*(-1);
    const auto temperature=linearizedOutgoingFlux(rho0,U0,T0,R,-n,rho0,U0,2*T0)*(-1);
    const scalar mass=-outgoing.mass-base.mass;
    scalar beta=(wallT-T0)/T0, alpha=0;
    if (type=="isothermal") alpha=(mass-temperature.mass*beta)/density.mass;
    else
    {
        const scalar energy=-heatIntoGas-outgoing.energy-base.energy;
        const scalar determinant=density.mass*temperature.energy-temperature.mass*density.energy;
        if (mag(determinant)<=SMALL*mag(density.mass*temperature.energy))
            FatalErrorInFunction << "Singular linearized thermal wall." << exit(FatalError);
        alpha=(mass*temperature.energy-temperature.mass*energy)/determinant;
        beta=(density.mass*energy-density.energy*mass)/determinant;
    }
    if (outgoing.mass<=0 || 1+alpha<=0 || 1+beta<=0)
        FatalErrorInFunction << "Unrealizable linearized thermal wall; "
            << "use nonlinear DVM for large thermal disturbances." << exit(FatalError);
    return {rho0*(1+alpha),T0*(1+beta)};
}

// One physical wall temperature, zero penetration separately for each species.
inline scalar mixtureDiffuseTemperature
(
    const List<dvmBoundaryFlux>& outgoing, const scalarList& R,
    const scalar heatIntoGas, const scalar minT
)
{
    scalar energy=heatIntoGas, coefficient=0;
    forAll(outgoing,s)
    {
        if (outgoing[s].mass<0)
            FatalErrorInFunction << "Negative incident species mass flux." << exit(FatalError);
        energy+=outgoing[s].energy;
        coefficient+=2*R[s]*outgoing[s].mass;
    }
    const scalar T=energy/max(coefficient,VSMALL);
    if (coefficient<=VSMALL || !std::isfinite(T) || T<minT)
        FatalErrorInFunction << "Unrealizable mixture wall heat flux: T=" << T
            << ". Refine the velocity quadrature or reduce the imposed heat flux."
            << exit(FatalError);
    return T;
}

}
#endif
