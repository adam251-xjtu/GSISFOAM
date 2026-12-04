#ifndef dvmBoundaryTools_H
#define dvmBoundaryTools_H

#include "fvCFD.H"
#include "mathematicalConstants.H"
#include <cmath>

namespace Foam
{

struct dvmBoundaryFlux
{
    scalar mass = 0;
    vector momentum = vector::zero;
    scalar energy = 0;

    dvmBoundaryFlux operator+(const dvmBoundaryFlux& b) const
    {
        return {mass+b.mass, momentum+b.momentum, energy+b.energy};
    }

    dvmBoundaryFlux operator-(const dvmBoundaryFlux& b) const
    {
        return {mass-b.mass, momentum-b.momentum, energy-b.energy};
    }

    dvmBoundaryFlux operator*(const scalar a) const
    {
        return {a*mass, a*momentum, a*energy};
    }
};

inline dvmBoundaryFlux dvmOutgoingMaxwellianFlux
(
    const scalar rho, const vector& U, const scalar T,
    const scalar R, const vector& n
)
{
    if (rho <= 0 || T <= 0)
    {
        FatalErrorInFunction
            << "Boundary increment requires positive macro rho and T."
            << exit(FatalError);
    }
    const scalar theta = R*T;
    const scalar a = Foam::sqrt(theta);
    const scalar un = U & n;
    const vector ut = U-un*n;
    const scalar z = un/(Foam::sqrt(scalar(2))*a);
    const scalar cdf = 0.5*std::erfc(-z);
    const scalar pdf = std::exp(-z*z)
        /Foam::sqrt(2*constant::mathematical::pi);
    const scalar h1 = un*cdf+a*pdf;
    const scalar h2 = (un*un+theta)*cdf+un*a*pdf;
    const scalar h3 = (un*un*un+3*un*theta)*cdf
        +a*(un*un+2*theta)*pdf;
    return
    {
        rho*h1,
        rho*(h2*n+h1*ut),
        0.5*rho*(h3+h1*(magSqr(ut)+2*theta))
    };
}

// Positive normal half-space moments of the monatomic Grad-13 distribution.
// Analytic Gaussian recurrences keep this independent of the DVM grid size.
inline dvmBoundaryFlux dvmOutgoingGrad13Flux
(
    const scalar rho, const vector& U, const scalar T, const scalar R,
    const vector& n, const symmTensor& sigma, const vector& q
)
{
    if (magSqr(sigma) == 0 && magSqr(q) == 0)
        return dvmOutgoingMaxwellianFlux(rho,U,T,R,n);
    if (rho <= 0 || T <= 0 || R <= 0)
        FatalErrorInFunction << "Grad-13 flux requires positive rho, T and R"
            << exit(FatalError);
    const scalar theta = R*T, un = U & n;
    const vector seed = mag(n.x()) < 0.9 ? vector(1,0,0) : vector(0,1,0);
    const vector t = normalised(seed-(seed & n)*n), s = n ^ t;
    const scalar ut = U & t, us = U & s;
    FixedList<scalar,7> h(0.0), g(0.0);
    h[0] = 0.5*std::erfc(-un/Foam::sqrt(2*theta));
    h[1] = Foam::sqrt(theta/(2*constant::mathematical::pi))
        *std::exp(-sqr(un)/(2*theta));
    scalar boundaryPower = -un;
    for (label k=2; k<=6; ++k)
    {
        h[k] = boundaryPower*h[1]+(k-1)*theta*h[k-2];
        boundaryPower *= -un;
    }
    g[0]=1;
    for (label k=2; k<=6; k+=2) g[k]=(k-1)*theta*g[k-2];
    const symmTensor stress(dev(sigma));
    const scalar d = 2*rho*sqr(theta);
    const FixedList<scalar,6> a
    {
        (n & (stress & n))/d, (t & (stress & t))/d,
        (s & (stress & s))/d, 2*(n & (stress & t))/d,
        2*(n & (stress & s))/d, 2*(t & (stress & s))/d
    };
    const FixedList<scalar,3> b
    { (q & n)/(rho*sqr(theta)), (q & t)/(rho*sqr(theta)),
      (q & s)/(rho*sqr(theta)) };
    const auto gaussian = [&](label i,label j,label k)
        { return h[i]*g[j]*g[k]; };
    const auto moment = [&](label i,label j,label k)
    {
        scalar value = gaussian(i,j,k)
            +a[0]*gaussian(i+2,j,k)+a[1]*gaussian(i,j+2,k)
            +a[2]*gaussian(i,j,k+2)+a[3]*gaussian(i+1,j+1,k)
            +a[4]*gaussian(i+1,j,k+1)+a[5]*gaussian(i,j+1,k+1);
        for (label axis=0; axis<3; ++axis)
        {
            const label x=i+(axis==0), y=j+(axis==1), z=k+(axis==2);
            value += b[axis]
                *((gaussian(x+2,y,z)+gaussian(x,y+2,z)+gaussian(x,y,z+2))
                  /(5*theta)-gaussian(x,y,z));
        }
        return value;
    };
    const scalar m0=moment(0,0,0), mn=moment(1,0,0);
    const scalar mt=moment(0,1,0), ms=moment(0,0,1);
    const scalar mnn=moment(2,0,0), mnt=moment(1,1,0), mns=moment(1,0,1);
    const scalar mass = rho*(un*m0+mn);
    const vector momentum = rho
        *((sqr(un)*m0+2*un*mn+mnn)*n
          +(un*ut*m0+ut*mn+un*mt+mnt)*t
          +(un*us*m0+us*mn+un*ms+mns)*s);
    const scalar energy = 0.5*rho
        *(un*sqr(un)*m0+3*sqr(un)*mn+3*un*mnn+moment(3,0,0)
          +un*(sqr(ut)*m0+2*ut*mt+moment(0,2,0))
          +sqr(ut)*mn+2*ut*mnt+moment(1,2,0)
          +un*(sqr(us)*m0+2*us*ms+moment(0,0,2))
          +sqr(us)*mn+2*us*mns+moment(1,0,2));
    return {mass,momentum,energy};
}

struct dvmDiffuseWallState
{
    scalar rho;
    scalar T;
};

inline dvmDiffuseWallState dvmContinuousWallState
(
    const dvmBoundaryFlux& outgoing, const scalar wallT, const scalar R,
    const word& thermalType, const scalar heatIntoGas
)
{
    const scalar T = thermalType == "isothermal"
        ? wallT : (outgoing.energy+heatIntoGas)/(2*R*max(outgoing.mass,VSMALL));
    if (outgoing.mass <= 0 || !std::isfinite(T) || T <= 0)
        FatalErrorInFunction << "Unrealizable diffuse-wall flux prediction."
            << exit(FatalError);
    return {outgoing.mass/Foam::sqrt(R*T/(2*constant::mathematical::pi)),T};
}

inline dvmBoundaryFlux dvmIncomingDiffuseFlux
(
    const dvmBoundaryFlux& outgoing, const vector& n,
    const vector& wallU, const scalar wallT, const scalar R,
    const word& thermalType, const scalar heatIntoGas
)
{
    if (outgoing.mass <= 0)
    {
        FatalErrorInFunction
            << "Nonpositive outgoing mass flux in macro boundary prediction. "
            << "Reduce deltaT or macro relaxation." << exit(FatalError);
    }
    scalar theta = R*wallT;
    if (thermalType != "isothermal")
    {
        theta = (outgoing.energy+heatIntoGas)/(2*outgoing.mass);
    }
    if (theta <= 0)
    {
        FatalErrorInFunction
            << "Heat-flux wall prediction has nonpositive temperature."
            << exit(FatalError);
    }
    const scalar rho = outgoing.mass
        /Foam::sqrt(theta/(2*constant::mathematical::pi));
    return
    {
        -outgoing.mass,
        0.5*rho*theta*n-outgoing.mass*wallU,
        -outgoing.mass*(2*theta+0.5*magSqr(wallU))
    };
}

inline dvmDiffuseWallState dvmSolveDiffuseWall
(
    const List<vector>& xi, const scalarList& weights,
    const vector& n, const vector& wallU, const scalar prescribedT,
    const scalar R, const scalar minT, const word& thermalType,
    const scalar heatIntoGas, const scalar outgoingMass,
    const scalar outgoingEnergy
)
{
    if
    (
        thermalType != "isothermal"
     && thermalType != "adiabatic"
     && thermalType != "heatFlux"
    )
    {
        FatalErrorInFunction << "Unknown wall thermalType " << thermalType
            << exit(FatalError);
    }
    if (prescribedT <= 0 || mag(wallU & n) > SMALL)
    {
        FatalErrorInFunction
            << "Diffuse wall requires positive T and tangential motion."
            << exit(FatalError);
    }
    if (thermalType != "isothermal" && mag(wallU) > SMALL)
    {
        FatalErrorInFunction
            << "Adiabatic/heatFlux walls currently require stationary walls."
            << exit(FatalError);
    }
    scalar T = prescribedT;
    if (thermalType != "isothermal")
    {
        if (outgoingMass <= VSMALL || outgoingEnergy+heatIntoGas <= 0)
        {
            FatalErrorInFunction
                << "Unrealizable mass/energy flux for diffuse thermal wall."
                << exit(FatalError);
        }
        const scalar target = (outgoingEnergy+heatIntoGas)/outgoingMass;
        scalar minEnergy = GREAT;
        forAll(xi, j)
        {
            if ((xi[j] & n) < 0)
                minEnergy = min(minEnergy, 0.5*magSqr(xi[j]));
        }
        // Shift the exponential to keep the cold-wall bracket representable.
        const auto energyMoment = [&](const scalar t, scalar& derivative)
        {
            scalar a = 0, b = 0, c = 0;
            forAll(xi, j)
            {
                const scalar vn = xi[j] & n;
                if (vn >= 0) continue;
                const scalar e = 0.5*magSqr(xi[j]);
                const scalar w = -weights[j]*vn
                    *std::exp(-(e-minEnergy)/(R*t));
                a += w;
                b += w*e;
                c += w*e*e;
            }
            const scalar mean = b/max(a, VSMALL);
            derivative = max(c/max(a, VSMALL)-mean*mean, scalar(0))/(R*t*t);
            return mean;
        };
        scalar derivative = 0;
        scalar lo = minT;
        scalar hi = max(prescribedT, target/R);
        const scalar tol = 1e-12*max(target, scalar(1));
        if (energyMoment(lo, derivative) > target+tol)
        {
            FatalErrorInFunction
                << "Wall heat flux is below the velocity-grid realizability bound."
                << exit(FatalError);
        }
        for (label i = 0; i < 60 && energyMoment(hi, derivative) < target; ++i)
            hi *= 2;
        if (energyMoment(hi, derivative) < target-tol)
        {
            FatalErrorInFunction
                << "Wall heat flux exceeds the velocity-grid realizability bound."
                << exit(FatalError);
        }
        T = min(max(target/(2*R), lo), hi);
        bool converged = false;
        for (label i = 0; i < 100; ++i)
        {
            const scalar residual = energyMoment(T, derivative)-target;
            if (mag(residual) <= tol)
            {
                converged = true;
                break;
            }
            if (residual > 0) hi = T;
            else lo = T;
            const scalar trial = T-residual/max(derivative, VSMALL);
            T = (trial > lo && trial < hi) ? trial : 0.5*(lo+hi);
        }
        if (!converged)
        {
            FatalErrorInFunction << "Discrete wall-temperature solve failed."
                << exit(FatalError);
        }
    }
    scalar normalizer = 0, incoming = 0;
    forAll(xi, j)
    {
        const scalar wf = weights[j]*std::exp(-magSqr(xi[j]-wallU)/(2*R*T));
        normalizer += wf;
        incoming += min(xi[j] & n, scalar(0))*wf;
    }
    if (incoming >= -VSMALL)
    {
        FatalErrorInFunction
            << "Velocity grid does not resolve the reflected wall Maxwellian."
            << exit(FatalError);
    }
    return {max(outgoingMass, scalar(0))*normalizer/(-incoming), T};
}

}

#endif
