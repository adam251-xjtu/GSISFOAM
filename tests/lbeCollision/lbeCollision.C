#include "discreteBoltzmannCollision.H"
#include "IStringStream.H"

using namespace Foam;

class collisionProbe : private discreteBoltzmannCollision
{
public:
    scalarList reference, g, h;

    collisionProbe(const word& model, const bool cache)
    {
        nXiPerDim_ = 5;
        const label n = nXiPerDim_, size = n*n*n;
        xi_.setSize(size);
        weights_.setSize(size);
        reference.setSize(size);
        g.setSize(size);
        h.setSize(size);
        for (label i=0; i<size; ++i)
        {
            xi_[i] = vector(1.2*(i/(n*n)-2), 1.2*((i/n)%n-2), 1.2*(i%n-2));
            weights_.set(i, new dimensionedScalar("w", dimless, 1.728));
            reference[i] = Foam::exp(-0.5*magSqr(xi_[i]));
            g[i] = 0.01*reference[i]*Foam::sin(xi_[i].x()+xi_[i].y());
            h[i] = 0.02*reference[i]*(sqr(xi_[i].x())-sqr(xi_[i].z()));
        }
        IStringStream input
        (
            "tcheremissine { angularSamples 2; } "
            "fastSpectral { angularResolution 3; radialResolution 16; cutoffRadius 3; }"
        );
        dictionary properties(input);
        properties.set("collisionOperator", model);
        properties.set("cacheLinearizedCollision", cache);
        initialiseCollision(properties);
        prepareLinearization(reference);
    }

    scalarField apply(const scalarList& values) const
    {
        return linearizedCollision(reference, values);
    }

    scalarField nonlinear(const scalarList& values) const
    {
        scalarField result = collisionOperator_ == "tcheremissine"
            ? tcheremissineCollision(values) : fastSpectralCollision(values);
        if (collisionOperator_ == "fastSpectral") correctCollisionMoments(result);
        return result;
    }

    scalar invariantError(const scalarField& values) const
    {
        scalar mass=0, energy=0, scale=VSMALL;
        vector momentum(vector::zero);
        forAll(values, i)
        {
            const scalar v = weights_[i].value()*values[i];
            mass += v;
            momentum += v*xi_[i];
            energy += v*magSqr(xi_[i]);
            scale += mag(v)*(1+magSqr(xi_[i]));
        }
        return (mag(mass)+mag(momentum)+mag(energy))/scale;
    }
};

int main()
{
    for (const word& model : {word("tcheremissine"), word("fastSpectral")})
    {
        collisionProbe cached(model, true), direct(model, false);
        const scalarField a(cached.apply(cached.g)), b(cached.apply(cached.h));
        const scalarField combined(cached.apply(2*cached.g-3*cached.h));
        const scalar scale = max(max(mag(a)), VSMALL);
        const scalar linearity = max(mag(combined-2*a+3*b))/scale;
        const scalar cacheError = max(mag(a-direct.apply(cached.g)))/scale;
        const scalar zero = max(mag(cached.apply(scalarList(cached.g.size(), 0))));
        const scalar eps = 1e-4;
        const scalarField derivative
        (
            (direct.nonlinear(cached.reference+eps*cached.g)
            -direct.nonlinear(cached.reference-eps*cached.g))/(2*eps)
        );
        const scalar derivativeError = max(mag(a-derivative))/scale;
        const scalar invariants = cached.invariantError(a);
        Info<< model << ": zero=" << zero << ", linearity=" << linearity
            << ", cached/uncached=" << cacheError
            << ", derivative=" << derivativeError
            << ", fiveMoments=" << invariants << nl;
        if (zero != 0 || linearity > 1e-10 || cacheError > 1e-10
            || derivativeError > 1e-6 || invariants > 1e-10)
            return 1;
    }
    Info<< "LBE collision checks passed" << endl;
    return 0;
}
