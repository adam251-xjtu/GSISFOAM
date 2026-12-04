#ifndef gsisBoundaryProperties_H
#define gsisBoundaryProperties_H

#include "fvCFD.H"
#include <cmath>

namespace Foam
{

inline const IOdictionary& commonBoundaryProperties(const fvMesh& mesh)
{
    if (!mesh.foundObject<IOdictionary>("boundaryProperty"))
    {
        auto* properties=new IOdictionary
        (
            IOobject("boundaryProperty",mesh.time().constant(),mesh,
                IOobject::READ_IF_PRESENT,IOobject::NO_WRITE)
        );
        if (!properties->empty()) Info<< "Reading shared constant/boundaryProperty" << nl;
        regIOobject::store(properties);
    }
    return mesh.lookupObject<IOdictionary>("boundaryProperty");
}

inline dictionary mergedBoundaryControls(const fvMesh& mesh,const dictionary& fallback)
{
    dictionary result(fallback);
    result.merge(commonBoundaryProperties(mesh));
    return result;
}

struct wallScatteringParameters
{
    word model="diffuse";
    scalar alphaN=1, sigmaT=1;
    explicit wallScatteringParameters(const dictionary& state=dictionary())
    {
        model=state.lookupOrDefault<word>("reflection","diffuse");
        if (model=="specular") { alphaN=0; sigmaT=0; }
        else if (model=="CLL")
        {
            alphaN=state.lookupOrDefault<scalar>("normalEnergyAccommodation",1);
            sigmaT=state.lookupOrDefault<scalar>("tangentialMomentumAccommodation",1);
        }
        else if (model!="diffuse")
            FatalIOErrorInFunction(state) << "reflection must be diffuse, specular or CLL."
                << exit(FatalIOError);
        if (!std::isfinite(alphaN) || !std::isfinite(sigmaT)
            || alphaN<0 || alphaN>1 || sigmaT<0 || sigmaT>2)
            FatalIOErrorInFunction(state) << "CLL requires 0 <= normalEnergyAccommodation <= 1 "
                << "and 0 <= tangentialMomentumAccommodation <= 2." << exit(FatalIOError);
    }
    scalar alphaT() const { return sigmaT*(2-sigmaT); }
    bool diffuse() const { return alphaN==1 && sigmaT==1; }
    bool specular() const { return alphaN==0 && sigmaT==0; }
};

}
#endif
