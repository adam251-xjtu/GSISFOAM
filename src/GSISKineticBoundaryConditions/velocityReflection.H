#ifndef velocityReflection_H
#define velocityReflection_H

#include "dvmBoundaryTools.H"
#include <array>
#include <map>
#include <mutex>

namespace Foam
{

inline bool kineticSymmetry(const word& type)
{
    return type=="symmetry" || type=="symmetryPlane" || type=="wedge";
}

inline dvmBoundaryFlux reflectedHalfFlux(const dvmBoundaryFlux& out,const vector& n)
{
    return {-out.mass,-out.momentum+2*(out.momentum & n)*n,-out.energy};
}

// Specular reflection is a velocity permutation, not zeroGradient on each VDF.
class velocityReflection
{
    List<vector> xi_;
    scalarList weights_;
    scalar tolerance_;
    using Key=std::array<long long,3>;
    std::map<Key,label> nodes_;
    mutable std::mutex mapsMutex_;
    mutable std::map<std::array<scalar,3>,labelList> maps_;
    Key key(const vector& v) const
    {
        return {{std::llround(v.x()/tolerance_),std::llround(v.y()/tolerance_),
                 std::llround(v.z()/tolerance_)}};
    }
public:
    velocityReflection(const List<vector>& xi,const scalarList& weights)
    : xi_(xi),weights_(weights),tolerance_(1e-10*max(max(mag(xi)),scalar(1)))
    {
        forAll(xi_,i) nodes_[key(xi_[i])]=i;
    }
    const labelList& mapping(const vector& n) const
    {
        const std::array<scalar,3> normal{n.x(),n.y(),n.z()};
        {
            std::lock_guard<std::mutex> lock(mapsMutex_);
            const auto found=maps_.find(normal);
            if (found!=maps_.end()) return found->second;
        }
        labelList map(xi_.size(),-1);
        boolList used(xi_.size(),false);
        forAll(xi_,i)
        {
            const vector reflected=xi_[i]-2*(xi_[i] & n)*n;
            const Key k=key(reflected);
            for (int a=-1;a<=1 && map[i]<0;++a)
            for (int b=-1;b<=1 && map[i]<0;++b)
            for (int c=-1;c<=1 && map[i]<0;++c)
            {
                const auto donor=nodes_.find({{k[0]+a,k[1]+b,k[2]+c}});
                if (donor!=nodes_.end() && mag(xi_[donor->second]-reflected)<=tolerance_)
                    map[i]=donor->second;
            }
            if (map[i]<0 || used[map[i]]
                || mag(weights_[map[i]]-weights_[i])>1e-10*weights_[i])
                FatalErrorInFunction << "Velocity quadrature is not closed under "
                    << "specular reflection about normal " << n << exit(FatalError);
            used[map[i]]=true;
        }
        std::lock_guard<std::mutex> lock(mapsMutex_);
        return maps_.emplace(normal,std::move(map)).first->second;
    }
};

}
#endif
