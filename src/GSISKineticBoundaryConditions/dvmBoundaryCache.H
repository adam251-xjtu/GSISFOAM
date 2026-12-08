#ifndef dvmBoundaryCache_H
#define dvmBoundaryCache_H

#include "volFields.H"
#include "IOdictionary.H"
#include "surfaceFields.H"
#include "dvmBoundaryTools.H"
#include "velocityReflection.H"
#include "cllDiscreteOperator.H"
#include "gsisThreadPool.H"
#include <array>
#include <map>
#include <mutex>
#include <shared_mutex>

namespace Foam
{
// One cache per mesh and velocity dictionary, never one velocity table per f_i.
class dvmBoundaryCache : public regIOobject
{
    const fvMesh& mesh_;
    List<vector> xi_;
    scalarList weights_;
    scalar gasConstant_=287.05;
    scalar minTemperature_=VSMALL;
    scalar minDistribution_=0.0;
    dictionary boundaries_;
    List<scalarField> outgoingMass_,outgoingEnergy_;
    bool synchronized_=false;
public:
    struct Shape { scalarList values; scalar normalizer=0,incoming=0; };
private:
    mutable std::shared_mutex cacheMutex_;
    bool wallStatesFrozen_=false;
    uint64_t shapesVersion_=1;
    mutable std::map<std::array<scalar,8>,Shape> shapes_;
    bool periodicConfigured_=false,hasRotated_=false;
    List<List<labelList>> periodicMap_;
    List<List<scalarField>> periodicValues_;
    autoPtr<volScalarField> exchange_;
    surfaceScalarField wallRho_, wallT_;
    List<boolList> predictedWall_;
    List<boolList> wallStateValid_;
    autoPtr<velocityReflection> reflection_;
    autoPtr<cllOperatorCache> cll_;
    List<List<scalarField>> wallSnapshot_, scatteringValues_;
    List<boolList> scatteringValid_;
    boolList scatteredPatch_;
public:
    ClassName("dvmBoundaryCache");
    const word& type() const override { return typeName; }
    dvmBoundaryCache(const fvMesh& mesh,const word& dictName);
    static dvmBoundaryCache& New(const fvMesh&,const word& dictName="DVMProperties");
    bool writeData(Ostream&) const override { return true; }
    const List<vector>& xi() const { return xi_; }
    const scalarList& weights() const { return weights_; }
    scalar gasConstant() const { return gasConstant_; }
    scalar minTemperature() const { return minTemperature_; }
    scalar minDistribution() const { return minDistribution_; }
    const dictionary& boundaries() const { return boundaries_; }
    void synchronize(const PtrList<volScalarField>&);
    void changed(label dv,const scalarField& before,const scalarField& after);
    void configurePeriodic();
    bool rotated(label patch) const { return !periodicMap_[patch].empty(); }
    bool hasRotated() const { return hasRotated_; }
    void synchronizePeriodic(const PtrList<volScalarField>&);
    const scalarField& periodicValues(label patch,label dv) const
    { return periodicValues_[patch][dv]; }
    bool outgoing(label patch,label face,scalar& mass,scalar& energy) const;
    scalar normalizedValue(label dv,const vector& U,scalar T,scalar R) const;
    const Shape& maxwellianShape(const vector& U,scalar T,scalar R) const;
    scalar wallDensity(scalar mass,const vector& n,const vector& U,scalar T,scalar R) const;
    void storeWall(label p,label f,const dvmDiffuseWallState& state,bool predicted=false);
    dvmDiffuseWallState wallState(label p,label f) const;
    void setWallStatesFrozen(bool frozen) { wallStatesFrozen_ = frozen; }
    bool wallPrediction(label p,label f) const
    {
        if (wallStatesFrozen_) return predictedWall_[p][f];
        std::shared_lock<std::shared_mutex> lock(cacheMutex_);
        return predictedWall_[p][f];
    }
    bool wallStateCached(label p,label f) const
    {
        if (wallStatesFrozen_) return wallStateValid_[p][f];
        std::shared_lock<std::shared_mutex> lock(cacheMutex_);
        return wallStateValid_[p][f];
    }
    bool tryGetWallState(label p,label f,dvmDiffuseWallState& out) const
    {
        if (wallStatesFrozen_)
        {
            if (!predictedWall_[p][f] && !wallStateValid_[p][f]) return false;
            out = {wallRho_.boundaryField()[p][f], wallT_.boundaryField()[p][f]};
            return true;
        }
        std::shared_lock<std::shared_mutex> lock(cacheMutex_);
        if (!predictedWall_[p][f] && !wallStateValid_[p][f]) return false;
        out = {wallRho_.boundaryField()[p][f], wallT_.boundaryField()[p][f]};
        return true;
    }
    void clearWallPredictions();
    label reflectedVelocity(const vector& n,label dv) const
    { return reflection_->mapping(n)[dv]; }
    scalar scatteredValue(label p,label f,label dv,const dictionary& state,
        const vector& U,scalar T,scalar R,scalar minT);
    cllOperatorCache& scattering() { return cll_(); }
private:
    const Shape& shape(const vector& n,const vector& U,scalar T,scalar R) const;
};
}
#endif
