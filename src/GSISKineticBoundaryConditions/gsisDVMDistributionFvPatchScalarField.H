#ifndef gsisDVMDistributionFvPatchScalarField_H
#define gsisDVMDistributionFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "volFields.H"
#include "dvmBoundaryTools.H"
#include "dvmBoundaryCache.H"

namespace Foam
{

// Incoming molecular characteristics use wall/reservoir data. Outgoing
// characteristics take their state from the adjacent interior distribution.
class gsisDVMDistributionFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    word rhoName_;
    word UName_;
    word TName_;
    word dvmPropertiesName_;
    word gsisPropertiesName_;

    mutable bool propertiesRead_;
    mutable wordList wallPatches_;
    mutable wordList farFieldPatches_;
    mutable wordList outletPatches_;
    mutable dictionary wallStates_;
    mutable dictionary farFieldStates_;
    mutable scalar R_;
    mutable scalar minTemperature_;
    mutable scalar minDistribution_;
    mutable dvmBoundaryCache* cache_=nullptr;
    const List<vector>& xi() const { return cache_->xi(); }
    const scalarList& weights() const { return cache_->weights(); }

    bool patchListed(const wordList& patches, const word& patchName) const;

    void readProperties() const;

    label distributionIndex() const;

    scalar patchMaxwellianValue
    (
        const label dv,
        const scalar rhoP,
        const vector& U,
        const scalar T
    ) const;

    dvmDiffuseWallState wallStateFromOutgoingFlux
    (
        const label facei,
        const vector& nHat,
        const vector& U,
        const scalar T,
        const word& thermalType,
        const scalar heatIntoGas
    ) const;

public:

    TypeName("gsisDVMDistribution");

    gsisDVMDistributionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    gsisDVMDistributionFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    gsisDVMDistributionFvPatchScalarField
    (
        const gsisDVMDistributionFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    gsisDVMDistributionFvPatchScalarField
    (
        const gsisDVMDistributionFvPatchScalarField&
    );

    gsisDVMDistributionFvPatchScalarField
    (
        const gsisDVMDistributionFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

    virtual tmp<fvPatchScalarField> clone() const
    {
        return fvPatchScalarField::Clone(*this);
    }

    virtual tmp<fvPatchScalarField> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const
    {
        return fvPatchScalarField::Clone(*this, iF);
    }

    virtual void updateCoeffs();

    virtual void write(Ostream&) const;
};

}

#endif
