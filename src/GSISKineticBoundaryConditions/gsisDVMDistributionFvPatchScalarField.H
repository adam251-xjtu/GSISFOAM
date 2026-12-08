#ifndef gsisDVMDistributionFvPatchScalarField_H
#define gsisDVMDistributionFvPatchScalarField_H

#include "mixedFvPatchFields.H"
#include "volFields.H"
#include "dvmBoundaryTools.H"
#include "dvmBoundaryCache.H"

namespace Foam
{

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
    mutable label dv_=-1;
    mutable bool isSymmetry_=false;
    mutable bool isWall_=false;
    mutable bool isFarField_=false;
    mutable bool isOutlet_=false;
    mutable bool hasWallState_=false;
    mutable bool hasWallU_=false;
    mutable bool hasWallT_=false;
    mutable bool isDiffuseWall_=true;
    mutable vector wallU_=vector::zero;
    mutable scalar wallT_=0;
    mutable word thermalType_="isothermal";
    mutable scalar heatIntoGas_=0;
    mutable dictionary configuredWallDict_;
    mutable bool prescribedFarField_=false;
    mutable bool hasFarStateComplete_=false;
    mutable scalar farRho_=0;
    mutable vector farU_=vector::zero;
    mutable scalar farT_=0;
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
