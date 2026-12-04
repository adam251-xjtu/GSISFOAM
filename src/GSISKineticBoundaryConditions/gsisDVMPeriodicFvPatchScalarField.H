#ifndef gsisDVMPeriodicFvPatchScalarField_H
#define gsisDVMPeriodicFvPatchScalarField_H
#include "fixedValueFvPatchFields.H"
#include "dvmBoundaryCache.H"

namespace Foam
{
// Conservative explicit upwind flux from a common pre-sweep snapshot on both
// sides. Do not implicitly couple scalar f_i to the wrong rotated velocity.
class gsisDVMPeriodicFvPatchScalarField : public fixedValueFvPatchScalarField
{
public:
    ClassName("gsisDVMPeriodic");
    const word& type() const override { return typeName; }
    gsisDVMPeriodicFvPatchScalarField(const fvPatch& p,const DimensionedField<scalar,volMesh>& f)
    : fixedValueFvPatchScalarField(p,f) { patchType()=p.type(); }
    gsisDVMPeriodicFvPatchScalarField(const fvPatch& p,const DimensionedField<scalar,volMesh>& f,const dictionary& d)
    : fixedValueFvPatchScalarField(p,f,d) { patchType()=p.type(); }
    gsisDVMPeriodicFvPatchScalarField(const gsisDVMPeriodicFvPatchScalarField& rhs,
        const fvPatch& p,const DimensionedField<scalar,volMesh>& f,const fvPatchFieldMapper& m)
    : fixedValueFvPatchScalarField(rhs,p,f,m) { patchType()=p.type(); }
    gsisDVMPeriodicFvPatchScalarField(const gsisDVMPeriodicFvPatchScalarField& rhs)
    : fixedValueFvPatchScalarField(rhs) {}
    gsisDVMPeriodicFvPatchScalarField(const gsisDVMPeriodicFvPatchScalarField& rhs,
        const DimensionedField<scalar,volMesh>& f) : fixedValueFvPatchScalarField(rhs,f) {}
    tmp<fvPatchScalarField> clone() const override { return fvPatchScalarField::Clone(*this); }
    tmp<fvPatchScalarField> clone(const DimensionedField<scalar,volMesh>& f) const override
    { return fvPatchScalarField::Clone(*this,f); }
    void updateCoeffs() override
    {
        if (updated()) return;
        if (patch().size()==0)
        {
            fixedValueFvPatchScalarField::updateCoeffs();
            return;
        }
        const word name=internalField().name();
        const auto end=name.find('_',2);
        const label dv=readLabel(name.substr(2,end==word::npos ? word::npos:end-2));
        auto& cache=dvmBoundaryCache::New(patch().boundaryMesh().mesh());
        if (dv<0 || dv>=cache.xi().size())
            FatalErrorInFunction << "Invalid periodic distribution index " << name << exit(FatalError);
        operator==(cache.periodicValues(patch().index(),dv));
        fixedValueFvPatchScalarField::updateCoeffs();
    }
};
}
#endif
