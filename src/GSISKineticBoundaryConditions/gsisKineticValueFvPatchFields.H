#ifndef gsisKineticValueFvPatchFields_H
#define gsisKineticValueFvPatchFields_H

#include "fixedValueFvPatchFields.H"
#include "volFields.H"

namespace Foam
{

class gsisKineticValueFvPatchScalarField
:
    public fixedValueFvPatchScalarField
{
    word fieldName_;

public:
    TypeName("gsisKineticValue");

    gsisKineticValueFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&
    );

    gsisKineticValueFvPatchScalarField
    (
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const dictionary&
    );

    gsisKineticValueFvPatchScalarField
    (
        const gsisKineticValueFvPatchScalarField&,
        const fvPatch&,
        const DimensionedField<scalar, volMesh>&,
        const fvPatchFieldMapper&
    );

    gsisKineticValueFvPatchScalarField
    (
        const gsisKineticValueFvPatchScalarField&
    );

    gsisKineticValueFvPatchScalarField
    (
        const gsisKineticValueFvPatchScalarField&,
        const DimensionedField<scalar, volMesh>&
    );

    tmp<fvPatchScalarField> clone() const override
    {
        return fvPatchField<scalar>::Clone(*this);
    }

    tmp<fvPatchScalarField> clone
    (
        const DimensionedField<scalar, volMesh>& iF
    ) const override
    {
        return fvPatchField<scalar>::Clone(*this, iF);
    }

    void sourceField(const word& name) { fieldName_=name; }
    void updateCoeffs() override;
    void write(Ostream&) const override;
};


class gsisKineticValueFvPatchVectorField
:
    public fixedValueFvPatchVectorField
{
    word fieldName_;

public:
    TypeName("gsisKineticValue");

    gsisKineticValueFvPatchVectorField
    (
        const fvPatch&,
        const DimensionedField<vector, volMesh>&
    );

    gsisKineticValueFvPatchVectorField
    (
        const fvPatch&,
        const DimensionedField<vector, volMesh>&,
        const dictionary&
    );

    gsisKineticValueFvPatchVectorField
    (
        const gsisKineticValueFvPatchVectorField&,
        const fvPatch&,
        const DimensionedField<vector, volMesh>&,
        const fvPatchFieldMapper&
    );

    gsisKineticValueFvPatchVectorField
    (
        const gsisKineticValueFvPatchVectorField&
    );

    gsisKineticValueFvPatchVectorField
    (
        const gsisKineticValueFvPatchVectorField&,
        const DimensionedField<vector, volMesh>&
    );

    tmp<fvPatchVectorField> clone() const override
    {
        return fvPatchField<vector>::Clone(*this);
    }

    tmp<fvPatchVectorField> clone
    (
        const DimensionedField<vector, volMesh>& iF
    ) const override
    {
        return fvPatchField<vector>::Clone(*this, iF);
    }

    void updateCoeffs() override;
    void write(Ostream&) const override;
};

}

#endif
