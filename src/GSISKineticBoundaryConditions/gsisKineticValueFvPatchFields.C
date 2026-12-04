#include "gsisKineticValueFvPatchFields.H"
#include "addToRunTimeSelectionTable.H"

namespace Foam
{

defineTypeNameAndDebug(gsisKineticValueFvPatchScalarField, 0);
defineTypeNameAndDebug(gsisKineticValueFvPatchVectorField, 0);

addToRunTimeSelectionTable
(
    fvPatchScalarField,
    gsisKineticValueFvPatchScalarField,
    patch
);

addToRunTimeSelectionTable
(
    fvPatchScalarField,
    gsisKineticValueFvPatchScalarField,
    patchMapper
);

addToRunTimeSelectionTable
(
    fvPatchScalarField,
    gsisKineticValueFvPatchScalarField,
    dictionary
);

addToRunTimeSelectionTable
(
    fvPatchVectorField,
    gsisKineticValueFvPatchVectorField,
    patch
);

addToRunTimeSelectionTable
(
    fvPatchVectorField,
    gsisKineticValueFvPatchVectorField,
    patchMapper
);

addToRunTimeSelectionTable
(
    fvPatchVectorField,
    gsisKineticValueFvPatchVectorField,
    dictionary
);

gsisKineticValueFvPatchScalarField::gsisKineticValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(p, iF),
    fieldName_("kineticBoundaryRho")
{}


gsisKineticValueFvPatchScalarField::gsisKineticValueFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchScalarField(p, iF, dict),
    fieldName_(dict.get<word>("field"))
{}


gsisKineticValueFvPatchScalarField::gsisKineticValueFvPatchScalarField
(
    const gsisKineticValueFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchScalarField(ptf, p, iF, mapper),
    fieldName_(ptf.fieldName_)
{}


gsisKineticValueFvPatchScalarField::gsisKineticValueFvPatchScalarField
(
    const gsisKineticValueFvPatchScalarField& ptf
)
:
    fixedValueFvPatchScalarField(ptf),
    fieldName_(ptf.fieldName_)
{}


gsisKineticValueFvPatchScalarField::gsisKineticValueFvPatchScalarField
(
    const gsisKineticValueFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    fixedValueFvPatchScalarField(ptf, iF),
    fieldName_(ptf.fieldName_)
{}


void gsisKineticValueFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const volScalarField& source =
        db().lookupObject<volScalarField>(fieldName_);

    if (source.dimensions() != internalField().dimensions())
    {
        FatalErrorInFunction << "Dimension mismatch for source " << fieldName_
            << " on " << patch().name() << exit(FatalError);
    }
    operator==(source.boundaryField()[patch().index()]);
    fixedValueFvPatchScalarField::updateCoeffs();
}


void gsisKineticValueFvPatchScalarField::write(Ostream& os) const
{
    fixedValueFvPatchScalarField::write(os);
    os.writeEntry("field", fieldName_);
}


gsisKineticValueFvPatchVectorField::gsisKineticValueFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(p, iF),
    fieldName_("kineticBoundaryU")
{}


gsisKineticValueFvPatchVectorField::gsisKineticValueFvPatchVectorField
(
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const dictionary& dict
)
:
    fixedValueFvPatchVectorField(p, iF, dict),
    fieldName_(dict.getOrDefault<word>("field", "kineticBoundaryU"))
{}


gsisKineticValueFvPatchVectorField::gsisKineticValueFvPatchVectorField
(
    const gsisKineticValueFvPatchVectorField& ptf,
    const fvPatch& p,
    const DimensionedField<vector, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    fixedValueFvPatchVectorField(ptf, p, iF, mapper),
    fieldName_(ptf.fieldName_)
{}


gsisKineticValueFvPatchVectorField::gsisKineticValueFvPatchVectorField
(
    const gsisKineticValueFvPatchVectorField& ptf
)
:
    fixedValueFvPatchVectorField(ptf),
    fieldName_(ptf.fieldName_)
{}


gsisKineticValueFvPatchVectorField::gsisKineticValueFvPatchVectorField
(
    const gsisKineticValueFvPatchVectorField& ptf,
    const DimensionedField<vector, volMesh>& iF
)
:
    fixedValueFvPatchVectorField(ptf, iF),
    fieldName_(ptf.fieldName_)
{}


void gsisKineticValueFvPatchVectorField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    const volVectorField& source =
        db().lookupObject<volVectorField>(fieldName_);

    if (source.dimensions() != internalField().dimensions())
    {
        FatalErrorInFunction << "Dimension mismatch for source " << fieldName_
            << " on " << patch().name() << exit(FatalError);
    }
    operator==(source.boundaryField()[patch().index()]);
    fixedValueFvPatchVectorField::updateCoeffs();
}


void gsisKineticValueFvPatchVectorField::write(Ostream& os) const
{
    fixedValueFvPatchVectorField::write(os);
    os.writeEntry("field", fieldName_);
}

}
