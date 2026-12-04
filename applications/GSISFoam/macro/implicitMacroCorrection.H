#ifndef implicitMacroCorrection_H
#define implicitMacroCorrection_H

#include "fvCFD.H"
#include "gaussConvectionScheme.H"
#include "IStringStream.H"

namespace Foam
{

template<class Type>
void addImplicitMacroCorrection
(
    fvMatrix<Type>& equation,
    GeometricField<Type, fvPatchField, volMesh>& field,
    const surfaceScalarField& flux,
    const surfaceScalarField& diffusivity,
    const bool implicitConvection
)
{
    // Derived fields (rhoE) need matrix coefficients, not a new physical BC.
    auto& patches = field.boundaryFieldRef();
    PtrList<fvPatchField<Type>> savedPatches(patches.size());
    forAll(patches, patchi)
    {
        if (patches[patchi].type() == "calculated")
        {
            const Field<Type> values(patches[patchi]);
            savedPatches.set
            (
                patchi,
                patches.set
                (
                    patchi,
                    fvPatchField<Type>::New
                    (
                        "fixedValue", field.mesh().boundary()[patchi], field
                    )
                )
            );
            patches[patchi] == values;
        }
    }
    fvMatrix<Type> spatial(-fvm::laplacian(diffusivity, field));
    if (implicitConvection)
    {
        IStringStream scheme("upwind");
        fv::gaussConvectionScheme<Type> convection(field.mesh(), flux, scheme);
        spatial += convection.fvmDiv(flux, field);
    }
    // Add A*(W_new-W_old), not extra diffusion to the converged equation.
    const GeometricField<Type, fvPatchField, volMesh> explicitPart(spatial & field);
    equation += spatial;
    equation -= explicitPart;
    forAll(savedPatches, patchi)
    {
        if (savedPatches.set(patchi))
            patches.set(patchi, savedPatches.release(patchi));
    }
}

}

#endif
