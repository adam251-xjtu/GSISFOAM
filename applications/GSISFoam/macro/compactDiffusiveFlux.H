#ifndef compactDiffusiveFlux_H
#define compactDiffusiveFlux_H

#include "fvCFD.H"

namespace Foam
{

// Conservative face-normal NSF diffusive correction on interior and coupled
// faces. Cancels wide-stencil collocated checkerboard modes and prevents frozen
// kinetic wall values from leaking into the adjacent interior-face gradient,
// while leaving non-coupled kinetic boundary fluxes untouched.
inline void computeCompactDiffusiveCorrection
(
    const fvMesh& mesh,
    const volScalarField& mu,
    const volScalarField& kappa,
    const volVectorField& U,
    const volScalarField& T,
    const volTensorField& gradU,
    const volVectorField& gradT,
    surfaceVectorField& stressCorr,
    surfaceScalarField& heatCorr
)
{
    const surfaceVectorField nf(mesh.Sf()/mesh.magSf());
    const surfaceVectorField dGradU
    (
        fvc::snGrad(U) - (nf & fvc::interpolate(gradU))
    );
    stressCorr =
        -fvc::interpolate(mu)*mesh.magSf()
       *(dGradU + (scalar(1)/scalar(3))*(dGradU & nf)*nf);
    heatCorr =
        -fvc::interpolate(kappa)*mesh.magSf()
       *(fvc::snGrad(T) - (fvc::interpolate(gradT) & nf));

    forAll(mesh.boundary(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            stressCorr.boundaryFieldRef()[patchi] = vector::zero;
            heatCorr.boundaryFieldRef()[patchi] = 0.0;
        }
    }
}

}

#endif
