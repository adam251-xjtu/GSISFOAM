#ifndef compactDiffusiveFlux_H
#define compactDiffusiveFlux_H

#include "fvCFD.H"
#include "gsisThreadPool.H"

namespace Foam
{

inline bool gsisIsOrthogonalLinearMesh(const fvMesh& mesh)
{
    static const fvMesh* cachedMesh = nullptr;
    static bool cachedResult = false;
    if (cachedMesh == &mesh && !mesh.moving())
    {
        return cachedResult;
    }

    bool linearInterp = true;
    const dictionary& schemes = mesh.schemesDict();
    if (schemes.found("interpolationSchemes"))
    {
        const dictionary& interpDict = schemes.subDict("interpolationSchemes");
        if (interpDict.size() > 1)
        {
            linearInterp = false;
        }
        else if (interpDict.found("default"))
        {
            linearInterp =
                (interpDict.get<word>("default") == "linear");
        }
    }

    bool ortho = linearInterp;
    if (ortho)
    {
        const surfaceVectorField& kCorr = mesh.nonOrthCorrectionVectors();
        const vectorField& kInt = kCorr.primitiveField();
        forAll(kInt, f)
        {
            if (magSqr(kInt[f]) > 1e-24)
            {
                ortho = false;
                break;
            }
        }
        if (ortho)
        {
            forAll(mesh.boundary(), p)
            {
                if (!mesh.boundary()[p].coupled()) continue;
                const vectorField& kp = kCorr.boundaryField()[p];
                forAll(kp, pf)
                {
                    if (magSqr(kp[pf]) > 1e-24)
                    {
                        ortho = false;
                        break;
                    }
                }
                if (!ortho) break;
            }
        }
    }

    cachedMesh = &mesh;
    cachedResult = ortho;
    return ortho;
}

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
    if (gsisIsOrthogonalLinearMesh(mesh))
    {
        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();
        const label nInt = owner.size();

        const vectorField& Sf = mesh.Sf().primitiveField();
        const scalarField& magSf = mesh.magSf().primitiveField();
        const scalarField& w = mesh.weights().primitiveField();
        const scalarField& dc = mesh.deltaCoeffs().primitiveField();

        const scalarField& muC = mu.primitiveField();
        const scalarField& kapC = kappa.primitiveField();
        const vectorField& UC = U.primitiveField();
        const scalarField& TC = T.primitiveField();
        const tensorField& gUC = gradU.primitiveField();
        const vectorField& gTC = gradT.primitiveField();

        vectorField& sOut = stressCorr.primitiveFieldRef();
        scalarField& hOut = heatCorr.primitiveFieldRef();

        const auto evalInternalRange = [&](const label f0, const label f1)
        {
            constexpr scalar oneThird = scalar(1)/scalar(3);
            for (label f = f0; f < f1; ++f)
            {
                const label own = owner[f];
                const label nei = neighbour[f];
                const scalar area = magSf[f];
                const vector nf = Sf[f]/area;
                const scalar wf = w[f];
                const scalar wNei = 1.0 - wf;
                const scalar dcf = dc[f];

                const scalar muf = wf*muC[own] + wNei*muC[nei];
                const scalar kapf = wf*kapC[own] + wNei*kapC[nei];

                const tensor gUf = wf*gUC[own] + wNei*gUC[nei];
                const vector gTf = wf*gTC[own] + wNei*gTC[nei];

                const vector snGradU = dcf*(UC[nei] - UC[own]);
                const vector dGradU = snGradU - (nf & gUf);

                sOut[f] =
                    (-muf*area)*(dGradU + (oneThird*(dGradU & nf))*nf);

                const scalar snGradT = dcf*(TC[nei] - TC[own]);
                hOut[f] = (-kapf*area)*(snGradT - (gTf & nf));
            }
        };

        auto& pool = gsisThreadPool::instance();
        if (pool.nThreads() > 1 && nInt >= 2048)
        {
            pool.parallelFor
            (
                0, nInt, 2048,
                [&](const label, const label f0, const label f1)
                {
                    evalInternalRange(f0, f1);
                }
            );
        }
        else
        {
            evalInternalRange(0, nInt);
        }

        constexpr scalar oneThird = scalar(1)/scalar(3);
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];
            vectorField& sPatch = stressCorr.boundaryFieldRef()[patchi];
            scalarField& hPatch = heatCorr.boundaryFieldRef()[patchi];

            if (!patch.coupled())
            {
                sPatch = vector::zero;
                hPatch = 0.0;
                continue;
            }

            const vectorField& pSf = mesh.Sf().boundaryField()[patchi];
            const scalarField& pMagSf = mesh.magSf().boundaryField()[patchi];
            const scalarField& pw = mesh.weights().boundaryField()[patchi];
            const scalarField& pdc = mesh.deltaCoeffs().boundaryField()[patchi];

            const scalarField muOwn(mu.boundaryField()[patchi].patchInternalField());
            const scalarField muNei(mu.boundaryField()[patchi].patchNeighbourField());
            const scalarField kapOwn(kappa.boundaryField()[patchi].patchInternalField());
            const scalarField kapNei(kappa.boundaryField()[patchi].patchNeighbourField());
            const vectorField UOwn(U.boundaryField()[patchi].patchInternalField());
            const vectorField UNei(U.boundaryField()[patchi].patchNeighbourField());
            const scalarField TOwn(T.boundaryField()[patchi].patchInternalField());
            const scalarField TNei(T.boundaryField()[patchi].patchNeighbourField());
            const tensorField gUOwn(gradU.boundaryField()[patchi].patchInternalField());
            const tensorField gUNei(gradU.boundaryField()[patchi].patchNeighbourField());
            const vectorField gTOwn(gradT.boundaryField()[patchi].patchInternalField());
            const vectorField gTNei(gradT.boundaryField()[patchi].patchNeighbourField());

            forAll(sPatch, pf)
            {
                const scalar area = pMagSf[pf];
                const vector nf = pSf[pf]/area;
                const scalar wf = pw[pf];
                const scalar wNei = 1.0 - wf;
                const scalar dcf = pdc[pf];

                const scalar muf = wf*muOwn[pf] + wNei*muNei[pf];
                const scalar kapf = wf*kapOwn[pf] + wNei*kapNei[pf];
                const tensor gUf = wf*gUOwn[pf] + wNei*gUNei[pf];
                const vector gTf = wf*gTOwn[pf] + wNei*gTNei[pf];

                const vector snGradU = dcf*(UNei[pf] - UOwn[pf]);
                const vector dGradU = snGradU - (nf & gUf);
                sPatch[pf] =
                    (-muf*area)*(dGradU + (oneThird*(dGradU & nf))*nf);

                const scalar snGradT = dcf*(TNei[pf] - TOwn[pf]);
                hPatch[pf] = (-kapf*area)*(snGradT - (gTf & nf));
            }
        }
        return;
    }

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
