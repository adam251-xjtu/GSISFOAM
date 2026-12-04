#ifndef roeMacroFluxScheme_H
#define roeMacroFluxScheme_H

#include "macroFluxScheme.H"

namespace Foam
{

class roeMacroFluxScheme
:
    public macroFluxScheme
{
    scalar gamma_;
    scalar gammaMinusOne_;
    scalar RValue_;
    scalar entropyFixCoefficient_;
    scalar minDensity_;
    scalar minTemperature_;

    struct faceFlux
    {
        scalar mass;
        vector momentum;
        scalar energy;
    };

    scalar entropyFixedAbsEigenvalue(const scalar lambda, const scalar a) const
    {
        const scalar absLambda = mag(lambda);
        const scalar delta = max(entropyFixCoefficient_*a, VSMALL);

        if (absLambda < delta)
        {
            return 0.5*(sqr(absLambda)/delta + delta);
        }

        return absLambda;
    }

    faceFlux calcFaceFlux
    (
        const vector& Sf,
        const scalar rhoLeft,
        const vector& ULeft,
        const scalar pLeft,
        const scalar rhoELeft,
        const scalar rhoRight,
        const vector& URight,
        const scalar pRight,
        const scalar rhoERight
    ) const
    {
        const scalar area = mag(Sf);

        if (area <= VSMALL)
        {
            return {0.0, vector::zero, 0.0};
        }

        const vector n = Sf/area;

        const scalar rhoL = max(rhoLeft, minDensity_);
        const scalar rhoR = max(rhoRight, minDensity_);

        const scalar pL = max(pLeft, rhoL*RValue_*minTemperature_);
        const scalar pR = max(pRight, rhoR*RValue_*minTemperature_);

        const scalar rhoEL = max
        (
            rhoELeft,
            pL/gammaMinusOne_ + 0.5*rhoL*magSqr(ULeft)
        );
        const scalar rhoER = max
        (
            rhoERight,
            pR/gammaMinusOne_ + 0.5*rhoR*magSqr(URight)
        );

        const scalar unL = ULeft & n;
        const scalar unR = URight & n;

        const scalar massFluxL = rhoL*unL;
        const scalar massFluxR = rhoR*unR;

        const vector momentumFluxL = rhoL*unL*ULeft + pL*n;
        const vector momentumFluxR = rhoR*unR*URight + pR*n;

        const scalar energyFluxL = (rhoEL + pL)*unL;
        const scalar energyFluxR = (rhoER + pR)*unR;

        const scalar sqrtRhoL = sqrt(rhoL);
        const scalar sqrtRhoR = sqrt(rhoR);
        const scalar denom = max(sqrtRhoL + sqrtRhoR, VSMALL);

        const vector UTilde = (sqrtRhoL*ULeft + sqrtRhoR*URight)/denom;

        const scalar HL = (rhoEL + pL)/rhoL;
        const scalar HR = (rhoER + pR)/rhoR;
        const scalar HTilde = (sqrtRhoL*HL + sqrtRhoR*HR)/denom;

        const scalar qTildeSqr = magSqr(UTilde);
        const scalar aFloor = sqrt(max(gamma_*RValue_*minTemperature_, VSMALL));
        const scalar aTildeSqr = max
        (
            gammaMinusOne_*(HTilde - 0.5*qTildeSqr),
            sqr(aFloor)
        );
        const scalar aTilde = sqrt(aTildeSqr);
        const scalar unTilde = UTilde & n;
        const scalar rhoTilde = sqrtRhoL*sqrtRhoR;

        const scalar deltaRho = rhoR - rhoL;
        const vector deltaU = URight - ULeft;
        const scalar deltaUn = deltaU & n;
        const vector deltaUt = deltaU - deltaUn*n;
        const scalar deltaP = pR - pL;

        const scalar alphaMinus =
            0.5*(deltaP - rhoTilde*aTilde*deltaUn)/aTildeSqr;
        const scalar alphaPlus =
            0.5*(deltaP + rhoTilde*aTilde*deltaUn)/aTildeSqr;
        const scalar alphaContact = deltaRho - deltaP/aTildeSqr;

        const scalar lambdaMinus =
            entropyFixedAbsEigenvalue(unTilde - aTilde, aTilde);
        const scalar lambdaContact =
            entropyFixedAbsEigenvalue(unTilde, aTilde);
        const scalar lambdaPlus =
            entropyFixedAbsEigenvalue(unTilde + aTilde, aTilde);

        const scalar halfQTildeSqr = 0.5*qTildeSqr;
        const scalar UTildeDotDeltaUt = UTilde & deltaUt;

        const scalar massDiss =
            lambdaMinus*alphaMinus
          + lambdaContact*alphaContact
          + lambdaPlus*alphaPlus;

        const vector momentumDiss =
            lambdaMinus*alphaMinus*(UTilde - aTilde*n)
          + lambdaContact*(alphaContact*UTilde + rhoTilde*deltaUt)
          + lambdaPlus*alphaPlus*(UTilde + aTilde*n);

        const scalar energyDiss =
            lambdaMinus*alphaMinus*(HTilde - aTilde*unTilde)
          + lambdaContact
            *(alphaContact*halfQTildeSqr + rhoTilde*UTildeDotDeltaUt)
          + lambdaPlus*alphaPlus*(HTilde + aTilde*unTilde);

        return
        {
            area*(0.5*(massFluxL + massFluxR) - 0.5*massDiss),
            area*(0.5*(momentumFluxL + momentumFluxR) - 0.5*momentumDiss),
            area*(0.5*(energyFluxL + energyFluxR) - 0.5*energyDiss)
        };
    }

public:
    roeMacroFluxScheme
    (
        const dictionary& dict,
        const fvMesh& mesh,
        const gsisTransportModel& transport
    )
    :
        macroFluxScheme("roe", mesh, transport),
        gamma_(transport.Cp().value()/transport.Cv().value()),
        gammaMinusOne_(gamma_ - 1.0),
        RValue_(transport.R().value()),
        entropyFixCoefficient_
        (
            dict.lookupOrDefault<scalar>("roeEntropyFixCoefficient", 0.1)
        ),
        minDensity_(dict.lookupOrDefault<scalar>("roeMinDensity", VSMALL)),
        minTemperature_
        (
            dict.lookupOrDefault<scalar>("roeMinTemperature", VSMALL)
        )
    {
        if (gammaMinusOne_ <= VSMALL)
        {
            FatalIOErrorInFunction(dict)
                << "Roe flux requires gamma=Cp/Cv > 1. Current gamma="
                << gamma_ << exit(FatalIOError);
        }

        Info<< "Density-based macro flux scheme: Roe"
            << " (gamma=" << gamma_
            << ", entropyFixCoefficient=" << entropyFixCoefficient_
            << ")" << nl << endl;
    }

    void update
    (
        const volScalarField& rho,
        const volVectorField& U,
        const volScalarField& T,
        const volScalarField& p,
        const volScalarField& rhoE
    ) override
    {
        (void)T;

        const labelUList& owner = mesh_.owner();
        const labelUList& neighbour = mesh_.neighbour();
        const vectorField& Sf = mesh_.Sf().primitiveField();

        scalarField& massFlux = massFlux_.primitiveFieldRef();
        vectorField& momentumFlux = momentumFlux_.primitiveFieldRef();
        scalarField& energyFlux = energyFlux_.primitiveFieldRef();

        const scalarField& rhoCells = rho.primitiveField();
        const vectorField& UCells = U.primitiveField();
        const scalarField& pCells = p.primitiveField();
        const scalarField& rhoECells = rhoE.primitiveField();

        forAll(owner, facei)
        {
            const label own = owner[facei];
            const label nei = neighbour[facei];

            const faceFlux flux = calcFaceFlux
            (
                Sf[facei],
                rhoCells[own],
                UCells[own],
                pCells[own],
                rhoECells[own],
                rhoCells[nei],
                UCells[nei],
                pCells[nei],
                rhoECells[nei]
            );

            massFlux[facei] = flux.mass;
            momentumFlux[facei] = flux.momentum;
            energyFlux[facei] = flux.energy;
        }

        forAll(mesh_.boundary(), patchi)
        {
            fvsPatchScalarField& massPatch =
                massFlux_.boundaryFieldRef()[patchi];
            fvsPatchVectorField& momentumPatch =
                momentumFlux_.boundaryFieldRef()[patchi];
            fvsPatchScalarField& energyPatch =
                energyFlux_.boundaryFieldRef()[patchi];

            if (mesh_.boundary()[patchi].type() == "empty")
            {
                forAll(massPatch, facei)
                {
                    massPatch[facei] = 0.0;
                    momentumPatch[facei] = vector::zero;
                    energyPatch[facei] = 0.0;
                }
                continue;
            }

            const vectorField& patchSf = mesh_.Sf().boundaryField()[patchi];
            const labelUList& faceCells = mesh_.boundary()[patchi].faceCells();

            const fvPatchScalarField& rhoPatch = rho.boundaryField()[patchi];
            const fvPatchVectorField& UPatch = U.boundaryField()[patchi];
            const fvPatchScalarField& pPatch = p.boundaryField()[patchi];
            const fvPatchScalarField& rhoEPatch = rhoE.boundaryField()[patchi];

            forAll(massPatch, facei)
            {
                const label own = faceCells[facei];
                const bool kineticBoundary = UPatch.type() == "gsisKineticValue";

                const faceFlux flux = calcFaceFlux
                (
                    patchSf[facei],
                    kineticBoundary ? rhoPatch[facei] : rhoCells[own],
                    kineticBoundary ? UPatch[facei] : UCells[own],
                    kineticBoundary ? pPatch[facei] : pCells[own],
                    kineticBoundary ? rhoEPatch[facei] : rhoECells[own],
                    rhoPatch[facei],
                    UPatch[facei],
                    pPatch[facei],
                    rhoEPatch[facei]
                );

                massPatch[facei] = flux.mass;
                momentumPatch[facei] = flux.momentum;
                energyPatch[facei] = flux.energy;
            }
        }
    }
};

}

#endif
