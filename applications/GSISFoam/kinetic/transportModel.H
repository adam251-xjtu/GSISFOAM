#ifndef gsisTransportModel_H
#define gsisTransportModel_H

#include "fvCFD.H"
#include "gsisDimensions.H"
#include "gsisThreadPool.H"
#include <cmath>

namespace Foam
{

class gsisTransportModel
{
    dimensionedScalar R_;
    dimensionedScalar Pr_;
    dimensionedScalar TRef_;
    dimensionedScalar muRef_;
    dimensionedScalar omega_;
    dimensionedScalar Cv_;
    dimensionedScalar Cp_;
    scalar invTRef_;
    scalar muRefVal_;
    scalar omegaVal_;
    scalar cpOverPr_;
    bool omegaIsHalf_;
    bool omegaIsOne_;

public:
    explicit gsisTransportModel(const dictionary& dict)
    :
        R_("R", gsisDimensions::dimGasConstant, dict),
        Pr_("Pr", dimless, dict),
        TRef_("TRef", dimTemperature, dict),
        muRef_("muRef", gsisDimensions::dimDynamicViscosity, dict),
        omega_("omega", dimless, dict),
        Cv_("Cv", gsisDimensions::dimGasConstant, 1.5*R_.value()),
        Cp_("Cp", gsisDimensions::dimGasConstant, 2.5*R_.value()),
        invTRef_(1.0/TRef_.value()),
        muRefVal_(muRef_.value()),
        omegaVal_(omega_.value()),
        cpOverPr_(Cp_.value()/Pr_.value()),
        omegaIsHalf_(Foam::mag(omegaVal_ - 0.5) < 1e-12),
        omegaIsOne_(Foam::mag(omegaVal_ - 1.0) < 1e-12)
    {}

    const dimensionedScalar& R() const
    {
        return R_;
    }

    const dimensionedScalar& Pr() const
    {
        return Pr_;
    }

    const dimensionedScalar& Cv() const
    {
        return Cv_;
    }

    const dimensionedScalar& Cp() const
    {
        return Cp_;
    }

    tmp<volScalarField> mu(const volScalarField& T) const
    {
        return muRef_*pow(T/TRef_, omega_.value());
    }

    inline scalar mu(const scalar T) const
    {
        const scalar x = T*invTRef_;
        if (omegaIsHalf_) return muRefVal_*std::sqrt(x);
        if (omegaIsOne_) return muRefVal_*x;
        return muRefVal_*std::pow(x, omegaVal_);
    }

    tmp<volScalarField> kappa(const volScalarField& T) const
    {
        return Cp_*mu(T)/Pr_;
    }

    // In-place fused update of mu and kappa with zero temporary field allocations
    // and single pow() evaluation per cell/boundary face.
    void updateTransportFields
    (
        const volScalarField& T,
        volScalarField& muField,
        volScalarField& kappaField
    ) const
    {
        const scalarField& tIn = T.primitiveField();
        scalarField& muIn = muField.primitiveFieldRef();
        scalarField& kapIn = kappaField.primitiveFieldRef();
        const label nCells = tIn.size();
        const scalar cpr = cpOverPr_;

        auto& pool = gsisThreadPool::instance();
        if (pool.nThreads() > 1 && nCells >= 2048)
        {
            pool.parallelFor
            (
                0, nCells, 1024,
                [&](const label, const label c0, const label c1)
                {
                    for (label c = c0; c < c1; ++c)
                    {
                        const scalar m = mu(tIn[c]);
                        muIn[c] = m;
                        kapIn[c] = cpr*m;
                    }
                }
            );
        }
        else
        {
            for (label c = 0; c < nCells; ++c)
            {
                const scalar m = mu(tIn[c]);
                muIn[c] = m;
                kapIn[c] = cpr*m;
            }
        }

        const auto& tBf = T.boundaryField();
        auto& muBf = muField.boundaryFieldRef();
        auto& kapBf = kappaField.boundaryFieldRef();
        forAll(tBf, patchi)
        {
            const scalarField& tp = tBf[patchi];
            scalarField& mup = muBf[patchi];
            scalarField& kapp = kapBf[patchi];
            forAll(tp, pf)
            {
                const scalar m = mu(tp[pf]);
                mup[pf] = m;
                kapp[pf] = cpr*m;
            }
        }
    }
};

}

#endif
