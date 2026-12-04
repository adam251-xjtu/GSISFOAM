#ifndef gsisTransportModel_H
#define gsisTransportModel_H

#include "fvCFD.H"
#include "gsisDimensions.H"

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

public:
    explicit gsisTransportModel(const dictionary& dict)
    :
        R_("R", gsisDimensions::dimGasConstant, dict),
        Pr_("Pr", dimless, dict),
        TRef_("TRef", dimTemperature, dict),
        muRef_("muRef", gsisDimensions::dimDynamicViscosity, dict),
        omega_("omega", dimless, dict),
        Cv_("Cv", gsisDimensions::dimGasConstant, 1.5*R_.value()),
        Cp_("Cp", gsisDimensions::dimGasConstant, 2.5*R_.value())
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

    scalar mu(const scalar T) const
    {
        return muRef_.value()*Foam::pow(T/TRef_.value(), omega_.value());
    }

    tmp<volScalarField> kappa(const volScalarField& T) const
    {
        return Cp_*mu(T)/Pr_;
    }
};

}

#endif
