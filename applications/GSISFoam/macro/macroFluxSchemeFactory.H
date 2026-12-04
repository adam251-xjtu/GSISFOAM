#ifndef macroFluxSchemeFactory_H
#define macroFluxSchemeFactory_H

#include "roeMacroFluxScheme.H"

namespace Foam
{

inline autoPtr<macroFluxScheme> NewMacroFluxScheme
(
    const dictionary& macroSolverDict,
    const fvMesh& mesh,
    const gsisTransportModel& transport
)
{
    const word schemeType
    (
        macroSolverDict.lookupOrDefault<word>("densityFluxScheme", "Roe")
    );

    if (schemeType == "Roe" || schemeType == "roe" || schemeType == "ROE")
    {
        return autoPtr<macroFluxScheme>
        (
            new roeMacroFluxScheme(macroSolverDict, mesh, transport)
        );
    }

    FatalIOErrorInFunction(macroSolverDict)
        << "Unsupported macroSolver.densityFluxScheme=" << schemeType
        << ". Available schemes: Roe. Add new schemes through "
        << "macroFluxSchemeFactory.H." << exit(FatalIOError);

    return autoPtr<macroFluxScheme>(nullptr);
}

}

#endif
