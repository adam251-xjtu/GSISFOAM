// Freeze only the kinetic HoTs during the macro inner loop.
#include "updateSyntheticFluxes.H"

const surfaceScalarField macroAcousticDiffusivity
(
    IOobject
    (
        "macroAcousticDiffusivity", runTime.timeName(), mesh,
        IOobject::NO_READ, IOobject::NO_WRITE, false
    ),
    (implicitMacro ? macroAcousticCoefficient : 0)
   *sqrt((gsisTransport.Cp()/Cv)*R*fvc::interpolate(T))/mesh.deltaCoeffs()
);

if (densityBasedMacro)
{
    if (luSgsMacro)
    {
        #include "macro/densityLuSgsMacroEquations.H"
    }
    else
    {
        #include "macro/densityBasedMacroEquations.H"
    }
}
