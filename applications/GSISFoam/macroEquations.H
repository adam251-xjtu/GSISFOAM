// Freeze only the kinetic HoTs during the macro inner loop.
#include "updateSyntheticFluxes.H"

surfaceScalarField macroAcousticDiffusivity
(
    IOobject
    (
        "macroAcousticDiffusivity", runTime.timeName(), mesh,
        IOobject::NO_READ, IOobject::NO_WRITE, false
    ),
    mesh,
    dimensionedScalar("zeroAcoustic", dimArea/dimTime, 0)
);
if (implicitMacro && macroAcousticCoefficient > 0)
{
    macroAcousticDiffusivity =
        macroAcousticCoefficient
       *sqrt((gsisTransport.Cp()/Cv)*R*fvc::interpolate(T))/mesh.deltaCoeffs();
}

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
