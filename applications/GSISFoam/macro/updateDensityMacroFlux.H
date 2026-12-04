// Replace wall face fluxes with the kinetic contribution before any density
// equation uses them. Interior faces retain the selected conservative flux.
macroFluxPtr->update(rho, U, T, p, rhoE);
kineticSolverPtr->correctMacroConvectiveFluxes
(
    macroFluxPtr->massFlux(), macroFluxPtr->momentumFlux(),
    macroFluxPtr->energyFlux(), sigmaTotal, qTotal
);
rhoPhi = macroFluxPtr->massFlux();
