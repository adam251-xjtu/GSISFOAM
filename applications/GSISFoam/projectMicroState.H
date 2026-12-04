// Feedback changes the distribution, not just its reported moments. Each
// backend enforces its own discrete representation of the target macro state.
if (doMacroSolve) kineticSolverPtr->projectFromMacro
(
    rho, U, T, macroSolve ? omegaProjection : 0.0
);

microResidual =
    dimensionedScalar
    (
        "microResidualValue",
        dimless,
        kineticSolverPtr->kineticResidual()
    );
