# Supported Interfaces

This document describes the submission source package, `GSISOpenFOAM`.
Names listed here are case-sensitive. Only `DVM` and `LBE` are registered
kinetic backend names.

## Case Dictionaries

| Dictionary | Purpose |
| --- | --- |
| `GSISProperties` | Kinetic selection, coupling, gas transport and density macro selection |
| `DVMProperties` | Nonlinear distribution, relaxation/full collisions and velocity grid |
| `LBEProperties` | Perturbation distribution, linearized relaxation/full collisions and reference state |
| `DensityProperties` | Conservative density macro solver |
| `boundaryProperty` | Shared kinetic wall, reservoir and outlet configuration |

Minimal selection:

```foam
kineticSolver { type DVM; }  // DVM | LBE
macroSolver { formulation densityBased; densityProperties DensityProperties; }
projection { type maxwellianResidual; }
```

Both kinetic property files use:

```foam
collisionOperator relaxation;    // relaxation | fastSpectral | tcheremissine
collisionModel    Shakhov;       // BGK | Shakhov | ESBGK (when collisionOperator is relaxation)
collisionScale    0.01;          // used by fastSpectral and tcheremissine
velocitySpace
{
    xiMin (-6 -6 -6);
    xiMax ( 6  6  6);
    nXiPerDim 8;
}
```

The grid is a three-dimensional Cartesian midpoint quadrature, also for a
two-dimensional physical mesh. `fastSpectral` requires a uniform cubic grid
centered at zero. The direct velocity-pair kernel includes an allocation guard
`tcheremissine.maxPairCount`.

## Collision Parameters

| Group | Controls |
| --- | --- |
| Shared | `collisionOperator`, `collisionModel` (`BGK`, `Shakhov`, `ESBGK`), `collisionScale`, `collisionExponent` |
| Relaxation (DVM) | `boundCollisionEquilibrium`, `conservativeCollisionCorrection` |
| `fastSpectral` | `angularResolution`, `radialResolution`, `cutoffRadius`, `KnPrime`, `alpha`, `gamma`, `zeroPadding`, `paddingFactor`, `conservationCorrection` |
| `tcheremissine` | `angularSamples`, `pairStride`, `maxPairCount`, `minimumProduct` |
| LBE cache | `cacheLinearizedCollision` |

`collisionModel` selects the relaxation equilibrium (`BGK`, `Shakhov` or
`ESBGK`) when `collisionOperator` is `relaxation` in either `DVM` or `LBE`.
`collisionExponent` belongs to the direct velocity-pair kernel.
`cutoffRadius` is in the same velocity units as the grid.
Full-collision and transport coefficients require a consistent physical calibration.

`DVMProperties` also exposes `collisionPositivityCorrection`,
`conservativeProjectionCorrection`, `projectionSafetyFactor`,
`projectionMomentTolerance`, `minDistribution`, `minTemperature`,
`writeDistributions`, `batchEquilibrium`, `fusedMoments` and `profileTimings`.

`LBEProperties.referenceState` accepts `useInitialAverages`, `p0`,
`U0` and `T0`. Other LBE controls are `writePerturbations`, `profileTimings`,
`minTemperature`, `maxRecommendedCourant`, `limitPerturbations`,
`minDistributionFraction` and `perturbationLimiter`. Keep
`limitPerturbations false` for an unmodified linear perturbation evolution.

## Macro Coupling

`GSIS.type` is `GSISII`. `GSIS.mode` is `transient` or `steady`; the latter
requires `ddtSchemes { default steadyState; }`. A nonzero `deltaT` still
sets an iteration/response scale for the steady driver.

`macroSolve`, `maxOuterIter`, `tolerance`, `macroMaxIter`, `macroTolerance`,
`macroRequireConvergence` and `outerRequireConvergence` control convergence.
`alphaHoT` weights the higher-order constitutive correction and
`omegaProjection` weights macro feedback. `macroSolve false` with
`omegaProjection 0` and `maxOuterIter 1` provides independent kinetic stepping.

The density macro interface supports `solveMass`, `solveMomentum`,
`solveEnergy`, `densityFluxScheme Roe`, and these iteration methods:

| `iterationMethod` | Controls |
| --- | --- |
| `legacy` | Original density-equation iteration |
| `implicitDefectCorrection` | `acousticImplicitCoefficient` |
| `luSgs` | `luSgs { CFL; sweeps; relaxation; minDensity; minTemperature; }` |
| `ffdDefectCorrection` | `ffd { sweeps; relaxation; tolerance; transport; transportMesh; linearSolver; diffusionIterations; diffusionCycles; responseTime; maxTraceCourant; warmStart; macroCorrectors; fixedMacroCorrectors; }` |

The optional `GSIS.macroWallLayers` requires density `luSgs`.
`bodyForce` must be zero because velocity-space force transport is not supplied.

## Boundary Interface

The runtime patch types are `gsisKineticValue`, `gsisDVMDistribution` and
`gsisDVMPeriodic`, alongside standard OpenFOAM patch types.
They preserve the kinetic moment and molecular flux boundary contracts.

`boundaryProperty` selects `wallPatches`, `farFieldPatches`, `outletPatches`,
`wallStates`, `farFieldStates` and `macroUpdate`.
Both backends support `frozen` and `maxwellianIncrement` macro wall updates.
DVM additionally supports `grad13Increment`.
Wall reflection is `diffuse`, `specular` or `CLL`; thermal conditions are
`isothermal`, `adiabatic` or `heatFlux`.

The `CLL` controls are `maxKernelEntries`, `cachedKernels`, `balanceTolerance`
and `balanceIterations`. CLL wall states use `normalEnergyAccommodation` and
`tangentialMomentumAccommodation`. Thermal boundary details remain subject to
the checks in the shared boundary implementation.

## Naming Policy

There are no aliases for the two kinetic backend names. Invalid backend,
collision and macro-formulation selections are rejected. Top-level kinetic
properties, macro selection and density properties use a positive keyword
list, so unsupported controls cannot silently select another interface.
Fields `p` and `kineticBoundaryP` are thermodynamic state and boundary fields
within the density formulation.
