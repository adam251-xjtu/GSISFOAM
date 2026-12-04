# DVM kinetic-wall verification case

This is a small, numerically scaled monatomic test, not a validated
dimensional air cavity benchmark. It uses a 4x4 spatial mesh and 9x9x9
velocity grid. Gas wall velocity and temperature are supplied by the DVM;
solid wall data live separately in `constant/DVMProperties`.

After building the boundary library and `GSISFOAM`, run in this directory:

```sh
blockMesh
GSISFOAM
```

The moving solid wall has `U=(0.2,0,0)`, `T=1.1`. Gas-side values are not
fixed to these numbers. Macro and outer convergence are required.
This example enables nonlinear beta and conservative projection.
`boundaries.macroUpdate maxwellianIncrement` updates the total boundary
flux inside each macro iteration. Set it to `frozen` only for comparison.

Stationary walls can use `thermalType adiabatic` or `thermalType heatFlux`
under `boundaries.wallStates.<patch>`. For the latter, add `heatFlux 0.03`
(positive into the gas, in the case's energy-flux units). The `T` entry is
then an initial guess for the discrete reflected-temperature solve, not a
fixed gas temperature. Non-isothermal moving walls are not supported.

The complete configuration, numerical tests, equation interpretations and
remaining GSIS-II/AP limitations are in `docs/GSIS_IMPLEMENTATION_AUDIT.md`
at the repository root. The other `lidDrivenCavity` case remains LBE.
