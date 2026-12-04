# 2D Lid-Driven Cavity Tutorial (`cavity2D`)

Steady rarefied 2D lid-driven cavity benchmark at `Kn = 0.1` (`16 x 16` physical
mesh, `8^3 = 512` Cartesian velocity nodes, isothermal diffuse walls, lid speed
`U_lid = (0.15, 0, 0)`).

## Quick Start

```bash
source /path/to/OpenFOAM-v2506/etc/bashrc
export GSIS_PROJECT_DIR=/path/to/GSISOpenFOAM
source "$GSIS_PROJECT_DIR/etc/environment"
cd "$GSIS_PROJECT_DIR/tutorials/cavity2D"
./Allrun
```

To reset generated mesh and output directories:

```bash
./Allclean
```

## Switching Models

- **Relaxation models**: edit `collisionModel` in `constant/DVMProperties` (or
  `constant/LBEProperties`) between `Shakhov`, `BGK`, and `ESBGK`.
- **Linearized Boltzmann branch**: change `kineticSolver.type` from `DVM` to
  `LBE` in `constant/GSISProperties`.
- **Full Boltzmann collision operators**: set `collisionOperator fastSpectral;`
  (or `tcheremissine;`) in `constant/DVMProperties` or `constant/LBEProperties`.
  For nonlinear `DVM` full collisions, switch `GSIS.mode` to `transient` and
  `ddtSchemes.default` to `Euler` with `deltaT <= 0.01`.
