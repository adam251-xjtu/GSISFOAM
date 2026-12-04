# Code Guide

## Reading Order

Start at `applications/GSISFoam/GSISFoam.C`. The driver owns the OpenFOAM
fields; the kinetic and macro objects reference those fields. The included
`.H` fragments inside `main()` are parts of the driver, not independent
translation units.

| File or directory | Responsibility |
| --- | --- |
| `createFields.H` | Create conserved/primitive fields, kinetic boundary moments, stresses and heat fluxes |
| `createControls.H` | Read and constrain the public coupling and density-solver controls |
| `kinetic/kineticSolverFactory.H` | Construct the selected DVM or LBE object |
| `kinetic/kineticSolverBase.H` | Shared field references and kinetic/macro flux contract |
| `kinetic/dvmKineticSolver.H` | Full distribution, molecular transport, moment extraction and conservative feedback |
| `kinetic/lbeKineticSolver.H` | Perturbation distribution, fixed reference state and linearized collisions |
| `kinetic/discreteBoltzmannCollision.H` | Both full collision kernels and the five-invariant collision correction |
| `kinetic/dvmFft.H` | FFTW buffer and reusable transform-plan ownership |
| `constructHoT.H` | Form kinetic departures from the current constitutive approximation |
| `macroEquations.H` and `macro/` | Density macro equations, fluxes and iterative response |
| `projectMicroState.H` | Transfer the macro update back to the kinetic representation |
| `convergenceCheck.H` and `macroBalanceResidual.H` | Update norms and conservation-equation residuals |
| `src/GSISKineticBoundaryConditions/` | Distribution, moment, wall-scattering and periodic boundary implementations |

## Coupling Sequence

Each outer GSIS iteration advances the distribution, extracts kinetic
moments, updates kinetic boundary data and constructs higher-order terms
(HoTs). The macro inner loop freezes the HoTs but recomputes the constitutive
stress and heat flux from the evolving macro fields. Macro feedback then
updates the distribution, and the outer residual is evaluated.

Do not move moment extraction across the HoT construction or reuse a wall
increment from an earlier kinetic state. Physical-time history is allocated
before the coupling loop; macro correctors must not advance physical time.
The steady driver instead relies on the selected steady time-discretization
scheme and the macro iteration response.

## Distribution and Collision Contracts

DVM stores one mass-distribution field `f_<index>` per velocity. Its density
is the velocity-quadrature sum of the distribution; momentum and energy use
the same weights. LBE stores `lbe_g_<index>` and a fixed reference `M0`.
Its collision operator is the derivative of the full discrete collision
kernel at `M0`, excluding the quadratic perturbation term.

The direct projection kernel groups velocity pairs by total momentum and
projects scattered states onto energy-compatible pairs. The spectral kernel
computes gain and loss through Fourier convolution. Its optional five-moment
correction removes the discrete mass, momentum and energy production.
Keep Fourier ordering, padding and normalization consistent with `dvmFft.H`.

Collision sources are evaluated explicitly. DVM's optional positivity repair
and the conservative macro feedback use a separate active-set moment
projection. These operations must not be conflated with the collision
quadrature itself. The finite velocity domain can make prescribed moments
unrealizable; the projection fails explicitly in that situation.

The LBE reference state is persistent. Any change to the reference or velocity
grid also requires rebuilding its equilibrium responses and collision caches.
Saved DVM distributions and LBE perturbations are distinct restart formats.

## Density Equations and Boundaries

Macro state increments are based on mass, momentum and total energy.
Pressure is recovered from `p = rho*R*T`. The stress convention is
`sigmaNSF = -2*mu*dev(symm(grad(U)))`, with heat flux `qNSF = -kappa*grad(T)`.
Preserve these signs in both the macro equations and the residual calculation.

At kinetic boundaries, the molecular mass, momentum and energy fluxes replace
the corresponding macro boundary fluxes. The convective-flux helper removes
the stress and heat contributions that the macro equations already add
separately; omitting that subtraction double-counts diffusive transport.

The DVM boundary cache is shared by all velocity fields on a mesh. After a
distribution update, synchronize or update the cache before evaluating wall
fluxes. Periodic velocity maps and diffuse/specular/CLL scattering rely on
the same velocity ordering as the distribution fields.

## Build Ownership

The boundary library is built before the solver. Each target has its own
`Make/files` and `Make/options`. `etc/environment` assigns a package-local
binary/library prefix and locates FFTW; no sibling source tree is needed.
The English comments beside the numerical kernels describe the invariants
that must be preserved when modifying the current implementation.
