# ADI Thermal-Entrance Solver

A finite-difference solver for the 2D advection–diffusion (energy) equation in laminar channel flow, written in Julia. It simulates the **thermal entrance problem**: a fluid with a fully developed parabolic velocity profile enters a heated channel, and the temperature field develops downstream toward its fully developed state.

Originally built as the final project for a Cornell graduate numerical-methods course (Fall 2022), then extended well beyond the assignment scope. The full write-up, with derivations, verification studies, and results, is in [`FinalProjectReport.pdf`](FinalProjectReport.pdf).

## Problem

- **Physics:** incompressible laminar channel flow (Re = 25, Pr = 0.7, Ec = 0.1) with convective transport, conduction, and a viscous-dissipation source term.
- **Domain:** 5 × 1 channel; Dirichlet temperature on both walls, prescribed inlet temperature, zero-gradient outflow. Boundary conditions are enforced with ghost cells.

## Numerical method

- **Spatial discretization:** second-order central differences for convective and diffusive fluxes on a structured mesh.
- **Time integration:** implicit (backward) Euler — unconditionally stable, no CFL restriction.
- **Linear solver:** Alternating Direction Implicit (ADI) operator splitting. Each time step reduces the 2D implicit system to two sequences of 1D tridiagonal systems (one sweep per direction), solved with the Thomas algorithm via Julia's `Tridiagonal` type — O(n) per solve instead of O(n³) for a dense factorization.

## Verification

Discrete operators are checked against closed-form exact solutions, with measured L2-error orders of accuracy under mesh refinement (20×20 → 160×160, up to 25,600 nodes):

| Quantity | Measured order of accuracy |
|---|---|
| Flux integral | 1.871 → 1.968 → 1.992 |
| Source term | 1.949 → 1.985 → 1.996 |
| Time-integrated steady state | 1.80 → 1.91 → 1.96 |

All approach the theoretical second-order limit, and spatial accuracy is preserved through the implicit time integration. The simulated thermal entrance length is also compared against the standard engineering correlation in the report.

## Running

Requires Julia with `Plots`, `LaTeXStrings`, `Tables`, `DataFrames`, `LinearAlgebra`, and `Weave` (for report generation).

```
julia FinalProjectReport.jl
```

regenerates the full PDF report, running every study along the way. Alternatively, open `EnergyEquationJLB.jl` and uncomment the entry points at the bottom of the file to run individual parts.

## Files

- `EnergyEquationJLB.jl` — the solver: mesh and ghost-cell structs, flux/source subroutines, ADI time advance, error norms, plotting, and the study entry points (~1,400 lines).
- `FinalProjectReport.jmd` — Weave source for the report.
- `FinalProjectReport.jl` — one-line report generator.
- `FinalProjectReport.pdf` — pre-built report.
