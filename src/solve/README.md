# `solve/`: LDOS, resonances and gradients of one structure

↑ [`src/`](../README.md)

For a given material `ε`, this layer computes the LDOS, the resonance and its Q, and their derivatives with
respect to `ε`. The search over designs is in [`optimize/`](../optimize/README.md).

## Definitions

- **LDOS.** `Im(b†v)`, where `A(ω) v = b`, `A = K − ω²M` and `b` is the source. It is proportional to the power the
  source delivers. Dividing by its value in vacuum gives the enhancement.
- **Resonance.** `K u = ω₀² M u` with complex ω₀, and `Q = Re ω₀ / (−2 Im ω₀)`.
- **Cost.** A solve is one sparse factorization, which dominates, and one back-substitution. All costs in this
  package are counted in factorizations.
- **Adjoint.** `A` equals its transpose, so for a real source the field `v` is its own adjoint and gives the
  gradient with respect to every node without another solve.

## Example

```julia
using Uriel

ω = 2π
grid = Grid((3.0, 3.0); resolution = 20)
wave = ScalarHelmholtz(grid; ω_pml = ω)
source = point_source(grid, center(grid))
ε = 1 .+ 5 .* vec(ball_mask(grid, 0.6))               # a disc of ε = 6
ldos(wave, ε, ω, source) / ldos(wave, one.(ε), ω, source)        # relative to vacuum
mode = resonance(wave, ε, ω)                          # the resonance nearest ω
mode.ω, quality_factor(mode)
```

For one large 3D run, `set_linear_solver!(:pardiso)` factorizes on every core ([below](#pardiso)).

## Files

| file | contents |
|---|---|
| [`Solve.jl`](Solve.jl) | the module, its imports and exports |
| [`ldos.jl`](ldos.jl) | `ldos` and its gradient, also at a complex frequency, which averages over a bandwidth |
| [`pole.jl`](pole.jl) | the resonance that the source excites near ω, from three solves and no eigensolve |
| [`resonance.jl`](resonance.jl) | `resonance`: the exact mode nearest a frequency; `quality_factor` |
| [`linear_solver.jl`](linear_solver.jl) | `set_linear_solver!`: UMFPACK, or [Pardiso](#pardiso) |
| [`pardiso.jl`](pardiso.jl) | the Pardiso solver |
| [`material.jl`](material.jl) | `material`: a design in the form its wave equation solves with |
| [`symmetry_reduced.jl`](symmetry_reduced.jl) | restriction to symmetric fields |
| [`condense.jl`](condense.jl) | elimination of the unknowns that the design does not touch |
| [`restricted.jl`](restricted.jl) | a problem on part of its unknowns, used by `condense.jl` |

## Pardiso

MKL Pardiso is a complex-symmetric LDLᵀ for x86-64 Linux and Windows. It is installed with the package and is the default there,
on one thread. Elsewhere it is UMFPACK, which comes with Julia. To change it:

```julia
using Uriel
set_linear_solver!(:pardiso; threads = 4)    # or set_linear_solver!(:umfpack)
```

Measured on one thread, whole runs of 300 solves in 2D: 14 s against 27 s with UMFPACK for E_z at resolution 30, 25 s against 44 s
for H_z, 19 s against 35 s for a 4λ × 4λ region at resolution 40. Four threads make one factorization at most 1.7× faster, so on
four cores four runs at once get more done than one run on four threads.

## Symmetry reduction

When the design region, the background and the source are symmetric (mirrors, rotations),
`CavityProblem` solves on the symmetric fields only: `PᵀKP − ω² diag(Pᵀε)`, with `P` the
orbit-copy matrix (signed for vector fields; for TE, acoustics and elasticity, K(ε) is
reduced the same way). This is exact for the LDOS of the source and for every mode the source can
excite. The reduced problem is again complex symmetric, so the solvers
apply unchanged. Measured on the 2D emitter (C2v, 75 × 75 nodes): 5625 → 1444 unknowns, an evaluation
takes 11 ms instead of 40 ms, and a 300-evaluation run 3.1 s instead of 14 s. It also removes
the modes of the other symmetry classes. On the full grid, the eigenvalue nearest ω is
sometimes such a mode: the source cannot excite it, and its LDOS gradient is exactly zero.

A point source between nodes is shared among its neighboring nodes (multilinear weights), so
a centered source stays symmetric on any grid. In 3D, three mirrors solve on 1/8 of the grid
(res 20 cube: 140 608 → 17 576 unknowns). `CavityProblem` reports when it falls back to the
full grid.

## Condensation

Only the design changes between evaluations. [`condense(problem)`](condense.jl) eliminates
every other unknown (air, PML) once: with λ = ω², `A(λ)x = b` becomes
`(A_II(λ) − Σ(λ))x = b` on the unknowns the design touches, where
`Σ(λ) = A_IE A_EE(λ)⁻¹ A_EI` does not depend on the design. It is sampled at 10 to 20 frequencies and interpolated by a rational
function, whose poles stand for the resonances of the empty space around the design. The optimizers do the set-up themselves; call
`condense(problem)` to share it between runs. The reported LDOS, resonance and Q come from the
full problem. An exterior with a sharp resonance of its own near ω is not eliminated, and a
warning says so.

**One factorization per evaluation.** The factorization at ω gives the three fields behind the pole. The
field v at the resonance frequency Re ω̂₀, which the LDOS needs, is sought in their span. The correction
d = F⁻¹(b − A(Re ω̂₀)v) estimates the remaining error and is added to the span until ‖d‖ ≤ √eps ‖v‖
(one or two solves). The LDOS error is second order in the field error, because A = Aᵀ and the projection
is Galerkin, so it is then at round-off. If the measured convergence rate shows that 8 directions
would not suffice (Re ω̂₀ far from ω), A(Re ω̂₀) is factorized instead. The choice
changes the cost of an evaluation and not its result.

**Measured** time per evaluation (3D: cube, three mirrors, Pardiso on 4 threads; 2D: two mirrors,
UMFPACK). LDOS and gradient agree with the full problem to 1e-7 or better:

| | unknowns | set-up | random design | finished design |
|---|---|---|---|---|
| 2D, res 40 | 6 400 → 1 600 | 0.3 s | 40 → 11 ms | |
| 3D, res 10 | 10 350 → 1 078 | 6 s | 0.15 → 0.019 s | |
| 3D, res 14 | 28 224 → 3 100 | 6–10 s | 0.74 → 0.15 s | 0.43 → 0.09 s |
| 3D, res 20 | 81 900 → 8 428 | 35 s | 3.5 → 0.81 s | 2.7 → 0.47 s |

The resonance of a random design lies far from ω and needs the second factorization; that of a finished one does not. The times are from
version 0.5.1, which evaluated the LDOS at a complex frequency.
