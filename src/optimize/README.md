# `optimize/`: the objective and the optimizers

↑ [`src/`](../README.md)

This layer defines the quantity to maximize and the search.

## The problem

At Q = 10⁵ a detuning of 0.0005 % halves the LDOS, and nearly every change of the design shifts the resonance by
more than that. As a function of the design, the LDOS at the target frequency ω is a narrow ridge, and gradient ascent is
limited to steps as short as the ridge is wide. The method of the [paper](https://doi.org/10.1364/OE.585517) avoids this:

- **Objective**: the LDOS at the resonance frequency Re ω₀, wherever the resonance is.
- **Constraint**: the resonance is at the target, Re ω₀ = ω.

The package solves this problem without an eigensolve, because the resonance can be read off the factorization that the LDOS needs anyway.
Every step improves the LDOS and corrects the frequency at once.

## Example

```julia
using Uriel

ω = 2π
grid = Grid(5.0; resolution = 30)                    # 1D: a layered stack
design = DesignRegion(grid, box_mask(grid, 5.0); ε_max = 12)
problem = CavityProblem(grid, design, point_source(grid, center(grid)), ω)
result = optimize_gray(problem, fill(0.5, length(design)); maxeval = 100)
result.value, result.Q, result.return_code
```

`optimize_binary` is called the same way and needs a filtered design. Both return a `CavityResult`: the
design `p`, the material `ε`, the LDOS enhancement `value`, `Q`, the `resonance` with its field, and the
`history` of every design evaluated.

## Limitations

- **Local optima.** Different starts give different cavities. [`proofs/`](../../proofs/README.md) states what is
  guaranteed, and [`bounds/`](../bounds/README.md) computes an upper bound.
- **Direct solves.** Every design needs at least one sparse factorization. That makes sharp resonances tractable, but
  its memory limits the size of 3D problems.

## Files

| file | contents |
|---|---|
| [`Optimize.jl`](Optimize.jl) | the module, its imports and exports |
| [`problem.jl`](problem.jl) | `CavityProblem`: wave equation, design region, source and target frequency |
| [`objective.jl`](objective.jl) | `ResonanceObjective`: the LDOS at the resonance and the detuning, with both gradients |
| [`search.jl`](search.jl) | `maximize_on_target`: the search |
| [`gray.jl`](gray.jl) | `optimize_gray`: one run of the search |
| [`binary.jl`](binary.jl) | `optimize_binary`: gray, then exactly binary |
| [`result.jl`](result.jl) | `CavityResult` |

## Method and measurements

References and assumptions are in the [Algorithms](../../docs/src/algorithms.md) page of the manual.

**Objective** ([`ResonanceObjective`](objective.jl)). Three solves with one factorization of A(ω)
give v = A⁻¹b, y = A⁻¹Mv, w = A⁻¹My, and from them the Padé estimate of the resonance the
source excites, ω̂₀² = ω² + vᵀMv / vᵀMy, with an exact holomorphic gradient. The objective is
log LDOS at Re ω̂₀, and its gradient includes the motion of ω̂₀.

Before any mode dominates, the one-pole fit can land anywhere. The [condensed](../solve/README.md#condensation) system holds up to Γₜ/8 from ω, with
Γₜ = 1/(nD) the transit half-width (D the design region's extent, n = √Re ε_max). Farther away the LDOS is computed on the whole grid, which
costs more and gives the same number.

For `Maxwell3D` the estimate uses ω²(G − d) in place of G = bᵀA⁻¹b, which keeps the dipole's near field out ([`near_field`](../solve/ldos.jl)). Without it the
optimizer stalls on fine grids. A cylindrical cavity (ε = 12, 600 solves, LDOS checked at resolution 200):

| dipole | made at resolution | without, starts 1–3 | with, starts 1–3 |
|---|---:|---|---|
| along the axis | 60 | 29, 96, 98 | 4900, 6800, 950 |
| across the axis | 60 | 34, 45, 49 | 10 000, 700, 2200 |
| along the axis | 80 | 60, 135, 368 | 1500, 7200, 2900 |

On a full 3D grid (1 λ cube, ε = 6, 200 solves, starts 1–4, LDOS on the same grid) it went from 3–10 to 200–360 at resolution 16. At 12, where the near
field is weaker, there was no clear gain: better on 4 of 6 starts, much worse on 2. These numbers are from version 0.5.1.

**Search** ([`maximize_on_target`](search.jl)). Sequential quadratic programming (Nocedal & Wright, *Numerical Optimization*, ch. 18):

1. the L-BFGS step for the slope along the constraint, ∇f − μ∇δ, with δ = Re ω̂₀ − ω and μ the multiplier;
2. the end of the step moved to the nearest point of the box where the linear model of δ is zero;
3. halved until Powell's penalty −f + ν|δ|, ν ≥ 2|μ|, falls enough. If the full step fails, its frequency is corrected once more first.

**Binary designs** ([`optimize_binary`](binary.jl)). Gray for half the budget, then exactly binary (β = ∞, subpixel-smoothed) for the rest.
In between, the binary version of the gray design is moved onto the target. If it keeps less than half the LDOS, what a detuning
of one half-width costs, β doubles, a short stage adapts the design, and the binary version is tried again.

**Compared with version 0.5.1**, which maximized an averaged LDOS, returned to the target after every step and cycled between gray and binary. LDOS
ratio (new / old, geometric mean, 95 % interval), equal random starts and equal pole solves:

| problem | 300 solves | 1000 solves |
|:---|---:|---:|
| 1D, 3 λ, ε = 6 | 0.55 (0.30–0.91) | 0.62 (0.34–1.02) |
| 2D E_z, 1.6 λ, ε = 9 | 0.41 (0.04–1.63) | 1.23 (0.87–1.75) |
| 2D H_z, 1.6 λ, ε = 9 | 1.73 (1.24–2.43) | 1.45 (0.99–2.14) |
| 2D E_z, source off center | 0.91 (0.63–1.27) | 0.92 (0.69–1.19) |
| 3D Maxwell, cylindrical grid, ε = 9 | 1.86 (1.33–2.64) | 2.31 (1.54–3.60) |
| 3D Maxwell, full grid, 0.8 λ, ε = 12 | 0.95 (0.43–2.10) | 0.74 (0.29–1.93) |

16 starts each, 12 for the full 3D grid. Filter radius 0.06 λ in 1D, 0.12 λ in 2D and on the cylindrical grid, 0.15 λ in full 3D. In 1D some starts end
at a tenth of the usual LDOS. One E_z start of 16 ended off target at 300 solves, which counts as LDOS 0.001 and pulls that mean down. An earlier
set of 12 starts gave 0.58 (0.31–1.15) on the full 3D grid at 1000 solves, with the LDOS evaluated at most Γₜ/8 from ω.

Time per solve, one thread, against version 0.5.1: 0.86× for H_z and 0.56× for E_z (resolution 20), 0.70× and 0.84× on the full 3D grid (resolution 12 and 16).

**Precision floor of lossless designs.** Without loss the optimizer drives Q to about
10¹⁴–10¹⁵, where Im ω₀ ≈ Re ω₀/2Q is below the round-off of the eigenvalue. Q and the LDOS at
Re ω₀ are then noise, and the LDOS can turn negative (the published code crashed in `log` here).
`ResonanceObjective` raises `PrecisionLimitError` on a non-positive LDOS; `optimize_gray` stops
once no step improves the design any more (code `:STALLED`). The remedy is material loss
(complex `ε_max`).

**Spread between starts.** The result depends on the random start. On the full 3D grid with 1000 solves, 12 starts gave 2 200 to 48 000.

## What did not work

Factors are LDOS ratios to the method above, unless stated otherwise.

**Around the current method**

- Ending the gray and binary stages when progress slows, and cycling between them until the budget ends: 0.83× at 300 solves and 0.87× at 1000
  over the six problems of the table. On the full 3D grid it changes 0.58 to 0.65 of the old LDOS, within the noise.
- Penalty weight ν equal to the multiplier: runs stall far off target.
- Evaluating the LDOS at most Γₜ/8 from ω instead of on the whole grid: the same within the noise (0.95×, 0.79–1.18, at 1000 solves), and it is not the LDOS
  at the resonance.
- Accepting a step when the LDOS at ω itself goes up, instead of by the penalty: 0.83× at 1000 solves. The penalty accepts steps that lower that
  LDOS (a quarter of them), and the freedom helps.
- β from the designs: 1/β = length of the last step / distance from the start, never decreasing, with β = 1 at the start. 0.69× at 1000 solves. In
  12 runs β reached ∞ after 84–417 solves, before the topology is good.
- Averaging the LDOS over a frequency window as wide as the detuning, as version 0.5.1 did: 1.00× in that version.

**With earlier versions of the optimizer** (ratios to the version of the time)

- Ramping β by the largest step that keeps half the LDOS: 0.6–0.9×.
- Resolution continuation: +13–40 % in 2D, but the choice of levels is a schedule, and it is worse in 1D.
- Moving β halfway to binary, measured by how much the material changes, instead of doubling it: within the noise in 2D and 3D.
- L-BFGS memory of 30–300, or of every step of the run; other initial scalings; memory carried across stages.
- Newton–Krylov steps: +20 % per factorization, slower at equal time.
- One factorization for many designs, with the fields projected onto those of earlier designs: 3–7 times fewer
  factorizations, but the solves take most of the gain back. LU reuse with GMRES: 2× slower in 2D.
- Reading the LDOS off the one-pole model instead of solving for it: it runs away where no pole dominates.

**Discretization and solvers**

- Harmonic-mean face or edge averaging of ε. TE: the convergence drops from second to about 1.5 order on a dielectric disc.
  Maxwell: 20× worse on a sphere mode whose field is tangential. The right rule depends on the field direction:
  designs now use a tensor, see [`surface_average.jl`](../design/surface_average.jl).
- The mean of ε for every field direction in 3D, the rule before the tensor: worse than no smoothing on a sphere, see
  [benchmark/README.md](../../benchmark/README.md). With the wave-speed correction on top, Q gets worse still.
- Complex-shifted-Laplacian multigrid as a GMRES preconditioner on an optimized 2D cavity: no convergence in 1000
  iterations with 4 levels, and 880 iterations with 2 levels and the resonance deflated. Deflation is indispensable, and the
  coarse grids cannot represent the wavelength in ε = 6.
