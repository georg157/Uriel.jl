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

**Search** ([`maximize_on_target`](search.jl)). Newton's method first moves the resonance of the starting design onto the target. Then sequential
quadratic programming (Nocedal & Wright, *Numerical Optimization*, ch. 18):

1. the L-BFGS step for the slope along the constraint, ∇f − μ∇δ, with δ = Re ω̂₀ − ω and μ the multiplier;
2. the end of the step moved to the nearest point of the box where the linear model of δ is zero;
3. halved until Powell's penalty −f + ν|δ|, ν ≥ 2|μ|, falls enough. If the full step fails, its frequency is corrected once more first.

**Binary designs** ([`optimize_binary`](binary.jl)). The search runs at a rising projection sharpness β, from the one given in the design to ∞ (binary,
subpixel-smoothed). Each stage begins by moving the resonance back onto the target and ends when progress slows. Then β doubles. Above β = 1000 the next
step is β = ∞, and the binary design gets the rest of the budget, at least 10 solves.

**Compared with version 0.5.1**, which maximized an averaged LDOS, returned to the target after every step and cycled between gray and binary. LDOS
ratio (new / old, geometric mean, 95 % interval), equal random starts and equal pole solves:

| problem | 300 solves | 1000 solves | 3000 solves |
|:---|---:|---:|---:|
| 1D, 3 λ, ε = 6 | 0.86 (0.67–1.09) | 0.97 (0.77–1.22) | 0.80 (0.50–1.16) |
| 2D E_z, 1.6 λ, ε = 9 | 1.00 (0.54–1.95) | 0.72 (0.37–1.39) | 0.68 (0.44–1.02) |
| 2D H_z, 1.6 λ, ε = 9 | 2.39 (1.82–3.21) | 2.24 (1.40–3.65) | 2.77 (1.64–4.82) |
| 2D E_z, source off center | 0.94 (0.82–1.08) | 1.33 (1.06–1.71) | 0.93 (0.74–1.15) |
| 3D Maxwell, cylindrical grid, ε = 9 | 2.45 (1.50–4.09) | 2.75 (1.58–4.74) | 1.84 (0.96–3.60) |
| 3D Maxwell, full grid, 0.8 λ, ε = 12 | – | 2.11 (1.13–3.66) | 1.25 (0.88–1.73) |
| all | 1.37 (1.13–1.65) | 1.51 (1.23–1.84) | 1.22 (1.01–1.47) |

The last column uses starts that played no part in choosing the method. The other two use starts that did, so they flatter it: at 3000
solves such starts gave 1.58. All runs start at β = 1. 16 starts each, 12 for the full 3D grid; the starts at 3000 solves are not those at 300 and 1000. Filter radius 0.06 λ in 1D, 0.12 λ in 2D and on the
cylindrical grid, 0.15 λ in full 3D.
The E_z loss comes from starting at β = 1, not from the objective or the search. After that first stage the designs from different starts resemble
each other, and most runs end at the same mediocre cavity. Of 48 further starts, 9 passed an LDOS of 25 000, against 36 with version 0.5.1. Starting at
β = 2, 4 and 8 gave 15, 21 and 29. Over all six problems a start at β = 8 is worse: 0.98 instead of 1.58 at 3000 solves, on the starts used to choose the method. So the examples start at 1
(`TanhProjection(1)`), and for E_z with a centered source 8 is worth a try.

Time per solve, one thread, against version 0.5.1: 0.86× for H_z and 0.56× for E_z (resolution 20), 0.70× and 0.84× on the full 3D grid (resolution 12 and 16).

**Precision floor of lossless designs.** Without loss the optimizer drives Q to about
10¹⁴–10¹⁵, where Im ω₀ ≈ Re ω₀/2Q is below the round-off of the eigenvalue. Q and the LDOS at
Re ω₀ are then noise, and the LDOS can turn negative (the published code crashed in `log` here).
`ResonanceObjective` raises `PrecisionLimitError` on a non-positive LDOS; `optimize_gray` stops
once no step improves the design any more (code `:STALLED`). The remedy is material loss
(complex `ε_max`).

**Spread between starts.** The result depends on the random start. On the full 3D grid with 1000 solves, 12 starts gave 2 200 to 48 000.

## What did not work

Factors are LDOS ratios. When a stage starts at a higher β too early, the topology freezes before it is good. When it comes too late, the gray design has a
high Q that depends on gray material and tolerates almost no sharpening (at Q = 50 000, β crept from 3.13 to 3.18 in 600 solves).

**Other ways to raise β** (ratios to version 0.5.1; the rule above gives 1.37, 1.51 and 1.58 at 300, 1000 and 3000 solves on the starts used to choose it)

- Half the budget at β = 8, then binary: 1.33, 1.21 and 1.07.
- Not leaving a stage before a resonance has formed: 1.32, 1.40 and 1.55. Where none can form at β = 1, as in a 1 λ square with ε = 6, a run of 100 solves
  spent 90 there. The other entries of this list have this rule too.
- Ending the binary stage too once progress slows, and starting the next pass at β = 8: 1.48 at 3000 solves. E_z gained nothing.
- Trying the sharper design first, and a smaller increase of β if it is off target or loses more than half its LDOS: 0.99, 1.55 and 1.52. Not better in long
  runs, much worse in short ones: a design that depends on gray material tolerates only tiny increases, and the budget ends before it is binary. On
  eight other starts it gave 0.97 at 1000 solves.
- As before, but to β = ∞ at once when the design survives it: 0.95 at 1000 solves on a third set of starts, against 1.20.
- As before, but leaving a stage as soon as the LDOS has doubled: 1.08 at 1000 solves.
- Design and β together in every step, with the effect of β predicted from the gradients of the last solve (error of second order), on the eight starts:
  sharpening costs at most what the last step gained, 0.48; changes the material by at most as much as the last step, 0.62; by at
  most a factor 2 in LDOS when progress slows, 0.23.
- Gray material that absorbs, Im ε ∝ 4ρ(1 − ρ) (Jensen & Sigmund, J. Opt. Soc. Am. B 22, 1191 (2005)), three strengths on the eight starts: 0.25–0.91.
- 1/β = length of the last step / distance from the start, never decreasing: 0.76 where half the budget at a fixed β gave 1.10.

**With half the budget at a fixed β** (ratios to that version)

- Ending the gray and binary stages when progress slows, and cycling between them until the budget ends: 0.83× at 300 solves and 0.87× at 1000.
- Starting to maximize before the resonance is on target: on a polar grid the search built a sharp resonance 4 % off target, which moving it back
  destroyed (LDOS 0.2 instead of 170 000).
- Penalty weight ν equal to the multiplier: runs stall far off target.
- Evaluating the LDOS at most Γₜ/8 from ω instead of on the whole grid: the same within the noise (0.95×, 0.79–1.18, at 1000 solves), and it is not the LDOS
  at the resonance.
- Accepting a step when the LDOS at ω itself goes up, instead of by the penalty: 0.83× at 1000 solves. The penalty accepts steps that lower that
  LDOS (a quarter of them), and the freedom helps.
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
