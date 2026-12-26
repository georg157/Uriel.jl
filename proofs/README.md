# `proofs/`: properties of the optimizer and the matrices

↑ [Repository root](../README.md)

This directory states what `optimize_binary` (and `optimize_gray`, `maximize_on_target` inside it)
provably does. Each claim is written in plain mathematics below, and its mathematical core is checked by the Lean 4
proof in [Guarantees.lean](Guarantees.lean). Lean checks a model of the algorithm, not the Julia code: that the code
matches the model is argued here in words. The proof uses core Lean only, so it checks in under a second:

    lean proofs/Guarantees.lean          # Lean version: see lean-toolchain
    lean proofs/Symmetry.lean            # Theorem 5, at the end

Summary:

| Claim | Status |
|---|---|
| 1. Every run terminates, with at most B stages for a budget of B ≥ 1 pole solves | stage count proven (Lean); inner loops argued below |
| 2. No design becomes the best design twice, within one run of `maximize_on_target` or among the binary designs of `optimize_binary` | proven (Lean) |
| 3. The best design can make only finitely many large gains, if the objective is bounded above | proven (Lean) |
| 3′. Iterates approach a stationary point of the constrained problem | standard theory, cited, under assumptions |
| 4. The global maximum is reached | **not claimed** (see below) |
| 5. The matrices can be made symmetric with a PML in any coordinates, in 1D, 2D and 3D | matrix part proven (Lean); derivation below |

## Setting

The design is `p ∈ [0,1]ⁿ`. A *stage* is one run of `maximize_on_target`: it maximizes `f(p) = log L(p)`, the log-LDOS at the resonance
(`ResonanceObjective`), subject to `δ(p) = Re ω̂₀ − ω = 0`. `optimize_binary` repeats passes of a gray stage (tanh projection), sharper
stages where the binary version does not survive, and a binary stage (exact step projection). Both functions keep the best design under
the score `(on target, f)`. Here "on target" means `|δ| ≤ Γ`, with `Γ = −Im ω̂₀`. The score is ordered
lexicographically: any design on target beats any design off target. The budget `B` (`maxeval`) counts pole
solves, each one factorization.

## Theorem 1 (termination)

*Every run of `optimize_binary` with budget `B ≥ 1` ends, after at most `B` stages.*

**Proof.** Each stage costs at least one pole solve: it begins at its starting point with a
fresh objective. A stage starts only while fewer than `B` pole solves have been used. So the
quantity `B − used` is a natural number that strictly decreases with every stage, and there can
be at most `B` stages. The same holds for the binary versions tried between stages. Inside a stage every loop is bounded:
- Newton's method on `δ` and the backtracking solve a new design in every round, and stop at the budget;
- each step of the search either solves at least one design or fails, and two failures in a row end the run.

Lean: `stages_le` (the definition of `stages` is accepted only because it terminates). It covers the count of stages; the
bounds on the inner loops are read off the code. ∎

## Theorem 2 (no revisits)

*(a) Within one run of `maximize_on_target`, the successive best designs have strictly increasing scores. (b) So do the successive best
binary designs of `optimize_binary`. Hence no design becomes the best twice.*

**Proof.** Both parts follow from one lemma: if `s₀, …, s_N` satisfies `sₖ ≺ sₖ₊₁` for a strict
order `≺` (transitive and irreflexive), then `sᵢ ≺ sⱼ` for all `i < j`. By induction on `j`,
irreflexivity then gives `sᵢ ≠ sⱼ`. If two designs `dᵢ = dⱼ` had `i < j`, their scores would be
equal, which is impossible. In both parts a design replaces the best only when its score is strictly higher, and the lexicographic order on
`(on target, f)` is a strict order (Lean: `lexLt_trans`, `lexLt_irrefl`).

Lean: `chain`, `no_revisit`, `best_designs_distinct`. ∎

*What this does and does not exclude.* An accepted step strictly lowers the penalty `−f + ν|δ|`, but its weight `ν` changes from step to step with
the multiplier. As long as `ν` stays the same, no accepted design repeats, by the same lemma. When `ν` changes, the penalty of
earlier designs changes too, and a return to one of them is possible: it would cost pole solves, but not the best design, which is kept
separately. The resonance that the source excites most can also change during a run. The best design can move to a better mode and
never back to an earlier design.

## Theorem 3 (finitely many large gains)

*Let `f₀ < f₁ < …` be the objective of the successive best designs on target in one run. If `f` is bounded above by `U`, then for every `ε > 0` at most
`(U − f₀)/ε` of them improve `f` by `ε` or more, however long the run.*

**Proof.** The gains `dₖ = fₖ₊₁ − fₖ ≥ 0` telescope: `fₙ = f₀ + d₀ + … + dₙ₋₁`, and `fₙ ≤ U`, so the sum of
all gains is at most `U − f₀`. Each gain of at least `ε` adds at least `ε` to this sum.
∎

**The bound `U` is an assumption.** In double precision one always exists, because a non-finite LDOS is rejected, so
`f < 710`, the logarithm of the largest number. That is far too large to be useful. `ldos_bound` gives a physical bound, but for
`ScalarHelmholtz` only and at one fixed frequency. `f` is the LDOS at the resonance, so the bound applies to `f` where the resonance is exactly on
target. For a lossless material at a single frequency there is no finite physical bound.

Lean: `telescope`, `finitely_many_large_steps`. They are stated for any ordered additive group, which includes ℝ.
Round-off in the computed gains is not modelled.

## 3′. Convergence to a stationary point (cited, not formalized)

Theorem 3 controls the gains and says nothing about the slope. A design is stationary when no step within the box improves `f` along `δ = 0`. That
sequential quadratic programming with an exact penalty approaches such points is standard (Nocedal & Wright, *Numerical
Optimization*, chapter 18). `maximize_on_target` supplies the ingredients:
- a step that improves `f` along the linearized constraint and meets that constraint;
- a penalty weight at least twice the multiplier, so that detuning never pays, and backtracking until the penalty falls enough;
- a second-order correction, so that a curved constraint does not shorten good steps;
- curvature pairs kept only when `sᵀy > 0`, and a memory reset after a failed step.

The assumptions are stronger than the code can promise everywhere:
- `f` and `δ` must be smooth, which fails where the dominant pole switches;
- the curvature pairs must stay well conditioned;
- the penalty weight must settle.

So 3′ is the expected behavior on smooth stretches, not a theorem about every run.

## Not claimed: the global maximum

Maximizing over binary designs is NP-hard in general, so no efficient algorithm can guarantee
the global maximum. The accepted practice is a local optimizer plus a certificate of distance
from optimality. For `ScalarHelmholtz`, `ldos_bound` returns `U ≥ max L` at the target frequency over all structures, so a design with LDOS `L`
is provably within a factor `U/L` of the global maximum (measurements: [`src/bounds/`](../src/bounds/README.md),
"Tightness"). An exact global optimum would need branch and bound on these bounds, at exponential
worst-case cost.

## Theorem 5 (symmetric matrices in any coordinates)

*Take the Helmholtz or Maxwell equations with reciprocal materials (`ε = εᵀ`, `μ = μᵀ`) and a PML, in 1D, 2D or 3D, in any smooth
coordinates `q` with `det F ≠ 0` inside the domain. They have a discretization with a complex symmetric matrix. For the Helmholtz
equation a diagonal rescaling keeps the mass matrix `diag(ε)`, the resonances and the LDOS.*

This extends Appendix B of [Optics Express 34(5), 7629](https://doi.org/10.1364/OE.585517), which treats Cartesian coordinates.

**Proof, from the equation to the matrix (in words).** A PML is a complex change of coordinates, so it and the polar, spherical or other
coordinates are one map `q ↦ x̃(q)`. Let `F = ∂x̃/∂q`, `V = det F` and `g = FᵀF`, with the plain transpose. By the chain rule

    ∇̃²u = V⁻¹ Σₐᵦ ∂ₐ ( V (g⁻¹)ₐᵦ ∂ᵦ u ).

Multiply by `V v` and integrate by parts. This gives `∫ Σₐᵦ ∂ₐv V(g⁻¹)ₐᵦ ∂ᵦu dq`, in which `u` and `v` can trade places because `g⁻¹` is
symmetric. The boundary terms vanish: the field is zero at a wall, a periodic axis has no ends, and at `r = 0` or at the poles of a
sphere the face has no area (`V g⁻¹ = 0` there). Differences on the links between nodes, a matrix `D`, turn the integral into `Dᵀ W D`. `W`
holds the values of `V g⁻¹`. In orthogonal coordinates it is diagonal, with entries `V/sₐ²` where `sₐ` is the length of a unit step along
axis `a`. Otherwise it couples the axes, and is symmetric if `D` takes all differences around one point together. For Maxwell's equations
`D` is the curl, and with `J = F⁻¹` the materials become `J ε Jᵀ / det J` and `J μ Jᵀ / det J`, symmetric again.

**Proof, for the matrices (Lean).** The discretized `−∇̃²` is `A = V⁻¹ Dᵀ W D`, not symmetric because of `V⁻¹`.
- `Dᵀ W D` is symmetric whenever `W` is (`form_symmetric`). Multiplying the equation by `V` is therefore enough; `ε` becomes `V ε`. In
  Cartesian coordinates this is the paper's UPML operator (`cartesian_weight`).
- With `S = diag(√V)`, `S A S⁻¹ = S⁻¹ Dᵀ W D S⁻¹` is symmetric too (`rescale_symmetric`), and `S diag(ε) S⁻¹ = diag(ε)`
  (`rescale_diagonal`). In Cartesian coordinates this is the paper's symmetrized operator (`cartesian_rescaled`).
- `(A − ω² diag ε) e = b` holds exactly when the rescaled matrix takes `S e` to `S b` (`same_solutions`), and `∫ b e dV` does not change
  (`same_ldos`). Resonances and LDOS are the same; a mode is stored as `√V e`.
- `laplacian` computes exactly this matrix, as `GᵀG` (`code_matrix`, `gram_symmetric`).
- The transformed material `J a Jᵀ / det J` is symmetric for every Jacobian `J` (`transformed_material_symmetric`). ∎

**What it does not say.**
- Symmetric means `K = Kᵀ`, without conjugation. With a PML the matrix is not Hermitian.
- A Bloch-periodic cell has `K(k)ᵀ = K(−k)` (`form_transpose`), so it is symmetric only when `k` and `−k` are the same. Magneto-optic
  materials have `ε ≠ εᵀ` and are excluded.
- For Maxwell's equations in coordinates that are not orthogonal the mass matrix is symmetric but not diagonal.
- How fast the discretization converges and how little the PML reflects are not part of the theorem. The tests measure them.
- The package has Cartesian, polar, radial and cylindrical grids, and `Grid(map, L)` for other orthogonal coordinates.
