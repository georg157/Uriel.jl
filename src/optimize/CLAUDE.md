# CLAUDE.md — src/optimize/

↑ [src/CLAUDE.md](../CLAUDE.md) · human docs: [README.md](README.md)

The problem, the objective and the search. Read this before changing anything that decides which design is
tried next. Most obvious variants have already been measured; see "What did not work" in README.md.

## Context
- Entry file: `Optimize.jl`. Uses every layer above. Used by `bounds/`.
- Call chain: `optimize_binary` → `_stage` → `maximize_on_target` (the search) → `ResonanceObjective` (value, detuning and both gradients).
- `δ = Re ω̂₀ − ω` is the detuning, `Γ = −Im ω̂₀` the half-width. "On target" means |δ| ≤ Γ.
- `maxeval` counts pole solves over all stages. Compare methods at equal counts.
- Outcomes are chaotic: a change at round-off can end in another cavity. One seed proves nothing.

## Rules
- `optimize_binary` compares passes by the objective. The exact resonance on the whole grid costs
  two full factorizations, so `_report` runs once, at the end.
- `ResonanceObjective` is a pure function of `p` (invariant 4): its only state is the reused
  factorization and the history, none of which changes the result.
- A non-finite or non-positive LDOS raises `PrecisionLimitError`. Don't clamp or hide it.
- No schedules: stages end on conditions (the binary version survives, the leave rule
  `_leave_rule`, convergence, the budget), never on counts. Don't add
  knobs for stage counts or β steps. `optimize_binary` needs a filtered design:
  unfiltered pixels have no gradient under the β = ∞ map (it throws).
- The penalty weight must stay strictly above the multiplier (`ν ≥ 2|μ|`). At `ν = |μ|` detuning costs nothing, and runs stalled 67 half-widths
  off target.
- Held pixels keep their push against the bound (`_lbfgs_direction`): with a zero step there, the frequency correction pulls them off it and the
  search stops short of the optimum. `_multiplier` and `_onto_target` find one unknown by bisection; a fixed point iteration cycled.
- `_evaluate` maps `PrecisionLimitError` to −∞ so the search backs off.
- Measured negative (don't redo without a new idea): see "What did not work" in README.md.
  Earlier measurements of the CCSA/augmented-Lagrangian pipeline are at commit `946f48a`.
- One start only. Running several and keeping the best is not an improvement of the algorithm.
- A new constant is a cost. Prefer a rule that follows from the design (as the stage-leaving rule does)
  over a number that was tuned.

## Tests that guard this
`test/test_optimize.jl` (outcomes with a margin), `test/test_gradients.jl` (objective, multiplier, steps onto the target,
leave rule). `proofs/README.md` states what must stay true: runs end, and no design becomes the best twice.

## Common changes
- **Changing the search:** read "What did not work" in README.md first. Then compare with the current code
  on at least 12 seeds per case (source centered and off-center, 2D and 3D), at equal pole solves and at
  several filter radii. Report the geometric mean ratio, its error and the number of wins, and record a
  negative result in README.md too.
- **Changing the stage loop or the search:** check that the theorems in `proofs/` still hold.
