# CLAUDE.md — benchmark/

↑ [root CLAUDE.md](../CLAUDE.md) · human docs: [README.md](README.md)

Measured results. Read this before running or quoting a timing.

## Context
- The paper code is at tag `paper-v1`. `per_evaluation.jl` reads its solver from there.
- `suite.jl` runs both optimizers on every problem;
  `meep_ring.py`, `meep_sphere.py` and `meep_disc.py` need Meep from conda-forge.

## Rules
- After performance work, re-run `per_evaluation.jl` and update the table in README.md.
- Report timings with the problem size, resolution, thread count and Julia version.
  Use medians of several runs.
- Compare optimizers at equal factorizations *and* report time; compare over several seeds.
- Run one timing at a time. Pardiso runs on one thread by default; `set_linear_solver!(:pardiso)`
  without `threads` takes every core, whatever `-t` says.
