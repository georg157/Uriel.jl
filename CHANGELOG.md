# Changelog

Versions follow [semantic versioning](https://semver.org): scripts that use the exported names of 1.0 keep working until 2.0. The designs that
an optimizer finds can change in any version.

## Unreleased

- **Faster in 2D**: whole runs take about half the time. Pardiso, on one thread, is now the default solver on x86-64 Linux and Windows.
- **Faster and larger in 3D**: whole runs take about a quarter less time, and applying a symmetry takes half the memory. In some 3D boxes every step solved
  the whole grid, with a warning about a sharp resonance; those we tested no longer do.
- Removed from `Uriel.Solve` and `Uriel.Grids`, never exported: `vacuum_ldos`, `averaged_ldos` and `nearest_index`.

## 1.0.0

The first release. It solves the problem of the [Optics Express paper](https://doi.org/10.1364/OE.585517): maximize the LDOS at the resonance, with the
resonance held at the target frequency.

- **Optimizers**: `optimize_gray`, and `optimize_binary` for designs of exactly two materials. The resonance comes from the factorization that the
  LDOS needs anyway, without an eigensolve. `optimize_binary` doubles the sharpness β of the projection each time progress slows, up to ∞. Start it at
  `TanhProjection(1)`.
- **Wave equations**: light in 1D, in 2D in both polarizations and in 3D, sound, and plane-stress elasticity in 2D.
- **Grids**: Cartesian, with coarser cells outside the design if wanted, polar, cylindrical, and in coordinates of your own.
- **Constraints**: filter radius, mirrors, rotations of any order, and fixed solid and void regions.
- **Bounds**: `ldos_bound` gives a value that no structure in the design region can exceed, for the scalar Helmholtz equation.
- **Python**: the same functions with NumPy arrays, in [`python/`](python/README.md).
- **Checks**: every gradient is tested against finite differences, a ring resonator against Meep, and some properties of the optimizer and the
  matrices are [proven in Lean](proofs/README.md).

Known limits: tested on Linux only. The solvers are direct, so memory limits 3D problems to a few wavelengths. Results depend on the random start.

## Before 1.0

- Versions 0.2.0 to 0.5.1 (December 2026) were development versions with other optimizers. Most scripts for them still run, but change `TanhProjection(8)` to
  `TanhProjection(1)` where they call `optimize_binary`, and `result.constraint` to `result.detuning`. The two methods are [compared](src/optimize/README.md#method-and-measurements)
  in detail: the new one gives about 1.4 times the LDOS over six problems, but about 0.8 times for E_z with a centered source.
- The code of the paper is at tag [`paper-v1`](https://github.com/georg157/Uriel.jl/tree/paper-v1), with bug fixes and tests, and as published at commit
  [`8a0b588`](https://github.com/georg157/Uriel.jl/tree/8a0b58817b0f53a0f281217ae9c898c3a75260c7). The package was then called
  TopologyOptimizationHelper.jl, and its functions had other names.
