# Uriel.jl

[![CI](https://github.com/georg157/Uriel.jl/actions/workflows/CI.yml/badge.svg)](https://github.com/georg157/Uriel.jl/actions/workflows/CI.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25567913.svg)](https://doi.org/10.5281/zenodo.25567913)

**Uriel.jl** is a free and open-source Julia package for density-based topology
optimization of resonant cavities. It maximizes the local density of states (LDOS) at a point, at a
prescribed frequency, over the material distribution in a design region, for Maxwell's equations and
for scalar, acoustic and elastic waves in the frequency domain.

<p align="center"><img src="docs/src/assets/cavity.png" width="420" alt="An optimized 2D cavity: outline of the structure in white, field in color, source in red"></p>

**Coming from the *Optics Express* paper?** Uriel.jl was formerly TopologyOptimizationHelper.jl. The paper's code is in release
[`paper-v1`](https://github.com/georg157/Uriel.jl/tree/paper-v1).

## Features

- **Wave equations**: light in 1D, in 2D (either polarization) and in 3D (full-vector Maxwell on a Yee grid),
  pressure acoustics, and plane-stress elasticity in 2D, all with perfectly matched layers.
- **Objective and optimizer**: the LDOS at the resonance, with the resonance constrained to the target
  frequency, as in the paper. The resonance comes from the factorization that the LDOS needs anyway, without an
  eigensolve, and every step improves the LDOS and corrects the frequency at once ([`src/optimize/`](src/optimize/README.md)).
- **Binary designs**: exactly two materials away from interfaces, through subpixel-smoothed projection. There is no
  projection schedule to choose ([`src/design/`](src/design/README.md)).
- **Constraints**: filter radius, mirror and rotation symmetry, fixed solid and void regions.
- **Reduced systems**: only the unknowns that the design touches are solved for, about a tenth of them in 3D
  ([`src/solve/`](src/solve/README.md)).
- **Upper bounds** on the LDOS of any structure in the design region, for the scalar Helmholtz equation
  ([`src/bounds/`](src/bounds/README.md)).
- **Validation**: every gradient is tested against finite differences. The frequency and Q of a ring resonator
  match [Meep](benchmark/README.md) to 0.01 % and 0.15 %.

The solvers are direct sparse factorizations. They are accurate for sharp resonances, but memory limits 3D
problems to about 140 000 reduced unknowns, a domain a few wavelengths wide. For larger 3D domains use a
time-domain code such as Meep.

## Installation

Julia 1.10 or newer:

```julia
using Pkg
Pkg.add(url = "https://github.com/georg157/Uriel.jl")
```

On x86-64 Linux and Windows this also installs MKL (about 540 MB) for the optional [Pardiso solver](src/solve/README.md#pardiso).

## Example

A 2D cavity (E_z polarization), from a random start to a binary design:

```julia
using Uriel

ω = 2π                                              # wavelength 1, speed of light 1
grid = Grid((3.0, 3.0); resolution = 15)            # 3 × 3 wavelengths, plus the PML
design = DesignRegion(
    grid,
    box_mask(grid, (2.0, 2.0));                     # the design region
    ε_min = 1,
    ε_max = 6 + 1e-4im,                             # a small material loss
    filter_radius = 0.1,                            # sets the length scale
    projection = TanhProjection(1.0),
    symmetry = (:mirror_x, :mirror_y),
)
source = point_source(grid, center(grid))
problem = CavityProblem(grid, design, source, ω)

start = 0.4 .+ 0.2 .* rand(length(design))
result = optimize_binary(problem, start; maxeval = 300)

result.value         # LDOS, relative to vacuum
result.Q             # quality factor
result.ε             # permittivity on the grid
```

`maxeval` is the budget in pole solves, each one matrix factorization. A design usually costs one or two, because the
Newton steps that keep the resonance on target count as well.
[`examples/`](examples/README.md) has 1D, 3D, full-vector Maxwell, acoustic and elastic cavities.

## Documentation

The manual is in [`docs/`](docs/README.md); `make docs` builds it.

- [Introduction](docs/src/introduction.md): equations, discretization, units and scope.
- [Algorithms](docs/src/algorithms.md): each method with its references, assumptions and failure modes.
- Tutorials: [a 2D cavity](docs/src/tutorials/cavity.md) and [common tasks](docs/src/tutorials/tasks.md).

## Performance

The current method against version 0.5.1, LDOS ratio at equal pole solves (geometric mean over 12 to 16 random starts, 3000 solves, the default, β from 1):
1.4× over six problems (95 % interval 1.2 to 1.7). It is 1.2× in 1D, 1.8× for H_z, 3.2× in 3D on a cylindrical grid, and unclear for E_z with the source off
center (1.2×) and on a full 3D grid (1.7×). For E_z with a centered source it is lower: 0.8× over 12 further cavities. The time per solve is 14 to 44 % lower in 2D and 16 to 30 % lower in full 3D. Intervals and setups are in
[`src/optimize/`](src/optimize/README.md#method-and-measurements), older measurements in [`benchmark/`](benchmark/README.md).

## Repository layout

```
.
├── CHANGELOG.md     what changed in each version
├── Makefile         all commands: tests, checks, examples, benchmarks, website
├── src/             the package, one folder per layer
│   ├── grid/        grid, masks, sources, symmetry
│   ├── waves/       discretized wave equations
│   ├── design/      design variables to material; ssp/ is the subpixel-smoothed projection
│   ├── solve/       LDOS, resonances, gradients, reduced systems
│   ├── optimize/    objective and optimizers
│   └── bounds/      upper bounds on the LDOS
├── docs/            the manual
├── examples/        one script per kind of cavity
├── test/            test suite
├── benchmark/       measured results, and the comparison with Meep
└── proofs/          properties of the optimizer and the matrices, proven in Lean
```

Every code folder has a `README.md` that documents it and a `CLAUDE.md` with rules for coding agents.

## Contributing

```bash
make install                     # dependencies, and the pre-commit hook
make test                        # the test suite, a few minutes
make fmt                         # format the code
make check                       # what the pre-commit hook checks
make check-full                  # check, plus lint, formatting and types
make example NAME=cavity_2d      # run an example
make docs                        # build the website
```

`make` alone lists every command. On Windows, run it from WSL or Git Bash with GNU Make installed.

A new objective or wave equation needs a finite-difference test of its gradient
([`test/`](test/README.md)). [`src/waves/`](src/waves/README.md) describes how to add a wave equation.

## Citing

If the package contributes to a publication, please cite

* G. Shaker, B. Martinez de Aguirre Jokisch, P. Chao and S. G. Johnson, "Eigenvalue-accelerated LDOS optimization of
  high-Q optical resonances," *Optics Express* 34(5), 7629 (2026):
  [article](https://opg.optica.org/oe/fulltext.cfm?uri=oe-34-5-7629) ·
  [arXiv:2511.16643](https://arxiv.org/abs/2511.16643)

The package also supports "Gearbox cavities: Ultrahigh wave confinement via broken rotational symmetry,"
[arXiv:2610.42003](https://arxiv.org/abs/2610.42003). To cite the code itself, use its DOI,
[10.5281/zenodo.25567913](https://doi.org/10.5281/zenodo.25567913). All BibTeX entries are in [`CITATION.bib`](CITATION.bib).

The Optics Express paper uses a different algorithm: it solves an eigenproblem at every step and holds the
frequency with a constraint. That code, with the scripts behind the figures, is
in release [`paper-v1`](https://github.com/georg157/Uriel.jl/tree/paper-v1/paper).

## License

[MIT](LICENSE)
