"""
Finding the best design: the problem, the one number to maximize with its gradient
(`objective.jl`), the search that maximizes it (`search.jl`), and its use for gray (`gray.jl`) and binary
(`binary.jl`) designs.
"""
module Optimize

using LinearAlgebra, SparseArrays
using ..Grids: Grid, pml_distance, signed_orbit_map, _contains, _extent, _images, _points, _products, _symmetry_matrix
using ..Waves:
    AbstractResonanceProblem,
    Maxwell3D,
    ScalarHelmholtz,
    expand_field,
    system_matrix,
    system_size,
    parameter_length,
    _unknowns,
    _source_nodes,
    _wave_speed_constant
using ..Design: AbstractProjection, DesignRegion, NoProjection, permittivity, with_projection
using ..Design.SSP: SubpixelProjection
using ..Solve:
    Condensed,
    Resonance,
    SymmetryReduced,
    _can_be_reduced,
    _bilinear_mass,
    near_field,
    ldos,
    ldos_gradient,
    material,
    material_vjp,
    quality_factor,
    resonance,
    source_pole,
    _factor,
    _reduce_symmetric,
    _solve_in_span,
    _vacuum

include("problem.jl")
include("objective.jl")
include("search.jl")
include("result.jl")
include("gray.jl")
include("binary.jl")

export CavityProblem, CavityResult, optimize_gray, optimize_binary

end
