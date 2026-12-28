# Driven solves, resonances, and their adjoint gradients.
#
# Gradient convention: for a real quantity f(ε) of the complex parameter vector ε we
# return the complex vector g with   δf = Re(Σᵢ gᵢ δεᵢ)   for any complex perturbation δε.
# For holomorphic quantities (ω₀, bᵀA⁻¹b) we return the ordinary complex derivative h,
# from which g = h (real part) or g = -i h (imaginary part).

# With the normalization of the published paper code (unit point source, no cell-volume factor) this equals its
# `-imag(v' * b)`. Divide by `vacuum_ldos` for an enhancement factor.
"""
    ldos(physics, ε, ω, b) -> Float64

Local density of states `Im(b† A(ω)⁻¹ b)` of the source `b` for the permittivity `ε`, not normalized to vacuum.
"""
ldos(prob::AbstractResonanceProblem, ε, ω, b) = imag(dot(b, _factor(system_matrix(prob, ε, ω)) \ b))

"""
    vacuum_ldos(prob, ω, b; ε_vacuum=1)

LDOS of the same source in a homogeneous medium (used for normalization).
"""
vacuum_ldos(prob::AbstractResonanceProblem, ω, b; ε_vacuum = 1) =
    ldos(prob, fill(ComplexF64(ε_vacuum), parameter_length(prob)), ω, b)

"""
    complex_frequency(ω, q_bandwidth) -> ω̃ = ω (1 + i / 2q_bandwidth)

Complex frequency at which [`averaged_ldos`](@ref) evaluates the LDOS: `ω + iΓ` with the
Lorentzian half-width `Γ = ω / 2q_bandwidth` (full width ω/q_bandwidth).
"""
complex_frequency(ω, q_bandwidth) = ω * (1 + im / (2q_bandwidth))

"""
    averaged_ldos(prob, ε, ω, b; q_bandwidth) -> Float64

The LDOS averaged over a Lorentzian window of full width `ω/q_bandwidth` centered at `ω` (Liang & Johnson, Opt. Express 21, 30812
(2013)). `A(ω)⁻¹` is analytic in the upper half plane, so the average is one solve at a complex frequency,

    ∫ LDOS(ω′) (Γ/π) / ((ω′ − ω)² + Γ²) dω′  =  Im[b† A(ω + iΓ)⁻¹ b],    Γ = ω / 2q_bandwidth,

up to O(1/q_bandwidth): the PML is stretched at the fixed `ω_pml`, so the mirror poles −ω̄₀ enter as well. The response of a resonance
saturates at `1/Q_eff = 1/Q + 1/q_bandwidth`.
"""
averaged_ldos(prob::AbstractResonanceProblem, ε, ω, b; q_bandwidth::Real) =
    ldos(prob, ε, complex_frequency(ω, q_bandwidth), b)

"""
    near_field(prob, ω, z, dz) -> Float64 or nothing

What the near field of a source `b` adds to `z = b†A⁻¹b`, from the vacuum values of `z` and `dz = ∂z/∂(ω²)`; `nothing` for a
wave equation without static fields. Close to a dipole ``z ≈ -s/(ε ω^2) + d``: `s` is its static field (∝ 1/h³ on a grid of
step `h`), `d` the first correction (∝ 1/h), the same in every material. Both are real, so the LDOS at a real frequency does not see
them, but at a complex one they swamp it. `ω²(z - d)` turns both into a constant without an imaginary part. Returns `d`.
"""
near_field(prob::AbstractResonanceProblem, ω, z, dz) = _has_static_fields(prob) ? Float64(real(z + ω^2 * dz)) : nothing

"""
    ldos_gradient(prob, ε, ω, b; F, v = F \\ b) -> (L, gε, ∂L∂ω)

LDOS together with its gradient `gε` (δL = Re(gε ⋅ δε)) and its derivative with respect to
the real part of the frequency `ω` at fixed ε (PML held at `ω_pml`). `F`
may be a precomputed factorization of `A(ε, ω)`, and `v` the field `A⁻¹b` if it is already
known. One linear solve for real `b`, two for complex `b`.
"""
function ldos_gradient(prob::AbstractResonanceProblem, ε, ω, b; F = _factor(system_matrix(prob, ε, ω)), v = F \ b)
    # z = b†v is holomorphic in ε; adjoint λ = A⁻ᵀ conj(b) = A⁻¹ conj(b)  (A symmetric)
    λ = isreal(b) ? v : F \ conj(b)
    z = dot(b, v)
    dz_dε = _bilinear_vjp(prob, ε, ((-1, ω^2, λ, v),))
    dz_dω = 2ω * _bilinear_mass(prob, ε, λ, v, ω)
    imag(z), -im .* dz_dε, imag(dz_dω)
end

# aᵀ M(ε) c. A problem that is not linear in ω² (`Condensed`) uses −∂A/∂(ω²) at ω for M, and
# `_curvature_times` returns −½ ∂²A/∂(ω²)² x.
_bilinear_mass(prob, ε, a, c, ω = nothing) =
    mass_matrix_is_diagonal(prob) ? sum(a .* mass_diagonal(prob, ε) .* c) : transpose(a) * (mass(prob, ε) * c)

_curvature_times(prob, x) = false

# M(ε) u
_mass_times(prob, ε, u) = mass_matrix_is_diagonal(prob) ? mass_diagonal(prob, ε) .* u : mass(prob, ε) * u
