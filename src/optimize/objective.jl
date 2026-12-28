# The objective: log LDOS at the resonance, and how far the resonance lies from the target, with both gradients.

# What `source_pole` returns: the pole, its gradient, the three fields and A times each
const _Pole = Tuple{ComplexF64, Vector{ComplexF64}, Matrix{ComplexF64}, Matrix{ComplexF64}}

"""
    ResonanceObjective(problem; factorization=nothing)

Callable objective `o(p, g) -> f`: `f = log L`, the LDOS at the frequency `Re ω̂₀` of the resonance the source
excites ([`source_pole`](@ref)), with its gradient written into `g`. The resonance moves with the design, and the
gradient includes that. `maximize_on_target` keeps `Re ω̂₀` on the target frequency.

Returns −∞, and leaves `g` as it is, when the LDOS is not finite and positive: in a lossless cavity of Q ≳ 1e13–1e14 the pole's imaginary
part drops below round-off, and Q and the LDOS are noise. Material loss (complex `ε_max`) caps Q ≲ Re ε / Im ε.

At a random start no mode dominates and the estimate `ω̂₀` can lie anywhere. Farther than `reach` (`_reach`) from the target the
condensed system does not hold, and the LDOS is computed on the whole grid.

One factorization of the condensed system (`condense`) per call, at the target: the field at `Re ω̂₀` lies nearly in the
span of the three fields that give the pole, unless `Re ω̂₀` is far off (then a second factorization finds it).

After each call `o.pole` holds ω̂₀, `o.detuning_gradient` the gradient of `Re ω̂₀`, and `o.history` the per-call `L` and ω̂₀.
`factorization` is one of another objective of the same problem that is no longer needed: its symbolic analysis is
reused, at any projection.
"""
mutable struct ResonanceObjective
    problem::CavityProblem{<:Any, <:Any, <:Condensed}      # abstract: the optimizer compiles once for all problems
    factorization::Any
    pole::ComplexF64
    detuning_gradient::Vector{Float64}
    factorizations::Int
    history::NamedTuple{(:value, :ω₀), Tuple{Vector{Float64}, Vector{ComplexF64}}}
    Γt::Float64           # widest resonance: the transit half-width of the design region (`_transit_width`)
    reach::Float64
end
ResonanceObjective(c::CavityProblem; factorization = nothing) = ResonanceObjective(
    condense(c),
    factorization,
    complex(NaN, NaN),
    Float64[],
    0,
    (value = Float64[], ω₀ = ComplexF64[]),
    _transit_width(c.design),
    _reach(c.design),
)

function (o::ResonanceObjective)(p::AbstractVector, g::AbstractVector)
    c = o.problem
    prob, design, ω, b = c.condensed, c.design, c.ω, c.source[c.condensed.keep]
    ε = material(c.physics, design, p)
    F = o.factorization = _factor(prob, system_matrix(prob, ε, ω), o.factorization)
    o.factorizations += 1
    ω̂, gω̂, V = source_pole(prob, ε, ω, b; F, near_field = c.near_field)::_Pole
    o.pole, o.detuning_gradient = ω̂, material_vjp(c.physics, design, p, gω̂)::Vector{Float64}
    ωr = real(ω̂)
    L, gε, dω = abs(ωr - ω) <= o.reach ? _ldos_near_target(o, ε, ωr, b, V) : ldos_gradient(c.physics, ε, ωr, c.source)
    gε = gε .+ dω .* gω̂                           # δL = ∂L/∂ω Re(δω̂₀)
    push!(o.history.value, L / c.ldos_scale)
    push!(o.history.ω₀, ω̂)
    0 < L / c.ldos_scale < Inf || return -Inf
    g .= material_vjp(c.physics, design, p, gε ./ L)::Vector{Float64}
    log(L / c.ldos_scale)
end

# The LDOS at `ωr`, within reach of the target, and its gradient. `V` and the last factorization are those of the pole at the target.
function _ldos_near_target(o::ResonanceObjective, ε, ωr, b, V)
    prob, F = o.problem.condensed, o.factorization
    A = system_matrix(prob, ε, ωr)
    v = _solve_in_span(A, b, V, F)::Union{Nothing, Vector{ComplexF64}}
    if v === nothing
        F = o.factorization = _factor(prob, A, F)
        v = (F \ b)::Vector{ComplexF64}
    end
    ldos_gradient(prob, ε, ωr, b; F, v)
end
