# Gray designs: one run of the search at a fixed projection.

"""
    optimize_gray(problem, p0; maxeval=1000, leave, verbose=false) -> CavityResult

Maximizes the LDOS at the resonance, with the resonance held at the target frequency, over gray designs at the projection
given in the design, starting from `p0`.

- `p0`: `length(design)` numbers between 0 and 1.
- `maxeval`: budget in pole solves, each one matrix factorization.
- `leave`: function `leave(L, n, resonant) -> Bool` that can end the run early. It receives the best LDOS, the pole
  solves used, and whether a resonance has formed.
- `verbose`: print progress.
"""
function optimize_gray(
    c::CavityProblem,
    p0::AbstractVector;
    maxeval::Integer = 1000,
    leave = (L, n, resonant) -> false,
    verbose::Bool = false,
)
    c = condense(c)
    r = _stage(c, p0, leave; maxeval, verbose)
    _report(c, r.p, r.history, r.code, r.used, r.pole)
end

# The design `p` evaluated for the search. −∞ past double-precision Q, where the value is unresolvable: the search then backs off.
function _evaluate(o::ResonanceObjective, p)
    g = zeros(length(p))
    f = try
        o(p, g)::Float64
    catch e
        e isa PrecisionLimitError || rethrow()
        -Inf
    end
    _Trial(p, f, o.pole, o.problem.ω, g, o.detuning_gradient)
end

# Whether the source's pole ω̂₀ is a resonance of the structure: it outlives one light transit of the design region, 0 < −Im ω̂₀ < Γ_t.
_resonant(o::ResonanceObjective, x::_Trial) = 0 < -imag(x.pole) < o.Γt

# One run of the search at the problem's own projection: (best p, its score and pole ω̂₀, history, code, pole solves used,
# last factorization). Binary designs must stay on target at every step.
function _stage(@nospecialize(c::CavityProblem), p0, @nospecialize(leave); maxeval, verbose, factorization = nothing)
    all(isfinite, p0) || throw(ArgumentError("the start p0 must hold finite numbers"))
    o = ResonanceObjective(c; factorization)
    β = _sharpness(c.design.projection)
    x, code = maximize_on_target(
        p -> _evaluate(o, p),
        collect(Float64, p0);
        maxeval = Int(maxeval),
        used = () -> o.factorizations,
        stay = isinf(β),
        leave = (L, n, x) -> leave(L, n, _resonant(o, x)),
    )
    verbose && println("β = $β: $(o.factorizations) pole solves, $code, L = $(exp(x.f)), ω̂ = $(x.pole)")
    (; x.p, score = _score(x), x.pole, o.history, code, used = o.factorizations, o.factorization)
end

_sharpness(P::AbstractProjection) = P.β
_sharpness(::NoProjection) = 1.0      # the tanh projection of β = 1 is close to the identity
