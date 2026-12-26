# Binary designs: gray, then exactly binary, each a run of the same search.

# When to leave a sharpening stage. Checked after every step, with the best LDOS `L` so far, the pole solves `n` used and
# whether the design is `resonant` (see `_resonant`):
# 1. Not before the stage has seen a resonance. Until then progress comes in bursts (a plateau, then the
#    mode forms), and a slow stretch says nothing.
# 2. Then, once progress has slowed: the gain in log L per pole solve over the stage's second
#    half is at most half the stage's average, i.e. the second half ran three times slower than
#    the first. A stage that gains nothing leaves too.
function _leave_rule()
    hist = Tuple{Float64, Int}[]
    function leave(L, n, resonant)
        (isempty(hist) ? resonant && L > 0 : n > hist[end][2]) || return false
        push!(hist, (L, n))
        L1, n1 = hist[1]
        n - n1 >= 4 || return false
        Lm, nm = hist[findlast(h -> 2h[2] <= n1 + n, hist)]
        log(L / Lm) / (n - nm) <= log(L / L1) / (2 * (n - n1))
    end
end

# Same problem with a sharper projection, subpixel-smoothed so that it stays differentiable up to
# β = ∞, the step function: an exactly binary design.
function _sharpened(c::CavityProblem, β)
    P = c.design.projection
    η = P isa NoProjection ? 0.5 : P.η
    design = with_projection(c.design, SubpixelProjection(β; η))
    CavityProblem(c.physics, design, c.source, c.ω, c.ldos_scale, c.near_field, c.condensed)
end
_binary(c::CavityProblem) = _sharpened(c, Inf)

# 1. Gray stage at the problem's own β, for half the budget.
# 2. Its exactly binary version (`SubpixelProjection(Inf)`), moved onto the target by Newton's method. Does the cavity
#    survive? It does if it keeps half its LDOS, what a detuning of one half-width costs. If not, β doubles, a short stage
#    adapts the design to it, and the binary version is tried again.
# 3. Binary stage (β = ∞) with the rest of the budget.
# If the binary stage ends early, the same again from the best binary design with what is left: a gray stage can move
# material continuously where the binary one is stuck.
"""
    optimize_binary(problem, p0; maxeval=3000, verbose=false) -> CavityResult

Maximizes the LDOS over binary designs, starting from `p0`. The result has exactly two materials, except on pixels
cut by an interface.

- `p0`: `length(design)` numbers between 0 and 1. The result depends on the start, so try several.
- `maxeval`: budget in pole solves, each one matrix factorization. The last step may exceed it by one.
- `verbose`: print progress.

The design needs a filter (`filter_radius > 0`).
"""
function optimize_binary(
    @nospecialize(c::CavityProblem),
    p0::AbstractVector;
    maxeval::Integer = 3000,
    verbose::Bool = false,
)
    c.design.F == I && throw(
        ArgumentError(
            "optimize_binary needs a filtered design (filter_radius > 0): the binary map of unfiltered pixels has no gradient",
        ),
    )
    c = condense(c)
    binary = _binary(c)
    used = Ref(0)
    F = nothing                  # the last factorization: every stage has the same matrix pattern
    hv, hw = Float64[], ComplexF64[]
    function record(history, factorization, n)
        F = factorization
        used[] += n
        append!(hv, history.value)
        append!(hw, history.ω₀)
    end
    never(L, n, resonant) = false
    function stage(prob, p, leave; budget = maxeval - used[])
        r = _stage(prob, p, leave; maxeval = max(budget, 1), verbose, factorization = F)
        record(r.history, r.factorization, r.used)
        r
    end
    # the exactly binary version of p, on target if Newton's method gets it there, and whether it is a resonance on target
    function binarize(p)
        o = ResonanceObjective(binary; factorization = F)
        evaluate(q) = _evaluate(o, q)
        x = _reach_target(evaluate, evaluate(p), () -> used[] + o.factorizations < maxeval)
        record(o.history, o.factorization, o.factorizations)
        (; x.p, x.f, x.pole, code = :MAXEVAL_REACHED), _on_target(x) && _resonant(o, x)
    end
    function pass(p)
        β = _sharpness(c.design.projection)
        r = stage(c, p, never; budget = (maxeval - used[]) ÷ 2)
        while true
            b, resonant = binarize(r.p)
            used[] < maxeval || return b
            resonant && b.f >= r.f - log(2) && return stage(binary, b.p, never)
            β *= 2
            r = stage(_sharpened(c, β), r.p, _leave_rule())
        end
    end
    score(r) = (abs(real(r.pole) - c.ω) <= -imag(r.pole), r.f)
    best = isinf(_sharpness(c.design.projection)) ? stage(binary, p0, never) : pass(p0)
    while isfinite(_sharpness(c.design.projection)) && used[] < maxeval
        r = pass(best.p)
        if score(r) > score(best)
            best = r
        elseif used[] < maxeval
            r = stage(binary, best.p, never)
            score(r) > score(best) && (best = r)
            break
        end
    end
    code = used[] >= maxeval ? :MAXEVAL_REACHED : best.code
    _report(binary, best.p, (value = hv, ω₀ = hw), code, used[], best.pole)
end
