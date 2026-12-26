# Binary designs: gray, then exactly binary, each a run of the same search.

# When to leave a stage: once progress has slowed. Checked after every step, with the best LDOS `L` so far and the pole solves `n`
# used. The gain in log L per pole solve over the stage's second half is at most half the stage's average, i.e. the second half
# ran three times slower than the first. A stage that gains nothing leaves too.
function _leave_rule()
    hist = Tuple{Float64, Int}[]
    function leave(L, n, _)
        L > 0 && (isempty(hist) || n > hist[end][2]) || return false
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

# One pass, from β = 1 (nearly the identity) to β = ∞ (exactly binary): optimize at this β until progress slows (`_leave_rule`),
# double β, and so on. Above β = 1000 the next is ∞, for the rest of the budget. Each stage first moves the resonance back onto the
# target, and rebuilds what the sharper projection cost.
# If the binary stage ends early, the same again from the best binary design: a gray stage can move material continuously where
# the binary one is stuck. A pass that finds nothing better ends the run.
"""
    optimize_binary(problem, p0; maxeval=3000, verbose=false) -> CavityResult

Maximizes the LDOS over binary designs, starting from `p0`. The result has exactly two materials, except on pixels
cut by an interface.

- `p0`: `length(design)` numbers between 0 and 1. The result depends on the start, so try several.
- `maxeval`: budget in pole solves, each one matrix factorization. The last step may exceed it by one.
- `verbose`: print progress.

The sharpness β of the projection doubles from 1 to ∞, each time progress slows; the β given in the design is not used, unless it is
`Inf`: then every design is binary from the start. Use `projection = TanhProjection(Inf)` to continue from the `p` of an earlier
result: a rise of β from 1 would make that design gray again. The design needs a filter (`filter_radius > 0`).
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
    never(L, n, resonant) = false
    function stage(prob, p, leave; budget = maxeval - used[])
        r = _stage(prob, p, leave; maxeval = max(budget, 1), verbose, factorization = F)
        F = r.factorization
        used[] += r.used
        append!(hv, r.history.value)
        append!(hw, r.history.ω₀)
        r
    end
    ramp = maxeval - 10          # the binary stage gets at least 10 solves, enough to move the design back onto the target
    function pass(p)
        β = 1.0
        while β < 2000 && used[] < ramp
            p = stage(_sharpened(c, β), p, _leave_rule(); budget = ramp - used[]).p
            β *= 2
        end
        stage(binary, p, never)
    end
    score(r) = (abs(real(r.pole) - c.ω) <= -imag(r.pole), r.f)
    best = isinf(_sharpness(c.design.projection)) ? stage(binary, p0, never) : pass(p0)
    while isfinite(_sharpness(c.design.projection)) && used[] < ramp
        r = pass(best.p)
        score(r) > score(best) || break
        best = r
    end
    code = used[] >= maxeval ? :MAXEVAL_REACHED : best.code
    _report(binary, best.p, (value = hv, ω₀ = hw), code, used[], best.pole)
end
