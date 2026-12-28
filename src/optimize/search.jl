# The search: maximize f with the resonance on target, δ = 0, and 0 ≤ p ≤ 1. Sequential quadratic programming.

# One evaluated design: f, the pole, and what the next step needs
struct _Trial
    p::Vector{Float64}
    f::Float64
    pole::ComplexF64
    δ::Float64                      # detuning Re ω̂₀ − ω
    gf::Vector{Float64}             # gradients of f and δ
    gδ::Vector{Float64}
    multiplier::Float64             # μ: how much f gains per unit of detuning
end
_Trial(p, f, pole, ω, gf, gδ) = _Trial(p, f, pole, real(pole) - ω, gf, gδ, isfinite(f) ? _multiplier(gf, gδ, p) : 0.0)

# Whether the target lies within the resonance's half-width, |δ| ≤ Γ
_on_target(x::_Trial) = abs(x.δ) <= -imag(x.pole)

# What the best design is chosen by: on target first, then log LDOS at the target itself, on a Lorentzian of half-width Γ with the peak `f`
_score(x::_Trial) = (_on_target(x), x.f - log1p((x.δ / imag(x.pole))^2))

# The zero of a function that never increases, by bisection from `x`. If it has none, a point as close to it as |x| ≤ 10¹³ allows.
function _zero_of_decreasing(φ, x)
    a, b, h = x, x, abs(x) + 1
    while φ(a) < 0 && a > -1e13
        a -= h
        h *= 2
    end
    while φ(b) > 0 && b < 1e13
        b += h
        h *= 2
    end
    for _ in 1:200
        m = (a + b) / 2
        (m == a || m == b) && break
        φ(m) > 0 ? (a = m) : (b = m)
    end
    (a + b) / 2
end

# The gradient of δ scaled to a largest entry of 1 (the squares of tiny entries underflow), and the scale; `nothing` if no pixel moves the
# resonance (β = ∞ with no interface in any pixel) or by too little to count
function _scaled(gδ)
    scale = maximum(abs, gδ; init = 0.0)
    scale > sqrt(floatmin()) || return nothing
    [abs(g) > 1e-12 * scale ? g / scale : 0.0 for g in gδ], scale
end

# The multiplier μ of δ = 0 with bounds: the slope along the constraint is g − μ gδ, with μ such that its box-clipped
# version is tangent (clip: ≥ 0 at a lower bound, ≤ 0 at an upper one).
function _multiplier(g, gδ, p)
    scaled = _scaled(gδ)
    scaled === nothing && return 0.0
    d, scale = scaled
    held(x, p) = p <= 0 ? max(x, 0.0) : p >= 1 ? min(x, 0.0) : x
    μ = _zero_of_decreasing(μ -> sum(d .* held.(g .- μ .* d, p)), dot(g, d) / dot(d, d))
    free = [held(g[i] - μ * d[i], p[i]) != 0 for i in eachindex(p)]        # exact on these, not only to the bisection's round-off
    dd = sum(abs2, d[free])
    (dd > 0 ? dot(g[free], d[free]) / dd : μ) / scale
end

# The point of the box nearest `z` where the resonance is on target, by the linear model of δ at the design `x`: clamp(z − λ gδ), with
# one unknown λ. Costs no solve.
function _onto_target(z, x::_Trial)
    scaled = _scaled(x.gδ)
    scaled === nothing && return clamp.(z, 0.0, 1.0)
    d, scale = scaled
    at(λ) = clamp.(z .- λ .* d, 0.0, 1.0)
    left(λ) = x.δ / scale + dot(d, at(λ) .- x.p)
    λ = _zero_of_decreasing(left, 0.0)
    moving = [0 < z[i] - λ * d[i] < 1 for i in eachindex(z)]
    dd = sum(abs2, d[moving])
    at(dd > 0 ? λ + left(λ) / dd : λ)
end

# Newton's method on δ from the design `x`, until the target lies within the resonance's half-width. Stops when a step
# fails to halve |δ|.
function _reach_target(evaluate, x::_Trial, more)
    while isfinite(x.f) && !_on_target(x) && more()
        y = evaluate(_onto_target(x.p, x))::_Trial
        isfinite(y.f) && abs(y.δ) < abs(x.δ) / 2 || break
        x = y
    end
    x
end

"""
    maximize_on_target(evaluate, p0; maxeval, used, stay=false, leave) -> (best, code)

Maximize `f` subject to `δ = 0` over `p ∈ [0,1]ⁿ`, from `p0`. `evaluate(p)` returns a `_Trial`; `used()` is the number of
evaluations so far.

Each step is a sequential quadratic programming step (Nocedal & Wright, *Numerical Optimization*, ch. 18), as in
[SLSQP](https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/#slsqp) but with L-BFGS instead of a dense matrix, so that it suits large designs:

* **Step**: the L-BFGS step (10 pairs) for the slope along the constraint, moved onto the linear model of `δ = 0`. It improves `f`
  and corrects the frequency at once.
* **Acceptance**: the step is halved until `−f + ν|δ|` falls, with `ν` twice the multiplier: at the multiplier itself, detuning would
  cost nothing. This only decides how far to go; the objective is `f` alone.
* **`stay`**: every accepted design must also have the target within the resonance's half-width. For binary designs, whose
  frequency jumps when an interface crosses a pixel.
* **Stops**: `leave(best LDOS, evaluations, x)` returns true (`:LEFT`), the budget (`:MAXEVAL_REACHED`), a zero slope (`:SUCCESS`), or a
  step that fails twice in a row, the second time from a cleared memory (`:STALLED`).

Returns the design on target with the highest LDOS at the target itself, or if there is none on target the last one.
"""
function maximize_on_target(evaluate, p0::Vector{Float64}; maxeval::Int, used, stay::Bool = false, leave)
    more() = (used()::Int) < maxeval
    function trial(z)
        design = evaluate(clamp.(z, 0.0, 1.0))::_Trial
        stay ? _reach_target(evaluate, design, more) : design
    end
    # first onto the target: a high LDOS at another frequency is worthless, and a start with every pixel at a bound would end at once
    x = _reach_target(evaluate, evaluate(clamp.(p0, 0.0, 1.0))::_Trial, more)
    isfinite(x.f) || error(
        "the LDOS of the start is not resolvable in double precision: Im ω₀ is at round-off level. Add material loss (complex ε_max)",
    )
    best, highest = x, x.f
    S, Y = Vector{Float64}[], Vector{Float64}[]
    γ, cleared, code = NaN, false, :MAXEVAL_REACHED
    slope(x) = x.multiplier .* x.gδ .- x.gf             # of −f, along the constraint
    while more()
        gx = slope(x)
        free = .!(((x.p .<= 0) .& (gx .> 0)) .| ((x.p .>= 1) .& (gx .< 0)))
        any(free .& (gx .!= 0)) || (code = :SUCCESS; break)
        direction = _lbfgs_direction(gx, free, S, Y, γ)
        y = direction === nothing ? nothing : _backtrack(trial, x, direction, stay, more)
        if y === nothing
            more() || break
            cleared && (code = :STALLED; break)
            cleared = true
            empty!(S)
            empty!(Y)
            γ = NaN
            continue
        end
        cleared = false
        s, t = y.p .- x.p, slope(y) .- gx
        if dot(s, t) > 1e-12 * norm(s) * norm(t)
            push!(S, s)
            push!(Y, t)
            length(S) > 10 && (popfirst!(S); popfirst!(Y))
            γ = dot(s, t) / dot(t, t)
        end
        x = y
        highest = max(highest, x.f)
        _score(x) > _score(best) && (best = x)
        (leave(exp(highest), used(), x)::Bool) && (code = :LEFT; break)
    end
    _on_target(best) ? best : x, code
end

# −H g on the free pixels, by the two-loop recursion, and −γ g on the others; `nothing` if that is not downhill
function _lbfgs_direction(g, free, S, Y, γ)
    q = g .* free
    isfinite(γ) || (γ = 0.01 / maximum(abs, q))          # first step: largest change 0.01
    α = zeros(length(S))
    for i in length(S):-1:1
        s, y = S[i] .* free, Y[i] .* free
        α[i] = dot(s, q) / dot(y, s)
        q .-= α[i] .* y
    end
    q .*= γ
    for i in eachindex(S)
        s, y = S[i] .* free, Y[i] .* free
        q .+= (α[i] - dot(y, q) / dot(y, s)) .* s
    end
    all(isfinite, q) && dot(g, q) > 0 || return nothing
    # the held pixels keep their push against the bound, or the correction of the frequency would pull them off it
    ifelse.(free, .-q, .-γ .* g)
end

# The first design along the step that lowers the penalty enough, or `nothing`
function _backtrack(trial, x::_Trial, direction, stay, more)
    ν = 2abs(x.multiplier)
    step = _onto_target(x.p .+ direction, x) .- x.p
    penalty(y) = -y.f + ν * abs(y.δ)
    slope = -dot(x.gf, step) - ν * abs(x.δ)
    accept(y, t) =
        y.p != x.p &&
        isfinite(y.f) &&
        if stay && !_on_target(x)
            _on_target(y) || abs(y.δ) < abs(x.δ) / 2         # first of all reach the target
        else
            # strictly lower: at round-off the required decrease vanishes, and equal designs would alternate until the budget ends
            (!stay || _on_target(y)) && penalty(y) <= penalty(x) + 1e-4 * t * slope && penalty(y) < penalty(x)
        end
    t = 1.0
    while slope < 0 && t > 1e-4 && more()
        y = trial(x.p .+ t .* step)
        accept(y, t) && return y
        t /= 2
    end
    nothing
end
