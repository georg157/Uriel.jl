"""
    SubpixelProjection(β, η=0.5; radius_factor=0.55)

Projection with sub-pixel smoothing of the material interface (after Hammond et al.):
pixels whose filtered density crosses η within `radius_factor × h` of their center get a
fill-factor-weighted average of the projected values on either side. This keeps the
gradient nonzero even for β = ∞, so binary designs can still be refined.
"""
struct SubpixelProjection <: AbstractProjection
    β::Float64
    η::Float64
    radius_factor::Float64
    SubpixelProjection(β, η, radius_factor) = new(_positive_sharpness(β), η, radius_factor)
end
SubpixelProjection(β; η = 0.5, radius_factor = 0.55) = SubpixelProjection(β, η, radius_factor)

# The density is the mean of a(ρ) = ρ
_project(P::SubpixelProjection, x̃, h2, R) = first(_mean_and_excess(P, x̃, h2, R, identity, one))

# Within reach of the interface the pixel mixes a(ρ) of the filtered density on its two sides, x̃ − |∇ρ̃|RF and x̃ + |∇ρ̃|R(1 − F), by fill
# factor F. At |d| = R the side that is left is the center x̃ itself, so the slope is continuous there at every β. Returns the mean ⟨a⟩ and its excess over the harmonic mean, (⟨a⟩ − 1/⟨1/a⟩)/|∇ρ̃|²,
# each with its derivatives in x̃ and h2; a′ is the slope of a
function _mean_and_excess(P::SubpixelProjection, x̃, h2, R, a, a′)
    β, η = P.β, P.η
    s = sqrt(h2)
    d = (η - x̃) / s                 # signed distance to the interface
    if !(h2 > 0 && abs(d) <= R)
        ρ = threshold(x̃, β, η)
        z = zero(a(ρ))
        return (a(ρ), a′(ρ) * _threshold′(x̃, β, η), z), (z, z, z)
    end
    r = d / R
    F, dF = 0.5 - 15 / 16 * r + 5 / 8 * r^3 - 3 / 16 * r^5, -15 / 16 * (1 - r^2)^2 / R
    lo, hi = x̃ - s * R * F, x̃ + s * R * (1 - F)
    ρlo, ρhi = threshold(lo, β, η), threshold(hi, β, η)
    alo, ahi, jump = a(ρlo), a(ρhi), a(ρhi) - a(ρlo)
    slo, shi = a′(ρlo) * _threshold′(lo, β, η), a′(ρhi) * _threshold′(hi, β, η)
    # from the partial derivatives in F, alo and ahi to those in x̃ and h2
    function chain(∂F, ∂lo, ∂hi)
        tlo, thi = ∂lo * slo, ∂hi * shi
        ∂x̃ = -∂F * dF / s + (1 + R * dF) * (tlo + thi)
        ∂s = -∂F * dF * d / s + R * (dF * d - F) * tlo + R * (dF * d + 1 - F) * thi
        ∂x̃, ∂s / 2s
    end
    H = (1 - F) * ahi + F * alo
    excess = F * (1 - F) * jump^2 / H
    ex, eh = chain(
        (1 - 2F) * jump^2 / H + excess * jump / H,
        -2F * (1 - F) * jump / H - excess * F / H,
        2F * (1 - F) * jump / H - excess * (1 - F) / H,
    )
    (alo + F * jump, chain(jump, 1 - F, F)...), (excess / h2, ex / h2, (eh - excess / h2) / h2)
end

uses_spatial_gradient(::SubpixelProjection) = true
