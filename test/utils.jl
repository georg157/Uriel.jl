# What several test files share: the LDOS in vacuum and averaged over a bandwidth, and the gradient check.

vacuum_ldos(wave, ω, b) = ldos(wave, ones(ComplexF64, parameter_length(wave)), ω, b)
averaged_ldos(wave, ε, ω, b; q_bandwidth) = ldos(wave, ε, complex_frequency(ω, q_bandwidth), b)

"""
    fd_directional(f, x, dx; h) -> central-difference estimate of d/dt f(x + t dx) at t = 0
"""
fd_directional(f, x, dx; h = 1e-6) = (f(x .+ h .* dx) - f(x .- h .* dx)) / 2h

"""
    check_gradient(f, g, x; directions=3, h=1e-6, rtol=1e-5, rng)

Compare the analytic directional derivative `Re(g ⋅ dx)` (real or complex `g`) against
central differences along random directions `dx` of the same element type as `x`.
"""
function check_gradient(f, g, x; directions = 3, h = 1e-6, rtol = 1e-5, atol = 0, rng = MersenneTwister(1))
    ok = true
    for _ in 1:directions
        dx = randn(rng, eltype(x), length(x))
        fd = fd_directional(f, x, dx; h)
        an = real(sum(g .* dx))
        good = isapprox(an, fd; rtol, atol)
        good || @warn "gradient mismatch" an fd relerr = abs(an - fd) / abs(fd)
        ok &= good
    end
    ok
end
