# The optimizers on small problems: the search on a constrained quadratic, optimize_gray in 1D and at the
# round-off limit of Q, optimize_binary in 2D.
ω = 2π

@testset "precision limit: graceful stop at round-off Q" begin
    # lossless 10λ cavity: Q passes 1e15, where Im ω₀ is at round-off level
    gl = Grid(10.0; resolution = 30)
    dl = DesignRegion(gl, box_mask(gl, 10.0); ε_max = 12)
    cl = CavityProblem(gl, dl, point_source(gl, center(gl)), ω)
    pl = 0.4 .+ 0.2rand(MersenneTwister(4), length(dl))
    r = optimize_gray(cl, pl; maxeval = 2000)
    @test r.return_code in (:STALLED, :SUCCESS, :FAILURE)
    @test r.evaluations < 2000
    @test isfinite(r.value) && r.value > 0
end

@testset "why optimize_gray ended" begin
    g = Grid((4.0, 4.0); resolution = 12)
    d = DesignRegion(
        g,
        box_mask(g, (3.0, 3.0));
        ε_max = 6 + 1e-4im,
        filter_radius = 0.15,
        projection = TanhProjection(8.0),
    )
    c = condense(CavityProblem(g, d, point_source(g, center(g)), ω))
    p = 0.4 .+ 0.2rand(MersenneTwister(1), length(d))
    r = optimize_gray(c, p; maxeval = 80, leave = (L, n, resonant) -> n > 20)
    @test r.return_code == :LEFT
    @test 20 < r.evaluations < 80
    @test optimize_gray(c, p; maxeval = 30).return_code == :MAXEVAL_REACHED
end

@testset "maximize_on_target" begin
    # max −½ (p − c)ᵀ H (p − c) on [0,1]ⁿ with δ(p) = 0, for a curved δ and one stiff direction
    rngq = MersenneTwister(41)
    n, count = 20, Ref(0)
    v, d = normalize(randn(rngq, n)), randn(rngq, n)
    H = I + 1e4 * v * v'
    ctr = 1.4 .* rand(rngq, n) .- 0.2
    function evaluate(p)
        count[] += 1
        r, s = p .- ctr, p .- 0.5
        δ = dot(d, s) + 0.1dot(s, s) - 0.3
        Uriel.Optimize._Trial(copy(p), -0.5dot(r, H * r), complex(δ, -1e-6), 0.0, -(H * r), d .+ 0.2s)
    end
    search(p0) = maximize_on_target(evaluate, p0; maxeval = 4000, used = () -> count[], leave = (_...) -> false)
    x, code = search(fill(0.5, n))
    @test code in (:SUCCESS, :STALLED)
    @test first(search(fill(0.3, n))).f ≈ x.f atol = 1e-5             # the same maximum from another start
    @test abs(x.δ) <= 1e-6
    # KKT: a step along the gradient, projected back onto the box and δ = 0, goes nowhere. The stiff direction turns an error of
    # 1e-6 in p into one of 1e-2 here.
    @test norm(Uriel.Optimize._onto_target(x.p .+ x.gf, x) .- x.p) < 0.05
    @test any(q -> q <= 0 || q >= 1, x.p)

    # a start that is optimal at its own frequency, every pixel held at a bound, still has to reach the target
    gain = [3.0, 2.0, 1.0, 0.5]
    function linear(p)
        count[] += 1
        Uriel.Optimize._Trial(copy(p), dot(gain, p), complex(sum(p) - 2.5, -1e-6), 0.0, copy(gain), ones(4))
    end
    for p0 in ([1.0, 1, 0, 0], zeros(4), ones(4)), stay in (false, true)
        count[] = 0
        x, code = maximize_on_target(linear, p0; maxeval = 200, used = () -> count[], stay, leave = (_...) -> false)
        @test code == :SUCCESS && x.p ≈ [1, 1, 0.5, 0]
    end

    # of two designs the better one is that with the higher LDOS at the target, not at its own resonance
    trial(f, δ) = Uriel.Optimize._Trial([0.5], f, complex(δ, -1.0), 0.0, [0.0], [0.0])
    @test Uriel.Optimize._score(trial(1.0, 0.0)) > Uriel.Optimize._score(trial(1.5, 1.0))
    @test Uriel.Optimize._score(trial(1.0, 0.0)) > Uriel.Optimize._score(trial(9.0, 1.1))     # off target
end

@testset "optimize_gray (1D)" begin
    g = Grid(3.0; resolution = 20)
    d = DesignRegion(g, box_mask(g, 3.0); ε_min = 1, ε_max = 12)
    c = CavityProblem(g, d, point_source(g, center(g)), 2π)
    p0 = 0.4 .+ 0.2rand(MersenneTwister(3), length(d))
    r = optimize_gray(c, p0; maxeval = 400)
    @test r isa CavityResult
    @test r.evaluations <= 400
    @test abs(real(r.resonance.ω) - 2π) <= -imag(r.resonance.ω)   # the target lies within the linewidth
    @test r.value > 100 * ldos(c.physics, permittivity(d, p0), 2π, c.source) / c.ldos_scale
    @test length(r.history.value) == length(r.history.ω₀)
end

@testset "optimize_binary goes on when no pixel moves the resonance" begin
    # so coarse that no pixel of the binary design holds an interface: every gradient is exactly zero there
    g = Grid((1.0, 1.0, 1.0); resolution = 5, dpml = 0.4)
    physics = Maxwell3D(g; ω_pml = 2π)
    d = DesignRegion(
        g,
        box_mask(g, (0.5, 0.5, 0.5));
        ε_max = 6 + 1e-4im,
        filter_radius = 0.2,
        projection = TanhProjection(8.0),
        symmetry = (:mirror_x, :mirror_y, :mirror_z),
    )
    c = CavityProblem(physics, d, dipole_source(physics, center(g), 3), 2π)
    r = optimize_binary(c, range(0.4, 0.6; length = length(d)); maxeval = 30)
    @test isfinite(r.value) && all(isfinite, r.p)
    @test Uriel.Optimize._multiplier([1.0, 2.0], [0.0, 0.0], [0.5, 1.0]) == 0
end

@testset "optimize_binary (2D)" begin
    g2 = Grid((1.6, 1.6); resolution = 10)
    d2 = DesignRegion(g2, box_mask(g2, (1.0, 1.0)); ε_max = 12, filter_radius = 0.15, projection = TanhProjection(4.0))
    c2 = CavityProblem(g2, d2, point_source(g2, center(g2)), ω)
    p2 = 0.4 .+ 0.2rand(MersenneTwister(4), length(d2))
    cb = Uriel.Optimize._binary(c2)
    r = optimize_binary(c2, p2; maxeval = 200)
    # the result is the exact-step (subpixel) design, not the tanh-projected one
    @test vec(r.ε) ≈ permittivity(Uriel.Optimize._binary(c2).design, r.p)
    @test !(vec(r.ε) ≈ permittivity(d2, r.p))
    @test abs(real(r.resonance.ω) - ω) <= -imag(r.resonance.ω)
    # the first design is seen at the β given in the design
    first_stage = Uriel.Optimize._sharpened(c2, 4.0)
    @test r.history.value[1] ≈ optimize_gray(first_stage, p2; maxeval = 1).history.value[1]
    # continued with β = ∞ from the start, a binary design is not made gray again
    binary = CavityProblem(g2, Uriel.Design.with_projection(d2, TanhProjection(Inf)), c2.source, ω)
    @test optimize_binary(binary, r.p; maxeval = 20).value >= 0.99 * r.value
    # where one run ends is chaotic (over 40 seeds the gain on the binary start spans 0.6× to
    # above 1000×, median 160–175×), so the median over several seeds is tested
    gains = map(1:9) do seed
        p = 0.4 .+ 0.2rand(MersenneTwister(seed), length(d2))
        L = ldos(cb.physics, permittivity(cb.design, p), ω, cb.source) / cb.ldos_scale
        optimize_binary(c2, p; maxeval = 200).value / L
    end
    @test sort(gains)[5] > 20
end

@testset "input that has no meaning is refused" begin
    grid = Grid(2.0)
    mask, source = box_mask(grid, 1.0), point_source(grid, center(grid))
    region(; kw...) = DesignRegion(grid, mask; kw...)
    for frequency in (0.0, -ω, NaN, Inf)
        @test_throws ArgumentError CavityProblem(grid, region(), source, frequency)
    end
    @test_throws ArgumentError CavityProblem(ScalarHelmholtz(grid; ω_pml = ω), region(), source, -ω)
    @test_throws ArgumentError CavityProblem(grid, region(), zero(source), ω)
    @test_throws ArgumentError CavityProblem(grid, region(), source .* NaN, ω)
    for filter_radius in (-0.1, NaN, Inf)
        @test_throws ArgumentError region(; filter_radius)
    end
    for metal in (region(; ε_max = -10 + 1im), region(; ε_min = -10 + 1im))
        problem = CavityProblem(grid, metal, source, ω)
        @test_throws "metals" optimize_gray(problem, fill(0.5, length(metal)))
    end
    for β in (0, -3, NaN)
        @test_throws ArgumentError TanhProjection(β)
        @test_throws ArgumentError SubpixelProjection(β)
    end
    @test_throws "overlap" region(; fixed_solid = box_mask(grid, 0.5), fixed_void = box_mask(grid, 0.3))
    @test_throws "finite" optimize_gray(CavityProblem(grid, region(), source, ω), fill(NaN, length(region())))
    # ε = 12 would act as a metal
    coarse = Grid(3.0; resolution = 6)
    @test_throws "too coarse" CavityProblem(
        coarse,
        DesignRegion(coarse, box_mask(coarse, 2.0)),
        point_source(coarse, center(coarse)),
        ω,
    )
    @test_logs (:warn, r"ω_pml") match_mode = :any CavityProblem(
        ScalarHelmholtz(grid; ω_pml = 3ω),
        region(; ε_max = 2),
        source,
        ω,
    )
end

@testset "the phase of the source" begin
    g = CylindricalGrid(0.6, 1.0; resolution = 16)
    physics = Maxwell3D(g; ω_pml = ω)
    d = DesignRegion(g, cylinder_mask(g, 0.45, 0.6); ε_max = 9)
    b, p = dipole_source(physics, (0, 0.5), 3), rand(MersenneTwister(1), length(d))
    function pole(b)
        c = CavityProblem(physics, d, b, ω)
        source_pole(c.physics, material(c.physics, d, p), ω, c.source; c.near_field)[1]
    end
    @test pole(im .* b) ≈ pole(b) rtol = 1e-10
    @test pole(cis(0.7) .* b) ≈ pole(b) rtol = 1e-10
    square = Grid((1.5, 1.5); resolution = 10)
    waves = Elasticity2D(square; ω_pml = ω, modulus = (one, zero), density = (identity, one))
    force(direction) = point_force(square, center(square), direction)
    region = DesignRegion(square, box_mask(square, (0.8, 0.8)))
    @test_throws "in phase" CavityProblem(waves, region, force((1, 0)) .+ im .* force((0, 1)), ω)
end

@testset "a run that ends off target says so" begin
    g = Grid(3.0; resolution = 20)
    d = DesignRegion(g, box_mask(g, 2.0); ε_max = 12, filter_radius = 0.1, projection = TanhProjection(1))
    c = CavityProblem(g, d, point_source(g, center(g)), ω)
    off_target(r) = abs(real(r.resonance.ω) - ω) > -imag(r.resonance.ω)
    solid, uniform =
        optimize_binary(c, ones(length(d)); maxeval = 100), optimize_gray(c, fill(0.5, length(d)); maxeval = 100)
    @test off_target(solid) && solid.return_code == :OFF_TARGET
    @test !off_target(uniform) && uniform.return_code != :OFF_TARGET
end

@testset "a failed run reports a mode near the target, not a static field" begin
    g = Grid((0.8, 0.8, 0.8); resolution = 8, dpml = 0.4)
    physics = Maxwell3D(g; ω_pml = ω)
    d = DesignRegion(g, box_mask(g, 0.41); ε_max = 4)
    c = CavityProblem(physics, d, dipole_source(physics, center(g), 3), ω)
    # a pole that grows in time, as the fit of a poor design can
    r = Uriel.Optimize._report(c, fill(0.5, length(d)), (value = [1.0], ω₀ = [ω + 2.75im]), :STALLED, 1, ω + 2.75im)
    @test abs(r.resonance.ω - ω) < ω / 2 && 0 < r.value < 100
end

@testset "a material field that falls from 1 to 0" begin
    g = Grid((1.2, 1.2); resolution = 10)
    waves = Elasticity2D(g; ω_pml = ω, modulus = (e -> 1.1 - e, e -> -one(e)), density = (e -> 1.1 - e, e -> -one(e)))
    d = DesignRegion(g, box_mask(g, 0.7); ε_background = 1, ε_min = 1, ε_max = 0, filter_radius = 0.2)
    c = CavityProblem(waves, d, point_force(g, center(g), (1, 0)), ω)
    @test optimize_gray(c, fill(0.5, length(d)); maxeval = 5).value > 0
end
