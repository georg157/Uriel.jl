# Full-vector 3D Maxwell on a Yee grid with a uniaxial PML: 3D photonic cavities.
#
#   ∇ × ∇ × E − ω² ε E = b        (c = μ₀ = 1, e^{-iωt};  b = iωJ up to normalization)
#
# Unknowns: the three E components on the edges of the grid's node lattice (E_x at
# (i+½, j, k), etc.), with PEC walls one spacing beyond the outermost nodes, behind the PML.
# The PML is the stretched-coordinate one (∂_w → s_w⁻¹∂_w, s_w = 1 + iσ(w)/ω_pml) written
# as anisotropic material tensors (UPML), ε̃ = εΛ and μ̃ = Λ with Λ = diag(s_y s_z/s_x,
# s_x s_z/s_y, s_x s_y/s_z), so that
#
#   K = Cᵀ diag(μ̃⁻¹) C,    M(ε) = diag(Λ ⋅ ε_edge),
#
# with C the plain (unstretched) Yee curl from edges to faces: both complex symmetric by
# construction.
#
# The material `ε` comes in two forms:
# - one value per grid node, as in the scalar physics. Each edge uses the mean of its two nodes.
# - [ε_edges; T_yz; T_xz; T_xy], the permittivity tensor ⟨ε⟩ − T of `surface_average`: its diagonal on the edges and the rest
#   on the nodes. M = √Λ (diag(ε_edges) − Σ_{a≠b} R_aᵀ diag(T_ab) R_b) √Λ, where R_a averages the two edges of
#   component a at a node. The edges T couples are coupled by K already. `CavityProblem` uses this form.

# The curl-curl operator has a large null space (static gradient fields at ω = 0), far from any optical ω, so it does not affect driven solves or
# resonances near ω.
const _MaxwellMatrices = Union{Nothing, Tuple{SparseMatrixCSC{ComplexF64, Int}, LinearMatrix}}

"""
    Maxwell3D(grid; ω_pml, correct_wave_speed=true)

Full-vector Maxwell equations in 3D, `∇×∇×E − ω²ε(x)E = b`, on a Yee grid. Its sources are electric dipoles, see
[`dipole_source`](@ref).

- `ω_pml`: frequency at which the PML and the wave speed are evaluated, normally the target frequency.
- `correct_wave_speed`: compensate the wave speed on the grid, as in [`ScalarHelmholtz`](@ref).

A design's surfaces use the average of `ε` that fits the direction of the field: `⟨ε⟩` along a surface and `1/⟨1/ε⟩`
across it. An array `ε` given directly has no surfaces: each edge takes the mean of its two nodes.
"""
struct Maxwell3D{N} <: AbstractResonanceProblem
    grid::Grid{N}                             # N = 3, or 2 for a CylindricalGrid (maxwell_cylindrical.jl)
    ω_pml::Float64
    curl::SparseMatrixCSC{Float64, Int}       # curl: H faces × E edges
    μinv::Vector{ComplexF64}                  # UPML 1/Λ on the H faces
    average::SparseMatrixCSC{Float64, Int}    # edges × nodes
    Λ::Vector{ComplexF64}                     # UPML factor of each edge
    wave_speed_constant::Float64              # c of the wave-speed correction ε(1 − cε); 0: uncorrected
    # K = Cᵀdiag(μinv)C and the map of M, formed on first use: a symmetry-reduced
    # problem never keeps them on the full grid (they are several times larger than C)
    cache::Base.RefValue{_MaxwellMatrices}
end

# f(s, c) at each component c of E (`along`: on the links along c) or of curl E (half a step along the other axes), with s the
# lengths of a unit step there, stretched by the PML
function _on_links(f, g::Grid{3}, ω_pml, along::Bool)
    lattice(a, c) = [_stretched(g, a, i, ω_pml) for i in ((a == c) == along ? (0:g.n[a]) .+ 0.5 : 1:g.n[a])]
    at(c) = Iterators.product(ntuple(a -> lattice(a, c), 3)...)
    reduce(vcat, [ComplexF64[f(g.scales(first.(q)) .* last.(q), c) for q in at(c)][:] for c in 1:3])
end

# The plain Yee curl, edges → faces: (curl E)_h = ±∂_w E_e for the three different axes h, w, e
function _yee_curl(g::Grid{3})
    block(h, e) =
        if h == e
            spzeros(prod(g.n .+ ((1, 2, 3) .!= h)), prod(g.n .+ ((1, 2, 3) .== e)))
        else
            w = 6 - h - e
            (mod(w - h, 3) == 1 ? 1 : -1) * _along(_difference(g, w), w, g.n .+ ((1, 2, 3) .== e))
        end
    reduce(vcat, [reduce(hcat, [block(h, e) for e in 1:3]) for h in 1:3])
end

function Maxwell3D(g::Grid{3}; ω_pml::Real, correct_wave_speed::Bool = true)
    all(==(:pml), g.edges) || throw(ArgumentError("Maxwell3D needs :pml at every edge in coordinates of your own"))
    _cartesian(g) || _check_pml(g, ω_pml)
    # with V = Πs: V/s_c² for ε and s_c²/V for the curl, for unknowns that are E_c times the length of a step
    Λ = _on_links((s, c) -> prod(s) / s[c]^2, g, ω_pml, true)
    μinv = _on_links((s, c) -> s[c]^2 / prod(s), g, ω_pml, false)
    average = reduce(vcat, [_along(_link_average(g.n[c]), c, g.n) for c in 1:3])
    c = correct_wave_speed ? _wave_speed_constant(g, ω_pml) : 0.0
    Maxwell3D{3}(g, Float64(ω_pml), _yee_curl(g), μinv, average, Λ, c, Ref{_MaxwellMatrices}(nothing))
end

_has_static_fields(::Maxwell3D) = true
# (K, M's map) on their common pattern. θ = [ε_edges; T_yz; T_xz; T_xy], or [ε_edges; T_rz] on a cylindrical grid
_n_tensor_entries(p::Maxwell3D{N}) where {N} = length(_axis_pairs(Val(N))) * length(p.grid)
# With `P`, those of `P * x`: PᵀKP and PᵀMP, without forming the full ones, which are several times larger.
function _matrices_uncached(p::Maxwell3D{D}, P = sparse(1.0I, system_size(p), system_size(p))) where {D}
    n, N = system_size(p), length(p.grid)
    orbit, sign = _orbits(P)
    coef = findall(>(0), orbit)
    rows, vals = orbit[coef], p.Λ[coef]
    cols = copy(rows)
    q = sqrt.(p.Λ)
    nodes = sparse(transpose(p.average))
    edges = zeros(Int, 2, 3, N)                              # the two edges of each component at a node
    last_edge = _last_links(p.grid)
    for e in 1:n, k in nzrange(nodes, e)
        I, c = rowvals(nodes)[k], searchsortedfirst(last_edge, e)
        edges[edges[1, c, I] == 0 ? 1 : 2, c, I] = e
    end
    for (k, (a, b)) in enumerate(_axis_pairs(Val(D))), I in 1:N
        for (c, c′) in ((a, b), (b, a)), i in view(edges, :, c, I), j in view(edges, :, c′, I)
            (orbit[i] == 0 || orbit[j] == 0) && continue
            push!(rows, orbit[i])
            push!(cols, orbit[j])
            push!(coef, n + (k - 1) * N + I)
            push!(vals, -sign[i] * sign[j] * q[i] * q[j] / 4)
        end
    end
    curl = p.curl * P
    K = SparseMatrixCSC{ComplexF64, Int}(transpose(curl) * spdiagm(0 => p.μinv) * curl)
    M = LinearMatrix(size(P, 2), rows, cols, coef, vals, n + _n_tensor_entries(p); also = K)
    _on_pattern(K, M.pattern), M
end
function _matrices(p::Maxwell3D)
    c = p.cache[]
    c === nothing || return c
    p.cache[] = _matrices_uncached(p)
end

parameter_length(p::Maxwell3D) = length(p.grid)
system_size(p::Maxwell3D) = size(p.curl, 2)
_wave_speed_constant(p::Maxwell3D) = p.wave_speed_constant
fixed_stiffness(::Maxwell3D) = true
stiffness(p::Maxwell3D, ε) = _matrices(p)[1]
_linear_mass(p::Maxwell3D) = _matrices(p)[2]
_mass_coefficients(p::Maxwell3D, ε) =
    _on_nodes(p, ε) ? [_compensated.(p.average * vec(ε), p.wave_speed_constant); zeros(_n_tensor_entries(p))] : ε
function _mass_coefficients_vjp(p::Maxwell3D, ε, g)
    _on_nodes(p, ε) || return g
    slope = _compensated_slope.(p.average * vec(ε), p.wave_speed_constant)
    transpose(p.average) * (slope .* g[1:system_size(p)])
end
# Spread multilinearly over the nearest edges of that component: the weights sum to 1, and a source at the center of a
# symmetric grid stays symmetric.
"""
    dipole_source(physics::Maxwell3D, point, axis) -> Vector

Unit electric point dipole at `point`, polarized along `axis` (1, 2 or 3 for x, y or z). Its LDOS is the
electric LDOS of that polarization.
"""
function dipole_source(prob::Maxwell3D{3}, point, axis::Integer)
    1 <= axis <= 3 || throw(ArgumentError("axis must be 1, 2 or 3"))
    g = prob.grid
    dims, x = ntuple(a -> g.n[a] + (a == axis), 3), _point(g, point)
    # position in index units of that component's lattice (half nodes along `axis`)
    t = ntuple(a -> _node_number(g, a, x[a]; links = a == axis), 3)
    w = _spread(t, dims)
    if !_even(g)                 # unknowns are √V E, as in `_per_volume!`; V is the volume around an edge
        width(a, i) = a == axis ? _link_length(g, a, i - 1) : _cell_width(g, a, i)
        w ./= [sqrt(prod(width(a, I[a]) / g.h[a] for a in 1:3)) for I in CartesianIndices(w)]
    end
    if !_cartesian(g)            # unknowns are s E, s the length of a step
        at(a, i) = _from_wall(g, a, i - (a == axis) / 2) - g.pml[a]
        w ./= [real(g.scales(ntuple(a -> at(a, I[a]), 3))[axis]) for I in CartesianIndices(w)]
    end
    b = zeros(ComplexF64, system_size(prob))
    b[(1:length(w)) .+ (0, _last_links(g)...)[axis]] = w
    b
end

# E along axis c sits on the links along c, halfway between two nodes
function _unknowns(physics::Maxwell3D{3})
    g = physics.grid
    _cartesian(g) || return nothing              # components along curved axes: solved on the whole grid
    along(a, c) = _from_wall(g, a, (1:(g.n[a] + (a == c))) .- (a == c) / 2) .- _from_wall(g, a, (g.n[a] + 1) / 2)
    points = [vec(collect(Iterators.product(ntuple(a -> along(a, c), 3)...))) for c in 1:3]
    reduce(vcat, points), reduce(vcat, fill.(1:3, length.(points)))
end

_source_nodes(physics::Maxwell3D, b) = transpose(physics.average) * abs.(b)
