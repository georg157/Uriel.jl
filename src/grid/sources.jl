# Point sources on the grid's nodes.

# Sharing between nodes keeps a source on a symmetry plane symmetric (e.g. at the center of a grid with an even number of
# nodes), so that symmetry reduction applies. The amplitude is not divided by the cell volume, as in the published paper
# code; `CavityProblem` divides the LDOS by that in vacuum.
"""
    point_source(grid, point; amplitude=1) -> Vector

Point source at `point`, given as coordinates or as a `CartesianIndex`. Between nodes, the amplitude is shared
among the surrounding nodes by multilinear interpolation. The point must lie in the box. On a [`PolarGrid`](@ref), `point` is `(r, φ)`.
"""
function point_source(g::Grid{N}, p; amplitude = 1.0) where {N}
    b = zeros(typeof(float(amplitude)), size(g))
    if p isa CartesianIndex
        b[p] = amplitude
        return _per_volume!(vec(b), g)
    end
    p = _point(g, p)
    _check_in_box(g, p)
    b .+= amplitude .* _spread(ntuple(a -> _node_number(g, a, p[a]), N), g.n, g.edges .=== :periodic)
    for axis in findall(==(:center), g.edges)                    # between the first node and the one across the center
        near = 2p[axis] / g.h[axis]
        _rings(g) || near >= 1 || (b = _shared_across(b, g, axis, near))
    end
    _per_volume!(vec(b), g)
end

# The share of a unit source that each point of a lattice of size `n` gets, multilinear in the position `t`, counted in points
function _spread(t, n, periodic = map(_ -> false, n))
    w = zeros(n)
    for corner in Iterators.product(map(_shares, t, n, periodic)...)
        share = prod(last, corner)
        share == 0 || (w[CartesianIndex(first.(corner))] += share)
    end
    w
end
# Along one axis: the two points next to t and their shares, snapped to 0 or ½ when within round-off, so that a point on a node or
# exactly midway gives exact, symmetric weights
function _shares(t, n, periodic = false)
    t = periodic ? t : clamp(t, 1, n)
    i = periodic ? floor(Int, t) : min(floor(Int, t), n - 1)
    f = t - i
    for exact in (0.0, 0.5, 1.0)
        abs(f - exact) < 1e-9 && (f = exact)
    end
    periodic ? ((mod1(i, n), 1 - f), (mod1(i + 1, n), f)) : ((i, 1 - f), (i + 1, f))
end

# `near` is 0 at the center and 1 at the first node. The value at the center is the mean over the first nodes that meet there: all angles
# of a polar grid, two of an elliptic one.
function _shared_across(b, g::Grid, axis, near)
    first_nodes = collect(first(eachslice(CartesianIndices(b); dims = axis)))
    at_center = [g.position(ntuple(a -> a == axis ? 0.0 : coordinates(g)[a][I[a]], ndims(g))) for I in first_nodes]
    shared = near .* b
    for (node, x) in zip(first_nodes, at_center)
        meeting = first_nodes[[hypot((y .- x)...) < 1e-9 for y in at_center]]
        shared[node] += (1 - near) * sum(b[meeting]) / length(meeting)
    end
    shared
end

# Unknowns are √V u, V the volume factor of a node (waves/pml.jl), and the source of amplitude 1 per unit volume is √V/V
_per_volume!(b, g::Grid) = _cartesian(g) && _even(g) ? b : b ./= sqrt.(vec(_volume_factor(g)))
