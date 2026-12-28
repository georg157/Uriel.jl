"""
    conic_filter_matrix(grid, mask, radius, nodes = 1:count(mask)) -> SparseMatrixCSC

Row-normalized conic ("hat") filter `w(r) = max(0, 1 − r/radius)` coupling design nodes
within `radius` of each other. Rows are normalized over in-mask neighbors only, so the
filter neither wraps around nor leaks into fixed regions. On a grid with a radius each node weighs with the volume of its cell.
`nodes` selects the design nodes whose filtered values are wanted, one row each.
"""
function conic_filter_matrix(g::Grid{N}, mask::AbstractArray{Bool}, radius::Real, nodes = 1:count(mask)) where {N}
    idx = findall(vec(mask))
    x, volume = _positions(g)[idx], _volume_factor(g)[idx]
    # The node of a radial or cylindrical grid stands for a ring, so its weight is the mean over points around that ring: its design is
    # filtered like the same design on a grid with every angle
    weight = !_rings(g) ? _cone : (p, q, radius) -> _mean_cone(p, q, radius, ceil(Int, 8π * q[1] / g.h[1]))
    W = _filter_weights(weight, x, volume, Float64(radius), nodes)
    Diagonal(1 ./ vec(sum(W; dims = 2))) * W
end

# weight(x_i, x_j) × volume_j for the points within `radius` of each other, sorted into bins of that size: a point sees only its own bin
# and those around it
function _filter_weights(weight, x::Vector{NTuple{D, Float64}}, volume, radius, nodes) where {D}
    bin(p) = floor.(Int, p ./ radius)
    bins = Dict{NTuple{D, Int}, Vector{Int}}()
    foreach(j -> push!(get!(bins, bin(x[j]), Int[]), j), eachindex(x))
    rows, cols, vals = Int[], Int[], Float64[]
    for (i, node) in enumerate(nodes), o in CartesianIndices(ntuple(_ -> -1:1, Val(D)))
        for j in get(bins, bin(x[node]) .+ Tuple(o), ())
            w = weight(x[node], x[j], radius)
            w > 0 || continue
            push!(rows, i)
            push!(cols, j)
            push!(vals, w * volume[j])
        end
    end
    sparse(rows, cols, vals, length(nodes), length(x))
end
_cone(p, q, radius) = max(0.0, 1 - sqrt(sum(abs2.(p .- q))) / radius)
# the mean of the cone at p over m points of the ring through q
function _mean_cone(p, q, radius, m)
    total = _cone(p, q, radius)
    for k in 1:(m ÷ 2)
        sine, cosine = sincospi(2k / m)
        w = _cone(p, (q[1] * cosine, q[1] * sine, q[3:end]...), radius)
        w > 0 || break                             # farther around the ring is farther away
        total += 2k == m ? w : 2w
    end
    total / m
end
