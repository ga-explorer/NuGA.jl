# States that are subspaces, or subspaces with a velocity.

"""
    SubspaceStates(space, dimension)

Subspaces of one dimension in a space with a positive definite metric.

A change is a tangent bivector. Its coordinates are the angles from each vector of an orthonormal basis of the subspace to each vector of an orthonormal
basis of the complement. The bases belong to the blade object, so two covariances can be compared only for the same blade. See
[`change_bivector`](@ref), [`change_coordinates`](@ref) and [`aligned`](@ref).
"""
struct SubspaceStates{S<:Space,F} <: StateSpace
    space::S
    k::Int
    n::Int
    factor::F       # its coordinates F x have the Euclidean metric
end
function SubspaceStates(space::Space, k::Integer)
    n = dimensions(space)
    0 < k < n || throw(ArgumentError("the subspace must have a dimension between 0 and the dimension of the space"))
    return SubspaceStates(space, Int(k), n, euclidean_factor(space))
end
dimension(s::SubspaceStates) = s.k * (s.n - s.k)
check_state(s::SubspaceStates, x) = grade(x) == s.k && weight(x) != 0 ? x : throw(ArgumentError("expected a subspace of dimension $(s.k)"))

# An orthonormal basis, one of the complement, and the sign of the orientation
function bases_of(s::SubspaceStates, x)
    q, _, sign = flat_basis(s.factor, constant_blade(x, 0))
    return q, (qr(q).Q*eye(s.n))[:, s.k+1:s.n], sign
end
from_coordinates(s::SubspaceStates, d) = permutedims(reshape(d, s.k, s.n - s.k))
to_coordinates(m) = vec(permutedims(m))
# The matrices of the tangent bivectors whose coordinates are the columns of a matrix
function tangent_generators(s::SubspaceStates, x, rates)
    q, across, _ = bases_of(s, x)
    return [twice_skew(across * from_coordinates(s, d) * q') for d in eachcol(rates)]
end
function read_tangent_generators(s::SubspaceStates, x, ws)
    q, across, _ = bases_of(s, x)
    return reduce(hcat, [to_coordinates(across' * w * q) for w in ws]; init = zeros(dimension(s), 0))
end
plain_generator(s::SubspaceStates, b) = s.factor === nothing ? Matrix(coefficients_matrix(b)) : s.factor * coefficients_matrix(b) * s.factor'
generator_with_rates(s::SubspaceStates, b::BivectorTangent, count) = flat_generator(s.factor, b)
generator_with_rates(s::SubspaceStates, b, count) = (w = plain_generator(s, b); (w, [zero(w) for _ in 1:count]))

"""The tangent bivector at a blade with these coordinates."""
change_bivector(s::SubspaceStates, x, d) = value(flat_bivector(s.space, s.factor, tangent_generators(s, x, reshape(d, :, 1))[1], Matrix{Float64}[]))
"""The coordinates of the tangent part of a bivector at a blade."""
change_coordinates(s::SubspaceStates, x, b) = vec(read_tangent_generators(s, x, [plain_generator(s, b)]))

move(s::SubspaceStates, x::Subspace, change) = geodesic_exponential(x, change_bivector(s, x, change))
difference(s::SubspaceStates, x, y) = change_coordinates(s, x, geodesic_logarithm(x, y))
function with_rates(s::SubspaceStates, x, rates)
    q, _, _ = bases_of(s, x)
    n = [w * q for w in tangent_generators(s, x, rates)]
    if s.factor !== nothing
        # The basis is F⁻¹ q r with the triangular matrix r of the change of basis.
        b = basis_matrix(x)
        r = q' * s.factor * b
        n = [(m = s.factor \ (m * r); m - b * (b' * m)) for m in n]
    end
    return SubspaceTangent(x, zeros(length(n)), n)
end
read_rates(::SubspaceStates, x) = x, nothing
function read_rates(s::SubspaceStates, x::SubspaceTangent)
    _, n, _ = flat_basis(s.factor, x)
    _, across, _ = bases_of(s, x.value)
    return x.value, reduce(hcat, [to_coordinates(across' * m) for m in n]; init = zeros(dimension(s), 0))
end
directed(s::SubspaceStates, x, change, rates) =
    flat_bivector(s.space, s.factor, tangent_generators(s, x, reshape(change, :, 1))[1], tangent_generators(s, x, rates))
move_derivative(s::SubspaceStates, x, change) = read_rates(s, geodesic_exponential(x, directed(s, x, change, eye(dimension(s)))))[2]
"""The blade, or the blade with rates, with the orientation of a reference blade."""
function aligned(s::SubspaceStates, x, reference)
    (q, _, sign), (q2, _, sign2) = bases_of(s, reference), bases_of(s, x isa SubspaceTangent ? x.value : x)
    return det(q' * q2) * sign * sign2 >= 0 ? x : -x
end
"""The matrix that takes the coordinates at a blade x to those at another blade y of the same subspace."""
frame_change(s::SubspaceStates, x, y) = ((q, across, _) = bases_of(s, x); (q2, across2, _) = bases_of(s, y); kron(across2' * across, q2' * q))
move_derivative_at(s::SubspaceStates, x, change, stop) = frame_change(s, move(s, x, change), stop) * move_derivative(s, x, change)
# The rates of a tangent bivector relative to the bases, which turn with the subspace
turned_rates(s::SubspaceStates, x, w, dw, turns) = read_tangent_generators(s, x, [d - (t * w - w * t) for (d, t) in zip(dw, turns)])
function start_derivative(s::SubspaceStates, x, change)
    one = eye(dimension(s))
    w, dw = generator_with_rates(s, geodesic_logarithm(with_rates(s, x, one), move(s, x, change)), dimension(s))
    return turned_rates(s, x, w, dw, tangent_generators(s, x, one))
end

"""
    SubspaceMotionStates(space, dimension)

A subspace and the velocity with which it turns, as a pair of a blade and a tangent bivector.

Both parts of a change have the coordinates of [`SubspaceStates`](@ref). The velocity follows the subspace by parallel transport.
"""
struct SubspaceMotionStates{S<:SubspaceStates} <: StateSpace
    subspaces::S
end
SubspaceMotionStates(space::Space, k::Integer) = SubspaceMotionStates(SubspaceStates(space, k))
dimension(s::SubspaceMotionStates) = 2dimension(s.subspaces)
check_state(s::SubspaceMotionStates, (blade, velocity)) =
    (p = s.subspaces; (check_state(p, blade), change_bivector(p, blade, change_coordinates(p, blade, velocity))))
halves(s::SubspaceMotionStates, x::AbstractVector) = (k = dimension(s.subspaces); (x[1:k], x[k+1:end]))
halves(s::SubspaceMotionStates, x::AbstractMatrix) = (k = dimension(s.subspaces); (x[1:k, :], x[k+1:end, :]))
function move(s::SubspaceMotionStates, (blade, velocity)::Tuple, change)
    p, (d, u) = s.subspaces, halves(s, change)
    way = change_bivector(p, blade, d)
    stop = geodesic_exponential(blade, way)
    turned = parallel_transport(blade, way, velocity + change_bivector(p, blade, u))
    return stop, change_bivector(p, stop, change_coordinates(p, stop, turned))
end
function difference(s::SubspaceMotionStates, (blade, velocity), (blade2, velocity2))
    p = s.subspaces
    back = parallel_transport(blade2, geodesic_logarithm(blade2, blade), velocity2)
    return [difference(p, blade, blade2); change_coordinates(p, blade, back) - change_coordinates(p, blade, velocity)]
end
function with_rates(s::SubspaceMotionStates, (blade, velocity), rates)
    p, (d, u) = s.subspaces, halves(s, rates)
    w = plain_generator(p, velocity)
    dw = [m + t * w - w * t for (m, t) in zip(tangent_generators(p, blade, u), tangent_generators(p, blade, d))]
    return with_rates(p, blade, d), flat_bivector(p.space, p.factor, w, dw)
end
function read_rates(s::SubspaceMotionStates, (blade, velocity))
    i = findfirst(x -> x isa Union{SubspaceTangent,BivectorTangent}, (blade, velocity))
    i === nothing && return (blade, velocity), nothing
    p, count = s.subspaces, direction_count((blade, velocity)[i])
    x, d = read_rates(p, blade)
    d = something(d, zeros(dimension(p), count))
    w, dw = generator_with_rates(p, velocity, count)
    return (x, velocity isa BivectorTangent ? velocity.value : velocity), [d; turned_rates(p, x, w, dw, tangent_generators(p, x, d))]
end
function move_derivative(s::SubspaceMotionStates, (blade, velocity), change)
    p, (d, u), (one, other) = s.subspaces, halves(s, change), halves(s, eye(dimension(s)))
    way, more = directed(p, blade, d, one), directed(p, blade, u, other)
    return read_rates(s, (geodesic_exponential(blade, way), parallel_transport(blade, way, more + velocity)))[2]
end
move_derivative_at(s::SubspaceMotionStates, x, change, stop) =
    kron(eye(2), frame_change(s.subspaces, move(s.subspaces, x[1], halves(s, change)[1]), stop[1])) * move_derivative(s, x, change)
function start_derivative(s::SubspaceMotionStates, (blade, velocity), change)
    p, k = s.subspaces, dimension(s.subspaces)
    stop, velocity2 = move(s, (blade, velocity), change)
    one = eye(k)
    back = parallel_transport(stop, geodesic_logarithm(stop, with_rates(p, blade, one)), velocity2)
    w, dw = generator_with_rates(p, back, k)
    return [start_derivative(p, blade, halves(s, change)[1]) zeros(k, k); turned_rates(p, blade, w, dw, tangent_generators(p, blade, one)) -one]
end

"""
    ProductStates(parts...)

Several states together, as a tuple.
"""
struct ProductStates{P<:Tuple} <: StateSpace
    parts::P
    ranges::Vector{UnitRange{Int}}
end
function ProductStates(parts::StateSpace...)
    ends = cumsum([0; collect(dimension.(parts))])
    return ProductStates(parts, [ends[i]+1:ends[i+1] for i in eachindex(parts)])
end
dimension(s::ProductStates) = sum(dimension, s.parts; init = 0)
each_part(f, s::ProductStates, xs...) = ntuple(i -> f(s.parts[i], s.ranges[i], (x[i] for x in xs)...), length(s.parts))
joined_blocks(blocks) = isempty(blocks) ? zeros(0, 0) : cat(blocks...; dims = (1, 2))
check_state(s::ProductStates, x) = length(x) == length(s.parts) ? each_part((p, _, y) -> check_state(p, y), s, x) :
                                   throw(ArgumentError("expected $(length(s.parts)) states"))
move(s::ProductStates, x::Tuple, change) = each_part((p, r, y) -> move(p, y, change[r]), s, x)
difference(s::ProductStates, x, y) = reduce(vcat, each_part((p, _, a, b) -> difference(p, a, b), s, x, y); init = Float64[])
with_rates(s::ProductStates, x, rates) = each_part((p, r, y) -> with_rates(p, y, rates[r, :]), s, x)
function read_rates(s::ProductStates, x)
    pairs = each_part((p, _, y) -> read_rates(p, y), s, x)
    i = findfirst(p -> p[2] !== nothing, pairs)
    i === nothing && return first.(pairs), nothing
    count = Base.size(pairs[i][2], 2)
    return first.(pairs), reduce(vcat, [r === nothing ? zeros(dimension(p), count) : r for (p, (_, r)) in zip(s.parts, pairs)])
end
move_derivative(s::ProductStates, x, change) = joined_blocks(each_part((p, r, y) -> move_derivative(p, y, change[r]), s, x))
move_derivative_at(s::ProductStates, x, change, stop) = joined_blocks(each_part((p, r, y, z) -> move_derivative_at(p, y, change[r], z), s, x, stop))
start_derivative(s::ProductStates, x, change) = joined_blocks(each_part((p, r, y) -> start_derivative(p, y, change[r]), s, x))
