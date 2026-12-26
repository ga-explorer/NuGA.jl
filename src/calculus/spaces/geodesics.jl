# Geodesics between the subspaces of a space with a positive definite metric, with derivatives.
#
# The direction of a geodesic is a bivector W: the curve exp(tW) A exp(-tW) turns the blade A along the shortest path. Such a bivector is tangent at A,
# which means that each of its planes has one vector in A and one vector orthogonal to A.
#
# Each function accepts plain objects of the library and tangents. If an argument is a tangent, the result has rates. The functions use the metric of the
# space. slerp and get_karcher_mean of the library use the Euclidean metric of the coordinates, and so do their derivatives here.

const RIGHT_ANGLE = 1e-10
sinc1(x) = x == 0 ? 1.0 : sin(x) / x
angle_ratio(s, c) = s > 0 ? atan(s, c) / s : 1.0

# The matrix H with QᵀH = 0 for which the rotation by W = H Qᵀ - Q Hᵀ takes span Q to span Q₂
struct GeodesicLogarithm
    q::Matrix{Float64}
    q2::Matrix{Float64}
    matrix::Matrix{Float64}
    is_same_orientation::Bool
end
function GeodesicLogarithm(q, q2)
    isempty(q) && return GeodesicLogarithm(q, q2, zero(q), true)
    f = svd(q' * q2)
    f.S[end] <= RIGHT_ANGLE && throw(ArgumentError("A principal angle is a right angle, so the shortest geodesic is not unique."))
    across = q2 * f.V - q * f.U .* f.S'
    h = across .* [angle_ratio(norm(v), c) for (v, c) in zip(eachcol(across), f.S)]' * f.U'
    return GeodesicLogarithm(q, q2, h, det(f.U) * det(f.Vt) > 0)
end
generator(l::GeodesicLogarithm) = twice_skew(l.matrix * l.q')

# The function f of the root of the curvature operator of the geodesic, for matrices x with Qᵀx = 0. In the singular vectors of H the operator acts on the
# symmetric and antisymmetric parts of x. Its eigenvalues are the differences and the sums of the principal angles.
function jacobi(f, l::GeodesicLogarithm, xs)
    n, k = size(l.matrix)
    n * k == 0 && return xs
    d = svd(l.matrix; full = true)
    s = d.S
    return map(xs) do x
        y = d.U' * x * d.V
        top = y[1:k, :]
        both = 0.5 * (top + top')
        d.U * [both .* f.(s .- s') + (top - both) .* f.(s .+ s'); y[k+1:end, :] .* f.(s)'] * d.Vt
    end
end
# The rates of Q₂, turned back along the geodesic to Q
function pull_back(l::GeodesicLogarithm, n2)
    w = generator(l)
    across, back = l.q2' * exp(w) * l.q, exp(-w)
    return [(x = back * n * across; x - l.q * (l.q' * x)) for n in n2]
end
# The rates of W when the bases have the rates n1 and n2
function generator_rates(l::GeodesicLogarithm, n1, n2)
    w = generator(l)
    turns = [twice_skew(n * l.q') for n in n1]   # moves Q with the rates n1. The logarithm turns with it.
    rests = [(r = n - t * l.q2; r - l.q2 * (l.q2' * r)) for (n, t) in zip(n2, turns)]
    return [twice_skew(d * l.q' + t * w) for (d, t) in zip(jacobi(x -> 1.0 / sinc1(x), l, pull_back(l, rests)), turns)]
end

# The factor F with FᵀF = M, whose coordinates F x have the Euclidean metric
function euclidean_factor(s::Space)
    flat_metric(s) && return nothing
    is_positive_definite(s) || throw(ArgumentError("The geodesics between subspaces need a positive definite metric."))
    return Matrix(cholesky(Symmetric(metric_matrix(s))).U)
end
# An orthonormal basis, its rates, and the sign of its orientation
flat_basis(::Nothing, a::SubspaceTangent) = basis_matrix(a.value), a.basis_rates, copysign(1.0, weight(a.value))
function flat_basis(factor, a::SubspaceTangent)
    grade(a) == 0 && return flat_basis(nothing, a)
    f = qr(factor * basis_matrix(a.value))
    q, r = Matrix(f.Q), f.R
    n = [factor * n / r for n in a.basis_rates]
    return q, [x - q * (q' * x) for x in n], copysign(1.0, weight(a.value)) * sign(det(r))
end
flat_generator(::Nothing, b::BivectorTangent) = coefficients_matrix(b.value), b.rates
flat_generator(f, b::BivectorTangent) = f * coefficients_matrix(b.value) * f', [f * r * f' for r in b.rates]
from_flat(::Nothing, x) = x
from_flat(f, x) = f \ x / f'
flat_bivector(s, f, w, rates) = BivectorTangent(bivector(s, skew(from_flat(f, w))), [from_flat(f, r) for r in rates])

# P W (1-P) + (1-P) W P for the projection P onto span Q, and its rates
function tangent_part(q, n, w, dw)
    p = q * q'
    half = w * p - p * w * p
    rates = map(zip(n, dw)) do (nk, dwk)
        dp = nk * q' + q * nk'
        rate = dwk * p + w * dp
        twice_skew(rate - p * rate - dp * (w * p))
    end
    return twice_skew(half), rates
end
# Calls f with tangents. If no argument has rates, the tangents have no directions, and the result is a plain object again.
function with_rates(f, xs...)
    i = findfirst(x -> x isa Tangent, xs)
    i === nothing || return f((lift(xs[i], x) for x in xs)...)
    s = base_space(xs[1])
    all(x -> is_same_metric(base_space(x), s), xs) || throw(ArgumentError("The operands belong to spaces with different metrics."))
    like = VectorTangent(s, zeros(dimensions(s)), zeros(dimensions(s), 0))
    return value(f((constant(x, like) for x in xs)...))
end

"""
    tangent_bivector(start, change)

The part of a change that turns the blade `start`, as a bivector that is tangent at `start`. `change` is a bivector. For the
[`QuadraticSubspaceRate`](@ref) of a blade, use `tangent_bivector(rate)`.
"""
tangent_bivector(start::AnySubspace, change::AnyBivector) = with_rates(start, change) do a, b
    f = euclidean_factor(base_space(a))
    q, n, _ = flat_basis(f, a)
    flat_bivector(base_space(a), f, tangent_part(q, n, flat_generator(f, b)...)...)
end
function tangent_bivector(rate::QuadraticSubspaceRate)
    s = base_space(rate.subspace)
    f = euclidean_factor(s)
    q, n, _ = flat_basis(f, SubspaceTangent(rate.subspace, [0.0], [rate.basis_rate]))
    return bivector(s, skew(from_flat(f, twice_skew(n[1] * q'))))
end
"""
    geodesic_logarithm(start, target)

The tangent bivector W at `start` for which `exp(W)` turns the span of `start` to the span of `target`.

The planes of W are the principal planes of the two subspaces, and their angles are the principal angles. The weights have no influence, but both blades
need the same orientation. It is an error at a right angle, where the shortest geodesic is not unique.
"""
geodesic_logarithm(start::AnySubspace, target::AnySubspace) = with_rates(start, target) do a, b
    f = euclidean_factor(base_space(a))
    (q, n, s), (q2, n2, s2) = flat_basis(f, a), flat_basis(f, b)
    size(q) == size(q2) || throw(DimensionMismatch("A geodesic needs two subspaces with the same dimension."))
    l = GeodesicLogarithm(q, q2)
    isempty(q) || l.is_same_orientation == (s == s2) || throw(ArgumentError("The blades have opposite orientations. Use the negative of one of them."))
    flat_bivector(base_space(a), f, generator(l), generator_rates(l, n, n2))
end
"""
    geodesic_exponential(start, direction)

The blade `exp(W) A exp(-W)` at the end of the geodesic from A = `start`. W is the tangent part of `direction`.
"""
geodesic_exponential(start::AnySubspace, direction::AnyBivector) = with_rates((a, b) -> map_subspace(exp(tangent_bivector(a, b)), a), start, direction)
"""
    parallel_transport(start, direction, moved)

The tangent bivector `moved` after its parallel transport along the geodesic `geodesic_exponential(start, tW)` from t = 0 to t = 1.
"""
parallel_transport(start::AnySubspace, direction::AnyBivector, moved::AnyBivector) =
    with_rates((a, b, c) -> map_bivector(exp(tangent_bivector(a, b)), tangent_bivector(a, c)), start, direction, moved)
"""
    sectional_curvature(start, a, b)

The curvature of the manifold of subspaces at the blade `start` in the plane of the tangent bivectors a and b.

The length of a tangent bivector is the root of the sum of the squared angles, so the planes in a space of dimension n have curvatures from 0 to 2, and
the lines have the curvature 1.
"""
sectional_curvature(start::AnySubspace, a::AnyBivector, b::AnyBivector) = with_rates(start, a, b) do start, a, b
    f = euclidean_factor(base_space(start))
    q, n, _ = flat_basis(f, start)
    x, dx = tangent_part(q, n, flat_generator(f, a)...)
    y, dy = tangent_part(q, n, flat_generator(f, b)...)
    size_x, size_y = 0.5 * sum(abs2, x), 0.5 * sum(abs2, y)
    # The curvature does not change if a multiple of a is added to b, so the factor counts as a constant.
    factor = size_x > 0 ? 0.5 * dot(x, y) / size_x : 0.0
    y, dy = y - factor * x, [d - factor * e for (d, e) in zip(dy, dx)]
    size_rest = 0.5 * sum(abs2, y)
    (size_x == 0 || size_y == 0 || size_rest <= 1e-24 * size_y) && throw(ArgumentError("The curvature needs two independent tangent bivectors."))
    bracket = x * y - y * x
    v = 0.5 * sum(abs2, bracket) / (size_x * size_rest)
    rates = [dot(bracket, twice_skew(d * y + x * e)) / (size_x * size_rest) - v * (dot(x, d) / size_x + dot(y, e) / size_rest) for (d, e) in zip(dx, dy)]
    scalar_from_rates(v, rates)
end

# The rates of slerp(a, b, t): the relative rates of the weight and the rates of the basis
function slerp_rates(a, b, t, dt, r::Subspace)
    size_a, size_b = (max(tolerances(base_space(a)).zero, abs(weight(x.value))) for x in (a, b))
    rho = (1.0 - t) * a.weight_rates + t * b.weight_rates + dt * log(size_b / size_a)
    grade(a) == 0 && return rho, a.basis_rates
    q = basis_matrix(a.value)
    l = GeodesicLogarithm(q, basis_matrix(b.value))
    w = generator(l)
    dw = [t * d + x * w for (d, x) in zip(generator_rates(l, a.basis_rates, b.basis_rates), dt)]
    last = exp(t * w)
    v = basis_matrix(r)
    turn = (last * q)' * v
    n = [(d * (last * q) + last * m) * turn for (d, m) in zip(exponential_rates(t * w, dw), a.basis_rates)]
    return rho, [x - v * (v' * x) for x in n]
end
# The rates of get_geodesic_distance(a, b)
function distance_rates(a, b, d)
    d == 0.0 && throw(ArgumentError("The distance has no derivative where it is zero."))
    qa, qb = basis_matrix(a.value), basis_matrix(b.value)
    f = svd(qa' * qb)
    f.S[end] <= RIGHT_ANGLE && throw(ArgumentError("The distance has no derivative where a principal angle is a right angle."))
    total = zeros(direction_count(a))
    for (q, n, own, other) in ((qa, a.basis_rates, f.U, qb * f.V), (qb, b.basis_rates, f.V, qa * f.U))
        across = other - q * own .* f.S'
        across = across .* [angle_ratio(norm(v), c) for (v, c) in zip(eachcol(across), f.S)]'
        total -= [dot(m * own, across) for m in n]
    end
    return total / (d * max(size(qa, 2), size(qb, 2)))
end
# The rates of the Karcher mean of several blades. The sum of the logarithms at the mean stays zero.
function karcher_mean_rates(blades, r::Subspace)
    grade(r) == 0 && return blades[1].weight_rates, blades[1].basis_rates   # the mean of scalars is the first one
    rho = sum(abs(weight(b.value)) * b.weight_rates for b in blades) / sum(abs(weight(b.value)) for b in blades)
    q = basis_matrix(r)
    n, k = size(q)
    k == n && return rho, [zeros(n, k) for _ in rho]
    v = complement_basis(q)
    m = (n - k) * k
    units = [v * reshape(eye(m)[:, i], n - k, k) for i in 1:m]
    matrix, right, balance = zeros(m, m), zeros(m, length(rho)), zeros(n, k)
    coordinates(xs) = reduce(hcat, [vec(v' * x) for x in xs]; init = zeros(m, 0))
    for b in blades
        l = GeodesicLogarithm(q, basis_matrix(b.value))
        balance += l.matrix
        matrix += coordinates(jacobi(x -> cos(x) / sinc1(x), l, units))
        right += coordinates(jacobi(x -> 1.0 / sinc1(x), l, pull_back(l, b.basis_rates)))
    end
    norm(balance) <= 1e-7 * length(blades) || throw(ArgumentError("The iteration for the mean did not converge, so the mean has no derivative."))
    cond(matrix) <= 1e10 || throw(ArgumentError("The mean is not unique, so it has no derivative."))
    x = matrix \ right
    return rho, [v * reshape(x[:, i], n - k, k) for i in axes(x, 2)]
end
