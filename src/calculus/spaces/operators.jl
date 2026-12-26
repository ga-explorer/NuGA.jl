# Derivatives of functions of vectors, bivectors, blades and similitudes of the quadratic spaces.
#
# The functions given to these operators receive tangents, for which the functions of the library objects are defined. The derivatives are exact up to
# rounding. The cost is polynomial in the dimension.

"""
    SpaceVector(space, x)

A vector together with its space, for the operators that take derivatives by a vector.
"""
struct SpaceVector{S<:Space}
    space::S
    value::Vector{Float64}
    function SpaceVector(s::S, x::AbstractVector{<:Real}) where {S<:Space}
        length(x) == dimensions(s) || throw(DimensionMismatch("The vector needs one entry per dimension."))
        return new{S}(s, x)
    end
end
const SpaceObject = Union{SpaceVector,Bivector,Subspace,Similitude}
"""An object of a quadratic space by which a function can be differentiated, or a tuple of such objects."""
const SpaceVariable = Union{SpaceObject,Tuple{Vararg{SpaceObject}}}

"""
    tangent(x, rates)

The tangent of an object with a list of its rates, one for each direction.

The rates are vectors for a [`SpaceVector`](@ref), bivectors or coefficient matrices for a bivector, [`QuadraticSubspaceRate`](@ref) for a blade, and
[`QuadraticSimilitudeRate`](@ref) for a similitude.
"""
tangent(x::SpaceVector, rates) = VectorTangent(x.space, x.value, collect(rates))
tangent(b::Bivector, rates) = BivectorTangent(b, [coefficients_of(r) for r in rates])
function tangent(a::Subspace, rates)
    all(r -> r.subspace === a, rates) || throw(ArgumentError("The rate belongs to a different blade."))
    return SubspaceTangent(a, [r.relative_weight_rate for r in rates], [r.basis_rate for r in rates])
end
function tangent(f::Similitude, rates)
    all(r -> r.similitude === f, rates) || throw(ArgumentError("The rate belongs to a different similitude."))
    return SimilitudeTangent(f, [r.relative_scale_rate for r in rates], [r.bivector_rate for r in rates])
end
coefficients_of(b::Bivector) = coefficients_matrix(b)
coefficients_of(b::AbstractMatrix) = b

evaluate(f, x::SpaceObject, rates) = f(tangent(x, rates))
function evaluate(f, xs::Tuple, rates)
    all(r -> length(r) == length(xs), rates) || throw(DimensionMismatch("Each variable needs a rate."))
    return f((tangent(x, [r[i] for r in rates]) for (i, x) in enumerate(xs))...)
end

derivative_of(r::Tangent, k::Integer) = derivative(r, k)
derivative_of(r::AbstractVector{<:Real}, ::Integer) = zero(r)
derivative_of(a::Subspace, ::Integer) = QuadraticSubspaceRate(a)
derivative_of(f::Similitude, ::Integer) = QuadraticSimilitudeRate(f)
derivative_of(b::Bivector, ::Integer) = zero_bivector(b.space)
value_of(r::Union{Tangent,Subspace,Similitude,Bivector,AbstractVector{<:Real}}) = value(r)
value(x::Union{Subspace,Similitude,Bivector,AbstractVector{<:Real}}) = x

value_and_differential(f, x::SpaceVariable, rate) = (r = evaluate(f, x, [rate]); (value_of(r), derivative_of(r, 1)))

# coordinates of the rates

"""
    rate_coordinates(rate)

The independent numbers of a rate: the components of a vector, the coefficients of `e_i ∧ e_j` with i < j of a bivector, ρ and the matrix N in an orthonormal
basis of the orthogonal complement for a blade, or σ and `W[i, j]` with i < j for a similitude.
"""
rate_coordinates(x::Real) = [Float64(x)]
rate_coordinates(x::AbstractVector{<:Real}) = Float64.(x)
rate_coordinates(b::Bivector) = skew_coordinates(coefficients_matrix(b))
rate_coordinates(r::QuadraticSubspaceRate) = [r.relative_weight_rate; vec(complement_basis(basis_matrix(r.subspace))' * r.basis_rate)]
rate_coordinates(r::QuadraticSimilitudeRate) = [r.relative_scale_rate; skew_coordinates(r.bivector_rate)]
rate_coordinates(rs::Union{Tuple,AbstractVector}) = reduce(vcat, map(rate_coordinates, collect(rs)))
"""The number of independent coordinates of the rates of an object."""
rate_dimension(x::SpaceVector) = length(x.value)
rate_dimension(b::Bivector) = dimensions(b) * (dimensions(b) - 1) ÷ 2
rate_dimension(a::Subspace) = grade(a) * (space_dimensions(a) - grade(a)) + 1
rate_dimension(f::Similitude) = space_dimensions(f) * (space_dimensions(f) - 1) ÷ 2 + 1
rate_dimension(xs::Tuple) = sum(rate_dimension, xs)
"""
    rate_from_coordinates(x, coordinates)

The rate of the object x with the given [`rate_coordinates`](@ref).
"""
rate_from_coordinates(::SpaceVector, c) = Float64.(c)
rate_from_coordinates(b::Bivector, c) = bivector(b.space, skew_from_coordinates(c, dimensions(b)))
function rate_from_coordinates(a::Subspace, c)
    length(c) == rate_dimension(a) || throw(DimensionMismatch("Expected $(rate_dimension(a)) coordinates, got $(length(c))."))
    v = complement_basis(basis_matrix(a))
    return subspace_rate(a, c[1], v * reshape(c[2:end], size(v, 2), grade(a)))
end
rate_from_coordinates(f::Similitude, c) = similitude_rate(f, c[1], skew_from_coordinates(c[2:end], space_dimensions(f)))
rate_from_coordinates(xs::Tuple, c) = by_parts(rate_from_coordinates, xs, c)
function by_parts(f, xs::Tuple, c)
    ends = cumsum(rate_dimension.(xs))
    return ntuple(i -> f(xs[i], c[(i == 1 ? 1 : ends[i-1] + 1):ends[i]]), length(xs))
end

function along_all(f, x)
    p = rate_dimension(x)
    p > 0 || throw(ArgumentError("The variable has no directions."))
    return evaluate(f, x, [rate_from_coordinates(x, eye(p)[:, j]) for j in 1:p]), p
end
"""
    jacobian(f, x)

For an object x of a quadratic space: the matrix of the differential. Column j has the [`rate_coordinates`](@ref) of the derivative along the rate whose
coordinate j is 1 and whose other coordinates are 0.
"""
jacobian(f, x::SpaceVariable) = ((r, p) = along_all(f, x); reduce(hcat, [rate_coordinates(derivative_of(r, j)) for j in 1:p]))

function reciprocal_metric(s::Space, pairing::Symbol)
    pairing === :euclidean && return eye(dimensions(s))
    pairing === :metric || throw(ArgumentError("The pairing must be :metric or :euclidean."))
    is_degenerate(s) && throw(ArgumentError("A degenerate metric has no reciprocal vectors. Use differential or jacobian, or pass pairing = :euclidean."))
    return metric_matrix_inverse(s)
end
"""
    gradient(f, x; pairing = :metric)

For an object x of a quadratic space, or a tuple of objects: the gradient of a function with real values.

For a vector it is the vector derivative `∂φ`, and for a bivector the derivative `∂φ` by a bivector as in [`derivative`](@ref). Both use the reciprocal
vectors of the metric, or those of the Euclidean metric with `pairing = :euclidean`. For a blade or a similitude it is the rate G for which the derivative
along every rate A is `inner_product(G, A)`. This inner product is Euclidean, so G is the direction of steepest ascent for each metric.
"""
function gradient(f, x::SpaceVariable; pairing::Symbol = :metric)
    r, p = along_all(f, x)
    r isa ScalarLike || throw(ArgumentError("The gradient needs a function with real values."))
    c = r isa ScalarJet ? rates_of(r) : zeros(p)
    return x isa Tuple ? by_parts((v, part) -> gradient_from(v, part, pairing), x, c) : gradient_from(x, c, pairing)
end
gradient_from(x::Union{Subspace,Similitude}, c, _) = rate_from_coordinates(x, c)
gradient_from(x::SpaceVector, c, pairing) = reciprocal_metric(x.space, pairing) * c
# The reciprocal blade of e_i ∧ e_j is e^j ∧ e^i.
gradient_from(b::Bivector, c, pairing) = (g = reciprocal_metric(b.space, pairing); bivector(b.space, skew(-g * skew_from_coordinates(c, dimensions(b)) * g')))
divergence(f, x::SpaceVector) = tr(along_all(f, x)[1].rates)
curl(f, x::SpaceVector; pairing::Symbol = :metric) = bivector(x.space, twice_skew(reciprocal_metric(x.space, pairing) * along_all(f, x)[1].rates'))

# ------------------------------------------------------------------------------------------------- differences along curves

"""A derivative from differences: `value`, and `error`, an estimate of its absolute error."""
struct DifferenceResult{T}
    value::T
    error::Float64
end

# The derivative of g at zero by central differences and Ridders' extrapolation
function extrapolate(g, step)
    ratio = 1.6
    gap(a, b) = maximum(abs, a - b; init = 0.0)
    best, best_error = nothing, Inf
    previous = Any[]
    h = step
    for i in 0:7
        row = Any[(g(h) - g(-h)) / (2.0 * h)]
        factor = ratio^2
        for j in 1:i
            push!(row, (row[j] * factor - previous[j]) / (factor - 1.0))
            err = max(gap(row[j+1], row[j]), gap(row[j+1], previous[j]))
            factor *= ratio^2
            if err <= best_error
                best, best_error = row[j+1], err
            end
        end
        i > 0 && gap(row[end], previous[end]) >= 2.0 * best_error && break
        previous = row
        h /= ratio
    end
    return best, best_error
end

# The point after the time t on the standard curve, the rate of the curve there, and a step that changes the variable by a moderate part of its size
move_along(x::SpaceVector, rate, t) = SpaceVector(x.space, x.value + t * rate)
move_along(b::Bivector, rate, t) = bivector(b.space, coefficients_matrix(b) + t * coefficients_of(rate))
move_along(::Union{Subspace,Similitude}, rate, t) = move(rate, t)
move_along(xs::Tuple, rates, t) = map((x, r) -> move_along(x, r, t), xs, Tuple(rates))
curve_velocity(::Union{SpaceVector,Bivector}, rate, y, t) = rate
curve_velocity(::Similitude, r, y, t) = QuadraticSimilitudeRate(y, r.relative_scale_rate, r.bivector_rate)
function curve_velocity(::Subspace, r, y, t)
    isempty(r.basis_rate) && return QuadraticSubspaceRate(y, r.relative_weight_rate)
    turned, speed = turned_basis(r, t)
    return QuadraticSubspaceRate(y, r.relative_weight_rate, speed * (turned' * basis_matrix(y)))   # both bases have the same span
end
curve_velocity(xs::Tuple, rates, ys, t) = map((x, r, y) -> curve_velocity(x, r, y, t), xs, Tuple(rates), ys)
curve_step(size, speed) = speed > 0.0 ? 0.1 * size / speed : Inf
step_for(x::SpaceVector, rate) = (m = maximum(abs, x.value); curve_step(m == 0.0 ? 1.0 : m, maximum(abs, rate)))
step_for(b::Bivector, rate) = curve_step(max(1.0, maximum(abs, coefficients_matrix(b))), maximum(abs, coefficients_of(rate)))
step_for(::Union{Subspace,Similitude}, rate) = curve_step(1.0, norm(rate))
step_for(xs::Tuple, rates) = minimum(step_for(x, r) for (x, r) in zip(xs, rates))

"""
    second_differential(f, x, a[, b]; step = nothing)

For an object x of a quadratic space: the second derivative of f along the curve through x with the rate a, or for two rates the symmetric second derivative in
a and b, as a [`DifferenceResult`](@ref).

The curve is a straight line for vectors and bivectors, a uniform turn with an exponential weight for blades, and `exp(t(σ + W M)) S` for similitudes. The
function must return a number, a vector or a bivector. The first derivatives are exact, and the second one comes from differences of them. `step` is the largest
distance along the curve.
"""
function second_differential(f, x::SpaceVariable, a, b; step = nothing)
    plus, minus = x isa Tuple ? (map(+, a, b), map(-, a, b)) : (a + b, a - b)
    p, q = second_differential(f, x, plus; step), second_differential(f, x, minus; step)
    return DifferenceResult((p.value - q.value) * 0.25, 0.25 * (p.error + q.error))
end
function second_differential(f, x::SpaceVariable, a; step = nothing)
    start = differential(f, x, a)
    start isa Union{Real,AbstractVector{<:Real},Bivector} ||
        throw(ArgumentError("second_differential needs a function that returns a number, a vector or a bivector."))
    h = step === nothing ? step_for(x, a) : step
    h == Inf && return DifferenceResult(start * 0.0, 0.0)
    v, err = extrapolate(h) do t
        y = move_along(x, a, t)
        d = differential(f, y, curve_velocity(x, a, y, t))
        d isa Bivector ? coefficients_matrix(d) : d
    end
    return DifferenceResult(start isa Bivector ? bivector(base_space(start), skew(v)) : v, err)
end

# Coordinates of an object near `start` whose derivative at `start` gives the rate
chart(::Any, y) = y
chart(::Bivector, y) = coefficients_matrix(y)
function chart(a::Subspace, y)
    q0, q = basis_matrix(a), basis_matrix(y)
    size(q) == size(q0) && weight(a) != 0.0 || throw(ArgumentError("The grade of the result changes near the point, so it has no derivative."))
    k = q0' * q
    return [weight(y) * det(k) / weight(a) - 1.0; vec(q / k - q0)]
end
chart(f::Similitude, g) = [scaling_factor(g) / scaling_factor(f) - 1.0; vec(get_isometry_matrix(g) * get_isometry_matrix(get_inverse(f)) - I)]
from_chart(::Any, d) = d
from_chart(b::Bivector, d) = bivector(b.space, skew(d))
from_chart(a::Subspace, d) = QuadraticSubspaceRate(a, d[1], reshape(d[2:end], size(basis_matrix(a))))
function from_chart(f::Similitude, d)
    n = space_dimensions(f)
    # Solve W M = H for a skew-symmetric W. In the eigenvectors of M each entry has two equations.
    lam, v = eigen(Symmetric(metric_matrix(f.space)))
    h = (v' * reshape(d[2:end], n, n) * v) .* lam'
    size = lam .^ 2 .+ lam' .^ 2
    return QuadraticSimilitudeRate(f, d[1], v * ifelse.(size .> 0.0, (h - h') ./ ifelse.(size .> 0.0, size, 1.0), 0.0) * v')
end
"""
    finite_difference(f, x, rate; step = nothing)

The derivative of an ordinary function by finite differences, as a [`DifferenceResult`](@ref).

Use it for a function that cannot work on tangents. f receives and returns the objects of the library, vectors or numbers. For a [`SpaceVector`](@ref) it receives
the vector. The result is less accurate than [`differential`](@ref), about 9 to 11 digits for a smooth function, and it is wrong without a warning if f is not
smooth between the points.
"""
function finite_difference(f, x::SpaceVariable, rate; step = nothing)
    plain(y) = y isa SpaceVector ? y.value : y
    call(y) = y isa Tuple ? f(map(plain, y)...) : f(plain(y))
    start = call(x)
    h = step === nothing ? step_for(x, rate) : step
    d, err = extrapolate(t -> chart(start, call(move_along(x, rate, t))), isfinite(h) ? h : 1.0)
    return DifferenceResult(from_chart(start, d), err)
end
