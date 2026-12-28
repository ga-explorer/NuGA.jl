# Linear equations, means, orders, observers and time-dependent flows.

# --------------------------------------------------------------------------------------------------- linear equations

"""
    solve(f::Outermorphism, y)

The vector x with `f(x) = y`, for an invertible map. y can also be a matrix of column vectors. Also called `f \\ y`.

This is more accurate than [`get_inverse`](@ref). See [`solve_least_squares`](@ref) for other maps.
"""
function solve(f::Outermorphism, y::AbstractVecOrMat{<:Real})
    size(y, 1) == size(f, 1) || throw(DimensionMismatch("The vectors must have the dimension of the output space."))
    is_invertible(f) || throw(ArgumentError("The map is not invertible. Use solve_least_squares."))
    f.known_inverse === nothing || return f.known_inverse * y
    if f.cache.factors === nothing
        b, r, c = equilibrated(f.matrix)
        f.cache.factors = (lu(b), r, c)
    end
    factors, r, c = f.cache.factors
    return ldexp.(factors \ ldexp.(Float64.(y), .-r), .-c)
end
Base.:\(f::Outermorphism, y::AbstractVecOrMat{<:Real}) = solve(f, y)

"""
    solve_least_squares(f::Outermorphism, y)

The shortest x for which `f(x)` is as near as possible to y. y is a vector or a matrix of column vectors.

Lengths are those of the two metrics, as in [`pseudoinverse`](@ref), so the output metric can hold the weights of measurements.
"""
function solve_least_squares(f::Outermorphism, y::AbstractVecOrMat{<:Real})
    size(y, 1) == size(f, 1) || throw(DimensionMismatch("The vectors must have the dimension of the output space."))
    is_invertible(f) && return solve(f, y)
    d = singular_value_decomposition(f)
    k = 1:rank(d)
    return d.input_vectors[:, k] * (d.output_rows[k, :] * y ./ d.singular_values[k])
end

# --------------------------------------------------------------------------------------------------- operators

"""
    get_order(f::Outermorphism, max_order = 120)

The smallest `k > 0` with `f^k = 1`, or `nothing` if there is none up to `max_order`.
"""
function get_order(f::Outermorphism, max_order::Integer = 120)
    require_operator(f)
    a = f.matrix
    # All powers of a map of finite order are bounded, so an eigenvalue with another size settles it.
    any(v -> abs(abs(v) - 1) > 1e-3, eigvals(a)) && return nothing
    power, n = a, norm(a)
    largest = n
    for k in 1:max_order
        is_near(f, power - I, max(1.0, largest * n)) && return k
        power = power * a
        largest = max(largest, norm(power))
    end
    return nothing
end
"""
    is_finite_order(f::Outermorphism, max_order = 120)

True if the map returns to the identity after at most `max_order` steps. See [`get_order`](@ref).
"""
is_finite_order(f::Outermorphism, max_order::Integer = 120) = get_order(f, max_order) !== nothing

"""
    conjugate_by(f::Outermorphism, g::Outermorphism)

The same map for another observer, `g * f * inv(g)` for an invertible map g from the space of f to the one of the observer.
"""
conjugate_by(f::Outermorphism, g::Outermorphism) = (require_operator(f); g * f * get_inverse(g))

"""
    volume_preserving_part(f::Outermorphism)

The map `f / |det f|^(1/n)`, whose determinant is 1 or −1. In mechanics it is the isochoric part of a deformation.
"""
function volume_preserving_part(f::Outermorphism)
    require_operator(f)
    sign, log_size = sign_and_log_determinant(f)
    sign == 0 && throw(ArgumentError("The map is singular, so it has no volume-preserving part."))
    factor = exp(-log_size / size(f, 1))
    return with_matrix(f, factor * f.matrix, f.known_inverse === nothing ? nothing : f.known_inverse / factor)
end

"""
    BoostAndRotation

The parts `f = boost * rotation` of an isometry of a Lorentzian space for one observer, from [`boost_and_rotation`](@ref).

Fields: `observer` (the unit vector of the time axis), `boost`, `rotation` (which acts first), `rapidity` (the angle φ ≥ 0 of the boost), `velocity` (of the
image of the observer in units of the speed of light, orthogonal to the observer and with the length `tanh φ`) and `bivector` (its exponential is the boost).
"""
struct BoostAndRotation{F<:Outermorphism,B<:Bivector}
    observer::Vector{Float64}
    boost::F
    rotation::F
    rapidity::Float64
    velocity::Vector{Float64}
    bivector::B
end
Base.show(io::IO, p::BoostAndRotation) = print(io, "BoostAndRotation(rapidity = ", p.rapidity, ", velocity = ", p.velocity, ")")

"""
    boost_and_rotation(f::Outermorphism, observer)

The parts `f = boost * rotation` for an observer in a Lorentzian space, as a [`BoostAndRotation`](@ref).

`observer` is the vector of the time axis. The rotation keeps this vector, and the boost turns it into its image. f must be an isometry that does not
reverse the time direction.
"""
function boost_and_rotation(f::Outermorphism, observer)
    require_operator(f)
    space = f.input_space
    u = as_vector(observer, size(f, 1))
    p, q, r = signature(space)
    square = inner_product(space, u, u)
    r == 0 && ((q == 1 && square < 0) || (p == 1 && square > 0)) ||
        throw(ArgumentError("The observer must be a timelike vector of a space with one time dimension."))
    is_isometry(f) || throw(ArgumentError("The map is not an isometry."))
    sign = copysign(1.0, square)
    u = u / sqrt(abs(square))
    v = map_vector(f, u)
    sign * inner_product(space, u, v) > 0 || throw(ArgumentError("The map reverses the time direction of the observer."))
    d = v - u
    rapidity = 2asinh(sqrt(max(-sign * inner_product(space, d, d), 0.0)) / 2)
    # The reflection in the hyperplane of u and then the one of u + v take u to v and keep all vectors orthogonal to both.
    boost = hyperplane_reflection(space, u + v) * hyperplane_reflection(space, u)
    velocity = v / cosh(rapidity) - u
    w = velocity * (rapidity == 0 ? 1.0 : rapidity / tanh(rapidity))
    generator = sign * (w * get_metric_weighted_vector(space, u)' - u * get_metric_weighted_vector(space, w)')
    return BoostAndRotation(u, boost, get_inverse(boost) * f, rapidity, velocity, bivector_from_isometry_generator_matrix(space, generator))
end

"""
    random_outermorphism(rng, input, singular_values, output = input)

A random map with given stretches between spaces with positive definite metrics.

There is one number for each dimension of the smaller space. Two orthonormal frames are drawn, one for each space.
"""
function random_outermorphism(rng::AbstractRNG, input::Space, singular_values, output::Space = input)
    s = collect(Float64, singular_values)
    m, n = dimensions(output), dimensions(input)
    length(s) == min(m, n) && all(>=(0), s) || throw(ArgumentError("Expected one non-negative number for each dimension of the smaller space."))
    u, v = (Matrix(qr(randn(rng, k, length(s))).Q) for k in (m, n))
    return Outermorphism(input, output, orthonormal_coordinates(output)[2] * (u .* s') * v' * orthonormal_coordinates(input)[1])
end

# --------------------------------------------------------------------------------------------------------------- means

const MEAN_ROUNDING, MEAN_STALLED = 1e-14, 1e-9

# The mean of the versors, with the geometric mean of the scaling factors, or nothing if the space or the maps do not allow it
function mean_of_similitudes(maps, w)
    all(is_similitude, maps) || return nothing
    try
        space = maps[1].input_space
        versors = [to_similitude(f) for f in maps]
        units = [similitude_from_isometry_matrix(space, get_isometry_matrix(v), 1.0) for v in versors]
        mean, changes = NuGA.Filtering.weighted_mean(NuGA.Filtering.VersorStates(space), units, w)
        # The columns are the changes to the units times the roots of their weights.
        norm(changes * sqrt.(w)) <= MEAN_STALLED * max(norm(changes), MEAN_ROUNDING) || return nothing
        factor = exp(sum(w .* log.(scaling_factor.(versors))))
        return from_similitude(Outermorphism, similitude_from_isometry_matrix(space, get_isometry_matrix(mean), factor), maps[1].output_space)
    catch e
        e isa Union{ArgumentError,GeometryError,DomainError} || rethrow()
        return nothing
    end
end

"""
    mean_map(maps; weights = nothing, max_iterations = 200)

The map m with `Σ wᵢ log(m⁻¹ fᵢ) = 0`, for invertible maps between the same two spaces.

For rotations about one axis it has the mean angle, and for commuting stretches the geometric mean. If all maps are composed with a map on either side, so
is the mean. For similitudes it is a similitude. Raises an `ArgumentError` if the maps are too far apart for a mean, for example if their determinants have
different signs.
"""
function mean_map(maps; weights = nothing, max_iterations::Integer = 200)
    maps = collect(maps)
    isempty(maps) && throw(ArgumentError("The mean needs at least one map."))
    w = weights === nothing ? ones(length(maps)) : collect(Float64, weights)
    length(w) == length(maps) && all(>=(0), w) && 0 < sum(w) < Inf ||
        throw(ArgumentError("Expected one weight for each map. The weights must not be negative."))
    w = w / sum(w)
    x, y = maps[1].input_space, maps[1].output_space
    all(f -> same_metric(f.input_space, x) && same_metric(f.output_space, y), maps) ||
        throw(ArgumentError("The maps must have the same input space and the same output space."))
    all(is_invertible, maps) || throw(ArgumentError("All maps must be invertible."))
    result = mean_of_similitudes(maps, w)
    result === nothing || return result
    m, last = maps[argmax(w)], Inf
    for _ in 1:max_iterations
        logs = [map_matrix(log(Outermorphism(x, solve(m, f.matrix)))) for f in maps]
        step = sum(w .* logs)
        size, change = maximum(norm, logs), norm(step)
        # The logarithms have rounding errors, so the steps stop to become smaller at some point.
        (change <= MEAN_ROUNDING * size || (change <= MEAN_STALLED * max(size, 1.0) && change >= last)) && return m
        m, last = Outermorphism(x, y, m.matrix * matrix_exponential(step)), change
    end
    throw(ArgumentError("The iteration for the mean did not converge, because the maps are too far apart."))
end

# ------------------------------------------------------------------------------------------------ time-dependent flows

"""
    magnus_exp(derivation, start, stop, steps = 1)
    magnus_exp(times, derivations)

The flow from the time `start` to `stop` of a derivation that depends on the time: the map Φ with `X(stop) = Φ(X(start))` for `X' = D(t)(X)`.

`derivation` is a function that returns an [`OuterDerivation`](@ref). Each step uses the Magnus expansion of fourth order: D at two times and one commutator.
The error falls as `steps^-4`. If all D(t) generate isometries, the result is an isometry for any number of steps.

The second form takes the derivation at some increasing times. Between them it is a cubic polynomial through the four nearest ones, so the error falls with
the fourth power of their distance.
"""
function magnus_exp(derivation, start::Real, stop::Real, steps::Integer = 1)
    steps >= 1 || throw(ArgumentError("Expected at least one step."))
    return magnus_steps(derivation, range(Float64(start), Float64(stop); length = steps + 1))
end
function magnus_exp(times::AbstractVector{<:Real}, derivations)
    t = collect(Float64, times)
    n = length(t)
    n >= 2 && length(derivations) == n && all(>(0), diff(t)) || throw(ArgumentError("Expected at least two samples with increasing times."))
    space = base_space(first(derivations))
    foreach(d -> check_space(d, space), derivations)
    count = min(4, n)
    return magnus_steps(t) do time
        interval = clamp(searchsortedfirst(t, time) - 1, 1, n - 1)
        start = clamp(interval - 1, 1, n - count + 1)
        nodes = start:start+count-1
        OuterDerivation(space, sum(prod((time - t[j]) / (t[i] - t[j]) for j in nodes if j != i) * map_matrix(derivations[i]) for i in nodes))
    end
end
function magnus_steps(derivation, times)
    result = nothing
    for i in 1:length(times)-1
        h, middle = times[i+1] - times[i], (times[i] + times[i+1]) / 2
        a, b = derivation(middle - h * sqrt(3) / 6), derivation(middle + h * sqrt(3) / 6)
        step = exp(h / 2 * (a + b) + sqrt(3) / 12 * h^2 * commutator(b, a))
        result = result === nothing ? step : step * result
    end
    return result
end
