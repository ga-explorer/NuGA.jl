# Fits of motors, similarities and conformal maps to measured objects.
#
# Each step multiplies the transformation by the exponential of a small bivector, so the result is always a valid versor. The residuals are Euclidean
# distances and differences of unit directions.

"""
    TransformationFitResult

The result of a transformation fit, with the fields

- `transformation`: the versor in the space of the fit
- `residuals`: the errors of the single coordinates, distances or directions, multiplied by the roots of the weights
- `is_converged`: a fit that does not converge returns the best transformation that it found
- `iterations`: the number of steps from the best start

The root of the sum of the squared residuals is [`fit_error`](@ref)`(result)`.
"""
struct TransformationFitResult{F<:Similitude}
    transformation::F
    residuals::Vector{Float64}
    is_converged::Bool
    iterations::Int
end
fit_error(r::TransformationFitResult) = norm(r.residuals)

# ------------------------------------------------------------------------------------------------------------------ maps and generators

generator_count(f::VelocityField) = length(f.scale)
# The generator of a step on the null coordinates (v, w, s) of v + w e_o + s e_∞
function generator_matrix(f::VelocityField, d)
    c = combined(f, d)
    a, b, s, z = c.linear[:, 1], c.special[:, 1], c.scale[1], zeros(1, 1)
    return [c.angular[1] a b; b' -s z; a' z s]
end
# The coordinates of a generator of a similarity on the null coordinates, the inverse of generator_matrix
function read_generator(f::VelocityField, m)
    n = Base.size(m, 1) - 2
    return f.linear' * m[1:n, n+1] + [dot(w, m[1:n, 1:n]) / 2 for w in f.angular] + f.scale * m[n+2, n+2]
end
# The adjoint of a matrix in the metric of the null coordinates. It is the inverse of a conformal map.
function metric_transpose(m)
    n = Base.size(m, 1) - 2
    metric = eye(n + 2)
    metric[n+1:n+2, n+1:n+2] = [0.0 -1.0; -1.0 0.0]
    return metric * m' * metric
end
similarity(s, r, t) = similarity_matrix(EuclideanMotion(r, t, s))
decoded_similarity(m) = (n = Base.size(m, 1) - 2; EuclideanMotion(m[1:n, 1:n], m[1:n, n+1] / m[n+1, n+1], 1 / m[n+1, n+1]))

# ----------------------------------------------------------------------------------------------------------- pairs of objects

# Points, which can have a radius or a direction, and their targets, as columns
abstract type Pairs end
struct PointPairs <: Pairs
    x::Matrix{Float64}
    y::Matrix{Float64}
    roots::Vector{Float64}
end
struct SpherePairs <: Pairs
    x::Matrix{Float64}
    y::Matrix{Float64}
    roots::Vector{Float64}
    r::Vector{Float64}
    s::Vector{Float64}
end
# Lines or planes: points with a unit direction d and targets with a unit direction e
struct DirectedPairs <: Pairs
    x::Matrix{Float64}
    y::Matrix{Float64}
    roots::Vector{Float64}
    d::Union{Nothing,Matrix{Float64}}
    e::Matrix{Float64}
    factor::Float64
    is_line::Bool
end
point_size(p::Pairs) = sum(p.roots' .^ 2 .* (p.x .^ 2 + p.y .^ 2))
data_size(p::PointPairs) = sqrt(point_size(p))
data_size(p::SpherePairs) = sqrt(point_size(p) + sum(abs2, p.roots .* p.s))
data_size(p::DirectedPairs) = sqrt(point_size(p) + sum(abs2, p.roots))
# The pairs in coordinates near the origin with size 1. The weight of the directions belongs to the original length unit.
in_unit(p::PointPairs, x0, y0, unit) = PointPairs((p.x .- x0) / unit, (p.y .- y0) / unit, p.roots)
in_unit(p::SpherePairs, x0, y0, unit) = SpherePairs((p.x .- x0) / unit, (p.y .- y0) / unit, p.roots, p.r / unit, p.s / unit)
in_unit(p::DirectedPairs, x0, y0, unit) = DirectedPairs((p.x .- x0) / unit, (p.y .- y0) / unit, p.roots, p.d, p.e, p.factor / unit, p.is_line)

lift(x, square = 0.0) = [x; ones(1, Base.size(x, 2)); (sum(abs2, x; dims = 1) .- square') / 2]
# The images of the points, or of the centres of spheres, and their weights
function images(p::Pairs, m, square = zeros(Base.size(p.x, 2)))
    n, z = Base.size(p.x, 1), m * lift(p.x, square)
    return z[1:n, :] ./ z[n+1:n+1, :], z[n+1, :]
end
# The velocity of a point for each generator, n×p
velocities(f::VelocityField, y) =
    f.linear + reduce(hcat, [w * y for w in f.angular]) + y * f.scale' + dot(y, y) / 2 * f.special - y * (y' * f.special)
weighted_rates(rows, roots) = reduce(vcat, [roots[i] * rows(i) for i in eachindex(roots)])

function residuals(p::PointPairs, m, f)
    y, _ = images(p, m)
    return vec(p.roots' .* (y - p.y)), f === nothing ? nothing : weighted_rates(i -> velocities(f, y[:, i]), p.roots)
end
function residuals(p::SpherePairs, m, f)
    c, w = images(p, m, p.r .^ 2)
    r = p.r ./ abs.(w)
    values = [vec(p.roots' .* (c - p.y)); p.roots .* (r - p.s)]
    f === nothing && return values, nothing
    # The image sphere of a conformal map has the centre velocity v(c) − ½ r² b and the radius rate (λ − b·c) r.
    return values, [weighted_rates(i -> velocities(f, c[:, i]) - r[i]^2 / 2 * f.special, p.roots); weighted_rates(i -> r[i] * (f.scale' - c[:, i]' * f.special), p.roots)]
end
# The part of the columns of z that counts for the target i: across a line, or along the normal of a plane
counting_part(p::DirectedPairs, i, z) = (e = p.e[:, i]; p.is_line ? z - e * (e' * z) : e' * z)
function residuals(p::DirectedPairs, m, f)
    n = Base.size(p.x, 1)
    y, _ = images(p, m)
    values = reduce(vcat, [p.roots[i] * vec(counting_part(p, i, y[:, i:i] - p.y[:, i:i])) for i in eachindex(p.roots)])
    rates = f === nothing ? nothing : weighted_rates(i -> counting_part(p, i, velocities(f, y[:, i])), p.roots)
    p.d === nothing && return values, rates
    d = m[1:n, 1:n] * p.d
    values = [values; vec(p.factor * p.roots' .* (d - p.e))]
    f === nothing && return values, nothing
    return values, [rates; weighted_rates(i -> p.factor * reduce(hcat, [w * d[:, i] for w in f.angular]), p.roots)]
end

# ------------------------------------------------------------------------------------------------------------------------ starts

# The rotation R with the largest tr(Rᵀ M)
function nearest_rotation(m)
    f = svd(m)
    d = ones(Base.size(m, 1))
    d[end] = det(f.U) * det(f.V) < 0 ? -1 : 1
    return f.U * Diagonal(d) * f.Vt
end
# The optimal translation, rotation, rigid motion or similarity between points
function best_similarity(x, y, w, group, r = nothing, s = nothing)
    n, total = Base.size(x, 1), sum(w)
    a, b = group === :rotation ? (zeros(n), zeros(n)) : (x * w / total, y * w / total)
    group === :translation && return similarity(1.0, eye(n), b - a)
    p, q = x .- a, y .- b
    m = (q .* w') * p'
    rotation, scale = nearest_rotation(m), 1.0
    if group in (:similarity, :conformal)
        top, bottom = dot(rotation, m), sum(w' .* p .^ 2)
        r === nothing || ((top, bottom) = (top + sum(w .* r .* s), bottom + sum(w .* r .^ 2)))
        top > 0 && bottom > 0 && (scale = top / bottom)
    end
    return similarity(scale, rotation, b - scale * (rotation * a))
end
starts(p::PointPairs, group) = [[best_similarity(p.x, p.y, p.roots .^ 2, group)]; projective_start(p, group)]
starts(p::SpherePairs, group) = [best_similarity(p.x, p.y, p.roots .^ 2, group, p.r, p.s)]
function starts(p::DirectedPairs, group)
    n = Base.size(p.x, 1)
    rotations = group === :translation ? [eye(n)] : p.d !== nothing ? [nearest_rotation((p.e .* (p.roots .^ 2)') * p.d')] : rotation_set(n)
    return [with_rotation(p, r, group) for r in rotations]
end
# The best translation and scaling factor for a rotation. The residuals are linear in both.
function with_rotation(p::DirectedPairs, r, group)
    n = Base.size(p.x, 1)
    group === :rotation && return similarity(1.0, r, zeros(n))
    z, scales = r * p.x, group === :similarity
    a = weighted_rates(i -> counting_part(p, i, scales ? [eye(n) z[:, i]] : eye(n)), p.roots)
    b = weighted_rates(i -> counting_part(p, i, p.y[:, i:i] - (scales ? 0.0 : 1.0) * z[:, i:i]), p.roots)
    u, _ = minimum_norm_solution(a, vec(b), 1e-10)
    return similarity(scales && u[n+1] > 1e-3 ? u[n+1] : 1.0, r, u[1:n])
end
# A conformal map from the linear conditions Y ∼ M X on the null coordinates
function projective_start(p::PointPairs, group)
    n, k = Base.size(p.x)
    (group !== :conformal || k * (n + 1) < (n + 2)^2 - 1) && return Matrix{Float64}[]
    x, y = lift(p.x), lift(p.y)
    # The projector out of Y must vanish on M X.
    rows = [p.roots[i] * kron(x[:, i]' / norm(x[:, i]), eye(n + 2) - y[:, i] * y[:, i]' / sum(abs2, y[:, i])) for i in 1:k]
    m = reshape(svd(reduce(vcat, rows)).V[:, end], n + 2, n + 2)
    size = tr(metric_transpose(m) * m) / (n + 2)
    size > 0 || return Matrix{Float64}[]
    m = m / sqrt(size)
    sum((m * x)[n+1, :]) < 0 && (m = -m)
    # Newton steps to the nearest matrix that keeps the metric
    for _ in 1:30
        all(isfinite, m) && cond(m) <= 1e8 || return Matrix{Float64}[]
        step = (metric_transpose(inv(m)) - m) / 2
        m += step
        norm(step) <= 1e-14 * norm(m) && return [m]
    end
    return Matrix{Float64}[]
end
# The identity and a fixed set of rotations that covers the group
function rotation_set(n::Integer, count::Integer = 12)
    n == 2 && return [[cos(t) -sin(t); sin(t) cos(t)] for t in 2π / 6 * (0:5)]
    result = [eye(n)]
    n == 1 && return result
    # The fractions of k² φ look random, and every language gives the same numbers.
    numbers = [mod(k * k * 0.6180339887498949, 1.0) - 0.5 for k in 1.0:20*(count-1)*n*n]
    for i in 0:count-2
        candidates = [nearest_rotation(reshape(numbers[(20i+j)*n*n+1:(20i+j+1)*n*n], n, n)') for j in 0:19]
        # The candidate farthest from the rotations so far
        push!(result, argmin(c -> maximum(dot(c, r) for r in result), candidates))
    end
    return result
end

# --------------------------------------------------------------------------------------------------------------------- the fits

# The residuals of an uncertain estimate
struct Prior{G<:Gaussian}
    estimate::G
    factor::Matrix{Float64}
end
function Prior(estimate::Gaussian, model, group)
    s = estimate.states
    s isa MotorStates && s.model === model && s.group === group ||
        throw(ArgumentError("the prior must be an uncertain versor of the space and the group of the fit"))
    return Prior(estimate, whitening(estimate.covariance))
end
# The residuals, and their derivatives by a velocity of the world
function residuals(p::Prior, versor, with_rates::Bool)
    s = p.estimate.states
    d = difference(s, p.estimate.mean, versor)
    with_rates || return p.factor * d, nothing
    rates = inv(move_derivative(s, p.estimate.mean, d))
    s.side === :body && (rates = rates * adjoint_matrix(s, inv(versor)))
    return p.factor * d, p.factor * rates
end

"""
    TransformationFit(model, group = :rigid; max_iterations = 100, tolerance = 1e-10, start_count = 8, prior = nothing)

Least-squares fits of the transformations of a group in a geometric space.

`model` is a [`PGaGeometricSpace`](@ref) for the groups `:translation`, `:rotation` (about the origin) and `:rigid`, or a conformal space for all
groups, which also include `:similarity` and `:conformal`. The functions are [`fit_points`](@ref), [`fit_points_to_planes`](@ref),
[`fit_lines`](@ref), [`fit_planes`](@ref), [`fit_spheres`](@ref) and [`fit_function`](@ref). Points and directions are the columns of matrices or
sequences of vectors. The target j belongs to the source j.

Without a start, the fits of points, spheres, lines and planes start from a closed-form estimate. The fits of points to planes and of a function
choose the best `start_count` rotations of a fixed set, start from each of them and return the best result.

`prior` is what is known about the transformation before the fit: a [`Gaussian`](@ref) of [`MotorStates`](@ref) for the same space and group. Its error
in standard deviations joins the residuals as the last ones, so the weights of the objects should be the inverse variances of their coordinates. The
covariance can have unknown directions but no exact ones.

# Example

```julia
pga = PGaGeometricSpace(3)
fit = TransformationFit(pga)
source = [0.0 1.0 0.0 0.0; 0.0 0.0 1.0 0.0; 0.0 0.0 0.0 1.0]
result = fit_points(fit, source, source .+ [1.0, 2.0, 3.0])
decode_motion(pga, result.transformation).translation
```
"""
struct TransformationFit{G<:GeometricModel,P}
    model::G
    group::Symbol
    max_iterations::Int
    tolerance::Float64
    start_count::Int
    fields::VelocityField
    prior::P
end
function TransformationFit(model::GeometricModel, group::Symbol = :rigid; max_iterations::Integer = 100, tolerance::Real = 1e-10,
    start_count::Integer = 8, prior = nothing)
    fields = group_fields(group, Geometry.dimensions(model))
    model isa PGaGeometricSpace && group in (:similarity, :conformal) &&
        throw(ArgumentError("PGA versors are Euclidean motions. Use a conformal space for this group."))
    return TransformationFit(model, group, Int(max_iterations), Float64(tolerance), Int(start_count), fields,
        prior === nothing ? nothing : Prior(prior, model, group))
end

function columns_of(fit::TransformationFit, x)
    m = x isa AbstractMatrix ? Matrix{Float64}(x) : as_columns([Float64.(v) for v in x], Geometry.dimensions(fit.model))
    Base.size(m, 1) == Geometry.dimensions(fit.model) && Base.size(m, 2) > 0 ||
        throw(DimensionMismatch("expected $(Geometry.dimensions(fit.model)) numbers for each object"))
    return m
end
function unit_columns(fit::TransformationFit, x)
    m = columns_of(fit, x)
    sizes = norm.(eachcol(m))
    all(>(0), sizes) || throw(ArgumentError("a direction must not be zero"))
    return m ./ sizes'
end
function weight_roots(weights, objects...)
    k = last(Base.size(first(objects)))
    all(x -> last(Base.size(x)) == k, objects) || throw(DimensionMismatch("the source and the target need the same number of objects"))
    w = weights === nothing ? ones(k) : Vector{Float64}(weights)
    length(w) == k && all(>=(0), w) && any(>(0), w) || throw(ArgumentError("expected one weight for each pair, at least one of them positive"))
    return sqrt.(w)
end

"""
    fit_points(fit, source, target; weights = nothing, start = nothing)

Moves points to points. The residuals are the coordinates of the differences.
"""
function fit_points(fit::TransformationFit, source, target; weights = nothing, start = nothing)
    x, y = columns_of(fit, source), columns_of(fit, target)
    return fit_pairs(fit, PointPairs(x, y, weight_roots(weights, x, y)), start)
end
"""
    fit_points_to_planes(fit, points, plane_points, plane_normals; weights = nothing, start = nothing)

Moves points to hyperplanes. The residuals are the signed distances. A plane has any of its points and a normal of any length.
"""
function fit_points_to_planes(fit::TransformationFit, points, plane_points, plane_normals; weights = nothing, start = nothing)
    x, y, e = columns_of(fit, points), columns_of(fit, plane_points), unit_columns(fit, plane_normals)
    return fit_pairs(fit, DirectedPairs(x, y, weight_roots(weights, x, y, e), nothing, e, 1.0, false), start)
end
function fit_directed(fit, x, d, y, e, weights, direction_weight, is_line, start)
    x, y, d, e = columns_of(fit, x), columns_of(fit, y), unit_columns(fit, d), unit_columns(fit, e)
    return fit_pairs(fit, DirectedPairs(x, y, weight_roots(weights, x, y, d, e), d, e, sqrt(direction_weight), is_line), start)
end
"""
    fit_lines(fit, source_points, source_directions, target_points, target_directions; weights = nothing, direction_weight = 1.0, start = nothing)

Moves lines to lines. The residuals are the vector from the target line to the moved source point, and the difference of the unit directions times
`√direction_weight`. The directions have an orientation.
"""
fit_lines(fit::TransformationFit, x, d, y, e; weights = nothing, direction_weight::Real = 1.0, start = nothing) =
    fit_directed(fit, x, d, y, e, weights, direction_weight, true, start)
"""
    fit_planes(fit, source_points, source_normals, target_points, target_normals; weights = nothing, normal_weight = 1.0, start = nothing)

Moves hyperplanes to hyperplanes. The residuals are the distance from the moved source point to the target plane, and the difference of the unit
normals times `√normal_weight`. The normals have an orientation.
"""
fit_planes(fit::TransformationFit, x, d, y, e; weights = nothing, normal_weight::Real = 1.0, start = nothing) =
    fit_directed(fit, x, d, y, e, weights, normal_weight, false, start)
"""
    fit_spheres(fit, source_centers, source_radii, target_centers, target_radii; weights = nothing, start = nothing)

Moves spheres to spheres. The residuals are the differences of the centres and of the radii.
"""
function fit_spheres(fit::TransformationFit, source_centers, source_radii, target_centers, target_radii; weights = nothing, start = nothing)
    x, y = columns_of(fit, source_centers), columns_of(fit, target_centers)
    r, s = Vector{Float64}(source_radii), Vector{Float64}(target_radii)
    all(>=(0), r) && all(>=(0), s) || throw(ArgumentError("a radius must not be negative"))
    return fit_pairs(fit, SpherePairs(x, y, weight_roots(weights, x, y, r, s), r, s), start)
end

function fit_pairs(fit::TransformationFit, pairs::Pairs, start)
    group, n, prior = fit.group, Geometry.dimensions(fit.model), fit.prior
    pairs isa DirectedPairs && group === :conformal && throw(ArgumentError("a conformal map does not keep lines and planes"))
    # Coordinates near the origin with size 1 keep the equations well conditioned.
    x0, y0, unit = zeros(n), zeros(n), 1.0
    if group in (:rigid, :similarity, :conformal)
        w = pairs.roots .^ 2 / sum(abs2, pairs.roots)
        x0, y0 = pairs.x * w, pairs.y * w
        spread = sqrt(sum(w' .* abs2.(pairs.y .- y0)))
        spread > 1e-8 * (1 + norm(y0)) && (unit = spread)
    end
    to_local, back = similarity(1 / unit, eye(n), -x0 / unit), similarity(unit, eye(n), y0)
    local_pairs = in_unit(pairs, x0, y0, unit)
    localized(versor) = metric_transpose(back) * to_null(fit, versor) * metric_transpose(to_local)
    list = start === nothing ? starts(local_pairs, group) : [localized(start)]
    size, turn = data_size(pairs) / unit, zeros(0, 0)
    if prior !== nothing
        start === nothing && push!(list, localized(prior.estimate.mean))
        size = hypot(size, sqrt(Base.size(prior.factor, 1)) / unit)
        # The generators of the steps in the coordinates of the world
        turn = reduce(hcat, [read_generator(fit.fields, back * generator_matrix(fit.fields, e) * metric_transpose(back)) for e in eachcol(eye(generator_count(fit.fields)))])
    end
    function evaluate(m, with_rates)
        r, j = residuals(local_pairs, m, with_rates ? fit.fields : nothing)
        prior === nothing && return r, j
        r2, j2 = residuals(prior, from_null(fit, back * m * to_local), with_rates)
        return [r; r2 / unit], with_rates ? [j; j2 * turn / unit] : nothing
    end
    function step(m, d)
        m = exp(generator_matrix(fit.fields, d)) * m
        group === :conformal || return m
        # A map that moves some points nearly to infinity has large entries, and it cannot be stored accurately.
        norm(m) <= 1e5 || throw(ArgumentError("the step leaves the maps that can be stored"))
        # A Newton step to the nearest matrix that keeps the metric removes the rounding errors.
        return m + m * (I - metric_transpose(m) * m) / 2
    end
    best = best_fit(fit, evaluate, step, list, size)
    return TransformationFitResult(from_null(fit, back * best.state * to_local), unit * best.residuals, best.is_converged, best.iterations)
end
function best_fit(fit::TransformationFit, evaluate, step, list, size)
    length(list) > fit.start_count && (list = sort(list; by = x -> norm(evaluate(x, false)[1]))[1:max(1, fit.start_count)])
    best = nothing
    for start in list
        r = least_squares(evaluate, step, start; fit.max_iterations, fit.tolerance, size)
        (best === nothing || !isfinite(fit_error(best)) || fit_error(r) < fit_error(best) * (1 - 1e-12)) && (best = r)
        best.is_converged && fit_error(best) <= 1e-13 * size && break
    end
    return best
end

to_null(fit::TransformationFit, versor) = fit.group === :conformal ? null_matrix(fit.model, versor) : similarity_matrix(decode_motion(fit.model, versor))
function from_null(fit::TransformationFit, m)
    fit.group === :conformal && return from_null_matrix(fit.model, m)
    g, motion = fit.model, decoded_similarity(m)
    fit.group === :translation && return translation(g, motion.translation)
    fit.group === :rotation && return euclidean_rotation(g, motion.rotation)
    result = compose(translation(g, motion.translation), euclidean_rotation(g, motion.rotation))
    return fit.group === :similarity ? compose(result, scaling(g, motion.scaling_factor)) : result
end

"""
    fit_function(residuals, fit; start = nothing)

Minimises the sum of the squares of the numbers that a function of the versor returns.

The function gets the versor with its rates as a [`SimilitudeTangent`](@ref). It returns numbers and vectors with rates, or a list of them.
"""
function fit_function(f, fit::TransformationFit; start = nothing)
    g, prior = fit.model, fit.prior
    function evaluate(versor, with_rates)
        r, j = read_numbers(f(with_velocity_field(g, versor, fit.fields)))
        j === nothing && throw(ArgumentError("the function must return numbers and vectors with rates"))
        prior === nothing && return r, j
        r2, j2 = residuals(prior, versor, true)
        return [r; r2], [j; j2]
    end
    step(versor, d) = compose(exp(bivector(g.space, with_velocity_field(g, versor, combined(fit.fields, d)).bivector_rates[1])), versor)
    list = start !== nothing ? [start] : fit.group === :translation ? [translation(g, zeros(Geometry.dimensions(g)))] :
           [euclidean_rotation(g, r) for r in rotation_set(Geometry.dimensions(g))]
    start === nothing && prior !== nothing && push!(list, prior.estimate.mean)
    size = maximum(x -> norm(evaluate(x, false)[1]), list)
    best = best_fit(fit, evaluate, step, list, size)
    return TransformationFitResult(best.state, best.residuals, best.is_converged, best.iterations)
end
