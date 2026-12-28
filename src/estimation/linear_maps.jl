# Fits of linear maps, affine maps, homographies and cameras to measured points and lines.

"""
    MapFitResult

A fitted map and its uncertainty, from [`fit_outermorphism`](@ref) or [`fit_projective_map`](@ref).

- `map`: the [`Outermorphism`](@ref) or the [`PGaProjectiveMap`](@ref). The matrix of a homography or a camera has the norm 1, and the depths of the
  points are positive.
- `covariance`: the covariance of the numbers of the matrix, row by row. It is singular if the matrix has fixed numbers or a fixed norm. It holds NaN if
  the data have no redundancy and no standard deviation was given.
- `residuals`: the differences between the image of each source point and its target, one column for each point.
- `line_residuals`: the distances of the two measured points of each line from the image of the source line, one column for each line.
- `weights`: the weights of the robust loss, first for the points and then for the lines. A wrong measurement has a weight near 0.
- `standard_deviation`: that of a measured number with the weight 1: the given one, or the one that the residuals show.
- `is_converged`, `iterations`

[`fit_error`](@ref)`(result)` is the root of the sum of the squared residuals, without weights.
"""
struct MapFitResult{M}
    map::M
    covariance::Matrix{Float64}
    residuals::Matrix{Float64}
    line_residuals::Matrix{Float64}
    weights::Vector{Float64}
    standard_deviation::Float64
    is_converged::Bool
    iterations::Int
end
fit_error(r::MapFitResult) = hypot(norm(r.residuals), norm(r.line_residuals))

"""
    point_covariance(result::MapFitResult, x)

The covariance of the image of an exact point, because of the uncertainty of the map.
"""
function point_covariance(r::MapFitResult, x)
    a, x = map_matrix(r.map), collect(Float64, x)
    j = r.map isa PGaProjectiveMap ? point_image(a, [x; 1.0])[2] : kron(eye(size(a, 1)), x')
    return j * r.covariance * j'
end

"""
    subspace_covariance(result::MapFitResult, subspace, covariance = nothing)

The image of a subspace and its covariance as a [`Gaussian`](@ref), because of the uncertainty of the map and of the subspace.

The result has the coordinates of [`SubspaceStates`](@ref) in the output space, whose metric must be positive definite. `covariance` is the one of the subspace
in the same kind of coordinates in the input space. Without it the subspace is exact. The two errors are independent.

For a homography or a camera, the subspaces belong to Euclidean spaces of homogeneous coordinates: a point x is the vector `[x; 1]`, and a line is the span of
two of them.
"""
function subspace_covariance(r::MapFitResult, blade::Subspace, p = nothing)
    all(isfinite, r.covariance) ||
        throw(ArgumentError("The covariance of the map is not known. Give the standard deviation of the measurements."))
    a, q = map_matrix(r.map), basis_matrix(blade)
    m, n = size(a)
    f = r.map isa PGaProjectiveMap ? Outermorphism(EuclideanQuadraticSpace(n), EuclideanQuadraticSpace(m), a) : r.map
    states, image = SubspaceStates(f.output_space, grade(blade)), map_subspace(f, blade)
    rates(da) = read_rates(states, from_frame(image, weight(blade), a * q, da, zeros(length(da))))[2]
    unit(i) = (e = zeros(m, size(q, 2)); (row, column) = divrem(i - 1, n) .+ 1; e[row, :] = q[column, :]; e)
    result = propagate(covariance(r.covariance, m * n), rates([unit(i) for i in 1:m*n]))
    if p !== nothing
        source = SubspaceStates(f.input_space, grade(blade))
        changes = with_rates(source, blade, eye(dimension(source)))
        result = result + propagate(covariance(p, dimension(source)), rates([a * d for d in changes.basis_rates]))
    end
    return Gaussian(states, image, result)
end

# ------------------------------------------------------------------------------------------------ the residuals

# A matrix of numbers "row by row", and back
by_rows(a::AbstractMatrix) = vec(permutedims(a))
from_rows(v::AbstractVector, size) = permutedims(reshape(v, size[2], size[1]))

# The image of a homogeneous point and its derivatives by the numbers of the matrix
function point_image(a, x)
    h = a * x
    u = h[1:end-1] / h[end]
    # The change of the image is the change of h[1:q] minus u times the one of the depth, divided by the depth.
    return u, kron([eye(length(u)) -u] / h[end], x')
end
# The distances of two measured points (the columns of `ends`) from the image of the line x ∧ y, and their derivatives
function line_distances(a, x, y, ends)
    p, q = a * x, a * y
    line = cross(p, q)
    size = hypot(line[1], line[2])
    distances = vec(line' * ends) / size
    unit = [line[1], line[2], 0.0] / size
    rates = map(1:2) do i
        e = (ends[:, i] - distances[i] * unit) / size
        cross(q, e) * x' + cross(e, p) * y'
    end
    return distances, [by_rows(rates[1])'; by_rows(rates[2])']
end

homogeneous(x::AbstractMatrix) = [x; ones(1, size(x, 2))]
function normalization(x::AbstractMatrix, is_centered::Bool)
    n, count = size(x)
    center = is_centered ? vec(sum(x; dims = 2)) / count : zeros(n)
    size_ = sqrt(sum(abs2, x .- center) / count / n)
    0 < size_ < Inf || throw(ArgumentError("The data must be finite, and they must not all be the same point."))
    return [eye(n)/size_ -center/size_; zeros(1, n) 1.0]
end

# Points and lines in coordinates in which their centre is 0 and their size is about 1
struct MapFitData
    to_source::Matrix{Float64}
    to_target::Matrix{Float64}
    x::Matrix{Float64}
    u::Matrix{Float64}
    first::Matrix{Float64}
    second::Matrix{Float64}
    ends::Vector{Matrix{Float64}}
    weights::Vector{Float64}
    sizes::Vector{Int}
end
# The lines are lists of pairs of points.
function MapFitData(source, target, lines, target_lines, weights, line_weights, is_centered::Bool)
    n, q = size(source, 1), size(target, 1)
    of_lines(l, m) = reduce(hcat, [[a b] for (a, b) in l]; init = zeros(m, 0))
    all_lines, all_ends = of_lines(lines, n), of_lines(target_lines, q)
    to_source, to_target = normalization([source all_lines], is_centered), normalization([target all_ends], is_centered)
    transformed(t, x) = t * homogeneous(x)
    points, ends = transformed(to_source, all_lines), transformed(to_target, all_ends)
    return MapFitData(to_source, to_target, transformed(to_source, source), transformed(to_target, target)[1:end-1, :], points[:, 1:2:end],
                      points[:, 2:2:end], [ends[:, 2k-1:2k] for k in eachindex(lines)], [weights; line_weights],
                      [fill(q, size(source, 2)); fill(2, length(lines))])
end
point_count(d::MapFitData) = size(d.x, 2)
shape(d::MapFitData) = (size(d.to_target, 1), size(d.to_source, 1))

# For each object the rows of the linear equations R vec(A) = 0, divided by their standard deviations
function linear_equations(d::MapFitData)
    q, count = size(d.u, 1), point_count(d)
    points = [sqrt(d.weights[i]) * kron([-eye(q) d.u[:, i]], d.x[:, i]') for i in 1:count]
    lines = map(eachindex(d.ends)) do k
        line = cross(d.ends[k][:, 1], d.ends[k][:, 2])
        size = hypot(line[1], line[2])
        size > 0 || throw(ArgumentError("The two measured points of a line must be different."))
        sqrt(d.weights[count+k]) / size * [kron(line', d.first[:, k]'); kron(line', d.second[:, k]')]
    end
    return [points; lines]
end
# The residuals and their derivatives in standard deviations, for each object
function map_residuals(d::MapFitData, a)
    count = point_count(d)
    return map(eachindex(d.sizes)) do i
        k = sqrt(d.weights[i])
        if i <= count
            u, j = point_image(a, d.x[:, i])
            return k * (u - d.u[:, i]), k * j
        end
        r, j = line_distances(a, d.first[:, i-count], d.second[:, i-count], d.ends[i-count])
        return k * r, k * j
    end
end

# --------------------------------------------------------------------------------------------------- the method

# Matrices [L t; 0 1], where t is 0 for a linear map
struct AffineFamily
    shape::Tuple{Int,Int}
    free::Matrix{Float64}
end
function AffineFamily(shape, has_translation::Bool)
    free = falses(shape)
    free[1:end-1, 1:end-1] .= true
    free[1:end-1, end] .= has_translation
    return AffineFamily(shape, eye(prod(shape))[:, by_rows(free)])
end
fixed_part(f::AffineFamily) = [zeros(f.shape[1] - 1, f.shape[2]); zeros(1, f.shape[2] - 1) 1.0]
unknown_count(f::AffineFamily) = size(f.free, 2)
step_basis(f::AffineFamily, a) = f.free
function solve_equations(f::AffineFamily, rows)
    d, k = minimum_norm_solution(rows * f.free, -rows * by_rows(fixed_part(f)), 1e-12)
    return k < unknown_count(f) ? nothing : fixed_part(f) + from_rows(f.free * d, f.shape)
end
normalized(::AffineFamily, a) = a

# Matrices of norm 1
struct ProjectiveFamily
    shape::Tuple{Int,Int}
end
unknown_count(f::ProjectiveFamily) = prod(f.shape) - 1
# An orthonormal basis of the steps that keep the norm: the columns of a reflection
function step_basis(::ProjectiveFamily, a)
    w = by_rows(a)
    p = argmax(abs.(w))
    w[p] += copysign(1.0, w[p])
    return (eye(length(w)) - 2 / dot(w, w) * w * w')[:, setdiff(eachindex(w), p)]
end
function solve_equations(f::ProjectiveFamily, rows)
    # Zero rows make the matrix square, so that the last singular vector exists.
    n = prod(f.shape)
    d = svd([rows; zeros(max(n - size(rows, 1), 0), n)])
    return d.S[n-1] <= 1e-12 * d.S[1] ? nothing : from_rows(d.V[:, n], f.shape)
end
normalized(::ProjectiveFamily, a) = a / norm(a)
moved(f, a, step) = normalized(f, a + from_rows(step_basis(f, a) * step, f.shape))

# Residuals whose sum of squares is the loss, and their derivatives
robust_part(::Nothing, r, rates, deviation) = r / deviation, rates / deviation
function robust_part(loss::RobustLoss, r, rates, deviation)
    r, rates = r / deviation, rates / deviation
    s, m = dot(r, r), length(r)
    w = loss_weight(loss, s, m)
    s < 1e-14 && return sqrt(w) * r, sqrt(w) * rates
    cost = loss_cost(loss, s, m)
    k = sqrt(cost / s)
    # The derivative of k by s is (w s - ρ) / (2 k s²).
    return k * r, k * rates + (w * s - cost) / (k * s^2) * r * (r' * rates)
end

middle(x) = (y = sort(x); n = length(y); isodd(n) ? y[(n+1)÷2] : (y[n÷2] + y[n÷2+1]) / 2)
const UNDETERMINED = "The data do not determine the map, for example because the points lie in a plane or on a line."

# The matrix, its covariance, the weights, the standard deviation, the number of steps and whether the method converged
function fit_matrix(d::MapFitData, family, loss, deviation, start_count, max_iterations, tolerance)
    total, unknowns = sum(d.sizes), unknown_count(family)
    total >= unknowns || throw(ArgumentError("The map has $unknowns unknown numbers, but the data have only $total."))
    all(isfinite, d.x) && all(isfinite, d.u) && all(e -> all(isfinite, e), d.ends) || throw(ArgumentError("The data must be finite."))
    equations = linear_equations(d)
    units = [sqrt(chi_squared_quantile(0.5, m)) for m in d.sizes]
    redundancy = total - unknowns
    # The standard deviation that explains the median of the errors, which up to half of the data cannot spoil
    median_deviation(parts) =
        max(middle([norm(r) for (r, _) in parts] ./ units) * sqrt(total / max(redundancy, 1)), 1e-12)
    function quality(a)
        parts = map_residuals(d, a)
        all(p -> all(isfinite, p[1]), parts) || return Inf
        deviation === nothing && return median_deviation(parts)
        return sum(loss_cost(loss, dot(r, r) / deviation^2, length(r)) for (r, _) in parts)
    end

    a = solve_equations(family, reduce(vcat, equations))
    if loss !== nothing
        # Small sets of objects, of which some have no wrong measurement. The numbers are the same in every language.
        starts, k = a === nothing ? Matrix{Float64}[] : [a], 0
        for _ in 1:start_count
            chosen, numbers = Int[], 0
            while numbers < unknowns
                k += 1
                i = 1 + floor(Int, length(equations) * rem(k * k * 0.6180339887498949, 1.0))
                if !(i in chosen)
                    push!(chosen, i)
                    numbers += d.sizes[i]
                end
            end
            candidate = solve_equations(family, reduce(vcat, equations[chosen]))
            candidate === nothing || push!(starts, candidate)
        end
        a = isempty(starts) ? nothing : starts[argmin(quality.(starts))]
    end
    a === nothing && throw(ArgumentError(UNDETERMINED))

    function minimize(a, sigma)
        function evaluate(a, with_rates)
            basis = with_rates ? step_basis(family, a) : nothing
            parts = [robust_part(loss, r, with_rates ? j * basis : zeros(length(r), 0), sigma) for (r, j) in map_residuals(d, a)]
            return reduce(vcat, first.(parts)), with_rates ? reduce(vcat, last.(parts)) : nothing
        end
        return least_squares(evaluate, (a, step) -> moved(family, a, step), a; max_iterations, tolerance, size = sqrt(total) / sigma)
    end
    if loss === nothing || deviation !== nothing
        result = minimize(a, loss === nothing ? 1.0 : deviation)
        steps = result.iterations
    else
        sigma, steps, result = median_deviation(map_residuals(d, a)), 0, nothing
        for _ in 1:20
            result = minimize(a, sigma)
            a, last_sigma = result.state, sigma
            steps += result.iterations
            sigma = median_deviation(map_residuals(d, a))
            abs(sigma - last_sigma) <= 1e-6 * last_sigma && break
        end
    end
    a = result.state
    parts = map_residuals(d, a)
    if deviation !== nothing
        sigma = deviation
    elseif loss === nothing
        sigma = redundancy > 0 ? sqrt(sum(dot(r, r) for (r, _) in parts) / redundancy) : NaN
    end
    weights = loss === nothing ? ones(length(parts)) : [loss_weight(loss, dot(r, r) / sigma^2, length(r)) for (r, _) in parts]
    basis = step_basis(family, a)
    f = svd(reduce(vcat, [sqrt(w) * j * basis for (w, (_, j)) in zip(weights, parts)]))
    f.S[end] > 1e-11 * f.S[1] || throw(ArgumentError(UNDETERMINED))
    redundancy <= 0 && deviation === nothing && (sigma = NaN)
    root = basis * (f.V .* (sigma ./ f.S'))
    return a, root * root', weights, sigma, steps, result.is_converged
end

checked_weights(::Nothing, count) = ones(count)
function checked_weights(w, count)
    length(w) == count && all(x -> 0 < x < Inf, w) || throw(ArgumentError("Expected one positive weight for each object."))
    return collect(Float64, w)
end

function solve_map_fit(build, d::MapFitData, family; loss, standard_deviation, start_count, max_iterations, tolerance)
    standard_deviation === nothing || standard_deviation > 0 || throw(ArgumentError("The standard deviation must be positive."))
    scale = d.to_target[1, 1]
    a, covariance, weights, sigma, steps, converged =
        fit_matrix(d, family, loss, standard_deviation === nothing ? nothing : standard_deviation * scale, start_count, max_iterations, tolerance)
    back = inv(d.to_target)
    is_projective = family isa ProjectiveFamily
    is_projective && sum(sign, [d.x d.first d.second]' * a[end, :]) < 0 && (a = -a)
    matrix, turn = back * a * d.to_source, kron(back, d.to_source')
    if is_projective
        size = norm(matrix)
        matrix /= size
        turn = (I - by_rows(matrix) * by_rows(matrix)') * turn / size
    end
    covariance = turn * covariance * turn'
    r = [x / sqrt(w) / scale for ((x, _), w) in zip(map_residuals(d, a), d.weights)]
    count = point_count(d)
    collected(parts, rows) = reduce(hcat, parts; init = zeros(rows, 0))
    fitted, covariance = build(matrix, (covariance + covariance') / 2)
    return MapFitResult(fitted, covariance, collected(r[1:count], size_of_target(d)), collected(r[count+1:end], 2), weights, sigma / scale,
                        converged, steps)
end
size_of_target(d::MapFitData) = size(d.u, 1)

# ------------------------------------------------------------------------------------------------ the interface

point_columns(::Nothing, n, name) = zeros(n, 0)
function point_columns(x, n, name)
    a = x isa AbstractMatrix ? Matrix{Float64}(x) : isempty(x) ? zeros(n, 0) : Matrix{Float64}(reduce(hcat, x))
    size(a, 1) == n || throw(DimensionMismatch("The $name must have $n numbers for each object."))
    return a
end

"""
    fit_outermorphism(input_space, source, target, output_space = input_space; weights = nothing, loss = nothing, standard_deviation = nothing,
                      start_count = 200, max_iterations = 100, tolerance = 1e-10)

The linear map that takes the vectors `source` to `target` with the smallest errors, as a [`MapFitResult`](@ref). The vectors are the columns of
matrices, or lists.

The errors are differences of coordinates in the output space. See [`fit_projective_map`](@ref) for the options.
"""
function fit_outermorphism(input::Space, source, target, output::Space = input; weights = nothing, loss = nothing, standard_deviation = nothing,
                           start_count::Integer = 200, max_iterations::Integer = 100, tolerance::Real = 1e-10)
    n, q = dimensions(input), dimensions(output)
    x, y = point_columns(source, n, "source"), point_columns(target, q, "target")
    size(x, 2) == size(y, 2) > 0 || throw(ArgumentError("Every source needs one target."))
    d = MapFitData(x, y, (), (), checked_weights(weights, size(x, 2)), Float64[], false)
    keep = [(i - 1) * (n + 1) + j for i in 1:q for j in 1:n]
    return solve_map_fit(d, AffineFamily(shape(d), false); loss, standard_deviation, start_count, max_iterations, tolerance) do a, c
        Outermorphism(input, output, a[1:q, 1:n]), c[keep, keep]
    end
end

"""
    fit_projective_map(input_space, output_space = input_space; points = nothing, lines = nothing, weights = nothing, line_weights = nothing,
                       is_affine = false, loss = nothing, standard_deviation = nothing, start_count = 200, max_iterations = 100, tolerance = 1e-10)

The affine map, homography or camera with the smallest errors for measured points and lines, as a [`MapFitResult`](@ref).

The spaces are two [`PGaGeometricSpace`](@ref). The map is a homography if they have the same dimension, and a camera if the output space has one
dimension less. With `is_affine` it is an affine map between any two spaces.

- `points` is a pair `source => target` of matrices with one point in each column, or of lists.
- `lines` is a pair of lists, which hold two points `(a, b)` of each line. The measured points of a line need not be the images of the given ones. Lines
  need a plane as the output space.
- The errors are distances in the output space. Without a `loss`, all errors have a normal distribution. A loss of `NuGA.Filtering`, such as
  `StudentTLoss()`, limits the influence of wrong measurements. The fit then starts from `start_count` small sets of the data and takes the best one.
- `standard_deviation` is the one of a measured number with the weight 1. If it is not given, the fit estimates it from the residuals.

# Example

```julia
result = fit_projective_map(PGaGeometricSpace(3), PGaGeometricSpace(2); points = x => image, loss = StudentTLoss())
camera_parameters(result.map).calibration
```
"""
function fit_projective_map(input::PGaGeometricSpace, output::PGaGeometricSpace = input; points = nothing, lines = nothing, weights = nothing,
                            line_weights = nothing, is_affine::Bool = false, loss = nothing, standard_deviation = nothing,
                            start_count::Integer = 200, max_iterations::Integer = 100, tolerance::Real = 1e-10)
    n, q = Geometry.dimensions(input), Geometry.dimensions(output)
    source, target = something(points, nothing => nothing)
    first_lines, target_lines = something(lines, () => ())
    x, y = point_columns(source, n, "source"), point_columns(target, q, "target")
    all(l -> length(l) == 2 && all(p -> length(p) == n, l), first_lines) && all(l -> length(l) == 2 && all(p -> length(p) == q, l), target_lines) ||
        throw(DimensionMismatch("Each line needs two points with $n numbers, and its image two points with $q numbers."))
    size(x, 2) == size(y, 2) && length(first_lines) == length(target_lines) && size(x, 2) + length(first_lines) > 0 ||
        throw(ArgumentError("Every source needs one target."))
    isempty(first_lines) || q == 2 || throw(ArgumentError("Lines need a plane as the output space."))
    d = MapFitData(x, y, first_lines, target_lines, checked_weights(weights, size(x, 2)), checked_weights(line_weights, length(first_lines)), true)
    family = is_affine ? AffineFamily(shape(d), true) : ProjectiveFamily(shape(d))
    return solve_map_fit(d, family; loss, standard_deviation, start_count, max_iterations, tolerance) do a, c
        PGaProjectiveMap(input, output, a), c
    end
end
