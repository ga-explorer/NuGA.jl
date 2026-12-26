# Covariances as blades, for the analysis of linear filters.
#
# The covariance P of n coordinates is the subspace of all vectors (P y, y) of a space with 2n dimensions. An exact state is the subspace of the
# vectors (0, y), and a completely unknown one is the subspace of the vectors (x, 0). The principal angles to the first one have the eigenvalues of
# P as tangents, so nothing special happens at 0 or infinity. One step of the filter is a linear relation between such subspaces.

"""An orthonormal basis of the `rank` strongest directions of the columns."""
span_of(columns, rank) = full_svd(columns).U[:, 1:rank]
"""An orthonormal basis of the vectors that the matrix, whose size is about 1, maps to zero."""
function kernel_of(a, tolerance = 1e-13)
    f = full_svd(a)
    return f.V[:, rank_of(f.S, tolerance)+1:end]
end
"""The pairs (a, c) for which some b has (a, b) in the first relation and (b, c) in the second one."""
function follow(first, second)
    k = size(first, 2)
    top, bottom = 1:k, k+1:2k
    both = kernel_of([first[bottom, :] -second[top, :]])
    return span_of([first[top, :] * both[top, :]; second[bottom, :] * both[bottom, :]], k)
end

"""
    covariance_blade(covariance)

The blade of the vectors `(P y, y)` in the Euclidean space with 2n dimensions. `covariance` is a [`Covariance`](@ref), also with unknown directions,
or a matrix.
"""
function covariance_blade(p::Covariance)
    n, q = size(p.unknown)
    u = full_svd(p.unknown).U
    y = u[:, q+1:end]
    return subspace(euclidean(2n), span_of([p.root*(p.root'*y) u[:, 1:q]; y zeros(n, q)], n))
end
covariance_blade(p::AbstractMatrix) = covariance_blade(covariance_from_matrix(p))
"""The covariance of a blade, the inverse of [`covariance_blade`](@ref)."""
covariance_of_blade(blade::Subspace) = covariance_of(basis_matrix(blade))
function covariance_of(q::AbstractMatrix)
    n = size(q, 2)
    size(q, 1) == 2n || throw(ArgumentError("the blade needs the dimension n in a space with 2n dimensions"))
    a = q[1:n, :]
    f = full_svd(q[n+1:end, :])
    known = 1:rank_of(f.S, 1e-13)
    unknown = a * f.V[:, length(known)+1:end]
    # For x = P y and y = B c, the matrix of P on the known directions is A B' in the basis of the singular vectors.
    u = f.U[:, known]
    p = (u' * a * f.V[:, known]) ./ f.S[known]'
    limit = 1e-6 * maximum(abs, p; init = 1.0)
    e = eigen(Symmetric(0.5 * (p + p')))
    (maximum(abs, p - p'; init = 0.0) > limit || minimum(e.values; init = 0.0) < -limit) &&
        throw(ArgumentError("the blade does not belong to a covariance"))
    return Covariance(u * e.vectors .* sqrt.(max.(e.values, 0.0))', unknown)
end

"""
    covariance_distance(first, second)

The invariant distance `√Σ log² λ` of two covariances, with the eigenvalues λ of `P₁⁻¹ P₂`.

It does not depend on the coordinates of the state. No step of a filter makes it larger. It is infinite if one of them is singular or has unknown
directions.
"""
function covariance_distance(first, second)
    a, b = (p isa Covariance ? p : covariance_from_matrix(p) for p in (first, second))
    dimension(a) == dimension(b) || throw(ArgumentError("the covariances need the same dimension"))
    is_finite(a) && is_finite(b) || return Inf
    try
        whitening(b)
        return 2 * norm(log.(svdvals(whitening(a) * b.root)))
    catch error
        error isa ArgumentError || rethrow()
        return Inf
    end
end

"""
The covariances of a filter after a long time.

- `prediction`: the covariance before a measurement. It solves the discrete algebraic Riccati equation.
- `estimate`: the covariance after a measurement.
- `gain`: the matrix K with `x̂ + K (z - H x̂)` as the estimate.
- `closed_loop`: the matrix `F (1 - K H)` of the prediction error. The filter forgets its start if all eigenvalues are inside the unit circle.
- `is_stable`: true if the filter forgets its start.
"""
struct SteadyState
    prediction::Covariance{Float64}
    estimate::Covariance{Float64}
    gain::Matrix{Float64}
    closed_loop::Matrix{Float64}
    is_stable::Bool
end

"""
    FilterStep(matrix, noise, measurement_matrix = nothing, measurement_noise = nothing)

A measurement and then a step in time as a linear relation between the blades of covariances.

The system is `x' = F x + w` and `z = H x + v`. `noise` and `measurement_noise` are the covariances of w and v. Singular matrices are allowed. The
functions [`apply_steps`](@ref) and [`steady_state`](@ref) are for analysis. To run a filter, use [`LinearKalmanFilter`](@ref).
"""
struct FilterStep
    matrix::Matrix{Float64}
    noise::Covariance{Float64}
    measurement_matrix::Matrix{Float64}
    measurement_noise::Covariance{Float64}
    relation::Matrix{Float64}
    function FilterStep(matrix::AbstractMatrix, noise, measurement_matrix = nothing, measurement_noise = nothing)
        n = size(matrix, 1)
        size(matrix, 2) == n || throw(ArgumentError("the matrix must be square"))
        h = measurement_matrix === nothing ? zeros(0, n) : Matrix{Float64}(measurement_matrix)
        q, r = without_sources(covariance(noise, n)), without_sources(covariance(measurement_noise, size(h, 1)))
        is_finite(q) && is_finite(r) || throw(ArgumentError("the noise must have a finite covariance"))
        return new(matrix, q, h, r, step_relation(matrix, q, h, r, ones(n)))
    end
end
dimension(s::FilterStep) = size(s.matrix, 1)

"""An orthonormal basis of the pairs of a vector before and a vector after the step."""
function step_relation(matrix, noise, measurement_matrix, measurement_noise, units)
    n = length(units)
    f = matrix .* units' ./ units
    q = noise.root ./ units
    h, r = measurement_matrix .* units', measurement_noise.root
    sizes = row_norms([h r])
    sizes = ifelse.(sizes .> 0, sizes, 1.0)
    h, r = h ./ sizes, r ./ sizes
    one, zero = eye(n), zeros(n, n)
    prediction = [one zero; zero f'; f q*q'; zero one] # (x, F' y) to (F x + Q y, y)
    isempty(h) && return span_of(prediction, 2n)
    # (x, y) to (x, y + H' μ) with R μ = H x
    joint = [h -r * r']
    free = kernel_of(joint, 1e-14 * opnorm(joint))
    x, mu = free[1:n, :], free[n+1:end, :]
    update = [x zero; zeros(size(x)) one; x zero; h'*mu one]
    return follow(span_of(update, 2n), span_of(prediction, 2n))
end

"""
    apply_steps(step, blade, count = 1)

The blade of the covariance after `count` steps. The number of operations grows like the logarithm of `count`.
"""
function apply_steps(s::FilterStep, blade::Subspace, count::Integer = 1)
    n = dimension(s)
    q, relation = basis_matrix(blade), s.relation
    size(q) == (2n, n) || throw(ArgumentError("the blade does not belong to a covariance of this state"))
    count >= 0 || throw(ArgumentError("the number of steps must not be negative"))
    while count > 0
        isodd(count) && (q = image_of(relation, q))
        count >>= 1
        count > 0 && (relation = follow(relation, relation))
    end
    return subspace(euclidean(2n), q)
end
function image_of(relation, q)
    n = size(q, 2)
    # The part of the pairs whose first vector is in the subspace.
    across = full_svd(q).U[:, n+1:end]
    return span_of(relation[2n+1:end, :] * kernel_of(across' * relation[1:2n, :]), n)
end

"""
    steady_state(step::FilterStep)

The covariances after a long time from an unknown start, as a [`SteadyState`](@ref).

The relation of a step is doubled until the number of steps has no influence any more. No matrix is inverted, so the method also works for a singular
F and for exact measurements. Directions that no measurement shows stay unknown if they do not decay.
"""
function steady_state(s::FilterStep)
    n, lost = dimension(s), lost_directions(s)
    if !isempty(lost)
        # These directions stay unknown, and they have no influence on the others.
        rest = full_svd(lost).U[:, size(lost, 2)+1:end]
        p = unknown_covariance(lost)
        if !isempty(rest)
            small = FilterStep(rest' * s.matrix * rest, propagate(s.noise, rest'), s.measurement_matrix * rest, s.measurement_noise)
            p = Covariance(rest * steady_state(small).prediction.root, lost)
        end
        return steady_result(s, p)
    end
    units, p = ones(n), zero_covariance(n)
    for _ in 1:2
        scaled = doubled(step_relation(s.matrix, s.noise, s.measurement_matrix, s.measurement_noise, units))
        p = Covariance(units .* scaled.root, units .* scaled.unknown)
        # The angles are most accurate for covariances near 1.
        units = [isfinite(d) && d > 0 ? d : 1.0 for d in deviations(p)]
    end
    for _ in 1:2
        # One step with square roots removes most rounding errors of the products.
        p = propagate(Conditioning(p, s.measurement_matrix, s.measurement_noise).posterior, s.matrix) + s.noise
    end
    for _ in 1:4
        result = steady_result(s, p)
        result.is_stable || break
        # Newton's method: the covariance of a filter that always uses this gain, as a sum without subtractions.
        p = stationary_covariance(result.closed_loop, [s.noise.root s.matrix * result.gain * s.measurement_noise.root])
    end
    return steady_result(s, p)
end
function steady_result(s::FilterStep, p::Covariance)
    c = Conditioning(p, s.measurement_matrix, s.measurement_noise)
    k = gain(c)
    loop = s.matrix * (I - k * s.measurement_matrix)
    return SteadyState(p, c.posterior, k, loop, is_finite(p) && maximum(abs, eigvals(loop); init = 0.0) < 1 - 1e-9)
end
function doubled(relation)
    n = size(relation, 2) ÷ 2
    # Every positive definite start has the same limit as an unknown one, and it also forgets directions that only decay.
    blade, change = image_of(relation, [eye(n); eye(n)] ./ sqrt(2)), Inf
    for _ in 1:60
        last, blade = blade, image_of(relation, blade)
        before, change = change, norm(blade - last * (last' * blade))
        # The changes decrease until only rounding errors are left.
        (change <= 1e-15 || change <= 1e-7 && change >= 0.4 * before) && break
        relation = follow(relation, relation)
    end
    return covariance_of(blade)
end
"""The directions that no measurement shows and that do not decay."""
function lost_directions(s::FilterStep)
    n = dimension(s)
    if isempty(s.measurement_matrix)
        basis = eye(n)
    else
        missing_part = observability(s.matrix, s.measurement_matrix).missing_directions
        basis = missing_part === nothing ? zeros(n, 0) : basis_matrix(missing_part)
    end
    isempty(basis) && return basis
    f = schur(basis' * s.matrix * basis)
    stays = abs.(f.values) .>= 1 - 1e-6
    lost = basis * ordschur(f, stays).Z[:, 1:count(stays)]
    # The rounding errors of a zero would count as a small dependence on a coordinate.
    return ifelse.(abs.(lost) .< 1e-15, 0.0, lost)
end

"""
The test of a linear system with principal angles.

- `angles`: the principal angles between the blade of the state and the blade of an unknown or an exact state, in growing order. A zero angle
  belongs to a missing direction.
- `missing_directions`: the blade of the directions that are missing, or `nothing`.
"""
struct ObservabilityResult
    angles::Vector{Float64}
    missing_directions::Union{Nothing,Subspace}
end
"""True if no direction is missing."""
is_complete(r::ObservabilityResult) = r.missing_directions === nothing

"""
    observability(matrix, measurement_matrix; tolerance = 1e-10)

The directions of a state that no measurement shows, as an [`ObservabilityResult`](@ref).

n measurements with errors of variance 1 and without process noise turn the blade of an unknown first state by the angles of the result. The missing
directions are the first states that make no difference to any measurement. The angles depend on the units.
"""
function observability(matrix::AbstractMatrix, measurement_matrix::AbstractMatrix; tolerance::Real = 1e-10)
    n = size(matrix, 1)
    rows = [Matrix{Float64}(measurement_matrix)]
    for _ in 2:n
        push!(rows, rows[end] * matrix)
    end
    # A large or small power of F does not change the kernel.
    f = full_svd(reduce(vcat, [r ./ max(norm(r), 1e-300) for r in rows]))
    rank = rank_of(f.S, tolerance * max(f.S[1], 1e-300))
    missing_part = rank == n ? nothing : subspace(euclidean(n), f.V[:, rank+1:end])
    values = svdvals(reduce(vcat, rows))
    return ObservabilityResult(sort([i <= rank ? atan(values[i]^2) : 0.0 for i in 1:n]), missing_part)
end
"""
    reachability(matrix, noise_matrix; tolerance = 1e-10)

The directions of a state that the noise `G w` never moves, as an [`ObservabilityResult`](@ref).

n steps with the noise turn the blade of an exact state by the angles of the result. The missing directions are orthogonal to all states that the
noise can reach from zero.
"""
reachability(matrix::AbstractMatrix, noise_matrix::AbstractVecOrMat; tolerance::Real = 1e-10) =
    observability(Matrix(matrix'), Matrix(reshape(noise_matrix, size(matrix, 1), :)'); tolerance)
