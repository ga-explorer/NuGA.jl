# Isometries that fit one frame to another, and reciprocal frames.

"""
    get_reciprocal_frame(space, F)

The frame X in the span of F with `Xᵀ M F = I`. For dependent columns or a singular Gram matrix, the pseudo-inverse of the Gram
matrix is used.
"""
function get_reciprocal_frame(s::Space, frame)
    f = check_columns(s, frame)
    x = reciprocal_frame(f, tolerances(s).rank, is_euclidean(s) ? identity : q -> inverse_gram_product(s, q))
    return x === nothing ? f * symmetric_pseudo_inverse(get_metric_gram_matrix(s, f), tolerances(s).rank) : x
end

# Q (Qᵀ M Q)⁻¹ for an orthonormal frame Q, or nothing if the Gram matrix is singular to the tolerance.
function inverse_gram_product(s::Space, q::Mat)
    l, v = eigh(get_metric_gram_matrix(s, q))
    minimum(abs, l) > tolerances(s).rank * max(metric_entry_scale(s), max_abs(l)) || return nothing
    return ((q * v) ./ l') * v'
end

function check_frame_pair(s::Space, a, b)
    fa, fb = check_columns(s, a), check_columns(s, b)
    size(fa) == size(fb) || throw(DimensionMismatch("The frames must have the same number of vectors."))
    return fa, fb
end

frames_agree(s::Space, a::Mat, b::Mat) = norm(b - a) <= tolerances(s).geometric * max(1.0, norm(a))

"""
    get_optimal_frame_isometry_matrix(space, A, B, weights = nothing)

Isometry R of the metric that maps the frame A to the frame B.

For a positive definite metric R minimises `Σ wᵢ ‖R aᵢ − bᵢ‖²` in the metric norm. For other metrics that sum has no useful
minimum: R is the isometry nearest to the linear map between the frames, found by the metric version of Newton's iteration
for the polar decomposition, and the weights are not used. If the frames are related by an isometry, R maps A to B exactly.
"""
get_optimal_frame_isometry_matrix(s::Space, a, b, weights = nothing) = optimal_frame_map(s, a, b, weights, false)

"""
    get_optimal_frame_rotation_matrix(space, A, B, weights = nothing)

As [`get_optimal_frame_isometry_matrix`](@ref), with determinant 1.
"""
get_optimal_frame_rotation_matrix(s::Space, a, b, weights = nothing) = optimal_frame_map(s, a, b, weights, true)

euclidean_fit(proper::Bool) = proper ? optimal_euclidean_frame_rotation : optimal_euclidean_frame_isometry

function optimal_frame_map(s::Space, frame_a, frame_b, weights, proper::Bool)
    a, b = check_frame_pair(s, frame_a, frame_b)
    weights === nothing || length(weights) == size(a, 2) || throw(DimensionMismatch("One weight for each vector is required."))
    if is_positive_definite(s)
        r = euclidean_fit(proper)(map_to_canonical(s, a), map_to_canonical(s, b), weights)
        return map_operator_from_canonical(s, r)
    end
    frames_agree(s, a, b) && return eye(dimensions(s))
    is_degenerate(s) && return degenerate_frame_map(s, a, b, proper)
    return newton_frame_map(s, a, b, proper)
end

function newton_frame_map(s::Space, a::Mat, b::Mat, proper::Bool)
    fit = euclidean_fit(proper)
    x = initial_frame_map(s, a, b, fit, proper)
    polar = nearest_metric_isometry(s, x)
    if polar === nothing
        fallback = fit(a, b)
        is_isometry(s, fallback) || accuracy_warning(
            "The Newton iteration did not converge; the Euclidean optimum is returned, which is not an isometry of this metric.")
        return fallback
    end
    if proper && is_definite(s) && det(polar) <= 0.0
        r = map_operator_to_canonical(s, x)     # nearest rotation in canonical coordinates, where M = -I
        f = svd(r)
        u = copy(f.U)
        det(f.U * f.Vt) < 0.0 && (u[:, end] .*= -1.0)
        return map_operator_from_canonical(s, u * f.Vt)
    end
    return polar
end

# Linear map with A ↦ B that is close to an isometry on the complement of the frames.
function initial_frame_map(s::Space, a::Mat, b::Mat, fit, proper::Bool)
    n = dimensions(s)
    ra = get_reciprocal_frame(s, a)
    xa = b * apply_metric(s, ra)'
    size(a, 2) >= n && return xa
    e = fit(a, b)
    ca, cb = metric_complement(s, a), metric_complement(s, b)
    if ca !== nothing && cb !== nothing && size.(ca) == size.(cb)
        x = xa
        for (pa, pb, sign) in ((ca[1], cb[1], 1.0), (ca[2], cb[2], -1.0))
            size(pa, 2) == 0 && continue
            f = svd(pb' * (e * pa))
            x += sign * pb * (f.U * f.Vt) * apply_metric(s, pa)'
        end
        if proper && det(x) < 0.0
            w = size(ca[1], 2) > 0 ? ca[1][:, end] : ca[2][:, end]
            x *= I - (2.0 / inner_product(s, w, w)) * w * apply_metric(s, w)'
        end
        return x
    end
    rb = get_reciprocal_frame(s, b)
    return xa + (I - b * apply_metric(s, rb)') * e * (I - a * apply_metric(s, ra)')
end

# Orthonormal vectors of positive and of negative square that span the M-orthogonal complement of a frame, or nothing.
function metric_complement(s::Space, frame::Mat)
    n, k = size(frame)
    0 < k < n || return nothing
    rank = tolerances(s).rank
    f = svd(apply_metric(s, frame)'; full = true)
    f.S[1] > 0.0 && f.S[k] > rank * f.S[1] || return nothing
    c = f.V[:, k+1:end]
    l, v = eigh(get_metric_gram_matrix(s, c))
    minimum(abs, l) > rank * max(1.0, max_abs(l)) || return nothing
    q = (c * v) ./ sqrt.(abs.(l))'
    return q[:, l .> 0.0], q[:, l .< 0.0]
end

# Newton iteration X ← ½ (μ X + X⁻* / μ) with X⁻* = M⁻¹ X⁻ᵀ M for the isometry nearest to X, or nothing.
function nearest_metric_isometry(s::Space, x::Mat)
    n = dimensions(s)
    t = tolerances(s)
    q = Matrix{Float64}(x)
    previous = Inf
    scaling = true
    for iteration in 1:30
        all(isfinite, q) || return nothing
        f = lu(q; check = false)
        issuccess(f) || return nothing
        inverse = inv(f)
        all(isfinite, inverse) && opnorm(q, 1) * opnorm(inverse, 1) <= 1.0 / eps() || return nothing
        mu = 1.0
        if scaling
            mu = exp(-sum(log ∘ abs, diag(f.U)) / n)
            if !isfinite(mu) || abs(mu - 1.0) <= t.equivalence
                mu, scaling = 1.0, false
            end
        end
        next = 0.5 * (mu * q + metric_matrix_inverse(s) * (inverse' * metric_matrix(s)) / mu)
        difference = norm(next - q)
        isfinite(difference) || return nothing
        difference <= t.convergence * max(1.0, norm(next)) && return next
        # An ill-conditioned isometry stops improving at the rounding error of its norm, above the fixed tolerance.
        difference >= previous && iteration > 6 && return is_isometry(s, next) ? next : nothing
        previous, q = difference, next
    end
    return is_isometry(s, q) ? q : nothing
end

# In coordinates (regular, radical) an isometry of a degenerate metric is [K 0; W Y] with an isometry K of the regular part and
# free W and Y. K is fitted on the regular coordinates, [W Y] by least squares.
function degenerate_frame_map(s::Space, a::Mat, b::Mat, proper::Bool)
    n = dimensions(s)
    eta, rank = canonical_space(s).eta, tolerances(s).rank
    regular, radical = findall(!iszero, eta), findall(iszero, eta)
    ya, yb = map_to_canonical(s, a), map_to_canonical(s, b)
    q = eye(n)
    if !isempty(regular)
        q[regular, regular] = optimal_frame_map(CanonicalQuadraticSpace(eta[regular], tolerances(s)),
                                                ya[regular, :], yb[regular, :], nothing, proper)
    end
    change = yb[radical, :] - ya[radical, :]
    rows = eye(n)[radical, :] + change * pinv(ya; rtol = rank)
    y = rows[:, radical]
    if cond(y) >= 1.0 / rank || (proper && det(y) <= 0.0)
        # Keep Y = I, so that the result is invertible.
        rows = eye(n)[radical, :]
        isempty(regular) || (rows[:, regular] = change * pinv(ya[regular, :]; rtol = rank))
    end
    q[radical, :] = rows
    return map_operator_from_canonical(s, q)
end

"""
    get_optimal_subspace_rotation_matrix(space, A, B)

Rotation that takes the span of A to the span of B. For the Euclidean metric it is the direct rotation, which turns each
principal direction by its principal angle.
"""
function get_optimal_subspace_rotation_matrix(s::Space, frame_a, frame_b)
    a, b = check_frame_pair(s, frame_a, frame_b)
    if is_positive_definite(s)
        qa, qb = orthonormalize_columns(map_to_canonical(s, a)), orthonormalize_columns(map_to_canonical(s, b))
        return map_operator_from_canonical(s, optimal_euclidean_subspace_rotation(qa, qb))
    end
    qa, qb = orthonormalize_columns(a), orthonormalize_columns(b)
    f = svd(qa' * qb)
    return get_optimal_frame_rotation_matrix(s, qa * f.U, qb * f.V)
end

"""
    align_bases(space, source, target) -> (R * source, R)

Isometry R that fits the source frame to the target frame, and the moved frame.
"""
function align_bases(s::Space, source, target)
    a, b = check_frame_pair(s, source, target)
    is_euclidean(s) && return align_orthonormal_frame(a, b, tolerances(s).zero)
    r = get_optimal_frame_isometry_matrix(s, a, b)
    return r * a, r
end
