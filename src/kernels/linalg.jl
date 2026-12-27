# Dense linear algebra: Schur forms, exponentials of skew matrices, pseudo-inverses, Procrustes problems, principal
# angles and random matrices.

# ---------------------------------------------------------------------------------------------- Schur form

"""
    real_schur(a) -> (t, q)

Real Schur form `A = Q T Qᵀ`.
"""
function real_schur(a::Mat)
    isempty(a) && return zeros(0, 0), zeros(0, 0)
    f = schur(Matrix{Float64}(a))
    return Matrix{Float64}(f.T), Matrix{Float64}(f.Z)
end

"""Sizes (1 or 2) of the diagonal blocks of a quasi-triangular matrix."""
function elementary_block_sizes(t::Mat)
    n = size(t, 1)
    sizes = Int[]
    i = 1
    while i <= n
        push!(sizes, i < n && t[i+1, i] != 0.0 ? 2 : 1)
        i += sizes[end]
    end
    return sizes
end

"""
    order_real_schur(t, q, select) -> (q, t) or nothing

Reorder a real Schur form so that the selected blocks come first. Selecting either column of a 2×2 block selects the block.
Returns `nothing` if LAPACK rejects a swap because the blocks are too close.
"""
function order_real_schur(t::Mat, q::Mat, select::AbstractVector{Bool})
    sel = LinearAlgebra.BlasInt.(select)
    i = 1
    for s in elementary_block_sizes(t)
        s == 2 && (sel[i] = sel[i+1] = max(sel[i], sel[i+1]))
        i += s
    end
    try
        r = LinearAlgebra.LAPACK.trsen!(sel, Matrix{Float64}(t), Matrix{Float64}(q))
        return r[2], r[1]
    catch e
        e isa LinearAlgebra.LAPACKException || rethrow()
        return nothing
    end
end

"""
    leading_schur_basis(a, predicate)

Orthonormal basis of the invariant subspace of `a` for the eigenvalues λ with `predicate(λ)`, or `nothing`.
"""
function leading_schur_basis(a::Mat, predicate)
    f = schur(Matrix{Float64}(a))
    select = Bool[predicate(l) for l in complex.(f.values)]
    r = order_real_schur(f.T, f.Z, select)
    return r === nothing ? nothing : r[1][:, 1:count(select)]
end

# --------------------------------------------------------------------- exponentials of skew-symmetric matrices

"""`(u1, u2, w)` for the term `w (u1 u2ᵀ − u2 u1ᵀ)` of a skew-symmetric matrix, with orthonormal `u1` and `u2`."""
const SkewPlane = Tuple{Vector{Float64},Vector{Float64},Float64}

"""
    skew_planes(k) -> Vector{SkewPlane}

The invariant planes of a skew-symmetric matrix `K = Σ w (u1 u2ᵀ − u2 u1ᵀ)`, with `w > 0`.
"""
function skew_planes(skew::Mat)
    n = size(skew, 1)
    planes = SkewPlane[]
    n < 2 && return planes
    k = skew_part(skew)
    scale = norm(k)
    isfinite(scale) || throw(ArgumentError("Matrix contains NaN or infinity."))
    scale == 0.0 && return planes
    block_tolerance = 64eps() * scale
    t, q = n == 2 ? (k, eye(2)) : real_schur(k)
    i = 1
    while i <= n
        if i < n && abs(t[i+1, i]) > block_tolerance
            w = 0.5 * (t[i, i+1] - t[i+1, i])
            u1, u2 = q[:, i], q[:, i+1]
            w < 0.0 && ((u1, u2, w) = (u2, u1, -w))
            w > block_tolerance && push!(planes, (u1, u2, w))
            i += 2
        else
            i += 1
        end
    end
    return planes
end

"""
    exp_matrix_from_skew_planes(planes, n)

`exp(K)` from the planes of K: `I + Σ sin(w)(u1 u2ᵀ − u2 u1ᵀ) − 2 sin²(w/2)(u1 u1ᵀ + u2 u2ᵀ)`.
"""
function exp_matrix_from_skew_planes(planes, n::Integer)
    result = eye(n)
    for (a, b, w) in planes
        h = sin(0.5 * w)
        result .+= sin(w) .* wedge_matrix(a, b) .- (2.0 * h * h) .* (a * a' .+ b * b')
    end
    return result
end

"""Exponential of the skew part of a matrix, orthogonal to working precision."""
exp_of_skew_symmetric(a::Mat) = exp_matrix_from_skew_planes(skew_planes(a), size(a, 1))

"""Matrix exponential that returns NaN entries, instead of raising an error, if the result overflows."""
function general_exp(a::Mat)
    isempty(a) && return zeros(0, 0)
    all(isfinite, a) || return fill(NaN, size(a))
    try
        return exp(Matrix{Float64}(a))
    catch e
        e isa ArgumentError || rethrow()
        return fill(NaN, size(a))
    end
end

# Coefficients of the Padé approximation of degree 13
const PADE_13 = Tuple(Float64(factorial(big(26 - k)) * factorial(big(13)) / (factorial(big(26)) * factorial(big(13 - k)) * factorial(big(k)))) for k in 0:13)

"""
Matrix exponential by scaling to the 1-norm 2 or less, the Padé approximation of degree 13 and squaring. The function `exp` of the standard library scales
less and can lose three digits for norms between 3 and 20.
"""
function matrix_exponential(a::Mat)
    n = LinearAlgebra.checksquare(a)
    size = opnorm(Matrix{Float64}(a), 1)
    isfinite(size) || throw(ArgumentError("The matrix must be finite."))
    squarings = max(last(frexp(size)) - 1, 0)
    x = ldexp.(Matrix{Float64}(a), -squarings)
    square = x * x
    even, odd = PADE_13[13] * eye(n), PADE_13[14] * eye(n)
    for k in 10:-2:0
        even, odd = even * square + PADE_13[k+1] * I, odd * square + PADE_13[k+2] * I
    end
    odd = x * odd
    # This form of (V - U)⁻¹ (V + U) has smaller rounding errors, because the matrix of the system is near the identity.
    result = eye(n) + 2 * ((even - odd) \ odd)
    for _ in 1:squarings
        result = result * result
    end
    return result
end

# ------------------------------------------------------------------------------ inverses and null spaces

"""Pseudo-inverse of a symmetric matrix; eigenvalues up to `rank_tolerance · max(1, |λ|max)` count as zero."""
function symmetric_pseudo_inverse(g::Mat, rank_tolerance::Real)
    isempty(g) && return zeros(size(g))
    w, v = eigh(0.5 * (g + g'))
    cut = rank_tolerance * max(1.0, max_abs(w))
    return symmetric_congruence(v, [abs(x) > cut ? 1.0 / x : 0.0 for x in w])
end

"""Orthonormal basis of the numerical null space; singular values up to `tolerance · max(1, σ₁)` count as zero."""
function null_space_basis(a::Mat, rank_tolerance::Real)
    n = size(a, 2)
    isempty(a) && return eye(n)
    f = svd(a; full = true)
    r = count(>(rank_tolerance * max(1.0, f.S[1])), f.S)
    return f.V[:, r+1:end]
end

"""Orthonormal basis of the column span; singular values up to `rank_tolerance · σ₁` count as zero."""
function orthonormal_columns(a::Mat, rank_tolerance::Real = eps() * max(size(a)...))
    isempty(a) && return zeros(size(a, 1), 0)
    f = svd(a)
    f.S[1] > 0.0 || return zeros(size(a, 1), 0)
    return f.U[:, 1:count(>(rank_tolerance * f.S[1]), f.S)]
end

"""Euclidean-orthonormal frame of the columns from a thin QR factorisation, without a rank decision."""
orthonormalize_columns(a::Mat) = size(a, 2) == 0 ? Matrix{Float64}(a) : positive_qr(a)[1]

"""Matrix inverse from the SVD in which small singular values are cut off."""
function robust_invert(m::Mat, rank_tolerance::Real)
    f = svd(m)
    cut = max(rank_tolerance, size(m, 1) * rank_tolerance * f.S[1])
    return f.V * Diagonal([s > cut ? 1.0 / s : 0.0 for s in f.S]) * f.U'
end

"""
    reciprocal_frame(frame, rank_tolerance, inverse_gram_product = identity)

`X` with `Xᵀ M F = I` in the span of F, or `nothing` if the columns are not independent enough.

`F = Q R` gives `X = L R⁻ᵀ` with `L = Q (QᵀMQ)⁻¹`, which the function `inverse_gram_product` computes from Q. The Gram matrix of
F itself would square its condition number.
"""
function reciprocal_frame(frame::Mat, rank_tolerance::Real, inverse_gram_product = identity)
    n, k = size(frame)
    k > n && return nothing
    k == 0 && return Matrix{Float64}(frame)
    lengths = column_norms(frame)
    all(x -> x > 0.0 && isfinite(x), lengths) || return nothing
    scaling = [last(frexp(x)) for x in lengths]'     # power-of-two scaling is exact
    q, r = thin_qr(ldexp.(frame, -scaling))
    all(x -> abs(x) > rank_tolerance, diag(r)) || return nothing
    left = inverse_gram_product(q)
    left === nothing && return nothing
    return ldexp.(Matrix((UpperTriangular(r) \ left')'), -scaling)
end

"""
    refine_smallest_singular_vector(a, v)

One step of inverse iteration, `v ← (AᵀA)⁻¹ v`, for the last right singular vector of `a`.

The SVD finds this vector with an absolute error, which can hide its small components if the columns of A have very
different lengths. The triangular solves with `A = QR` keep them.
"""
function refine_smallest_singular_vector(a::Mat, v::Vec)
    size(a, 1) < size(a, 2) && return v
    r = UpperTriangular(thin_qr(a)[2])
    any(iszero, diag(r)) && return v
    x = r \ (r' \ v)
    m = max_abs(x)
    (m > 0.0 && isfinite(m)) || return v
    return normalize(x / m)
end

# ---------------------------------------------------------------------------------------- Procrustes problems

# Newton refinement of a Procrustes solution for frames with small residuals.
#
# The SVD of the cross-covariance B Aᵀ loses accuracy in proportion to the square of the condition number of the frame. A
# Newton step uses only the residual E = B − R A and removes that error: with A = P Σ Kᵀ the correction is exp(Ω) R, where in
# the basis R P the skew matrix Ω has the entries (F_ij σ_j − σ_i F_ji) / (σ_i² + σ_j²) with F = (R P)ᵀ E K. Frames with
# large residuals are returned unchanged.
function refine_frame_isometry(isometry::Mat, frame_a::Mat, frame_b::Mat)
    n = size(frame_a, 1)
    size(frame_a, 2) == 0 && return isometry
    f = svd(frame_a; full = true)
    r = count(>(1e-12 * f.S[1]), f.S)
    r == 0 && return isometry
    p, k = f.U, f.V[:, 1:r]
    sigma = [f.S[1:r]; zeros(n - r)]
    result = isometry
    for _ in 1:2
        basis = result * p
        g = zeros(n, n)
        g[:, 1:r] = basis' * ((frame_b - result * frame_a) * k)
        # Valid only while the residual is small against the length of the frame in each direction.
        all(norm(view(g, :, j)) <= 1e-3 * sigma[j] for j in 1:r) || return result
        omega = zeros(n, n)
        for j in 1:n, i in 1:n
            total = sigma[i]^2 + sigma[j]^2
            total > 0.0 && (omega[i, j] = (g[i, j] * sigma[j] - g[j, i] * sigma[i]) / total)
        end
        all(isfinite, omega) || return result
        updated = (basis + basis * (omega + 0.5 * omega * omega)) * p'
        # One step back to the nearest orthogonal matrix.
        result = updated + 0.5 * updated * (I - updated' * updated)
        max_abs(omega) <= 1e-9 && break
    end
    return result
end

# Minimising Σ wᵢ |R aᵢ − bᵢ|² is the unweighted problem for the frames with columns scaled by √wᵢ.
weighted_frame(f::Mat, ::Nothing) = f
weighted_frame(f::Mat, weights) = f .* sqrt.(as_vector(weights))'

"""
    optimal_euclidean_frame_isometry(a, b, weights = nothing)

Orthogonal matrix R with the smallest `Σ wᵢ ‖R aᵢ − bᵢ‖²` (orthogonal Procrustes problem).
"""
function optimal_euclidean_frame_isometry(a::Mat, b::Mat, weights = nothing)
    a, b = weighted_frame(a, weights), weighted_frame(b, weights)
    f = svd(b * a')
    return refine_frame_isometry(f.U * f.Vt, a, b)
end

"""
    optimal_euclidean_frame_rotation(a, b, weights = nothing)

Rotation matrix R (determinant 1) with the smallest `Σ wᵢ ‖R aᵢ − bᵢ‖²` (Kabsch algorithm).
"""
function optimal_euclidean_frame_rotation(a::Mat, b::Mat, weights = nothing)
    a, b = weighted_frame(a, weights), weighted_frame(b, weights)
    f = svd(b * a')
    r = f.U * f.Vt
    if det(r) < 0.0
        # This is not the unconstrained minimum, so the refinement does not apply to it.
        u = copy(f.U)
        u[:, end] .*= -1.0
        return u * f.Vt
    end
    return refine_frame_isometry(r, a, b)
end

"""
    align_orthonormal_frame(source, target, zero_tolerance) -> (S * source, S)

Align `source` with `target` by the orthogonal matrix S that minimises `‖S source − target‖`.
"""
function align_orthonormal_frame(source::Mat, target::Mat, zero_tolerance::Real)
    size(source) == size(target) || throw(DimensionMismatch("Frames must have the same size."))
    if size(source, 2) == 0 || norm(target - source) <= zero_tolerance * max(1.0, norm(source))
        return Matrix{Float64}(source), eye(size(source, 1))
    end
    s = optimal_euclidean_frame_isometry(source, target)
    return s * source, s
end

"""
    optimal_euclidean_subspace_rotation(qa, qb)

The direct rotation that takes the span of the orthonormal frame `qa` to the span of `qb`. Each principal pair is
rotated by its principal angle inside the plane that it spans, and the complement of all those planes is fixed.
"""
function optimal_euclidean_subspace_rotation(qa::Mat, qb::Mat)
    n = size(qa, 1)
    r = eye(n)
    size(qa, 2) == 0 && return r
    f = svd(qa' * qb)
    ua, vb = qa * f.U, qb * f.V
    for j in axes(ua, 2)
        a, b = ua[:, j], vb[:, j]
        c = clamp(dot(a, b), -1.0, 1.0)
        w = b - c * a
        s = norm(w)
        s <= 1e-15 && continue
        w /= s
        r += (c - 1.0) * (a * a' + w * w') + s * wedge_matrix(w, a)
    end
    return r
end

# -------------------------------------------------------------------------------------------- principal angles

# Upper bound on the noise that the residual computation can add to a direction whose true principal sine is zero.
# Each entry of the refined residual carries at most (large_count + 1)/2 rounding units, and the spectral norm of an
# n × k matrix of such noise is at most (√n + √k) times that. The factor 8 absorbs differences between BLAS libraries.
principal_sine_noise_floor(n::Integer, angle_count::Integer, large_count::Integer) =
    8.0 * (sqrt(n) + sqrt(angle_count)) * (large_count + 1) * eps()

"""
    euclidean_principal_angles(qa, qb) -> Vector

Principal angles between the spans of two orthonormal frames, in ascending order.

Large angles come from the cosines, the singular values of `QaᵀQb`, and small ones from the sines, the singular values of the
residual, so both ends are accurate. A second projection removes the rounding error of the first residual. A sine at the level
of the rounding error is reported as the angle 0. Two lines use `θ = 2 asin(‖b ∓ a‖/2)`, which is accurate for all angles.
"""
function euclidean_principal_angles(qa::Mat, qb::Mat)
    small, large = size(qa, 2) <= size(qb, 2) ? (qa, qb) : (qb, qa)
    n, k = size(small)
    k == 0 && return Float64[]
    if size(large, 2) == 1
        a, b = large[:, 1], small[:, 1]
        d = dot(a, b) >= 0.0 ? b - a : b + a
        return [2.0 * asin(min(1.0, norm(d) / 2.0))]
    end
    c = large' * small
    cosines = clamp.(svdvals(c), 0.0, 1.0)              # descending
    residual = small - large * c
    residual -= large * (large' * residual)
    sines = sort!(clamp.(svdvals(residual), 0.0, 1.0))  # ascending, so both lists follow the same angles
    noise = principal_sine_noise_floor(n, k, size(large, 2))
    angles = map(1:k) do i
        cosines[i]^2 < 0.5 && return acos(cosines[i])
        s = i <= length(sines) ? sines[i] : 0.0
        return s <= noise ? 0.0 : asin(s)
    end
    return sort!(angles)
end

"""
    largest_principal_sine(qa, qb)

Sine of the largest principal angle between two subspaces of the same dimension; exactly 0 if they agree to rounding.
"""
function largest_principal_sine(qa::Mat, qb::Mat)
    if size(qa, 2) == size(qb, 2) == 1
        a, b = qa[:, 1], qb[:, 1]
        c = dot(a, b)
        d = c >= 0.0 ? b - a : b + a
        return min(1.0, norm(d) * sqrt(0.5 * (1.0 + min(1.0, abs(c)))))
    end
    residual = qb - qa * (qa' * qb)
    residual -= qa * (qa' * residual)
    isempty(residual) && return 0.0
    s = opnorm(residual)
    noise = principal_sine_noise_floor(size(qa, 1), min(size(qa, 2), size(qb, 2)), size(qa, 2))
    return s <= noise ? 0.0 : min(1.0, s)
end

# ---------------------------------------------------------------------------------------------- random matrices

"""Uniform random number in `[lo, hi)`."""
uniform(rng::AbstractRNG, lo::Real, hi::Real) = lo + (hi - lo) * rand(rng)

"""Skew-symmetric matrix with uniform entries in `[lo, hi)` above the diagonal."""
function random_skew_matrix(rng::AbstractRNG, n::Integer, lo::Real = -1.0, hi::Real = 1.0)
    a = zeros(n, n)
    for i in 1:n, j in i+1:n
        a[i, j] = uniform(rng, lo, hi)
        a[j, i] = -a[i, j]
    end
    return a
end

"""Random `n × k` matrix with orthonormal columns, uniform with respect to rotations."""
random_orthogonal_matrix(rng::AbstractRNG, n::Integer, k::Integer = n) = positive_qr(randn(rng, n, k))[1]

"""Random direction scaled to the length `|scale|`."""
function random_direction(rng::AbstractRNG, n::Integer, scale::Real = 1.0)
    while true
        v = [uniform(rng, -1.0, 1.0) for _ in 1:n]
        len = norm(v)
        len > 0.0 && return v * (scale / len)
    end
end
