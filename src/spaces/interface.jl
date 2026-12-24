# The space hierarchy, and everything that is the same for each representation of a metric.
#
# A quadratic space is ℝⁿ with a symmetric matrix M. Five types represent it:
#
#   GrassmannSpace            M = I, for work without a metric
#   EuclideanQuadraticSpace   M = I
#   CanonicalQuadraticSpace   M = diag(η) with η in {1, -1, 0}
#   SylvesterQuadraticSpace   any symmetric M, stored as Q diag(s η) Qᵀ
#   WittQuadraticSpace        pairs of null vectors and a definite tail
#
# Each type supplies `canonical_space`, the coordinate maps to that space, `metric_matrix` and `apply_metric`. The numerical
# work on isometries (exponentials, logarithms, factorisations into reflections) is done once, in canonical coordinates.

"""
    AbstractQuadraticSpace

Supertype of all spaces: ℝⁿ with a symmetric bilinear form `⟨u, v⟩ = uᵀ M v`.
"""
abstract type AbstractQuadraticSpace end

"""
    QuadraticSpace <: AbstractQuadraticSpace

Supertype of the metric spaces, that is, of all spaces except [`GrassmannSpace`](@ref).
"""
abstract type QuadraticSpace <: AbstractQuadraticSpace end

const Space = AbstractQuadraticSpace

"""
    canonical_space(space) -> CanonicalQuadraticSpace

The space `diag(η)` with the same signature that the coordinate maps of `space` lead to.
"""
function canonical_space end

"""
    map_to_canonical(space, x)

Coordinates of a vector, or of the columns of a matrix, in [`canonical_space`](@ref)`(space)`.
"""
function map_to_canonical end

"""
    map_from_canonical(space, x)

Inverse of [`map_to_canonical`](@ref).
"""
function map_from_canonical end

"""
    map_covector_to_canonical(space, x)

Apply the inverse transpose of [`map_to_canonical`](@ref), the map of covectors.
"""
function map_covector_to_canonical end

"""
    map_covector_from_canonical(space, x)

Apply the transpose of [`map_to_canonical`](@ref).
"""
function map_covector_from_canonical end

"""
    apply_metric(space, x)

`M x` for a vector or for the columns of a matrix.
"""
function apply_metric end

"""
    metric_matrix(space) -> Matrix{Float64}

The metric matrix M. Do not modify the result; [`get_metric_matrix`](@ref) returns a copy.
"""
function metric_matrix end

"""
    metric_matrix_inverse(space)

`M⁻¹`, or the pseudo-inverse if the metric is degenerate. Do not modify the result.
"""
function metric_matrix_inverse end

# --------------------------------------------------------------------------------------------- basic data

"""
    dimensions(x)

Dimension n of the space of `x` (a space, bivector or converter).
"""
dimensions(s::Space) = length(canonical_space(s).eta)

"""
    tolerances(x) -> Tolerances

The tolerances of a space, or of the space of an element.
"""
tolerances(s::Space) = canonical_space(s).tolerances

metric_check_tolerance(s::Space) = metric_check_tolerance(tolerances(s), dimensions(s))

"""
    metric_entry_scale(space)

Largest absolute value of the metric matrix.
"""
metric_entry_scale(s::Space) = max_abs(canonical_space(s).eta)

"""
    metric_rank(space)

Rank of the metric matrix.
"""
metric_rank(s::Space) = count(!iszero, canonical_space(s).eta)

"""
    signature(space) -> (p, q, r)

Numbers of positive, negative and zero eigenvalues of the metric.
"""
function signature(s::Space)
    eta = canonical_space(s).eta
    return count(>(0), eta), count(<(0), eta), count(iszero, eta)
end

"""True if the metric matrix is singular."""
is_degenerate(s::Space) = any(iszero, canonical_space(s).eta)
"""True if all eigenvalues of the metric are positive."""
is_positive_definite(s::Space) = all(>(0), canonical_space(s).eta)
"""True if all eigenvalues of the metric are negative."""
is_negative_definite(s::Space) = all(<(0), canonical_space(s).eta)
"""True if the metric is positive or negative definite."""
is_definite(s::Space) = is_positive_definite(s) || is_negative_definite(s)
"""True if the metric is not degenerate."""
is_pseudo_euclidean(s::Space) = !is_degenerate(s)
"""True if the metric matrix is the identity."""
is_euclidean(s::Space) = is_positive_definite(s)
"""True if the metric matrix is not the identity."""
is_non_euclidean(s::Space) = !is_euclidean(s)
"""True if the metric matrix is `diag(1, …, 1, -1)`. See [`has_minkowski_signature`](@ref) for a test in any basis."""
is_minkowski(s::Space) = is_last_entry(canonical_space(s).eta, -1.0)
"""True if the metric matrix is `diag(1, …, 1, 0)`. See [`has_galilean_signature`](@ref) for a test in any basis."""
is_galilean(s::Space) = is_last_entry(canonical_space(s).eta, 0.0)
"""True if the metric matrix is diagonal."""
is_diagonal(::Space) = true
"""True if the metric matrix is diagonal with entries 1, -1 and 0."""
is_canonical(::Space) = true
"""True if the metric matrix is not diagonal."""
is_non_diagonal(s::Space) = !is_diagonal(s)
"""True if the metric matrix is diagonal, but not the identity."""
is_non_euclidean_diagonal(s::Space) = is_diagonal(s) && !is_euclidean(s)

is_last_entry(eta, value) = eta[end] == value && all(==(1.0), @view eta[1:end-1])

"""True for the signature `(n − 1, 1, 0)` with `n ≥ 2` in any basis."""
has_minkowski_signature(s::Space) = ((p, q, r) = signature(s); q == 1 && r == 0 && p >= 1)
"""True for the signature `(n − 1, 0, 1)` with `n ≥ 2` in any basis."""
has_galilean_signature(s::Space) = ((p, q, r) = signature(s); q == 0 && r == 1 && p >= 1)

is_valid(s::Space) = all(isfinite, metric_matrix(s)) && is_valid(tolerances(s))

"""
    is_same_metric(a, b)

True if two spaces have the same dimension and, to the equivalence tolerance, the same metric matrix.
"""
function is_same_metric(a::Space, b::Space)
    a === b && return true
    dimensions(a) == dimensions(b) || return false
    ma, mb = metric_matrix(a), metric_matrix(b)
    return max_abs(ma - mb) <= tolerances(a).equivalence * max(1.0, max_abs(ma), max_abs(mb))
end

Base.:(==)(a::Space, b::Space) = typeof(a) == typeof(b) && metric_matrix(a) == metric_matrix(b)
Base.hash(s::Space, h::UInt) = hash(metric_matrix(s), hash(nameof(typeof(s)), h))
Base.broadcastable(s::Space) = Ref(s)

"""Copy of the metric matrix."""
get_metric_matrix(s::Space) = copy(metric_matrix(s))
"""Copy of the inverse (or pseudo-inverse) of the metric matrix."""
get_metric_matrix_inverse(s::Space) = copy(metric_matrix_inverse(s))
"""Diagonal of the metric matrix."""
get_metric_matrix_diagonal(s::Space) = diag(metric_matrix(s))

"""
    metric_matrix_determinant(space) -> DeterminantData

Determinant of the metric matrix; unpacks as `sign, log_abs, value`.
"""
metric_matrix_determinant(s::Space) = from_product(canonical_space(s).eta)

"""
    inverse_pseudoscalar_weight(space)

Weight of the inverse of the unit pseudoscalar, `(-1)^{n(n-1)/2} / det M`. Infinite for a degenerate metric.
"""
function inverse_pseudoscalar_weight(s::Space)
    d = value(metric_matrix_determinant(s))
    w = d == 0.0 ? Inf : 1.0 / d
    return reverse_is_negative_of_grade(dimensions(s)) ? -w : w
end

# ----------------------------------------------------------------------------------------------- products

check_vector(s::Space, v) = as_vector(v, dimensions(s))
check_columns(s::Space, m) = as_matrix(m, dimensions(s))
check_square(s::Space, m) = as_matrix(m, dimensions(s), dimensions(s))

"""
    get_metric_weighted_vector(space, v)

`M v`.
"""
get_metric_weighted_vector(s::Space, v) = apply_metric(s, check_vector(s, v))

"""
    get_metric_weighted_column_vectors(space, X)

`M X`.
"""
get_metric_weighted_column_vectors(s::Space, m) = apply_metric(s, check_columns(s, m))

"""
    inner_product(space, u, v)

`uᵀ M v`. For an indefinite canonical metric the sum is compensated, because its terms can cancel.
"""
inner_product(s::Space, u, v) = lane_dot(check_vector(s, u), apply_metric(s, check_vector(s, v)))

"""
    norm_squared(space, v)
    norm_squared(bivector)

`⟨v, v⟩`, which can be negative.
"""
norm_squared(s::Space, v) = inner_product(s, v, v)

"""
    norm(space, v)

`sqrt(|⟨v, v⟩|)`.
"""
LinearAlgebra.norm(s::Space, v) = sqrt(abs(norm_squared(s, v)))

"""
    distance_squared(space, u, v)

`⟨u − v, u − v⟩`.
"""
distance_squared(s::Space, u, v) = norm_squared(s, check_vector(s, u) - check_vector(s, v))

"""
    distance(space, u, v)

`sqrt(|⟨u − v, u − v⟩|)`.
"""
distance(s::Space, u, v) = sqrt(abs(distance_squared(s, u, v)))

"""
    is_null_vector(space, v)

True if `v` is zero or `⟨v, v⟩` is negligible against `‖M‖ ‖v‖²`.
"""
function is_null_vector(s::Space, v)
    x = check_vector(s, v)
    e = norm(x)
    e <= tolerances(s).zero && return true
    is_euclidean(s) && return false
    u = x / e
    return abs(inner_product(s, u, u)) <= tolerances(s).equivalence * metric_entry_scale(s)
end

"""
    basis_vector(space, i)
    basis_vector(blade, i)

The i-th standard basis vector of a space, or the i-th vector of the orthonormal frame of a blade.
"""
function basis_vector(s::Space, i::Integer)
    1 <= i <= dimensions(s) || throw(BoundsError(1:dimensions(s), i))
    e = zeros(dimensions(s))
    e[i] = 1.0
    return e
end

"""
    basis_column_vectors(space, i, j, …)

The standard basis vectors with the given indices as the columns of a matrix.
"""
basis_column_vectors(s::Space, indices::Integer...) =
    columns([basis_vector(s, i) for i in indices], dimensions(s))
basis_column_vectors(s::Space, indices) = basis_column_vectors(s, indices...)

# -------------------------------------------------------------------------------------- tests with Gram matrices

"""
    get_metric_gram_matrix(space, B)

`Bᵀ M B`, exactly symmetric.
"""
function get_metric_gram_matrix(s::Space, basis)
    b = check_columns(s, basis)
    return symmetric_gram(b, apply_metric(s, b))
end

function gram_matches_metric(s::Space, a::Mat, sign::Real)
    g = cross_product(a, apply_metric(s, a))
    expected = sign * metric_matrix(s)
    norms = column_norms(a)
    tol, mu = metric_check_tolerance(s), metric_entry_scale(s)
    return all(abs(g[i, j] - expected[i, j]) <= tol * max(abs(expected[i, j]), mu * norms[i] * norms[j])
               for j in axes(g, 2) for i in j:size(g, 1))
end

function check_column_gram(s::Space, basis, allow_other_norms::Bool)
    b = as_matrix(basis)
    size(b, 1) == dimensions(s) || return false
    g = cross_product(b, apply_metric(s, b))
    norms = column_norms(b)
    tol, mu = metric_check_tolerance(s), metric_entry_scale(s)
    for i in axes(g, 1)
        scale = mu * norms[i]^2
        d = g[i, i]
        ok = abs(d - 1.0) <= tol * max(1.0, scale)
        allow_other_norms && (ok |= abs(d) <= tol * scale || abs(d + 1.0) <= tol * max(1.0, scale))
        ok || return false
        all(abs(g[i, j]) <= tol * mu * norms[i] * norms[j] for j in 1:i-1) || return false
    end
    return true
end

"""
    is_metric_orthonormal(space, B)

True if the columns are pairwise orthogonal with `⟨b, b⟩ = 1`. Alias: `is_orthonormal`.
"""
is_metric_orthonormal(s::Space, basis) = check_column_gram(s, basis, false)

"""
    is_metric_pseudo_orthonormal(space, B)

True if the columns are pairwise orthogonal with `⟨b, b⟩` in {1, -1, 0}. Alias: `is_pseudo_orthonormal`.
"""
is_metric_pseudo_orthonormal(s::Space, basis) = check_column_gram(s, basis, true)

const is_orthonormal = is_metric_orthonormal
const is_pseudo_orthonormal = is_metric_pseudo_orthonormal

"""
    is_isometry(space, A)

True if `Aᵀ M A = M`. Alias: `is_metric_isometry`.
"""
function is_isometry(s::Space, matrix)
    a = as_matrix(matrix)
    n = dimensions(s)
    return size(a) == (n, n) && gram_matches_metric(s, a, 1.0)
end

"""
    is_anti_isometry(space, A)

True if `Aᵀ M A = −M`.
"""
function is_anti_isometry(s::Space, matrix)
    a = as_matrix(matrix)
    n = dimensions(s)
    return size(a) == (n, n) && gram_matches_metric(s, a, -1.0)
end

const is_metric_isometry = is_isometry

"""
    get_similarity_map_ratio(space, A) -> (residual, sigma)

The factor σ that minimises `‖Aᵀ M A − σ M‖`, and that norm.
"""
function get_similarity_map_ratio(s::Space, matrix)
    a = check_square(s, matrix)
    g = symmetric_gram(a, apply_metric(s, a))
    m = metric_matrix(s)
    den = neumaier_sum(x^2 for x in m)
    den > 0.0 || return norm(g), 1.0
    sigma = neumaier_sum(g[i] * m[i] for i in eachindex(g, m)) / den
    return norm(g - sigma * m), sigma
end

"""
    is_similarity(space, A) -> (is_similarity, sigma)

True if `Aᵀ M A = σ M`, and the factor σ.
"""
function is_similarity(s::Space, matrix)
    residual, sigma = get_similarity_map_ratio(s, matrix)
    scale = max(abs(sigma) * norm(metric_matrix(s)), metric_entry_scale(s) * norm(matrix)^2, TINY)
    return residual <= metric_check_tolerance(s) * scale, sigma
end

"""
    estimate_similarity_scale_squared(space, A)

`tr(M⁻¹ Aᵀ M A) / rank M`, which is s² for the similarity `A = s R`.
"""
function estimate_similarity_scale_squared(s::Space, matrix)
    a = check_square(s, matrix)
    r = metric_rank(s)
    r == 0 && return NaN
    g = cross_product(a, apply_metric(s, a))
    inverse = metric_matrix_inverse(s)
    return neumaier_sum(inverse[i] * g[i] for i in eachindex(g, inverse)) / r
end

"""
    estimate_similarity_scale(space, A)

Square root of [`estimate_similarity_scale_squared`](@ref), or NaN if that is not positive.
"""
function estimate_similarity_scale(s::Space, matrix)
    x = estimate_similarity_scale_squared(s, matrix)
    return isfinite(x) && x > 0.0 ? sqrt(x) : NaN
end

"""
    is_metric_skew_symmetric(space, L)

True if `M L` is skew-symmetric, so that L generates isometries. Alias: `is_skew_symmetric`.
"""
function is_metric_skew_symmetric(s::Space, matrix)
    a = as_matrix(matrix)
    n = dimensions(s)
    return size(a) == (n, n) && is_near_skew_symmetric(apply_metric(s, a), tolerances(s).zero)
end
const is_skew_symmetric = is_metric_skew_symmetric

"""
    is_bivector_exp(space, A)

True if A is an isometry of the form `exp(L)` with a bivector generator L.
"""
is_bivector_exp(s::Space, matrix) = is_isometry(s, matrix) && is_isometry_in_exp_image(s, matrix)

# --------------------------------------------------------------------------- maps to the canonical coordinates

"""
    map_operator_to_canonical(space, A)

`T A T⁻¹`, the matrix of a linear map in canonical coordinates, where `T x` is `map_to_canonical(space, x)`.
"""
map_operator_to_canonical(s::Space, a) =
    Matrix(map_covector_to_canonical(s, Matrix(map_to_canonical(s, check_square(s, a))'))')

"""Inverse of [`map_operator_to_canonical`](@ref)."""
map_operator_from_canonical(s::Space, a) =
    Matrix(map_covector_from_canonical(s, Matrix(map_from_canonical(s, check_square(s, a))'))')

"""
    map_bivector_to_canonical(space, C)

`T C Tᵀ`, the coefficient matrix of a bivector in canonical coordinates.
"""
map_bivector_to_canonical(s::Space, c) =
    Matrix(map_to_canonical(s, Matrix(map_to_canonical(s, check_square(s, c))'))')

"""Inverse of [`map_bivector_to_canonical`](@ref)."""
map_bivector_from_canonical(s::Space, c) =
    Matrix(map_from_canonical(s, Matrix(map_from_canonical(s, check_square(s, c))'))')

"""
    map_bilinear_form_to_canonical(space, G)

`T⁻ᵀ G T⁻¹`, the matrix of a bilinear form in canonical coordinates.
"""
map_bilinear_form_to_canonical(s::Space, g) =
    Matrix(map_covector_to_canonical(s, Matrix(map_covector_to_canonical(s, check_square(s, g))'))')

"""Inverse of [`map_bilinear_form_to_canonical`](@ref)."""
map_bilinear_form_from_canonical(s::Space, g) =
    Matrix(map_covector_from_canonical(s, Matrix(map_covector_from_canonical(s, check_square(s, g))'))')

# NuGApy names of the same maps (the canonical space is the "base" space of the Sylvester and Witt families)
const map_vector_to_canonical = map_to_canonical
const map_vector_from_canonical = map_from_canonical
const map_column_vectors_to_canonical = map_to_canonical
const map_column_vectors_from_canonical = map_from_canonical
const map_vector_to_base_space = map_to_canonical
const map_vector_from_base_space = map_from_canonical
const map_column_vectors_to_base_space = map_to_canonical
const map_column_vectors_from_base_space = map_from_canonical
const map_operator_to_base_space = map_operator_to_canonical
const map_operator_from_base_space = map_operator_from_canonical
const map_bivector_to_base_space = map_bivector_to_canonical
const map_bivector_from_base_space = map_bivector_from_canonical
const map_bilinear_form_to_base_space = map_bilinear_form_to_canonical
const map_bilinear_form_from_base_space = map_bilinear_form_from_canonical
const to_canonical_space = canonical_space
const base_metric_space = canonical_space

# --------------------------------------------------------------------------------- generators and isometries
#
# A bivector is stored as a skew coefficient matrix C. Its generator L = C M is metric-skew, and exp(L) is an isometry.

"""
    bivector_isometry_generator_from_coefficients_matrix(space, C)

The generator `L = C M`.
"""
bivector_isometry_generator_from_coefficients_matrix(s::Space, c) =
    Matrix(apply_metric(s, Matrix(check_square(s, c)'))')

"""
    bivector_coefficients_from_isometry_generator_matrix(space, L)

The skew matrix C with `L = C M`. For a degenerate metric, the part of C inside the radical is not determined by L and is
set to zero.
"""
bivector_coefficients_from_isometry_generator_matrix(s::Space, l) = skew_part(map_bivector_from_canonical(s,
    bivector_coefficients_from_isometry_generator_matrix(canonical_space(s), map_operator_to_canonical(s, l))))

"""
    bivector_isometry_generator_matrix_from_rotor_matrix(space, R)

The real principal logarithm of an isometry R, a metric-skew matrix. Raises [`GeometryError`](@ref) if it does not exist.
"""
bivector_isometry_generator_matrix_from_rotor_matrix(s::Space, r) = map_operator_from_canonical(s,
    bivector_isometry_generator_matrix_from_rotor_matrix(canonical_space(s), map_operator_to_canonical(s, r)))

"""
    bivector_coefficients_matrix_from_rotor_matrix(space, R)

Coefficient matrix C of the logarithm of an isometry.
"""
bivector_coefficients_matrix_from_rotor_matrix(s::Space, r) =
    bivector_coefficients_from_isometry_generator_matrix(s, bivector_isometry_generator_matrix_from_rotor_matrix(s, r))

"""
    exp_of_isometry_generator(space, L)

`exp(L)` after projection of L on the metric-skew matrices.
"""
exp_of_isometry_generator(s::Space, l) =
    map_operator_from_canonical(s, exp_of_isometry_generator(canonical_space(s), map_operator_to_canonical(s, l)))

"""
    is_isometry_in_exp_image(space, A)

True if the isometry A has a real logarithm that is a bivector generator.
"""
is_isometry_in_exp_image(s::Space, a) =
    size(a) == (dimensions(s), dimensions(s)) &&
    is_isometry_in_exp_image(canonical_space(s), map_operator_to_canonical(s, a))

"""
    get_reflection_normals(space, A) -> Matrix

Normals (columns) of the smallest product of reflections `A = H(n₁) H(n₂) …`.
"""
get_reflection_normals(s::Space, a) =
    # A − I is mapped instead of A, so that the identity stays exact in an ill-conditioned frame.
    map_from_canonical(s, get_reflection_normals(canonical_space(s), map_operator_to_canonical(s, check_square(s, a) - I) + I))

"""
    random_orthonormal_matrix(space, rng = default_rng())

Random isometry: the exponential of a generator whose coefficients are uniform in `[-1, 1)`.
"""
random_orthonormal_matrix(s::Space, rng::AbstractRNG = default_rng()) =
    map_operator_from_canonical(s, random_orthonormal_matrix(canonical_space(s), rng))

"""
    random_bivector_isometry_generator_matrix(space, rng = default_rng(), lo = -1, hi = 1)

`C M` for a random skew matrix C with uniform entries.
"""
random_bivector_isometry_generator_matrix(s::Space, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0) =
    bivector_isometry_generator_from_coefficients_matrix(s, random_skew_matrix(rng, dimensions(s), lo, hi))

"""
    to_euclidean_space(space)

The [`EuclideanQuadraticSpace`](@ref) of the same dimension. The metric must be the identity.
"""
function to_euclidean_space(s::Space)
    is_euclidean(s) || throw(ArgumentError("The metric is not Euclidean."))
    return EuclideanQuadraticSpace(dimensions(s), tolerances(s))
end

"""
    to_sylvester_space(space, Q = I)

The [`SylvesterQuadraticSpace`](@ref) with the metric matrix `Q M Qᵀ` for an orthogonal matrix Q.
"""
to_sylvester_space(s::Space, q = eye(dimensions(s))) =
    SylvesterQuadraticSpace(canonical_space(s), ones(dimensions(s)), q)
