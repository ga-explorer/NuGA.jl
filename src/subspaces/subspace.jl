# Weighted subspaces (blades).
#
# A blade of grade k is stored as an n × k matrix Q with orthonormal columns in the Euclidean sense, and a weight w:
# A = w q₁ ∧ … ∧ q_k. This form is accurate for every metric, also for null blades, which have no metric-orthonormal basis.
# Everything that involves the metric uses the small Gram matrix G = Qᵀ M Q.

# Quantities derived from the metric. Each is computed at its first use.
mutable struct GramCache
    weighted_basis::Union{Nothing,Matrix{Float64}}                               # M Q
    gram::Union{Nothing,Matrix{Float64}}                                         # Qᵀ M Q
    determinant::Union{Nothing,DeterminantData}
    spectrum::Union{Nothing,Tuple{Vector{Float64},Matrix{Float64},Float64}}      # values, vectors, zero threshold
    reciprocal::Union{Nothing,Some{Union{Nothing,Matrix{Float64}}}}              # M Q G⁺ for degenerate metrics
    GramCache() = new(nothing, nothing, nothing, nothing, nothing)
end

"""
    Subspace{S}

A blade (weighted, oriented subspace) of a space of type `S`: an orthonormal frame [`basis_matrix`](@ref) and a
[`weight`](@ref). Blades are immutable. Create them with [`subspace`](@ref), [`vector`](@ref), [`scalar`](@ref),
[`pseudoscalar`](@ref) and the other factories of a space.

Aliases: `GrassmannSubspace`, `EuclideanSubspace`, `CanonicalSubspace`, `SylvesterSubspace`, `WittSubspace`.

Operators: `A + B`, `A - B` (if the sum is a blade), `2A`, `A / 2`, `A ∧ B` (outer product), `~A` (reverse), and
`A ⋅ B` (scalar product).
"""
struct Subspace{S<:Space}
    space::S
    basis::Matrix{Float64}
    weight::Float64
    cache::GramCache
    # The caller guarantees an orthonormal frame that is not used elsewhere.
    global new_blade(s::S, basis::Matrix{Float64}, weight::Real) where {S<:Space} = new{S}(s, basis, weight, GramCache())
end

const GrassmannSubspace = Subspace{GrassmannSpace}
const EuclideanSubspace = Subspace{EuclideanQuadraticSpace}
const CanonicalSubspace = Subspace{CanonicalQuadraticSpace}
const SylvesterSubspace = Subspace{SylvesterQuadraticSpace}
const WittSubspace = Subspace{WittQuadraticSpace}

# ------------------------------------------------------------------------------------------- construction

"""
    subspace(space, basis, weight = 1; assume_orthonormal = false)

The blade `weight · b₁ ∧ b₂ ∧ …` of the columns of a matrix, or of a list of vectors.

The columns are orthonormalised and the weight takes up their volume. Dependent columns are dropped, so the result is the
span with a smaller grade; use [`outer_product`](@ref) if the result must be zero in that case. With `assume_orthonormal` the
columns are used as they are.
"""
function subspace(s::Space, basis, weight::Real = 1.0; assume_orthonormal::Bool = false)
    b = isempty(basis) ? zeros(dimensions(s), 0) : check_columns(s, basis)
    isfinite(weight) || throw(ArgumentError("The weight of a blade must be finite."))
    all(isfinite, b) || throw(ArgumentError("Basis vectors must be finite."))
    (assume_orthonormal || size(b, 2) == 0) && return new_blade(s, copy(b), weight)
    q, w = orthonormalize(b, Float64(weight), tolerances(s))
    return new_blade(s, q, w)
end

"""
    subspace(space, blade)

The blade with the same frame and weight in another space of the same dimension. Alias: `set_space(blade, space)`.
"""
function subspace(s::Space, blade::Subspace)
    dimensions(s) == space_dimensions(blade) || throw(DimensionMismatch("The spaces have different dimensions."))
    return new_blade(s, blade.basis, blade.weight)
end
set_space(a::Subspace, s::Space, weight::Real = a.weight) = with_weight(subspace(s, a), weight)

# Orthonormal frame and weight of w b₁ ∧ b₂ ∧ …. Lengths are removed by powers of two before the rank decision, so vectors
# of very different lengths do not count as dependent.
function orthonormalize(b::Mat, w::Float64, t::Tolerances)
    if size(b, 2) == 1
        len = norm(b)
        return len <= t.zero ? (zeros(size(b, 1), 0), 0.0) : (b / len, w * len)
    end
    lengths = column_norms(b)
    if size(b, 2) <= size(b, 1) && all(>(t.zero), lengths)
        exponents = [last(frexp(x)) for x in lengths]
        q, r = positive_qr(ldexp.(b, -exponents'))
        d = diag(r)
        all(>(t.rank), d) && return q, value(from_product(d) * DeterminantData(w, sum(exponents)))
    end
    f = svd(b)
    rank = count(>(max(f.S[1] * t.rank, t.rank)), f.S)
    rank == 0 && return zeros(size(b, 1), 0), 0.0
    orientation = determinant_sign(f.Vt[1:rank, 1:rank], t.zero)
    return f.U[:, 1:rank], scaled_product([w * orientation; f.S[1:rank]])
end

# Blade of the image of an orthonormal frame under a linear map with the given norm. It is the zero blade if the map loses a
# dimension: the lengths of the image vectors are results of the map, so they are compared with its norm. The norm 0 states
# that the map is invertible.
function blade_from_image(s::Space, image::Mat, weight::Real, map_norm::Real)
    size(image, 2) == 0 && return new_blade(s, Matrix{Float64}(image), weight)
    all(isfinite, image) || throw(ArgumentError("Basis vectors must be finite."))
    size(image, 2) > size(image, 1) && return scalar_zero(s)
    q, r = positive_qr(image)
    d = diag(r)
    all(>(tolerances(s).rank * map_norm), d) || return scalar_zero(s)
    w = scaled_product([weight; d])
    isfinite(w) || throw(GeometryError("The weight of the blade exceeds the range of Float64."))
    return new_blade(s, q, w)
end

# --------------------------------------------------------------------------------------------- basic data

"""
    base_space(x)

The space of a blade, bivector or similitude.
"""
base_space(a::Subspace) = a.space

"""
    basis_matrix(blade)

The n × k frame with orthonormal columns (in the Euclidean sense). Do not modify the result; [`get_basis_matrix`](@ref) returns
a copy.
"""
basis_matrix(a::Subspace) = a.basis

"""
    weight(blade)

The weight w of `A = w q₁ ∧ … ∧ q_k`.
"""
weight(a::Subspace) = a.weight

"""`|weight(blade)|`"""
abs_weight(a::Subspace) = abs(a.weight)
tolerances(a::Subspace) = tolerances(a.space)
"""Dimension n of the space of a blade or similitude."""
space_dimensions(a::Subspace) = size(a.basis, 1)
"""Dimension k of the subspace of a blade."""
subspace_dimensions(a::Subspace) = size(a.basis, 2)
"""Dimension `n − k` of the dual of a blade."""
dual_subspace_dimensions(a::Subspace) = space_dimensions(a) - subspace_dimensions(a)
"""
    grade(x)

Grade of a blade or bivector.
"""
grade(a::Subspace) = size(a.basis, 2)
"""The same blade in the [`GrassmannSpace`](@ref) of the same dimension."""
base_grassmann_subspace(a::Subspace) = subspace(base_grassmann_space(a.space), a)

Base.length(a::Subspace) = subspace_dimensions(a)
Base.eltype(::Type{<:Subspace}) = Vector{Float64}
Base.iterate(a::Subspace, i::Int = 1) = i > length(a) ? nothing : (a.basis[:, i], i + 1)
Base.getindex(a::Subspace, i::Integer) = a.basis[:, i]
Base.broadcastable(a::Subspace) = Ref(a)

"""Copy of the orthonormal frame."""
get_basis_matrix(a::Subspace) = copy(a.basis)
"""The orthonormal frame times the weight."""
get_weighted_basis_matrix(a::Subspace) = a.weight * a.basis
basis_vector(a::Subspace, i::Integer) = a.basis[:, i]
"""The vectors of the orthonormal frame as a list."""
basis_vectors(a::Subspace) = collect(a)
"""The vectors of the orthonormal frame as blades of grade 1."""
basis_vectors_as_subspaces(a::Subspace) = [vector(a.space, v) for v in a]

"""
    spanning_vectors(blade)

k vectors of the same length whose outer product is the blade.
"""
function spanning_vectors(a::Subspace)
    k = grade(a)
    k == 0 && return Vector{Float64}[]
    w = abs(a.weight)^(1 / k)
    w <= tolerances(a).zero && return Vector{Float64}[]
    return [a.basis[:, i] * (i == k && a.weight < 0.0 ? -w : w) for i in 1:k]
end

"""The [`spanning_vectors`](@ref) as blades of grade 1."""
spanning_vectors_as_subspaces(a::Subspace) = [vector(a.space, v) for v in spanning_vectors(a)]

"""
    to_vector(blade)

The vector of a blade of grade 1.
"""
function to_vector(a::Subspace)
    grade(a) == 1 || throw(ArgumentError("Only a blade of grade 1 is a vector."))
    return a.basis[:, 1] * a.weight
end

"""
    get_bivector_matrix(blade)

The skew matrix `w (u vᵀ − v uᵀ)` of a blade of grade 2.
"""
function get_bivector_matrix(a::Subspace)
    grade(a) == 2 || throw(ArgumentError("Only a blade of grade 2 has a bivector matrix."))
    return a.weight * wedge_matrix(a.basis[:, 1], a.basis[:, 2])
end

# ----------------------------------------------------------------------------------------- the metric of the frame

"""
    metric_weighted_basis(blade)

`M Q`. Do not modify the result.
"""
function metric_weighted_basis(a::Subspace)
    is_euclidean(a.space) && return a.basis
    x = a.cache.weighted_basis
    x === nothing || return x
    return a.cache.weighted_basis = apply_metric(a.space, a.basis)
end

"""
    metric_gram_matrix(blade)

`G = Qᵀ M Q`. Do not modify the result.
"""
function metric_gram_matrix(a::Subspace)
    x = a.cache.gram
    x === nothing || return x
    return a.cache.gram =
        is_euclidean(a.space) ? eye(grade(a)) : symmetric_gram(a.basis, metric_weighted_basis(a))
end

"""
    weighted_metric_gram_matrix(blade)

Gram matrix of a frame whose outer product is the blade: G scaled by `|w|^{2/k}`, with the last vector reversed for a negative
weight. Its determinant is `w² det G`.
"""
function weighted_metric_gram_matrix(a::Subspace)
    k = grade(a)
    g = copy(metric_gram_matrix(a))
    k == 0 && return g
    g .*= abs(a.weight)^(2 / k)
    if a.weight < 0.0
        g[k, 1:k-1] .*= -1.0
        g[1:k-1, k] .*= -1.0
    end
    return g
end

"""
    metric_gram_matrix_determinant(blade) -> DeterminantData

`det G`; unpacks as `sign, log_abs, value`.
"""
function metric_gram_matrix_determinant(a::Subspace)
    (grade(a) == 0 || is_euclidean(a.space)) && return DeterminantData(1.0)
    x = a.cache.determinant
    x === nothing || return x
    return a.cache.determinant = from_square_matrix(metric_gram_matrix(a), tolerances(a).zero)
end

# Eigenvalues and eigenvectors of G, and the size up to which an eigenvalue counts as zero
function gram_spectrum(a::Subspace)
    x = a.cache.spectrum
    x === nothing || return x
    l, v = eigh(metric_gram_matrix(a))
    return a.cache.spectrum = (l, v, tolerances(a).rank * max(metric_entry_scale(a.space), max_abs(l)))
end

function gram_function(f, a::Subspace)
    is_euclidean(a.space) && return eye(grade(a))
    l, v, threshold = gram_spectrum(a)
    return symmetric_congruence(v, [abs(x) > threshold ? f(x) : 0.0 for x in l])
end

"""Rank of the Gram matrix G. It is smaller than the grade if the blade is null."""
metric_gram_rank(a::Subspace) = ((l, _, threshold) = gram_spectrum(a); count(x -> abs(x) > threshold, l))
"""Pseudo-inverse of the Gram matrix G."""
metric_gram_pseudo_inverse(a::Subspace) = gram_function(inv, a)
"""`|G|^{-1/2}`, which turns the frame into a metric-orthonormal one."""
metric_inverse_square_root(a::Subspace) = gram_function(x -> 1.0 / sqrt(abs(x)), a)

"""
    is_null(blade)

True if the metric is degenerate on the subspace, so that the blade has no inverse.
"""
is_null(a::Subspace) = grade(a) > 0 && !is_euclidean(a.space) && metric_gram_rank(a) < grade(a)

# 1 or -1 if the metric is positive or negative definite on the subspace, otherwise 0
function definite_gram_sign(a::Subspace)
    l, _, threshold = gram_spectrum(a)
    isempty(l) && return 0
    return all(>(threshold), l) ? 1 : all(<(-threshold), l) ? -1 : 0
end

"""
    get_metric_cross_matrix(blade, X)

`Qᵀ M X`.
"""
get_metric_cross_matrix(a::Subspace, x) = cross_product(metric_weighted_basis(a), check_columns(a.space, x))

"""
    get_metric_cross_vector(blade, v)

`Qᵀ M v`.
"""
get_metric_cross_vector(a::Subspace, v) = vec(cross_product(metric_weighted_basis(a), reshape(check_vector(a.space, v), :, 1)))

"""
    get_cross_gram_matrix(a, b)

`Q_Aᵀ M Q_B`.
"""
get_cross_gram_matrix(a::Subspace, b::Subspace) =
    a === b ? copy(metric_gram_matrix(a)) : get_metric_cross_matrix(a, b.basis)

# ------------------------------------------------------------------------------------------------ predicates

"""
    is_valid(x)

True if the stored data are finite and consistent; for a blade, if its frame is orthonormal.
"""
is_valid(a::Subspace, tolerance::Real = tolerances(a).equivalence) =
    isfinite(a.weight) && max_abs(a.basis' * a.basis - I) <= tolerance

"""True if the weight is exactly zero."""
is_zero(a::Subspace) = a.weight == 0.0
Base.iszero(a::Subspace) = is_zero(a)
"""True if the weight is at most the zero tolerance."""
is_near_zero(a::Subspace, tolerance::Real = tolerances(a).zero) = abs(a.weight) <= tolerance
"""True if the weight is 1 or -1 to the equivalence tolerance."""
is_near_unit_weight(a::Subspace) = abs(abs(a.weight) - 1.0) <= tolerances(a).equivalence
"""True for a blade of grade 0."""
is_scalar(a::Subspace) = grade(a) == 0
"""True for a blade of grade 1."""
is_vector(a::Subspace) = grade(a) == 1
"""True for a blade of grade 2."""
is_bivector(a::Subspace) = grade(a) == 2
"""True for a blade of grade 3."""
is_trivector(a::Subspace) = grade(a) == 3
"""True for a blade of grade k."""
is_of_grade(a::Subspace, k::Integer) = grade(a) == k

same_size(a::Subspace, b::Subspace) = size(a.basis) == size(b.basis)

# Σ sin²θ over the principal angles, without the cancellation of k − ‖QaᵀQb‖²
sum_squared_principal_sines(a::Subspace, b::Subspace) = sum(abs2, b.basis - a.basis * (a.basis' * b.basis))

# Sign of det(QaᵀQb)
relative_orientation_sign(a::Subspace, b::Subspace) = determinant_sign(a.basis' * b.basis, tolerances(a).zero)

"""
    is_same_span(a, b)

True if two blades span the same subspace.
"""
is_same_span(a::Subspace, b::Subspace) =
    same_size(a, b) && sum_squared_principal_sines(a, b) <= tolerances(a).geometric * grade(a)

"""
    is_same_oriented_span(a, b)

True if two blades span the same subspace with the same orientation, that is, `A = c B` with `c > 0`.
"""
is_same_oriented_span(a::Subspace, b::Subspace) =
    is_same_span(a, b) && sign(a.weight) * sign(b.weight) * relative_orientation_sign(a, b) > 0

# Shared part of the comparisons: `test` gets the ratio A / B of two parallel blades that are not zero.
function compare_blades(test, a::Subspace, b::Subspace, both_zero::Bool)
    same_size(a, b) || return false
    za, zb = is_near_zero(a), is_near_zero(b)
    (za || zb) && return za && zb && both_zero
    return is_same_span(a, b) && test(get_relative_scale(a, b))
end

"""
    is_same_subspace(a, b)

True if two blades are equal: same span, orientation and weight.
"""
is_same_subspace(a::Subspace, b::Subspace) = a === b || compare_blades(a, b, true) do ratio
    ratio > 0.0 && abs(abs(a.weight) - abs(b.weight)) <= tolerances(a).geometric * max(1.0, abs(a.weight), abs(b.weight))
end

"""True if `A = −B`."""
is_negative_subspace(a::Subspace, b::Subspace) =
    compare_blades(ratio -> abs(ratio + 1.0) <= tolerances(a).geometric, a, b, false)

"""True if `A = B` or `A = −B`."""
is_same_unoriented_subspace(a::Subspace, b::Subspace) =
    compare_blades(ratio -> abs(abs(ratio) - 1.0) <= tolerances(a).geometric, a, b, true)

Base.isapprox(a::Subspace, b::Subspace) = is_same_subspace(a, b)

"""
    get_relative_scale(a, b)

The factor c with `A = c B` for parallel blades.
"""
function get_relative_scale(a::Subspace, b::Subspace)
    same_size(a, b) || throw(DimensionMismatch("The blades must have the same dimensions."))
    is_near_zero(b) && throw(ArgumentError("The second blade has the weight zero."))
    return a.weight / b.weight * relative_orientation_sign(a, b)
end

"""True if every vector of one subspace is orthogonal to the other one in the metric."""
is_orthogonal_to(a::Subspace, b::Subspace) =
    norm(get_cross_gram_matrix(a, b)) < tolerances(a).geometric * metric_entry_scale(a.space)

"""True if all (Euclidean) principal angles between two subspaces are equal."""
function is_isoclinic_to(a::Subspace, b::Subspace)
    same_size(a, b) || return false
    s = singular_values(a.basis' * b.basis)
    return isempty(s) || s[1] - s[end] < tolerances(a).geometric
end

"""
    contains(a, b)

True if the subspace of `b` is inside the subspace of `a`.
"""
Base.contains(a::Subspace, b::Subspace) = sqrt(sum_squared_principal_sines(a, b)) < tolerances(a).geometric
Base.issubset(a::Subspace, b::Subspace) = contains(b, a)

"""
    contains_vector(blade, v)

True if v is in the subspace. The same test is `v in blade`.
"""
function contains_vector(a::Subspace, v)
    x = check_vector(a.space, v)
    return norm(x - a.basis * (a.basis' * x)) <= tolerances(a).geometric * norm(x)
end
Base.in(v::AbstractVector{<:Real}, a::Subspace) = contains_vector(a, v)

# ----------------------------------------------------------------------------------------------------- norms

"""
    magnitude_squared(blade)

`w² det G`, the squared norm of a blade. It can be negative.
"""
magnitude_squared(a::Subspace) = weighted_determinant(a.weight, a.weight, metric_gram_matrix_determinant(a))

"""
    magnitude(x)

`sqrt(|norm²|)` of a blade or bivector.
"""
magnitude(a::Subspace) = abs(a.weight) * metric_volume(a)

"""`|magnitude_squared(blade)|`"""
hermitian_norm_squared(a::Subspace) = abs(magnitude_squared(a))
"""Square root of [`hermitian_norm_squared`](@ref)."""
hermitian_norm(a::Subspace) = magnitude(a)
LinearAlgebra.norm(a::Subspace) = magnitude(a)

"""
    squared(blade)

The geometric square `A A`, a number.
"""
squared(a::Subspace) = with_reverse_sign(magnitude_squared(a), grade(a))
with_reverse_sign(x, k::Integer) = reverse_is_negative_of_grade(k) ? -x : x

"""
    metric_volume(blade)

`sqrt(|det G|)`, the metric volume of the orthonormal frame.
"""
metric_volume(a::Subspace) = sqrt_of_abs(metric_gram_matrix_determinant(a))

"""
    pseudoscalar_orientation(blade)

Sign of the determinant of the frame of a blade that fills the space (0 for a zero blade).
"""
function pseudoscalar_orientation(a::Subspace)
    grade(a) == space_dimensions(a) || throw(ArgumentError("The blade must span the whole space."))
    return is_near_zero(a) ? 0 : determinant_sign(a.basis, tolerances(a).zero)
end

"""Weight of a full-grade blade relative to the unit pseudoscalar, times the [`metric_volume`](@ref)."""
pseudoscalar_scaling_factor(a::Subspace) =
    (o = pseudoscalar_orientation(a); o == 0 ? 0.0 : o * a.weight * metric_volume(a))

"""
    get_volume_contraction_factor(a, b)

Ratio of the metric volumes of the frames of `b` and `a`, or 0 if one of the blades is zero or null.
"""
function get_volume_contraction_factor(a::Subspace, b::Subspace)
    da, db = metric_gram_matrix_determinant(a), metric_gram_matrix_determinant(b)
    (is_zero(a) || is_zero(b) || sign(da) == 0 || sign(db) == 0) && return 0.0
    return sqrt_of_abs(db / da)
end

"""As [`get_volume_contraction_factor`](@ref), including the weights: the ratio of the magnitudes."""
function get_effective_volume_contraction_factor(a::Subspace, b::Subspace)
    v = get_volume_contraction_factor(a, b)
    return v == 0.0 ? 0.0 : abs(b.weight / a.weight) * v
end

# ------------------------------------------------------------------------------------------ linear operations

"""The blade with another weight."""
function with_weight(a::Subspace, w::Real)
    isfinite(w) || throw(ArgumentError("The weight of a blade must be finite."))
    return new_blade(a.space, a.basis, w)
end
"""The blade with its weight multiplied by a factor."""
with_scaled_weight(a::Subspace, factor::Real) = with_weight(a, a.weight * factor)

Base.:-(a::Subspace) = with_weight(a, -a.weight)
Base.:+(a::Subspace) = a
Base.:*(a::Subspace, x::Real) = with_weight(a, a.weight * x)
Base.:*(x::Real, a::Subspace) = a * x
Base.:/(a::Subspace, x::Real) = with_weight(a, a.weight / x)

"""The blade divided by its [`magnitude`](@ref)."""
divide_by_magnitude(a::Subspace) = a / magnitude(a)
"""The blade divided by its [`magnitude_squared`](@ref)."""
divide_by_magnitude_squared(a::Subspace) = a / magnitude_squared(a)
LinearAlgebra.normalize(a::Subspace) = divide_by_magnitude(a)

not_a_blade() = throw(GeometryError("The sum of these blades is not a blade. Use the Clifford module for general multivectors."))

"""
    a + b

Sum of two blades. It is a blade if they have the same grade and are parallel, or have the grade 0, 1, n − 1 or n. Otherwise
[`GeometryError`](@ref) is raised. A zero blade can be added to every blade. A number or a vector counts as a blade of grade 0
or 1.
"""
function Base.:+(a::Subspace, b::Subspace)
    is_zero(a) && return b
    is_zero(b) && return a
    space_dimensions(a) == space_dimensions(b) || throw(DimensionMismatch("The spaces have different dimensions."))
    k, n = grade(a), space_dimensions(a)
    k == grade(b) || not_a_blade()
    k == 1 && return vector(a.space, to_vector(a) + to_vector(b))
    k == n - 1 && k > 0 && return hyperplane_from_normal(a.space,
        get_euclidean_oriented_hyperplane_normal(a) + get_euclidean_oriented_hyperplane_normal(b))
    k in (0, n) || sum_squared_principal_sines(a, b) <= tolerances(a).equivalence * k || not_a_blade()
    return with_weight(a, a.weight + b.weight * relative_orientation_sign(a, b))
end
Base.:-(a::Subspace, b::Subspace) = a + (-b)
Base.:+(a::Subspace, x::Real) = a + scalar(a.space, x)
Base.:+(x::Real, a::Subspace) = a + x
Base.:-(a::Subspace, x::Real) = a + (-x)
Base.:-(x::Real, a::Subspace) = -a + x
Base.:+(a::Subspace, v::AbstractVector{<:Real}) = a + vector(a.space, v)
Base.:+(v::AbstractVector{<:Real}, a::Subspace) = a + v
Base.:-(a::Subspace, v::AbstractVector{<:Real}) = a - vector(a.space, v)
Base.:-(v::AbstractVector{<:Real}, a::Subspace) = -a + v
