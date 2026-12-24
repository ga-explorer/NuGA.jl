# Products, involutions, duals, projections and set operations of blades.

# ---------------------------------------------------------------------------------------------- involutions

"""Reverse of a blade, `(-1)^{k(k-1)/2} A`, times an optional factor. Also written `~A`."""
ga_reverse(a::Subspace, factor::Real = 1.0) = a * with_reverse_sign(factor, grade(a))
Base.:~(a::Subspace) = ga_reverse(a)
"""Grade involution of a blade, `(-1)^k A`, times an optional factor."""
ga_grade_involution(a::Subspace, factor::Real = 1.0) = a * (isodd(grade(a)) ? -factor : factor)
"""Clifford conjugate of a blade, `(-1)^{k(k+1)/2} A`, times an optional factor."""
ga_clifford_conjugate(a::Subspace, factor::Real = 1.0) = a * (grade(a) % 4 in (1, 2) ? -factor : factor)

"""
    ga_hermitian_conjugate(blade, factor = 1)

The reverse with the sign of `det G`, so that its product with the blade is not negative. Zero for a null blade.
"""
ga_hermitian_conjugate(a::Subspace, factor::Real = 1.0) = ga_reverse(a, factor * sign(metric_gram_matrix_determinant(a)))

not_invertible() = throw(GeometryError("The blade is zero or null, so it has no inverse."))

"""
    ga_inverse(blade, factor = 1)

`factor · A⁻¹` with `A A⁻¹ = 1`. Also written `inv(A)`. Raises [`GeometryError`](@ref) for a null blade.
"""
function ga_inverse(a::Subspace, factor::Real = 1.0)
    m = magnitude_squared(a)
    m != 0.0 && isfinite(m) || not_invertible()
    return ga_reverse(a, factor / m)
end
Base.inv(a::Subspace) = ga_inverse(a)

"""[`ga_hermitian_conjugate`](@ref) divided by [`hermitian_norm_squared`](@ref)."""
function ga_hermitian_inverse(a::Subspace, factor::Real = 1.0)
    m = hermitian_norm_squared(a)
    m != 0.0 && isfinite(m) || not_invertible()
    return ga_hermitian_conjugate(a, factor / m)
end

"""
    ga_exp(blade) -> (scalar, bivector_part)

Exponential of a blade of grade 2 in the geometric algebra: `cos α + A sin α / α` if `A² = −α²`, the hyperbolic functions if
`A² = α²`, and `1 + A` if `A² = 0`.
"""
function ga_exp(a::Subspace)
    grade(a) == 2 || throw(ArgumentError("The blade must have the grade 2."))
    sq = squared(a)
    alpha = sqrt(abs(sq))
    return sq <= 0.0 ? (cos(alpha), a * unnormalized_sinc(alpha)) : (cosh(alpha), a * sinhc(alpha))
end

# ------------------------------------------------------------------------------------------------- products

"""
    outer_product(a, b, …)

`A ∧ B ∧ …`, also written `A ∧ B`. It is zero if the subspaces are not independent. Alias: `ga_op`.
"""
function outer_product(a::Subspace, others::Subspace...)
    blades = (a, others...)
    all(b -> space_dimensions(b) == space_dimensions(a), blades) ||
        throw(DimensionMismatch("The blades must belong to spaces of the same dimension."))
    sum(grade, blades) > space_dimensions(a) && return scalar_zero(a.space)
    w = prod(weight, blades)
    factors = filter(b -> grade(b) > 0, blades)
    length(factors) <= 1 && return with_weight(isempty(factors) ? a : only(factors), w)
    return blade_from_image(a.space, reduce(hcat, [b.basis for b in factors]), w, 1.0)
end
const ga_op = outer_product
const direct_sum = outer_product

"""
    a ∧ b

Outer product of blades, multivectors, or numbers. Type `\\wedge` and press TAB.
"""
function ∧ end
∧(a::Subspace, b::Subspace) = outer_product(a, b)
∧(a::Subspace, v::AbstractVector{<:Real}) = outer_product(a, vector(a.space, v))
∧(v::AbstractVector{<:Real}, a::Subspace) = outer_product(vector(a.space, v), a)
∧(a, b, c, rest...) = foldl(∧, (a, b, c, rest...))      # for ∧(blades...)

"""
    inner_product(a, b)

Scalar product of two blades: the grade-0 part of the geometric product `A B`, that is,
`(-1)^{k(k-1)/2} w_A w_B det(Q_Aᵀ M Q_B)`. It is 0 for different grades. Also written `A ⋅ B`.
"""
function inner_product(a::Subspace, b::Subspace)
    grade(a) == grade(b) || return 0.0
    d = a === b ? metric_gram_matrix_determinant(a) : determinant_data(get_cross_gram_matrix(a, b), tolerances(a).zero)
    return with_reverse_sign(weighted_determinant(a.weight, b.weight, d), grade(a))
end
LinearAlgebra.dot(a::Subspace, b::Subspace) = inner_product(a, b)

"""The [`inner_product`](@ref) of two blades as a blade of grade 0."""
ga_sp(a::Subspace, b::Subspace) = scalar(a.space, inner_product(a, b))

"""
    left_contraction(a, b)

`A ⌋ B`, the part of `A B` with the grade `k_B − k_A`: the vectors of B that are orthogonal to A. Alias: `ga_lcp`.
"""
function left_contraction(a::Subspace, b::Subspace)
    ka, kb = grade(a), grade(b)
    ka > kb && return scalar_zero(a.space)
    ka == kb && return ga_sp(a, b)
    ka == 0 && return b * a.weight
    r = contraction_frame(a, b)
    r === nothing && return scalar_zero(a.space)
    volume, v = r
    return new_blade(a.space, b.basis * v, with_reverse_sign(a.weight * b.weight * volume, ka))
end

"""
    right_contraction(a, b)

`A ⌊ B`, the part of `A B` with the grade `k_A − k_B`. Alias: `ga_rcp`.
"""
function right_contraction(a::Subspace, b::Subspace)
    ka, kb = grade(a), grade(b)
    # A ⌊ B = (-1)^{k_B (k_A − k_B)} B ⌋ A
    return isodd(kb * (ka - kb)) ? -left_contraction(b, a) : left_contraction(b, a)
end

# Signed volume of the projection of the smaller frame on the larger one, and local coordinates of the complement of that
# projection. From the SVD U Σ Vᵀ of the cross Gram matrix; the determinants of U and V give the sign.
function contraction_frame(a::Subspace, b::Subspace)
    ka, kb = grade(a), grade(b)
    f = svd(get_cross_gram_matrix(a, b); full = true)
    threshold = tolerances(a).rank * max(f.S[1], metric_entry_scale(a.space))
    f.S[ka] > threshold || return nothing
    z = tolerances(a).zero
    return scaled_product(f.S) * determinant_sign(f.U, z) * determinant_sign(f.Vt, z), f.V[:, ka+1:kb]
end

"""
    symmetric_inner_product(a, b)

The left or right contraction of the blade of smaller grade on the other one (Hestenes' inner product). Alias: `ga_fdp`.
"""
symmetric_inner_product(a::Subspace, b::Subspace) = grade(a) <= grade(b) ? left_contraction(a, b) : right_contraction(a, b)

const ga_lcp = left_contraction
const ga_rcp = right_contraction
const ga_fdp = symmetric_inner_product

"""`v ⌋ A` for a vector v."""
vector_left_contraction(a::Subspace, v) = left_contraction(vector(a.space, v), a)
"""`A ⌊ v` for a vector v."""
vector_right_contraction(a::Subspace, v) = right_contraction(a, vector(a.space, v))

# ---------------------------------------------------------------------------------------- duals and complements

"""
    get_hodge_dual_data(blade) -> (weight, basis)

Orthonormal frame B of the Euclidean complement and the weight w with `Q ∧ B = I` for `det [Q B] = 1`.
"""
function get_hodge_dual_data(a::Subspace)
    n, k = size(a.basis)
    k == 0 && return a.weight, eye(n)
    k == n && return a.weight * determinant_sign(a.basis, tolerances(a).zero), zeros(n, 0)
    f = LinearAlgebra.qrfactUnblocked!(copy(a.basis))  # the factorization that gives access to its reflectors
    # Q = H₁ … H_k R with R = diag(±1). Each reflector that is not the identity has the determinant -1.
    orientation = prod(sign, diag(f.R)) * (isodd(count(!iszero, f.τ)) ? -1.0 : 1.0)
    return a.weight * orientation, f.Q * [zeros(k, n - k); eye(n - k)]
end

"""
    hodge_dual(blade, factor = 1)

The blade D of the Euclidean orthogonal complement with `A ∧ D = w² · factor · I`. The metric is not used.
"""
function hodge_dual(a::Subspace, factor::Real = 1.0)
    w, b = get_hodge_dual_data(a)
    return new_blade(a.space, b, w * factor)
end

"""Inverse of [`hodge_dual`](@ref)."""
function hodge_undual(a::Subspace, factor::Real = 1.0)
    k = grade(a)
    return hodge_dual(a, isodd(k * (space_dimensions(a) - k)) ? -factor : factor)
end

"""
    ga_undual(blade, factor = 1)

`factor · A I`, up to the reverse: the contraction `A ⌋ I` with the unit pseudoscalar `I = e₁ ∧ … ∧ e_n`. It exists for every
metric and is zero if the metric is degenerate on A in a way that loses a dimension.
"""
function ga_undual(a::Subspace, factor::Real = 1.0)
    f = with_reverse_sign(factor, grade(a))
    is_euclidean(a.space) && return hodge_dual(a, f)
    image = blade_from_image(a.space, metric_weighted_basis(a), a.weight, metric_entry_scale(a.space))
    return grade(image) == grade(a) ? hodge_dual(image, f) : scalar_zero(a.space)
end

"""
    ga_dual(blade, factor = 1)

`factor · A ⌋ I⁻¹`. Raises [`GeometryError`](@ref) for a degenerate metric, in which the pseudoscalar has no inverse; use
[`ga_undual`](@ref) there. `ga_undual(ga_dual(A)) = A`.
"""
function ga_dual(a::Subspace, factor::Real = 1.0)
    w = inverse_pseudoscalar_weight(a.space)
    isfinite(w) || throw(GeometryError("The dual does not exist in a degenerate metric. Use ga_undual."))
    return ga_undual(a, w * factor)
end

"""
    complement(blade, weight = 1)

Blade of the metric orthogonal complement C with the given weight, oriented so that `det [Q C] > 0`. For a blade that fills
the space it is the scalar `weight · sign det Q`.
"""
function complement(a::Subspace, w::Real = 1.0)
    n, k = size(a.basis)
    z = tolerances(a).zero
    k == 0 && return pseudoscalar(a.space, w)
    k == n && return scalar(a.space, w * (determinant_sign(a.basis, z) < 0 ? -1.0 : 1.0))
    # The vectors x with (M Q)ᵀ x = 0
    c = get_hodge_dual_data(subspace(a.space, metric_weighted_basis(a)))[2]
    size(c, 2) == n - k && determinant_sign([a.basis c], z) < 0 && (c[:, 1] .*= -1.0)
    return new_blade(a.space, c, w)
end

"""
    get_euclidean_oriented_hyperplane_normal(blade)

Euclidean normal of a blade of grade n − 1, with the length |w| and the orientation of [`hodge_dual`](@ref).
Inverse of [`hyperplane_from_normal`](@ref). Alias: `get_grassmann_oriented_hyperplane_normal`.
"""
function get_euclidean_oriented_hyperplane_normal(a::Subspace)
    dual_subspace_dimensions(a) == 1 || throw(ArgumentError("The blade must be a hyperplane (grade n − 1)."))
    w, b = get_hodge_dual_data(a)
    return b[:, 1] * w
end
const get_grassmann_oriented_hyperplane_normal = get_euclidean_oriented_hyperplane_normal

"""
    get_reciprocal_subspace(blade)

The parallel blade R with the scalar product `A ⋅ R = 1`.
"""
function get_reciprocal_subspace(a::Subspace)
    (is_zero(a) || is_null(a)) && not_invertible()
    d = weighted_determinant(a.weight, 1.0, metric_gram_matrix_determinant(a))
    return with_weight(a, with_reverse_sign(1.0, grade(a)) / d)
end

"""
    get_reciprocal_basis(blade)

`Q G⁺`, the frame X in the subspace with `Xᵀ M Q = I`.
"""
get_reciprocal_basis(a::Subspace) = a.basis * metric_gram_pseudo_inverse(a)

# --------------------------------------------------------------------------------------------- linear maps

"""
    map_using(x, A)

Image of a blade or bivector under a linear map (a matrix or a [`Similitude`](@ref)). A blade becomes zero if the map loses a
dimension of it.
"""
function map_using(a::Subspace, matrix)
    m = check_square(a.space, matrix)
    return blade_from_image(a.space, m * a.basis, a.weight, norm(m))
end

"""
    rotate_using(blade, planes)

Rotate a blade by a list of plane rotations `(u, v, angle)` with orthonormal vectors u and v; the first one is applied first.
"""
function rotate_using(a::Subspace, planes)
    b = a.basis
    for (u, v, angle) in planes
        pu, pv = u' * b, v' * b
        s, c1 = sin(angle), -2.0 * sin(0.5 * angle)^2
        b = b + u * (c1 * pu - s * pv) + v * (s * pu + c1 * pv)
    end
    return blade_from_image(a.space, b, a.weight, 1.0)
end

"""
    map_using_cga_musical_isomorphism(blade)

The self-inverse map `e₊ ↦ (5 e₊ + 3 e₋)/4`, `e₋ ↦ −(3 e₊ + 5 e₋)/4` of conformal space, which maps the null vectors
`e_o` to `−e_∞` and `e_∞` to `−e_o`. The identity for a Euclidean space.
"""
function map_using_cga_musical_isomorphism(a::Subspace)
    is_euclidean(a.space) && return a
    is_minkowski(a.space) || throw(ArgumentError("The space must be a Minkowski space."))
    n = space_dimensions(a)
    b = copy(a.basis)
    p, m = a.basis[n-1, :], a.basis[n, :]
    b[n-1, :] = 1.25p - 0.75m
    b[n, :] = 0.75p - 1.25m
    return blade_from_image(a.space, b, a.weight, 0.0)
end

function zero_out_rows(a::Subspace, rows)
    isempty(rows) && return a
    b = copy(a.basis)
    b[rows, :] .= 0.0
    return blade_from_image(a.space, b, a.weight, 1.0)
end
"""Set the first k coordinates of all vectors of a blade to zero."""
zero_out_first_rows(a::Subspace, k::Integer) = zero_out_rows(a, 1:min(k, space_dimensions(a)))
"""Set the last k coordinates of all vectors of a blade to zero."""
zero_out_last_rows(a::Subspace, k::Integer) =
    zero_out_rows(a, max(1, space_dimensions(a) - k + 1):space_dimensions(a))

# ------------------------------------------------------------------------------------ projections and reflections

# M Q G⁺ for a degenerate diagonal metric, otherwise nothing. The Gram matrix has the squared condition number of the part of
# the frame that the metric sees; this matrix comes from an SVD of √|M| Q instead.
function metric_reciprocal_basis(a::Subspace)
    x = a.cache.reciprocal
    x === nothing || return something(x)
    r = compute_metric_reciprocal_basis(a)
    a.cache.reciprocal = Some{Union{Nothing,Matrix{Float64}}}(r)
    return r
end

function compute_metric_reciprocal_basis(a::Subspace)
    s = a.space
    grade(a) > 0 && is_degenerate(s) && is_diagonal(s) || return nothing
    d = diag(metric_matrix(s))
    root = sqrt.(abs.(d))
    f = svd(root .* a.basis)
    rank = tolerances(a).rank
    r = count(x -> x^2 > rank * max(metric_entry_scale(s), f.S[1]^2), f.S)
    r == 0 && return zeros(size(a.basis))
    u = f.U[:, 1:r]
    su = sign.(d) .* u                  # G = V Σ (Uᵀ S U) Σ Vᵀ with S = sign(M)
    l, w = eigh(symmetrize(u' * su))
    minimum(abs, l) > rank || return nothing
    return root .* (su * ((w ./ l') * (w' * (f.Vt[1:r, :] ./ f.S[1:r]))))
end

# Coordinates G⁺ Qᵀ M x of the projection
function projection_coordinates(a::Subspace, x::AbstractVecOrMat)
    r = metric_reciprocal_basis(a)
    r === nothing || return r' * x
    y = metric_weighted_basis(a)' * x
    return is_euclidean(a.space) ? y : metric_gram_pseudo_inverse(a) * y
end

function project_rows(a::Subspace, x)
    y = check_rows(a.space, x)
    return grade(a) == space_dimensions(a) ? copy(y) : a.basis * projection_coordinates(a, y)
end

"""
    project_vector(blade, v)
    project_vector(bivector, v)

Metric orthogonal projection of a vector on the subspace of a blade, or on the support of a bivector.
"""
project_vector(a::Subspace, v) = project_rows(a, check_vector(a.space, v))
"""Projection of the columns of a matrix on the subspace of a blade."""
project_column_vectors(a::Subspace, x) = project_rows(a, check_columns(a.space, x))

"""
    reject_vector(blade, v)

`v − project_vector(blade, v)`, or exactly zero if v is in the subspace to the geometric tolerance.
"""
function reject_vector(a::Subspace, v)
    x = check_vector(a.space, v)
    r = x - project_vector(a, x)
    return norm(r) < tolerances(a).geometric * norm(x) ? zero(x) : r
end

"""
    project_subspace(a, b)

Projection of the blade b on the subspace of a. Zero if the projection loses a dimension.
"""
function project_subspace(a::Subspace, b::Subspace)
    p = project_column_vectors(a, b.basis)
    return blade_from_image(a.space, p, b.weight, max(1.0, norm(p)))
end

"""
    reject_subspace(a, b)

The blade of the rejections of the vectors of b from the subspace of a. Zero if that loses a dimension.
"""
function reject_subspace(a::Subspace, b::Subspace)
    r = b.basis - project_column_vectors(a, b.basis)
    return blade_from_image(a.space, r, b.weight, max(1.0, norm(r)))
end

"""Matrix `Q G⁺ Qᵀ M` of the projection on the subspace of a blade."""
get_projection_matrix(a::Subspace) = project_column_vectors(a, eye(space_dimensions(a)))
"""Matrix `2 P − I` of the reflection in the subspace of a blade."""
get_reflection_matrix(a::Subspace) = 2.0 * get_projection_matrix(a) - I

"""
    reflect_vector(blade, v)

`2 P v − v`: the subspace is fixed and its orthogonal complement is reversed.
"""
reflect_vector(a::Subspace, v) = 2.0 * project_vector(a, v) - check_vector(a.space, v)
"""[`reflect_vector`](@ref) for the columns of a matrix."""
reflect_column_vectors(a::Subspace, x) = 2.0 * project_column_vectors(a, x) - check_columns(a.space, x)

"""
    reflect_subspace(mirror, b)

Reflection of the blade b in the subspace of `mirror`, applied to each vector of b. The function
[`reflect_in_subspace`](@ref)`(b, mirror)` has the arguments in the other order.
"""
reflect_subspace(a::Subspace, b::Subspace) =
    blade_from_image(a.space, reflect_column_vectors(a, b.basis), b.weight, 0.0)

"""
    reflect_in_subspace(x, mirror)

Reflection of a blade, bivector or similitude in the subspace of `mirror`.
"""
reflect_in_subspace(b::Subspace, mirror::Subspace) = reflect_subspace(mirror, b)

# Versor products of blades: the sign depends on which of the two are represented by their duals.
"""Reflection of a direct (OPNS) blade in a direct mirror."""
opns_reflect_in_opns_subspace(b::Subspace, mirror::Subspace) = reflect_subspace(mirror, b)
"""Reflection of a direct (OPNS) blade in a mirror given by its dual."""
opns_reflect_in_ipns_subspace(b::Subspace, mirror::Subspace) = signed(reflect_subspace(mirror, b), grade(b))
"""Reflection of a dual (IPNS) blade in a direct mirror."""
ipns_reflect_in_opns_subspace(b::Subspace, mirror::Subspace) =
    signed(reflect_subspace(mirror, b), grade(mirror) + space_dimensions(b))
"""Reflection of a dual (IPNS) blade in a mirror given by its dual."""
ipns_reflect_in_ipns_subspace(b::Subspace, mirror::Subspace) =
    signed(reflect_subspace(mirror, b), grade(mirror) + grade(b))
signed(a::Subspace, exponent::Integer) = isodd(exponent) ? -a : a

"""
    subtract_normal_component(blade, normal, factor)

Apply `x ↦ x − factor ⟨x, n⟩ n / ⟨n, n⟩` to a blade: a projection on the hyperplane for the factor 1, a reflection for 2.
"""
function subtract_normal_component(a::Subspace, normal, factor::Real)
    v = check_vector(a.space, normal)
    e = norm(v)
    e > 0.0 && isfinite(e) || throw(ArgumentError("The normal must be finite and not zero."))
    v = v / e
    q = norm_squared(a.space, v)
    abs(q) > tolerances(a).zero * metric_entry_scale(a.space) ||
        throw(GeometryError("The normal is a null vector, so the reflection or projection does not exist."))
    b = a.basis - v * ((factor / q) * get_metric_cross_vector(a, v))'
    return blade_from_image(a.space, b, a.weight, factor == 2.0 ? 0.0 : max(1.0, norm(b)))
end

"""
    reflect_in_hyperplane(x, normal)

Reflection of a blade, bivector or similitude in the hyperplane orthogonal to `normal`.
"""
reflect_in_hyperplane(a::Subspace, normal) = subtract_normal_component(a, normal, 2.0)
"""Projection of a blade on the hyperplane orthogonal to `normal`."""
project_on_hyperplane(a::Subspace, normal) = subtract_normal_component(a, normal, 1.0)

"""Coordinates `Qᵀ x` of a vector in the orthonormal frame of a blade."""
to_local_coordinates(a::Subspace, x) = a.basis' * check_vector(a.space, x)
"""The vector `Q y` with the coordinates y in the orthonormal frame of a blade."""
to_world_coordinates(a::Subspace, y) = a.basis * as_vector(y, grade(a))

# ------------------------------------------------------------------------------------------- set operations

"""
    join(a, b)

The smallest subspace that contains both blades, with the weight 1. Alias: `union(a, b)`.
"""
Base.join(a::Subspace, b::Subspace) = with_weight(subspace(a.space, [a.basis b.basis]), 1.0)
Base.union(a::Subspace, b::Subspace) = join(a, b)

"""
    meet(a, b)

The common subspace of two blades with the weight 1, or the zero scalar if they have only the zero vector in common.
Alias: `intersect(a, b)`.
"""
function meet(a::Subspace, b::Subspace)
    (grade(a) == 0 || grade(b) == 0) && return scalar_zero(a.space)
    f = svd(a.basis' * b.basis; full = true)
    k = count(>=(1.0 - tolerances(a).rank), f.S)
    return k == 0 ? scalar_zero(a.space) : new_blade(a.space, a.basis * f.U[:, 1:k], 1.0)
end
Base.intersect(a::Subspace, b::Subspace) = meet(a, b)

"""
    symmetric_difference(a, b)

The Euclidean orthogonal complement of the [`meet`](@ref) inside the `join`, with the weight 1. Alias: `symdiff(a, b)`.
"""
function symmetric_difference(a::Subspace, b::Subspace)
    j, m = join(a, b), meet(a, b)
    grade(m) == 0 && return j
    grade(j) == grade(m) && return scalar_zero(a.space)
    return with_weight(subspace(a.space, j.basis - m.basis * (m.basis' * j.basis)), 1.0)
end
Base.symdiff(a::Subspace, b::Subspace) = symmetric_difference(a, b)

"""
    decompose(a, v, b) -> (x, y)

Split `v = x + y` with x in the subspace of a and y in the subspace of b. The parts are oblique, not orthogonal projections. If
`v` is not in the sum of the subspaces, its metric projection on the sum is split.
"""
function decompose(a::Subspace, v, b::Subspace)
    x = check_vector(a.space, v)
    ka, m = grade(a), grade(a) + grade(b)
    n = space_dimensions(a)
    m == 0 && return zeros(n), zeros(n)
    frame = [a.basis b.basis]
    s = svdvals(frame)
    m <= n && s[m] > tolerances(a).rank * max(1.0, s[1]) ||
        throw(GeometryError("The subspaces intersect, so the parts are not unique."))
    z, r = thin_qr(frame)
    y = m == n ? z' * x : projection_coordinates(new_blade(a.space, z, 1.0), x)
    c = UpperTriangular(r) \ y
    return a.basis * c[1:ka], b.basis * c[ka+1:m]
end

# ------------------------------------------------------------------------------------------------ factoring

"""
    factor_out(a, b)

The blade C with `C ∧ B = A`, orthogonal to B in the Euclidean sense. B must be contained in A.
"""
function factor_out(a::Subspace, b::Subspace)
    t = tolerances(a)
    is_near_zero(b) && throw(GeometryError("A zero blade cannot be factored out."))
    ka, kb = grade(a), grade(b)
    x = a.basis' * b.basis
    kb <= ka && max_abs(x' * x - I) <= t.geometric ||
        throw(GeometryError("The second blade is not contained in the first one."))
    w = a.weight / b.weight
    kb == 0 && return with_weight(a, w)
    kb == ka && return scalar(a.space, w * determinant_sign(x, t.zero))
    u = qr(x).Q * [zeros(kb, ka - kb); eye(ka - kb)]
    determinant_sign([u x], t.zero) < 0 && (u[:, 1] .*= -1.0)
    return new_blade(a.space, a.basis * u, w)
end

# C with C ∧ (Q x) = A for local coordinates x
function factor_out_local_vector(a::Subspace, x::Vec)
    len = norm(x)
    len > 0.0 && isfinite(len) || throw(GeometryError("The vector has no component in the subspace."))
    return factor_out(a, new_blade(a.space, a.basis * reshape(x / len, :, 1), len))
end

need_vector_factor(a::Subspace) =
    grade(a) > 0 || throw(ArgumentError("A blade of grade 0 has no vector factor."))

"""
    factor_out_vector(blade, v)

The blade B with `B ∧ v = A` for a vector v in the subspace.
"""
function factor_out_vector(a::Subspace, v)
    need_vector_factor(a)
    x = check_vector(a.space, v)
    y = a.basis' * x
    norm(x) > tolerances(a).zero || throw(GeometryError("A zero vector cannot be factored out."))
    (norm(x - a.basis * y) / norm(x))^2 <= tolerances(a).geometric ||
        throw(GeometryError("The vector is not in the subspace."))
    return factor_out_local_vector(a, y)
end

"""The blade B with `B ∧ P(v) = A`, where `P(v)` is the metric projection of v on the subspace."""
function factor_out_projection_of_vector(a::Subspace, v)
    need_vector_factor(a)
    return factor_out_local_vector(a, projection_coordinates(a, check_vector(a.space, v)))
end

"""Inverse `P(v) / ⟨P(v), P(v)⟩` of the metric projection of v on the subspace, as a blade of grade 1."""
function inverse_projection_of_vector(a::Subspace, v)
    need_vector_factor(a)
    p = project_vector(a, v)
    is_null_vector(a.space, p / max(norm(p), TINY)) &&
        throw(GeometryError("The projection of the vector is zero or null, so it has no inverse."))
    return ga_inverse(new_blade(a.space, reshape(p / norm(p), :, 1), norm(p)))
end

"""
    randomize_basis(blade, rng = default_rng(); ignore_orientation = false)

The same blade with a random orthonormal frame.
"""
function randomize_basis(a::Subspace, rng::AbstractRNG = default_rng(); ignore_orientation::Bool = false)
    k = grade(a)
    k == 0 && return a
    q = random_orthogonal_matrix(rng, k)
    w = ignore_orientation ? a.weight : a.weight * determinant_sign(q, tolerances(a).zero)
    return new_blade(a.space, a.basis * q, w)
end

"""The blade of the frame vectors for which `predicate` is true, with the same weight."""
filter_basis_vectors(predicate, a::Subspace) =
    new_blade(a.space, columns(filter(predicate, basis_vectors(a)), space_dimensions(a)), a.weight)
