# Functions of a space that create blades, bivectors and similitudes.

# --------------------------------------------------------------------------------------------------- blades

"""
    scalar(space, w = 1)

Blade of grade 0 with the weight w.
"""
scalar(s::Space, w::Real = 1.0) = subspace(s, zeros(dimensions(s), 0), w)
"""The zero blade of grade 0."""
scalar_zero(s::Space) = scalar(s, 0.0)

"""
    pseudoscalar(space, w = 1)

The blade `w e₁ ∧ … ∧ e_n`.
"""
pseudoscalar(s::Space, w::Real = 1.0) = subspace(s, eye(dimensions(s)), w; assume_orthonormal = true)

"""
    vector(space, v, weight = 1)
    vector(space, x₁, x₂, …)

Blade of grade 1. The second form fills missing coordinates with zeros. A vector of length zero gives the zero blade.
"""
function vector(s::Space, v::Union{AbstractVecOrMat{<:Real},Tuple}, w::Real = 1.0)
    x = check_vector(s, v)
    return subspace(s, reshape(x, :, 1), w)
end
function vector(s::Space, x::Real, more::Real...)
    v = (x, more...)
    length(v) <= dimensions(s) || throw(DimensionMismatch("More coordinates than dimensions."))
    return vector(s, [collect(Float64, v); zeros(dimensions(s) - length(v))])
end
"""The zero blade; the same as [`scalar_zero`](@ref)."""
vector_zero(s::Space) = scalar_zero(s)

"""
    basis_subspace(space, i, j, …; weight = 1)

The blade `weight · e_i ∧ e_j ∧ …` of standard basis vectors.
"""
basis_subspace(s::Space, indices::Integer...; weight::Real = 1.0) =
    subspace(s, basis_column_vectors(s, indices...), weight)

"""
    basis_subspaces(space)
    basis_subspaces(space, k)

All basis blades of a space, or those of grade k.
"""
basis_subspaces(s::Space, k::Integer) = [basis_subspace(s, c...) for c in combinations(dimensions(s), k)]
basis_subspaces(s::Space) = reduce(vcat, [basis_subspaces(s, k) for k in 0:dimensions(s)])

"""
    subspace_from_blade_terms(space, terms)

The blade with the given coordinates in the exterior algebra, for example `Dict([1, 2] => 2, [1, 3] => -1)` or a list of such
pairs. The order of the indices gives the sign. All terms must have the same grade and form a blade; this is not checked for the
terms that do not contain at least k − 1 indices of the largest one.
"""
function subspace_from_blade_terms(s::Space, blade_terms)
    n, zero = dimensions(s), tolerances(s).zero
    terms = BladeTerms()
    for (indices, c) in blade_terms
        key = collect(Int, indices)
        allunique(key) && all(i -> 1 <= i <= n, key) || throw(ArgumentError("Invalid indices $key."))
        abs(c) > zero || continue
        p = sortperm(key)
        odd = isodd(count(p[i] > p[j] for j in eachindex(p) for i in 1:j-1))
        terms[key[p]] = get(terms, key[p], 0.0) + (odd ? -c : c)
    end
    isempty(terms) && return scalar_zero(s)
    k = length(first(keys(terms)))
    all(x -> length(x) == k, keys(terms)) || throw(ArgumentError("All terms must have the same grade."))
    # With the largest coefficient w at the indices s, the vector c has the coordinate 1 at s_c, and at each other index r
    # the coefficient of the blade in which r replaces s_c.
    w, pivot = findmax(abs, terms)
    w = terms[pivot]
    basis = zeros(n, k)
    for c in 1:k
        basis[pivot[c], c] = 1.0
        for r in setdiff(1:n, pivot)
            key = sort!([deleteat!(copy(pivot), c); r])
            shift = c - findfirst(==(r), key)
            basis[r, c] = (isodd(shift) ? -1.0 : 1.0) * get(terms, key, 0.0) / w
        end
    end
    return subspace(s, basis, w)
end

"""
    bivector_subspace(space, u, v, weight = 1)

The blade `weight · u ∧ v`.
"""
bivector_subspace(s::Space, u, v, w::Real = 1.0) = subspace(s, [check_vector(s, u) check_vector(s, v)], w)

need_dimensions(s::Space, n::Integer) =
    dimensions(s) == n || throw(DimensionMismatch("The space must have $n dimensions."))
"""The blade `xy e₁₂` of a space of two dimensions."""
bivector_subspace_2d(s::Space, xy::Real) = (need_dimensions(s, 2); pseudoscalar(s, xy))
"""The blade `xy e₁₂ + xz e₁₃ + yz e₂₃` of a space of three dimensions."""
bivector_subspace_3d(s::Space, xy::Real, xz::Real, yz::Real) =
    (need_dimensions(s, 3); hyperplane_from_normal(s, [yz, -xz, xy]))
"""The blade `w e₁₂₃` of a space of three dimensions."""
trivector_3d(s::Space, w::Real) = (need_dimensions(s, 3); pseudoscalar(s, w))

"""
    bivector_subspace_from_matrix(space, C)

The blade of grade 2 with the skew coefficient matrix C. Raises [`GeometryError`](@ref) if C is not a single blade.
"""
function bivector_subspace_from_matrix(s::Space, matrix)
    c = check_square(s, matrix)
    is_near_skew_symmetric(c, tolerances(s).zero) || throw(ArgumentError("The matrix must be skew-symmetric."))
    r, k = Tuple(argmax(abs.(c)))
    abs(c[r, k]) <= tolerances(s).zero && return basis_subspace(s, 1, 2; weight = 0.0)
    q = positive_qr(c[:, [r, k]])[1]
    w = dot(q[:, 1], c * q[:, 2])
    norm(c - w * wedge_matrix(q[:, 1], q[:, 2])) <= tolerances(s).geometric * norm(c) ||
        throw(GeometryError("The bivector is not a single blade."))
    return new_blade(s, q, w)
end

"""
    hyperplane_from_normal(space, normal, weight = 1)

The blade of grade n − 1 that is orthogonal to `normal` in the Euclidean sense, with the weight `weight · ‖normal‖`, oriented so
that [`get_euclidean_oriented_hyperplane_normal`](@ref) returns the normal. Alias: `hyperplane_from_euclidean_normal`.
"""
hyperplane_from_normal(s::Space, normal, w::Real = 1.0) =
    is_zero(vector(s, normal)) ? new_blade(s, eye(dimensions(s))[:, 1:end-1], 0.0) : hodge_undual(vector(s, normal, w))
const hyperplane_from_euclidean_normal = hyperplane_from_normal

"""
    concatenate_bases(blades…)

The frames of several blades side by side.
"""
concatenate_bases(blades::Subspace...) = reduce(hcat, [b.basis for b in blades])

# ------------------------------------------------------------------------------------------------ bivectors

"""The bivector zero."""
zero_bivector(s::Space) = new_bivector(s, zeros(dimensions(s), dimensions(s)))

"""
    bivector_from_isometry_generator_matrix(space, L)

The bivector with the metric-skew generator L.
"""
bivector_from_isometry_generator_matrix(s::Space, l) =
    bivector(s, bivector_coefficients_from_isometry_generator_matrix(s, l))

"""
    bivector_from_rotor_matrix(space, R)

The bivector B with `exp(B) = R`.
"""
bivector_from_rotor_matrix(s::Space, r) =
    bivector_from_isometry_generator_matrix(s, bivector_isometry_generator_matrix_from_rotor_matrix(s, r))
"""The bivector of the isometry part of a similitude; the same as [`get_logarithm_bivector`](@ref)."""
bivector_from_rotor_similitude(s::Space, f::Similitude) = (check_same_metric_space(s, f); get_logarithm_bivector(f))
check_same_metric_space(s::Space, x) =
    is_same_metric(s, base_space(x)) || throw(ArgumentError("The object belongs to a space with another metric."))

"""The bivector `u ∧ v`."""
bivector_from_outer_product(s::Space, u, v) = bivector(s, wedge_matrix(check_vector(s, u), check_vector(s, v)))
"""The bivector of a blade of grade 2."""
bivector_from_subspace(s::Space, a::Subspace) = bivector(s, get_bivector_matrix(a))
"""The sum of blades of grade 2."""
bivector_from_subspace_sum(s::Space, blades) =
    foldl((b, a) -> b + bivector_from_subspace(s, a), blades; init = zero_bivector(s))

# ---------------------------------------------------------------------------------------------- similitudes

"""
    similitude_from_isometry_matrix(space, A, scale = 1)

The similitude `x ↦ scale · A x` for an isometry A, with the smallest possible number of reflections (see
[`get_reflection_normals`](@ref)).
"""
function similitude_from_isometry_matrix(s::Space, matrix, scale::Real = 1.0)
    a = check_square(s, matrix)
    is_isometry(s, a) || throw(ArgumentError("The matrix is not an isometry of the metric."))
    return similitude(s, get_reflection_normals(s, a), scale)
end

"""
    similitude_from_similarity_matrix(space, A)

The similitude of a matrix `A = s R` with an isometry R and `s > 0`.
"""
function similitude_from_similarity_matrix(s::Space, matrix)
    scale = estimate_similarity_scale(s, matrix)
    scale > 0.0 || throw(ArgumentError("The matrix is not a similarity of the metric."))
    return similitude_from_isometry_matrix(s, as_matrix(matrix) / scale, scale)
end

"""
    similitude_from_bivector(space, bivector, scale = 1)
    similitude_from_bivector(space, blade, scale = 1)

`scale · exp(L)` for a bivector or a blade of grade 2.
"""
function similitude_from_bivector(s::Space, b::Bivector, scale::Real = 1.0)
    check_same_metric_space(s, b)
    is_euclidean(s) && return similitude(s, plane_rotation_normals(canonical_plane_list(b), dimensions(s)), scale)
    return similitude(s, get_reflection_normals(s, exp_as_matrix(b)), scale)
end

function similitude_from_bivector(s::Space, a::Subspace, scale::Real = 1.0)
    grade(a) == 2 || throw(ArgumentError("The blade must have the grade 2."))
    is_zero(a) && return identity_similitude(s, scale)
    is_euclidean(s) &&
        return similitude(s, plane_rotation_normals([(a.basis[:, 1], a.basis[:, 2], a.weight)], dimensions(s)), scale)
    normals, matrix = plane_exponential(s, a.basis[:, 1], a.basis[:, 2], a.weight)
    return similitude(s, normals === nothing ? get_reflection_normals(s, matrix) : normals, scale)
end

# exp(w (u vᵀ − v uᵀ)) is the product of the reflections along u turned by ∓w/4.
function plane_rotation_normals(planes, n::Integer)
    normals = Vector{Float64}[]
    for (u, v, w) in planes
        s, c = sincos(0.25 * w)
        push!(normals, c * u - s * v, c * u + s * v)
    end
    return columns(normals, n)
end

"""Similitude `exp(C M)` for a skew coefficient matrix C."""
similitude_from_bivector_coefficients_matrix(s::Space, c) = exp(bivector(s, c))

"""
    similitude_from_bivector_isometry_generator_matrix(space, L)

Similitude `exp(L)` for a metric-skew matrix L. Alias: `similitude_from_bivector_matrix`.
"""
function similitude_from_bivector_isometry_generator_matrix(s::Space, l)
    is_metric_skew_symmetric(s, l) || throw(ArgumentError("The matrix is not skew-symmetric in the metric."))
    return exp(bivector_from_isometry_generator_matrix(s, l))
end
const similitude_from_bivector_matrix = similitude_from_bivector_isometry_generator_matrix

"""
    rotation(space, plane, angle)

Rotation in the plane of a blade of grade 2 with an orthonormal frame (u, v): u turns towards v by the angle. In an indefinite
metric this is `exp(−angle · u ∧ v)`, for example a boost.
"""
function rotation(s::Space, plane::Subspace, angle::Real)
    grade(plane) == 2 || throw(ArgumentError("The plane must be a blade of grade 2."))
    return similitude_from_bivector(s, with_weight(plane, -angle))
end

"""
    composite_rotation(space, (plane, angle), …)

Product of rotations; the first pair acts first.
"""
composite_rotation(s::Space, pairs...) = foldl((f, (p, a)) -> rotation(s, p, a) * f, pairs; init = identity_similitude(s))

"""
    reflection(space, blade)

Reflection in the subspace of a blade: the subspace is fixed and its orthogonal complement reversed.
"""
function reflection(s::Space, a::Subspace)
    k, n = grade(a), dimensions(s)
    k == n && return identity_similitude(s)
    k == 0 && is_euclidean(s) && return similitude(s, eye(n))
    is_null(a) && throw(GeometryError("The reflection in a null subspace is not an isometry."))
    is_degenerate(s) && return similitude_from_isometry_matrix(s, get_reflection_matrix(a))
    return similitude(s, get_metric_orthogonal_basis(complement(a)))
end

"""
    composite_reflection(space, blades…)

Product of reflections in subspaces; the first one acts first.
"""
composite_reflection(s::Space, blades...) = foldl((f, a) -> reflection(s, a) * f, blades; init = identity_similitude(s))

# ------------------------------------------------------------------------------- fitting of points (Euclidean)

need_euclidean(s::Space) = is_euclidean(s) || throw(ArgumentError("This function needs a Euclidean metric."))
need_points(points) = isempty(points) && throw(ArgumentError("The list of points is empty."))

"""
    subspace_from_points(space, points, k, weight = 1)

The k-dimensional subspace through the origin with the smallest sum of squared distances to the points.
"""
function subspace_from_points(s::Space, points, k::Integer, w::Real = 1.0)
    need_points(points)
    x = check_columns(s, collect(points))
    0 <= k <= dimensions(s) || throw(ArgumentError("Invalid dimension of the subspace."))
    return new_blade(s, svd(x; full = true).U[:, 1:k], w)
end

"""
    get_affine_flat_attitude_center(space, points) -> (blade, center)

Direction blade and centre of the affine flat that the points span.
"""
function get_affine_flat_attitude_center(s::Space, points)
    need_euclidean(s)
    need_points(points)
    x = check_columns(s, collect(points))
    center = vec(sum(x; dims = 2)) / size(x, 2)
    return size(x, 2) == 1 ? scalar(s) : subspace(s, x .- center), center
end

"""
    get_affine_flat_normal_distance(space, points) -> (blade, distance)

Dual of the direction blade of the flat through the points, and the distance of the flat from the origin. For a hyperplane the
distance has the sign of the normal.
"""
function get_affine_flat_normal_distance(s::Space, points)
    a, center = get_affine_flat_attitude_center(s, points)
    normal = ga_dual(a)
    v = project_vector(normal, center)
    d = norm(v)
    d > tolerances(s).zero && grade(normal) > 0 && dot(v, normal[1]) < 0.0 && (d = -d)
    return normal, d
end

"""
    get_subspace_sphere(space, points) -> (blade, center, radius)

The sphere through the points in the affine flat that they span, and the direction blade of the flat.
"""
function get_subspace_sphere(s::Space, points)
    need_euclidean(s)
    need_points(points)
    x = check_columns(s, collect(points))
    p = x[:, 1]
    size(x, 2) == 1 && return scalar(s), p, 0.0
    d = x[:, 2:end] .- p
    c = minimum_norm_solution(2.0 * d', vec(sum(abs2, d; dims = 1)))
    return subspace(s, d), c + p, norm(c)
end

# --------------------------------------------------------------------------------------------------- random

const RANDOM_TRIES = 100

"""
    random_similitude(space, rng = default_rng(), k = 2, scale = 1)

Similitude with k random normals that are orthogonal to each other in the metric.
"""
function random_similitude(s::Space, rng::AbstractRNG = default_rng(), k::Integer = 2, scale::Real = 1.0)
    1 <= k <= metric_rank(s) || throw(ArgumentError("k must be between 1 and the rank of the metric."))
    for _ in 1:RANDOM_TRIES
        normals = zeros(dimensions(s), 0)
        for _ in 1:RANDOM_TRIES
            v = random_direction(rng, dimensions(s))
            for _ in 1:2, n in eachcol(normals)
                v -= (inner_product(s, v, n) / norm_squared(s, n)) * n
            end
            q = norm_squared(s, v)
            # Accept only vectors that are not nearly null and that did not lose most of their length.
            norm(v) > 1e-2 && abs(q) > 1e-2 * norm(v) * norm(apply_metric(s, v)) || continue
            normals = [normals v / sqrt(abs(q))]
            size(normals, 2) == k && return similitude(s, normals, scale)
        end
    end
    throw(GeometryError("No well-conditioned orthogonal normals were found."))
end

"""Similitude with an even number of independent random normals and a positive scale, which has a logarithm (Euclidean metric)."""
function random_similitude_with_log(s::Space, rng::AbstractRNG, k::Integer, scale::Real = 1.0)
    need_euclidean(s)
    iseven(k) && scale > 0.0 || throw(ArgumentError("The number of reflections must be even and the scale positive."))
    return similitude(s, columns([random_direction(rng, dimensions(s)) for _ in 1:k], dimensions(s)), scale)
end

"""
    random_subspace(space, k, rng = default_rng(), lo = -1, hi = 1)

Random blade of grade k with a weight that is uniform in `[lo, hi)`. Also `random_scalar`, `random_vector`,
`random_bivector_subspace` and `random_hyperplane` with the arguments `(space, rng, lo, hi)`.
"""
function random_subspace(s::Space, k::Integer, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0)
    0 <= k <= dimensions(s) || throw(ArgumentError("The grade must be between 0 and the dimension."))
    w = uniform(rng, lo, hi)
    return k == 0 ? scalar(s, w) : new_blade(s, random_orthogonal_matrix(rng, dimensions(s), k), w)
end
"""Random blade of grade 0. See [`random_subspace`](@ref)."""
random_scalar(s::Space, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0) = random_subspace(s, 0, rng, lo, hi)
"""Random blade of grade 1. See [`random_subspace`](@ref)."""
random_vector(s::Space, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0) = random_subspace(s, 1, rng, lo, hi)
"""Random blade of grade 2. See [`random_subspace`](@ref)."""
random_bivector_subspace(s::Space, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0) =
    random_subspace(s, 2, rng, lo, hi)
"""Random blade of grade n − 1. See [`random_subspace`](@ref)."""
random_hyperplane(s::Space, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0) =
    random_subspace(s, dimensions(s) - 1, rng, lo, hi)

"""
    random_bivector(space, rng = default_rng(), lo = -1, hi = 1)

Bivector with uniform random coefficients in `[lo, hi)`.
"""
random_bivector(s::Space, rng::AbstractRNG = default_rng(), lo::Real = -1.0, hi::Real = 1.0) =
    new_bivector(s, random_skew_matrix(rng, dimensions(s), lo, hi))
