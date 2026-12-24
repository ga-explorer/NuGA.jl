# Angles, distances, means, interpolation, constrained least squares and alignment of subspaces.

# ---------------------------------------------------------------------------------------- principal angles

"""
    get_principal_angles(a, b) -> Vector

Principal angles between two subspaces.

For the Euclidean metric they are in ascending order in [0, π/2]. If the metric is definite on the span of both subspaces, they
are the angles in that metric. Otherwise the values are `acos σ` for the metric singular values σ ≤ 1 and `acosh σ` (rapidities)
for σ > 1, in descending order; on an indefinite span they depend on the coordinates and not only on the metric. For a scalar blade the
result is `[π/2]`.
"""
function get_principal_angles(a::Subspace, b::Subspace)
    s = a.space
    (grade(a) == 0 || grade(b) == 0) && return [pi / 2]
    is_euclidean(s) && return euclidean_principal_angles(a.basis, b.basis)
    sigma = metric_singular_values(a, b)
    t = tolerances(a)
    sign = definite_gram_sign(a)
    if sign != 0 && sign == definite_gram_sign(b) && sigma[1] <= 1.0 + t.equivalence
        # The metric angles are the Euclidean ones if both frames are orthonormal in the metric too.
        has_metric_orthonormal_frame(a, sign) && has_metric_orthonormal_frame(b, sign) &&
            return euclidean_principal_angles(a.basis, b.basis)
        w = orthonormal_columns([a.basis b.basis], 1e-13)
        l, v = eigh(get_metric_gram_matrix(s, w))
        root = symmetric_congruence(v, sqrt.(abs.(l)))
        frame(x) = root * (w' * (x.basis * metric_inverse_square_root(x)))
        return euclidean_principal_angles(frame(a), frame(b))
    end
    angles = [x <= 1.0 + t.equivalence ? acos(min(1.0, x)) : acosh(x) for x in sigma]
    # Common directions have the angle 0 exactly, which rounding errors of σ near 1 would hide.
    rank = count(>(t.rank), singular_values([a.basis b.basis]))
    shared = clamp(grade(a) + grade(b) - rank, 0, length(angles))
    angles[sortperm(abs.(sigma .- 1.0))[1:shared]] .= 0.0
    return sort!(angles; rev = true)
end

# Singular values of |G_A|^{-1/2} Q_Aᵀ M Q_B |G_B|^{-1/2}
metric_singular_values(a::Subspace, b::Subspace) =
    singular_values(metric_inverse_square_root(a) * get_cross_gram_matrix(a, b) * metric_inverse_square_root(b))

has_metric_orthonormal_frame(a::Subspace, sign::Integer) = max_abs(metric_gram_matrix(a) - sign * I) <=
    128eps() * max(1.0, metric_entry_scale(a.space)) * space_dimensions(a)

"""Smallest of the [`get_principal_angles`](@ref)."""
get_min_principal_angle(a::Subspace, b::Subspace) = minimum(get_principal_angles(a, b))
"""Largest of the [`get_principal_angles`](@ref)."""
get_max_principal_angle(a::Subspace, b::Subspace) = maximum(get_principal_angles(a, b))

# ------------------------------------------------------------------------------------------------ distances

"""
    get_gap_distance(a, b)

Sine of the largest principal angle, in [0, 1]. It is 1 for subspaces of different dimensions.
"""
function get_gap_distance(a::Subspace, b::Subspace)
    s = a.space
    grade(a) == grade(b) || return 1.0
    (grade(a) == 0 || a === b) && return 0.0
    is_euclidean(s) && return largest_principal_sine(a.basis, b.basis)
    if !is_null(a) && !is_null(b)
        projected = project_column_vectors(a, b.basis)
        residual = b.basis - projected
        sign = definite_gram_sign(a)
        if sign != 0 && sign == definite_gram_sign(b)
            has_metric_orthonormal_frame(a, sign) && has_metric_orthonormal_frame(b, sign) &&
                return largest_principal_sine(a.basis, b.basis)
            h = get_metric_gram_matrix(s, residual * metric_inverse_square_root(b))
            return sqrt(clamp(maximum(eigvalsh(sign * h)), 0.0, 1.0))
        end
        size_r, size_p = norm(residual), norm(projected)
        size_r <= 1024eps() * space_dimensions(a) * size_p && return 0.0
        size_r <= 1e-8 * max(1.0, size_p) && return size_r / max(1.0, size_p)
    end
    c = metric_singular_values(a, b)[end]
    return c >= 1.0 - tolerances(a).equivalence ? 0.0 : sqrt(1.0 - c^2)
end

"""
    get_geodesic_distance(a, b)

Root mean square of the principal angles. Missing angles of subspaces with different dimensions count as π/2.
"""
function get_geodesic_distance(a::Subspace, b::Subspace)
    k = max(grade(a), grade(b))
    k == 0 && return 0.0
    angles = get_principal_angles(a, b)
    missing_angles = max(0, k - length(angles))
    return sqrt((sum(abs2, angles) + missing_angles * (pi / 2)^2) / (length(angles) + missing_angles))
end

"""
    get_chordal_distance(a, b)

`sqrt(Σ sin²θ)` over the Euclidean principal angles of two subspaces of the same dimension.
"""
function get_chordal_distance(a::Subspace, b::Subspace)
    same_size(a, b) || throw(DimensionMismatch("The subspaces must have the same dimension."))
    a === b && return 0.0
    return norm(sin.(euclidean_principal_angles(a.basis, b.basis)))
end

"""
    get_blade_distance(a, b)

Euclidean norm of the difference `A − B` in the exterior algebra, including weights and orientations.
"""
function get_blade_distance(a::Subspace, b::Subspace)
    wa, wb = a.weight, b.weight
    grade(a) == grade(b) || return hypot(wa, wb)
    orientation = relative_orientation_sign(a, b)
    orientation == 0 && return hypot(wa, wb)
    angles = euclidean_principal_angles(a.basis, b.basis)
    # 1 − Π cos θ without cancellation
    defect = foldl((d, t) -> (u = 2.0 * sin(0.5 * t)^2; d * (1.0 - u) + u), angles; init = 0.0)
    orientation < 0 && (defect = 2.0 - defect)
    return sqrt(max(0.0, (wa - wb)^2 + 2.0 * wa * wb * defect))
end

"""
    get_volume_overlap(a, b)

`|det(Q_Aᵀ Q_B)|`, the product of the cosines of the principal angles (0 for different dimensions).
"""
get_volume_overlap(a::Subspace, b::Subspace) =
    grade(a) == grade(b) ? abs(value(determinant_data(a.basis' * b.basis, tolerances(a).zero))) : 0.0

"""
    get_frechet_variance(blade, blades)

Mean of the squared chordal distances from a blade to a list of blades.
"""
get_frechet_variance(a::Subspace, blades) =
    isempty(blades) ? 0.0 : sum(get_chordal_distance(a, b)^2 for b in blades) / length(blades)

# --------------------------------------------------------------------------------------- interpolation and mean

"""
    slerp(a, b, t)

Point on the shortest path from a to b, for t in [0, 1]. The frame of a blade follows the geodesic of the Grassmann manifold,
and the size of the weight changes geometrically.
"""
function slerp(a::Subspace, b::Subspace, t::Real)
    same_size(a, b) || throw(DimensionMismatch("The subspaces must have the same dimension."))
    z = tolerances(a).zero
    t <= z && return a
    t >= 1.0 - z && return b
    f = svd(a.basis' * b.basis)
    ua = a.basis * f.U
    w = b.basis * f.V - ua .* f.S'
    basis = similar(ua)
    for j in axes(ua, 2)
        s = norm(view(w, :, j))
        theta = atan(s, f.S[j])
        basis[:, j] = s > 0.0 ? cos(t * theta) * ua[:, j] + (sin(t * theta) / s) * w[:, j] : ua[:, j]
    end
    # Signs of the two ends in the principal frame; they differ if the orientations do not agree.
    sa = a.weight < 0.0 ? -determinant_sign(f.U, z) : determinant_sign(f.U, z)
    sb = b.weight < 0.0 ? -determinant_sign(f.V, z) : determinant_sign(f.V, z)
    size = max(z, abs(a.weight))^(1.0 - t) * max(z, abs(b.weight))^t
    return new_blade(a.space, basis, size * (t < 0.5 ? sa : sb))
end

"""
    get_karcher_mean(blades, max_iterations = 30)

Mean of subspaces of the same dimension: the point on the Grassmann manifold with the smallest sum of squared geodesic
distances. The weight is the mean of the sizes, with the sign of the majority of the orientations.
"""
function get_karcher_mean(blades, max_iterations::Integer = 30)
    isempty(blades) && throw(ArgumentError("The list of blades is empty."))
    first_blade = first(blades)
    all(b -> same_size(b, first_blade), blades) || throw(DimensionMismatch("The subspaces must have the same dimension."))
    (length(blades) == 1 || grade(first_blade) == 0) && return first_blade
    t = tolerances(first_blade)
    mean = first_blade.basis
    for _ in 1:max_iterations
        # Average of the logarithms at the current mean
        delta = zeros(size(mean))
        for b in blades
            f = svd(b.basis * robust_invert(mean' * b.basis, t.rank) - mean)
            delta += f.U * (atan.(f.S) .* f.Vt)
        end
        delta /= length(blades)
        norm(delta) < t.convergence && break
        f = svd(delta)
        mean = positive_qr(((mean * f.V) .* cos.(f.S)' + f.U .* sin.(f.S)') * f.Vt)[1]
    end
    votes = sum(isign(b.weight) * determinant_sign(mean' * b.basis, t.zero) for b in blades)
    w = sum(abs_weight, blades) / length(blades)
    return new_blade(first_blade.space, mean, votes < 0 ? -w : w)
end

# --------------------------------------------------------------------------------------------- least squares

"""
    solve_constrained_least_squares(blade, A, b)

The x in the subspace with the smallest `‖A x − b‖`.
"""
solve_constrained_least_squares(a::Subspace, matrix, b) =
    a.basis * minimum_norm_solution(as_matrix(matrix) * a.basis, as_vector(b))

"""
    solve_constrained_total_least_squares(blade, A, b)

As [`solve_constrained_least_squares`](@ref), for errors in both A and b (total least squares).
"""
function solve_constrained_total_least_squares(a::Subspace, matrix, b)
    k = grade(a)
    k == 0 && return zeros(space_dimensions(a))
    augmented = [as_matrix(matrix) * a.basis as_vector(b)]
    v = refine_smallest_singular_vector(augmented, svd(augmented; full = true).V[:, end])
    abs(v[end]) >= tolerances(a).zero || throw(GeometryError("The total least squares problem has no solution."))
    return a.basis * (-v[1:k] / v[end])
end

# ------------------------------------------------------------------------------------------------ alignment

need_euclidean(a::Subspace) = is_euclidean(a.space) ||
    throw(ArgumentError("This function uses Euclidean reflections, so it needs a Euclidean metric."))

"""
    align_with_basis(blade, k = grade(blade)) -> (aligned, similitude)

Map the first k frame vectors of a blade to coordinate axes (up to sign) by reflections. `aligned` is the image of the blade
under the similitude. Only for the Euclidean metric.
"""
function align_with_basis(a::Subspace, k::Integer = grade(a))
    need_euclidean(a)
    return align_by_reflections(a, basis_column_vectors(a.space, 1:min(k, grade(a))), true)
end

"""
    align_with_subspace(blade, target) -> (aligned, similitude)

Map the frame vectors of a blade to those of a target blade by reflections. Only for the Euclidean metric.
"""
function align_with_subspace(a::Subspace, target::Subspace)
    need_euclidean(a)
    m = min(grade(a), grade(target))
    return align_by_reflections(a, target.basis[:, 1:m], false)
end

function align_by_reflections(a::Subspace, targets::Mat, up_to_sign::Bool)
    n = space_dimensions(a)
    basis = copy(a.basis)
    normals = Vector{Float64}[]
    function reflect!(v)
        v = normalize(v)
        basis -= 2.0 * v * (v' * basis)
        pushfirst!(normals, v)
    end
    for j in axes(targets, 2)
        x, y = basis[:, j], targets[:, j]
        d, s = norm(x - y), norm(x + y)
        min(d, up_to_sign ? s : Inf) <= 8eps() * n && continue
        # The longer of the two differences is the more accurate normal. x + y maps x to -y.
        if d >= s
            reflect!(x - y)
        else
            reflect!(x + y)
            up_to_sign || reflect!(y)
        end
    end
    return new_blade(a.space, basis, a.weight), similitude(a.space, columns(normals, n))
end

"""
    align_to(blade, target)

Rotate a blade onto the subspace of `target` by the rotation of [`get_optimal_subspace_rotation_matrix`](@ref).
"""
align_to(a::Subspace, target::Subspace) = map_using(a, get_optimal_subspace_rotation_matrix(a, target))

get_optimal_subspace_rotation_matrix(a::Subspace, b::Subspace) =
    get_optimal_subspace_rotation_matrix(a.space, a.basis, b.basis)

"""
    get_optimal_basis_rotation_matrix(a, b, weights = nothing)

Rotation that fits the frame of a to the frame of b, vector by vector.
"""
get_optimal_basis_rotation_matrix(a::Subspace, b::Subspace, weights = nothing) =
    get_optimal_frame_rotation_matrix(a.space, a.basis, b.basis, weights)

get_metric_orthogonal_basis(a::Subspace) =
    is_euclidean(a.space) ? copy(a.basis) : a.basis * gram_spectrum(a)[2]
get_metric_orthogonal_basis_via_mgs(a::Subspace) = get_metric_orthogonal_basis_via_mgs(a.space, a.basis)
