# Sylvester spaces: any symmetric metric matrix.

"""
    SylvesterQuadraticSpace(M, tolerances = nothing)
    SylvesterQuadraticSpace(canonical, s, Q, tolerances = nothing)

Space with any symmetric metric matrix, stored as `M = Q diag(s η) Qᵀ` with an orthogonal matrix Q, positive scales s and
the signature η of a [`CanonicalQuadraticSpace`](@ref). The map to canonical coordinates is `x ↦ diag(√s) Qᵀ x`.

The first form computes this from the eigenvalues of M. Eigenvalues up to `tolerances.zero` times the largest one count as
zero.
"""
struct SylvesterQuadraticSpace <: QuadraticSpace
    canonical::CanonicalQuadraticSpace
    scaling::Vector{Float64}
    frame::Matrix{Float64}
    metric::Matrix{Float64}
    inverse::Matrix{Float64}
    entry_scale::Float64
    is_diagonal::Bool

    function SylvesterQuadraticSpace(base::CanonicalQuadraticSpace, scaling, frame, tolerances = base.tolerances)
        n = dimensions(base)
        s, q = copy(as_vector(scaling, n)), copy(as_matrix(frame, n, n))
        canonical = CanonicalQuadraticSpace(base.eta, tolerances)
        zero = canonical.tolerances.zero
        all(isfinite, q) && is_near_orthogonal(q, zero) || throw(ArgumentError("The frame must be an orthogonal matrix."))
        all(x -> isfinite(x) && x > 0.0, s) || throw(ArgumentError("The scales must be finite and positive."))
        metric = symmetric_congruence_lane(q, s .* base.eta)
        inverse = symmetric_congruence_lane(q, base.eta ./ s)
        diagonal = max_abs(metric - Diagonal(metric)) <= zero * max_abs(metric)
        return new(canonical, s, q, metric, inverse, max_abs(metric), diagonal)
    end
end

function SylvesterQuadraticSpace(matrix::AbstractMatrix{<:Real}, tolerances = nothing)
    m = as_matrix(matrix)
    n = size(m, 1)
    size(m, 2) == n && all(isfinite, m) || throw(ArgumentError("The metric must be a finite square matrix."))
    max_abs(m - m') <= 1e-10 * max_abs(m) || throw(ArgumentError("The metric matrix must be symmetric."))
    t = make_tolerances(n, tolerances)
    values, frame = eigh(0.5 * (m + m'))
    values[abs.(values) .<= t.zero * max_abs(values)] .= 0.0
    # The largest entry of each column is positive, so that the frame does not depend on the LAPACK library.
    for q in eachcol(frame)
        q[argmax(abs.(q))] < 0.0 && (q .*= -1.0)
    end
    return SylvesterQuadraticSpace(CanonicalQuadraticSpace(sign.(values), t), [v == 0.0 ? 1.0 : abs(v) for v in values], frame, t)
end

"""
    diagonal_space(d, tolerances = nothing)

[`SylvesterQuadraticSpace`](@ref) with the metric matrix `diag(d)` for any finite entries.
"""
function diagonal_space(d, tolerances = nothing)
    v = as_vector(d)
    all(isfinite, v) || throw(ArgumentError("The entries of the metric must be finite."))
    return SylvesterQuadraticSpace(CanonicalQuadraticSpace(sign.(v), tolerances), [x == 0.0 ? 1.0 : abs(x) for x in v],
                                   eye(length(v)))
end

euclidean(::Type{SylvesterQuadraticSpace}, n::Integer, tol = nothing) = to_sylvester_space(euclidean(n, tol))
anti_euclidean(::Type{SylvesterQuadraticSpace}, n::Integer, tol = nothing) = to_sylvester_space(anti_euclidean(n, tol))
from_signature(::Type{SylvesterQuadraticSpace}, p::Integer, q::Integer, r::Integer = 0; tolerances = nothing) =
    to_sylvester_space(from_signature(p, q, r; tolerances))

canonical_space(s::SylvesterQuadraticSpace) = s.canonical
map_to_canonical(s::SylvesterQuadraticSpace, x) = sqrt.(s.scaling) .* (s.frame' * check_rows(s, x))
map_from_canonical(s::SylvesterQuadraticSpace, x) = s.frame * (check_rows(s, x) ./ sqrt.(s.scaling))
map_covector_to_canonical(s::SylvesterQuadraticSpace, x) = (s.frame' * check_rows(s, x)) ./ sqrt.(s.scaling)
map_covector_from_canonical(s::SylvesterQuadraticSpace, x) = s.frame * (sqrt.(s.scaling) .* check_rows(s, x))
metric_matrix(s::SylvesterQuadraticSpace) = s.metric
metric_matrix_inverse(s::SylvesterQuadraticSpace) = s.inverse
metric_entry_scale(s::SylvesterQuadraticSpace) = s.entry_scale
metric_matrix_determinant(s::SylvesterQuadraticSpace) =
    metric_matrix_determinant(s.canonical) * from_product(s.scaling)
apply_metric(s::SylvesterQuadraticSpace, x::AbstractVecOrMat) = symmetric_multiply(s.metric, x)

"""Orthogonal matrix Q of `M = Q diag(s η) Qᵀ`. Do not modify the result."""
orthogonal_frame(s::SylvesterQuadraticSpace) = s.frame
"""Scales s of `M = Q diag(s η) Qᵀ`. Do not modify the result."""
squared_scaling_vector(s::SylvesterQuadraticSpace) = s.scaling
"""True if all scales of the space are 1."""
is_unit_scaling(s::SylvesterQuadraticSpace) = all(x -> abs(x - 1.0) <= tolerances(s).zero, s.scaling)

function has_metric_diagonal(s::SylvesterQuadraticSpace, d)
    return s.is_diagonal && all(abs(s.metric[i, i] - d[i]) <= tolerances(s).zero * dimensions(s) for i in eachindex(d))
end
is_euclidean(s::SylvesterQuadraticSpace) = is_positive_definite(s) && is_unit_scaling(s)
is_minkowski(s::SylvesterQuadraticSpace) = has_metric_diagonal(s, [ones(dimensions(s) - 1); -1.0])
is_galilean(s::SylvesterQuadraticSpace) = has_metric_diagonal(s, [ones(dimensions(s) - 1); 0.0])
is_diagonal(s::SylvesterQuadraticSpace) = s.is_diagonal
is_canonical(s::SylvesterQuadraticSpace) = has_metric_diagonal(s, clamp.(round.(diag(s.metric)), -1.0, 1.0))

to_sylvester_space(s::SylvesterQuadraticSpace) = s
to_sylvester_space(s::SylvesterQuadraticSpace, q) =
    SylvesterQuadraticSpace(s.canonical, s.scaling, as_matrix(q) * s.frame)

"""
    get_metric_orthogonal_basis(space, B)
    get_metric_orthogonal_basis(blade)

Basis of the same span whose Gram matrix `Bᵀ M B` is diagonal, from the eigenvectors of that matrix.
"""
function get_metric_orthogonal_basis(s::Space, basis)
    b = check_columns(s, basis)
    return b * eigh(get_metric_gram_matrix(s, b))[2]
end

"""
    get_metric_orthogonal_basis_via_mgs(space, B)

As [`get_metric_orthogonal_basis`](@ref), by the Gram–Schmidt process, which keeps the flag of the leading columns. Raises
[`GeometryError`](@ref) if it meets a null vector.
"""
function get_metric_orthogonal_basis_via_mgs(s::Space, basis)
    c = canonical_space(s)
    u = map_to_canonical(s, check_columns(s, basis))
    for pass in 1:2, i in axes(u, 2)
        ui = u[:, i]
        q = inner_product(c, ui, ui)
        if abs(q) < tolerances(s).zero
            pass == 1 && throw(GeometryError("Gram–Schmidt met a null vector."))
            continue
        end
        for j in i+1:size(u, 2)
            u[:, j] -= ui * (inner_product(c, ui, u[:, j]) / q)
        end
    end
    return map_from_canonical(s, u)
end

Base.show(io::IO, s::SylvesterQuadraticSpace) =
    print(io, "SylvesterQuadraticSpace(n = ", dimensions(s), ", signature = ", signature(s), ")")
