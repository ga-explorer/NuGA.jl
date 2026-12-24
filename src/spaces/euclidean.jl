# The two spaces with M = I.

"""
    GrassmannSpace(n, tolerances = nothing)

ℝⁿ with M = I, for work that does not involve a metric: spans, unions, intersections, determinants. It has the same functions
as [`EuclideanQuadraticSpace`](@ref).
"""
struct GrassmannSpace <: AbstractQuadraticSpace
    canonical::CanonicalQuadraticSpace
    GrassmannSpace(n::Integer, tol = nothing) = new(euclidean(n, tol))
end

"""
    EuclideanQuadraticSpace(n, tolerances = nothing)

ℝⁿ with the Euclidean metric M = I.
"""
struct EuclideanQuadraticSpace <: QuadraticSpace
    canonical::CanonicalQuadraticSpace
    EuclideanQuadraticSpace(n::Integer, tol = nothing) = new(euclidean(n, tol))
end

"""Union of the two spaces with the identity metric, [`GrassmannSpace`](@ref) and [`EuclideanQuadraticSpace`](@ref)."""
const IdentityMetricSpace = Union{GrassmannSpace,EuclideanQuadraticSpace}

euclidean(::Type{EuclideanQuadraticSpace}, n::Integer, tol = nothing) = EuclideanQuadraticSpace(n, tol)

canonical_space(s::IdentityMetricSpace) = s.canonical
for f in (:map_to_canonical, :map_from_canonical, :map_covector_to_canonical, :map_covector_from_canonical)
    @eval $f(s::IdentityMetricSpace, x) = copy(check_rows(s, x))
end
is_euclidean(::IdentityMetricSpace) = true
metric_matrix(s::IdentityMetricSpace) = s.canonical.metric
metric_matrix_inverse(s::IdentityMetricSpace) = s.canonical.metric
apply_metric(::IdentityMetricSpace, x::AbstractVecOrMat) = copy(x)
inner_product(s::IdentityMetricSpace, u, v) = lane_dot(check_vector(s, u), check_vector(s, v))

"""
    base_grassmann_space(x)

The [`GrassmannSpace`](@ref) of the same dimension and tolerances.
"""
base_grassmann_space(s::Space) = GrassmannSpace(dimensions(s), tolerances(s))
base_grassmann_space(s::GrassmannSpace) = s

Base.show(io::IO, s::IdentityMetricSpace) = print(io, nameof(typeof(s)), "(", dimensions(s), ")")

# The coordinate maps are identities, so the maps of matrices only copy.
for f in (:operator, :bivector, :bilinear_form), direction in (:to, :from)
    @eval $(Symbol(:map_, f, :_, direction, :_canonical))(s::IdentityMetricSpace, a) = copy(check_square(s, a))
end
