# Conversion of vectors, matrices and geometric objects between spaces that are related by a linear map.

"""
    SpaceConverter(source, target, A)

Linear change of coordinates `y = A x` between two spaces. [`to_target`](@ref) and [`to_source`](@ref) convert vectors, matrices
of column vectors, blades, bivectors and similitudes. The field `is_isometry` tells whether A preserves the metric; if not, only
vectors and blades have a meaningful image.

See also [`symmetric_to_inertia`](@ref), [`symmetric_to_diagonal`](@ref), [`symmetric_to_euclidean`](@ref) and
[`witt_to_canonical`](@ref). `BilinearSpaceConverter` is an alias.
"""
struct SpaceConverter{A<:Space,B<:Space}
    source::A
    target::B
    forward::Matrix{Float64}
    reverse::Matrix{Float64}
    is_isometry::Bool
end

function SpaceConverter(source::Space, target::Space, forward)
    a = as_matrix(forward, dimensions(target), dimensions(source))
    size(a, 1) == size(a, 2) || throw(DimensionMismatch("The spaces must have the same dimension."))
    s = svdvals(a)
    s[end] > tolerances(source).rank * max(1.0, s[1]) || throw(ArgumentError("The map must be invertible."))
    return SpaceConverter(source, target, a, inv(a))
end

function SpaceConverter(source::A, target::B, forward::Matrix{Float64}, reverse::Matrix{Float64}) where {A<:Space,B<:Space}
    d = forward' * apply_metric(target, forward) - metric_matrix(source)
    ok = norm(d) <= tolerances(source).geometric * max(1.0, norm(metric_matrix(source)))
    return SpaceConverter{A,B}(source, target, forward, reverse, ok)
end
"""Alias of [`SpaceConverter`](@ref)."""
const BilinearSpaceConverter = SpaceConverter

dimensions(c::SpaceConverter) = dimensions(c.source)
Base.show(io::IO, c::SpaceConverter) = print(io, "SpaceConverter(", c.source, " → ", c.target, ")")

"""
    to_target(converter, x)

Image of x in the target space. Blades of an isometry converter keep their weight in the metric.
"""
to_target(c::SpaceConverter, x) = convert_object(c.source, c.target, c.forward, c.reverse, c.is_isometry, x)

"""
    to_source(converter, y)

Inverse of [`to_target`](@ref).
"""
to_source(c::SpaceConverter, y) = convert_object(c.target, c.source, c.reverse, c.forward, c.is_isometry, y)

belongs_to(s::Space, x) = is_same_metric(s, base_space(x)) ||
    throw(ArgumentError("The object does not belong to the space of the converter."))
need_isometry(ok::Bool) = ok || throw(ArgumentError("The converter does not preserve the metric."))

convert_object(from, to, a, inverse, ok, x::AbstractVecOrMat{<:Real}) = a * check_rows(from, x)
convert_object(from, to, a, inverse, ok, x::Subspace) = (belongs_to(from, x); blade_from_image(to, a * x.basis, x.weight, 0.0))
convert_object(from, to, a, inverse, ok, x::Bivector) =
    (belongs_to(from, x); need_isometry(ok); new_bivector(to, skew_part(a * x.coefficients * a')))
convert_object(from, to, a, inverse, ok, x::Similitude) =
    (belongs_to(from, x); need_isometry(ok); similitude(to, a * x.normals, x.scale))

"""Matrix `A F A⁻¹` in the target space of a linear map F of the source space."""
map_transformation_to_target(c::SpaceConverter, f) = c.forward * check_square(c.source, f) * c.reverse
"""Inverse of [`map_transformation_to_target`](@ref)."""
map_transformation_to_source(c::SpaceConverter, f) = c.reverse * check_square(c.target, f) * c.forward

"""
    symmetric_to_inertia(space) -> SpaceConverter

Converter from a space to its [`canonical_space`](@ref) with the metric `diag(±1, 0)`.
"""
symmetric_to_inertia(s::Space) = SpaceConverter(s, canonical_space(s), map_to_canonical(s, eye(dimensions(s))),
                                                map_from_canonical(s, eye(dimensions(s))))

"""
    symmetric_to_diagonal(space) -> SpaceConverter

As [`symmetric_to_inertia`](@ref) by an orthogonal matrix. The eigenvalues of the metric must be 1, -1 or 0.
"""
function symmetric_to_diagonal(s::Space)
    all(x -> min(abs(x), abs(abs(x) - 1.0)) <= tolerances(s).equivalence, eigvalsh(metric_matrix(s))) ||
        throw(ArgumentError("The eigenvalues of the metric must be 1, -1 or 0. Use symmetric_to_inertia."))
    return symmetric_to_inertia(s)
end

"""
    symmetric_to_euclidean(space) -> SpaceConverter

Converter from a space with a positive definite metric to the [`EuclideanQuadraticSpace`](@ref).
"""
function symmetric_to_euclidean(s::Space)
    is_positive_definite(s) || throw(ArgumentError("The metric must be positive definite."))
    c = symmetric_to_inertia(s)
    return SpaceConverter(s, EuclideanQuadraticSpace(dimensions(s), tolerances(s)), c.forward, c.reverse)
end

"""
    witt_to_canonical(p, q, tolerances = nothing) -> SpaceConverter

Converter from the [`WittQuadraticSpace`](@ref) of signature (p, q) to its canonical space. Alias: `WittMetricConverter`.
"""
witt_to_canonical(p::Integer, q::Integer, tolerances = nothing) = symmetric_to_inertia(WittQuadraticSpace(p, q, tolerances))
const WittMetricConverter = witt_to_canonical
