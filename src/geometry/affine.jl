# Affine subspaces of ℝⁿ: the C# class AffineSubspace.

"""
    AffineSubspace(origin, directions)

The affine subspace `{origin + v : v in directions}`, for example a line or a plane. `directions` is a [`Subspace`](@ref) of a
Euclidean space; it holds an orthonormal basis of the directions and a weight.
"""
struct AffineSubspace{S<:Space}
    origin::Vector{Float64}
    linear::Subspace{S}
    function AffineSubspace(origin, directions::Subspace{S}) where {S<:Space}
        return new{S}(copy(as_vector(origin, space_dimensions(directions))), directions)
    end
end

"""
    affine_subspace_from_points(space, points, k)

The k-dimensional affine subspace with the smallest sum of squared distances to the points (principal component analysis). Its
origin is the centroid.
"""
function affine_subspace_from_points(s::Space, points, k::Integer)
    isempty(points) && throw(ArgumentError("The list of points is empty."))
    x = check_columns(s, points)
    centroid = vec(sum(x; dims = 2)) / size(x, 2)
    return AffineSubspace(centroid, subspace_from_points(s, x .- centroid, k))
end

"""The point that the subspace is stored with."""
origin(a::AffineSubspace) = a.origin

"""The Euclidean blade of the directions."""
linear_subspace_base(a::AffineSubspace) = a.linear

base_space(a::AffineSubspace) = base_space(a.linear)
tolerances(a::AffineSubspace) = tolerances(a.linear)

"""The dimension n of the space ℝⁿ around the subspace."""
ambient_dimension(a::AffineSubspace) = length(a.origin)

subspace_dimensions(a::AffineSubspace) = subspace_dimensions(a.linear)
Base.show(io::IO, a::AffineSubspace) = print(io, "AffineSubspace(origin = ", a.origin, ", dimension = ", subspace_dimensions(a), ")")

"""
    to_local_coordinates(affine_subspace, point)

Coordinates of the projection of the point in the basis of the directions, measured from the origin of the subspace.
"""
to_local_coordinates(a::AffineSubspace, x) = to_local_coordinates(a.linear, as_vector(x, ambient_dimension(a)) - a.origin)

"""The point with the given coordinates in the basis of the directions. Alias: `to_world_coordinates`."""
to_global_coordinates(a::AffineSubspace, y) = a.origin + to_world_coordinates(a.linear, y)
to_world_coordinates(a::AffineSubspace, y) = to_global_coordinates(a, y)

"""
    project(affine_subspace, point)

The nearest point of the subspace.
"""
project(a::AffineSubspace, x) = a.origin + project_vector(a.linear, as_vector(x, ambient_dimension(a)) - a.origin)

"""
    project_clamped(affine_subspace, point, lower, upper)

The nearest point of the box `lower ≤ y ≤ upper` in local coordinates, for example the nearest point of a line segment.
"""
project_clamped(a::AffineSubspace, x, lower, upper) = to_global_coordinates(a, clamp.(to_local_coordinates(a, x), lower, upper))

"""
    distance(affine_subspace, point)
    distance(affine_subspace, other)

The Euclidean distance to a point, or the smallest distance between two affine subspaces.
"""
distance(a::AffineSubspace, x) = norm(as_vector(x, ambient_dimension(a)) - project(a, x))
distance(a::AffineSubspace, b::AffineSubspace) = norm(reject_vector(union(a.linear, b.linear), b.origin - a.origin))

"""
    point in affine_subspace

True if the distance to the point is below the geometric tolerance.
"""
Base.in(x::AbstractVector{<:Real}, a::AffineSubspace) = distance(a, x) < tolerances(a).geometric

"""
    intersect(a, b)

The common affine subspace, or `nothing` if there is no common point.
"""
function Base.intersect(a::AffineSubspace, b::AffineSubspace)
    # A common point x = o_a + A y = o_b + B z solves [A −B][y; z] = o_b − o_a in the sense of least squares.
    tolerance = tolerances(a).geometric
    system = [basis_matrix(a.linear) -basis_matrix(b.linear)]
    solution = size(system, 2) == 0 ? Float64[] : pinv(system; rtol = tolerance) * (b.origin - a.origin)
    x = to_global_coordinates(a, solution[1:subspace_dimensions(a)])
    distance(b, x) > tolerance && return nothing
    return AffineSubspace(x, intersect(a.linear, b.linear))
end

"""
    join(a, b)

The smallest affine subspace that contains both. It keeps the origin of `a`.
"""
Base.join(a::AffineSubspace, b::AffineSubspace) =
    AffineSubspace(a.origin, subspace(base_space(a), [basis_matrix(a.linear) basis_matrix(b.linear) b.origin - a.origin]))

"""
    translate(affine_subspace, t)

The subspace moved by the vector t.
"""
translate(a::AffineSubspace, t) = AffineSubspace(a.origin + as_vector(t, ambient_dimension(a)), a.linear)

"""
    transform(affine_subspace, rotation_matrix, t)

The image under `x -> R x + t`.
"""
transform(a::AffineSubspace, r::AbstractMatrix{<:Real}, t) =
    AffineSubspace(r * a.origin + as_vector(t, ambient_dimension(a)), map_using(a.linear, r))

"""
    hodge_dual(affine_subspace)

The normal space through the same origin.
"""
function hodge_dual(a::AffineSubspace)
    subspace_dimensions(a) < ambient_dimension(a) || throw(GeometryError("The normal space of the whole space is empty."))
    return AffineSubspace(a.origin, ga_dual(a.linear))
end

"""True if all principal angles between the directions are below the tolerance in radians."""
is_parallel_to(a::AffineSubspace, b::AffineSubspace, angle_tolerance::Real = 1e-5) = get_max_principal_angle(a.linear, b.linear) < angle_tolerance

"""
    is_orthogonal_to(a::AffineSubspace, b::AffineSubspace, angle_tolerance = 1e-5)

True if the smallest principal angle between the directions is π/2 up to the tolerance in radians.
"""
is_orthogonal_to(a::AffineSubspace, b::AffineSubspace, angle_tolerance::Real = 1e-5) =
    abs(get_min_principal_angle(a.linear, b.linear) - π / 2) < angle_tolerance
