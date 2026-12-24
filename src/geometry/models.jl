# What the projective and the conformal models have in common.
#
# In both models a hyperplane {x : n·x = d} of ℝⁿ is a vector, and a rigid motion is a product of reflections in hyperplanes. So
# the rigid motions are written once, as lists of hyperplanes (`planes_similitude`), and each model only says how it writes a
# hyperplane as a vector (`plane_columns`). A similitude applies its last reflection first.

"""
    GeometricModel

Supertype of the models of ℝⁿ in a larger quadratic space: [`PGaGeometricSpace`](@ref), [`CanonicalCGaGeometricSpace`](@ref) and
[`WittCGaGeometricSpace`](@ref).
"""
abstract type GeometricModel end

"""The Euclidean space ℝⁿ that the model describes. The attitudes and normals of blades are blades of this space."""
euclidean_space_base(g::GeometricModel) = g.euclidean

base_space(g::GeometricModel) = g.space
tolerances(g::GeometricModel) = tolerances(g.space)
dimensions(g::GeometricModel) = dimensions(g.euclidean)
Base.show(io::IO, g::GeometricModel) = print(io, model_name(g), "(", dimensions(g), ")")

# A Euclidean vector of the right size with finite entries
function euclidean_vector(g::GeometricModel, v)
    x = as_vector(v, dimensions(g))
    all(isfinite, x) || throw(ArgumentError("Vectors must be finite."))
    return x
end

need_dimension(g::GeometricModel, n::Integer) =
    dimensions(g) == n || throw(DimensionMismatch("This function needs a model of ℝ^$n, not of ℝ^$(dimensions(g))."))
need_finite(x::Real, what) = isfinite(x) ? Float64(x) : throw(ArgumentError("The $what must be finite."))

function unit_vector(g::GeometricModel, v, what)
    x = euclidean_vector(g, v)
    size = norm(x)
    size > tolerances(g).zero || throw(ArgumentError("The $what cannot be zero."))
    return x / size
end

"""
    euclidean_subspace(model, blade; set_unit_weight = false)

The blade of ℝⁿ as a blade of the space of the model.
"""
function euclidean_subspace(g::GeometricModel, a::Subspace; set_unit_weight::Bool = false)
    space_dimensions(a) == dimensions(g) || throw(DimensionMismatch("The blade is not in the Euclidean space of the model."))
    w = set_unit_weight ? 1.0 : weight(a)
    grade(a) == 0 && return scalar(g.space, w)
    return subspace(g.space, plane_columns(g, basis_matrix(a), zeros(grade(a))), w; assume_orthonormal = true)
end

# ------------------------------------------------------------------------------------------- products of hyperplane reflections

# The reflections in the hyperplanes nᵢ·x = dᵢ, given as pairs (n, d). The last one is applied first.
planes_similitude(g::GeometricModel, planes) = isempty(planes) ? identity_similitude(g.space) :
    similitude(g.space, plane_columns(g, reduce(hcat, first.(planes)), Float64[last(p) for p in planes]))

# Rotation by θ from the unit vector u towards the unit vector v ⟂ u, about the flat through `pivot`: the plane u, then the plane
# turned by θ/2. The cosine and sine of θ/2 are arguments, so that a half-turn is exact.
rotation_planes(u, v, (sine, cosine), pivot) = (m = cosine * u + sine * v; [(m, dot(m, pivot)), (u, dot(u, pivot))])

# Translation by the distance d along the unit vector u
translation_planes(u, d) = [(u, 0.0), (u, -d / 2)]

is_small(g::GeometricModel, x) = abs(x) < tolerances(g).geometric

function plane_rotation(g::GeometricModel, u, v, θ, pivot = zeros(dimensions(g)))
    need_finite(θ, "angle")
    return planes_similitude(g, is_small(g, θ) ? [] : rotation_planes(u, v, sincos(θ / 2), pivot))
end

# A unit vector along the axis and two unit vectors u, v so that (u, v, axis) is a right-handed frame
function axis_frame(g::GeometricModel, axis)
    need_dimension(g, 3)
    d = unit_vector(g, axis, "direction of the axis")
    # Leave out the smallest of the three entries: the other two give the longest vector orthogonal to d.
    u = abs(d[1]) < abs(d[2]) ? (abs(d[1]) < abs(d[3]) ? [0.0, -d[3], d[2]] : [-d[2], d[1], 0.0]) :
        (abs(d[2]) < abs(d[3]) ? [d[3], 0.0, -d[1]] : [-d[2], d[1], 0.0])
    normalize!(u)
    return d, u, cross(d, u)
end

"""
    translation(model, t)

The translation `x -> x + t`.
"""
function translation(g::GeometricModel, t)
    v = euclidean_vector(g, t)
    d = norm(v)
    return planes_similitude(g, is_small(g, d) ? [] : translation_planes(v / d, d))
end

"""The translation that takes one point to another."""
translation_from_points(g::GeometricModel, from, to) = translation(g, euclidean_vector(g, to) - euclidean_vector(g, from))

"""
    euclidean_rotation(model, matrix)

The rotation (or rotation with reflection) `x -> R x` about the origin for an orthogonal matrix.
"""
function euclidean_rotation(g::GeometricModel, r::AbstractMatrix{<:Real})
    size(r) == (dimensions(g), dimensions(g)) || throw(DimensionMismatch("The rotation matrix must have the size of the Euclidean space."))
    return similitude_from_isometry_matrix(g.space, embed_matrix(g, Matrix{Float64}(r)))
end

"""
    euclidean_rotation_from_plane_angle(model, plane, θ)
    euclidean_rotation_from_plane_angle(model, u, v, θ)

Rotation about the origin by θ radians in the plane of a Euclidean blade of grade 2, in the sense of its orientation, or in the
plane of two vectors, from u towards v.
"""
function euclidean_rotation_from_plane_angle(g::GeometricModel, plane::Subspace, θ::Real)
    grade(plane) == 2 || throw(ArgumentError("The plane of rotation must be a blade of grade 2."))
    space_dimensions(plane) == dimensions(g) || throw(DimensionMismatch("The plane is not in the Euclidean space of the model."))
    return plane_rotation(g, plane[1], plane[2], sign(weight(plane)) * θ)
end
function euclidean_rotation_from_plane_angle(g::GeometricModel, u, v, θ::Real)
    a, b = euclidean_vector(g, u), euclidean_vector(g, v)
    is_small(g, θ) && return identity_similitude(g.space)
    a = unit_vector(g, a, "first vector")
    w = b - dot(a, b) * a
    norm(w) > tolerances(g).geometric * max(1.0, norm(b)) || throw(ArgumentError("The vectors must span a plane."))
    return plane_rotation(g, a, normalize(w), θ)
end

"""Counterclockwise rotation of the plane ℝ² about the origin by θ radians."""
euclidean_rotation_2d(g::GeometricModel, θ::Real) = euclidean_rotation_around_point_2d(g, zeros(2), θ)

"""Counterclockwise rotation of the plane ℝ² about a point by θ radians."""
function euclidean_rotation_around_point_2d(g::GeometricModel, center, θ::Real)
    need_dimension(g, 2)
    return plane_rotation(g, [1.0, 0.0], [0.0, 1.0], θ, euclidean_vector(g, center))
end

"""Rotation of ℝ³ about an axis through the origin by θ radians, in the right-hand sense. Alias: `euclidean_rotation_from_axis_angle_3d`."""
euclidean_rotation_3d(g::GeometricModel, axis, θ::Real) = euclidean_rotation_around_axis_3d(g, zeros(3), axis, θ)

"""Alias of [`euclidean_rotation_3d`](@ref)."""
const euclidean_rotation_from_axis_angle_3d = euclidean_rotation_3d

"""Rotation of ℝ³ by θ radians about the axis through a point, in the right-hand sense."""
function euclidean_rotation_around_axis_3d(g::GeometricModel, point, axis, θ::Real)
    need_dimension(g, 3)
    is_small(g, θ) && return identity_similitude(g.space)
    _, u, v = axis_frame(g, axis)
    return plane_rotation(g, u, v, θ, euclidean_vector(g, point))
end

"""
    euclidean_rotation_from_quaternion_3d(model, q)

The rotation of a quaternion. A [`Quaternion`](@ref NuGA.LinAlg.Quaternion) gives the rotation `x -> q(x)`. Four numbers
`(w, x, y, z)` are read in the common convention with the vector part `+sin(θ/2) axis`.
"""
euclidean_rotation_from_quaternion_3d(g::GeometricModel, q::Quaternion) = euclidean_rotation_from_quaternion_3d(g, Vector(conj(q)))
function euclidean_rotation_from_quaternion_3d(g::GeometricModel, q)
    need_dimension(g, 3)
    w, x, y, z = as_vector(q, 4)
    all(isfinite, (w, x, y, z)) || throw(ArgumentError("The components of the quaternion must be finite."))
    s = hypot(x, y, z)
    hypot(w, s) > tolerances(g).zero || throw(ArgumentError("The quaternion cannot be zero."))
    s == 0 && return identity_similitude(g.space)
    return euclidean_rotation_3d(g, [x, y, z] / s, 2atan(s, w))
end

"""
    screw_motion_3d(model, point, axis, θ, distance)

Rotation of ℝ³ by θ radians about the axis through a point, together with a translation along the axis.
"""
function screw_motion_3d(g::GeometricModel, point, axis, θ::Real, distance::Real)
    need_dimension(g, 3)
    p = euclidean_vector(g, point)
    turns, moves = !is_small(g, θ), !is_small(g, distance)
    turns || moves || return identity_similitude(g.space)
    d, u, v = axis_frame(g, axis)
    planes = turns ? rotation_planes(u, v, sincos(need_finite(θ, "angle") / 2), p) : []
    return planes_similitude(g, moves ? [planes; translation_planes(d, need_finite(distance, "distance"))] : planes)
end

"""
    motor_from_dual_quaternion_3d(model, q)

The rigid motion of a [`DualQuaternion`](@ref NuGA.LinAlg.DualQuaternion).
"""
function motor_from_dual_quaternion_3d(g::GeometricModel, q::DualQuaternion)
    need_dimension(g, 3)
    return compose(translation(g, translation_vector(q)), euclidean_rotation_from_quaternion_3d(g, rotation_part(q)))
end

"""
    hyper_plane_reflection(model, normal, δ)

Reflection in the hyperplane with this normal. In CGA it is `{x : n·x = δ}`. In PGA it is the vector `n + δ e₀`, which is
`{x : n·x = −δ}`; this is the sign of the C# library.
"""
hyper_plane_reflection(g::GeometricModel, normal, δ::Real) =
    planes_similitude(g, [(unit_vector(g, normal, "normal"), plane_sign(g) * need_finite(δ, "distance") / norm(euclidean_vector(g, normal)))])

"""Reflection in the hyperplane through the origin with this normal."""
origin_hyper_plane_reflection(g::GeometricModel, normal) = hyper_plane_reflection(g, normal, 0.0)

"""The reflection `x -> 2p − x` in a point."""
function point_reflection(g::GeometricModel, point)
    p = euclidean_vector(g, point)
    return planes_similitude(g, [(e, dot(e, p)) for e in eachcol(eye(dimensions(g)))])
end

"""The half-turn of ℝ³ about the line through a point."""
function line_reflection_3d(g::GeometricModel, point, direction)
    _, u, v = axis_frame(g, direction)
    return planes_similitude(g, rotation_planes(u, v, (1.0, 0.0), euclidean_vector(g, point)))
end

"""
    glide_reflection(model, normal, δ, t)

Reflection in a hyperplane (see [`hyper_plane_reflection`](@ref)) together with a translation along it.
"""
function glide_reflection(g::GeometricModel, normal, δ::Real, t)
    n, v = euclidean_vector(g, normal), euclidean_vector(g, t)
    d = norm(v)
    d <= tolerances(g).geometric && return hyper_plane_reflection(g, n, δ)
    u = unit_vector(g, n, "normal")
    abs(dot(u, v)) <= tolerances(g).geometric * d ||
        throw(ArgumentError("The translation of a glide reflection must be orthogonal to the normal of the plane."))
    return planes_similitude(g, [(u, plane_sign(g) * δ / norm(n)); translation_planes(v / d, d)])
end

"""
    motor_to_align_planes(model, normal_a, δ_a, normal_b, δ_b)

A rigid motion that takes the oriented hyperplane A to the oriented hyperplane B: the reflection in A and then in the bisector.
For opposite normals it is a half-turn in the plane halfway between them. The signs of δ are those of
[`hyper_plane_reflection`](@ref).
"""
function motor_to_align_planes(g::GeometricModel, normal_a, δa::Real, normal_b, δb::Real)
    a, b = unit_vector(g, normal_a, "normal"), unit_vector(g, normal_b, "normal")
    da = plane_sign(g) * δa / norm(euclidean_vector(g, normal_a))
    db = plane_sign(g) * δb / norm(euclidean_vector(g, normal_b))
    bisector = a + b
    size = norm(bisector)
    size > tolerances(g).geometric && return planes_similitude(g, [(bisector / size, (da + db) / size), (a, da)])
    middle = (a, (da - db) / 2)
    dimensions(g) == 1 && return planes_similitude(g, [middle, (a, da)])
    # Any plane orthogonal to the middle plane completes the half-turn. Start from an axis that is not close to the normal.
    axis = zeros(dimensions(g))
    axis[mod1(argmax(abs.(a)) + 1, dimensions(g))] = 1.0
    return planes_similitude(g, [middle, (normalize(axis - dot(axis, a) * a), 0.0)])
end
