# Conformal maps as similitudes of the Minkowski space. The rigid motions are in models.jl.

# Reflections in the vectors v + w e_o + s e_∞, given as tuples (v, w, s). The last one is applied first.
versor(g::CGaGeometricSpace, columns) = isempty(columns) ? identity_similitude(g.space) :
    similitude(g.space, reduce(hcat, [null_vector(g, v, w, s) for (v, w, s) in columns]))

sphere_column(c, squared_radius::Real) = (c, 1.0, (dot(c, c) - squared_radius) / 2)

# Dilation about c by the factor s: the inversions in two concentric spheres of squared radius ρ² and s ρ² with ρ² = 1 + |c|². Every ρ gives the same
# versor. A small sphere far from the origin is nearly a null vector and loses digits, and this ρ keeps the Euclidean size of the normals close to
# their metric size.
dilation_columns(c, s::Real) = (square = 1 + dot(c, c); [sphere_column(c, s * square), sphere_column(c, square)])

# x -> −x as two reflections in the plane of e_o and e_∞: the versor o ∧ ∞
origin_reflection_columns(g::CGaGeometricSpace) = (z = zeros(dimensions(g)); [(z, -1.0, 0.5), (z, 1.0, 0.5)])

check_scale(s::Real) = s > 0 && isfinite(s) ? Float64(s) : throw(ArgumentError("The scale must be positive and finite."))

"""
    transversion(cga, v)

The special conformal transformation `1 − v e_o`: an inversion in the unit sphere, a translation, and the inversion again.
"""
function transversion(g::CGaGeometricSpace, v)
    x = euclidean_vector(g, v)
    d = norm(x)
    is_small(g, d) && return identity_similitude(g.space)
    return versor(g, [(x / d, 0.0, 0.0), (x / d, -d, 0.0)])
end

"""
    scaling(cga, s)
    scaling(cga, center, s)
    dilation(cga, s, center)

The map `x -> c + s (x − c)` for a scale s > 0. The centre is the origin by default.
"""
function scaling(g::CGaGeometricSpace, center, s::Real)
    c, factor = euclidean_vector(g, center), check_scale(s)
    return versor(g, is_small(g, factor - 1) ? [] : dilation_columns(c, factor))
end
scaling(g::CGaGeometricSpace, s::Real) = scaling(g, zeros(dimensions(g)), s)
@doc (@doc scaling)
dilation(g::CGaGeometricSpace, s::Real, center) = scaling(g, center, s)

"""
    euclidean_similitude(cga, f)

The conformal form of a [`Similitude`](@ref) of ℝⁿ. A negative scale adds the reflection `x -> −x` in the origin.
"""
function euclidean_similitude(g::CGaGeometricSpace, f::Similitude)
    space_dimensions(f) == dimensions(g) || throw(DimensionMismatch("The similitude is not one of the Euclidean space of the model."))
    s = scaling_factor(f)
    s == 0 && throw(ArgumentError("A similitude with scale zero has no conformal form."))
    columns = Any[(copy(n), 0.0, 0.0) for n in eachcol(reflection_vectors_matrix(f))]
    is_small(g, abs(s) - 1) || append!(columns, dilation_columns(zeros(dimensions(g)), abs(s)))
    s < 0 && append!(columns, origin_reflection_columns(g))
    return versor(g, columns)
end

"""The map `x -> −x` as the versor `e_o ∧ e_∞`."""
origin_reflection(g::CGaGeometricSpace) = versor(g, origin_reflection_columns(g))

"""
    spherical_inversion(cga, center, squared_radius)

The inversion in a sphere.
"""
spherical_inversion(g::CGaGeometricSpace, center, squared_radius::Real) =
    versor(g, [sphere_column(euclidean_vector(g, center), need_finite(squared_radius, "squared radius"))])

"""
    circle_reflection(cga, center, squared_radius, plane, δ)

The reflection in the circle where a sphere meets the hyperplane `n·x = δ`. The plane is given by its Euclidean blade of grade n − 1 or
by its normal.
"""
circle_reflection(g::CGaGeometricSpace, center, squared_radius::Real, plane::Subspace, δ::Real) =
    versor(g, [sphere_column(euclidean_vector(g, center), squared_radius), (plane_unit_normal(g, plane), 0.0, δ)])

# Unit normal of a hyperplane given by its normal (grade 1, also for n = 2) or its blade (grade n − 1)
function plane_unit_normal(g::CGaGeometricSpace, plane::Subspace)
    space_dimensions(plane) == dimensions(g) || throw(DimensionMismatch("The plane is not in the Euclidean space of the model."))
    weight(plane) == 0 && throw(ArgumentError("The blade of the plane is zero."))
    grade(plane) == 1 && return unit_vector(g, to_vector(plane), "normal")
    grade(plane) == dimensions(g) - 1 || throw(ArgumentError("Expected a hyperplane (grade n − 1) or its normal (grade 1)."))
    return unit_vector(g, to_vector(ga_dual(plane)), "normal")
end

"""
    circular_rotation(cga, center, squared_radius, plane, δ, θ)
    circular_rotation(cga, center, radius, normal, θ)

The conformal rotation by θ radians about a circle, which moves points around the circle on orbits that are circles themselves. The
circle is the intersection of a sphere with the hyperplane `n·x = δ` (see [`circle_reflection`](@ref)), or the circle of the given
centre, radius and normal vector.
"""
function circular_rotation(g::CGaGeometricSpace, center, squared_radius::Real, plane::Subspace, δ::Real, θ::Real)
    return circular_rotation_versor(g, sphere_vector(g, euclidean_vector(g, center), squared_radius),
                                    null_vector(g, plane_unit_normal(g, plane), 0, δ), θ)
end
function circular_rotation(g::CGaGeometricSpace, center, radius::Real, normal, θ::Real)
    c, n = euclidean_vector(g, center), unit_vector(g, normal, "normal")
    abs(radius) > tolerances(g).zero && isfinite(radius) || throw(ArgumentError("The radius must be finite and not zero."))
    return circular_rotation_versor(g, sphere_vector(g, c, radius^2), null_vector(g, n, 0, dot(n, c)), θ)
end
function circular_rotation_versor(g::CGaGeometricSpace, sphere, plane, θ::Real)
    # An orthonormal pair of the pencil of the sphere and the plane, then two reflections at the angle θ/2
    sphere_sq = inner_product(g.space, sphere, sphere)
    sphere_sq > tolerances(g).zero || throw(ArgumentError("A circular rotation needs a real sphere."))
    s = sphere / sqrt(sphere_sq)
    p = plane - inner_product(g.space, plane, s) * s
    plane_sq = inner_product(g.space, p, p)
    plane_sq > tolerances(g).geometric || throw(ArgumentError("The plane does not meet the sphere in a real circle."))
    is_small(g, need_finite(θ, "angle")) && return identity_similitude(g.space)
    sine, cosine = sincos(θ / 2)
    return similitude(g.space, [cosine * s + sine / sqrt(plane_sq) * p s])
end

"""
    scaled_rigid_body_motion(cga, s, t, plane, δ, θ)
    pga_rigid_body_motion(cga, t, plane, δ, θ)

The map `x -> s R(x) + t`. R turns by θ radians in the plane of a Euclidean blade of grade 2 about the flat through `δ u`, where u is
the first basis vector of the blade. The second function has s = 1.
"""
function scaled_rigid_body_motion(g::CGaGeometricSpace, s::Real, t, plane::Subspace, δ::Real, θ::Real)
    factor, v = check_scale(s), euclidean_vector(g, t)
    need_finite(δ, "distance")
    d = norm(v)
    f = identity_similitude(g.space)
    if !is_small(g, θ) && weight(plane) != 0
        grade(plane) == 2 || throw(ArgumentError("The plane of rotation must be a blade of grade 2."))
        space_dimensions(plane) == dimensions(g) || throw(DimensionMismatch("The plane is not in the Euclidean space of the model."))
        f = plane_rotation(g, plane[1], plane[2], sign(weight(plane)) * θ, δ * plane[1])
    end
    is_small(g, factor - 1) || (f = compose(scaling(g, factor), f))
    return d <= tolerances(g).geometric ? f : compose(translation(g, v), f)
end
@doc (@doc scaled_rigid_body_motion)
pga_rigid_body_motion(g::CGaGeometricSpace, t, plane::Subspace, δ::Real, θ::Real) = scaled_rigid_body_motion(g, 1.0, t, plane, δ, θ)

"""
    loxodromic_transformation(cga, a, b, factor)
    loxodromic_transformation(cga, direction, distance, s)

The first form moves points from the fixed point a to the fixed point b, with a rate that grows with the factor. The second form is the
map `x -> s x + d u` with the unit vector u of the direction.
"""
function loxodromic_transformation(g::CGaGeometricSpace, a, b, factor::Real)
    p, q = euclidean_vector(g, a), euclidean_vector(g, b)
    need_finite(factor, "factor")
    norm(p - q) > tolerances(g).geometric * max(1.0, norm(p), norm(q)) || throw(ArgumentError("The two points must be different."))
    is_small(g, factor) && return identity_similitude(g.space)
    # Reflections in the difference of the two points, scaled before and after
    α, β = exp(-factor / 2), exp(factor / 2)
    pp, qq = dot(p, p) / 2, dot(q, q) / 2
    return versor(g, [(α * p - β * q, α - β, α * pp - β * qq), (p - q, 0.0, pp - qq)])
end
function loxodromic_transformation(g::CGaGeometricSpace, direction, distance::Real, s::Real)
    u, factor = euclidean_vector(g, direction), check_scale(s)
    is_small(g, need_finite(distance, "distance")) && return scaling(g, factor)
    return compose(translation(g, distance * unit_vector(g, u, "direction of the translation")), scaling(g, factor))
end

"""
    musical_isomorphism(cga)
    musical_isomorphism_matrix(cga)

The reflection in `e_o + e_∞`, which exchanges `e_o` and `−e_∞`: it maps a blade to the blade that acts on it through the Euclidean scalar
product of the coordinates.
"""
musical_isomorphism(g::CGaGeometricSpace) = versor(g, [(zeros(dimensions(g)), 1.0, 1.0)])
@doc (@doc musical_isomorphism)
musical_isomorphism_matrix(g::CGaGeometricSpace) = get_isometry_matrix(musical_isomorphism(g))

# The C# names of the rigid motions, which form the part of CGA that keeps e_∞. They are the functions of models.jl.
for name in (:translation, :translation_from_points, :hyper_plane_reflection, :origin_hyper_plane_reflection, :point_reflection,
             :line_reflection_3d, :glide_reflection, :motor_to_align_planes, :screw_motion_3d, :motor_from_dual_quaternion_3d,
             :euclidean_rotation, :euclidean_rotation_2d, :euclidean_rotation_3d, :euclidean_rotation_around_point_2d,
             :euclidean_rotation_around_axis_3d, :euclidean_rotation_from_plane_angle, :euclidean_rotation_from_axis_angle_3d,
             :euclidean_rotation_from_quaternion_3d)
    alias = Symbol(:pga_, name)
    text = "Alias of [`$name`](@ref), the name in the C# conformal classes."
    @eval begin
        @doc $text const $alias = $name
    end
end
