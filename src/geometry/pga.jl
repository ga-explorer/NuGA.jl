# Projective geometric algebra: the C# class PGaGeometricSpace.

"""
    PGaGeometricSpace(n)
    PGaGeometricSpace(galilean_space, euclidean_space)

The space ℝⁿ in projective geometric algebra: a Galilean space of dimension n + 1 whose last basis vector `e₀` is null.

A hyperplane is the vector `n + δ e₀`, and other flats are the outer product of hyperplanes, so a point has grade n (the *dual* or
IPNS form). Rigid motions are products of reflections in hyperplanes.

# Example

```julia
pga = PGaGeometricSpace(3)
m = screw_motion_3d(pga, [1, 0, 0], [0, 0, 1], π / 2, 2.0)
is_same_unoriented_subspace(m(point(pga, [2, 0, 0])), point(pga, [1, 1, 2]))   # true
```
"""
struct PGaGeometricSpace <: GeometricModel
    space::CanonicalQuadraticSpace
    euclidean::EuclideanQuadraticSpace
    function PGaGeometricSpace(space::CanonicalQuadraticSpace, euclidean::EuclideanQuadraticSpace = EuclideanQuadraticSpace(dimensions(space) - 1))
        dimensions(space) == dimensions(euclidean) + 1 || throw(DimensionMismatch("The Galilean space must have one dimension more than the Euclidean space."))
        is_galilean(space) || throw(ArgumentError("The metric of the space must be (1, …, 1, 0)."))
        return new(space, euclidean)
    end
end
PGaGeometricSpace(euclidean::EuclideanQuadraticSpace) = PGaGeometricSpace(galilean(dimensions(euclidean) + 1), euclidean)
PGaGeometricSpace(n::Integer) = PGaGeometricSpace(EuclideanQuadraticSpace(n))

"""The Galilean space of dimension n + 1 that holds the blades."""
galilean_space_base(g::PGaGeometricSpace) = g.space

model_name(::PGaGeometricSpace) = "PGaGeometricSpace"

# The hyperplanes N[:, i]·x = d[i] are the vectors n − d e₀.
plane_columns(::PGaGeometricSpace, normals, d) = [normals; -d']
plane_sign(::PGaGeometricSpace) = -1.0
embed_matrix(::PGaGeometricSpace, r) = cat(r, 1.0; dims = (1, 2))

# ------------------------------------------------------------------------------------------- elements

"""The null vector e₀, which is the hyperplane at infinity."""
e0(g::PGaGeometricSpace, w::Real = 1.0) = vector(g.space, plane_columns(g, zeros(dimensions(g), 1), [-1.0]), w)

"""
    hyper_plane(pga, normal, δ, weight = 1)

The vector `n + δ e₀`: the hyperplane `{x : n·x + δ = 0}`.
"""
hyper_plane(g::PGaGeometricSpace, normal, δ::Real, w::Real = 1.0) = vector(g.space, [euclidean_vector(g, normal); need_finite(δ, "distance")], w)

"""
    point(pga, p, weight = 1)

The point p as the blade `(e₁ − p₁e₀) ∧ … ∧ (e_n − p_n e₀)`.
"""
point(g::PGaGeometricSpace, p, w::Real = 1.0) = subspace(g.space, plane_columns(g, eye(dimensions(g)), euclidean_vector(g, p)), w)

"""
    flat(pga, center, attitude, weight = 1)

The flat through a point whose directions are a Euclidean blade.
"""
function flat(g::PGaGeometricSpace, center, attitude::Subspace, w::Real = 1.0)
    c = euclidean_vector(g, center)
    normal = ga_dual(attitude, iseven(grade(attitude)) ? -1.0 : 1.0)
    grade(normal) == 0 && return scalar(g.space, w * weight(normal))
    return subspace(g.space, plane_columns(g, basis_matrix(normal), basis_matrix(normal)' * c), w * weight(normal))
end

"""The flat through a list of points."""
function flat_from_points(g::PGaGeometricSpace, points)
    attitude, center = get_affine_flat_attitude_center(g.euclidean, points)
    return flat(g, center, attitude)
end

"""
    line(pga, point, direction, weight = 1)

The line through a point.
"""
line(g::PGaGeometricSpace, p, direction, w::Real = 1.0) = flat(g, p, vector(g.euclidean, euclidean_vector(g, direction)), w)

"""
    line_from_plucker(pga, direction, moment, weight = 1)

The line of ℝ³ with the Plücker coordinates `d` and `m = p × d`.
"""
function line_from_plucker(g::PGaGeometricSpace, direction, moment, w::Real = 1.0)
    need_dimension(g, 3)
    d, m = euclidean_vector(g, direction), euclidean_vector(g, moment)
    dot(d, d) < tolerances(g).geometric && throw(ArgumentError("The direction of a line cannot be zero."))
    return line(g, cross(d, m) / dot(d, d), d, w)
end

"""
    direction(pga, d, weight = 1)

The point at infinity in the direction d.
"""
direction(g::PGaGeometricSpace, d, w::Real = 1.0) = hodge_dual(dual_direction(g, d, w))

"""The line at infinity of the planes with this normal, `n ∧ e₀`."""
ideal_line(g::PGaGeometricSpace, normal, w::Real = 1.0) = with_scaled_weight(ga_op(hyper_plane(g, normal, 0.0), e0(g)), w)

"""The Hodge dual of [`point`](@ref), a vector."""
dual_point(g::PGaGeometricSpace, p, w::Real = 1.0) = hodge_dual(point(g, p, w))
"""The Hodge dual of [`hyper_plane`](@ref)."""
dual_hyper_plane(g::PGaGeometricSpace, normal, δ::Real, w::Real = 1.0) = hodge_dual(hyper_plane(g, normal, δ, w))
"""The Hodge dual of [`line`](@ref)."""
dual_line(g::PGaGeometricSpace, p, direction, w::Real = 1.0) = hodge_dual(line(g, p, direction, w))
"""The vector of ℝⁿ as a vector of the Galilean space, the dual form of [`direction`](@ref)."""
dual_direction(g::PGaGeometricSpace, d, w::Real = 1.0) = vector(g.space, [euclidean_vector(g, d); 0.0], w)
"""The Hodge dual of [`flat`](@ref)."""
dual_flat(g::PGaGeometricSpace, center, attitude::Subspace, w::Real = 1.0) = hodge_dual(flat(g, center, attitude, w))

# ------------------------------------------------------------------------------------------- versors

"""
    reflection(pga, flat)

The reflection in a finite flat of the model: in a plane, about a line, or in a point.
"""
function reflection(g::PGaGeometricSpace, a::CanonicalSubspace)
    grade(a) == 0 && return identity_similitude(g.space)
    need_finite_blade(g, a)
    # The reflections in the planes of the flat commute only if their Euclidean normals are orthogonal. The columns of the basis are orthogonal
    # together with their e₀ entries, which is a different condition.
    q = basis_matrix(a)
    return similitude(g.space, q / thin_qr(q[1:end-1, :])[2])
end

"""
    motor_from_bivector(pga, blade)

The motor `exp(B)` of a blade of grade 2: a rotation about a flat or a translation. A reducible bivector (a screw motion) is a
[`Bivector`](@ref), for which `exp` is enough.
"""
function motor_from_bivector(g::PGaGeometricSpace, b::CanonicalSubspace)
    grade(b) == 2 || throw(ArgumentError("The generator must be a blade of grade 2."))
    return similitude_from_bivector_coefficients_matrix(g.space, get_bivector_matrix(b))
end

"""
    bivector_from_motor(pga, motor)

The blade B of grade 2 with `exp(B) = motor`. The logarithm of a screw motion is not a blade and gives an error; use `log(motor)`.
"""
function bivector_from_motor(g::PGaGeometricSpace, motor::CanonicalSimilitude)
    b = log(motor)
    is_simple_blade(b) || throw(GeometryError("The logarithm of the motor is not a blade (for example for a screw motion)."))
    return bivector_subspace_from_matrix(g.space, coefficients_matrix(b))
end

"""
    motor_interpolate(pga, a, b, t)

The motion on the way from a to b with constant velocity: `exp(t log(b a⁻¹)) a`, with t limited to [0, 1].
"""
function motor_interpolate(g::PGaGeometricSpace, a::CanonicalSimilitude, b::CanonicalSimilitude, t::Real)
    t <= 0 && return a
    t >= 1 && return b
    generator = t * get_logarithm_matrix(compose(b, get_inverse(a)))
    return compose(similitude_from_bivector_isometry_generator_matrix(g.space, generator), a)
end

"""
    motor_look_at_3d(pga, position, target, up)

The motion from camera coordinates to world coordinates of a camera that looks along its local −z axis, with x to the right and y up.
"""
function motor_look_at_3d(g::PGaGeometricSpace, position, target, up)
    need_dimension(g, 3)
    p = euclidean_vector(g, position)
    forward = euclidean_vector(g, target) - p
    norm(forward) < tolerances(g).geometric && throw(ArgumentError("The position and the target are too close."))
    normalize!(forward)
    right = cross(forward, euclidean_vector(g, up))
    norm(right) < tolerances(g).geometric && throw(ArgumentError("The up vector is parallel to the view direction."))
    normalize!(right)
    return compose(translation(g, p), euclidean_rotation(g, [right cross(right, forward) -forward]))
end
