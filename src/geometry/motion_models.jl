# Versors as Euclidean motions, and their velocity fields.

null_basis(g::CGaGeometricSpace) = (n = dimensions(g); from_null_coordinates(g, [eye(n) zeros(n, 2)], [zeros(n); 1.0; 0.0], [zeros(n); 0.0; 1.0]))

"""
    decode_motion(model, versor)

The [`EuclideanMotion`](@ref) `x -> s R x + t` of a versor. A versor of a conformal space must keep `e_∞` up to a factor. The matrix R has the
determinant −1 for an odd versor.
"""
function decode_motion(g::PGaGeometricSpace, motor::Similitude)
    n = dimensions(g)
    s = get_similarity_matrix(motor)
    r = s[1:n, 1:n]
    # The versor maps the plane n + δ e₀ to R n + (δ − R n·t) e₀.
    return EuclideanMotion(r, -r * s[n+1, 1:n])
end
function decode_motion(g::CGaGeometricSpace, f::Similitude)
    n = dimensions(g)
    s = get_similarity_matrix(f)
    v, w, _ = to_null_coordinates(g, s * null_basis(g))
    norm(v[:, n+2]) > tolerances(g).geometric * norm(s) &&
        throw(ArgumentError("The versor does not map planes to planes, so it is not a Euclidean similarity."))
    return EuclideanMotion(v[:, 1:n] * sign(w[n+1]), v[:, n+1] / w[n+1], 1 / abs(w[n+1]))
end

"""
    motion_versor(model, motion)

The versor of a [`EuclideanMotion`](@ref), the inverse of [`decode_motion`](@ref). PGA has no scaling, so it needs the scaling factor 1.
"""
function motion_versor(g::GeometricModel, m::EuclideanMotion)
    f = compose(translation(g, m.translation), euclidean_rotation(g, m.rotation))
    m.scaling_factor == 1 && return f
    g isa PGaGeometricSpace && throw(ArgumentError("PGA versors are Euclidean motions, without scaling."))
    return compose(f, scaling(g, m.scaling_factor))
end

"""
    with_velocity_field(model, versor, field)

The [`SimilitudeTangent`](@ref) of a versor whose map moves the points with a [`VelocityField`](@ref).
"""
function with_velocity_field(g::PGaGeometricSpace, versor::Similitude, f::VelocityField)
    p = length(f.scale)
    return SimilitudeTangent(versor, zeros(p), [[f.angular[k] f.linear[:, k]; -f.linear[:, k]' 0.0] for k in 1:p])
end
function with_velocity_field(g::CGaGeometricSpace, versor::Similitude, f::VelocityField)
    n, p = size(f.linear)
    b = null_basis(g)
    e, o, i = b[:, 1:n], b[:, n+1], b[:, n+2]
    halves = [e * f.angular[k] * e' / 2 - e * f.linear[:, k] * i' - e * f.special[:, k] * o' + f.scale[k] * o * i' for k in 1:p]
    return SimilitudeTangent(versor, zeros(p), [h - h' for h in halves])
end

"""
    velocity_field(model, versor)

The [`VelocityField`](@ref) of a versor with rates.
"""
function velocity_field(g::PGaGeometricSpace, f::SimilitudeTangent)
    n, w = dimensions(g), f.bivector_rates
    return VelocityField(n, length(w); linear = stack_columns(x[1:n, n+1] for x in w; n), angular = [x[1:n, 1:n] for x in w])
end
function velocity_field(g::CGaGeometricSpace, f::SimilitudeTangent)
    n = dimensions(g)
    inside = metric_matrix(g.space) * null_basis(g)
    parts = [to_null_coordinates(g, l * inside) for l in f.bivector_rates]
    return VelocityField(stack_columns(v[:, n+1] for (v, _, _) in parts; n), [(v[:, 1:n] - v[:, 1:n]') / 2 for (v, _, _) in parts],
        [-w[n+1] for (_, w, _) in parts], stack_columns(v[:, n+2] for (v, _, _) in parts; n))
end

"""
    get_velocity(model, versor, direction = 1; in_body = false)

The [`RigidVelocity`](@ref) of a moving body along a direction, from its versor with rates. The result is in the fixed frame, or in the frame of
the body.
"""
function get_velocity(g::GeometricModel, f::SimilitudeTangent, direction::Integer = 1; in_body::Bool = false)
    x = velocity_field(g, f)
    a, w, λ, b = x.linear[:, direction], x.angular[direction], x.scale[direction], x.special[:, direction]
    maximum(abs, b) > tolerances(g).geometric * max(maximum(abs, a), maximum(abs, w), abs(λ), maximum(abs, b)) &&
        throw(ArgumentError("The map does not stay a Euclidean similarity in this direction."))
    v = RigidVelocity(a, w, λ)
    return in_body ? Geometry.in_body(v, decode_motion(g, f.value)) : v
end

# The matrix of x -> s R x + t on the null coordinates (v, w, s)
similarity_matrix(m::EuclideanMotion) = (s = m.scaling_factor; t = m.translation; z = zeros(length(t));
    [m.rotation t/s z; z' 1/s 0.0; (m.rotation'*t)' dot(t, t)/2s s])
null_rows(c) = [c[1]; c[2]'; c[3]']
null_matrix(g::PGaGeometricSpace, f::Similitude) = similarity_matrix(decode_motion(g, f))
null_matrix(g::CGaGeometricSpace, f::Similitude) = null_rows(to_null_coordinates(g, get_isometry_matrix(f) * null_basis(g)))
function from_null_matrix(g::CGaGeometricSpace, m)
    n = dimensions(g)
    inside = m * null_rows(to_null_coordinates(g, eye(n + 2)))
    return similitude_from_isometry_matrix(g.space, from_null_coordinates(g, inside[1:n, :], inside[n+1, :], inside[n+2, :]))
end

# ------------------------------------------------------------------------------------------- decoders of PGA

parity_sign(k) = iseven(k) ? -1.0 : 1.0

"""
    is_ideal(pga, blade)

Whether the element lies at infinity: `e₀ ∧ X = 0`, so the blade has no finite point.
"""
function is_ideal(g::PGaGeometricSpace, a::Subspace)
    grade(a) == 0 && return false
    # The blade contains e₀ if the Euclidean parts of its vectors are dependent.
    return grade(a) > dimensions(g) || minimum(svdvals(basis_matrix(a)[1:end-1, :])) <= tolerances(g).geometric
end
need_finite_blade(g::PGaGeometricSpace, a::Subspace) = is_ideal(g, a) && throw(ArgumentError("The element lies at infinity, so it has no position."))
need_grade(a::Subspace, k, what) = grade(a) == k || throw(ArgumentError("$what is a blade of grade $k."))

"""
    decode_center(pga, flat, probe = origin)

The point of a flat nearest to a probe point.
"""
function decode_center(g::PGaGeometricSpace, a::Subspace, probe = zeros(dimensions(g)))
    x = euclidean_vector(g, probe)
    need_finite_blade(g, a)
    grade(a) == 0 && return copy(x)
    # The planes nⱼ·x + δⱼ = 0 of the flat are the columns of the basis.
    n, d = basis_matrix(a)[1:end-1, :], basis_matrix(a)[end, :]
    q, r = thin_qr(n)
    return x - q * (r' \ (n' * x + d))
end

"""The weighted Euclidean attitude of a flat, the inverse of [`flat`](@ref)."""
function decode_attitude(g::PGaGeometricSpace, a::Subspace)
    n = dimensions(g)
    grade(a) == 0 && return ga_undual(scalar(g.euclidean, weight(a)), parity_sign(n))
    need_finite_blade(g, a)
    return ga_undual(subspace(g.euclidean, basis_matrix(a)[1:n, :], weight(a)), parity_sign(n - grade(a)))
end

"""Attitude and centre of a finite flat, as a named tuple. The centre is the point nearest to a probe point or to the origin."""
decode_flat(g::PGaGeometricSpace, a::Subspace, probe = zeros(dimensions(g))) = (attitude = decode_attitude(g, a), center = decode_center(g, a, probe))

"""The position of a finite point."""
decode_point(g::PGaGeometricSpace, a::Subspace) = (need_grade(a, dimensions(g), "A point"); decode_center(g, a))

"""The weighted direction of an ideal point, the inverse of [`direction`](@ref)."""
function decode_direction(g::PGaGeometricSpace, a::Subspace)
    need_grade(a, dimensions(g), "An ideal point")
    is_ideal(g, a) || throw(ArgumentError("The point is finite, so it is not a direction."))
    return to_vector(hodge_undual(a))[1:end-1]
end

"""Unit normal, distance and weight of a finite hyperplane, for `weight · (n + δ e₀)`, as a named tuple."""
function decode_hyper_plane(g::PGaGeometricSpace, a::Subspace)
    need_grade(a, 1, "A hyperplane")
    need_finite_blade(g, a)
    v = to_vector(a)
    size = norm(v[1:end-1])
    return (normal = v[1:end-1] / size, origin_distance = v[end] / size, weight = size)
end

"""Direction, moment and weight of a finite line of the three-dimensional space, as a named tuple. The moment is `c × d` for a point c of the line."""
function decode_line_3d(g::PGaGeometricSpace, a::Subspace)
    need_dimension(g, 3)
    need_grade(a, 2, "A line")
    d = to_vector(decode_attitude(g, a))
    return (direction = d / norm(d), moment = cross(decode_center(g, a), d / norm(d)), weight = norm(d))
end
