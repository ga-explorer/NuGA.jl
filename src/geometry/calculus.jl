# Versors, blades and decoders of the geometric spaces for arguments with rates.
#
# The value of a result comes from the function of the geometric space. For encoders and versors the rates come from the velocity field of the
# moving object. The general outer product would give the same rates with a larger error, because the vectors of an object far from the origin are
# nearly parallel.

"""
    GeometryCalculus(model, count)
    GeometryCalculus(model, x)

A geometric space whose versors, encoders and decoders accept arguments with rates along `count` directions, or along the directions of a tangent x.

Positions and directions are vectors, plain or as a [`VectorTangent`](@ref) of the Euclidean space. Numbers and angles are plain or a
[`ScalarJet`](@ref). Blades are plain or a [`SubspaceTangent`](@ref). Plain arguments count as constants. The functions have the names of the
functions of the space.

# Example

```julia
pga = PGaGeometricSpace(3)
# How the point of a line nearest to the origin moves with a point of the line
jacobian(p -> (g = GeometryCalculus(pga, p); decode_center(g, line(g, p, [0, 0, 1]))), SpaceVector(pga.euclidean, [1.0, 2.0, 5.0]))
```
"""
struct GeometryCalculus{G<:GeometricModel}
    model::G
    count::Int
end
GeometryCalculus(g::GeometricModel, x::Union{Tangent,ScalarJet}) = GeometryCalculus(g, x isa ScalarJet ? length(x.coefficients) - 1 : direction_count(x))
const RatedPGa = GeometryCalculus{PGaGeometricSpace}
const RatedCGa = GeometryCalculus{<:CGaGeometricSpace}
dimensions(c::GeometryCalculus) = dimensions(c.model)
direction_count(c::GeometryCalculus) = c.count

function pair_of(c::GeometryCalculus, x)
    x isa VectorTangent || return euclidean_vector(c.model, x), zeros(dimensions(c), c.count)
    direction_count(x) == c.count && length(x.value) == dimensions(c) || throw(DimensionMismatch("The vector needs $(dimensions(c)) entries and rates for $(c.count) directions."))
    return x.value, x.rates
end
number_of(c::GeometryCalculus, x) = scalar_and_rates(x, c.count)
jet_of(c::GeometryCalculus, x) = scalar_from_rates(number_of(c, x)...)
function blade_with_rates(c::GeometryCalculus, a)
    a isa SubspaceTangent || return constant_blade(a, c.count)
    direction_count(a) == c.count || throw(DimensionMismatch("The arguments have rates for different numbers of directions."))
    return a
end
euclidean_tangent(c::GeometryCalculus, v, dv) = VectorTangent(c.model.euclidean, v, dv)
spin(a::SubspaceTangent) = (q = basis_matrix(a.value); [n * q' - q * n' for n in a.basis_rates])
still(c::GeometryCalculus) = [zeros(dimensions(c), dimensions(c)) for _ in 1:c.count]
field(c::GeometryCalculus; parts...) = VelocityField(dimensions(c), c.count; parts...)

# A basis vector with a large offset. The offsets of planes far from the origin are large, and so are their rates. A multiple of this vector can take
# their place, which changes the rates only inside the span. Without it, the projection out of the span would lose digits.
function largest_offset(offsets, usable)
    size, j = findmax(i -> usable[i] ? abs(offsets[i]) : 0.0, eachindex(offsets))
    return size > 0.5 ? j : 0
end

# ------------------------------------------------------------------------------------------- versors of motions

translation(c::GeometryCalculus, a) = ((v, dv) = pair_of(c, a); with_velocity_field(c.model, translation(c.model, v), field(c; linear = dv)))
translation_from_points(c::GeometryCalculus, a, b) =
    ((v, dv) = pair_of(c, a); (w, dw) = pair_of(c, b); translation(c, euclidean_tangent(c, w - v, dw - dv)))
rated_plane(c::GeometryCalculus, n, δ) = ((d, dd) = number_of(c, δ); s = plane_sign(c.model); plane_reflection(pair_of(c, n)..., s * d, s * dd))
hyper_plane_reflection(c::GeometryCalculus, n, δ) =
    with_velocity_field(c.model, hyper_plane_reflection(c.model, pair_of(c, n)[1], number_of(c, δ)[1]), rated_plane(c, n, δ)[3])
point_reflection(c::GeometryCalculus, p) = ((x, dx) = pair_of(c, p); with_velocity_field(c.model, point_reflection(c.model, x), field(c; linear = 2dx)))
function turn_2d(c::GeometryCalculus, θ)
    z = zeros(2, c.count)
    return rotation_rates_in_plane([1.0, 0.0], z, [0.0, 1.0], z, number_of(c, θ)...)
end
turn_3d(c::GeometryCalculus, axis, θ) = rotation_rates_about_axis(pair_of(c, axis)..., number_of(c, θ)..., tolerances(c.model).zero)
function euclidean_rotation_around_point_2d(c::GeometryCalculus, p, θ)
    x, dx = pair_of(c, p)
    value = euclidean_rotation_around_point_2d(c.model, x, number_of(c, θ)[1])
    r, w = turn_2d(c, θ)
    return with_velocity_field(c.model, value, about_point(w, r, x, dx))
end
function euclidean_rotation_around_axis_3d(c::GeometryCalculus, p, axis, θ)
    x, dx = pair_of(c, p)
    value = euclidean_rotation_around_axis_3d(c.model, x, pair_of(c, axis)[1], number_of(c, θ)[1])
    r, w = turn_3d(c, axis, θ)
    return with_velocity_field(c.model, value, about_point(w, r, x, dx))
end
function screw_motion_3d(c::GeometryCalculus, p, axis, θ, distance)
    (x, dx), (a, da), (h, dh) = pair_of(c, p), pair_of(c, axis), number_of(c, distance)
    value = screw_motion_3d(c.model, x, a, number_of(c, θ)[1], h)
    r, w = turn_3d(c, axis, θ)
    d, dd = unit_rates(a, da)
    return with_velocity_field(c.model, value, after_translation(about_point(w, r, x, dx), h * d, d * dh' + h * dd))
end
# The rotation is a similitude of the Euclidean space with the scaling factor 1.
function euclidean_rotation(c::GeometryCalculus, r)
    r isa SimilitudeTangent || return with_velocity_field(c.model, euclidean_rotation(c.model, r isa Similitude ? get_isometry_matrix(r) : r), field(c))
    return with_velocity_field(c.model, euclidean_rotation(c.model, get_isometry_matrix(r.value)), field(c; angular = r.bivector_rates))
end
function line_reflection_3d(c::GeometryCalculus, p, direction)
    x, dx = pair_of(c, p)
    value = line_reflection_3d(c.model, x, pair_of(c, direction)[1])
    r, w = turn_3d(c, direction, π)
    return with_velocity_field(c.model, value, about_point(w, r, x, dx))
end
function glide_reflection(c::GeometryCalculus, normal, δ, t)
    (n, dn), (v, dv) = pair_of(c, normal), pair_of(c, t)
    maximum(abs, dn' * v + dv' * n; init = 0.0) > 1e-8 * (norm(n) * maximum(abs, dv; init = 0.0) + norm(v) * maximum(abs, dn; init = 0.0)) &&
        throw(ArgumentError("The translation must stay orthogonal to the plane normal."))
    value = glide_reflection(c.model, n, number_of(c, δ)[1], v)
    return with_velocity_field(c.model, value, after_translation(rated_plane(c, normal, δ)[3], v, dv))
end
function motor_to_align_planes(c::GeometryCalculus, na, da, nb, db)
    a, b = euclidean_tangent(c, pair_of(c, na)...), euclidean_tangent(c, pair_of(c, nb)...)
    x, y = jet_of(c, da), jet_of(c, db)
    value = motor_to_align_planes(c.model, a.value, x.coefficients[1], b.value, y.coefficients[1])
    a, x, b, y = a / norm(a), x / norm(a), b / norm(b), y / norm(b)
    bisector = a + b
    norm(bisector.value) <= sqrt(tolerances(c.model).geometric) &&
        throw(ArgumentError("The motor that aligns two opposite planes jumps, so it has no derivative."))
    r, t, second = rated_plane(c, bisector, x + y)
    return with_velocity_field(c.model, value, compose_fields(second, r, t, rated_plane(c, a, x)[3]))
end

# ------------------------------------------------------------------------------------------- points of flats

# The attitude of the differences of points and an origin, with its rates
function frame_of_points(points, attitude::Subspace, origin, dorigin)
    q = basis_matrix(attitude)
    p = size(dorigin, 2)
    x = reduce(hcat, [v - origin for (v, _) in points])
    f = q' * x
    inverse, volume = pinv(f), pinv(x)
    dx = [reduce(hcat, [dv[:, k] - dorigin[:, k] for (_, dv) in points]) for k in 1:p]
    limit = 1e-8 * largest(dx)
    rates = map(dx) do d
        across = d - q * (q' * d)
        n = across * inverse
        maximum(abs, n * f - across; init = 0.0) > limit && throw(ArgumentError("The points leave the common flat, whose dimension changes in this direction."))
        n
    end
    # The weight is the volume of the differences, the product of their singular values.
    return SubspaceTangent(attitude, [tr(volume * d) for d in dx], rates)
end
function attitude_center(c::GeometryCalculus, points)
    values = [pair_of(c, x) for x in points]
    attitude, center = get_affine_flat_attitude_center(c.model.euclidean, first.(values))
    dcenter = sum(last.(values)) / length(values)
    a = grade(attitude) == 0 ? constant_blade(attitude, c.count) : frame_of_points(values, attitude, center, dcenter)
    return a, euclidean_tangent(c, center, dcenter)
end

# ------------------------------------------------------------------------------------------- PGA

# The rates of a PGA blade, a product of planes n + δ e₀, that turns about a moving point
function moved(c::RatedPGa, value::Subspace, x, dx, angular, rho)
    q = basis_matrix(value)
    k = size(q, 2)
    k == 0 && return SubspaceTangent(value, rho, [q for _ in rho])
    v, offsets = q[1:end-1, :], q[end, :]
    j = largest_offset(offsets, trues(k))
    rho = copy(rho)
    rates = map(1:c.count) do p
        dv = angular[p] * v
        ds = v' * (angular[p] * x - dx[:, p])
        j == 0 && return [dv; ds']
        factors = ds / offsets[j]
        rho[p] += factors[j]
        return [dv - v[:, j] * factors'; zeros(1, k)]
    end
    return from_frame(value, weight(value), q, rates, rho)
end
function plane_blade(c::RatedPGa, n, δ, w)
    (v, dv), (d, dd) = pair_of(c, n), number_of(c, δ)
    return SubspaceTangent([VectorTangent(c.model.space, [v; d], [dv; dd'])], jet_of(c, w))
end
point(c::RatedPGa, p, w = 1.0) = ((x, dx) = pair_of(c, p); (s, ds) = number_of(c, w); moved(c, point(c.model, x, s), x, dx, still(c), relative(s, ds)))
hyper_plane(c::RatedPGa, n, δ, w = 1.0) = plane_blade(c, n, δ, w)
direction(c::RatedPGa, d, w = 1.0) = hodge_dual(plane_blade(c, d, 0.0, w))
function flat(c::RatedPGa, center, attitude, w = 1.0)
    (x, dx), a, (s, ds) = pair_of(c, center), blade_with_rates(c, attitude), number_of(c, w)
    return moved(c, flat(c.model, x, a.value, s), x, dx, spin(a), a.weight_rates + relative(s, ds))
end
line(c::RatedPGa, p, d, w = 1.0) = flat(c, p, to_subspace(euclidean_tangent(c, pair_of(c, d)...)), w)
function line_from_plucker(c::RatedPGa, direction, moment, w = 1.0)
    need_dimension(c.model, 3)
    (d, dd), (m, dm) = pair_of(c, direction), pair_of(c, moment)
    s = dot(d, d)
    s < tolerances(c.model).geometric && throw(ArgumentError("The direction of a line cannot be zero."))
    p = cross(d, m) / s
    dp = stack_columns((cross(dd[:, k], m) + cross(d, dm[:, k])) / s - 2dot(dd[:, k], d) / s * p for k in 1:c.count; n = 3)
    return line(c, euclidean_tangent(c, p, dp), euclidean_tangent(c, d, dd), w)
end
flat_from_points(c::RatedPGa, points) = ((a, center) = attitude_center(c, points); flat(c, center, a))

function decode_center(c::RatedPGa, a, probe = zeros(dimensions(c)))
    f, (x, dx) = blade_with_rates(c, a), pair_of(c, probe)
    p = decode_center(c.model, f.value, x)
    grade(f) == 0 && return euclidean_tangent(c, p, dx)
    # y = x − A z with (AᵀA) z = Aᵀx + δ
    n, d = basis_matrix(f.value)[1:end-1, :], basis_matrix(f.value)[end, :]
    gram = cholesky(Symmetric(n' * n))
    z = gram \ (n' * x + d)
    rates = map(enumerate(f.basis_rates)) do (k, dq)
        dn, inside = dq[1:end-1, :], dq[1:end-1, :]' * n
        right = dn' * x + n' * dx[:, k] + dq[end, :] - (inside + inside') * z
        dx[:, k] - dn * z - n * (gram \ right)
    end
    return euclidean_tangent(c, p, stack_columns(rates; n = length(x)))
end
function decode_attitude(c::RatedPGa, a)
    f, n = blade_with_rates(c, a), dimensions(c)
    grade(f) == 0 && return SubspaceTangent(decode_attitude(c.model, f.value), f.weight_rates, [zeros(n, n) for _ in 1:c.count])
    need_finite_blade(c.model, f.value)
    q, w = basis_matrix(f.value)[1:n, :], weight(f.value)
    star = from_frame(subspace(c.model.euclidean, q, w), w, q, [x[1:n, :] for x in f.basis_rates], f.weight_rates)
    return ga_undual(star, parity_sign(n - grade(f)))
end
decode_point(c::RatedPGa, a) = (f = blade_with_rates(c, a); need_grade(f.value, dimensions(c), "A point"); decode_center(c, f))
function decode_direction(c::RatedPGa, a)
    f = blade_with_rates(c, a)
    return euclidean_tangent(c, decode_direction(c.model, f.value), to_vector(hodge_undual(f)).rates[1:end-1, :])
end
function decode_hyper_plane(c::RatedPGa, a)
    f = blade_with_rates(c, a)
    decode_hyper_plane(c.model, f.value)
    v = to_vector(f)
    normal = euclidean_tangent(c, v.value[1:end-1], v.rates[1:end-1, :])
    size = norm(normal)
    return (normal = normal / size, origin_distance = v[length(v)] / size, weight = size)
end
function decode_line_3d(c::RatedPGa, a)
    f = blade_with_rates(c, a)
    decode_line_3d(c.model, f.value)
    direction, center = to_vector(decode_attitude(c, f)), decode_center(c, f)
    size = norm(direction)
    d = direction / size
    rates = stack_columns(cross(center.rates[:, k], d.value) + cross(center.value, d.rates[:, k]) for k in 1:c.count; n = 3)
    return (direction = d, moment = euclidean_tangent(c, cross(center.value, d.value), rates), weight = size)
end

# ------------------------------------------------------------------------------------------- CGA

# The rates of a CGA blade that turns about a point while the point moves. `dsquare` has the rates of ρ² for a direct round
# (e_o + c + ½(|c|² + ρ²) e_∞) ∧ ….
function moved(c::RatedCGa, value::Subspace, x, dx, angular, rho; dsquare = nothing, contains_infinity = false)
    q = basis_matrix(value)
    k = size(q, 2)
    k == 0 && return SubspaceTangent(value, rho, [q for _ in rho])
    v, w, s = to_null_coordinates(c.model, q)
    arm, inside = v - x * w', q' * ei_vector(c.model)
    j = contains_infinity ? 0 : largest_offset(s, iszero.(w))
    rho = copy(rho)
    rates = map(1:c.count) do p
        dv = angular[p] * arm + dx[:, p] * w'
        ds = v' * dx[:, p] - arm' * (angular[p] * x)
        dsquare === nothing || (ds += dsquare[p] / 2 * w)
        if contains_infinity
            # A flat contains e_∞, so the offsets change only the weight.
            rho[p] += dot(ds, inside)
            ds = zeros(k)
        elseif j != 0
            factors = ds / s[j]
            rho[p] += factors[j]
            dv -= v[:, j] * factors'
            ds = zeros(k)
        end
        return from_null_coordinates(c.model, dv, zeros(k), ds)
    end
    return from_frame(value, weight(value), q, rates, rho)
end
# The rates of a CGA blade w (v + … + s e_∞) of grade 1 whose e_o coefficient is constant
function moved_vector(c::RatedCGa, value::Subspace, (w, dw), dv, ds)
    a = reshape(to_vector(value) / (w == 0 ? 1.0 : w), :, 1)
    return from_frame(value, w, a, [from_null_coordinates(c.model, dv[:, k:k], [0.0], [ds[k]]) for k in 1:c.count], relative(w, dw))
end
conformal_tangent(c::RatedCGa, v, dv, w, s, ds) =
    VectorTangent(c.model.space, null_vector(c.model, v, w, s), from_null_coordinates(c.model, dv, zeros(c.count), ds))

transversion(c::RatedCGa, a) = ((v, dv) = pair_of(c, a); with_velocity_field(c.model, transversion(c.model, v), field(c; special = 2dv)))
function scaling(c::RatedCGa, center, factor)
    (x, dx), (s, ds) = pair_of(c, center), number_of(c, factor)
    return with_velocity_field(c.model, scaling(c.model, x, s), field(c; linear = (1 - s) * dx - x * ds' / s, scale = ds / s))
end
scaling(c::RatedCGa, factor) = scaling(c, zeros(dimensions(c)), factor)
euclidean_similitude(c::RatedCGa, f::SimilitudeTangent) =
    with_velocity_field(c.model, euclidean_similitude(c.model, f.value), field(c; angular = f.bivector_rates, scale = f.scale_rates))
euclidean_rotation_2d(c::RatedCGa, θ) =
    with_velocity_field(c.model, euclidean_rotation_2d(c.model, number_of(c, θ)[1]), field(c; angular = turn_2d(c, θ)[2]))
euclidean_rotation_3d(c::RatedCGa, axis, θ) =
    with_velocity_field(c.model, euclidean_rotation_3d(c.model, pair_of(c, axis)[1], number_of(c, θ)[1]), field(c; angular = turn_3d(c, axis, θ)[2]))
function euclidean_rotation_from_plane_angle(c::RatedCGa, u, v, θ)
    (x, dx), (y, dy), (t, dt) = pair_of(c, u), pair_of(c, v), number_of(c, θ)
    value = euclidean_rotation_from_plane_angle(c.model, x, y, t)
    return with_velocity_field(c.model, value, field(c; angular = rotation_rates_in_plane(x, dx, y, dy, t, dt, tolerances(c.model).zero)[2]))
end
function spherical_inversion(c::RatedCGa, center, squared_radius)
    (x, dx), (r, dr) = pair_of(c, center), number_of(c, squared_radius)
    # The moving centre adds its velocity a and takes away the image of the constant field a, which is the special field of b = 2 a / r about the centre.
    b, λ = 2dx / r, dr / r
    along = b' * x
    return with_velocity_field(c.model, spherical_inversion(c.model, x, r), field(c; linear = dx - dot(x, x) / 2 * b + x * (along - λ)',
        angular = [wedge_matrix(b[:, k], x) for k in 1:c.count], scale = λ - along, special = -b))
end

point(c::RatedCGa, p, w = 1.0) = ((x, dx) = pair_of(c, p); s = number_of(c, w); moved_vector(c, point(c.model, x, s[1]), s, dx, dx' * x))
function ipns_hyper_plane(c::RatedCGa, n, δ, w = 1.0)
    (x, dx), (d, dd), s = pair_of(c, n), number_of(c, δ), number_of(c, w)
    return moved_vector(c, ipns_hyper_plane(c.model, x, d, s[1]), s, dx, dd)
end
function ipns_hyper_sphere(c::RatedCGa, center, squared_radius, w = 1.0)
    (x, dx), (r, dr), s = pair_of(c, center), number_of(c, squared_radius), number_of(c, w)
    return moved_vector(c, ipns_hyper_sphere(c.model, x, r, s[1]), s, dx, dx' * x - dr / 2)
end
function opns_direction(c::RatedCGa, attitude, w = 1.0)
    a, (s, ds), n = blade_with_rates(c, attitude), number_of(c, w), dimensions(c)
    return moved(c, opns_direction(c.model, a.value, s), zeros(n), zeros(n, c.count), spin(a), a.weight_rates + relative(s, ds))
end
function opns_flat(c::RatedCGa, center, attitude, w = 1.0)
    (x, dx), a, (s, ds) = pair_of(c, center), blade_with_rates(c, attitude), number_of(c, w)
    return moved(c, opns_flat(c.model, x, a.value, s), x, dx, spin(a), a.weight_rates + relative(s, ds); contains_infinity = true)
end
function opns_round(c::RatedCGa, center, attitude, squared_radius, w = 1.0)
    (x, dx), a, (r, dr), (s, ds) = pair_of(c, center), blade_with_rates(c, attitude), number_of(c, squared_radius), number_of(c, w)
    return moved(c, opns_round(c.model, x, a.value, r, s), x, dx, spin(a), a.weight_rates + relative(s, ds); dsquare = dr)
end
opns_flat_from_points(c::RatedCGa, points) = ((a, center) = attitude_center(c, points); opns_flat(c, center, a))
function opns_real_round(c::RatedCGa, points)
    values = [pair_of(c, x) for x in points]
    attitude, center, radius = get_subspace_sphere(c.model.euclidean, first.(values))
    k = grade(attitude)
    length(values) == k + 1 || throw(ArgumentError("The sphere through points has a derivative only for k + 1 points in general position."))
    p0, dp0 = values[1]
    k == 0 && return opns_round(c, euclidean_tangent(c, center, dp0), attitude, 0.0)
    frame = frame_of_points(values[2:end], attitude, p0, dp0)
    # The centre c = p₀ + Q y satisfies xᵢ·(c − p₀) = ½|xᵢ|² for the differences xᵢ.
    x = reduce(hcat, [v - p0 for (v, _) in values[2:end]])'
    arm, q = center - p0, basis_matrix(attitude)
    y = q' * arm
    steps = map(1:c.count) do p
        dx = reduce(hcat, [d[:, p] - dp0[:, p] for (_, d) in values[2:end]])'
        side = frame.basis_rates[p] * y
        side + q * ((x * q) \ (vec(sum(dx .* x; dims = 2)) - dx * arm - x * side))
    end
    return opns_round(c, euclidean_tangent(c, center, dp0 + stack_columns(steps; n = length(p0))), frame, scalar_from_rates(radius^2, [2dot(s, arm) for s in steps]))
end

# The parts v, w and s of a vector v + w e_o + s e_∞ with rates
function null_parts(c::RatedCGa, x::VectorTangent)
    (v, w, s), (dv, dw, ds) = to_null_coordinates(c.model, x.value), to_null_coordinates(c.model, x.rates)
    return euclidean_tangent(c, vec(v), dv), scalar_from_rates(w[1], dw), scalar_from_rates(s[1], ds)
end
function decode_opns_flat_center(c::RatedCGa, flat, probe = zeros(dimensions(c)))
    f, (x, dx) = blade_with_rates(c, flat), pair_of(c, probe)
    v, w, _ = null_parts(c, project_vector(f, conformal_tangent(c, x, dx, 1.0, dot(x, x) / 2, dx' * x)))
    return euclidean_tangent(c, decode_opns_flat_center(c.model, f.value, x), (v / w).rates)
end
# The rates of the Euclidean part of a blade, for a value that is known up to rounding and a sign
function euclidean_part(c::RatedCGa, value::Subspace, a::SubspaceTangent)
    grade(a) == 0 && return SubspaceTangent(value, a.weight_rates, [zeros(dimensions(c), 0) for _ in 1:c.count])
    v = to_null_coordinates(c.model, basis_matrix(a.value))[1]
    return from_frame(value, weight(value) / det(basis_matrix(value)' * v), v, [to_null_coordinates(c.model, x)[1] for x in a.basis_rates], a.weight_rates)
end
function decode_opns_flat_vga_attitude(c::RatedCGa, flat)
    f = blade_with_rates(c, flat)
    # The attitude is, up to a sign, what the contractions with e_∞ and e_o leave.
    b = vector_left_contraction(vector_left_contraction(f, ei_vector(c.model)), eo_vector(c.model))
    return euclidean_part(c, decode_opns_flat_vga_attitude(c.model, f.value), b)
end
function decode_opns_round_vga_attitude(c::RatedCGa, round)
    b = blade_with_rates(c, round)
    return euclidean_part(c, decode_opns_round_vga_attitude(c.model, b.value), vector_left_contraction(b, ei_vector(c.model)))
end
function decode_opns_round_center_and_squared_radius(c::RatedCGa, round)
    a = blade_with_rates(c, round)
    plain = decode_opns_round_center_and_squared_radius(c.model, a.value)
    v, w, s = to_null_coordinates(c.model, basis_matrix(a.value))
    k, size = length(w), copysign(norm(w), w[1])
    h = copy(w)
    h[1] += size
    turn = I - 2 / dot(h, h) * h * h'
    v, s, w0 = v * turn, turn * s, -size
    p, z = v[:, 1] / w0, s[1] / w0
    d, delta = v[:, 2:end], s[2:end]
    gram = d' * d
    # c = p + D y with (DᵀD) y = δ − Dᵀp. The rates of the columns of D lose their part with a weight.
    y = k > 1 ? gram \ (delta - d' * p) : zeros(0)
    offset = d * y
    dcenter, dsquare = zeros(length(p), c.count), zeros(c.count)
    for (i, x) in enumerate(a.basis_rates)
        dv, dw, ds = to_null_coordinates(c.model, x)
        dv, dw, ds = dv * turn, turn * dw, turn * ds
        dp = dv[:, 1] / w0 - dw[1] / w0 * p
        dz = ds[1] / w0 - dw[1] / w0 * z
        across = zeros(length(p))
        if k > 1
            r = dw[2:end] / w0
            dd = dv[:, 2:end] - v[:, 1] * r'
            inside = dd' * d
            across = dd * y + d * (gram \ (ds[2:end] - s[1] * r - dd' * p - d' * dp - (inside + inside') * y))
        end
        dcenter[:, i] = dp + across
        dsquare[i] = 2 * (dot(across, offset) - dot(dp, p) + dz)
    end
    return (center = euclidean_tangent(c, plain.center, dcenter), squared_radius = scalar_from_rates(plain.squared_radius, dsquare))
end
"""
    decode_ipns_hyper_plane(calculus, plane)

Normal and distance of an IPNS hyperplane `n + δ e_∞` with rates, as a named tuple.
"""
decode_ipns_hyper_plane(c::RatedCGa, plane) = ((v, _, s) = null_parts(c, to_vector(blade_with_rates(c, plane))); (normal = v, distance = s))
function decode_ipns_hyper_sphere_center_and_squared_radius(c::RatedCGa, sphere)
    a = blade_with_rates(c, sphere)
    plain = decode_ipns_hyper_sphere_center_and_squared_radius(c.model, a.value)
    v, w, z = null_parts(c, to_vector(a))
    y = v / w
    r = dot(y, y) - 2.0 * (z / w)
    return (center = euclidean_tangent(c, plain.center, y.rates), squared_radius = scalar_from_rates(plain.squared_radius, rates_of(r)))
end
function root_of_square(c::RatedCGa, squared::ScalarJet, p)
    # Below this size only rounding errors decide the direction to the point.
    squared.coefficients[1] <= (tolerances(c.model).geometric * max(1.0, norm(p)))^2 && throw(ArgumentError("The distance has no derivative where it is zero."))
    return sqrt(squared)
end
function opns_flat_distance_to_point(c::RatedCGa, flat, p)
    x = euclidean_tangent(c, pair_of(c, p)...)
    d = x - decode_opns_flat_center(c, flat, x)
    return root_of_square(c, dot(d, d), x.value)
end
function opns_round_distance_to_point(c::RatedCGa, round, p)
    x, b = euclidean_tangent(c, pair_of(c, p)...), blade_with_rates(c, round)
    center, square = decode_opns_round_center_and_squared_radius(c, b)
    arm = x - center
    along = project_vector(decode_opns_round_vga_attitude(c, b), arm)
    across = arm - along
    distance = root_of_square(c, dot(along, along), x.value)
    rest = square.coefficients[1] > 0 ? distance - sqrt(square) : distance
    return root_of_square(c, dot(across, across) + rest * rest, x.value)
end
