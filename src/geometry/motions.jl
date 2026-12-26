# Velocities of moving points, and Euclidean motions with their rates.
#
# A map of the Euclidean space that changes with a parameter moves its image points with a velocity field. For a conformal map the field at the
# image point y is v(y) = a + Ω y + λ y + ½|y|² b − (b·y) y with a vector a, a skew-symmetric matrix Ω, a number λ and a vector b. Rigid motions
# have λ = 0 and b = 0. CGA and PGA store the same field as different bivectors.

"""
    EuclideanMotion(rotation, translation, scaling_factor = 1)

The map `x -> s R x + t`. See [`decode_motion`](@ref).
"""
struct EuclideanMotion
    rotation::Matrix{Float64}
    translation::Vector{Float64}
    scaling_factor::Float64
end
EuclideanMotion(r, t) = EuclideanMotion(r, t, 1.0)

"""
    VelocityField(linear, angular, scale, special)
    VelocityField(n, p; linear, angular, scale, special)

The velocity fields `v(y) = a + Ω y + λ y + ½|y|² b − (b·y) y` of p directions in n dimensions. `linear` and `special` are n×p matrices with a
column for each direction, `angular` is a list of matrices and `scale` a vector. The second form fills the parts that are not given with zeros.
"""
struct VelocityField
    linear::Matrix{Float64}
    angular::Vector{Matrix{Float64}}
    scale::Vector{Float64}
    special::Matrix{Float64}
end
VelocityField(n::Integer, p::Integer; linear = zeros(n, p), angular = [zeros(n, n) for _ in 1:p], scale = zeros(p), special = zeros(n, p)) =
    VelocityField(linear, angular, scale, special)

# The field of the map followed by the translation by t, for a field without special part
after_translation(f::VelocityField, t, dt) =
    VelocityField(f.linear + dt - stack_columns(w * t for w in f.angular; n = length(t)) - t * f.scale', f.angular, f.scale, f.special)
stack_columns(columns; n) = reduce(hcat, columns; init = zeros(n, 0))
# The field of the rotation R about the point p, with R' = Ω R
function about_point(angular, r, p, dp)
    rp = r * p
    return after_translation(VelocityField(length(p), length(angular); angular), p - rp, dp - r * dp - stack_columns(w * rp for w in angular; n = length(p)))
end

"""
    RigidVelocity(linear, angular, scale = 0)

The velocity of a moving body: the velocity field `v(x) = a + Ω x + λ x`. `linear` is the velocity of the point at the origin, `angular` the
skew-symmetric matrix Ω and `scale` the relative rate λ of the lengths. In three dimensions the field with λ = 0 is a screw. See
[`velocity_at`](@ref), [`angular_speed`](@ref), [`angular_velocity`](@ref), [`pitch`](@ref), [`axis_point`](@ref) and [`in_body`](@ref).
"""
struct RigidVelocity
    linear::Vector{Float64}
    angular::Matrix{Float64}
    scale::Float64
    RigidVelocity(a, w, scale = 0.0) =
        size(w) == (length(a), length(a)) ? new(a, w, scale) : throw(DimensionMismatch("The angular part needs the size of the linear part."))
end
"""The velocity of the point of a body that is at the position x now."""
velocity_at(v::RigidVelocity, x) = v.linear + v.angular * x + v.scale * x
"""`√(½ Σ Ωᵢⱼ²)`, the usual angular speed in two and three dimensions."""
angular_speed(v::RigidVelocity) = norm(v.angular) / sqrt(2)
"""The vector ω with `Ω x = ω × x`, in three dimensions."""
angular_velocity(v::RigidVelocity) = length(v.linear) == 3 ? [v.angular[3, 2], v.angular[1, 3], v.angular[2, 1]] :
    throw(DimensionMismatch("This quantity is defined in three dimensions only."))
"""The advance along the screw axis for each radian. It is infinite for a translation."""
function pitch(v::RigidVelocity)
    w = angular_velocity(v)
    s = dot(w, w)
    return s > 0 ? dot(w, v.linear) / s : any(!iszero, v.linear) ? Inf : 0.0
end
"""The point of the screw axis nearest to the origin."""
function axis_point(v::RigidVelocity)
    w = angular_velocity(v)
    s = dot(w, w)
    s > 0 || throw(ArgumentError("A translation has no screw axis at a finite position."))
    return cross(w, v.linear) / s
end
"""
    in_body(velocity, motion)

The same velocity in the coordinates of the body, whose position is a [`EuclideanMotion`](@ref).
"""
in_body(v::RigidVelocity, m::EuclideanMotion) =
    RigidVelocity(m.rotation' * velocity_at(v, m.translation) / m.scaling_factor, m.rotation' * v.angular * m.rotation, v.scale)

# ------------------------------------------------------------------------------------------- rotations and planes

wedge_matrix(a, b) = a * b' - b * a'
# The rotation by θ in the plane of u and v, from u towards v, and its angular rates R' = Ω R
function rotation_rates_in_plane(u, du, v, dv, θ, dθ, tolerance = 0.0)
    b = wedge_matrix(v, u)
    size = norm(b) / sqrt(2)
    size > tolerance || throw(ArgumentError("The vectors must span a plane."))
    j = b / size
    s, versed = sin(θ), 2sin(θ / 2)^2
    r = I + s * j + versed * (j * j)
    rates = map(eachindex(dθ)) do k
        dj = (wedge_matrix(dv[:, k], u) + wedge_matrix(v, du[:, k])) / size
        dj -= dot(dj, j) / 2 * j
        # The part of dR that moves the angle is θ'·J·R, so only the rate of the plane goes through Rᵀ.
        w = (s * dj + versed * (dj * j + j * dj)) * r'
        dθ[k] * j + (w - w') / 2
    end
    return Matrix(r), rates
end
function unit_rates(a, da, tolerance = 0.0)
    size = norm(a)
    size > tolerance || throw(ArgumentError("A direction must not be zero."))
    d, dd = a / size, da / size
    return d, dd - d * (d' * dd)
end
cross_matrix(w) = [0.0 -w[3] w[2]; w[3] 0.0 -w[1]; -w[2] w[1] 0.0]
# The right-handed rotation about an axis in three dimensions, and its angular rates
function rotation_rates_about_axis(axis, daxis, θ, dθ, tolerance)
    length(axis) == 3 || throw(DimensionMismatch("An axis needs three dimensions."))
    d, dd = unit_rates(axis, daxis, tolerance)
    s, versed = sin(θ), 2sin(θ / 2)^2
    k = cross_matrix(d)
    return I + s * k + versed * (k * k), [cross_matrix(dθ[i] * d + s * dd[:, i] + versed * cross(d, dd[:, i])) for i in eachindex(dθ)]
end
# The reflection in the plane n·x = δ: its matrix, its translation part and its velocity field
function plane_reflection(normal, dnormal, δ, dδ)
    n, dn = unit_rates(normal, dnormal)
    size = norm(normal)
    d = δ / size
    dd = dδ / size - d * (dnormal' * n / size)
    return I - 2n * n', 2d * n, VelocityField(length(n), length(dδ); linear = 2 * (n * dd' - d * dn), angular = [2wedge_matrix(dn[:, k], n) for k in eachindex(dδ)])
end
# The field of the motion x -> R (M₁ x) + t, where the second motion has the rotation R and the translation t
function compose_fields(second::VelocityField, r, t, first::VelocityField)
    w = [r * a * r' for a in first.angular]
    n, p = size(first.linear)
    return VelocityField(n, p; linear = second.linear + r * first.linear - stack_columns(a * t for a in w; n), angular = second.angular + w)
end

# ------------------------------------------------------------------------------------------- groups of transformations

const TRANSFORMATION_GROUPS = (:translation, :rotation, :rigid, :similarity, :conformal)

"""The velocity fields of the generators of a group: translations, rotations, scaling, special conformal maps, as far as the group has them."""
function group_fields(group::Symbol, n::Integer)
    group in TRANSFORMATION_GROUPS || throw(ArgumentError("the group must be one of $(join(TRANSFORMATION_GROUPS, ", "))"))
    pairs = group === :translation ? Tuple{Int,Int}[] : [(i, j) for i in 1:n for j in i+1:n]
    shifts = group === :rotation ? 0 : n
    scales, specials = group in (:similarity, :conformal) ? 1 : 0, group === :conformal ? n : 0
    p = shifts + length(pairs) + scales + specials
    linear, special = zeros(n, p), zeros(n, p)
    angular, scale = [zeros(n, n) for _ in 1:p], zeros(p)
    foreach(i -> linear[i, i] = 1, 1:shifts)
    for (row, (i, j)) in enumerate(pairs)
        angular[shifts+row][i, j], angular[shifts+row][j, i] = -1, 1
    end
    scales == 1 && (scale[shifts+length(pairs)+1] = 1)
    foreach(i -> special[i, p-n+i] = 1, 1:specials)
    return VelocityField(linear, angular, scale, special)
end
# The field of a step d in the generators f
combined(f::VelocityField, d) =
    VelocityField(reshape(f.linear * d, :, 1), [sum(d[k] * f.angular[k] for k in eachindex(d))], [dot(f.scale, d)], reshape(f.special * d, :, 1))
