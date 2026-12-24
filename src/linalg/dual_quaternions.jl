# Dual quaternions for rigid motions, points, lines and planes of 3D space.

"""A dual number `real + ε dual`."""
struct DualNumber
    real::Float64
    dual::Float64
end

"""
The rotation by `angle` about the line through `point` with the direction `axis`, with the translation `pitch · angle` along it. A pure
translation has the angle 0, an infinite pitch and its length in `distance`.
"""
struct ScrewParameters
    axis::Vector{Float64}
    angle::Float64
    pitch::Float64
    point::Vector{Float64}
    distance::Float64
end

"""
    DualQuaternion(real, dual = zero)

`real + ε dual` with two quaternions.

| Object | Real part | Dual part |
|:-------|:----------|:----------|
| motion | unit quaternion | `½ t · real` |
| point | weight w | w · position (imaginary) |
| line | direction v | moment `m = p × v` (Plücker coordinates) |
| plane `n·x + d = 0` | normal n | d (real) |

In motions, the real part has the usual sign `(cos θ/2, +sin θ/2 · n)`, the conjugate of the convention of [`Quaternion`](@ref), so
`a * b` applies b first. A motion M is applied with [`transform_points`](@ref), [`transform_vectors`](@ref), [`transform_point`](@ref),
[`transform_line`](@ref) and [`transform_plane`](@ref).

Factories: [`motion`](@ref), [`translation`](@ref), [`screw`](@ref), [`dual_point`](@ref), [`dual_line`](@ref), [`line_through`](@ref),
[`dual_plane`](@ref) and [`from_matrix`](@ref). `one(DualQuaternion)` is the motion that moves nothing.
"""
struct DualQuaternion
    real::Quaternion
    dual::Quaternion
end
DualQuaternion(real::Quaternion) = DualQuaternion(real, zero(Quaternion))
Base.one(::Type{DualQuaternion}) = DualQuaternion(one(Quaternion))
Base.zero(::Type{DualQuaternion}) = DualQuaternion(zero(Quaternion))
Base.broadcastable(q::DualQuaternion) = Ref(q)

# ----------------------------------------------------------------------------------------------------- creation

"""
    dual_point(x, w = 1)

The point `x / w`: like in homogeneous coordinates, the position is not multiplied by the weight.
"""
dual_point(x, w::Real = 1.0) = DualQuaternion(Quaternion(w), Quaternion(0.0, x))
"""
    dual_line(v, m)

The line with the Plücker coordinates v (direction) and m (moment), which must be orthogonal.
"""
function dual_line(direction, moment)
    v, m = vec3(direction), vec3(moment)
    abs(dot(v, m)) <= 1e-9norm(v) * norm(m) || throw(ArgumentError("The direction and the moment of a line must be orthogonal."))
    return DualQuaternion(Quaternion(0.0, v), Quaternion(0.0, m))
end
"""The line from the position p to the position q."""
line_through(p, q) = (a = vec3(p); d = vec3(q) - a; dual_line(d, cross(a, d)))
"""
    dual_plane(n, d)

The plane `{x : n·x + d = 0}`.
"""
dual_plane(normal, d::Real) = DualQuaternion(Quaternion(0.0, normal), Quaternion(d))

"""The motion `x -> x + t`."""
translation(t) = DualQuaternion(one(Quaternion), Quaternion(0.0, 0.5vec3(t)))
"""
    motion(t, q)

The motion `x -> q(x) + t` with a [`Quaternion`](@ref) q.
"""
function motion(t, rotation::Quaternion)
    r = conj(normalize(rotation))
    return DualQuaternion(r, Quaternion(0.0, 0.5vec3(t)) * r)
end
"""
    from_matrix(DualQuaternion, M)

The motion of a 4 × 4 rigid transformation that acts on column vectors.
"""
function from_matrix(::Type{DualQuaternion}, m::AbstractMatrix{<:Real})
    size(m) == (4, 4) || throw(DimensionMismatch("A 4 × 4 matrix is required."))
    return motion(m[1:3, 4], from_matrix(Quaternion, m[1:3, 1:3]))
end
"""
    screw(axis, θ, pitch = 0, point = (0, 0, 0))

The rotation about a line with the translation `pitch · θ` along it.
"""
function screw(axis, θ::Real, pitch::Real = 0.0, point = (0.0, 0.0, 0.0))
    n = unit3(axis)
    m = cross(vec3(point), n)
    s, c = sincos(θ / 2)
    d = pitch * θ / 2
    return DualQuaternion(Quaternion(c, s * n), Quaternion(-d * s, d * c * n + s * m))
end

# ------------------------------------------------------------------------------------------------------ algebra

Base.:-(q::DualQuaternion) = DualQuaternion(-q.real, -q.dual)
Base.:+(a::DualQuaternion, b::DualQuaternion) = DualQuaternion(a.real + b.real, a.dual + b.dual)
Base.:-(a::DualQuaternion, b::DualQuaternion) = DualQuaternion(a.real - b.real, a.dual - b.dual)
Base.:*(a::DualQuaternion, b::DualQuaternion) = DualQuaternion(a.real * b.real, a.real * b.dual + a.dual * b.real)
Base.:*(q::DualQuaternion, s::DualNumber) = DualQuaternion(q.real * s.real, q.real * s.dual + q.dual * s.real)
Base.:*(s::DualNumber, q::DualQuaternion) = q * s
Base.:*(q::DualQuaternion, s::Real) = DualQuaternion(q.real * s, q.dual * s)
Base.:*(s::Real, q::DualQuaternion) = q * s

"""The two parts of a dual quaternion exchanged (the "dual" of the C# library)."""
swapped(q::DualQuaternion) = DualQuaternion(q.dual, q.real)
"""Both quaternion parts conjugated: the inverse of a unit motion."""
Base.conj(q::DualQuaternion) = DualQuaternion(conj(q.real), conj(q.dual))
"""The dual part negated."""
dual_conjugate(q::DualQuaternion) = DualQuaternion(q.real, -q.dual)
"""Both conjugations together: `conj` and [`dual_conjugate`](@ref)."""
combined_conjugate(q::DualQuaternion) = DualQuaternion(conj(q.real), -conj(q.dual))

"""
    norm(q::DualQuaternion)

The norm as a [`DualNumber`](@ref).
"""
function LinearAlgebra.norm(q::DualQuaternion)
    r = norm(q.real)
    return r == 0 ? DualNumber(0.0, 0.0) : DualNumber(r, dot(q.real, q.dual) / r)
end
"""
    scalar_product(a::DualQuaternion, b::DualQuaternion)

The scalar product as a [`DualNumber`](@ref).
"""
scalar_product(a::DualQuaternion, b::DualQuaternion) = DualNumber(dot(a.real, b.real), dot(a.real, b.dual) + dot(a.dual, b.real))
"""The dual cross product of two lines: the vector part of the product."""
function screw_product(a::DualQuaternion, b::DualQuaternion)
    p = a * b
    return DualQuaternion(Quaternion(0.0, vector_part(p.real)), Quaternion(0.0, vector_part(p.dual)))
end
function Base.inv(q::DualQuaternion)
    r = inv(q.real)
    return DualQuaternion(r, -(r * q.dual * r))
end
function nonzero_real_norm(q::DualQuaternion, what::AbstractString)
    n = norm(q.real)
    n == 0 && throw(GeometryError("The $what is zero."))
    return n
end
"""
    normalize(q::DualQuaternion)

The dual quaternion with a unit real part, and the dual part made orthogonal to it.
"""
function LinearAlgebra.normalize(q::DualQuaternion)
    n = nonzero_real_norm(q, "real part")
    r, d = q.real * (1 / n), q.dual * (1 / n)
    return DualQuaternion(r, d - r * dot(r, d))
end
"""A line with a unit direction, or a plane with a unit normal."""
normalized_flat(q::DualQuaternion) = q * (1 / nonzero_real_norm(q, "direction or normal"))

"""
    log(q::DualQuaternion)

The logarithm of a motion (two pure quaternions), for the rotation by at most π.
"""
function Base.log(q::DualQuaternion)
    q = normalize(q)
    q.real.w < 0 && (q = -q)
    r, d, c = vector_part(q.real), vector_part(q.dual), q.real.w
    s = norm(r)
    h = atan(s, c)
    scale = s == 0 ? 1.0 : h / s
    # (1 − h cot h) / sin² h; the closed form cancels for small angles
    factor = h < 0.1 ? scale^2 * evalpoly(h^2, (1 / 3, 1 / 45, 2 / 945, 1 / 4725, 2 / 93555)) : (1 - scale * c) / s^2
    return DualQuaternion(Quaternion(0.0, scale * r), Quaternion(0.0, scale * d - q.dual.w * factor * r))
end
"""
    exp(q::DualQuaternion)

The exponential of a pure dual quaternion.
"""
function Base.exp(q::DualQuaternion)
    a, b = vector_part(q.real), vector_part(q.dual)
    h = norm(a)
    sinc = unnormalized_sinc(h)
    factor = h < 0.1 ? evalpoly(h^2, (-1 / 3, 1 / 30, -1 / 840, 1 / 45360)) : (cos(h) - sinc) / h^2
    ab = dot(a, b)
    return DualQuaternion(Quaternion(cos(h), sinc * a), Quaternion(-ab * sinc, sinc * b + ab * factor * a))
end
"""
    q ^ t

`exp(t log(q))`: the fraction t of the screw motion q.
"""
Base.:^(q::DualQuaternion, t::Real) = exp(log(q) * t)
Base.:^(q::DualQuaternion, t::Integer) = exp(log(q) * t)

# ------------------------------------------------------------------------------------------------------ motions

"""
    is_motion(q, tolerance = 1e-12)

True for a unit real part and a dual part orthogonal to it.
"""
is_motion(q::DualQuaternion, tolerance::Real = DEFAULT_TOLERANCE) =
    abs(norm(q.real) - 1) <= tolerance && abs(dot(q.real, q.dual)) <= tolerance
"""The rotation of a motion, in the convention of [`Quaternion`](@ref)."""
rotation_part(q::DualQuaternion) = conj(normalize(q.real))
"""The translation t of the motion `x -> R x + t`."""
function translation_vector(q::DualQuaternion)
    n = norm(q.real)
    return vector_part(q.dual * (2 / n) * (conj(q.real) * (1 / n)))
end
"""
    to_matrix(q::DualQuaternion)

The 4 × 4 matrix of a motion, which acts on column vectors.
"""
to_matrix(q::DualQuaternion) = [to_matrix(rotation_part(q)) translation_vector(q); 0.0 0.0 0.0 1.0]

"""
    transform_points(motion, x)

Moves a position or the columns of a matrix.
"""
transform_points(q::DualQuaternion, x::AbstractVecOrMat{<:Real}) = rotation_part(q)(x) .+ translation_vector(q)
"""
    transform_vectors(motion, v)

Rotates a free vector or the columns of a matrix.
"""
transform_vectors(q::DualQuaternion, v::AbstractVecOrMat{<:Real}) = rotation_part(q)(v)
"""Moves a line."""
transform_line(q::DualQuaternion, line::DualQuaternion) = q * line * conj(q)
"""Moves a plane."""
transform_plane(q::DualQuaternion, plane::DualQuaternion) = q * plane * combined_conjugate(q)
"""Moves a point given as a dual quaternion."""
transform_point(q::DualQuaternion, point::DualQuaternion) = q * point * combined_conjugate(q)

"""The [`ScrewParameters`](@ref) of a motion, with an angle in [0, π] and the point of the axis nearest to the origin."""
function screw_parameters(q::DualQuaternion)
    q.real.w < 0 && (q = -q)
    t, r = translation_vector(q), normalize(q.real)
    s = norm(vector_part(r))
    θ = 2atan(s, r.w)
    if θ < DEFAULT_TOLERANCE
        length = norm(t)
        return ScrewParameters(length > 0 ? t / length : zeros(3), 0.0, length > 0 ? Inf : 0.0, zeros(3), length)
    end
    n = vector_part(r) / s
    along = dot(n, t)
    across = t - along * n
    return ScrewParameters(n, θ, along / θ, 0.5 * (across + cross(n, across) * (r.w / s)), along)
end

"""
    blend(motions, weights)

The normalized weighted sum of motions. The signs are chosen so that all real parts agree.
"""
function blend(motions, weights)
    length(motions) == length(weights) || throw(DimensionMismatch("Motions and weights must have the same length."))
    total = foldl(zip(motions, weights); init = zero(DualQuaternion)) do sum, (q, w)
        sum + (dot(sum.real, q.real) >= 0 ? q : -q) * w
    end
    return normalize(total)
end
"""
    lerp(a::DualQuaternion, b::DualQuaternion, t)

Normalized linear interpolation (dual linear blending of two motions).
"""
lerp(a::DualQuaternion, b::DualQuaternion, t::Real) = blend([a, b], [1 - t, t])
"""
    sclerp(a, b, t)

Screw interpolation: constant-speed motion along the screw from a to b.
"""
sclerp(a::DualQuaternion, b::DualQuaternion, t::Real) = normalize(a * (conj(a) * b)^Float64(t))

# ------------------------------------------------------------------------------------ points, lines and planes

"""Reflects a point in a plane."""
reflect_point(plane::DualQuaternion, p::DualQuaternion) = (n = normalized_flat(plane); -(n * conj(p) * n))
"""Reflects the plane q in a plane."""
reflect_plane(plane::DualQuaternion, q::DualQuaternion) = (n = normalized_flat(plane); -(n * conj(q) * n))
"""Reflects a line in a plane."""
reflect_line(plane::DualQuaternion, line::DualQuaternion) = (n = normalized_flat(plane); n * combined_conjugate(line) * conj(n))
"""The position of a point."""
function Base.position(p::DualQuaternion)
    p.real.w == 0 && throw(GeometryError("A point at infinity has no position."))
    return vector_part(p.dual) / p.real.w
end

"""The line through two weighted points."""
function join_points(p::DualQuaternion, q::DualQuaternion)
    a, b = vector_part(p.dual), vector_part(q.dual)
    return dual_line(b * p.real.w - a * q.real.w, cross(a, b))
end
"""The plane that contains a line and a point."""
function join_line_point(line::DualQuaternion, p::DualQuaternion)
    v, m, x = vector_part(line.real), vector_part(line.dual), vector_part(p.dual)
    return dual_plane(cross(v, x) + m * p.real.w, -dot(m, x))
end
"""The line in which two planes meet."""
function meet_planes(a::DualQuaternion, b::DualQuaternion)
    n1, n2 = vector_part(a.real), vector_part(b.real)
    return dual_line(cross(n1, n2), n2 * a.dual.w - n1 * b.dual.w)
end
"""The point in which a line meets a plane."""
function meet_line_plane(line::DualQuaternion, plane::DualQuaternion)
    v, m, n = vector_part(line.real), vector_part(line.dual), vector_part(plane.real)
    w = dot(v, n)
    abs(w) > DEFAULT_TOLERANCE * norm(v) * norm(n) || throw(GeometryError("The line and the plane are parallel and do not intersect."))
    return dual_point(cross(n, m) - v * plane.dual.w, w)
end
"""The line through a point orthogonal to a plane."""
function perpendicular_line(p::DualQuaternion, plane::DualQuaternion)
    n = vector_part(plane.real)
    return dual_line(n * p.real.w, cross(vector_part(p.dual), n))
end
"""The plane through a point orthogonal to a line."""
function perpendicular_plane(p::DualQuaternion, line::DualQuaternion)
    v = vector_part(line.real)
    return dual_plane(v * p.real.w, -dot(v, vector_part(p.dual)))
end
"""The point of a line or a plane nearest to the origin."""
function closest_point_to_origin(flat::DualQuaternion)
    n, m = vector_part(flat.real), vector_part(flat.dual)
    is_line = any(!iszero, m) || flat.dual.w == 0
    return dual_point(is_line ? cross(n, m) : -flat.dual.w * n, dot(n, n))
end
"""The distance of two points."""
distance_point_point(p::DualQuaternion, q::DualQuaternion) = norm(position(p) - position(q))
"""The distance of a point from a line."""
function distance_point_line(p::DualQuaternion, line::DualQuaternion)
    v = vector_part(line.real)
    return norm(cross(position(p), v) - vector_part(line.dual)) / norm(v)
end
"""The distance of a point from a plane."""
function distance_point_plane(p::DualQuaternion, plane::DualQuaternion)
    n = vector_part(plane.real)
    return abs(dot(n, position(p)) + plane.dual.w) / norm(n)
end
"""The distance of two lines, also of parallel ones."""
function distance_line_line(a::DualQuaternion, b::DualQuaternion)
    a, b = normalized_flat(a), normalized_flat(b)
    v1, v2, m1, m2 = vector_part(a.real), vector_part(b.real), vector_part(a.dual), vector_part(b.dual)
    sine = norm(cross(v1, v2))
    sine > DEFAULT_TOLERANCE && return abs(dot(v1, m2) + dot(v2, m1)) / sine
    return norm(m1 - m2 * copysign(1.0, dot(v1, v2)))
end
