# Quaternions as rotors of 3D space.

const DEFAULT_TOLERANCE = 1e-12

function vec3(v)
    x = as_vector(v)
    length(x) == 3 || throw(DimensionMismatch("A vector with 3 coordinates is required."))
    return x
end
function unit3(v, what::AbstractString = "axis")
    x = vec3(v)
    size = norm(x)
    size == 0 && throw(ArgumentError("The $what must not be zero."))
    return x / size
end

"""
    Quaternion(w, x = 0, y = 0, z = 0)

`w + x i + y j + z k`. The rotation by θ about the unit axis n (right-hand rule) is `(cos θ/2, −sin θ/2 · n)`: the imaginary part is the
bivector part of a rotor of geometric algebra. This is the convention of the C# library, so stored components can be exchanged.

With this convention the product `a * b` rotates by a first and then by b, which is what [`then`](@ref)`(a, b)` says in words. (The real
parts of a [`DualQuaternion`](@ref) compose the other way round.) `q(v)` rotates a vector or the columns of a matrix.

Factories: [`from_axis_angle`](@ref), [`from_rotation_vector`](@ref), [`from_matrix`](@ref), [`from_yaw_pitch_roll`](@ref) and
[`from_two_vectors`](@ref). `one(Quaternion)` and `zero(Quaternion)` are the constants 1 and 0.
"""
struct Quaternion
    w::Float64
    x::Float64
    y::Float64
    z::Float64
end
Quaternion(w::Real, x::Real = 0.0) = Quaternion(w, x, 0.0, 0.0)
"""
    Quaternion(w, v)

The quaternion with the real part w and the imaginary part v (three coordinates).
"""
Quaternion(w::Real, v::Union{AbstractVector{<:Real},Tuple}) = Quaternion(w, vec3(v)...)
Base.one(::Type{Quaternion}) = Quaternion(1.0)
Base.zero(::Type{Quaternion}) = Quaternion(0.0)
Base.broadcastable(q::Quaternion) = Ref(q)

# ----------------------------------------------------------------------------------------------------- creation

"""
    from_axis_angle(Quaternion, axis, θ)

The right-handed rotation by θ radians about an axis.
"""
from_axis_angle(::Type{Quaternion}, axis, θ::Real) = Quaternion(cos(θ / 2), -sin(θ / 2) * unit3(axis))

"""
    from_rotation_vector(Quaternion, v)

The rotation about v by its length in radians.
"""
function from_rotation_vector(::Type{Quaternion}, v)
    x = vec3(v)
    half = norm(x) / 2
    return Quaternion(cos(half), -0.5unnormalized_sinc(half) * x)
end

"""
    from_matrix(Quaternion, M)

The quaternion with w ≥ 0 of a 3 × 3 rotation matrix.
"""
function from_matrix(::Type{Quaternion}, m::AbstractMatrix{<:Real})
    size(m) == (3, 3) || throw(DimensionMismatch("A 3 × 3 matrix is required."))
    t = tr(m)
    # The largest of the four components is found first, so that nothing is divided by a small number (Shepperd's method).
    k = argmax([t, m[1, 1], m[2, 2], m[3, 3]])
    if k == 1
        q = [1 + t, m[2, 3] - m[3, 2], m[3, 1] - m[1, 3], m[1, 2] - m[2, 1]]
    else
        i = k - 1
        j, l = mod1(i + 1, 3), mod1(i + 2, 3)
        q = zeros(4)
        q[1] = m[j, l] - m[l, j]
        q[1+i] = 1 + m[i, i] - m[j, j] - m[l, l]
        q[1+j] = m[i, j] + m[j, i]
        q[1+l] = m[i, l] + m[l, i]
    end
    q ./= norm(q)
    return q[1] < 0 ? Quaternion((-q)...) : Quaternion(q...)
end

"""
    from_yaw_pitch_roll(Quaternion, yaw, pitch, roll)

Roll about z first, then pitch about x, then yaw about y.
"""
from_yaw_pitch_roll(::Type{Quaternion}, yaw::Real, pitch::Real, roll::Real) =
    then(from_axis_angle(Quaternion, (0, 0, 1), roll), from_axis_angle(Quaternion, (1, 0, 0), pitch),
         from_axis_angle(Quaternion, (0, 1, 0), yaw))

"""
    from_two_vectors(Quaternion, source, target)

The shortest rotation from the direction of `source` to that of `target`. (NuGApy calls this `Quaternion.between`.) Opposite vectors are
rotated by a half-turn about an axis orthogonal to `source`.
"""
function from_two_vectors(::Type{Quaternion}, source, target)
    a, b = unit3(source, "source vector"), unit3(target, "target vector")
    # The half-angle comes from the two diagonals of the rhombus, which is accurate for nearly equal and nearly opposite vectors.
    plus, minus = norm(a + b), norm(b - a)
    n = cross(a, plus >= minus ? b - a : b + a)
    norm(n) == 0 && (n = cross(a, eye(3)[:, argmin(abs.(a))]))
    h = hypot(plus, minus)
    return Quaternion(plus / h, -minus / (h * norm(n)) * n)
end

# --------------------------------------------------------------------------------------- components and algebra

"""The imaginary part (x, y, z) of a quaternion as a vector."""
vector_part(q::Quaternion) = [q.x, q.y, q.z]
Base.Vector(q::Quaternion) = [q.w, q.x, q.y, q.z]
LinearAlgebra.dot(a::Quaternion, b::Quaternion) = a.w * b.w + a.x * b.x + a.y * b.y + a.z * b.z
LinearAlgebra.norm(q::Quaternion) = hypot(q.w, q.x, q.y, q.z)
Base.isapprox(a::Quaternion, b::Quaternion; atol::Real = DEFAULT_TOLERANCE) = norm(a - b) <= atol
"""
    is_same_rotation(a, b, tolerance = 1e-12)

True if two quaternions are the same rotation; q and −q are.
"""
function is_same_rotation(a::Quaternion, b::Quaternion, tolerance::Real = DEFAULT_TOLERANCE)
    p, q = normalize(a), normalize(b)
    return min(norm(p - q), norm(p + q)) <= tolerance
end

Base.:-(q::Quaternion) = Quaternion(-q.w, -q.x, -q.y, -q.z)
Base.:+(a::Quaternion, b::Quaternion) = Quaternion(a.w + b.w, a.x + b.x, a.y + b.y, a.z + b.z)
Base.:-(a::Quaternion, b::Quaternion) = Quaternion(a.w - b.w, a.x - b.x, a.y - b.y, a.z - b.z)
Base.:*(q::Quaternion, s::Real) = Quaternion(q.w * s, q.x * s, q.y * s, q.z * s)
Base.:*(s::Real, q::Quaternion) = q * s
Base.:/(q::Quaternion, s::Real) = q * (1 / s)
Base.:*(p::Quaternion, q::Quaternion) = Quaternion(  # Hamilton product
    p.w * q.w - p.x * q.x - p.y * q.y - p.z * q.z, p.w * q.x + p.x * q.w + p.y * q.z - p.z * q.y,
    p.w * q.y - p.x * q.z + p.y * q.w + p.z * q.x, p.w * q.z + p.x * q.y - p.y * q.x + p.z * q.w)
Base.:/(p::Quaternion, q::Quaternion) = p * inv(q)
"""`w − x i − y j − z k`."""
Base.conj(q::Quaternion) = Quaternion(q.w, -q.x, -q.y, -q.z)
function Base.inv(q::Quaternion)
    n = norm(q)
    n == 0 && throw(GeometryError("The zero quaternion has no inverse."))
    return conj(q) * (1 / n) * (1 / n)
end
function LinearAlgebra.normalize(q::Quaternion)
    n = norm(q)
    n == 0 && throw(GeometryError("The zero quaternion cannot be normalized."))
    return q * (1 / n)
end

# ---------------------------------------------------------------------------------------------------- rotations

"""
    to_matrix(q)

The 3 × 3 rotation matrix. The quaternion need not be normalized.
"""
function to_matrix(q::Quaternion)
    w, x, y, z = Vector(normalize(q))
    return [1-2*(y*y+z*z) 2*(x*y+w*z) 2*(x*z-w*y)
            2*(x*y-w*z) 1-2*(x*x+z*z) 2*(y*z+w*x)
            2*(x*z+w*y) 2*(y*z-w*x) 1-2*(x*x+y*y)]
end
(q::Quaternion)(v::AbstractVecOrMat{<:Real}) = to_matrix(q) * v
"""
    rotate(q, v)

The rotation of a vector or of the columns of a matrix, the same as `q(v)`.
"""
rotate(q::Quaternion, v::AbstractVecOrMat{<:Real}) = q(v)
"""
    then(q, others...)

The rotation q followed by the others in order.
"""
then(q::Quaternion, others::Quaternion...) = foldl(*, others; init = q)

"""
    angle_and_axis(q) -> (θ, n)

The angle in [0, 2π] and the unit axis. The identity gives the angle 0 and the axis (1, 1, 1)/√3.
"""
function angle_and_axis(q::Quaternion)
    v = -vector_part(q)
    s = norm(v)
    s == 0 && return 0.0, fill(1 / sqrt(3), 3)
    return 2atan(s, q.w), v / s
end
"""The axis times the angle in radians, for the equivalent rotation by at most π."""
function to_rotation_vector(q::Quaternion)
    θ, n = angle_and_axis(q.w >= 0 ? q : -q)
    return θ * n
end

"""
    lerp(a, b, t)

Normalized linear interpolation along the shorter arc.
"""
lerp(a::Quaternion, b::Quaternion, t::Real) = normalize(a * (1 - t) + b * (dot(a, b) >= 0 ? t : -t))
"""
    slerp(a::Quaternion, b::Quaternion, t)

Interpolation of two unit quaternions at constant speed along the shorter arc.
"""
function slerp(a::Quaternion, b::Quaternion, t::Real)
    c = dot(a, b)
    c < 0 && ((b, c) = (-b, -c))
    # The difference is exact for close quaternions, so the orthogonal part keeps its accuracy.
    p = b - a
    p -= a * dot(p, a)
    s = norm(p)
    s == 0 && return a
    θ = t * atan(s, c)
    return normalize(a * cos(θ) + p * (sin(θ) / s))
end

"""
    to_multivector(q, ga = euclidean(GeometricAlgebra, 3))

The rotor `w + z e₁₂ + x e₂₃ + y e₃₁` of a Euclidean algebra. For a unit quaternion, `R v ~R` with this rotor is `q(v)`.
"""
to_multivector(q::Quaternion, ga::GeometricAlgebra = NuGA.euclidean(GeometricAlgebra, 3)) =
    multivector(ga, [Int[] => q.w, [1, 2] => q.z, [2, 3] => q.x, [3, 1] => q.y])
