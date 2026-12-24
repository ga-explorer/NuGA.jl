# Rotations, reflections and directional scalings of ℝⁿ stored by their planes and directions.
#
# Orthogonal matrices are factored through the kernel type OrthogonalMatrixDecomposition, any other square matrix through its
# singular value decomposition.

"""
    DirectedMap

Base type of [`PlanarRotation`](@ref), [`DirectionalScaling`](@ref) and [`DirectedMapSequence`](@ref). A map f is applied with `f(x)` to a
vector or to the columns of a matrix. Applying it costs O(n) for each vector instead of the O(n²) of a matrix.
[`to_matrix`](@ref), `inv`, [`then`](@ref) and [`swaps_handedness`](@ref) work for every map.
"""
abstract type DirectedMap end
Base.broadcastable(f::DirectedMap) = Ref(f)

function unit(v, what::AbstractString = "direction")
    x = as_vector(v)
    scale = NuGA.max_abs(x)
    scale > 0 && isfinite(scale) || throw(ArgumentError("The $what must be finite and not zero."))
    x = x / scale
    return x / norm(x)
end

# The unit component of v orthogonal to the unit vector u, or nothing if it is lost in rounding errors
function orthogonal_unit(u::Vector{Float64}, v::Vector{Float64})
    r = v - dot(u, v) * u
    size = norm(r)
    size <= 4e-16norm(v) && return nothing
    r /= size
    r -= dot(u, r) * u
    return r / norm(r)
end

"""The angle in [0, π] of two vectors, accurate also near 0 and π."""
function angle_between(u, v)
    a, b = unit(u, "vector"), unit(v, "vector")
    return 2atan(norm(a - b), norm(a + b))
end

"""
    half_angle(cos θ, sin θ) -> (cos θ/2, sin θ/2)

For θ in [0, 2π), without cancellation.
"""
function half_angle(c::Real, s::Real)
    if c >= 0
        h = sqrt(0.5 * (1 + c))
        s < 0 && (h = -h)
        return h, s / 2h
    end
    h = sqrt(0.5 * (1 - c))
    return s / 2h, h
end

"""
    to_matrix(f)

The matrix of a map.
"""
to_matrix(f::DirectedMap) = f(eye(dimensions(f)))
Base.Matrix(f::DirectedMap) = to_matrix(f)
get_inverse(f::DirectedMap) = inv(f)

"""
    then(f, others...)

The map f followed by the others in order.
"""
then(f::DirectedMap, others::DirectedMap...) = DirectedMapSequence(dimensions(f), [f, others...])
Base.:∘(f::DirectedMap, g::DirectedMap) = then(g, f)

# ---------------------------------------------------------------------------------------------------- rotations

"""
    PlanarRotation(u, v, angle)

The rotation in the plane of the orthonormal vectors u and v that turns u towards v. The vectors are not checked; see
[`from_spanning_vectors`](@ref) and [`from_axes`](@ref) for other data.
"""
struct PlanarRotation <: DirectedMap
    u::Vector{Float64}
    v::Vector{Float64}
    angle::Float64
end

"""
    from_spanning_vectors(PlanarRotation, a, b, angle = nothing)

The rotation in the plane of a and b, from a towards b, by default by the angle between them, so that a turns into b. Opposite vectors
turn by π in an arbitrary plane through a, and parallel vectors give the identity.
"""
function from_spanning_vectors(::Type{PlanarRotation}, a, b, angle::Union{Nothing,Real} = nothing)
    u, w = unit(a, "source vector"), unit(b, "target vector")
    length(u) == length(w) || throw(DimensionMismatch("The vectors must have the same length."))
    v = orthogonal_unit(u, w)
    v === nothing && (v = orthogonal_unit(u, eye(length(u))[:, argmin(abs.(u))]))
    v === nothing && throw(ArgumentError("A rotation needs at least two dimensions."))
    return PlanarRotation(u, v, something(angle, angle_between(u, w)))
end

"""
    from_axes(PlanarRotation, n, i, j, angle)

The rotation in the coordinate plane `(eᵢ, eⱼ)` of ℝⁿ (a Givens rotation).
"""
function from_axes(::Type{PlanarRotation}, n::Integer, i::Integer, j::Integer, angle::Real)
    i != j || throw(ArgumentError("The axes must be different."))
    e = eye(n)
    return PlanarRotation(e[:, i], e[:, j], angle)
end

dimensions(r::PlanarRotation) = length(r.u)
"""True if the determinant of a map is negative."""
swaps_handedness(::PlanarRotation) = false
Base.inv(r::PlanarRotation) = PlanarRotation(r.u, r.v, -r.angle)
"""The rotation in the same plane by another angle."""
with_angle(r::PlanarRotation, angle::Real) = PlanarRotation(r.u, r.v, angle)

function (r::PlanarRotation)(x::AbstractVecOrMat{<:Real})
    a, b = x' * r.u, x' * r.v
    s, versine = sin(r.angle), 2sin(r.angle / 2)^2  # 1 − cos without cancellation
    return x .+ r.u * (-versine .* a .- s .* b)' .+ r.v * (s .* a .- versine .* b)'
end
# x' * u is a number for a vector x.
function (r::PlanarRotation)(x::AbstractVector{<:Real})
    a, b = dot(x, r.u), dot(x, r.v)
    s, versine = sin(r.angle), 2sin(r.angle / 2)^2
    return x .+ (-versine * a - s * b) .* r.u .+ (s * a - versine * b) .* r.v
end

"""
    project(rotation, x)

The orthogonal projection of a vector or of columns on the plane of rotation.
"""
project(r::PlanarRotation, x::AbstractVecOrMat{<:Real}) = (p = [r.u r.v]; p * (p' * x))

"""
    reflections(rotation)

The two hyperplane reflections whose product is the rotation.
"""
function reflections(r::PlanarRotation)
    s, c = sincos(r.angle / 2)
    return DirectedMapSequence(dimensions(r), [HyperplaneReflection(r.u), HyperplaneReflection(c * r.u + s * r.v)])
end

"""
    interpolate_to(rotation, target, t)

Turns the plane and the angle of a rotation into those of `target` for t from 0 to 1.
"""
function interpolate_to(r::PlanarRotation, target::PlanarRotation, t::Real)
    first = from_spanning_vectors(PlanarRotation, r.u, target.u)
    second = from_spanning_vectors(PlanarRotation, first(r.v), target.v)
    # `second` keeps target.u only if its plane is orthogonal to that vector, which matters for opposite vectors.
    if abs(dot(second.v, target.u)) > 1e-12 && dimensions(r) > 2
        q = thin_qr([target.u second.u])[1]
        for i in sortperm(abs.(target.u) + abs.(target.v))
            e = eye(dimensions(r))[:, i]
            e -= q * (q' * e)
            norm(e) < 1e-3 && continue
            e -= q * (q' * e)
            second = PlanarRotation(second.u, e / norm(e), second.angle)
            break
        end
    end
    move(x) = with_angle(second, t * second.angle)(with_angle(first, t * first.angle)(x))
    u = unit(move(r.u))
    return PlanarRotation(u, orthogonal_unit(u, move(r.v)), (1 - t) * r.angle + t * target.angle)
end

# ------------------------------------------------------------------------------------- scalings and reflections

"""
    DirectionalScaling(direction, factor)

Multiplies the component along a direction by a factor and keeps the orthogonal complement. The factor −1 is a reflection; see
[`HyperplaneReflection`](@ref).
"""
struct DirectionalScaling <: DirectedMap
    direction::Vector{Float64}
    factor::Float64
    DirectionalScaling(direction, factor::Real) = new(unit(direction), factor)
end

"""
    HyperplaneReflection(normal)

The reflection in the hyperplane orthogonal to a vector: a [`DirectionalScaling`](@ref) by −1.
"""
HyperplaneReflection(normal) = DirectionalScaling(normal, -1.0)
"""True for a [`DirectionalScaling`](@ref) by −1."""
is_reflection(f::DirectedMap) = f isa DirectionalScaling && f.factor == -1

dimensions(f::DirectionalScaling) = length(f.direction)
swaps_handedness(f::DirectionalScaling) = f.factor < 0
function Base.inv(f::DirectionalScaling)
    f.factor == 0 && throw(GeometryError("A scaling by 0 has no inverse."))
    return DirectionalScaling(f.direction, 1 / f.factor)
end
(f::DirectionalScaling)(x::AbstractVector{<:Real}) = x .+ (f.factor - 1) * dot(x, f.direction) .* f.direction
(f::DirectionalScaling)(x::AbstractMatrix{<:Real}) = x .+ (f.factor - 1) .* f.direction .* (f.direction' * x)

# ---------------------------------------------------------------------------------------------------- sequences

"""
    DirectedMapSequence(n, maps)

Maps of ℝⁿ applied one after the other, in the order of the list. (NuGApy calls it `MapSequence`, the name of the sequences of maps on
multivectors.) [`rotations_of`](@ref), [`orthogonal_factors`](@ref), [`reflections_of`](@ref) and [`scalings_of`](@ref) factor a matrix.
"""
struct DirectedMapSequence <: DirectedMap
    dimensions::Int
    maps::Vector{DirectedMap}
    function DirectedMapSequence(n::Integer, maps = DirectedMap[])
        flat = DirectedMap[]
        for f in maps
            dimensions(f) == n || throw(DimensionMismatch("All maps must act on the same space."))
            f isa DirectedMapSequence ? append!(flat, f.maps) : push!(flat, f)
        end
        return new(n, flat)
    end
end
dimensions(s::DirectedMapSequence) = s.dimensions
Base.length(s::DirectedMapSequence) = length(s.maps)
Base.getindex(s::DirectedMapSequence, i::Integer) = s.maps[i]
Base.iterate(s::DirectedMapSequence, i...) = iterate(s.maps, i...)
Base.eltype(::Type{DirectedMapSequence}) = DirectedMap
Base.show(io::IO, s::DirectedMapSequence) = print(io, "DirectedMapSequence of ", length(s), " maps in ", s.dimensions, " dimensions")
swaps_handedness(s::DirectedMapSequence) = isodd(count(swaps_handedness, s.maps))
Base.inv(s::DirectedMapSequence) = DirectedMapSequence(s.dimensions, inv.(reverse(s.maps)))
(s::DirectedMapSequence)(x::AbstractVecOrMat{<:Real}) = foldl((y, f) -> f(y), s.maps; init = Float64.(x))

function decompose_orthogonal(m::AbstractMatrix{<:Real}, tolerance::Real)
    size(m, 1) == size(m, 2) && all(isfinite, m) && NuGA.max_abs(m' * m - I) <= tolerance ||
        throw(ArgumentError("The matrix is not orthogonal."))
    return OrthogonalMatrixDecomposition(m)
end
planar_rotations(d::OrthogonalMatrixDecomposition) = DirectedMap[PlanarRotation(p.u, p.v, plane_angle(p)) for p in d.planes]

"""
    rotations_of(M, tolerance = 1e-10)

A rotation matrix as rotations in mutually orthogonal planes.
"""
function rotations_of(m::AbstractMatrix{<:Real}, tolerance::Real = 1e-10)
    d = decompose_orthogonal(m, tolerance)
    d.reflection_normal === nothing || throw(ArgumentError("The matrix has the determinant −1, so it is not a rotation."))
    return DirectedMapSequence(size(m, 1), planar_rotations(d))
end

"""
    orthogonal_factors(M, tolerance = 1e-10)

An orthogonal matrix as rotations in orthogonal planes and at most one reflection.
"""
function orthogonal_factors(m::AbstractMatrix{<:Real}, tolerance::Real = 1e-10)
    d = decompose_orthogonal(m, tolerance)
    maps = planar_rotations(d)
    d.reflection_normal === nothing || push!(maps, HyperplaneReflection(d.reflection_normal))
    return DirectedMapSequence(size(m, 1), maps)
end

"""
    reflections_of(M, tolerance = 1e-10)

An orthogonal matrix as the smallest number of hyperplane reflections (theorem of Cartan and Dieudonné).
"""
reflections_of(m::AbstractMatrix{<:Real}, tolerance::Real = 1e-10) = to_reflections(orthogonal_factors(m, tolerance))

"""
    scalings_of(M)

Any square matrix as directional scalings. A symmetric matrix gives its eigenvalues and eigenvectors. Any other matrix is `R P` with P
symmetric and R orthogonal; the scalings of P are followed by the reflections of R.
"""
function scalings_of(m::AbstractMatrix{<:Real})
    n = size(m, 1)
    size(m, 2) == n || throw(DimensionMismatch("The matrix must be square."))
    if NuGA.max_abs(m - m') <= 1e-15norm(m)
        λ, v = NuGA.eigh(m)
        return DirectedMapSequence(n, [DirectionalScaling(v[:, i], λ[i]) for i in 1:n if λ[i] != 1])
    end
    f = svd(m)
    scalings = [DirectionalScaling(f.V[:, i], f.S[i]) for i in 1:n if f.S[i] != 1]
    return then(DirectedMapSequence(n, scalings), reflections_of(f.U * f.Vt))
end

"""Every rotation of a sequence replaced by its two reflections."""
function to_reflections(s::DirectedMapSequence)
    maps = map(s.maps) do f
        f isa PlanarRotation || is_reflection(f) ||
            throw(ArgumentError("Only rotations and reflections can be written as reflections."))
        f isa PlanarRotation ? reflections(f) : f
    end
    return DirectedMapSequence(s.dimensions, maps)
end

"""An equal sequence with the fewest planes: at most n/2 rotations and one reflection. For orthogonal maps only."""
reduced(s::DirectedMapSequence) = orthogonal_factors(to_matrix(s))

"""
    interpolate_orthonormal_frames(A, B, t)

Turns an orthonormal frame (n × k, vectors as columns) into another one along the rotation planes between them. For k = n the frames must
have the same handedness. t = 0 gives A and t = 1 gives B.
"""
function interpolate_orthonormal_frames(a::AbstractMatrix{<:Real}, b::AbstractMatrix{<:Real}, t::Real)
    size(a) == size(b) || throw(DimensionMismatch("The frames must have the same shape."))
    n, k = size(a)
    relative = b * a'
    if k < n  # complete both frames so that the relative map is a rotation that moves as little as possible
        qa, qb = (nullspace(Matrix(f')) for f in (a, b))
        f = svd(qb' * qa)
        qb = qb * f.U * f.Vt
        if det([b qb]) * det([a qa]) < 0
            w = qb * f.V[:, end]  # turn the direction of the complement that is aligned the least
            qb -= 2.0 .* w .* f.V[:, end]'
        end
        relative = [b qb] * [a qa]'
    end
    maps = [with_angle(r, t * r.angle) for r in rotations_of(relative)]
    return DirectedMapSequence(n, maps)(a)
end
