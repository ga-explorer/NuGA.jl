# The Euclidean description of a conformal blade: the C# structs CanonicalCGaBladeComponents and WittCGaBladeComponents.

"""
    CGaBladeKind

The kind of a conformal blade: `DIRECTION`, `TANGENT`, `FLAT`, `ROUND`, or `UNDEFINED`.
"""
@enum CGaBladeKind UNDEFINED DIRECTION TANGENT FLAT ROUND

"""
    CGaBladeComponents{G}

What a conformal blade means in ℝⁿ: its [`kind`](@ref), its weighted attitude (a Euclidean blade with the directions) or its normal
(the dual blade), its [`center`](@ref) and its [`squared_radius`](@ref). The decoders such as [`decode_opns_blade`](@ref) return
it. `get_opns_blade(c)` and `get_ipns_blade(c)` turn it back into a blade.

Aliases: `CanonicalCGaBladeComponents`, `WittCGaBladeComponents`.
"""
struct CGaBladeComponents{G<:CGaGeometricSpace}
    model::G
    kind::CGaBladeKind
    blade::EuclideanSubspace
    is_attitude::Bool        # whether `blade` is the attitude or the normal
    center::Vector{Float64}
    squared_radius::Float64
    function CGaBladeComponents(g::G, kind::CGaBladeKind, blade::EuclideanSubspace, is_attitude::Bool, center = zeros(dimensions(g)),
                                squared_radius::Real = 0.0) where {G<:CGaGeometricSpace}
        return new{G}(g, kind, blade, is_attitude, copy(as_vector(center, dimensions(g))), squared_radius)
    end
end

"""Components of a blade of a [`CanonicalCGaGeometricSpace`](@ref)."""
const CanonicalCGaBladeComponents = CGaBladeComponents{CanonicalCGaGeometricSpace}
"""Components of a blade of a [`WittCGaGeometricSpace`](@ref)."""
const WittCGaBladeComponents = CGaBladeComponents{WittCGaGeometricSpace}

"""
    direction_from_attitude(cga, blade)
    direction_from_normal(cga, blade)

Components of a direction with this Euclidean attitude, or with the dual blade.
"""
direction_from_attitude(g::CGaGeometricSpace, a::EuclideanSubspace) = CGaBladeComponents(g, DIRECTION, a, true)
@doc (@doc direction_from_attitude)
direction_from_normal(g::CGaGeometricSpace, a::EuclideanSubspace) = CGaBladeComponents(g, DIRECTION, a, false)

"""
    flat_from_attitude(cga, blade, center)
    flat_from_normal(cga, blade, center)

Components of a flat through a point.
"""
flat_from_attitude(g::CGaGeometricSpace, a::EuclideanSubspace, center) = CGaBladeComponents(g, FLAT, a, true, center)
@doc (@doc flat_from_attitude)
flat_from_normal(g::CGaGeometricSpace, a::EuclideanSubspace, center) = CGaBladeComponents(g, FLAT, a, false, center)

"""
    tangent_from_attitude(cga, blade, center)
    tangent_from_normal(cga, blade, center)

Components of a tangent at a point.
"""
tangent_from_attitude(g::CGaGeometricSpace, a::EuclideanSubspace, center) = CGaBladeComponents(g, TANGENT, a, true, center)
@doc (@doc tangent_from_attitude)
tangent_from_normal(g::CGaGeometricSpace, a::EuclideanSubspace, center) = CGaBladeComponents(g, TANGENT, a, false, center)

"""
    round_from_attitude(cga, blade, center, squared_radius)
    round_from_normal(cga, blade, center, squared_radius)

Components of a round with this centre and squared radius.
"""
round_from_attitude(g::CGaGeometricSpace, a::EuclideanSubspace, center, squared_radius::Real) =
    CGaBladeComponents(g, ROUND, a, true, center, squared_radius)
@doc (@doc round_from_attitude)
round_from_normal(g::CGaGeometricSpace, a::EuclideanSubspace, center, squared_radius::Real) =
    CGaBladeComponents(g, ROUND, a, false, center, squared_radius)

# ------------------------------------------------------------------------------------------- properties

"""The conformal model of the components."""
cga_space(c::CGaBladeComponents) = c.model

"""The [`CGaBladeKind`](@ref) of the components."""
kind(c::CGaBladeComponents) = c.kind

"""
    center(components)

The centre of a round, the point of a tangent, or a point of a flat. It is zero for a direction.
"""
center(c::CGaBladeComponents) = copy(c.center)

"""
    squared_radius(components)

The squared radius of a round, negative for an imaginary round, and zero for the other kinds.
"""
squared_radius(c::CGaBladeComponents) = c.squared_radius

"""The square root of the size of the squared radius, with the sign of the squared radius."""
signed_radius(c::CGaBladeComponents) = copysign(sqrt(abs(c.squared_radius)), c.squared_radius)

"""The square root of the size of the squared radius."""
real_radius(c::CGaBladeComponents) = sqrt(abs(c.squared_radius))

tolerances(c::CGaBladeComponents) = tolerances(c.model)

"""
    is_direction(components)
    is_direction(cga, blade)

True for a direction.
"""
is_direction(c::CGaBladeComponents) = c.kind == DIRECTION
"""
    is_flat(components)
    is_flat(cga, blade)

True for a flat.
"""
is_flat(c::CGaBladeComponents) = c.kind == FLAT
"""
    is_tangent(components)
    is_tangent(cga, blade)

True for a tangent.
"""
is_tangent(c::CGaBladeComponents) = c.kind == TANGENT
"""
    is_round(components)
    is_round(cga, blade)

True for a round.
"""
is_round(c::CGaBladeComponents) = c.kind == ROUND

"""True for a round with a squared radius that is not negative."""
is_real_round(c::CGaBladeComponents) = is_round(c) && c.squared_radius >= 0
"""True for a round with a negative squared radius."""
is_imaginary_round(c::CGaBladeComponents) = is_round(c) && c.squared_radius < 0

"""The weight of the blade: the magnitude of its attitude."""
get_weight(c::CGaBladeComponents) = magnitude(c.blade)

# 1/|weight|, or 1 for a weight that is zero
unit_factor(c::CGaBladeComponents) = (w = get_weight(c); w <= tolerances(c).zero ? 1.0 : 1 / w)

"""
    normalize(components)

The components with weight 1 and the same orientation.
"""
LinearAlgebra.normalize(c::CGaBladeComponents) =
    CGaBladeComponents(c.model, c.kind, c.blade * unit_factor(c), c.is_attitude, c.center, c.squared_radius)

"""
    get_vga_attitude(components; normalize = false)
    get_cga_attitude(components; normalize = false)

The blade of the directions, in ℝⁿ or in the conformal space.
"""
function get_vga_attitude(c::CGaBladeComponents; normalize::Bool = false)
    factor = normalize ? unit_factor(c) : 1.0
    return c.is_attitude ? c.blade * factor : ga_undual(c.blade, factor)
end
@doc (@doc get_vga_attitude)
get_cga_attitude(c::CGaBladeComponents; normalize::Bool = false) = euclidean_subspace(c.model, get_vga_attitude(c; normalize))

"""
    get_vga_normal(components; normalize = false)
    get_cga_normal(components; normalize = false)

The dual blade of the attitude, in ℝⁿ or in the conformal space.
"""
function get_vga_normal(c::CGaBladeComponents; normalize::Bool = false)
    factor = normalize ? unit_factor(c) : 1.0
    return c.is_attitude ? ga_dual(c.blade, factor) : c.blade * factor
end
@doc (@doc get_vga_normal)
get_cga_normal(c::CGaBladeComponents; normalize::Bool = false) = euclidean_subspace(c.model, get_vga_normal(c; normalize))

"""
    is_same_as(a, b; normalize = false, tolerance = 1e-12)

True if the components have the same kind, centre, squared radius and attitude. With `normalize` the size of the weights is ignored.
"""
is_same_as(a::CGaBladeComponents, b::CGaBladeComponents; normalize::Bool = false, tolerance::Real = 1e-12) =
    has_same_position(a, b, tolerance) && is_same_subspace(get_vga_attitude(a; normalize), get_vga_attitude(b; normalize))

"""
    is_same_as_unoriented(a, b; normalize = false)

[`is_same_as`](@ref) without the orientation of the attitudes, with the equivalence tolerance of the space.
"""
is_same_as_unoriented(a::CGaBladeComponents, b::CGaBladeComponents; normalize::Bool = false) =
    has_same_position(a, b, tolerances(a).equivalence) &&
    is_same_unoriented_subspace(get_vga_attitude(a; normalize), get_vga_attitude(b; normalize))

has_same_position(a, b, tolerance::Real) =
    a.kind == b.kind && norm(a.center - b.center) <= tolerance && abs(a.squared_radius - b.squared_radius) <= tolerance

"""
    is_attitude_same_as(components, attitude; normalize = false)

True if the attitude is this Euclidean blade.
"""
function is_attitude_same_as(c::CGaBladeComponents, attitude::Subspace; normalize::Bool = false)
    w = magnitude(attitude)
    return is_same_subspace(get_vga_attitude(c; normalize), normalize && w > tolerances(c).zero ? attitude / w : attitude)
end

# ------------------------------------------------------------------------------------------- back to blades

for E in (:opns, :ipns)
    direction_name, flat_name, tangent_name, round_name = (Symbol(:get_, E, :_, k, :_blade) for k in (:direction, :flat, :tangent, :round))
    encode(k) = Symbol(E, :_, k)
    @eval begin
        @doc $("The direction with the attitude of the components in the $(uppercase(string(E))) encoding.")
        $direction_name(c::CGaBladeComponents) = $(encode(:direction))(c.model, get_vga_attitude(c))
        @doc $("The flat with the centre and attitude of the components in the $(uppercase(string(E))) encoding.")
        $flat_name(c::CGaBladeComponents) = $(encode(:flat))(c.model, c.center, get_vga_attitude(c))
        @doc $("The tangent with the centre and attitude of the components in the $(uppercase(string(E))) encoding.")
        $tangent_name(c::CGaBladeComponents) = $(encode(:tangent))(c.model, c.center, get_vga_attitude(c))
        @doc $("The round with the centre and attitude of the components in the $(uppercase(string(E))) encoding. The second argument replaces the squared radius.")
        $round_name(c::CGaBladeComponents, squared_radius::Real = c.squared_radius) =
            $(encode(:round))(c.model, c.center, get_vga_attitude(c), squared_radius)
        @doc $("The blade that the components describe in the $(uppercase(string(E))) encoding.")
        function $(Symbol(:get_, E, :_blade))(c::CGaBladeComponents)
            c.kind == DIRECTION && return $direction_name(c)
            c.kind == FLAT && return $flat_name(c)
            c.kind == TANGENT && return $tangent_name(c)
            c.kind == ROUND && return $round_name(c)
            throw(ArgumentError("The kind of the components is undefined."))
        end
    end
end

# ------------------------------------------------------------------------------------------- points

"""
    get_point_pair_endpoints(components) -> (a, b)

The two points of a point pair, `c ± ρ d` with the unit direction d of the attitude. A tangent gives its point twice.
"""
function get_point_pair_endpoints(c::CGaBladeComponents)
    c.kind in (ROUND, TANGENT) || throw(ArgumentError("Only point pairs and tangents have endpoints."))
    attitude = get_vga_attitude(c)
    grade(attitude) == 1 || throw(ArgumentError("Only a round with an attitude of grade 1 is a point pair."))
    ρ = real_radius(c)
    (c.kind == TANGENT || ρ <= tolerances(c).zero) && return center(c), center(c)
    is_imaginary_round(c) && throw(GeometryError("An imaginary point pair has no real endpoints."))
    offset = copysign(ρ, weight(attitude)) * attitude[1]
    return c.center + offset, c.center - offset
end

# The radius for sample points: the real radius, or 1 if there is none
sample_radius(c::CGaBladeComponents) = real_radius(c) < tolerances(c).zero ? 1.0 : real_radius(c)

"""
    get_supporting_simplex_points(components, radius = real radius or 1)

The k + 1 corners of a regular simplex around the centre in an attitude of grade k. They span the flat, or lie on the round.
"""
function get_supporting_simplex_points(c::CGaBladeComponents, radius::Real = sample_radius(c))
    need_finite(radius, "radius")
    basis = basis_matrix(get_vga_attitude(c))
    k = size(basis, 2)
    # The corner j has the coordinate dⱼ on axis j and all later corners share −dⱼ/(k − j + 1), so that the sum is zero.
    y = zeros(k, k + 1)
    remaining = 1.0
    for j in 1:k
        d = sqrt(max(0.0, remaining))
        y[j, j] = d
        y[j, j+1:end] .= -d / (k - j + 1)
        remaining -= (d / (k - j + 1))^2
    end
    return [c.center + abs(radius) * (basis * v) for v in eachcol(y)]
end

"""
    get_supporting_points(components, count, radius = real radius or 1)

Points on the sphere with this radius around the centre in the attitude: the simplex for k + 1 points, equal angles on a circle, a
Fibonacci spiral on a sphere, and a Halton sequence for higher grades. For grade 1 they are the two ends of a real point pair in turn, or
equal steps along the segment.
"""
function get_supporting_points(c::CGaBladeComponents, count::Integer, radius::Real = sample_radius(c))
    need_finite(radius, "radius")
    count >= 1 || throw(ArgumentError("The number of points must be at least 1."))
    basis = basis_matrix(get_vga_attitude(c))
    k, ρ = size(basis, 2), abs(radius)
    (k == 0 || ρ <= tolerances(c).zero) && return [center(c) for _ in 1:count]
    count == k + 1 && return get_supporting_simplex_points(c, ρ)
    count >= 2 || throw(ArgumentError("At least 2 points are needed."))
    pair = is_round(c) && c.squared_radius > 0
    return map(0:count-1) do i
        y = k == 1 ? [pair ? (iseven(i) ? 1.0 : -1.0) : -1.0 + 2.0i / (count - 1)] :
            k == 2 ? reverse(collect(sincos(2π * i / count))) :
            k == 3 ? fibonacci_sphere_point(i, count) : halton_sphere_point(i, k)
        c.center + ρ * (basis * y)
    end
end

function fibonacci_sphere_point(i::Integer, count::Integer)
    z = 1.0 - 2.0 * (i + 0.5) / count
    r = sqrt(max(0.0, 1.0 - z^2))
    s, t = sincos(2π * i / Base.MathConstants.golden)
    return [r * t, r * s, z]
end

# The Halton sequence of the first k primes, mapped to a normal distribution and then to the unit sphere of ℝᵏ
function halton_sphere_point(i::Integer, k::Integer)
    y = zeros(k)
    prime = 1
    for j in 1:k
        prime = next_prime(prime)
        # The digits of i + 1 in this base, mirrored at the radix point
        u, f, m = 0.0, 1.0, i + 1
        while m > 0
            f /= prime
            u += f * (m % prime)
            m ÷= prime
        end
        y[j] = normal_quantile(clamp(u, 1e-12, 1 - 1e-12))
    end
    size_y = norm(y)
    return size_y > 0 ? y / size_y : [1.0; zeros(k - 1)]
end

function next_prime(p::Integer)
    c = p + 1
    while any(d -> c % d == 0, 2:isqrt(c))
        c += 1
    end
    return c
end

# Rational approximations of the quantile function of the normal distribution, algorithm AS241 of Wichura (1988). Each entry is a
# numerator and a denominator, lowest power first.
const AS241_CENTRAL = (
    (3.3871328727963665, 133.14166789178438, 1971.5909503065513, 13731.69376550946,
     45921.95393154987, 67265.7709270087, 33430.57558358813, 2509.0809287301227),
    (1.0, 42.31333070160091, 687.1870074920579, 5394.196021424751,
     21213.794301586597, 39307.89580009271, 28729.085735721943, 5226.495278852854))
const AS241_MIDDLE = (
    (1.4234371107496835, 4.630337846156546, 5.769497221460691, 3.6478483247632045,
     1.2704582524523684, 0.2417807251774506, 0.022723844989269184, 0.0007745450142783414),
    (1.0, 2.053191626637759, 1.6763848301838038, 0.6897673349851,
     0.14810397642748008, 0.015198666563616457, 0.0005475938084995345, 1.0507500716444169e-09))
const AS241_TAIL = (
    (6.657904643501103, 5.463784911164114, 1.7848265399172913, 0.29656057182850487,
     0.026532189526576124, 0.0012426609473880784, 2.7115555687434876e-05, 2.0103343992922881e-07),
    (1.0, 0.599832206555888, 0.1369298809227358, 0.014875361290850615,
     0.0007868691311456133, 1.8463183175100548e-05, 1.421511758316446e-07, 2.0442631033899397e-15))

# The number x with P(X ≤ x) = p for the standard normal distribution
function normal_quantile(p::Real)
    q = p - 0.5
    ratio((numerator, denominator), r) = evalpoly(r, numerator) / evalpoly(r, denominator)
    abs(q) <= 0.425 && return q * ratio(AS241_CENTRAL, 0.180625 - q^2)
    r = sqrt(-log(min(p, 1 - p)))
    return copysign(r <= 5 ? ratio(AS241_MIDDLE, r - 1.6) : ratio(AS241_TAIL, r - 5), q)
end

function Base.show(io::IO, c::CGaBladeComponents)
    print(io, "CGaBladeComponents(", c.kind, ", center = ", c.center, ", squared_radius = ", c.squared_radius, ", attitude = ",
          to_ga_text(get_vga_attitude(c)), ")")
end
