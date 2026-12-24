# Conformal space on sparse multivectors.

"""
    ConformalSpace(n)

The conformal model of the n-dimensional Euclidean space on sparse multivectors. The metric is `e₁² = −1`, `e₂² = +1`, and the
Euclidean basis vectors are `e₃, e₄, …`. With the origin `o = (e₁ − e₂)/2` and infinity `∞ = e₁ + e₂`, `o · ∞ = −1`:

- the point `P = x + ½ x² ∞ + o` is a null vector with `P · Q = −½ |p − q|²`;
- the sphere `P − ½ ρ² ∞` and the hyperplane `n + δ ∞` are IPNS vectors: X lies on S if `X · S = 0`;
- wedges of points are OPNS blades: X lies on B if `X ∧ B = 0`.

Euclidean vectors are lists of coordinates; missing ones are zero. The module [`NuGA.Geometry`](@ref) has a conformal space with
many more operations.
"""
struct ConformalSpace
    euclidean_dimension::Int
    algebra::GeometricAlgebra
    origin::Multivector
    infinity::Multivector
    function ConformalSpace(n::Integer)
        n >= 0 || throw(ArgumentError("The dimension must not be negative."))
        ga = conformal(GeometricAlgebra)
        return new(n, ga, vector(ga, 0.5, -0.5), vector(ga, 1.0, 1.0))
    end
end
Base.broadcastable(s::ConformalSpace) = Ref(s)
algebra(s::ConformalSpace) = s.algebra

function coordinates(s::ConformalSpace, x)
    if x isa Multivector
        is_k_vector(x, 1) || throw(ArgumentError("Expected a vector."))
        return to_vector(x, s.euclidean_dimension)
    end
    c = as_vector(x)
    length(c) <= s.euclidean_dimension || throw(DimensionMismatch("Expected at most $(s.euclidean_dimension) coordinates."))
    return [c; zeros(s.euclidean_dimension - length(c))]
end

# ----------------------------------------------------------------------------------------------------- encoders

"""
    euclidean_blade(space, x)

A Euclidean vector, or a multivector with its basis moved from `e₁, e₂, …` to `e₃, e₄, …`.
"""
euclidean_blade(s::ConformalSpace, x) = vector(s.algebra, [0.0; 0.0; coordinates(s, x)])
function euclidean_blade(s::ConformalSpace, x::Multivector)
    span_dimension(x) <= s.euclidean_dimension ||
        throw(DimensionMismatch("The blade uses more basis vectors than the Euclidean space has."))
    return Multivector(s.algebra, x.blades .<< 2, x.coefficients)
end

"""
    point(space, x)

`x + ½ x² ∞ + o`.
"""
point(s::ConformalSpace, x) = sphere(s, x, 0.0)
"""
    sphere(space, center, ρ²)

The IPNS sphere with a squared radius. A negative one gives an imaginary sphere.
"""
function sphere(s::ConformalSpace, center, squared_radius::Real)
    c = coordinates(s, center)
    t = dot(c, c) - squared_radius
    return vector(s.algebra, [0.5 * (t + 1.0); 0.5 * (t - 1.0); c])
end
"""
    hyperplane(space, normal, δ)

The IPNS hyperplane `n + δ ∞` of the points with `n · x = δ`.
"""
hyperplane(s::ConformalSpace, normal, δ::Real) = vector(s.algebra, [δ; δ; coordinates(s, normal)])

function check_points(s::ConformalSpace, points)
    1 <= length(points) <= s.euclidean_dimension + 1 || throw(ArgumentError("Wrong number of points."))
    return [coordinates(s, p) for p in points]
end

"""
    round_through(space, points...)

The OPNS round `P₁ ∧ … ∧ P_k` through the points: a point pair, a circle, a sphere, … It is computed as `P₁ ∧ (P₂ − P₁) ∧ …` with
the differences of the coordinates taken before they are squared, which keeps the accuracy for points that are close to each other
and far from the origin.
"""
function round_through(s::ConformalSpace, points...)
    x = check_points(s, points)
    result = point(s, x[1])
    for y in x[2:end]
        d = y - x[1]
        result = op(result, euclidean_blade(s, d) + s.infinity * (0.5dot(d, y + x[1])))
    end
    return result
end

"""
    flat_through(space, points...)

The OPNS flat `P₁ ∧ … ∧ P_k ∧ ∞` through the points: a line, a plane, …
"""
function flat_through(s::ConformalSpace, points...)
    x = check_points(s, points)
    result = s.origin + euclidean_blade(s, x[1])
    for y in x[2:end]
        result = op(result, euclidean_blade(s, y - x[1]))
    end
    return op(result, s.infinity)
end

"""
    flat(space, position, E)

The OPNS flat `P ∧ E ∧ ∞` through a point with the direction of the Euclidean blade E.
"""
flat(s::ConformalSpace, position, direction::Multivector) =
    op(op(s.origin + euclidean_blade(s, position), euclidean_blade(s, direction)), s.infinity)
"""
    direction(space, E)

The OPNS direction `E ∧ ∞`.
"""
direction(s::ConformalSpace, blade) = op(euclidean_blade(s, blade), s.infinity)

"""`X ⌋ I`: the OPNS blade of an IPNS blade."""
to_opns(s::ConformalSpace, x::Multivector) = undual(x, s.euclidean_dimension + 2)
"""`X ⌋ I⁻¹`: the IPNS blade of an OPNS blade."""
to_ipns(s::ConformalSpace, x::Multivector) = dual(x, s.euclidean_dimension + 2)

# ----------------------------------------------------------------------------------------------------- decoders

"""
    weight(space, X)

`−∞ · X`, the coefficient of the origin in a vector.
"""
weight(::ConformalSpace, x::Multivector) = x[1] - x[2]
euclidean_part(s::ConformalSpace, x::Multivector) = to_vector(x, s.euclidean_dimension + 2)[3:end]
function nonzero_weight(s::ConformalSpace, x::Multivector)
    w = weight(s, x)
    w == 0.0 && throw(GeometryError("The element has the weight zero, so it has no finite position."))
    return w
end

"""
    center(space, S)

The position of a point or the centre of an IPNS sphere of any weight.
"""
center(s::ConformalSpace, x::Multivector) = euclidean_part(s, x) / nonzero_weight(s, x)
"""The same as [`center`](@ref)."""
Base.position(s::ConformalSpace, x::Multivector) = center(s, x)
"""
    squared_radius(space, S)

ρ² of an IPNS sphere, negative for an imaginary one.
"""
function squared_radius(s::ConformalSpace, x::Multivector)
    # S·S = w²ρ². The squares of the coordinates on e₁ and e₂ grow like |c|⁴ and nearly cancel, so their difference is used in the
    # factored form (S₁ − S₂)(S₁ + S₂) with S₁ − S₂ = w.
    w, e = nonzero_weight(s, x), euclidean_part(s, x)
    return (dot(e, e) / w - (x[1] + x[2])) / w
end
"""
    radius(space, S)

`√|ρ²|` of an IPNS sphere.
"""
radius(s::ConformalSpace, x::Multivector) = sqrt(abs(squared_radius(s, x)))
"""
    normal(space, H)

The normal n of an IPNS hyperplane `n + δ ∞`.
"""
normal(s::ConformalSpace, x::Multivector) = euclidean_part(s, x)
"""
    distance_from_origin(space, H)

The signed distance `δ / |n|` of an IPNS hyperplane from the origin.
"""
distance_from_origin(s::ConformalSpace, x::Multivector) = 0.5 * (x[1] + x[2]) / norm(normal(s, x))
"""
    distance_squared(space, P, Q)

`−2 P · Q` for points of any weight.
"""
distance_squared(s::ConformalSpace, p::Multivector, q::Multivector) = -2.0sp(p, q) / (nonzero_weight(s, p) * nonzero_weight(s, q))
