# Generators of linear flows, extended to blades and multivectors.

"""
    OuterDerivation(space, D)

The extension `D(a ∧ b) = D(a) ∧ b + a ∧ D(b)` of a linear operator `x -> D x`.

It is the velocity of a flow: if vectors move by `x' = D x`, every blade, bivector and multivector X moves by `X' = D(X)`, and `exp(D, t)` is the
[`Outermorphism`](@ref) that moves them by the time t. Derivations can be added and multiplied by numbers. `D(x)` maps a vector, a bivector or a
multivector. The derivation of a blade is not a blade in general; see [`rate_of`](@ref).
"""
struct OuterDerivation{S<:Space}
    map::Outermorphism{S,S}
end
OuterDerivation(space::Space, d::AbstractMatrix{<:Real}) = OuterDerivation(Outermorphism(space, d))
"""
    from_bivector(OuterDerivation, B)

The derivation `x -> B·x` of a bivector. Its flow is the rotation `exp(t B)`.
"""
from_bivector(::Type{OuterDerivation}, b::Bivector) = OuterDerivation(base_space(b), generator_matrix(b))

"""
    to_outermorphism(D::OuterDerivation)

The outermorphism of the same operator. It has the same effect on vectors but not on other objects.
"""
to_outermorphism(d::OuterDerivation) = d.map
NuGA.base_space(d::OuterDerivation) = d.map.input_space
map_matrix(d::OuterDerivation) = d.map.matrix
Base.Matrix(d::OuterDerivation) = copy(d.map.matrix)
Base.broadcastable(d::OuterDerivation) = Ref(d)
Base.show(io::IO, d::OuterDerivation) = print(io, "OuterDerivation(", nameof(typeof(base_space(d))), "(", size(d.map, 1), "))")

check_space(d::OuterDerivation, space::Space) =
    same_metric(base_space(d), space) || throw(ArgumentError("The object must belong to the space of the derivation."))

(d::OuterDerivation)(x::AbstractVector{<:Real}) = map_vector(d, x)
(d::OuterDerivation)(b::Bivector) = map_bivector(d, b)
(d::OuterDerivation)(x::Multivector) = map_multivector(d, x)

map_vector(d::OuterDerivation, x) = map_vector(d.map, x)
"""
    map_bivector(D::OuterDerivation, B)

The bivector with the coefficients `D C + C Dᵀ`.
"""
function map_bivector(d::OuterDerivation, b::Bivector)
    check_space(d, base_space(b))
    x = map_matrix(d) * coefficients_matrix(b)
    return bivector(base_space(d), x - x')
end

# The terms of the derivation of a basis blade: calls f(blade, coefficient).
function each_replacement(f, blade::Blade, a::Matrix{Float64})
    n = size(a, 1)
    bit(i) = one(Blade) << (i - 1)
    for j in 1:n
        blade & bit(j) == 0 && continue
        # The vector j is replaced by its image. The parts of the image along the other vectors of the blade vanish.
        rest = blade ⊻ bit(j)
        for i in 1:n
            (rest & bit(i) != 0 || a[i, j] == 0) && continue
            between = rest & (bit(max(i, j)) - one(Blade)) & ~(bit(min(i, j)) - one(Blade))
            f(rest | bit(i), isodd(count_ones(between)) ? -a[i, j] : a[i, j])
        end
    end
end
"""
    map_multivector(D::OuterDerivation, X)

The derivation of a multivector of `GeometricAlgebra(base_space(D))`.
"""
function map_multivector(d::OuterDerivation, x::Multivector)
    Algebra.check_same_metric(x, base_space(d))
    out = Dict{Blade,Float64}()
    for (b, c) in zip(x.blades, x.coefficients)
        each_replacement((image, factor) -> out[image] = get(out, image, 0.0) + factor * c, b, map_matrix(d))
    end
    return multivector(GeometricAlgebra(base_space(d)), [Algebra.indices_of(b) => c for (b, c) in out])
end
"""
    rate_of(D::OuterDerivation, blade)

A blade with its rate `D(B)`, as a [`SubspaceTangent`](@ref) with one direction. The derivation of a blade is not a blade in general, so the rate
consists of the relative rate of the weight and the motion of the basis.
"""
function rate_of(d::OuterDerivation, a::Subspace)
    check_space(d, base_space(a))
    q = basis_matrix(a)
    x = map_matrix(d) * q
    inside = q' * x
    return SubspaceTangent(a, [tr(inside)], [x - q * inside])
end

"""
    exp(D::OuterDerivation, t = 1)

The flow `exp(t D)`, an [`Outermorphism`](@ref) that moves every object by the time t.
"""
Base.exp(d::OuterDerivation, t::Real = 1.0) =
    Outermorphism(base_space(d), matrix_exponential(t * map_matrix(d)); inverse = matrix_exponential(-t * map_matrix(d)))

combined(f, d::OuterDerivation, e::OuterDerivation) = (check_space(d, base_space(e)); OuterDerivation(base_space(d), f(map_matrix(d), map_matrix(e))))
"""
    commutator(D::OuterDerivation, E::OuterDerivation)

The derivation `D E - E D`.
"""
commutator(d::OuterDerivation, e::OuterDerivation) = combined((a, b) -> a * b - b * a, d, e)
Base.:+(d::OuterDerivation, e::OuterDerivation) = combined(+, d, e)
Base.:-(d::OuterDerivation, e::OuterDerivation) = combined(-, d, e)
Base.:-(d::OuterDerivation) = OuterDerivation(base_space(d), -map_matrix(d))
Base.:*(c::Real, d::OuterDerivation) = OuterDerivation(base_space(d), c * map_matrix(d))
Base.:*(d::OuterDerivation, c::Real) = c * d
Base.:/(d::OuterDerivation, c::Real) = OuterDerivation(base_space(d), map_matrix(d) / c)

"""
    tr(D::OuterDerivation)

The relative rate of the volume, `D(I) = tr(D) I`.
"""
LinearAlgebra.tr(d::OuterDerivation) = tr(d.map)
"""
    symmetric_part(D::OuterDerivation)

The self-adjoint part, which changes lengths and angles (the rate of strain). The metric must not be degenerate.
"""
symmetric_part(d::OuterDerivation) = OuterDerivation(symmetric_part(d.map))
"""
    skew_bivector(D::OuterDerivation)

The bivector of the skew-adjoint part, which is the angular velocity. The metric must not be degenerate.
"""
skew_bivector(d::OuterDerivation) = skew_bivector(d.map)
"""True if the flow keeps all inner products."""
generates_isometries(d::OuterDerivation) = is_skew_adjoint(d.map)
"""
    compound_matrix(D::OuterDerivation, k)

The matrix of the derivation on k-vectors. The basis blades are in the order of ascending bit masks.
"""
function compound_matrix(d::OuterDerivation, k::Integer)
    n = size(d.map, 1)
    k >= 0 || throw(ArgumentError("The grade must not be negative."))
    size_k = binomial(n, k)
    big(size_k)^2 > MAX_COMPOUND_ENTRIES && throw(ArgumentError("The compound matrix is too large."))
    blades = sort!([reduce(|, (one(Blade) << (i - 1) for i in c); init = zero(Blade)) for c in NuGA.combinations(n, k)])
    position, result = Dict(b => i for (i, b) in enumerate(blades)), zeros(size_k, size_k)
    for (column, b) in enumerate(blades)
        each_replacement((image, factor) -> result[position[image], column] += factor, b, map_matrix(d))
    end
    return result
end

"""
    log(f::Outermorphism)

The principal logarithm of a map of a space to itself: the [`OuterDerivation`](@ref) D with `exp(D) = f`.

Raises an `ArgumentError` if a real eigenvalue is negative or 0, because there is no principal logarithm then. A rotation by 180° is an exception,
because the logarithm of a similitude covers it.
"""
function Base.log(f::Outermorphism)
    require_operator(f)
    a = f.matrix
    is_invertible(f) || throw(ArgumentError("The map is singular, so it has no logarithm."))
    # Rounding errors split a double eigenvalue into a pair with a distance of about the root of the precision.
    if any(v -> real(v) <= 0 && abs(imag(v)) <= 1e-7 * abs(v), eigvals(a))
        s = try_to_similitude(f)
        if s !== nothing
            try
                return OuterDerivation(f.input_space, get_logarithm_matrix(s) + log(scaling_factor(s)) * I)
            catch e
                e isa Union{ArgumentError,GeometryError,DomainError} || rethrow()
            end
        end
        throw(ArgumentError("The map has a negative eigenvalue, so it has no principal logarithm."))
    end
    size = maximum(abs, a)
    result = Matrix{Float64}(real(log(a / size))) + log(size) * I
    all(isfinite, result) && norm(matrix_exponential(result) - a) <= 1e-6 * norm(a) || throw(ArgumentError(
        "The logarithm of the map is not accurate, because the map is nearly singular or has a nearly negative eigenvalue."))
    return OuterDerivation(f.input_space, result)
end
