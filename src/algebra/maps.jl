# Linear maps on multivectors: outermorphisms, versors, rotors, reflectors and projectors.

"""
    AbstractLinearMap

A linear map on multivectors. `f(X)` is the image of a multivector, [`to_matrix`](@ref)`(f, n)` the matrix of the map on
vectors, and `f ∘ g` the composition "first g, then f". Types: [`LinearMap`](@ref), [`Outermorphism`](@ref),
[`MapSequence`](@ref), [`Versor`](@ref), [`ScalingRotor`](@ref), [`Rotor`](@ref), [`Reflector`](@ref) and [`Projector`](@ref).
"""
abstract type AbstractLinearMap end

algebra(f::AbstractLinearMap) = f.algebra
Base.broadcastable(f::AbstractLinearMap) = Ref(f)
Base.:∘(f::AbstractLinearMap, g::AbstractLinearMap) = MapSequence([g, f])

"""
    LinearMap(ga, image)

The linear map with the image `image(indices)` for each basis blade, given by its list of basis indices. The images are computed
on first use and kept.
"""
struct LinearMap <: AbstractLinearMap
    algebra::GeometricAlgebra
    image::Any
    cache::Dict{Blade,Multivector}
    LinearMap(ga, image) = new(as_algebra(ga), image, Dict{Blade,Multivector}())
end
blade_image(f::LinearMap, b::Blade) = get!(() -> f.image(indices_of(b)), f.cache, b)

"""
    from_images(LinearMap, ga, images)

The map with the images of basis blades stored in a dictionary `indices => multivector`. All other blades map to 0.
"""
from_images(::Type{LinearMap}, ga, images::AbstractDict) = LinearMap(ga, i -> get(images, i, zero_multivector(ga)))
"""
    diagonal_map(ga, factor)

The map that multiplies every basis blade by `factor(indices)`.
"""
diagonal_map(ga, factor) = LinearMap(ga, i -> blade_term(ga, i, factor(i)))
"""The identity map of an algebra."""
identity_map(ga) = diagonal_map(ga, i -> 1.0)

# The sum of the images of the terms, for the maps that are known by the images of the basis blades
function (f::AbstractLinearMap)(x::Multivector)
    out = Dict{Blade,Float64}()
    for (b, v) in terms(x), (t, w) in terms(blade_image(f, b))
        out[t] = get(out, t, 0.0) + v * w
    end
    return from_dict(f.algebra, out)
end
# and the opposite for the maps that are known by a formula
blade_image(f::AbstractLinearMap, b::Blade) = f(Multivector(f.algebra, [b], [1.0]))

"""
    map_vector(f, x)

The image of a vector given and returned as a list of coordinates.
"""
map_vector(f::AbstractLinearMap, x::AbstractVector{<:Real}) = to_vector(f(vector(f.algebra, x)), length(x))

"""
    to_matrix(f, n = nothing)

The n × n matrix of a map on vectors: the column i is the image of `e_i`. n is needed for an unbounded algebra. `Matrix(f)` is
the same as `to_matrix(f)`.
"""
function to_matrix(f::AbstractLinearMap, n::Union{Nothing,Integer} = nothing)
    n = basis_count(f.algebra, n)
    return n == 0 ? zeros(0, 0) : reduce(hcat, [to_vector(blade_image(f, Blade(1) << i), n) for i in 0:n-1])
end
Base.Matrix(f::AbstractLinearMap) = to_matrix(f)

"""
    to_multivector_matrix(f, n = nothing)

The `2ⁿ × 2ⁿ` matrix of the map on the arrays of [`to_array`](@ref).
"""
function to_multivector_matrix(f::AbstractLinearMap, n::Union{Nothing,Integer} = nothing)
    n = basis_count(f.algebra, n)
    n <= MAX_MATRIX || throw(ArgumentError("Multivector matrices are limited to $MAX_MATRIX basis vectors."))
    return reduce(hcat, [to_array(blade_image(f, Blade(b)), n) for b in 0:(1<<n)-1])
end

"""
    is_grade_preserving(f, n = nothing, tolerance = 1e-10)

True if the image of every basis blade has the grade of the blade.
"""
function is_grade_preserving(f::AbstractLinearMap, n::Union{Nothing,Integer} = nothing, tolerance::Real = 1e-10)
    return all(0:(1<<basis_count(f.algebra, n))-1) do b
        y = blade_image(f, Blade(b))
        is_near_zero(y - grade(y, count_ones(b)), tolerance)
    end
end

# ----------------------------------------------------------------------------------------------- outermorphisms

"""
    Outermorphism(ga, M)
    Outermorphism(ga, image)

The extension `f(a ∧ b) = f(a) ∧ f(b)` of a linear map on vectors. The map is a matrix whose columns are the images of the basis
vectors, or a function from the index of a basis vector to its image.
"""
struct Outermorphism <: AbstractLinearMap
    algebra::GeometricAlgebra
    matrix::Union{Nothing,Matrix{Float64}}
    vector_image::Any
    cache::Dict{Blade,Multivector}
end
function Outermorphism(ga, m::AbstractMatrix{<:Real})
    ga, m = as_algebra(ga), Matrix{Float64}(m)
    image(i) = i <= size(m, 2) ? vector(ga, m[:, i]) : zero_multivector(ga)
    return Outermorphism(ga, m, image, Dict{Blade,Multivector}())
end
Outermorphism(ga, image) = Outermorphism(as_algebra(ga), nothing, image, Dict{Blade,Multivector}())

function blade_image(f::Outermorphism, b::Blade)
    return get!(f.cache, b) do
        b == 0 && return scalar(f.algebra)
        i = blade_bits(b)
        i == trailing_zeros(b) + 1 && return f.vector_image(i)
        last = Blade(1) << (i - 1)
        return op(blade_image(f, b ⊻ last), blade_image(f, last))
    end
end

to_matrix(f::Outermorphism, n::Union{Nothing,Integer} = nothing) =
    f.matrix !== nothing && n === nothing ? copy(f.matrix) : invoke(to_matrix, Tuple{AbstractLinearMap,Any}, f, n)
"""The outermorphism of the transposed matrix, the adjoint in the Euclidean metric."""
Base.transpose(f::Outermorphism) = Outermorphism(f.algebra, permutedims(to_matrix(f)))
"""
    determinant(f, n = nothing)

The factor in `f(I) = det(f) I` of the pseudoscalar of the first n basis vectors.
"""
determinant(f::Outermorphism, n::Union{Nothing,Integer} = nothing) = det(to_matrix(f, n))
"""
    compound_matrix(f, k, n = nothing)

The matrix of the map on k-vectors, with the basis blades in the order of their bit masks.
"""
function compound_matrix(f::Outermorphism, k::Integer, n::Union{Nothing,Integer} = nothing)
    blades = [Blade(b) for b in 0:(1<<basis_count(f.algebra, n))-1 if count_ones(b) == k]
    return [coefficient(blade_image(f, b), a) for a in blades, b in blades]
end

# ---------------------------------------------------------------------------------------------------- sequences

"""
    MapSequence(maps)

Maps applied one after the other; the first map in the list acts first. A sequence has a length, can be indexed and iterated.
"""
struct MapSequence <: AbstractLinearMap
    algebra::GeometricAlgebra
    maps::Vector{AbstractLinearMap}
    function MapSequence(maps)
        flat = AbstractLinearMap[]
        for f in maps
            f isa MapSequence ? append!(flat, f.maps) : push!(flat, f)
        end
        isempty(flat) && throw(ArgumentError("A map sequence needs at least one map."))
        all(f -> f.algebra == flat[1].algebra, flat) || throw(ArgumentError("All maps must belong to the same algebra."))
        return new(flat[1].algebra, flat)
    end
end
(s::MapSequence)(x::Multivector) = foldl((y, f) -> f(y), s.maps; init = x)
Base.length(s::MapSequence) = length(s.maps)
Base.getindex(s::MapSequence, i::Integer) = s.maps[i]
Base.iterate(s::MapSequence, i...) = iterate(s.maps, i...)
Base.lastindex(s::MapSequence) = length(s)

"""
    intermediate(sequence, X)

X and its image after each map of the sequence.
"""
intermediate(s::MapSequence, x::Multivector) = accumulate((y, f) -> f(y), s.maps; init = x) |> images -> [x; images]

"""
    to_versor(sequence)

The single versor of a sequence of versors or rotors.
"""
function to_versor(s::MapSequence)
    all(f -> f isa AbstractVersor, s.maps) || throw(ArgumentError("The sequence has maps that are not versors."))
    v = geometric_product(s.algebra, [f.multivector for f in reverse(s.maps)])
    all(f -> f isa Rotor, s.maps) && return Rotor(v)
    return all(f -> f isa AbstractScalingRotor, s.maps) ? ScalingRotor(v) : Versor(v)
end

# ------------------------------------------------------------------------------------------- versors and rotors

"""Versors, scaling rotors and rotors: maps `X -> ± V X W` given by a multivector V."""
abstract type AbstractVersor <: AbstractLinearMap end
"""[`ScalingRotor`](@ref) and [`Rotor`](@ref): the maps `X -> S X ~S`."""
abstract type AbstractScalingRotor <: AbstractVersor end

# V X W without the grades that X does not have. A versor maps grade k to grade k; the others hold only rounding errors.
function sandwich(v::Multivector, x::Multivector, w::Multivector)
    y = gp(gp(v, x), w)
    present = grades(x)
    return select(y, Bool[count_ones(b) in present for b in y.blades])
end

"""
    Versor(V)

A product V of invertible vectors with the twisted action `X -> V X̂ V⁻¹`. A vector v gives `−v X v⁻¹` for a vector X, the
reflection in the hyperplane orthogonal to v. See also [`from_vectors`](@ref) and [`from_matrix`](@ref).
"""
struct Versor <: AbstractVersor
    algebra::GeometricAlgebra
    multivector::Multivector
    inverse::Multivector
    is_odd::Bool
end
Versor(v::Multivector) = Versor(v.algebra, v, versor_inverse(v), is_odd(v))
(f::Versor)(x::Multivector) = sandwich(f.multivector, f.is_odd ? grade_involution(x) : x, f.inverse)

"""
    ScalingRotor(S)

An even versor S with the action `X -> S X ~S`: a rotation times the scaling factor `S ~S`.
"""
struct ScalingRotor <: AbstractScalingRotor
    algebra::GeometricAlgebra
    multivector::Multivector
end
ScalingRotor(s::Multivector) = ScalingRotor(s.algebra, s)

"""
    Rotor(R)

An even versor with `R ~R = 1` and the action `X -> R X ~R`. The factories that take vectors or angles use Euclidean lengths and
angles: [`from_angle`](@ref), [`givens`](@ref), [`from_two_vectors`](@ref) and [`from_frames`](@ref). The factory
[`from_bivector`](@ref) uses the metric of the algebra.
"""
struct Rotor <: AbstractScalingRotor
    algebra::GeometricAlgebra
    multivector::Multivector
end
Rotor(r::Multivector) = Rotor(r.algebra, r)
(f::AbstractScalingRotor)(x::Multivector) = sandwich(f.multivector, x, reverse(f.multivector))

"""The multivector of a versor, a rotor or a reflector."""
get_multivector(f::AbstractLinearMap) = f.multivector

"""The versor of the inverse map."""
Base.inv(f::Versor) = Versor(f.inverse)
Base.inv(f::Rotor) = Rotor(reverse(f.multivector))
Base.inv(f::ScalingRotor) = ScalingRotor(versor_inverse(f.multivector))
get_inverse(f::AbstractVersor) = inv(f)

"""
    is_valid(f, tolerance = 1e-10)

True if the multivector of a versor or a rotor has the defining property of its type.
"""
is_valid(f::Versor, tolerance::Real = 1e-10) = is_versor(f.multivector, tolerance)
is_valid(f::ScalingRotor, tolerance::Real = 1e-10) = is_even(f.multivector) && is_versor(f.multivector, tolerance)
is_valid(f::Rotor, tolerance::Real = 1e-10) =
    is_even(f.multivector) && is_near_zero(gp(f.multivector, reverse(f.multivector)) - 1.0, tolerance)

"""
    from_vectors(Versor, vectors)

The versor `v₁ v₂ … v_k`. The reflection of the last vector acts first.
"""
function from_vectors(::Type{Versor}, vs)
    isempty(vs) && throw(ArgumentError("A versor needs at least one vector; use identity_rotor for the identity."))
    return Versor(geometric_product(first(vs).algebra, vs))
end

"""
    from_matrix(Versor, ga, M)

A versor, or a [`Rotor`](@ref) if there is one, of an isometry given by its matrix. The basis of the algebra must be
orthonormal (squares 1, −1 or 0).
"""
function from_matrix(::Type{Versor}, ga, m::AbstractMatrix{<:Real})
    ga = as_algebra(ga)
    g = metric_matrix(ga, size(m, 1))
    isdiag(g) || throw(ArgumentError("The basis of the algebra is not orthonormal."))
    f = similitude_from_isometry_matrix(CanonicalQuadraticSpace(diag(g)), m, 1.0)
    v = from_similitude(f, ga)
    return iseven(length(f)) && norm_squared(v) > 0.0 ? Rotor(v) : Versor(v)
end

"""The rotor 1 of an algebra."""
identity_rotor(ga) = Rotor(scalar(as_algebra(ga)))

"""
    from_bivector(Rotor, B)

`exp(B/2)`: the isometry generated by B, the same map as `exp(b)` for a [`Bivector`](@ref) b of a space.
"""
function from_bivector(::Type{Rotor}, b::Multivector)
    is_k_vector(b, 2) || throw(ArgumentError("A rotor is the exponential of a multivector of grade 2."))
    return Rotor(exp(b * 0.5))
end

"""
    from_angle(Rotor, θ, plane)

`cos(θ/2) + sin(θ/2) P` with the 2-blade `plane` scaled to a unit blade P. For `P = v ∧ u` the rotor turns u towards v by θ.
"""
from_angle(::Type{Rotor}, θ::Real, plane::Multivector) = Rotor(enormalized(plane) * sin(0.5θ) + cos(0.5θ))

"""
    givens(Rotor, ga, i, j, θ)

`cos(θ/2) + sin(θ/2) eᵢ eⱼ`, which maps `eᵢ` to `cos θ eᵢ − sin θ eⱼ`.
"""
givens(::Type{Rotor}, ga, i::Integer, j::Integer, θ::Real) = from_angle(Rotor, θ, blade_term(ga, [i, j]))

"""
    from_two_vectors(Rotor, source, target, fixed...)
    from_two_vectors(ScalingRotor, source, target, factor = nothing)

The rotation of the direction of `source` to that of `target` in their plane. The plane of opposite vectors is not determined.
Its normal is then chosen orthogonal to `source` and to the vectors `fixed`, which must be orthonormal and orthogonal to `source`.

The scaling factor of a [`ScalingRotor`](@ref) is by default `|target| / |source|`, so that `source` maps to `target`.
"""
function from_two_vectors(::Type{Rotor}, source::Multivector, target::Multivector, fixed::Multivector...)
    c, s, plane = rotation_half_angle_and_plane(source, target, fixed...)
    return Rotor(plane * s + c)
end
function from_two_vectors(::Type{ScalingRotor}, source::Multivector, target::Multivector, factor::Union{Nothing,Real} = nothing)
    f = factor === nothing ? enorm(target) / enorm(source) : Float64(factor)
    f > 0.0 || throw(ArgumentError("The scaling factor of a rotor must be positive."))
    return with_scaling_factor(from_two_vectors(Rotor, source, target), f)
end

"""
    from_frames(Rotor, source, target)

A [`MapSequence`](@ref) of one rotor for each vector that together take an orthonormal frame to another one.
"""
function from_frames(::Type{Rotor}, source, target)
    length(source) == length(target) > 0 || throw(DimensionMismatch("The frames must have the same positive number of vectors."))
    images, fixed, rotors = collect(source), Multivector[], Rotor[]
    for (i, t) in enumerate(target)
        r = from_two_vectors(Rotor, images[i], t, fixed...)
        push!(fixed, t)
        images = r.(images)
        push!(rotors, r)
    end
    return MapSequence(rotors)
end

"""
    angle_and_plane(R) -> (θ, P)

The angle in [0, 2π] and the unit 2-blade P of a simple rotor `cos(θ/2) + sin(θ/2) P`.
"""
function angle_and_plane(r::Rotor)
    p = grade(r.multivector, 2)
    s = enorm(p)
    return 2atan(s, scalar_part(r.multivector)), s == 0.0 ? p : p / s
end

"""The scaling factor `S ~S` of a rotor."""
scaling_factor(f::AbstractScalingRotor) = norm_squared(f.multivector)
"""The [`ScalingRotor`](@ref) `√f R` of a rotor R."""
NuGA.with_scaling_factor(r::Rotor, f::Real) = ScalingRotor(r.multivector * sqrt(f))
"""The [`Rotor`](@ref) of a scaling rotor, without the scaling."""
function to_rotor(s::ScalingRotor)
    f = scaling_factor(s)
    f > 0.0 || throw(GeometryError("S ~S is not positive."))
    return Rotor(s.multivector / sqrt(f))
end

"""
    Reflector(v)

`X -> v X v⁻¹`, the reflection in the line of the vector v. `Versor(v)` has the opposite sign for vectors: it reflects in the
hyperplane orthogonal to v.
"""
struct Reflector <: AbstractLinearMap
    algebra::GeometricAlgebra
    multivector::Multivector
    inverse::Multivector
end
function Reflector(v::Multivector)
    is_k_vector(v, 1) || throw(ArgumentError("A reflector needs a vector."))
    return Reflector(v.algebra, v, versor_inverse(v))
end
(f::Reflector)(x::Multivector) = sandwich(f.multivector, x, f.inverse)

"""
    Projector(A)

The orthogonal projection `X -> (X ⌋ A⁻¹) ⌋ A` on a blade A that is not null.
"""
struct Projector <: AbstractLinearMap
    algebra::GeometricAlgebra
    blade::Multivector
    inverse::Multivector
end
Projector(a::Multivector) = Projector(a.algebra, a, versor_inverse(a))
(f::Projector)(x::Multivector) = lcp(lcp(x, f.inverse), f.blade)

# ------------------------------------------------------------------------------------------- Euclidean functions

"""
    euclidean_unit_normal(vectors)

A unit vector orthogonal to the given orthonormal vectors, in the Euclidean metric.
"""
function euclidean_unit_normal(vs)
    ga = first(vs).algebra
    n = maximum(span_dimension, vs)
    # The coordinate axis that is farthest from the span
    weights = [sum(v -> v[k]^2, vs) for k in 1:something(dimension(ga), n)]
    k = argmin(weights)
    if weights[k] > 1.0 - 1.0 / (2n + 2)
        dimension(ga) === nothing || throw(ArgumentError("The vectors span the whole space, so they have no normal."))
        k = n + 1
    end
    normal = blade_term(ga, k)
    for _ in 1:2, v in vs  # the second pass removes the rounding errors of the first one
        normal -= v * esp(normal, v)
    end
    return enormalized(normal)
end

"""
    rotation_half_angle_and_plane(source, target, fixed...) -> (cos θ/2, sin θ/2, P)

The rotation of the direction of `source` to that of `target`; see [`from_two_vectors`](@ref). The angle comes from the
two-argument arctangent, so it is accurate for nearly parallel and nearly opposite vectors.
"""
function rotation_half_angle_and_plane(source::Multivector, target::Multivector, fixed::Multivector...)
    a, b = enorm(source), enorm(target)
    a > 0.0 && b > 0.0 && isfinite(a) && isfinite(b) || throw(ArgumentError("The vectors must be finite and not zero."))
    u, v = source / a, target / b
    c = esp(v, u)
    normal = c < 0.0 ? v + u : v - u  # the shorter one of the two has no cancellation error
    for _ in 1:2
        normal -= u * esp(normal, u)
    end
    size = enorm(normal)
    if size > 0.0
        normal /= size
        normal = enormalized(normal - u * esp(normal, u))
    elseif c > 0.0
        return 1.0, 0.0, zero(source)
    else
        normal = euclidean_unit_normal([u, fixed...])
    end
    half = 0.5atan(esp(v, normal), c)
    return cos(half), sin(half), op(normal, u)
end

"""
    householder_qr(f, n = nothing) -> (Q, R)

`f = Q ∘ R` with a versor Q of Euclidean reflections and an outermorphism R of an upper triangular matrix with a diagonal ≥ 0.
Q is `nothing` if no reflection is needed.
"""
function householder_qr(f::Outermorphism, n::Union{Nothing,Integer} = nothing)
    r = to_matrix(f, n)
    rows, cols = size(r)
    normals = Multivector[]
    for i in 1:min(rows, cols)
        x = r[i:end, i]
        rest = norm(x[2:end])
        size = hypot(x[1], rest)
        x[1] = x[1] > 0.0 ? -rest * (rest / (x[1] + size)) : x[1] - size  # x₁ − |x| without cancellation
        length = norm(x)
        if length > 0.0
            u = [zeros(i - 1); x / length]
            r .-= 2.0 .* u .* (u' * r)
            push!(normals, vector(f.algebra, u))
        end
        r[i, i] = size
        r[i+1:end, i] .= 0.0
    end
    return isempty(normals) ? nothing : from_vectors(Versor, normals), Outermorphism(f.algebra, r)
end
